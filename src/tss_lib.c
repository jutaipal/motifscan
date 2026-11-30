//
// tss_lib.c — library entry points for the Python package (tss_motif).
//
// Includes tss_motif_heatmap_v2.c with TSS_LIB defined (only main() is excluded there);
// all scanning/encoding/PWM functions are used unchanged. New code here:
//   tss_scan_tss()    = main()'s TSS-aligned scan, results returned in caller buffers (no files)
//   tss_scan_genome() = whole-sequence scan in tiles, hits returned in genome coordinates
// No exit() on library paths except the out-of-memory exits inside the reused functions.
//
#define _GNU_SOURCE
#define TSS_LIB
#include "tss_motif_heatmap_v2.c"

#define NMOTIFS_ALL ((int)INLINED_MOTIFS_COUNT)

/* ---------------- small accessors ---------------- */
int tss_n_motifs(void) { return NMOTIFS_ALL; }
const char *tss_motif_name(int k) { return (k >= 0 && k < NMOTIFS_ALL) ? INLINED_MOTIFS[k].name : NULL; }
int tss_motif_width(int k) { return (k >= 0 && k < NMOTIFS_ALL) ? INLINED_MOTIFS[k].width : -1; }
void tss_constants(int *out) { out[0] = REL_N; out[1] = REL_OFF; out[2] = MAX_READ_LEN; out[3] = MAX_WIDTH_OF_PWM; }
void tss_free(void *p) { free(p); }
void tss_set_lookahead(int on) { use_lookahead = on ? 1 : 0; }   /* for testing: results are identical */

static void free_pwm(struct normalized_pwm *p)
{
    free(p->name); free(p->seed);
    for (int c = 0; c < 5; c++) free(p->fraction[c]);
    free(p->fraction); free(p->information_content); free(p->position_score);
    free(p->original_position); free(p->total_counts_for_column);
}

static void free_motifs(Motif *motifs, int nbuilt)
{
    if (!motifs) return;
    for (int k = 0; k < nbuilt; k++) { free_pwm(&motifs[k].fwd); free_pwm(&motifs[k].rc); }
    free(motifs);
}

/* Same steps as main() lines "build log-ratio PWMs"; only the cutoff is per motif:
   cut_is_score[k] ? cut_value[k] : minscore + cut_value[k]*(maxscore-minscore) (same expression as main). */
static int build_motifs(Motif *motifs, const int *sel, int nm, const double *cut_value,
                        const int *cut_is_score, int *width_used, int *nbuilt)
{
    *nbuilt = 0;
    for (int k = 0; k < nm; k++) {
        if (sel[k] < 0 || sel[k] >= NMOTIFS_ALL) return -3;
        const InlinedMotif *im = &INLINED_MOTIFS[sel[k]];
        Motif *M = &motifs[k];
        if (im->width < 1 || im->width > 32) return -4;
        M->name = im->name; M->width = im->width; M->centre_offset = (im->width - 1) / 2;
        normalized_pwm_init(&M->fwd, (char *)"motif", im->width, 0);
        Load_inlined_pwm(&M->fwd, im);
        Normalize_pwm(&M->fwd);
        Log_ratio_pwm(&M->fwd);
        normalized_pwm_init(&M->rc, (char *)"motif_rc", im->width, 0);
        (*nbuilt)++;
        M->minscore = 0; M->maxscore = 0;
        for (int j = 0; j < im->width; j++) {
            double mn = INFINITY, mx = -INFINITY;
            for (int b = 0; b < 4; b++) {
                double v = M->fwd.fraction[b][j];
                if (!isfinite(v)) return -5;
                M->rc.fraction[3 - b][im->width - 1 - j] = v;   /* A<->T, C<->G, reversed */
                if (v < mn) mn = v;
                if (v > mx) mx = v;
            }
            M->minscore += mn; M->maxscore += mx;
        }
        M->cutoff = cut_is_score[k] ? cut_value[k] : M->minscore + cut_value[k] * (M->maxscore - M->minscore);
        make_lookahead(&M->fwd, &M->la_fwd); make_lookahead(&M->rc, &M->la_rc);
        if (width_used) width_used[im->width] = 1;
    }
    return 0;
}

/* starts up to nthreads threads; returns number started (0 -> caller runs fn(args[0]) itself) */
static int start_threads(pthread_t *th, int nthreads, void *(*fn)(void *), void *args, size_t argsize)
{
    int started = 0;
    for (int t = 0; t < nthreads; t++) {
        if (pthread_create(&th[t], NULL, fn, (char *)args + (size_t)t * argsize) != 0) break;
        started++;
    }
    return started;
}

/* =========================================================================
   TSS mode. Caller provides zeroed hits_out [nm*2*REL_N] and pot_out [(MAX_WIDTH_OF_PWM+1)*REL_N].
   mot_out [nm*3] = minscore, maxscore, cutoff. cnt_out [7] = total, kept, empty, no_pos, too_long,
   tss_outside, non_ACGT. If want_hits: *hitrec_out = HitRec array (bytes in *hitrec_bytes) and
   *reads_out = the PREFIX_reads.tsv text (bytes in *reads_bytes); free both with tss_free().
   Returns 0 on success, <0 on error (-1 memory, -2 bad arguments, -3..-5 motif, -10 cannot open file).
   ========================================================================= */
int tss_scan_tss(const char *path, int posbase, long force_pos,
                 const int *sel, int nm, const double *cut_value, const int *cut_is_score,
                 int nthreads, int want_hits,
                 uint64_t *hits_out, int64_t *pot_out, double *mot_out, long *cnt_out,
                 void **hitrec_out, size_t *hitrec_bytes, char **reads_out, size_t *reads_bytes)
{
    if (nm < 1 || nthreads < 1 || (posbase != 0 && posbase != 1)) return -2;
    if (want_hits) { *hitrec_out = NULL; *hitrec_bytes = 0; *reads_out = NULL; *reads_bytes = 0; }
    GenerateMask();

    int rc = 0, nbuilt = 0;
    int width_used[MAX_WIDTH_OF_PWM + 1] = {0};
    int64_t *potdiff[MAX_WIDTH_OF_PWM + 1] = {0};
    uint64_t *bits[2] = {0}; ReadInfo *ri[2] = {0};
    pthread_t *th = NULL; Work *wk = NULL;
    FILE **parts = NULL; char **pbuf = NULL; size_t *psz = NULL;
    char *rbuf = NULL; size_t rsz = 0;
    Reader R = {0};
    atomic_int next_motif;

    Motif *motifs = calloc(nm, sizeof(Motif));
    if (!motifs) return -1;
    rc = build_motifs(motifs, sel, nm, cut_value, cut_is_score, width_used, &nbuilt);
    if (rc) goto done;

    for (int w = 1; w <= MAX_WIDTH_OF_PWM; w++)
        if (width_used[w] && !(potdiff[w] = calloc(REL_N + 1, sizeof(int64_t)))) { rc = -1; goto done; }
    for (int b = 0; b < 2; b++) {
        bits[b] = malloc(sizeof(uint64_t) * BS_WORDS * (size_t)CHUNK_READS);
        ri[b] = malloc(sizeof(ReadInfo) * CHUNK_READS);
        if (!bits[b] || !ri[b]) { rc = -1; goto done; }
    }
    th = malloc(sizeof(pthread_t) * nthreads);
    wk = calloc(nthreads, sizeof(Work));
    if (!th || !wk) { rc = -1; goto done; }

    R.posbase = posbase; R.force_pos = force_pos; R.potdiff = potdiff;
    R.fa.f = fopen(path, "r");
    if (!R.fa.f) { rc = -10; goto done; }

    if (want_hits) {   /* in-memory streams replace the CLI's PREFIX_reads.tsv and per-thread part files */
        R.reads_out = open_memstream(&rbuf, &rsz);
        parts = calloc(nthreads, sizeof(FILE *)); pbuf = calloc(nthreads, sizeof(char *)); psz = calloc(nthreads, sizeof(size_t));
        if (!R.reads_out || !parts || !pbuf || !psz) { rc = -1; goto done; }
        fprintf(R.reads_out, "rid\tname\tlength\ttss0\n");
        for (int t = 0; t < nthreads; t++) {
            parts[t] = open_memstream(&pbuf[t], &psz[t]);
            wk[t].dbuf = malloc(sizeof(HitRec) * HITBUF);
            if (!parts[t] || !wk[t].dbuf) { rc = -1; goto done; }
        }
    }

    /* same chunk loop as main() */
    int cur = 0;
    int nreads = fill_chunk(&R, bits[cur], ri[cur]);
    while (nreads > 0) {
        atomic_store(&next_motif, 0);
        for (int t = 0; t < nthreads; t++) {
            wk[t].tid = t; wk[t].nthreads = nthreads;
            wk[t].motifs = motifs; wk[t].nm = nm;
            wk[t].bits = bits[cur]; wk[t].ri = ri[cur]; wk[t].nreads = nreads;
            wk[t].hits = hits_out; wk[t].next_motif = &next_motif;
            wk[t].dump = want_hits ? parts[t] : NULL; wk[t].dn = 0;
        }
        int started = start_threads(th, nthreads, scan_worker, wk, sizeof(Work));
        int nxt = 1 - cur;
        int nreads_next = R.eof ? 0 : fill_chunk(&R, bits[nxt], ri[nxt]);
        if (started == 0) scan_worker(&wk[0]);
        for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
        cur = nxt; nreads = nreads_next;
    }

    cnt_out[0] = R.n_total; cnt_out[1] = R.n_kept; cnt_out[2] = R.n_empty; cnt_out[3] = R.n_nopos;
    cnt_out[4] = R.n_long; cnt_out[5] = R.n_tss; cnt_out[6] = R.n_badbase;

    /* prefix-sum potential (as main) */
    for (int w = 1; w <= MAX_WIDTH_OF_PWM; w++) {
        if (!potdiff[w]) continue;
        int64_t run = 0;
        for (int c = 0; c < REL_N; c++) { run += potdiff[w][c]; pot_out[(size_t)w * REL_N + c] = run; }
    }
    for (int k = 0; k < nm; k++) {
        mot_out[k * 3 + 0] = motifs[k].minscore; mot_out[k * 3 + 1] = motifs[k].maxscore; mot_out[k * 3 + 2] = motifs[k].cutoff;
    }

    if (want_hits) {
        fclose(R.reads_out); R.reads_out = NULL;
        size_t tot = 0;
        for (int t = 0; t < nthreads; t++) { fclose(parts[t]); parts[t] = NULL; tot += psz[t]; }
        char *all = malloc(tot ? tot : 1);
        if (!all) { rc = -1; goto done; }
        size_t off = 0;
        for (int t = 0; t < nthreads; t++) { if (psz[t]) memcpy(all + off, pbuf[t], psz[t]); off += psz[t]; }
        *hitrec_out = all; *hitrec_bytes = tot;
        *reads_out = rbuf; *reads_bytes = rsz; rbuf = NULL;
    }

done:
    if (R.fa.f) fclose(R.fa.f);
    if (R.reads_out) fclose(R.reads_out);
    free(rbuf);
    if (parts) for (int t = 0; t < nthreads; t++) if (parts[t]) fclose(parts[t]);
    if (pbuf) for (int t = 0; t < nthreads; t++) free(pbuf[t]);
    free(parts); free(pbuf); free(psz);
    if (wk) for (int t = 0; t < nthreads; t++) free(wk[t].dbuf);
    free(wk); free(th);
    for (int b = 0; b < 2; b++) { free(bits[b]); free(ri[b]); }
    for (int w = 0; w <= MAX_WIDTH_OF_PWM; w++) free(potdiff[w]);
    free(R.hdr); free(R.seq); free(R.fa.line);
    free_motifs(motifs, nbuilt);
    return rc;
}

/* =========================================================================
   Genome mode. Each FASTA record is split at non-ACGT bases into ACGT runs; each run is cut into
   tiles of `tile` bases. A tile is scanned over tile + (max selected width - 1) bases, and a hit is
   kept only if its start lies in the tile's own `tile` bases, so every start position is scanned
   exactly once for every motif width. Hits: 0-based leftmost position of the motif window on the
   + strand coordinates (both strands), motif = index into the selected list, strand 0 = +, 1 = -.
   ========================================================================= */
typedef struct { uint32_t chrom; uint32_t start; uint16_t motif; uint8_t strand; uint8_t pad; float score; } GHit;
typedef struct { uint32_t chrom; uint32_t start; int span; int own; } Tile;
#define GBATCH 4096      /* tiles encoded per batch */
#define GBLOCK 64        /* tiles per work item */
#define TILE_MAX 32000   /* struct match uses short int positions/counts: tile + 31 must stay < 32767 */

typedef struct {
    Motif *motifs; int nm;
    uint64_t *bits; size_t bsw; Tile *tiles; int ntiles; int nblocks; int tile_cap;
    atomic_int *next_item;
    GHit *out; size_t n, cap; int err;
} GWork;

static void *genome_worker(void *arg)
{
    GWork *w = (GWork *)arg;
    struct match m;
    m.position = malloc(sizeof(short int) * ((size_t)w->tile_cap + 10));
    m.score = malloc(sizeof(double) * ((size_t)w->tile_cap + 10));
    if (!m.position || !m.score) { w->err = 1; free(m.position); free(m.score); return NULL; }
    int nitems = w->nm * w->nblocks;
    for (;;) {
        int item = atomic_fetch_add(w->next_item, 1);
        if (item >= nitems || w->err) break;
        int mi = item / w->nblocks, blk = item % w->nblocks;
        Motif *M = &w->motifs[mi];
        int t1 = (blk + 1) * GBLOCK; if (t1 > w->ntiles) t1 = w->ntiles;
        for (int t = blk * GBLOCK; t < t1; t++) {
            Tile *T = &w->tiles[t];
            if (T->span < M->width) continue;
            uint64_t *bs = w->bits + (size_t)t * w->bsw;
            for (int s = 0; s < 2; s++) {
                short int n = Findpwmmatch_from_bitstream(s ? &M->rc : &M->fwd, M->cutoff, bs, (size_t)T->span, &m,
                                                          use_lookahead ? (s ? &M->la_rc : &M->la_fwd) : NULL);
                for (int i = 1; i <= n; i++) {
                    int p = m.position[i];
                    if (p >= T->own) continue;          /* start belongs to the next tile */
                    if (w->n == w->cap) {
                        size_t nc = w->cap ? w->cap * 2 : 65536;
                        GHit *nb = realloc(w->out, nc * sizeof(GHit));
                        if (!nb) { w->err = 1; goto out; }
                        w->out = nb; w->cap = nc;
                    }
                    w->out[w->n++] = (GHit){ T->chrom, T->start + (uint32_t)p, (uint16_t)mi, (uint8_t)s, 0, (float)m.score[i] };
                }
            }
        }
    }
out:
    free(m.position); free(m.score);
    return NULL;
}

static int run_genome_batch(GWork *gw, pthread_t *th, int nthreads, int ntiles)
{
    atomic_int next_item;
    atomic_store(&next_item, 0);
    int nblocks = (ntiles + GBLOCK - 1) / GBLOCK;
    for (int t = 0; t < nthreads; t++) { gw[t].ntiles = ntiles; gw[t].nblocks = nblocks; gw[t].next_item = &next_item; }
    int started = start_threads(th, nthreads, genome_worker, gw, sizeof(GWork));
    if (started == 0) genome_worker(&gw[0]);
    for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
    for (int t = 0; t < nthreads; t++) if (gw[t].err) return -1;
    return 0;
}

/* mot_out [nm*3] as TSS mode. *hits_out = GHit array (*n_hits records), *names_out = record headers,
   one per line; free both with tss_free(). cnt_out [4] = records, bases, ACGT bases, tiles. */
int tss_scan_genome(const char *path, const int *sel, int nm, const double *cut_value, const int *cut_is_score,
                    int nthreads, int tile, double *mot_out,
                    void **hits_out, size_t *n_hits, char **names_out, size_t *names_bytes, long *cnt_out)
{
    if (nm < 1 || nm > 65535 || nthreads < 1 || tile < 1 || tile > TILE_MAX) return -2;
    *hits_out = NULL; *n_hits = 0; *names_out = NULL; *names_bytes = 0;
    GenerateMask();

    int rc = 0, nbuilt = 0, maxw = 0;
    Fasta fa = {0}; char *hdr = NULL, *seq = NULL, *tmp = NULL; size_t hcap = 0, scap = 0, slen = 0;
    FILE *names = NULL; char *nbuf = NULL; size_t nsz = 0;
    uint64_t *bits = NULL; Tile *tiles = NULL; pthread_t *th = NULL; GWork *gw = NULL;
    long nrec = 0, nbases = 0, nacgt = 0, ntiles_total = 0;

    Motif *motifs = calloc(nm, sizeof(Motif));
    if (!motifs) return -1;
    rc = build_motifs(motifs, sel, nm, cut_value, cut_is_score, NULL, &nbuilt);
    if (rc) goto done;
    for (int k = 0; k < nm; k++) if (motifs[k].width > maxw) maxw = motifs[k].width;

    int tile_cap = tile + maxw - 1;                    /* bases scanned per tile */
    size_t bsw = (2 * (size_t)tile_cap + 63) / 64 + 1; /* +1: encode_dna_sequence writes one extra zero word */
    bits = malloc(sizeof(uint64_t) * bsw * GBATCH);
    tiles = malloc(sizeof(Tile) * GBATCH);
    tmp = malloc((size_t)tile_cap + 1);
    th = malloc(sizeof(pthread_t) * nthreads);
    gw = calloc(nthreads, sizeof(GWork));
    names = open_memstream(&nbuf, &nsz);
    if (!bits || !tiles || !tmp || !th || !gw || !names) { rc = -1; goto done; }
    for (int t = 0; t < nthreads; t++) {
        gw[t].motifs = motifs; gw[t].nm = nm; gw[t].bits = bits; gw[t].bsw = bsw;
        gw[t].tiles = tiles; gw[t].tile_cap = tile_cap;
    }

    fa.f = fopen(path, "r");
    if (!fa.f) { rc = -10; goto done; }

    int nt = 0;
    while (fasta_next(&fa, &hdr, &hcap, &seq, &scap, &slen)) {
        uint32_t chrom = (uint32_t)nrec++;
        fprintf(names, "%s\n", hdr);
        nbases += (long)slen;
        if (slen > UINT32_MAX) { rc = -6; goto done; }
        size_t i = 0;
        while (i < slen) {
            while (i < slen && encode_base(seq[i]) == UINT64_MAX) i++;
            size_t a = i;
            while (i < slen && encode_base(seq[i]) != UINT64_MAX) i++;
            size_t b = i;                                  /* ACGT run [a, b) */
            nacgt += (long)(b - a);
            for (size_t ts = a; ts < b; ts += (size_t)tile) {
                size_t span = b - ts < (size_t)tile_cap ? b - ts : (size_t)tile_cap;
                size_t own = b - ts < (size_t)tile ? b - ts : (size_t)tile;
                memcpy(tmp, seq + ts, span); tmp[span] = '\0';
                size_t bl;
                encode_dna_sequence(tmp, bits + (size_t)nt * bsw, &bl);   /* run contains only ACGT */
                tiles[nt] = (Tile){ chrom, (uint32_t)ts, (int)span, (int)own };
                nt++; ntiles_total++;
                if (nt == GBATCH) { if (run_genome_batch(gw, th, nthreads, nt)) { rc = -1; goto done; } nt = 0; }
            }
        }
    }
    if (nt > 0 && run_genome_batch(gw, th, nthreads, nt)) { rc = -1; goto done; }

    /* concatenate per-thread hits */
    size_t tot = 0;
    for (int t = 0; t < nthreads; t++) tot += gw[t].n;
    GHit *all = malloc(tot ? tot * sizeof(GHit) : 1);
    if (!all) { rc = -1; goto done; }
    size_t off = 0;
    for (int t = 0; t < nthreads; t++) { if (gw[t].n) memcpy(all + off, gw[t].out, gw[t].n * sizeof(GHit)); off += gw[t].n; }
    *hits_out = all; *n_hits = tot;
    fclose(names); names = NULL;
    *names_out = nbuf; *names_bytes = nsz; nbuf = NULL;
    for (int k = 0; k < nm; k++) {
        mot_out[k * 3 + 0] = motifs[k].minscore; mot_out[k * 3 + 1] = motifs[k].maxscore; mot_out[k * 3 + 2] = motifs[k].cutoff;
    }
    cnt_out[0] = nrec; cnt_out[1] = nbases; cnt_out[2] = nacgt; cnt_out[3] = ntiles_total;

done:
    if (fa.f) fclose(fa.f);
    if (names) fclose(names);
    free(nbuf); free(fa.line); free(hdr); free(seq); free(tmp);
    if (gw) for (int t = 0; t < nthreads; t++) free(gw[t].out);
    free(gw); free(th); free(bits); free(tiles);
    free_motifs(motifs, nbuilt);
    return rc;
}
