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
#include <limits.h>   /* ADDED: INT_MAX (extend.c); glibc includes it indirectly, macOS does not */
#include "tss_motif_heatmap_v2.c"
#include "seqio.c"

#define NMOTIFS_ALL ((int)INLINED_MOTIFS_COUNT)

/* ---------------- small accessors ---------------- */
/* ADDED: motifs registered at run time (a user's own matrices), indexed after the inlined database, so the
   same C scanner serves them; same layout as InlinedMotif but writable. */
typedef struct { const char *name; short int width; double matrix[4][128]; } TssExtraMotif;
static TssExtraMotif *tss_extra = NULL;
static char **tss_extra_names = NULL;
static int tss_extra_n = 0;

void tss_motifs_clear_extra(void)
{
    for (int i = 0; i < tss_extra_n; i++) free(tss_extra_names[i]);
    free(tss_extra_names); free(tss_extra);
    tss_extra_names = NULL; tss_extra = NULL; tss_extra_n = 0;
}

/* names: n NUL-terminated strings one after another; mats: n x 4 x width[i] counts or frequencies */
int tss_motifs_set_extra(int n, const int *widths, const char *names, const double *mats)
{
    tss_motifs_clear_extra();
    if (n <= 0) return 0;
    tss_extra = calloc((size_t)n, sizeof *tss_extra);
    tss_extra_names = calloc((size_t)n, sizeof *tss_extra_names);
    if (!tss_extra || !tss_extra_names) { tss_motifs_clear_extra(); return -1; }
    const double *src = mats;
    const char *nm = names;
    for (int i = 0; i < n; i++) {
        int w = widths[i];
        if (w < 1 || w > 128) { tss_motifs_clear_extra(); return -2; }
        tss_extra_names[i] = strdup(nm);
        if (!tss_extra_names[i]) { tss_motifs_clear_extra(); return -1; }
        nm += strlen(nm) + 1;
        tss_extra[i].name = tss_extra_names[i];
        tss_extra[i].width = (short int)w;
        for (int b = 0; b < 4; b++) for (int j = 0; j < w; j++) tss_extra[i].matrix[b][j] = *src++;
        tss_extra_n = i + 1;
    }
    return tss_extra_n;
}

int tss_motifs_extra_count(void) { return tss_extra_n; }
int tss_motifs_total_count(void) { return NMOTIFS_ALL + tss_extra_n; }

static const InlinedMotif *tss_motif_entry(int i)   /* ADDED: database, then the registered matrices */
{
    if (i < 0 || i >= NMOTIFS_ALL + tss_extra_n) return NULL;
    return i < NMOTIFS_ALL ? &INLINED_MOTIFS[i] : (const InlinedMotif *)&tss_extra[i - NMOTIFS_ALL];
}

int tss_n_motifs(void) { return NMOTIFS_ALL; }
const char *tss_motif_name(int k) { const InlinedMotif *m = tss_motif_entry(k); return m ? m->name : NULL; }
int tss_motif_width(int k) { const InlinedMotif *m = tss_motif_entry(k); return m ? m->width : -1; }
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
        const InlinedMotif *im = tss_motif_entry(sel[k]);   /* CHANGED: database or registered matrix */
        if (!im) return -3;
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
    R.fa.f = open_text_stream(path);   /* plain or gzipped */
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

/* ---------------- region mask (BED intervals prepared in Python) ----------------
   nchrom < 0: no mask, every record is used whole. Otherwise names_blob holds nchrom '\0'-terminated
   chromosome names sorted by strcmp; intervals of chromosome c are [st[j], en[j]) for j in off[c]..off[c+1]-1,
   sorted, non-overlapping, 0-based. A FASTA record is matched by the first word of its header; records with
   no intervals are not used. found[c] is set to 1 when chromosome c is seen in the FASTA.
   invert = 1: the intervals are EXCLUDED instead (used are the gaps between them; records whose chromosome
   is not listed are used whole). */
typedef struct { int n, inv; const char **names; const int64_t *off, *st, *en; int *found; } Regions;

static int regions_init(Regions *R, const char *blob, int nchrom, const int64_t *off, const int64_t *st,
                        const int64_t *en, int *found, int invert)
{
    R->n = nchrom; R->inv = invert; R->names = NULL; R->off = off; R->st = st; R->en = en; R->found = found;
    if (nchrom <= 0) return 0;
    R->names = malloc(sizeof(char *) * nchrom);
    if (!R->names) return -1;
    for (int c = 0; c < nchrom; c++) { R->names[c] = blob; blob += strlen(blob) + 1; }
    return 0;
}

/* -2 = no mask (use whole record), -1 = record not in mask, else chromosome index */
static int regions_lookup(const Regions *R, const char *hdr)
{
    if (R->n < 0) return -2;
    char key[1024]; size_t n = 0;
    while (hdr[n] && !isspace((unsigned char)hdr[n]) && n < sizeof key - 1) { key[n] = hdr[n]; n++; }
    key[n] = '\0';
    int lo = 0, hi = R->n - 1;
    while (lo <= hi) {
        int mid = (lo + hi) / 2, c = strcmp(key, R->names[mid]);
        if (c == 0) { R->found[mid] = 1; return mid; }
        if (c < 0) hi = mid - 1; else lo = mid + 1;
    }
    return R->inv ? -2 : -1;
}

/* number of ranges for a record and range j clipped to [0, slen) */
static int64_t regions_count(const Regions *R, int ci)
{
    if (ci == -2) return 1;
    if (ci < 0) return 0;
    return R->off[ci + 1] - R->off[ci] + (R->inv ? 1 : 0);
}
static void regions_range(const Regions *R, int ci, int64_t j, size_t slen, size_t *lo, size_t *hi)
{
    if (ci == -2) { *lo = 0; *hi = slen; return; }
    int64_t s, e, b = R->off[ci], n = R->off[ci + 1] - b;
    if (R->inv) { s = j == 0 ? 0 : R->en[b + j - 1]; e = j == n ? (int64_t)slen : R->st[b + j]; }
    else { s = R->st[b + j]; e = R->en[b + j]; }
    if (s < 0) s = 0;
    if (e > (int64_t)slen) e = (int64_t)slen;
    if (e < s) e = s;
    *lo = (size_t)s; *hi = (size_t)e;
}

/* mot_out [nm*3] as TSS mode. *hits_out = GHit array (*n_hits records), *names_out = record headers,
   one per line; free both with tss_free(). cnt_out [5] = records, bases, ACGT bases scanned, tiles,
   records not in mask. Mask (optional, see Regions): only motif windows lying entirely inside an interval. */
int tss_scan_genome(const char *path, const int *sel, int nm, const double *cut_value, const int *cut_is_score,
                    int nthreads, int tile, double *mot_out,
                    void **hits_out, size_t *n_hits, char **names_out, size_t *names_bytes, long *cnt_out,
                    const char *reg_names, int reg_n, const int64_t *reg_off, const int64_t *reg_st,
                    const int64_t *reg_en, int *reg_found, int reg_invert)
{
    if (nm < 1 || nm > 65535 || nthreads < 1 || tile < 1 || tile > TILE_MAX) return -2;
    *hits_out = NULL; *n_hits = 0; *names_out = NULL; *names_bytes = 0;
    GenerateMask();

    int rc = 0, nbuilt = 0, maxw = 0;
    SeqIn fa = {0}; char *hdr = NULL, *seq = NULL, *tmp = NULL; size_t hcap = 0, scap = 0, slen = 0;
    FILE *names = NULL; char *nbuf = NULL; size_t nsz = 0;
    uint64_t *bits = NULL; Tile *tiles = NULL; pthread_t *th = NULL; GWork *gw = NULL;
    long nrec = 0, nbases = 0, nacgt = 0, ntiles_total = 0, nnoreg = 0;
    Regions R;
    if (regions_init(&R, reg_names, reg_n, reg_off, reg_st, reg_en, reg_found, reg_invert)) return -1;

    Motif *motifs = calloc(nm, sizeof(Motif));
    if (!motifs) { free(R.names); return -1; }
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

    if (seqin_open(&fa, path)) { rc = -10; goto done; }

    int nt = 0;
    while (seqin_next(&fa, &hdr, &hcap, &seq, &scap, &slen)) {
        uint32_t chrom = (uint32_t)nrec++;
        fprintf(names, "%s\n", hdr);
        nbases += (long)slen;
        if (slen > UINT32_MAX) { rc = -6; goto done; }
        int ci = regions_lookup(&R, hdr);
        if (ci == -1) nnoreg++;
        for (int64_t rj = 0; rj < regions_count(&R, ci); rj++) {   /* whole record, or each mask interval */
        size_t lo, hi;
        regions_range(&R, ci, rj, slen, &lo, &hi);
        size_t i = lo;
        while (i < hi) {
            while (i < hi && encode_base(seq[i]) == UINT64_MAX) i++;
            size_t a = i;
            while (i < hi && encode_base(seq[i]) != UINT64_MAX) i++;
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
        }   /* end of mask intervals */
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
    cnt_out[0] = nrec; cnt_out[1] = nbases; cnt_out[2] = nacgt; cnt_out[3] = ntiles_total; cnt_out[4] = nnoreg;

done:
    free(R.names);
    seqin_close(&fa);
    if (names) fclose(names);
    free(nbuf); free(hdr); free(seq); free(tmp);
    if (gw) for (int t = 0; t < nthreads; t++) free(gw[t].out);
    free(gw); free(th); free(bits); free(tiles);
    free_motifs(motifs, nbuilt);
    return rc;
}

/* =========================================================================
   K-mer counting (gapped and ungapped). count_kmers() and reverse_complement_bitstream() are copied
   unchanged from localmax-motif.c (lines 1554-1690). New code below them only cuts the input into
   tiles and runs them in threads:
   - each FASTA record is split at non-ACGT bases (split mode) or skipped if it has any (skip mode, as in
     localmax-motif), lowercase is uppercased;
   - an ACGT run is cut into tiles of `tile` k-mer start positions; a tile holds tile + span - 1 bases
     (span = kmer_length + gap_length), so consecutive tiles share span - 1 bases and every start position
     is counted exactly once;
   - both strands: the tile's bitstream is reverse-complemented and counted again (as localmax-motif).
   ========================================================================= */
/* ===== copied unchanged from localmax-motif.c lines 1554-1690 ===== */
short int reverse_complement_bitstream(uint64_t *bitstream, uint64_t *temp_bitstream,
                                     size_t sequence_length) {
    
    size_t bitstream_length = (2 * sequence_length + 63) / 64;
    
    // Copy input to temp_bitstream first
    for(int i = 0; i < bitstream_length; i++) temp_bitstream[i] = bitstream[i];
 
    // printf("\nInput:\n"); for (size_t i = 0; i < bitstream_length; i++) {print_bitstream_as_dna(bitstream, i, sequence_length);}
    
    // Clear original bitstream for reverse complement
    memset(bitstream, 0, bitstream_length * sizeof(uint64_t));
    
    // Process each base pair (2 bits)
    for (size_t i = 0; i < sequence_length; i++) {
        // Find block and position in input (temp_bitstream)
        size_t in_block = (sequence_length - 1 - i) * 2 / 64;
        size_t in_offset = ((sequence_length - 1 - i) * 2) % 64;
        
        // Get 2 bits from temp_bitstream
        uint64_t base = (temp_bitstream[in_block] >> in_offset) & 0x3;
        
        // Complement the base (00->11, 01->10, 10->01, 11->00)
        base = (~base) & 0x3;
        
        // Calculate output position in original bitstream
        size_t out_block = i * 2 / 64;
        size_t out_offset = (i * 2) % 64;
        
        // Write to original bitstream
        bitstream[out_block] |= (base << out_offset);
    }
    
    //printf("\nOutput:\n"); for (size_t i = 0; i < bitstream_length; i++) {print_bitstream_as_dna(bitstream, i, sequence_length);}
    
    return 1;
}

void count_kmers(uint64_t *results, uint64_t *bitstream, size_t sequence_length, size_t kmer_length, size_t gap_position, size_t gap_length) {
    uint64_t main_reg = 0;
    uint64_t source_reg = 0;
    const int shift_amount = 2;
    size_t total_kmers = sequence_length - kmer_length + 1 - gap_length;
    size_t counted_kmers = 0;
    size_t incoming_bits;
    size_t last_source_block_moved = 0;
    uint64_t kmer;
    size_t current_block = 0;
    // char* kmer_str = (char*)malloc(kmer_length + MAX_GAP_LENGTH + 1);
    // kmer_str[kmer_length] = '\0';
    
    // printf("DEBUG: Starting kmer counting, expecting %zu kmers\n", total_kmers);
    
    size_t bitstream_length = (sequence_length * 2 + 63) / 64;

    uint64_t *current_bitstream = bitstream;

    // Load initial blocks
    if (bitstream_length > 0) {
        main_reg = *current_bitstream++;
        bitstream_length--;
        // printf("DEBUG: Loaded block %zu to main: %016lx\n", current_block++, main_reg);
    }
    if (bitstream_length > 0) {
        source_reg = *current_bitstream++;
        bitstream_length--;
        // printf("DEBUG: Loaded block %zu to source: %016lx\n", current_block++, source_reg);
    }

    size_t total_blocks = (sequence_length + 31) / 32;  // How many blocks we should have
    size_t total_number_of_blocks_left_to_move_to_source = total_blocks - 2;
    size_t remaining_bits_in_main = 64; // counts bits left in source and finally main reg

//asm("kmer_count_loop_start:");
    while (counted_kmers < total_kmers) {
        // printf("\nDEBUG: --- Iteration %zu ---\n", counted_kmers);
        // printf("main_reg: %016lx, source_reg: %016lx\n", main_reg, source_reg);
        // printf("remaining_bits_in_main: %zu\n", remaining_bits_in_main);

        // Extract and count kmer
        if (gap_length == 0) {
            kmer = main_reg & ((1ULL << (2 * kmer_length)) - 1);
        } else {
            uint64_t mask = (1ULL << (2 * (kmer_length - gap_position))) - 1;
            kmer = ((main_reg & mask) ^
                   ((main_reg >> (2 * gap_length)) & ~mask)) &
                   ((1ULL << (2 * kmer_length)) - 1);
        }

        // decode_kmer(kmer, kmer_length, gap_position, gap_length, kmer_str);
        // printf("DEBUG: Kmer %zu = %s from block %zu\n", counted_kmers, kmer_str, current_block - 1);
                             
        results[kmer]++;
        results[1ULL << (2 * kmer_length)]++;  // Increment total at the end of the array
        counted_kmers++;

        // Shift bits
        uint64_t new_bits = (source_reg & 0x3) << (64 - shift_amount);
        // printf("DEBUG: new_bits: %016lx\n", new_bits);

        #ifdef __x86_64__
        asm volatile (
            "shrdq $2, %1, %0"
            : "+r" (main_reg)
            : "r" (source_reg)
            : "cc"
        );
        #else
        main_reg = (main_reg >> shift_amount) | new_bits;
        #endif

        source_reg >>= shift_amount;
        remaining_bits_in_main -= 2;

        // printf("DEBUG: After shift - main_reg: %016lx, source_reg: %016lx, blocks remaining:%li\n", main_reg, source_reg, total_number_of_blocks_remaining);

        if (last_source_block_moved == 0 && remaining_bits_in_main == 0 && total_number_of_blocks_left_to_move_to_source == 0) {
            remaining_bits_in_main = (sequence_length % 32) * 2;
            last_source_block_moved = 1;
            // printf("DEBUG: last block in source. Remaining blocks, bits %li, %li\n", total_number_of_blocks_left_to_move_to_source, remaining_bits_in_main);
        }
        
        // Critical part: loading next block
        if (last_source_block_moved == 0 && remaining_bits_in_main == 0 && total_number_of_blocks_left_to_move_to_source > 0) {
                source_reg = *current_bitstream++;
                total_number_of_blocks_left_to_move_to_source--;
                remaining_bits_in_main = 64;
                current_block++;
                // printf("DEBUG: new block moved to source. Remaining blocks %li, %li\n", total_number_of_blocks_left_to_move_to_source, remaining_bits_in_main);
            }

    }
//asm("kmer_count_loop_end:");
    
    // free(kmer_str);
    // printf("DEBUG: Counted %zu kmers\n", counted_kmers);
}
/* ===== end of copied code ===== */

typedef struct { size_t off; size_t len; } KTile;
typedef struct {
    const char *buf; const KTile *tiles; int ntiles; atomic_int *next;
    int k, gp, gl, strands; uint64_t *res; uint64_t *bs, *tmp;
} KWork;

static void *kmer_worker(void *arg)
{
    KWork *w = (KWork *)arg;
    for (;;) {
        int t = atomic_fetch_add(w->next, 1);
        if (t >= w->ntiles) break;
        const KTile *T = &w->tiles[t];
        size_t bl;
        encode_dna_sequence(w->buf + T->off, w->bs, &bl);            /* tile contains only ACGT */
        for (int s = 0; s < w->strands; s++) {
            count_kmers(w->res, w->bs, T->len, (size_t)w->k, (size_t)w->gp, (size_t)w->gl);
            if (s == 0 && w->strands == 2) reverse_complement_bitstream(w->bs, w->tmp, T->len);
        }
    }
    return NULL;
}

static void run_kmer_batch(KWork *kw, pthread_t *th, int nthreads, int ntiles)
{
    atomic_int next;
    atomic_store(&next, 0);
    for (int t = 0; t < nthreads; t++) { kw[t].ntiles = ntiles; kw[t].next = &next; }
    int started = start_threads(th, nthreads, kmer_worker, kw, sizeof(KWork));
    if (started == 0) kmer_worker(&kw[0]);
    for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
}

#define KBATCH_BYTES (64u << 20)   /* sequence bytes per batch */
#define KBATCH_TILES (1 << 20)

/* out: zeroed array of 4^k + 1 counts (last element = total, as in localmax-motif). cnt_out [7] = records,
   bases, ACGT bases used, tiles, records/intervals skipped (skip mode), runs shorter than the k-mer span,
   records not in mask. Mask (optional, see Regions): only k-mers lying entirely inside an interval.
   Returns 0, -1 memory, -2 bad arguments, -10 cannot open file. */
int tss_count_kmers(const char *path, int k, int gap_position, int gap_length, int strands, int skip_nonacgt,
                    int nthreads, int tile, uint64_t *out, long *cnt_out,
                    const char *reg_names, int reg_n, const int64_t *reg_off, const int64_t *reg_st,
                    const int64_t *reg_en, int *reg_found, int reg_invert)
{
    int span = k + gap_length;
    if (k < 1 || gap_length < 0 || span > 32 || (strands != 1 && strands != 2) || nthreads < 1 || tile < 1) return -2;
    if (gap_length == 0 && gap_position != 0) return -2;
    if (gap_length > 0 && (gap_position < 1 || gap_position > k - 1)) return -2;
    GenerateMask();

    int rc = 0;
    size_t nk = (size_t)1 << (2 * k), maxlen = (size_t)tile + span - 1;
    size_t bsw = (2 * maxlen + 63) / 64 + 2;
    SeqIn fa = {0}; char *hdr = NULL, *seq = NULL; size_t hcap = 0, scap = 0, slen = 0;
    char *buf = malloc(KBATCH_BYTES > maxlen + 1 ? KBATCH_BYTES : maxlen + 1);
    size_t bufcap = KBATCH_BYTES > maxlen + 1 ? KBATCH_BYTES : maxlen + 1;
    KTile *tiles = malloc(sizeof(KTile) * KBATCH_TILES);
    pthread_t *th = malloc(sizeof(pthread_t) * nthreads);
    KWork *kw = calloc(nthreads, sizeof(KWork));
    long nrec = 0, nbases = 0, nacgt = 0, ntiles_total = 0, nskipped = 0, nshort = 0, nnoreg = 0;
    Regions R;
    if (regions_init(&R, reg_names, reg_n, reg_off, reg_st, reg_en, reg_found, reg_invert)) rc = -1;
    if (!buf || !tiles || !th || !kw || rc) { rc = -1; goto done; }
    for (int t = 0; t < nthreads; t++) {
        kw[t].buf = buf; kw[t].tiles = tiles; kw[t].k = k; kw[t].gp = gap_position; kw[t].gl = gap_length;
        kw[t].strands = strands;
        kw[t].res = t == 0 ? out : calloc(nk + 1, sizeof(uint64_t));
        kw[t].bs = calloc(bsw, sizeof(uint64_t)); kw[t].tmp = calloc(bsw, sizeof(uint64_t));
        if (!kw[t].res || !kw[t].bs || !kw[t].tmp) { rc = -1; goto done; }
    }
    if (seqin_open(&fa, path)) { rc = -10; goto done; }

    size_t used = 0; int nt = 0;
    while (seqin_next(&fa, &hdr, &hcap, &seq, &scap, &slen)) {
        nrec++; nbases += (long)slen;
        int ci = regions_lookup(&R, hdr);
        if (ci == -1) nnoreg++;
        for (int64_t rj = 0; rj < regions_count(&R, ci); rj++) {   /* whole record, or each mask interval */
        size_t lo, hi;
        regions_range(&R, ci, rj, slen, &lo, &hi);
        if (skip_nonacgt) {   /* skip mode: the whole record (or interval) is dropped if it has any non-ACGT */
            size_t j = lo; while (j < hi && encode_base(seq[j]) != UINT64_MAX) j++;
            if (j < hi) { nskipped++; continue; }
        }
        size_t i = lo;
        while (i < hi) {
            while (i < hi && encode_base(seq[i]) == UINT64_MAX) i++;
            size_t a = i;
            while (i < hi && encode_base(seq[i]) != UINT64_MAX) i++;
            size_t b = i;                                         /* ACGT run [a, b) */
            if (b - a < (size_t)span) { if (b > a) nshort++; continue; }
            nacgt += (long)(b - a);
            for (size_t ts = a; ts + span <= b; ts += (size_t)tile) {
                size_t len = b - ts < maxlen ? b - ts : maxlen;   /* starts ts .. ts + len - span */
                if (used + len + 1 > bufcap || nt == KBATCH_TILES) { run_kmer_batch(kw, th, nthreads, nt); used = 0; nt = 0; }
                memcpy(buf + used, seq + ts, len); buf[used + len] = '\0';
                tiles[nt].off = used; tiles[nt].len = len; nt++; ntiles_total++;
                used += len + 1;
            }
        }
        }   /* end of mask intervals */
    }
    if (nt > 0) run_kmer_batch(kw, th, nthreads, nt);
    for (int t = 1; t < nthreads; t++)
        for (size_t x = 0; x <= nk; x++) out[x] += kw[t].res[x];
    cnt_out[0] = nrec; cnt_out[1] = nbases; cnt_out[2] = nacgt; cnt_out[3] = ntiles_total;
    cnt_out[4] = nskipped; cnt_out[5] = nshort; cnt_out[6] = nnoreg;

done:
    free(R.names);
    seqin_close(&fa);
    free(hdr); free(seq); free(buf); free(tiles); free(th);
    if (kw) for (int t = 0; t < nthreads; t++) { if (t > 0) free(kw[t].res); free(kw[t].bs); free(kw[t].tmp); }
    free(kw);
    return rc;
}

#include "seeds.c"
#include "extend.c"
#include "motif.c"

void tss_set_softmask(int on) { seq_softmask = on ? 1 : 0; }   /* lowercase bases read as N */
int tss_get_softmask(void) { return seq_softmask; }
#include "bgmatch.c"
#include "bestmatch.c"
#include "keepfeat.c"   /* ADDED: keep_features (genint -keepfeatures) */
#include "prominence.c"  /* ADDED: topographical prominence of k-mer local maxima */
#include "shoulder.c"    /* ADDED: shoulders of a dominant k-mer */
#include "orient.c"      /* ADDED: one pass for many wildcard patterns (palindrome orientation) */
