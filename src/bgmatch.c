//
// bgmatch.c — composition-matched background windows (gc_matched_background), included by tss_lib.c.
//   tss_fasta_index      record names and lengths of a FASTA file
//   tss_window_stats     ACGT count, GC fraction, CpG per base and strand-collapsed dinucleotide frequencies
//                        of windows (one pass over the genome; soft mask via seq_softmask)
//   tss_bg_match         greedy matching of signal windows to candidate windows (same GC/CpG bin, or nearest
//                        dinucleotide composition among neighbouring bins), widening ring by ring
// The Python reference with identical semantics is tests/bg_reference.py.
//

typedef struct { char **names; int64_t *lens; int64_t n, cap; } FastaIndex;

void *tss_fasta_index(const char *path, int *err)
{
    *err = 0;
    SeqIn in = {0};
    if (seqin_open(&in, path)) { *err = -10; return NULL; }
    FastaIndex *ix = calloc(1, sizeof *ix);
    char *hdr = NULL, *seq = NULL; size_t hcap = 0, scap = 0, slen = 0;
    while (ix && seqin_next(&in, &hdr, &hcap, &seq, &scap, &slen)) {
        if (ix->n == ix->cap) {
            int64_t nc = ix->cap ? ix->cap * 2 : 256;
            char **nn = realloc(ix->names, sizeof(char *) * nc); int64_t *nl = nn ? realloc(ix->lens, sizeof(int64_t) * nc) : NULL;
            if (nn) ix->names = nn;
            if (!nn || !nl) { *err = -1; break; }
            ix->lens = nl; ix->cap = nc;
        }
        ix->names[ix->n] = strdup(hdr);
        ix->lens[ix->n++] = (int64_t)slen;
    }
    seqin_close(&in); free(hdr); free(seq);
    if (!ix) *err = -1;
    return ix;
}
int64_t tss_fasta_index_n(void *h) { return ((FastaIndex *)h)->n; }
const char *tss_fasta_index_name(void *h, int64_t i) { return ((FastaIndex *)h)->names[i]; }
int64_t tss_fasta_index_len(void *h, int64_t i) { return ((FastaIndex *)h)->lens[i]; }
void tss_fasta_index_free(void *h)
{
    FastaIndex *ix = h;
    if (!ix) return;
    for (int64_t i = 0; i < ix->n; i++) free(ix->names[i]);
    free(ix->names); free(ix->lens); free(ix);
}

/* strand-collapsed dinucleotide class (0..9) of first*4+second, as tss_motif/background.py _DI_CLASS */
static int bg_di_class[16];
static void bg_init_classes(void)
{
    int k = 0;
    for (int d = 0; d < 16; d++) bg_di_class[d] = -1;
    for (int d = 0; d < 16; d++) {
        int rc = (3 - d % 4) * 4 + (3 - d / 4);
        if (bg_di_class[d] < 0) { bg_di_class[d] = bg_di_class[rc] = k; k++; }
    }
}

static inline int bg_code(char c)
{
    switch (c) { case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return 4; }
}

/* windows sorted by record index (wrec ascending); outputs per window. Windows beyond the record end are
   clipped by the caller. dinuc: also out_di[nw][10]. */
int tss_window_stats(const char *path, const int32_t *wrec, const int64_t *wst, const int64_t *wen, int64_t nw,
                     int dinuc, int64_t *out_acgt, double *out_gc, double *out_cpg, double *out_di)
{
    bg_init_classes();
    SeqIn in = {0};
    if (seqin_open(&in, path)) return -10;
    char *hdr = NULL, *seq = NULL; size_t hcap = 0, scap = 0, slen = 0;
    unsigned char *c = NULL; size_t ccap = 0;
    int64_t rec = -1, w = 0;
    while (w < nw && seqin_next(&in, &hdr, &hcap, &seq, &scap, &slen)) {
        rec++;
        if (wrec[w] != rec) continue;
        if (slen + 1 > ccap) {
            unsigned char *nc = realloc(c, slen + 1);
            if (!nc) { free(c); free(hdr); free(seq); seqin_close(&in); return -1; }
            c = nc; ccap = slen + 1;
        }
        for (size_t i = 0; i < slen; i++) c[i] = (unsigned char)bg_code(seq[i]);
        for (; w < nw && wrec[w] == rec; w++) {
            int64_t st = wst[w], en = wen[w], a = 0, g = 0, p = 0;
            double di[10] = {0};
            for (int64_t i = st; i < en; i++) {
                int x = c[i];
                if (x < 4) { a++; if (x == 1 || x == 2) g++; }
            }
            for (int64_t i = st; i < en - 1; i++) {
                int x = c[i], y = c[i + 1];
                if (x == 1 && y == 2) p++;
                if (dinuc && x < 4 && y < 4) di[bg_di_class[x * 4 + y]] += 1;
            }
            double am = a > 1 ? (double)a : 1.0;
            out_acgt[w] = a; out_gc[w] = (double)g / am; out_cpg[w] = (double)p / am;
            if (dinuc) {
                double t = 0;
                for (int k = 0; k < 10; k++) t += di[k];
                double tm = t > 1 ? t : 1.0;
                for (int k = 0; k < 10; k++) out_di[w * 10 + k] = di[k] / tm;
            }
        }
    }
    free(c); free(hdr); free(seq); seqin_close(&in);
    return w == nw ? 0 : -3;            /* -3: a window's record was not found in the file */
}

/* ---------------------------------------------------------------- matching */
typedef struct {
    const int64_t *keys, *b0, *b1, *off, *items; int64_t nb; int64_t *cur;
} BgBins;

static int64_t bg_find(const BgBins *B, int64_t key)
{
    int64_t lo = 0, hi = B->nb - 1;
    while (lo <= hi) {
        int64_t m = (lo + hi) / 2;
        if (B->keys[m] == key) return m;
        if (B->keys[m] < key) lo = m + 1; else hi = m - 1;
    }
    return -1;
}

/* up to lim unused items of bin j from its cursor (cursor first skips leading used items) */
static int64_t bg_pool_bin(BgBins *B, int64_t j, const char *used, int64_t lim, int64_t *pool, int64_t np)
{
    int64_t a = B->off[j], e = B->off[j + 1], c0 = B->cur[j];
    while (a + c0 < e && used[B->items[a + c0]]) c0++;
    B->cur[j] = c0;
    for (int64_t i = a + c0; i < e && i < a + c0 + lim; i++)
        if (!used[B->items[i]]) pool[np++] = B->items[i];
    return np;
}

/* pool entries sorted by (distance, pool position); first k returned in sel */
typedef struct { double d; int64_t pos; } BgD;
static int bg_cmp(const void *x, const void *y)
{
    const BgD *a = x, *b = y;
    if (a->d < b->d) return -1;
    if (a->d > b->d) return 1;
    return (a->pos > b->pos) - (a->pos < b->pos);
}

/* no fused multiply-add (FMA), so distances round as in the Python reference: gcc attribute + one operation per
   statement (clang contracts only within a statement) */
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
static double bg_dist(int dinuc, const double *cf, const double *cg, int64_t i, const double *sf, const double *sg,
                      double gb, double pb)
{
    double d = 0;
    if (dinuc) {
        for (int k = 0; k < 10; k++) { double x = cf[i * 10 + k] - sf[k]; double s = x * x; d = d + s; }
    } else {
        double x = (cg[i * 2] - sg[0]) / gb, y = (cg[i * 2 + 1] - sg[1]) / pb;
        double sx = x * x, sy = y * y;
        d = sx + sy;
    }
    return d;
}

/* returns number chosen (chosen_out holds candidate indices, region by region in processing order) */
int64_t tss_bg_match(int dinuc, int64_t ncand, const double *cfeat, const double *cgc,
                     int64_t nsig, const double *sfeat, const double *sgc, const int64_t *order,
                     int64_t nb, const int64_t *keys, const int64_t *b0, const int64_t *b1, const int64_t *off,
                     const int64_t *items, double gc_bin, double cpg_bin, int per_region, int pool_per_bin,
                     int64_t *chosen_out, int64_t *stats_out)
{
    char *used = calloc(ncand ? ncand : 1, 1);
    int64_t *cur = calloc(nb ? nb : 1, sizeof(int64_t));
    int64_t poolcap = 1024, *pool = malloc(sizeof(int64_t) * poolcap);
    BgD *dd = malloc(sizeof(BgD) * poolcap);
    if (!used || !cur || !pool || !dd) { free(used); free(cur); free(pool); free(dd); return -1; }
    BgBins B = { keys, b0, b1, off, items, nb, cur };
    int64_t mn0 = 0, mx0 = 0, mn1 = 0, mx1 = 0;
    for (int64_t j = 0; j < nb; j++) {
        if (j == 0 || b0[j] < mn0) mn0 = b0[j];
        if (j == 0 || b0[j] > mx0) mx0 = b0[j];
        if (j == 0 || b1[j] < mn1) mn1 = b1[j];
        if (j == 0 || b1[j] > mx1) mx1 = b1[j];
    }
    int64_t nch = 0, same = 0, unmatched = 0, widened = 0;
#define BG_GROW(n) do { if ((n) > poolcap) { while ((n) > poolcap) poolcap *= 2; \
        int64_t *np_ = realloc(pool, sizeof(int64_t) * poolcap); BgD *nd_ = np_ ? realloc(dd, sizeof(BgD) * poolcap) : NULL; \
        if (np_) pool = np_; if (!np_ || !nd_) { nch = -1; goto done; } dd = nd_; } } while (0)
    for (int64_t q = 0; q < nsig; q++) {
        int64_t k = order[q];
        const double *sg = sgc + k * 2, *sf = sfeat ? sfeat + k * 10 : NULL;
        int64_t kb0 = (int64_t)floor(sg[0] / gc_bin), kb1 = (int64_t)floor(sg[1] / cpg_bin);
        int got = 0;
        if (!dinuc) {                                   /* same bin, random order */
            int64_t j = bg_find(&B, kb0 * 1000003 + kb1);
            if (j >= 0) {
                int64_t a = off[j], e = off[j + 1], c0 = cur[j];
                while (a + c0 < e && got < per_region) {
                    int64_t i = items[a + c0];
                    if (!used[i]) { used[i] = 1; chosen_out[nch++] = i; got++; }
                    c0++;
                }
                cur[j] = c0;
            }
        } else {                                        /* nearest among the 3 x 3 neighbouring bins */
            int64_t np = 0;
            for (int dx = -1; dx <= 1; dx++)
                for (int dy = -1; dy <= 1; dy++) {
                    int64_t j = bg_find(&B, (kb0 + dx) * 1000003 + kb1 + dy);
                    if (j < 0) continue;
                    BG_GROW(np + pool_per_bin);
                    np = bg_pool_bin(&B, j, used, pool_per_bin, pool, np);
                }
            for (int64_t i = 0; i < np; i++) { dd[i].d = bg_dist(1, cfeat, cgc, pool[i], sf, sg, gc_bin, cpg_bin); dd[i].pos = i; }
            qsort(dd, np, sizeof(BgD), bg_cmp);
            for (int64_t i = 0; i < np && got < per_region; i++) { int64_t c = pool[dd[i].pos]; used[c] = 1; chosen_out[nch++] = c; got++; }
        }
        if (got == per_region) { same++; continue; }
        /* widen ring by ring: collect unused windows of bins at Chebyshev distance r, nearest first */
        widened++;
        int64_t rmax = 0, t;
        t = kb0 - mn0; if (t > rmax) rmax = t; t = mx0 - kb0; if (t > rmax) rmax = t;
        t = kb1 - mn1; if (t > rmax) rmax = t; t = mx1 - kb1; if (t > rmax) rmax = t;
        int64_t np = 0, need = per_region - got;
        for (int64_t r = dinuc ? 2 : 1; r <= rmax; r++) {
            for (int64_t dx = -r; dx <= r; dx++)
                for (int64_t dy = -r; dy <= r; dy++) {
                    if ((dx < 0 ? -dx : dx) != r && (dy < 0 ? -dy : dy) != r) continue;
                    int64_t j = bg_find(&B, (kb0 + dx) * 1000003 + kb1 + dy);
                    if (j < 0) continue;
                    BG_GROW(np + pool_per_bin);
                    np = bg_pool_bin(&B, j, used, pool_per_bin, pool, np);
                }
            if (np >= need) break;
        }
        for (int64_t i = 0; i < np; i++) { dd[i].d = bg_dist(dinuc, cfeat, cgc, pool[i], sf, sg, gc_bin, cpg_bin); dd[i].pos = i; }
        qsort(dd, np, sizeof(BgD), bg_cmp);
        for (int64_t i = 0; i < np && got < per_region; i++) { int64_t c = pool[dd[i].pos]; used[c] = 1; chosen_out[nch++] = c; got++; }
        unmatched += per_region - got;
    }
done:
#undef BG_GROW
    stats_out[0] = same; stats_out[1] = unmatched; stats_out[2] = widened;
    free(used); free(cur); free(pool); free(dd);
    return nch;
}
