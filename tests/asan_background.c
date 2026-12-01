#include "tss_lib.c"
int main(int argc, char **argv)
{
    int err; void *ix = tss_fasta_index(argv[1], &err);
    int64_t n = tss_fasta_index_n(ix); printf("records %ld err %d\n", (long)n, err);
    int64_t nw = 2000; int32_t *wr = malloc(4 * nw); int64_t *ws = malloc(8 * nw), *we = malloc(8 * nw), *a = malloc(8 * nw);
    double *g = malloc(8 * nw), *p = malloc(8 * nw), *di = malloc(80 * nw);
    for (int64_t i = 0; i < nw; i++) { wr[i] = (int32_t)(i * n / nw); int64_t L = tss_fasta_index_len(ix, wr[i]);
        ws[i] = (i * 7919) % (L > 300 ? L - 300 : 1); we[i] = ws[i] + (i % 3 ? 200 : 1); if (we[i] > L) we[i] = L; }
    for (int sm = 0; sm < 2; sm++) { seq_softmask = sm; printf("stats rc %d\n", tss_window_stats(argv[1], wr, ws, we, nw, 1, a, g, p, di)); }
    /* matching: candidates = windows 0..1499, signal = 1500..1999 */
    int64_t nc = 1500, ns = 500, *key = malloc(8 * nc), *ord = malloc(8 * ns), *out = malloc(8 * ns * 5), st[3];
    double *cg = malloc(16 * nc), *sg = malloc(16 * ns);
    for (int64_t i = 0; i < nc; i++) { cg[2*i] = g[i]; cg[2*i+1] = p[i]; key[i] = (int64_t)floor(g[i]/0.025) * 1000003 + (int64_t)floor(p[i]/0.005); }
    for (int64_t i = 0; i < ns; i++) { sg[2*i] = g[nc+i]; sg[2*i+1] = p[nc+i]; ord[i] = ns - 1 - i; }
    /* bins: sort candidate indices by key (insertion sort, small) */
    int64_t *items = malloc(8 * nc); for (int64_t i = 0; i < nc; i++) items[i] = i;
    for (int64_t i = 1; i < nc; i++) { int64_t x = items[i], j = i; while (j > 0 && key[items[j-1]] > key[x]) { items[j] = items[j-1]; j--; } items[j] = x; }
    int64_t *keys = malloc(8 * nc), *b0 = malloc(8 * nc), *b1 = malloc(8 * nc), *off = malloc(8 * (nc + 1)), nb = 0;
    for (int64_t i = 0; i < nc; i++) if (i == 0 || key[items[i]] != key[items[i-1]]) { keys[nb] = key[items[i]];
        b0[nb] = (int64_t)floor(cg[2*items[i]]/0.025); b1[nb] = (int64_t)floor(cg[2*items[i]+1]/0.005); off[nb++] = i; }
    off[nb] = nc;
    for (int d = 0; d < 2; d++) { int64_t m = tss_bg_match(d, nc, di, cg, ns, di + 10 * nc, sg, ord, nb, keys, b0, b1, off, items, 0.025, 0.005, 5, 3, out, st);
        printf("match dinuc=%d chosen %ld same %ld unmatched %ld widened %ld\n", d, (long)m, (long)st[0], (long)st[1], (long)st[2]); }
    tss_fasta_index_free(ix);
    free(wr); free(ws); free(we); free(a); free(g); free(p); free(di); free(key); free(ord); free(out); free(cg); free(sg);
    free(items); free(keys); free(b0); free(b1); free(off);
    return 0;
}
