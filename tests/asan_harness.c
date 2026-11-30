/* memory check: gcc -g -O1 -fsanitize=address,undefined -pthread -I src tests/asan_harness.c -lm */
#include "../src/tss_lib.c"
int main(int argc, char **argv) {
    int nm = 1260; int *sel = malloc(sizeof(int) * nm); double *cv = malloc(sizeof(double) * nm); int *cs = calloc(nm, sizeof(int));
    for (int k = 0; k < nm; k++) { sel[k] = k; cv[k] = 0.8; }
    uint64_t *h = calloc((size_t)nm * 2 * REL_N, 8); int64_t *p = calloc((MAX_WIDTH_OF_PWM + 1) * REL_N, 8);
    double *mo = malloc(sizeof(double) * nm * 3); long cnt[7];
    void *hr; size_t hb; char *rd; size_t rb;
    int rc = tss_scan_tss(argv[1], 0, -1, sel, nm, cv, cs, 3, 1, h, p, mo, cnt, &hr, &hb, &rd, &rb);
    printf("tss rc=%d kept=%ld hitbytes=%zu\n", rc, cnt[1], hb); tss_free(hr); tss_free(rd);
    rc = tss_scan_tss("/nonexistent.fa", 0, -1, sel, nm, cv, cs, 2, 1, h, p, mo, cnt, &hr, &hb, &rd, &rb);
    printf("tss missing file rc=%d\n", rc);
    void *gh; size_t gn; char *nb; size_t nbb; long gc[5];
    for (int k = 0; k < 40; k++) { sel[k] = k * 31; cv[k] = 0.75; }
    rc = tss_scan_genome(argv[2], sel, 40, cv, cs, 3, 10000, mo, &gh, &gn, &nb, &nbb, gc, NULL, -1, NULL, NULL, NULL, NULL, 0);
    printf("genome rc=%d hits=%zu tiles=%ld\n", rc, gn, gc[3]); tss_free(gh); tss_free(nb);
    rc = tss_scan_genome(argv[2], sel, 40, cv, cs, 2, 7, mo, &gh, &gn, &nb, &nbb, gc, NULL, -1, NULL, NULL, NULL, NULL, 0);
    printf("genome tile=7 rc=%d hits=%zu\n", rc, gn); tss_free(gh); tss_free(nb);
    long kc[7];
    int cfg[][4] = {{1,0,0,2},{6,0,0,2},{10,5,3,1},{6,3,26,2},{12,0,0,2}};
    for (int c = 0; c < 5; c++) for (int tile = 1; tile <= 100000; tile *= 317) {
        uint64_t *ko = calloc(((size_t)1 << (2 * cfg[c][0])) + 1, 8);
        /* mask: chrA [0,100) [5000,25000) [59000, 70000) (past end), readN/ zz unknown; inverted on odd c */
        const char *nm = "chrA\0readN\0zz\0"; int64_t off[4] = {0, 3, 4, 5};
        int64_t st[5] = {0, 5000, 59000, 3, 0}, en[5] = {100, 25000, 70000, 15, 10}; int fd[3];
        rc = tss_count_kmers(argv[2], cfg[c][0], cfg[c][1], cfg[c][2], cfg[c][3], c & 1, 3, tile, ko, kc,
                             tile == 1 ? NULL : nm, tile == 1 ? -1 : 3, off, st, en, fd, c & 1);
        if (!rc) { void *g2; size_t n2; char *b2; size_t bb2; long gc2[5];
            rc = tss_scan_genome(argv[2], sel, 5, cv, cs, 2, 97, mo, &g2, &n2, &b2, &bb2, gc2, nm, 3, off, st, en, fd, c & 1);
            tss_free(g2); tss_free(b2); }
        if (rc) printf("kmers rc=%d\n", rc);
        free(ko);
    }
    printf("kmers done, last total=%ld tiles\n", kc[3]);
    free(sel); free(cv); free(cs); free(h); free(p); free(mo);
    return 0;
}
