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
    void *gh; size_t gn; char *nb; size_t nbb; long gc[4];
    for (int k = 0; k < 40; k++) { sel[k] = k * 31; cv[k] = 0.75; }
    rc = tss_scan_genome(argv[2], sel, 40, cv, cs, 3, 10000, mo, &gh, &gn, &nb, &nbb, gc);
    printf("genome rc=%d hits=%zu tiles=%ld\n", rc, gn, gc[3]); tss_free(gh); tss_free(nb);
    rc = tss_scan_genome(argv[2], sel, 40, cv, cs, 2, 7, mo, &gh, &gn, &nb, &nbb, gc);
    printf("genome tile=7 rc=%d hits=%zu\n", rc, gn); tss_free(gh); tss_free(nb);
    free(sel); free(cv); free(cs); free(h); free(p); free(mo);
    return 0;
}
