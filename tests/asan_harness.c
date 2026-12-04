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
    /* seeds: count signal and background (plain and gzipped input), collect, free; also k range edge cases */
    for (int mk = 4; mk <= 6; mk += 2) {
        void *sh = tss_seeds_new(mk - 1, mk);
        long sc[5];
        rc = tss_seeds_count(sh, 1, argv[3], 0, 3, sc, NULL, -1, NULL, NULL, NULL, NULL, 0);
        rc |= tss_seeds_count(sh, 0, argv[4], 1, 2, sc, NULL, -1, NULL, NULL, NULL, NULL, 0);
        void *so; size_t sn;
        rc |= tss_seeds_collect(sh, 5, 0.35, 1, 1, &so, &sn);
        printf("seeds k=%d..%d rc=%d n=%zu\n", mk - 1, mk, rc, sn);
        tss_free(so); tss_seeds_free(sh);
    }
    /* seed extension: gapped and ungapped seeds, both modes, plain and gzipped input, skip and split */
    {
        const char *sd = "CACGTG\0ACGnnnnCG\0TGCGCA\0AAAAAAAA\0";
        long b4[4] = {100, 200, 50, 10}, s4[4] = {500, 400, 300, 20};
        tss_ext_set_shard_lambda(1.1);
        for (int cond = 0; cond < 3; cond++) {               /* 2: shard mode, all extensions recorded */
            void *eh = tss_ext_new(sd, 4, b4, s4, 3);
            long ec[5];
            rc = tss_ext_count(eh, 1, argv[3], cond & 1, 3, ec, NULL, -1, NULL, NULL, NULL, NULL, 0);
            rc |= tss_ext_count(eh, 0, argv[4], 0, 2, ec, NULL, -1, NULL, NULL, NULL, NULL, 0);
            void *eo; size_t en;
            rc |= tss_ext_collect(eh, cond == 2 ? 0 : 5, 0.35, cond & 1, cond, 4.0, 20.0, &eo, &en);
            printf("extend cond=%d rc=%d records=%zu\n", cond, rc, en);
            tss_free(eo); tss_ext_free(eh);
        }
    }
    {   /* motif building: reads (legacy, skip) and long sequences with N (split, tiles) */
        const char *seeds = "CACGTG\0GGAAnTTCC\0NNCCGGAAGTNN\0ACGTACGTACGTACGTACGT\0A\0";
        double *mo2 = calloc(5 * 2 * 4 * 40, sizeof(double)); int wd[5]; long mt[10]; double lsf[2]; long mc[4]; int err;
        for (int mode = 0; mode < 2; mode++) {
            void *mh = mode ? tss_motif_data_new(argv[2], argv[2], 8, 0, 0, mc, &err, NULL, -1, NULL, NULL, NULL, NULL, 0, NULL, -1, NULL, NULL, NULL, NULL, 0)
                            : tss_motif_data_new(argv[4], argv[3], 8, 1, 1, mc, &err, NULL, -1, NULL, NULL, NULL, NULL, 0, NULL, -1, NULL, NULL, NULL, NULL, 0);
            if (!mh) { printf("motif data err=%d\n", err); continue; }
            for (int mm = 0; mm < 3; mm++) {
                rc = tss_motif_counts(mh, seeds, 5, mm, 0.0, 3, mo2, wd, mt, lsf, 0);   /* dinuc off */
                printf("motif mode=%d mm=%d rc=%d matched=%ld lambda=%.3f\n", mode, mm, rc, mt[1], lsf[0]);
            }
            if (mode) {                                        /* ADDED: ADM counts, all sites and one per read */
                double *ad = calloc(5 * 2 * 39 * 16, sizeof(double));
                for (int one = 0; one < 2; one++) {
                    rc = tss_motif_adm_counts(mh, seeds, 4, one, 3, ad, wd, mt, one);
                    printf("adm one=%d rc=%d sites=%ld\n", one, rc, mt[1]);
                }
                rc = tss_motif_adm_counts(mh, "ACGTACGTACGTACGTACGTA\0", 1, 0, 2, ad, wd, mt, 0);   /* > 20: -2 */
                printf("adm long seed rc=%d\n", rc);
                free(ad);
            }
            tss_motif_data_free(mh);
        }
        void *mh = tss_motif_data_new("/nonexistent", argv[3], 8, 0, 0, mc, &err, NULL, -1, NULL, NULL, NULL, NULL, 0, NULL, -1, NULL, NULL, NULL, NULL, 0);
        printf("motif missing file: %p err=%d\n", mh, err);
        free(mo2);
    }
    free(sel); free(cv); free(cs); free(h); free(p); free(mo);
    return 0;
}
