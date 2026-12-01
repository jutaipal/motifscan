#include "tss_lib.c"
int main(void)
{
    double q[4 * 12]; for (int i = 0; i < 48; i++) q[i] = (i * 37) % 11 + (i % 5 == 0 ? 50 : 0);
    for (int j = 0; j < 12; j++) q[0 * 12 + 3] = q[1 * 12 + 3] = q[2 * 12 + 3] = q[3 * 12 + 3] = 0;   /* zero column -> nan path */
    int n = 300, sel[300]; for (int i = 0; i < n; i++) sel[i] = i * 4;
    double sc[300], al[300], cs[400], ps[12], or[48]; int ad[300], st, pos;
    for (int g = 0; g < 2; g++) for (int fast = 0; fast < 2; fast++)
        printf("best_match gapped=%d fast=%d rc %d\n", g, fast, tss_best_match(q, 12, g, g ? 8 : 5, g ? 8 : 6, 0, sel, n, 2, fast, sc, al, ad));
    printf("adjust rc %d\n", tss_best_match(q, 12, 0, 4, 4, 1, sel, 5, 2, 0, sc, al, ad));
    printf("narrow gapped10 rc %d\n", tss_best_match(q, 6, 1, 10, 10, 0, sel, 20, 2, 0, sc, al, ad));
    printf("contam %d %d\n", tss_best_match_contam(q, 12, 1, 8, 8, "ACGTACGTACGTAGGGCC\0TTTTGGGGCCCCAAAA\0", 2, cs, 400, 1),
           tss_best_match_contam(q, 12, 0, 6, 6, "ACGTACGTACGTAGGGCC\0", 1, cs, 400, 0));
    printf("align %d\n", tss_best_match_align(q, 12, 5, &st, &pos, ps, or));
    printf("alignscores %d\n", tss_best_match_alignscores(q, 12, sel, n, sc));
    return 0;
}
