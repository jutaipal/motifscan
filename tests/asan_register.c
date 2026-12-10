/* ASAN check of the registered-motif table: set, overwrite, scan via tss_motif_name/width, clear */
#include <stdio.h>
#include <string.h>
int tss_motifs_set_extra(int n, const int *widths, const char *names, const double *mats);
void tss_motifs_clear_extra(void);
int tss_motifs_total_count(void);
int tss_motifs_extra_count(void);
const char *tss_motif_name(int k);
int tss_motif_width(int k);
int tss_n_motifs(void);
int main(void)
{
    int w[2] = {9, 4};
    double m[4 * 9 + 4 * 4];
    for (size_t i = 0; i < sizeof m / sizeof *m; i++) m[i] = (double)(i % 7) + 1.0;
    const char names[] = "first\0second\0";
    if (tss_motifs_set_extra(2, w, names, m) != 2) return 1;
    if (tss_motifs_total_count() != tss_n_motifs() + 2) return 2;
    if (strcmp(tss_motif_name(tss_n_motifs()), "first") || tss_motif_width(tss_n_motifs() + 1) != 4) return 3;
    if (tss_motif_name(tss_n_motifs() + 2) != NULL || tss_motif_width(-1) != -1) return 4;
    if (tss_motifs_set_extra(1, w, names, m) != 1) return 5;          /* overwrite frees the old table */
    if (tss_motifs_extra_count() != 1) return 6;
    int bad[1] = {999};
    if (tss_motifs_set_extra(1, bad, names, m) != -2) return 7;       /* width out of range, table cleared */
    if (tss_motifs_total_count() != tss_n_motifs()) return 8;
    tss_motifs_clear_extra(); tss_motifs_clear_extra();               /* idempotent */
    printf("ok %d\n", tss_motifs_total_count());
    return 0;
}
