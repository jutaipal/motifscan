/* ASan/UBSan driver for tss_keep_features: all modes, orders, position-specific and global models, edge cases
   (empty and 1-base reads, N bases, no motifs, flanks wider than the read, feature buffer too small).
   gcc -O1 -g -fsanitize=address,undefined -pthread -Isrc tests/asan_keepfeat.c -o /tmp/asan_kf -lm -lz */
#include "../src/tss_lib.c"
int main(void)
{
    const char *R[] = {"ACCGGAAGTACGTNNACGTTTACTTCCGGTA", "", "A", "ACGT", "NNNN", "ACCGGAAGT", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"};
    int n = 7; int64_t off[8] = {0}; unsigned char seq[256];
    for (int r = 0; r < n; r++) { int L = (int)strlen(R[r]); off[r + 1] = off[r] + L;
        for (int i = 0; i < L; i++) { char c = R[r][i]; seq[off[r] + i] = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; } }
    double pwm[36]; int pw[1] = {9}; const char *m = "ACCGGAAGT";
    for (int i = 0; i < 9; i++) for (int b = 0; b < 4; b++) pwm[b * 9 + i] = ("ACGT"[b] == m[i]) ? 0.9 : 0.1 / 3;
    unsigned char out[256], mask[256], lim[8]; int att[8], nfe[8], feat[400];
    long tot = 0;
    unsigned char cand[256 * 3];                         /* mode 3 (genome): 3 windows per read */
    for (int k = 0; k < 256 * 3; k++) cand[k] = (unsigned char)((k * 7 + 3) % 4);
    tss_keep_features_set_candidates(NULL, 0);
    { double mo[4] = {0.25, 0.25, 0.25, 0.25}, tr[16] = {0};
      if (tss_keep_features(seq, off, n, pwm, pw, 1, 1e-3, 0, 0, 3, 0, 0, mo, tr, 0, 1, 50, 7, 1, out, mask, att, lim, nfe, feat, 100) != -2) return 3; }
    tss_keep_features_set_candidates(cand, 3);
    for (int mode = 0; mode < 4; mode++) for (int order = 0; order < 2; order++) for (int fx = 0; fx < 2; fx++)
    for (int nm = 0; nm < 2; nm++) for (int fl = 0; fl < 40; fl += 39) for (int th = 1; th <= 3; th += 2) {
        double mono[4] = {0.25, 0.25, 0.25, 0.25}, trans[16]; for (int k = 0; k < 16; k++) trans[k] = 0.25;
        for (int est = 0; est < 2; est++) {
            long rc = tss_keep_features(seq, off, n, pwm, pw, nm, 1e-3, fx, fl, mode, order, 0, mono, trans, est,
                                        1, 50, 7, th, out, mask, att, lim, nfe, feat, 100);
            if (rc < 0) { printf("rc %ld\n", rc); return 1; }
            tot += rc;
            rc = tss_keep_features(seq, off, n, pwm, pw, nm, 1e-3, fx, fl, mode, order, 0, mono, trans, est,
                                   1, 50, 7, th, out, mask, att, lim, nfe, feat, 0);       /* cap 0: count only */
        }
    }
    /* position-specific model: reads of equal length */
    const char *Q[] = {"ACCGGAAGTAC", "TTACTTCCGGT", "GGGGGGGGGGG"}; int64_t o2[4] = {0, 11, 22, 33}; unsigned char s2[33];
    for (int r = 0; r < 3; r++) for (int i = 0; i < 11; i++) { char c = Q[r][i]; s2[11 * r + i] = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3; }
    double mono2[44], tr2[160];
    for (int k = 0; k < 44; k++) mono2[k] = 0.25;
    for (int k = 0; k < 160; k++) tr2[k] = 0.25;
    for (int order = 0; order < 2; order++) for (int est = 0; est < 2; est++) {
        long rc = tss_keep_features(s2, o2, 3, pwm, pw, 1, 1e-3, 0, 2, 0, order, 11, mono2, tr2, est, 1, 50, 3, 2,
                                    out, mask, att, lim, nfe, feat, 100);
        if (rc < 0) { printf("ps rc %ld\n", rc); return 1; }
    }
    if (tss_keep_features(s2, o2, 3, pwm, pw, 1, 1e-3, 0, 2, 0, 1, 10, mono2, tr2, 0, 1, 50, 3, 2, out, mask, att, lim, nfe, feat, 100) != -2) return 2;
    printf("ok %ld\n", tot);
    return 0;
}
