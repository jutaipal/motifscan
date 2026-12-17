/* Shoulders: a weaker motif on the slope of a stronger one, found without requiring a local maximum.

   Every neighbour of a dominant k-mer carries part of that k-mer's signal, because a site with one mismatch
   still contributes. If nothing else is there, the motif-derived excess of a neighbour with two
   substitutions is the product of the two single-substitution effects,

       e_expected = e(S) r_p(b1) r_q(b2),   r_p(b) = e(one substitution p->b) / e(S),

   with e(x) = signal(x) - lambda background(x). The expected signal count is lambda background(x) plus that,
   and a shoulder is a positive deviation from it. The rule is applied to the excess and not to enrichment:
   on enrichment a single planted motif produced 122 false shoulders out of 252, and on this scale none.
   Nothing is subtracted from the counts; the expectation is a prediction from the dominant k-mer's slope. */

/* Writes one record per two-substitution neighbour, in position then base order, and returns how many:
   C(k,2)*9. Output arrays must hold that many. Returns -1 if k is out of range. */
int tss_shoulders(const double *sig, const double *bkg, int k, int64_t dominant, double lam,
                  int64_t *kmer_out, double *sig_out, double *bkg_out, double *exp_out, double *z_out,
                  int *localmax_out)
{
    if (k < 2 || k > 16) return -1;
    double ratio[16][4];
    int base[16];
    for (int p = 0; p < k; p++) base[p] = (int)((dominant >> (2 * (k - 1 - p))) & 3);

    double e0 = sig[dominant] - lam * bkg[dominant];
    if (e0 < 1.0) e0 = 1.0;
    for (int p = 0; p < k; p++) {
        int shift = 2 * (k - 1 - p);
        for (int b = 0; b < 4; b++) {
            if (b == base[p]) { ratio[p][b] = 1.0; continue; }
            int64_t i = (dominant & ~((int64_t)3 << shift)) | ((int64_t)b << shift);
            double e = sig[i] - lam * bkg[i];
            ratio[p][b] = (e > 0.0 ? e : 0.0) / e0;
        }
    }

    int n = 0;
    for (int p = 0; p < k; p++) {
        int sp = 2 * (k - 1 - p);
        for (int q = p + 1; q < k; q++) {
            int sq = 2 * (k - 1 - q);
            for (int b1 = 0; b1 < 4; b1++) {
                if (b1 == base[p]) continue;
                for (int b2 = 0; b2 < 4; b2++) {
                    if (b2 == base[q]) continue;
                    int64_t i = dominant;
                    i = (i & ~((int64_t)3 << sp)) | ((int64_t)b1 << sp);
                    i = (i & ~((int64_t)3 << sq)) | ((int64_t)b2 << sq);
                    double e_exp = e0 * ratio[p][b1] * ratio[q][b2];
                    double expected = lam * bkg[i] + e_exp;
                    double s = sig[i] > 1.0 ? sig[i] : 1.0;
                    double b = bkg[i] > 1.0 ? bkg[i] : 1.0;
                    double sd = sqrt(s + lam * lam * b + (e_exp > 0.0 ? e_exp : 0.0) + 1.0);
                    if (sd < 1e-12) sd = 1e-12;
                    int lm = 1;                               /* highest among its own single substitutions */
                    for (int r = 0; r < k && lm; r++) {
                        int sr = 2 * (k - 1 - r);
                        int cur = (int)((i >> sr) & 3);
                        for (int c = 0; c < 4; c++) {
                            if (c == cur) continue;
                            int64_t j = (i & ~((int64_t)3 << sr)) | ((int64_t)c << sr);
                            if (sig[j] > sig[i]) { lm = 0; break; }
                        }
                    }
                    kmer_out[n] = i;
                    sig_out[n] = sig[i];
                    bkg_out[n] = bkg[i];
                    exp_out[n] = expected;
                    z_out[n] = (sig[i] - expected) / sd;
                    localmax_out[n] = lm;
                    n++;
                }
            }
        }
    }
    return n;
}
