//
// keepfeat.c — keep_features(): genint-PWM -keepfeatures in the library (ADDED).
//
// Feature detection is genint's (github.com/jutaipal/genint, genint.c, newmain branch):
//   window score = product of the motif's normalized column frequencies (reverse strand: fraction[3-b][w-1-i]),
//   scale = exp(sum_pos log(0.25 * sum_b f[b][pos]) - log(target_p)),
//   threshold = random (Scaled_probability: u -> odds = u/(1-u) * scale -> odds/(1+odds)) or fixed scale/(1+scale),
//   a window matches if threshold < score; every matched window (all motifs, both strands) is kept, plus
//   protect_flanks bases on each side (clipped to the read).
// Differences from genint: windows containing a non-ACGT base never match and non-ACGT bases are kept as they are
// (genint reads them as A); reads may have any length unless the model is position-specific; the RNG is
// xoshiro256** seeded per read from `seed` (results do not depend on the number of threads).
// The other bases are redrawn by
//   mode 0  model: order 0 (each base from the model's base frequencies) or order 1 (Markov chain sampled exactly
//           conditional on the kept bases on both sides of each stretch: backward messages, then forward
//           sampling). Position-specific (columns = read positions, e.g. a PFM or an ADM) or one model for all
//           positions. The model is given, or estimated from the bases outside features (est > 0, Laplace +1).
//   mode 1  mononucleotide shuffle of the read's non-kept bases (exact base counts per read).
//   mode 2  dinucleotide shuffle (Altschul & Erickson 1985) of each stretch of non-kept bases, together with the
//           kept base on each side, which stay fixed: dinucleotide counts per read are exact (a stretch at the
//           read start keeps its first base).
// rescan: as genint, every window containing a redrawn base is tested (fresh thresholds) and the read redrawn
// until none matches, up to max_attempts (then flagged).
//
#include <pthread.h>

typedef struct { uint64_t s[4]; } kf_rng;

static uint64_t kf_splitmix(uint64_t *x)
{
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static void kf_seed(kf_rng *r, uint64_t seed, uint64_t read, uint64_t stream)
{
    uint64_t x = seed ^ (read * 0xD1B54A32D192ED03ULL) ^ (stream * 0xABC98388FB8FAC03ULL);
    for (int i = 0; i < 4; i++) r->s[i] = kf_splitmix(&x);
}
static inline uint64_t kf_rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t kf_next(kf_rng *r)
{
    uint64_t *s = r->s, res = kf_rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = kf_rotl(s[3], 45);
    return res;
}
static inline double kf_unif(kf_rng *r) { return (double)(kf_next(r) >> 11) * 0x1.0p-53; }   /* [0, 1) */
static inline int kf_below(kf_rng *r, int n) { return (int)(kf_unif(r) * n); }               /* 0 .. n-1 */

/* ADDED: mode 3 (genome): per read ncand candidate windows of the read's length (codes 0..3), concatenated
   [read r: cand + off[r] * ncand, window a at + a * L]; attempt a uses window (a - 1); set before the call */
static const unsigned char *kf_cand; static int kf_ncand;
void tss_keep_features_set_candidates(const unsigned char *cand, int ncand) { kf_cand = cand; kf_ncand = ncand; }

typedef struct {
    /* input */
    const unsigned char *seq; const int64_t *off; int n;
    const double *pwm; const int *pw; const int64_t *poff; int nm; const double *scale;
    int fixed_thr, flanks, mode, order, Lm, rescan, max_attempts; uint64_t seed;
    const double *mono, *trans;                    /* model (mode 0) */
    const unsigned char *cand; int ncand;          /* genome windows (mode 3) */
    /* output */
    unsigned char *out, *mask; int *attempts; unsigned char *limit; int *nfeat;
    /* per-thread */
    int r0, r1; int *feat; long nf, fcap; int err;
} KFJob;

static inline double kf_threshold(const KFJob *J, int m, kf_rng *r)
{
    double sc = J->scale[m];
    if (J->fixed_thr) return sc / (1.0 + sc);
    double p = kf_unif(r);
    if (p <= 0.0 || p >= 1.0 || sc == 1.0) return p;
    double odds = p / (1.0 - p) * sc;
    return odds / (1.0 + odds);
}

/* score of window start..start+w-1 (strand 1 = reverse), -1 if it contains a non-ACGT base */
static inline double kf_score(const KFJob *J, int m, const unsigned char *s, int start, int strand)
{
    int w = J->pw[m]; const double *f = J->pwm + J->poff[m];     /* f[b * w + i] */
    double sc = 1.0;
    for (int i = 0; i < w; i++) {
        int b = s[start + i];
        if (b > 3) return -1.0;
        sc *= strand ? f[(3 - b) * w + (w - 1 - i)] : f[b * w + i];
    }
    return sc;
}

static void *kf_detect(void *arg)
{
    KFJob *J = arg;
    for (int r = J->r0; r < J->r1; r++) {
        const unsigned char *s = J->seq + J->off[r]; unsigned char *mk = J->mask + J->off[r];
        int L = (int)(J->off[r + 1] - J->off[r]), nfr = 0;
        kf_rng rng; kf_seed(&rng, J->seed, (uint64_t)r, 1);
        for (int i = 0; i < L; i++) mk[i] = s[i] > 3 ? 2 : 0;
        for (int m = 0; m < J->nm; m++) {
            int w = J->pw[m];
            for (int st = 0; st + w <= L; st++)
                for (int strand = 0; strand < 2; strand++) {
                    double sc = kf_score(J, m, s, st, strand);
                    if (sc < 0) continue;
                    double thr = kf_threshold(J, m, &rng);
                    if (!(thr < sc)) continue;
                    if (J->nf + 4 > J->fcap) {
                        long nc = J->fcap ? 2 * J->fcap : 4096;
                        int *nb = realloc(J->feat, (size_t)nc * sizeof(int));
                        if (!nb) { J->err = -1; return NULL; }
                        J->feat = nb; J->fcap = nc;
                    }
                    J->feat[J->nf++] = r; J->feat[J->nf++] = m; J->feat[J->nf++] = st; J->feat[J->nf++] = strand;
                    nfr++;
                    int a = st - J->flanks, b = st + w - 1 + J->flanks;
                    if (a < 0) a = 0;
                    if (b > L - 1) b = L - 1;
                    for (int i = a; i <= b; i++) if (mk[i] == 0) mk[i] = 1;
                }
        }
        J->nfeat[r] = nfr;
    }
    return NULL;
}

static inline int kf_pick(kf_rng *r, const double *p)            /* p[0..3] >= 0, any total > 0 */
{
    double t = p[0] + p[1] + p[2] + p[3], u = kf_unif(r) * t, c = 0;
    for (int b = 0; b < 3; b++) { c += p[b]; if (u < c) return b; }
    return 3;
}

/* model access: position-specific when Lm > 0 */
static inline double kf_mono(const KFJob *J, int b, int i) { return J->Lm ? J->mono[b * J->Lm + i] : J->mono[b]; }
static inline double kf_tr(const KFJob *J, int a, int b, int i)  /* P(base b at i | base a at i-1), i >= 1 */
{
    return J->Lm ? J->trans[(a * 4 + b) * (J->Lm - 1) + (i - 1)] : J->trans[a * 4 + b];
}

/* redraw stretch s..e (all mask 0) of o from the model */
static void kf_model_stretch(const KFJob *J, unsigned char *o, int L, int s, int e, double *beta, kf_rng *rng)
{
    double p[4];
    if (J->order == 0) {
        for (int i = s; i <= e; i++) { for (int b = 0; b < 4; b++) p[b] = kf_mono(J, b, i); o[i] = (unsigned char)kf_pick(rng, p); }
        return;
    }
    int right = (e + 1 < L && o[e + 1] < 4) ? o[e + 1] : -1;
    for (int b = 0; b < 4; b++) beta[(e - s) * 4 + b] = right >= 0 ? kf_tr(J, b, right, e + 1) : 1.0;
    for (int i = e - 1; i >= s; i--) {
        double mx = 0;
        for (int b = 0; b < 4; b++) {
            double v = 0;
            for (int c = 0; c < 4; c++) v += kf_tr(J, b, c, i + 1) * beta[(i + 1 - s) * 4 + c];
            beta[(i - s) * 4 + b] = v; if (v > mx) mx = v;
        }
        if (mx > 0) for (int b = 0; b < 4; b++) beta[(i - s) * 4 + b] /= mx;
    }
    int prev = (s > 0 && o[s - 1] < 4) ? o[s - 1] : -1;
    for (int i = s; i <= e; i++) {
        for (int b = 0; b < 4; b++) p[b] = (prev >= 0 ? kf_tr(J, prev, b, i) : kf_mono(J, b, i)) * beta[(i - s) * 4 + b];
        if (p[0] + p[1] + p[2] + p[3] <= 0) for (int b = 0; b < 4; b++) p[b] = prev >= 0 ? kf_tr(J, prev, b, i) + 1e-300 : 1.0;
        prev = kf_pick(rng, p); o[i] = (unsigned char)prev;
    }
}

/* dinucleotide shuffle of t[0..n-1] (codes 0..3) keeping t[0] and t[n-1]; result in t */
static void kf_dishuffle(unsigned char *t, int n, kf_rng *rng, unsigned char *ed /* 4 * n */, unsigned char *tmp)
{
    if (n < 3) return;
    int cnt[4] = {0, 0, 0, 0}, last = t[n - 1];
    for (int k = 0; k + 1 < n; k++) { int a = t[k]; ed[a * n + cnt[a]++] = t[k + 1]; }
    for (int tries = 0; tries < 100000; tries++) {
        for (int a = 0; a < 4; a++)                                       /* shuffle each vertex's exits */
            for (int k = cnt[a] - 1; k > 0; k--) { int j = kf_below(rng, k + 1); unsigned char x = ed[a * n + k]; ed[a * n + k] = ed[a * n + j]; ed[a * n + j] = x; }
        int ok = 1;                                                       /* last exits: tree rooted at last */
        for (int v = 0; v < 4 && ok; v++) {
            if (v == last || cnt[v] == 0) continue;
            int x = v, steps = 0;
            while (x != last) { if (cnt[x] == 0 || ++steps > 4) { ok = 0; break; } x = ed[x * n + cnt[x] - 1]; }
        }
        if (!ok) continue;
        int used[4] = {0, 0, 0, 0}, cur = t[0];
        tmp[0] = (unsigned char)cur;
        for (int k = 1; k < n; k++) { cur = ed[cur * n + used[cur]++]; tmp[k] = (unsigned char)cur; }
        memcpy(t, tmp, (size_t)n);
        return;
    }
}

/* any window containing a redrawn base that matches (fresh thresholds) */
static int kf_new_match(const KFJob *J, const unsigned char *o, const unsigned char *mk, int L, kf_rng *rng)
{
    for (int m = 0; m < J->nm; m++) {
        int w = J->pw[m];
        for (int st = 0; st + w <= L; st++) {
            int has = 0;
            for (int i = st; i < st + w; i++) if (mk[i] == 0) { has = 1; break; }
            if (!has) continue;
            for (int strand = 0; strand < 2; strand++) {
                double sc = kf_score(J, m, o, st, strand);
                if (sc < 0) continue;
                if (kf_threshold(J, m, rng) < sc) return 1;
            }
        }
    }
    return 0;
}

static void *kf_redraw(void *arg)
{
    KFJob *J = arg;
    int maxL = 0;
    for (int r = J->r0; r < J->r1; r++) { int L = (int)(J->off[r + 1] - J->off[r]); if (L > maxL) maxL = L; }
    double *beta = malloc(sizeof(double) * 4 * (size_t)(maxL + 1));
    unsigned char *pool = malloc((size_t)maxL + 3), *ed = malloc(4 * ((size_t)maxL + 3)), *tmp = malloc((size_t)maxL + 3);
    int *pos = malloc(sizeof(int) * ((size_t)maxL + 1));
    if (!beta || !pool || !ed || !tmp || !pos) { J->err = -1; free(beta); free(pool); free(ed); free(tmp); free(pos); return NULL; }
    for (int r = J->r0; r < J->r1; r++) {
        const unsigned char *s = J->seq + J->off[r], *mk = J->mask + J->off[r];
        unsigned char *o = J->out + J->off[r];
        int L = (int)(J->off[r + 1] - J->off[r]);
        kf_rng rng; kf_seed(&rng, J->seed, (uint64_t)r, 2);
        memcpy(o, s, (size_t)L);
        int nfree = 0;
        for (int i = 0; i < L; i++) if (mk[i] == 0) pos[nfree++] = i;
        int att = 0, found = 0;
        if (nfree > 0) do {
            att++;
            if (J->mode == 0) {
                for (int i = 0; i < L; ) {
                    if (mk[i]) { i++; continue; }
                    int e = i; while (e + 1 < L && mk[e + 1] == 0) e++;
                    kf_model_stretch(J, o, L, i, e, beta, &rng);
                    i = e + 1;
                }
            } else if (J->mode == 3) {                           /* ADDED: genome window */
                const unsigned char *c = J->cand + J->off[r] * J->ncand + (int64_t)(att - 1) * L;
                for (int i = 0; i < L; i++) if (mk[i] == 0) o[i] = c[i];
            } else if (J->mode == 1) {
                for (int k = 0; k < nfree; k++) pool[k] = s[pos[k]];
                for (int k = nfree - 1; k > 0; k--) { int j = kf_below(&rng, k + 1); unsigned char x = pool[k]; pool[k] = pool[j]; pool[j] = x; }
                for (int k = 0; k < nfree; k++) o[pos[k]] = pool[k];
            } else {
                for (int i = 0; i < L; ) {
                    if (mk[i]) { i++; continue; }
                    int e = i; while (e + 1 < L && mk[e + 1] == 0) e++;
                    int lf = (i > 0 && s[i - 1] < 4), rf = (e + 1 < L && s[e + 1] < 4), n = 0;
                    if (lf) pool[n++] = s[i - 1];
                    for (int k = i; k <= e; k++) pool[n++] = s[k];
                    if (rf) pool[n++] = s[e + 1];
                    kf_dishuffle(pool, n, &rng, ed, tmp);
                    for (int k = i; k <= e; k++) o[k] = pool[k - i + lf];
                    i = e + 1;
                }
            }
            found = J->rescan ? kf_new_match(J, o, mk, L, &rng) : 0;
        } while (found && att < J->max_attempts && (J->mode != 3 || att < J->ncand));
        J->attempts[r] = att; J->limit[r] = (unsigned char)(found != 0);
    }
    free(beta); free(pool); free(ed); free(tmp); free(pos);
    return NULL;
}

/* Returns total feature count (features written to feat_out [cap x 4: read, motif, start, strand] if it fits),
   or < 0 on error (-1 memory, -2 arguments). est: 0 = model given (mono, trans), 1 = estimate from the reads'
   non-kept bases (order and position-specificity as given; position-specific requires all reads of length Lm);
   est writes the model into mono / trans (caller sizes them). mask_out: 0 redrawn, 1 kept (feature or flank),
   2 kept (non-ACGT). */
long tss_keep_features(const unsigned char *seq, const int64_t *off, int n,
                       const double *pwm, const int *pw, int nm, double target_p, int fixed_thr, int flanks,
                       int mode, int order, int Lm, double *mono, double *trans, int est,
                       int rescan, int max_attempts, uint64_t seed, int nthreads,
                       unsigned char *out, unsigned char *mask_out, int *attempts, unsigned char *limit,
                       int *nfeat, int *feat_out, long cap)
{
    if (mode == 3 && (!kf_cand || kf_ncand < 1)) return -2;
    if (n < 0 || nm < 0 || mode < 0 || mode > 3 || order < 0 || order > 1 || Lm < 0 || max_attempts < 1 || target_p <= 0) return -2;
    if (mode == 0 && Lm > 0)
        for (int r = 0; r < n; r++) if (off[r + 1] - off[r] != Lm) return -2;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > n && n > 0) nthreads = n;
    int64_t *poff = malloc(sizeof(int64_t) * ((size_t)nm + 1));
    double *scale = malloc(sizeof(double) * ((size_t)nm + 1));
    KFJob *jobs = calloc((size_t)nthreads, sizeof(KFJob));
    pthread_t *th = malloc(sizeof(pthread_t) * (size_t)nthreads);
    if (!poff || !scale || !jobs || !th) { free(poff); free(scale); free(jobs); free(th); return -1; }
    poff[0] = 0;
    for (int m = 0; m < nm; m++) {
        poff[m + 1] = poff[m] + 4 * (int64_t)pw[m];
        double le = 0;                                         /* genint: expected score under 0.25 each */
        for (int i = 0; i < pw[m]; i++) {
            double ps = 0;
            for (int b = 0; b < 4; b++) ps += 0.25 * pwm[poff[m] + b * pw[m] + i];
            if (ps > 0) le += log(ps);
        }
        scale[m] = exp(le - log(target_p));
    }
    for (int t = 0; t < nthreads; t++) {
        KFJob *J = &jobs[t];
        J->seq = seq; J->off = off; J->n = n; J->pwm = pwm; J->pw = pw; J->poff = poff; J->nm = nm; J->scale = scale;
        J->fixed_thr = fixed_thr; J->flanks = flanks; J->mode = mode; J->order = order; J->Lm = Lm;
        J->rescan = rescan; J->max_attempts = max_attempts; J->seed = seed; J->mono = mono; J->trans = trans;
        J->cand = kf_cand; J->ncand = kf_ncand;
        J->out = out; J->mask = mask_out; J->attempts = attempts; J->limit = limit; J->nfeat = nfeat;
        J->r0 = (int)((int64_t)n * t / nthreads); J->r1 = (int)((int64_t)n * (t + 1) / nthreads);
    }
    long rc = 0;
    int started = nthreads > 1 ? start_threads(th, nthreads, kf_detect, jobs, sizeof(KFJob)) : 0;
    for (int t = started; t < nthreads; t++) kf_detect(&jobs[t]);
    for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
    for (int t = 0; t < nthreads; t++) if (jobs[t].err) rc = jobs[t].err;
    if (rc == 0 && mode == 0 && est) {                       /* model from the non-kept bases, Laplace +1 */
        int C = Lm ? Lm : 1, T = Lm ? (Lm > 1 ? Lm - 1 : 1) : 1;
        double *mc = calloc(4 * (size_t)C, sizeof(double)), *tc = calloc(16 * (size_t)T, sizeof(double));
        if (!mc || !tc) rc = -1;
        else {
            for (int r = 0; r < n; r++) {
                const unsigned char *s = seq + off[r], *mk = mask_out + off[r];
                int L = (int)(off[r + 1] - off[r]);
                for (int i = 0; i < L; i++) {
                    if (mk[i]) continue;
                    mc[s[i] * C + (Lm ? i : 0)] += 1;
                    if (i > 0 && mk[i - 1] == 0) tc[(s[i - 1] * 4 + s[i]) * T + (Lm ? i - 1 : 0)] += 1;
                }
            }
            for (int i = 0; i < C; i++) {
                double tot = 0; for (int b = 0; b < 4; b++) tot += mc[b * C + i] + 1;
                for (int b = 0; b < 4; b++) mono[b * C + i] = (mc[b * C + i] + 1) / tot;
            }
            for (int j = 0; j < T; j++)
                for (int a = 0; a < 4; a++) {
                    double tot = 0; for (int b = 0; b < 4; b++) tot += tc[(a * 4 + b) * T + j] + 1;
                    for (int b = 0; b < 4; b++) trans[(a * 4 + b) * T + j] = (tc[(a * 4 + b) * T + j] + 1) / tot;
                }
        }
        free(mc); free(tc);
    }
    if (rc == 0) {
        started = nthreads > 1 ? start_threads(th, nthreads, kf_redraw, jobs, sizeof(KFJob)) : 0;
        for (int t = started; t < nthreads; t++) kf_redraw(&jobs[t]);
        for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
        for (int t = 0; t < nthreads; t++) if (jobs[t].err) rc = jobs[t].err;
    }
    if (rc == 0) {
        long tot = 0;
        for (int t = 0; t < nthreads; t++) tot += jobs[t].nf / 4;
        if (tot <= cap) {
            long k = 0;
            for (int t = 0; t < nthreads; t++) {
                if (jobs[t].nf) memcpy(feat_out + 4 * k, jobs[t].feat, sizeof(int) * (size_t)jobs[t].nf);
                k += jobs[t].nf / 4;
            }
        }
        rc = tot;
    }
    for (int t = 0; t < nthreads; t++) free(jobs[t].feat);
    free(poff); free(scale); free(jobs); free(th);
    return rc;
}
