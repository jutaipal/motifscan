//
// bestmatch.c — best database match of a PWM (bestmotif.c, J. Taipale 2026), included by tss_lib.c.
// Database: INLINED_MOTIFS of tss_motif_heatmap_v2.c (bestmotif's 1,232 HT-/CAP-SELEX motifs, identical
// matrices and order, plus 28 additional profiles; the caller selects which).
//
// Copied from bestmotif.c with a bm_ prefix (arithmetic unchanged): fastKmerscore, fastgappedKmerscore,
// cosine_similarity_k, cosine_similarity_gapped, eval_objective, apply_alpha_logodds,
// optimize_alpha_one_direction, Normalize_pwm, Log_ratio_pwm, Add_flanks, Align_pwm, contamination windows.
// CHANGED (results identical): matrices are plain double[4][...] arrays instead of struct normalized_pwm;
// the query's k-mer scores are computed once (bestmotif recomputed them for every database motif), database
// motifs run in parallel threads; no files are written (the alignment is returned for drawing in Python);
// allocation sizes as sizeof(T) * (width + 5) (bestmotif allocated width * sizeof(T) + 5 bytes and wrote
// width + 5 elements: heap overflow, abort on Linux).
//

/* no fused multiply-add: same rounding as bestmotif built without -march=native (alpha search) */
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC push_options
#pragma GCC optimize("fp-contract=off")
#endif

#define BM_MAXW 256                       /* bestmotif max_width_of_pwm */
static const double bm_pseudocount = 0.0001;

/* ---------------------------------------------------------------- copied k-mer scoring (bestmotif.c 451-557) */
static double bm_fastKmerscore (double **pwm, signed short int pwm_width, long long int kmer_sequence_value, signed short int kmer_length)
{
    signed short int nucleotide;
    signed short int rev_nucleotide;
    signed short int kmer_position;
    double score = 0;
    double revscore = 0;
    double best_score = -100;
    short int counter;
    signed short int pwm_position;
    signed short int current_position;
    long long int reverse_complement_kmer_sequence_value = 0;
    long long int current_reverse_complement_kmer_sequence_value;
    long long int current_kmer_sequence_value = kmer_sequence_value;

    for (counter = 0; counter < kmer_length; counter++)
    {
        reverse_complement_kmer_sequence_value <<= 2;
        reverse_complement_kmer_sequence_value |= (3 ^ (current_kmer_sequence_value & 3));
        current_kmer_sequence_value >>= 2;
    }

    for (pwm_position = 0; pwm_position < pwm_width - kmer_length; pwm_position++)
    {
        current_position = pwm_width-1-pwm_position;
        for(kmer_position = 0, score= 0, revscore = 0,
            current_kmer_sequence_value = kmer_sequence_value,
            current_reverse_complement_kmer_sequence_value = reverse_complement_kmer_sequence_value;
            kmer_position < kmer_length;
            kmer_position++, current_kmer_sequence_value >>= 2, current_reverse_complement_kmer_sequence_value >>= 2)
        {
            nucleotide = (current_kmer_sequence_value & 3);
            rev_nucleotide = (current_reverse_complement_kmer_sequence_value & 3);
            score += pwm[nucleotide][current_position-kmer_position];
            revscore += pwm[rev_nucleotide][current_position-kmer_position];
        }
        if (revscore > score) score = revscore;
        if (score >= best_score) best_score = score;
    }
    return (best_score);
}

static double bm_fastgappedKmerscore (double **pwm, signed short int pwm_width, long long int kmer_sequence_value, long long int kmer2_sequence_value, signed short int kmer_length, signed short int gap)
{
    signed short int nucleotide;
    signed short int rev_nucleotide;
    signed short int kmer_position;
    double score = 0;
    double revscore = 0;
    double best_score = -100;
    short int counter;
    signed short int pwm_position;
    signed short int current_position;
    long long int reverse_complement_kmer_sequence_value = 0;
    long long int current_reverse_complement_kmer_sequence_value;
    long long int current_kmer_sequence_value = kmer_sequence_value;
    long long int reverse_complement_kmer2_sequence_value = 0;
    long long int current_reverse_complement_kmer2_sequence_value;
    long long int current_kmer2_sequence_value = kmer2_sequence_value;

    for (counter = 0; counter < kmer_length; counter++)
    {
        reverse_complement_kmer_sequence_value <<= 2;
        reverse_complement_kmer2_sequence_value <<= 2;
        reverse_complement_kmer_sequence_value |= (3 ^ (current_kmer2_sequence_value & 3));
        reverse_complement_kmer2_sequence_value |= (3 ^ (current_kmer_sequence_value & 3));
        current_kmer_sequence_value >>= 2;
        current_kmer2_sequence_value >>= 2;
    }

    for (pwm_position = 0; pwm_position < pwm_width - kmer_length * 2 - gap; pwm_position++)
    {
        current_position = pwm_width-1-pwm_position;
        for(kmer_position = 0, score= 0, revscore = 0,
            current_kmer_sequence_value = kmer_sequence_value,
            current_reverse_complement_kmer_sequence_value = reverse_complement_kmer_sequence_value,
            current_kmer2_sequence_value = kmer2_sequence_value,
            current_reverse_complement_kmer2_sequence_value = reverse_complement_kmer2_sequence_value;
            kmer_position < kmer_length;
            kmer_position++,
            current_kmer_sequence_value >>= 2,
            current_reverse_complement_kmer_sequence_value >>= 2,
            current_kmer2_sequence_value >>= 2,
            current_reverse_complement_kmer2_sequence_value >>= 2)
        {
            nucleotide = (current_kmer_sequence_value & 3);
            rev_nucleotide = (current_reverse_complement_kmer_sequence_value & 3);
            score += pwm[nucleotide][current_position-kmer_position];
            revscore += pwm[rev_nucleotide][current_position-kmer_position];
            nucleotide = (current_kmer2_sequence_value & 3);
            rev_nucleotide = (current_reverse_complement_kmer2_sequence_value & 3);
            score += pwm[nucleotide][current_position-kmer_position-gap-kmer_length];
            revscore += pwm[rev_nucleotide][current_position-kmer_position-gap-kmer_length];
        }
        if (revscore > score) score = revscore;
        if (score >= best_score) best_score = score;
    }
    return (best_score);
}

/* ---------------------------------------------------------------- copied similarity (bestmotif.c 568-660) */
/* CHANGED: optional precomputed scores of pwm1 (qs, NULL = compute as the program) */
static long double bm_cosine_similarity_k(double **pwm1, short int w1, double **pwm2, short int w2, short int k,
                                          const double *qs)
{
    long double sum_x_squared = 0;
    long double sum_y_squared = 0;
    long double sum_xy = 0;
    long long int kmervalue;
    long double firstscore, secondscore;
    long long int last_kmer_value = (long long int)pow(4, k);

    for(kmervalue = last_kmer_value; kmervalue > 0; kmervalue--)
    {
        firstscore  = qs ? qs[last_kmer_value - kmervalue] : bm_fastKmerscore(pwm1, w1, kmervalue, k);
        secondscore = bm_fastKmerscore(pwm2, w2, kmervalue, k);
        sum_x_squared += pow(10, firstscore + firstscore);
        sum_y_squared += pow(10, secondscore + secondscore);
        sum_xy       += pow(10, firstscore + secondscore);
    }

    if (sum_x_squared <= 0 || sum_y_squared <= 0) return 0.0L;
    return sum_xy/(sqrt(sum_y_squared)*sqrt(sum_x_squared));
}

/* CHANGED: optional precomputed scores of pwm1 per gap (qs[gap] [pairs], NULL = compute) */
static long double bm_cosine_similarity_gapped(double **pwm1, short int w1, double **pwm2, short int w2,
                                               short int gappedkmerlength, short int max_pwm_width, double **qs)
{
    long double sum_x_squared = 0;
    long double sum_y_squared = 0;
    long double sum_xy = 0;
    long long int kmervalue, kmervalue2;
    long double firstscore, secondscore;
    short int gap;
    long long int last_kmer_value = (long long int)pow(4, gappedkmerlength);

    for(gap = max_pwm_width - 2 * gappedkmerlength; gap >= 0; gap--)
    {
        for(kmervalue = last_kmer_value; kmervalue > 0; kmervalue--)
        {
            for(kmervalue2 = last_kmer_value; kmervalue2 > 0; kmervalue2--)
            {
                firstscore  = qs ? qs[gap][(last_kmer_value - kmervalue) * last_kmer_value + (last_kmer_value - kmervalue2)]
                                 : bm_fastgappedKmerscore(pwm1, w1, kmervalue, kmervalue2, gappedkmerlength, gap);
                secondscore = bm_fastgappedKmerscore(pwm2, w2, kmervalue, kmervalue2, gappedkmerlength, gap);
                sum_x_squared += pow(10, firstscore + firstscore);
                sum_y_squared += pow(10, secondscore + secondscore);
                sum_xy       += pow(10, firstscore + secondscore);
            }
        }
    }

    if (sum_x_squared <= 0 || sum_y_squared <= 0) return 0.0L;
    return sum_xy/(sqrt(sum_y_squared)*sqrt(sum_x_squared));
}

static long double bm_eval_objective(double **pwm1, short int w1, double **pwm2, short int w2,
                                     short int firstlength, short int secondlength, short int gapped,
                                     short int gappedkmerlength, short int max_pwm_width)
{
    if (gapped == 1)
        return bm_cosine_similarity_gapped(pwm1, w1, pwm2, w2, gappedkmerlength, max_pwm_width, NULL);
    else
    {
        long double a = bm_cosine_similarity_k(pwm1, w1, pwm2, w2, firstlength, NULL);
        long double b = (firstlength != secondlength)
                        ? bm_cosine_similarity_k(pwm1, w1, pwm2, w2, secondlength, NULL)
                        : a;
        return 0.5L * (a + b);
    }
}

static void bm_apply_alpha_logodds(double **base_pwm, double **out_pwm, short int width, double alpha)
{
    for (short int b = 0; b < 4; b++)
        for (short int pos = 0; pos < width; pos++)
            out_pwm[b][pos] = base_pwm[b][pos] * alpha;
}

typedef struct { double best_alpha; long double best_obj; } bm_alpha_opt_result;

/* copied (bestmotif.c 662-788) without the verbose trace; CHANGED: malloc failure returns alpha 1 */
static bm_alpha_opt_result bm_optimize_alpha_one_direction(
    double **pwm_ref, short int w_ref, double **pwm_adj_base, double **pwm_adj_tmp, short int w_adj,
    short int firstlength, short int secondlength, short int gapped, short int gappedkmerlength,
    short int max_pwm_width)
{
    const int N = 25;
    double alphas[25];
    double a_min = 0.1;
    double a_max = 10.0;
    double log_min = log(a_min);
    double log_max = log(a_max);

    bm_alpha_opt_result res;
    res.best_alpha = 1.0;
    res.best_obj = -1.0L;

    for (int i = 0; i < N; i++)
    {
        double t = (double)i / (double)(N - 1);
        double a = exp(log_min + t * (log_max - log_min));
        alphas[i] = a;
        bm_apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, a);
        long double obj = bm_eval_objective(pwm_ref, w_ref, pwm_adj_tmp, w_adj, firstlength, secondlength,
                                            gapped, gappedkmerlength, max_pwm_width);
        if (obj > res.best_obj) { res.best_obj = obj; res.best_alpha = a; }
    }

    int best_i = 0;
    for (int i = 0; i < N; i++) if (fabs(alphas[i] - res.best_alpha) < 1e-15) { best_i = i; break; }
    int i_lo = (best_i > 0) ? best_i - 1 : best_i;
    int i_hi = (best_i < N - 1) ? best_i + 1 : best_i;
    double lo = alphas[i_lo];
    double hi = alphas[i_hi];
    if (lo > hi) { double tmp = lo; lo = hi; hi = tmp; }

    const int iters = 35;
    const double gr = (sqrt(5.0) - 1.0) / 2.0;
    double x1, x2;
    long double f1, f2;
    double log_lo = log(lo);
    double log_hi = log(hi);

    x1 = exp(log_hi - gr * (log_hi - log_lo));
    x2 = exp(log_lo + gr * (log_hi - log_lo));
    bm_apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, x1);
    f1 = bm_eval_objective(pwm_ref, w_ref, pwm_adj_tmp, w_adj, firstlength, secondlength, gapped, gappedkmerlength, max_pwm_width);
    bm_apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, x2);
    f2 = bm_eval_objective(pwm_ref, w_ref, pwm_adj_tmp, w_adj, firstlength, secondlength, gapped, gappedkmerlength, max_pwm_width);

    for (int it = 0; it < iters; it++)
    {
        if (f1 < f2)
        {
            log_lo = log(x1);
            x1 = x2;
            f1 = f2;
            x2 = exp(log_lo + gr * (log_hi - log_lo));
            bm_apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, x2);
            f2 = bm_eval_objective(pwm_ref, w_ref, pwm_adj_tmp, w_adj, firstlength, secondlength, gapped, gappedkmerlength, max_pwm_width);
        }
        else
        {
            log_hi = log(x2);
            x2 = x1;
            f2 = f1;
            x1 = exp(log_hi - gr * (log_hi - log_lo));
            bm_apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, x1);
            f1 = bm_eval_objective(pwm_ref, w_ref, pwm_adj_tmp, w_adj, firstlength, secondlength, gapped, gappedkmerlength, max_pwm_width);
        }
    }
    if (f1 > f2) { res.best_alpha = x1; res.best_obj = f1; }
    else         { res.best_alpha = x2; res.best_obj = f2; }
    return res;
}

/* ---------------------------------------------------------------- matrices (bestmotif Normalize_pwm,
   Log_ratio_pwm, Add_flanks on double[4][BM_MAXW + 5]) */
typedef struct { double *row[4]; short int width; } BmPwm;

static int bm_alloc(BmPwm *p)
{
    for (int b = 0; b < 4; b++) {
        p->row[b] = calloc(BM_MAXW + 5, sizeof(double));
        if (!p->row[b]) return -1;
    }
    p->width = 0;
    return 0;
}
static void bm_release(BmPwm *p) { for (int b = 0; b < 4; b++) free(p->row[b]); }

static void bm_normalize(BmPwm *n)            /* Normalize_pwm, negative values not allowed */
{
    for (short int position = 0; position < n->width; position++) {
        double total_nucleotides = 0;
        for (int counter = 0; counter < 4; counter++)
            if (n->row[counter][position] > 0) total_nucleotides += n->row[counter][position];
        for (int counter = 0; counter < 4; counter++) {
            double normalized_value = n->row[counter][position] / total_nucleotides;
            if (normalized_value < 0) normalized_value = 0;
            n->row[counter][position] = normalized_value;
        }
    }
}

static void bm_log_ratio(BmPwm *p)            /* Log_ratio_pwm */
{
    for (short int pwm_position = 0; pwm_position < p->width; pwm_position++)
        for (int line = 0; line <= 3; line++)
            p->row[line][pwm_position] = log10((p->row[line][pwm_position] + bm_pseudocount) / (bm_pseudocount + 1 - p->row[line][pwm_position]));
}

static int bm_add_flanks(BmPwm *p, short int length, double fill_value)     /* Add_flanks */
{
    short int nucleotide;
    short int pwm_position = p->width + 2 * length;
    if (pwm_position >= BM_MAXW) return -1;
    for ( ; pwm_position >= p->width + length; pwm_position--) for (nucleotide = 0; nucleotide < 4; nucleotide++) p->row[nucleotide][pwm_position] = fill_value;
    for ( ; pwm_position >= length; pwm_position--) for (nucleotide = 0; nucleotide < 4; nucleotide++) p->row[nucleotide][pwm_position] = p->row[nucleotide][pwm_position-length];
    for ( ; pwm_position >= 0; pwm_position--) for (nucleotide = 0; nucleotide < 4; nucleotide++) p->row[nucleotide][pwm_position] = fill_value;
    p->width = p->width + 2 * length;
    return 0;
}

static void bm_load(BmPwm *p, const double *m, int w, int stride)     /* counts [4][stride] */
{
    p->width = (short int)w;
    for (int b = 0; b < 4; b++) for (int i = 0; i < w; i++) p->row[b][i] = m[b * stride + i];
}

/* ---------------------------------------------------------------- ADDED: fast gapped similarity
   Same definition as bm_cosine_similarity_gapped (best score of each gapped k-mer pair over the scanned
   windows, either strand; cosine of 10^score), computed from half-k-mer window sums H[v][end] instead of
   re-adding 2k bases per pair, position and gap; 10^(a+b) as 10^a * 10^b. Differences to the program are
   rounding only (~1e-16 relative); exact=True in Python uses the program's loop. */
static void bm_half_table(double **pwm, int W, int k, double *H)          /* H[v * W + end] */
{
    int n = 1 << (2 * k);
    for (int v = 0; v < n; v++)
        for (int e = 0; e < W; e++) {
            double s = 0;
            if (e >= k - 1)
                for (int kp = 0; kp < k; kp++) s += pwm[(v >> (2 * kp)) & 3][e - kp];
            H[(size_t)v * W + e] = s;
        }
}

static int bm_rc(int v, int k)
{
    int r = 0;
    for (int i = 0; i < k; i++) { r = (r << 2) | (3 ^ (v & 3)); v >>= 2; }
    return r;
}

/* best[a * n + b] for one gap (a = kmer1 at the right, b = kmer2 at the left, as fastgappedKmerscore) */
static void bm_gapped_best(const double *H, const int *rcv, int W, int k, int gap, double *best)
{
    int n = 1 << (2 * k);
    int lo = 2 * k + gap;                       /* current_position from W-1 down to 2k + gap */
    for (int a = 0; a < n; a++) {
        const double *Ha = H + (size_t)a * W, *Hra = H + (size_t)rcv[a] * W;
        for (int b = 0; b < n; b++) {
            const double *Hb = H + (size_t)b * W, *Hrb = H + (size_t)rcv[b] * W;
            double bs = -100;
            for (int cp = lo; cp < W; cp++) {
                double f = Ha[cp] + Hb[cp - gap - k];
                double r = Hrb[cp] + Hra[cp - gap - k];
                double m = r > f ? r : f;
                if (m >= bs) bs = m;
            }
            best[(size_t)a * n + b] = bs;
        }
    }
}

typedef struct { int k, n, maxgap; double **q10; long double *qsq; } BmFastQ;   /* query cache per gap */

static long double bm_gapped_fast(const BmFastQ *Q, double **pwm2, int w2, int max_pwm_width, double *H, double *best,
                                  const int *rcv)
{
    int k = Q->k, n = Q->n;
    bm_half_table(pwm2, w2, k, H);
    long double sx = 0, sy = 0, sxy = 0;
    for (int gap = max_pwm_width - 2 * k; gap >= 0; gap--) {
        bm_gapped_best(H, rcv, w2, k, gap, best);
        const double *q = Q->q10[gap];
        sx += Q->qsq[gap];
        for (size_t i = 0; i < (size_t)n * n; i++) {
            double d = pow(10, best[i]);
            sy += (long double)d * d;
            sxy += (long double)q[i] * d;
        }
    }
    if (sx <= 0 || sy <= 0) return 0.0L;
    return sxy / (sqrtl(sy) * sqrtl(sx));
}

/* ---------------------------------------------------------------- database search */
typedef struct {
    const BmPwm *qbase; const int *sel; int nsel; atomic_int *next;
    short int k1, k2, gapped, gk; int adjust; short int flank;
    const double *qs1, *qs2; double **qsg; int qsg_maxgap;
    double *score, *alpha; int *adjusted; int err;
    const BmFastQ *fq;                             /* fast gapped mode (NULL = program's loop) */
} BmWork;

static void *bm_worker(void *arg)
{
    BmWork *w = arg;
    BmPwm db, q, d;
    if (bm_alloc(&db) || bm_alloc(&q) || bm_alloc(&d)) { w->err = 1; bm_release(&db); bm_release(&q); bm_release(&d); return NULL; }
    double *s1[4], *s2[4];
    for (int b = 0; b < 4; b++) { s1[b] = malloc(sizeof(double) * (BM_MAXW + 5)); s2[b] = malloc(sizeof(double) * (BM_MAXW + 5)); }
    double *fH = NULL, *fbest = NULL; int *rcv = NULL;
    if (w->fq) {
        int n = w->fq->n;
        fH = malloc(sizeof(double) * (size_t)n * (BM_MAXW + 5)); fbest = malloc(sizeof(double) * (size_t)n * n);
        rcv = malloc(sizeof(int) * n);
        if (rcv) for (int v = 0; v < n; v++) rcv[v] = bm_rc(v, w->fq->k);
    }
    for (int b = 0; b < 4; b++) if (!s1[b] || !s2[b]) w->err = 1;
    if (w->fq && (!fH || !fbest || !rcv)) w->err = 1;
    if (w->err) goto done;
    for (;;) {
        int i = atomic_fetch_add(w->next, 1);
        if (i >= w->nsel) break;
        const InlinedMotif *m = tss_motif_entry(w->sel[i]);   /* CHANGED: database or a registered matrix */
        if (!m) { w->score[i] = -1.0; continue; }
        bm_load(&db, &m->matrix[0][0], m->width, 128);
        bm_normalize(&db); bm_log_ratio(&db);
        short int max_pwm_width = (w->qbase->width > db.width) ? w->qbase->width : db.width;
        short int gk = w->gk;
        if (w->gapped == 1 && max_pwm_width < gk * 2) gk = max_pwm_width / 2;
        q.width = w->qbase->width; d.width = db.width;
        for (int b = 0; b < 4; b++) {
            memcpy(q.row[b], w->qbase->row[b], sizeof(double) * w->qbase->width);
            memcpy(d.row[b], db.row[b], sizeof(double) * db.width);
        }
        if (bm_add_flanks(&q, w->flank, -0.60206) || bm_add_flanks(&d, w->flank, -0.60206)) { w->score[i] = NAN; continue; }
        long double onetwo, twoone, gapped_correlation = 0;
        int cached = (w->gapped == 1) ? (gk == w->gk && max_pwm_width - 2 * gk <= w->qsg_maxgap) : 1;
        if (w->gapped == 1) {
            onetwo = twoone = 0;
            if (w->fq && gk == w->fq->k && max_pwm_width - 2 * gk <= w->fq->maxgap)
                gapped_correlation = bm_gapped_fast(w->fq, d.row, d.width, max_pwm_width, fH, fbest, rcv);
            else
                gapped_correlation = bm_cosine_similarity_gapped(q.row, q.width, d.row, d.width, gk, max_pwm_width,
                                                                 cached ? w->qsg : NULL);
        } else {
            onetwo = bm_cosine_similarity_k(q.row, q.width, d.row, d.width, w->k1, w->qs1);
            twoone = (w->k1 != w->k2) ? bm_cosine_similarity_k(q.row, q.width, d.row, d.width, w->k2, w->qs2) : onetwo;
        }
        long double candidate_score = (w->gapped == 1) ? gapped_correlation : (0.5L * (onetwo + twoone));
        double cand_alpha = 1.0; int cand_adj = 0;
        if (w->adjust) {                                   /* bestmotif -a, per candidate */
            bm_alpha_opt_result r12 = bm_optimize_alpha_one_direction(q.row, q.width, d.row, s2, d.width,
                                          w->k1, w->k2, w->gapped, gk, max_pwm_width);
            bm_alpha_opt_result r21 = bm_optimize_alpha_one_direction(d.row, d.width, q.row, s1, q.width,
                                          w->k1, w->k2, w->gapped, gk, max_pwm_width);
            long double onetwo_used = 0, twoone_used = 0, gapped_used = 0;
            if (r12.best_obj > r21.best_obj || fabsl(r12.best_obj - r21.best_obj) < 1e-18L) {
                cand_alpha = r12.best_alpha; cand_adj = 2;
                bm_apply_alpha_logodds(d.row, s2, d.width, cand_alpha);
                onetwo_used = bm_cosine_similarity_k(q.row, q.width, s2, d.width, w->k1, NULL);
                twoone_used = (w->k1 != w->k2) ? bm_cosine_similarity_k(q.row, q.width, s2, d.width, w->k2, NULL) : onetwo_used;
                if (w->gapped == 1) gapped_used = bm_cosine_similarity_gapped(q.row, q.width, s2, d.width, gk, max_pwm_width, NULL);
            } else {
                cand_alpha = r21.best_alpha; cand_adj = 1;
                bm_apply_alpha_logodds(q.row, s1, q.width, cand_alpha);
                onetwo_used = bm_cosine_similarity_k(s1, q.width, d.row, d.width, w->k1, NULL);
                twoone_used = (w->k1 != w->k2) ? bm_cosine_similarity_k(s1, q.width, d.row, d.width, w->k2, NULL) : onetwo_used;
                if (w->gapped == 1) gapped_used = bm_cosine_similarity_gapped(s1, q.width, d.row, d.width, gk, max_pwm_width, NULL);
            }
            candidate_score = (w->gapped == 1) ? gapped_used : (0.5L * (onetwo_used + twoone_used));
        }
        w->score[i] = (double)candidate_score;
        w->alpha[i] = cand_alpha; w->adjusted[i] = cand_adj;
    }
done:
    for (int b = 0; b < 4; b++) { free(s1[b]); free(s2[b]); }
    free(fH); free(fbest); free(rcv);
    bm_release(&db); bm_release(&q); bm_release(&d);
    return NULL;
}

/* query counts [4][w] (row stride w). sel: database indices. score/alpha/adjusted per selected motif
   (score as bestmotif's candidate_score, cast to double after the long double computation). */
int tss_best_match(const double *query, int w, int gapped, int k1, int k2, int adjust, const int *sel, int nsel,
                   int nthreads, int fast, double *score, double *alpha, int *adjusted)
{
    if (w < 1 || w > 128 || nsel < 0 || nthreads < 1) return -2;
    short int firstlength = k1, secondlength = k2, gk = 4;
    if (gapped) { secondlength = k2 - k2 % 2; gk = secondlength / 2; firstlength = gk; }
    if (firstlength < 1 || secondlength < 1 || firstlength > 12 || secondlength > 12) return -2;
    BmPwm qb, qf;
    if (bm_alloc(&qb) || bm_alloc(&qf)) { bm_release(&qb); bm_release(&qf); return -1; }
    bm_load(&qb, query, w, w);
    bm_normalize(&qb); bm_log_ratio(&qb);
    short int flank = ((firstlength > secondlength) ? firstlength : secondlength) - 2;
    /* query k-mer scores once (flanked query is the same for every database motif) */
    qf.width = qb.width;
    for (int b = 0; b < 4; b++) memcpy(qf.row[b], qb.row[b], sizeof(double) * qb.width);
    int rc = 0, use_fast = 0;
    double *qs1 = NULL, *qs2 = NULL, **qsg = NULL; int maxgap = -1;
    BmFastQ fq = {0, 0, -1, NULL, NULL};
    if (bm_add_flanks(&qf, flank, -0.60206)) { rc = -2; goto out; }
    if (!gapped) {
        long long n1 = (long long)pow(4, firstlength), n2 = (long long)pow(4, secondlength);
        qs1 = malloc(sizeof(double) * n1); qs2 = malloc(sizeof(double) * n2);
        if (!qs1 || !qs2) { rc = -1; goto out; }
        for (long long v = n1; v > 0; v--) qs1[n1 - v] = bm_fastKmerscore(qf.row, qf.width, v, firstlength);
        for (long long v = n2; v > 0; v--) qs2[n2 - v] = bm_fastKmerscore(qf.row, qf.width, v, secondlength);
    } else if (fast && !adjust) {                      /* fast: query 10^score per gap (ADDED) */
        int maxw = w;
        for (int i = 0; i < nsel; i++) {                      /* CHANGED: bounds-checked accessor */
            const InlinedMotif *mi = tss_motif_entry(sel[i]);
            if (mi && mi->width > maxw) maxw = mi->width;
        }
        maxgap = maxw - 2 * gk;
        int n = 1 << (2 * gk);
        fq.k = gk; fq.n = n; fq.maxgap = maxgap;
        fq.q10 = calloc(maxgap + 1 > 0 ? maxgap + 1 : 1, sizeof(double *));
        fq.qsq = calloc(maxgap + 1 > 0 ? maxgap + 1 : 1, sizeof(long double));
        double *H = malloc(sizeof(double) * (size_t)n * qf.width), *best = malloc(sizeof(double) * (size_t)n * n);
        int *rcv = malloc(sizeof(int) * n);
        if (!fq.q10 || !fq.qsq || !H || !best || !rcv) { free(H); free(best); free(rcv); rc = -1; goto out; }
        for (int v = 0; v < n; v++) rcv[v] = bm_rc(v, gk);
        bm_half_table(qf.row, qf.width, gk, H);
        for (int gap = 0; gap <= maxgap; gap++) {
            fq.q10[gap] = malloc(sizeof(double) * (size_t)n * n);
            if (!fq.q10[gap]) { rc = -1; break; }
            bm_gapped_best(H, rcv, qf.width, gk, gap, best);
            long double s = 0;
            for (size_t i = 0; i < (size_t)n * n; i++) { double x = pow(10, best[i]); fq.q10[gap][i] = x; s += (long double)x * x; }
            fq.qsq[gap] = s;
        }
        free(H); free(best); free(rcv);
        if (rc) goto out;
        use_fast = 1;
    } else {                                           /* per gap, up to the widest selected motif */
        int maxw = w;
        for (int i = 0; i < nsel; i++) {                      /* CHANGED: bounds-checked accessor */
            const InlinedMotif *mi = tss_motif_entry(sel[i]);
            if (mi && mi->width > maxw) maxw = mi->width;
        }
        maxgap = maxw - 2 * gk;
        long long n = (long long)pow(4, gk);
        qsg = calloc(maxgap + 1 > 0 ? maxgap + 1 : 1, sizeof(double *));      /* maxgap < 0: no gap fits */
        if (!qsg) { rc = -1; goto out; }
        for (int gap = 0; gap <= maxgap; gap++) {
            qsg[gap] = malloc(sizeof(double) * n * n);
            if (!qsg[gap]) { rc = -1; goto out; }
            for (long long a = n; a > 0; a--)
                for (long long b = n; b > 0; b--)
                    qsg[gap][(n - a) * n + (n - b)] = bm_fastgappedKmerscore(qf.row, qf.width, a, b, gk, gap);
        }
    }
    {
        BmWork *wk = calloc(nthreads, sizeof(BmWork)); pthread_t *th = malloc(sizeof(pthread_t) * nthreads);
        atomic_int next; atomic_store(&next, 0);
        if (!wk || !th) { free(wk); free(th); rc = -1; goto out; }
        for (int t = 0; t < nthreads; t++)
            wk[t] = (BmWork){ &qb, sel, nsel, &next, firstlength, secondlength, (short int)(gapped ? 1 : 0), gk,
                              adjust, flank, qs1, qs2, qsg, maxgap, score, alpha, adjusted, 0,
                              use_fast ? &fq : NULL };
        int started = start_threads(th, nthreads, bm_worker, wk, sizeof(BmWork));
        if (started == 0) bm_worker(&wk[0]);
        for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
        for (int t = 0; t < nthreads; t++) if (wk[t].err) rc = -1;
        free(wk); free(th);
    }
out:
    free(qs1); free(qs2);
    if (qsg) { for (int gap = 0; gap <= maxgap; gap++) free(qsg[gap]); free(qsg); }
    if (fq.q10) { for (int gap = 0; gap <= fq.maxgap; gap++) free(fq.q10[gap]); free(fq.q10); }
    free(fq.qsq);
    bm_release(&qb); bm_release(&qf);
    return rc;
}

/* contamination: windows of 10 bases from sequences (blob of NUL-terminated ACGT strings), each scored as a
   PWM (1000 for the base, 0 otherwise) as bestmotif's score_one_contam_window. Returns number of windows. */
int tss_best_match_contam(const double *query, int w, int gapped, int k1, int k2, const char *seqs, int nseq,
                          double *score_out, int max_out, int fast)
{
    short int firstlength = k1, secondlength = k2, gk = 4;
    if (gapped) { secondlength = k2 - k2 % 2; gk = secondlength / 2; firstlength = gk; }
    BmPwm qb, q, c;
    if (bm_alloc(&qb) || bm_alloc(&q) || bm_alloc(&c)) { bm_release(&qb); bm_release(&q); bm_release(&c); return -1; }
    bm_load(&qb, query, w, w);
    bm_normalize(&qb); bm_log_ratio(&qb);
    short int flank = ((firstlength > secondlength) ? firstlength : secondlength) - 2;
    int n = 0;
    const char *s = seqs;
    /* ADDED: fast gapped path, as tss_best_match (query 10^score per gap, half-k-mer window sums) */
    BmFastQ fq = {0, 0, -1, NULL, NULL};
    double *fH = NULL, *fbest = NULL; int *rcv = NULL;
    int use_fast = 0;
    if (fast && gapped && (w > 10 ? w : 10) >= 2 * gk) {
        int maxgap = (w > 10 ? w : 10) - 2 * gk, nn = 1 << (2 * gk);
        fq.k = gk; fq.n = nn; fq.maxgap = maxgap;
        fq.q10 = calloc(maxgap + 1, sizeof(double *)); fq.qsq = calloc(maxgap + 1, sizeof(long double));
        fH = malloc(sizeof(double) * (size_t)nn * (BM_MAXW + 5)); fbest = malloc(sizeof(double) * (size_t)nn * nn);
        rcv = malloc(sizeof(int) * nn);
        BmPwm qf;
        if (fq.q10 && fq.qsq && fH && fbest && rcv && !bm_alloc(&qf)) {
            for (int v = 0; v < nn; v++) rcv[v] = bm_rc(v, gk);
            qf.width = qb.width;
            for (int b = 0; b < 4; b++) memcpy(qf.row[b], qb.row[b], sizeof(double) * qb.width);
            bm_add_flanks(&qf, flank, -0.60206);
            bm_half_table(qf.row, qf.width, gk, fH);
            use_fast = 1;
            for (int gap = 0; gap <= maxgap && use_fast; gap++) {
                fq.q10[gap] = malloc(sizeof(double) * (size_t)nn * nn);
                if (!fq.q10[gap]) { use_fast = 0; break; }
                bm_gapped_best(fH, rcv, qf.width, gk, gap, fbest);
                long double sq = 0;
                for (size_t i = 0; i < (size_t)nn * nn; i++) { double x = pow(10, fbest[i]); fq.q10[gap][i] = x; sq += (long double)x * x; }
                fq.qsq[gap] = sq;
            }
            bm_release(&qf);
        }
    }
    for (int si = 0; si < nseq; si++, s += strlen(s) + 1) {
        int len = (int)strlen(s);
        for (int wi = 0; wi + 10 <= len && n < max_out; wi++) {
            c.width = 10;
            for (int pos = 0; pos < 10; pos++) {
                char ch = s[wi + pos];
                int b = (ch == 'C' || ch == 'c') ? 1 : (ch == 'G' || ch == 'g') ? 2 : (ch == 'T' || ch == 't' || ch == 'U' || ch == 'u') ? 3 : 0;
                for (int row = 0; row < 4; row++) c.row[row][pos] = (row == b) ? 1000.0 : 0.0;
            }
            bm_normalize(&c); bm_log_ratio(&c);
            short int max_pwm_width = (qb.width > c.width) ? qb.width : c.width;
            short int gkl = gk;
            if (gapped && max_pwm_width < gkl * 2) gkl = max_pwm_width / 2;
            q.width = qb.width;
            for (int b = 0; b < 4; b++) memcpy(q.row[b], qb.row[b], sizeof(double) * qb.width);
            bm_add_flanks(&q, flank, -0.60206); bm_add_flanks(&c, flank, -0.60206);
            if (use_fast && gkl == gk && max_pwm_width - 2 * gk <= fq.maxgap)
                score_out[n++] = (double)bm_gapped_fast(&fq, c.row, c.width, max_pwm_width, fH, fbest, rcv);
            else
                score_out[n++] = (double)bm_eval_objective(q.row, q.width, c.row, c.width, firstlength, secondlength,
                                                           gapped ? 1 : 0, gkl, max_pwm_width);
        }
    }
    if (fq.q10) { for (int gap = 0; gap <= fq.maxgap; gap++) free(fq.q10[gap]); free(fq.q10); }
    free(fq.qsq); free(fH); free(fbest); free(rcv);
    bm_release(&qb); bm_release(&q); bm_release(&c);
    return n;
}

/* Align_pwm (bestmotif.c 813-889) of the query (normalized frequencies) to database motif idx (flanked with
   query-width columns of 0.25). out: strand (1 / -1), position, position_score[w] of the returned orientation,
   and the oriented query frequencies [4][w]. */
int tss_best_match_align(const double *query, int w, int idx, int *strand_out, int *position_out,
                         double *position_score_out, double *oriented_out)
{
    if (idx < 0 || w < 1 || w > 128) return -2;   /* CHANGED: registered matrices too (checked below) */
    BmPwm qp, rc, mfp;
    if (bm_alloc(&qp) || bm_alloc(&rc) || bm_alloc(&mfp)) { bm_release(&qp); bm_release(&rc); bm_release(&mfp); return -1; }
    bm_load(&qp, query, w, w); bm_normalize(&qp);
    const InlinedMotif *m = tss_motif_entry(idx);             /* CHANGED: database or a registered matrix */
    if (!m) { bm_release(&qp); bm_release(&rc); bm_release(&mfp); return -3; }
    bm_load(&mfp, &m->matrix[0][0], m->width, 128); bm_normalize(&mfp);
    bm_add_flanks(&mfp, (short int)w, 0.25);
    rc.width = qp.width;                                  /* Reverse_complement_normalized_pwm */
    for (int position = 0; position < qp.width; position++)
        for (int counter = 0; counter < 4; counter++) rc.row[3 - counter][qp.width - 1 - position] = qp.row[counter][position];
    double *ps_f = calloc(w + 5, sizeof(double)), *ps_r = calloc(w + 5, sizeof(double)), *ps = calloc(w + 5, sizeof(double));
    double best = -10000000; int best_pos_f = 0, best_pos_r = 0, strand_f = 0, strand_r = 0;
    BmPwm *cur = &qp;
    for (int strand = 1; strand > -2; strand -= 2) {
        for (int position = 0; position < mfp.width - cur->width; position++) {
            double current_difference = 0;
            for (int current_position = 0; current_position < cur->width; current_position++) {
                double x_ic = 2, y_ic = 2, manhattan_distance = 0;
                for (int nucleotide = 0; nucleotide < 4; nucleotide++) {
                    double mf = mfp.row[nucleotide][position + current_position], qf = cur->row[nucleotide][current_position];
                    x_ic += mf * log2(mf + bm_pseudocount);
                    y_ic += qf * log2(qf + bm_pseudocount);
                    manhattan_distance += fabs(mf - qf);
                }
                double max_ic = x_ic; if (y_ic > max_ic) max_ic = y_ic;
                ps[current_position] = max_ic * (1 - manhattan_distance);
                current_difference += ps[current_position];
            }
            if (current_difference > best) {
                best = current_difference;
                if (strand == 1) { best_pos_f = position; strand_f = strand; memcpy(ps_f, ps, sizeof(double) * w); }
                else { best_pos_r = position; strand_r = strand; memcpy(ps_r, ps, sizeof(double) * w); }
            }
        }
        cur = &rc;
    }
    int use_rc = (strand_r == -1);                        /* program: returns rc_qp if its match.strand == -1 */
    *strand_out = use_rc ? -1 : strand_f;
    *position_out = use_rc ? best_pos_r : best_pos_f;
    memcpy(position_score_out, use_rc ? ps_r : ps_f, sizeof(double) * w);
    BmPwm *o = use_rc ? &rc : &qp;
    for (int b = 0; b < 4; b++) for (int i = 0; i < w; i++) oriented_out[b * w + i] = o->row[b][i];
    free(ps_f); free(ps_r); free(ps);
    bm_release(&qp); bm_release(&rc); bm_release(&mfp);
    return 0;
}

/* ADDED: prefilter score per database motif = bestmotif's Align_pwm score (best over offsets and strands of
   sum over query columns of max_ic * (1 - Manhattan distance)), query frequencies vs database frequencies
   flanked with query-width columns of 0.25 */
int tss_best_match_alignscores(const double *query, int w, const int *sel, int nsel, double *out)
{
    if (w < 1 || w > 128) return -2;
    BmPwm qp, rc, mfp;
    if (bm_alloc(&qp) || bm_alloc(&rc) || bm_alloc(&mfp)) { bm_release(&qp); bm_release(&rc); bm_release(&mfp); return -1; }
    bm_load(&qp, query, w, w); bm_normalize(&qp);
    rc.width = qp.width;
    for (int position = 0; position < qp.width; position++)
        for (int counter = 0; counter < 4; counter++) rc.row[3 - counter][qp.width - 1 - position] = qp.row[counter][position];
    double qic[2][128];
    for (int s = 0; s < 2; s++) {
        BmPwm *c = s ? &rc : &qp;
        for (int j = 0; j < w; j++) { double y = 2; for (int n = 0; n < 4; n++) y += c->row[n][j] * log2(c->row[n][j] + bm_pseudocount); qic[s][j] = y; }
    }
    for (int i = 0; i < nsel; i++) {
        const InlinedMotif *m = tss_motif_entry(sel[i]);      /* CHANGED: database or a registered matrix */
        if (!m) { out[i] = -1.0; continue; }
        bm_load(&mfp, &m->matrix[0][0], m->width, 128); bm_normalize(&mfp);
        bm_add_flanks(&mfp, (short int)w, 0.25);
        double mic[BM_MAXW];
        for (int j = 0; j < mfp.width; j++) { double x = 2; for (int n = 0; n < 4; n++) x += mfp.row[n][j] * log2(mfp.row[n][j] + bm_pseudocount); mic[j] = x; }
        double best = -10000000;
        for (int s = 0; s < 2; s++) {
            BmPwm *c = s ? &rc : &qp;
            for (int position = 0; position < mfp.width - w; position++) {
                double cd = 0;
                for (int j = 0; j < w; j++) {
                    double md = 0;
                    for (int n = 0; n < 4; n++) md += fabs(mfp.row[n][position + j] - c->row[n][j]);
                    double mx = mic[position + j] > qic[s][j] ? mic[position + j] : qic[s][j];
                    cd += mx * (1 - md);
                }
                if (cd > best) best = cd;
            }
        }
        out[i] = best;
    }
    bm_release(&qp); bm_release(&rc); bm_release(&mfp);
    return 0;
}

int tss_motif_db_count(void) { return INLINED_MOTIFS_COUNT; }
const char *tss_motif_db_name(int i) { const InlinedMotif *m = tss_motif_entry(i); return m ? m->name : NULL; }
int tss_motif_db_width(int i) { const InlinedMotif *m = tss_motif_entry(i); return m ? m->width : -1; }
void tss_motif_db_matrix(int i, double *out)       /* counts [4][width] */
{
    const InlinedMotif *m = tss_motif_entry(i);              /* CHANGED: bounds-checked */
    if (!m) return;
    for (int b = 0; b < 4; b++) for (int j = 0; j < m->width; j++) out[b * m->width + j] = m->matrix[b][j];
}

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
