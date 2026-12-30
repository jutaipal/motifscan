//
// seeds.c — local max k-mer seed finding (localmax-motif) for the tss_motif library; included by tss_lib.c.
//
// Functions copied from localmax-motif.c are marked; their only changes are marked CHANGED:
//   - background subtraction in double precision: signal - background * (signal total / background total).
//     The original multiplied by (long int)scale_factor, i.e. truncated the scale to an integer whenever
//     signal and background totals differ. lm_legacy_scale = 1 restores the original arithmetic (tests).
//   - allocation failure returns NULL instead of exit(); statistics are returned instead of printed.
// New code (below the copied functions): input reading (FASTA or one sequence per line, plain or gzipped),
// counting with region masks and threads, collection of local maxima into an array.
//

#define LM_NUM_FILES 2
#define LM_MAX_GAP_LENGTH 10
#define LM_SHIFTED_GAP_POSITIONS 1     /* as in localmax-motif.c */
static int lm_legacy_scale = 0;
void tss_seeds_set_legacy_scale(int on) { lm_legacy_scale = on ? 1 : 0; }

/* ----- copied from localmax-motif.c lines 565-568 (lm_compare_counts) ----- */
// Comparison function for qsort
static int lm_compare_counts(const void *a, const void *b) {
    return (*(long int*)b - *(long int*)a); // Sort in descending order
}

static int lm_compare_doubles_desc(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) ? 1 : (da > db) ? -1 : 0;
}

/* ----- copied from localmax-motif.c lines 570-623 (lm_smooth_kmer_counts) ----- */
// smooths counts if smooth parameter is set to 2
long int lm_smooth_kmer_counts(long int *****results,
                          short int file_number,
                          long int kmer,
                          short int kmer_length,
                          short int gap_position,
                          short int gap_length,
                          short int smooth) {
    
    // Return unsmoothed count if smooth is 0
    if (smooth != 2) {
        return results[file_number][kmer_length][gap_position][gap_length][kmer];
    }
    
    // Get original kmer count
    long int original_count = results[file_number][kmer_length][gap_position][gap_length][kmer];
    
    // Store neighbor counts (excluding original kmer)
    long int neighbor_counts[3 * kmer_length]; // Max neighbors: 3 options per position
    int count = 0;
    
    // Generate all Hamming distance 1 neighbors
    long int lowbit = 1;  // For A-C or G-T transitions
    long int highbit = 2; // For A-G or C-T transitions
    long int compared_kmer;
    
    for(short int position = 0; position < kmer_length; position++, lowbit <<= 2, highbit <<= 2) {
        // First substitution (A↔C, G↔T)
        compared_kmer = lowbit ^ kmer;
        neighbor_counts[count++] = results[file_number][kmer_length][gap_position][gap_length][compared_kmer];
        
        // Second substitution (A↔G, C↔T)
        compared_kmer = highbit ^ kmer;
        neighbor_counts[count++] = results[file_number][kmer_length][gap_position][gap_length][compared_kmer];
        
        // Third substitution (A↔T, C↔G)
        compared_kmer = lowbit ^ compared_kmer;
        neighbor_counts[count++] = results[file_number][kmer_length][gap_position][gap_length][compared_kmer];
    }
    
    // Sort counts in descending order
    qsort(neighbor_counts, count, sizeof(long int), lm_compare_counts);
    
    // Average top 10 neighbor counts (or all if less than 10)
    int top_n = (count < 10) ? count : 10;
    long int sum = 0;
    for(int i = 0; i < top_n; i++) {
        sum += neighbor_counts[i];
    }
    long int neighbor_average = sum / top_n;
    
    // Return 50-50 blend of original count and neighbor average
    return (original_count + neighbor_average) / 2;
}

/* F46 fix: subtract background per Hamming-1 neighbor BEFORE taking top-10 average,
   and apply identically to kmer1 and kmer2 (legacy mode keeps lm_smooth_kmer_counts). */
static double lm_smoothed_excess(long int *****results,
                                 short int file_number,
                                 long int kmer,
                                 short int kmer_length,
                                 short int gap_position,
                                 short int gap_length,
                                 int background_subtraction,
                                 double scale_factor) {
    long int *sig_tab = results[file_number][kmer_length][gap_position][gap_length];
    long int *bg_tab  = background_subtraction ? results[0][kmer_length][gap_position][gap_length] : NULL;
    double orig = (double)sig_tab[kmer] - (bg_tab ? (double)bg_tab[kmer] * scale_factor : 0.0);
    if (background_subtraction != 2) return orig;

    double nb_exc[3 * 20];
    int count = 0;
    long int lowbit = 1, highbit = 2;
    for (short int pos = 0; pos < kmer_length; pos++, lowbit <<= 2, highbit <<= 2) {
        long int nb1 = lowbit ^ kmer;
        long int nb2 = highbit ^ kmer;
        long int nb3 = lowbit ^ nb2;
        nb_exc[count++] = (double)sig_tab[nb1] - (double)bg_tab[nb1] * scale_factor;
        nb_exc[count++] = (double)sig_tab[nb2] - (double)bg_tab[nb2] * scale_factor;
        nb_exc[count++] = (double)sig_tab[nb3] - (double)bg_tab[nb3] * scale_factor;
    }
    qsort(nb_exc, count, sizeof(double), lm_compare_doubles_desc);
    int top_n = (count < 10) ? count : 10;
    double sum = 0.0;
    for (int i = 0; i < top_n; i++) sum += nb_exc[i];
    return 0.5 * (orig + sum / (double)top_n);
}

/* ADDED: shard rule for the length comparison in seed finding. The default rule is a ratio: a longer k-mer
   wins when its excess beats the shorter one's times kmer_length_difference_cutoff (0.35). Counts fall about
   four-fold per added base whatever the base carries, so a fixed ratio has no notion of how much of the
   excess a non-informative position would keep (1/4) or of the sampling noise. With the shard rule the longer
   k-mer wins only when its excess exceeds the shorter one's / 4 by z sampling deviations, which is the same
   statistic the extension step uses. */
static int lm_shard_len = 0;           /* 0 = ratio, 1 = shard, 2 = both rules in one counting pass */
static double lm_shard_z = 4.0;
void tss_seeds_set_shard_length(int on, double z) { lm_shard_len = on; lm_shard_z = z > 0 ? z : 4.0; }

/* ----- copied from localmax-motif.c lines 625-664 (lm_check_kmer) ----- */
// inline function to check if another kmer count is higher than current kmer
static inline int lm_check_kmer(
    long int *****results,
    short int file_number,
    short int current_kmer_length,
    short int current_gap_position,
    short int current_gap_length,
    long int compared_kmer,
    double kmer1_incidence,   /* CHANGED: double (exact for counts < 2^53) */
    int background_subtraction,
    double scale_factor,
    double kmer_length_difference_cutoff,
    short int original_kmer_length)  // Added parameter
{
    double kmer2_incidence;
    long int background;

    if (background_subtraction && !lm_legacy_scale) {   /* CHANGED: subtract per-neighbor background BEFORE top-10 smoothing */
        kmer2_incidence = lm_smoothed_excess(results, file_number, compared_kmer, current_kmer_length,
                                             current_gap_position, current_gap_length,
                                             background_subtraction, scale_factor);
    } else {
        kmer2_incidence = lm_smooth_kmer_counts(results, file_number, compared_kmer, current_kmer_length, current_gap_position, current_gap_length, background_subtraction);
        if (background_subtraction) {
            if (scale_factor >= 1.0) {
                background = lm_smooth_kmer_counts(results, 0, compared_kmer, current_kmer_length, current_gap_position, current_gap_length, background_subtraction);
                kmer2_incidence -= background * (long int)scale_factor;
            } else {
                background = lm_smooth_kmer_counts(results, 0, compared_kmer, current_kmer_length, current_gap_position, current_gap_length, background_subtraction);
                kmer2_incidence = kmer2_incidence * (long int)(1.0/scale_factor) - background;
            }
        }
    }
    
    // Regular comparison for same length kmers
    if (current_kmer_length == original_kmer_length) {
        return (kmer2_incidence > kmer1_incidence);
    }
    if (lm_shard_len) {   /* ADDED: shard rule, one added base at a time, against Poisson noise */
        int d = current_kmer_length - original_kmer_length;
        double raw = lm_smooth_kmer_counts(results, file_number, compared_kmer, current_kmer_length,
                                           current_gap_position, current_gap_length, background_subtraction);
        double sd = sqrt(fabs(raw) + fabs(kmer1_incidence) + 1.0);
        if (d < 0) {   /* ADDED: current k-mer longer than the compared one. Given the shorter k-mer's sites, those of the
                          longer one are a binomial thinning with f = 4^-|d|, so the noise of E_cur - E_short x f is
                          f (1 - f) (s + lambda^2 b), not s + E_cur (which was about 2.5 x too large and rejected real
                          7-mers against their 6-mer neighbour); s and b are the shorter k-mer's signal and background */
            double f = 1.0; for (int i = 0; i < -d; i++) f *= 0.25;
            double bgr = lm_smooth_kmer_counts(results, 0, compared_kmer, current_kmer_length, current_gap_position, current_gap_length, background_subtraction);
            sd = sqrt(f * (1.0 - f) * (fabs(raw) + scale_factor * scale_factor * fabs(bgr)) + 1.0);
        }
        if (d > 0) {                                     /* longer: must beat the shorter one's sphere share */
            double share = kmer1_incidence;
            for (int i = 0; i < d; i++) share *= 0.25;
            return (kmer2_incidence - share > lm_shard_z * sd);
        }
        double share = kmer2_incidence;                  /* shorter: the current k-mer must beat its share */
        for (int i = 0; i < -d; i++) share *= 0.25;
        return (kmer1_incidence - share <= lm_shard_z * sd);
    }
    // For longer kmers, divide kmer1 by cutoff
    else if (current_kmer_length > original_kmer_length) {
        return (kmer2_incidence > kmer1_incidence * kmer_length_difference_cutoff);
    }
    // For shorter kmers, multiply kmer2 by cutoff
    else {
        return (kmer2_incidence * kmer_length_difference_cutoff > kmer1_incidence);
    }
}

/* ----- copied from localmax-motif.c lines 666-673 (lm_Centergap) ----- */
/* SUBROUTINE THAT DETERMINES IF GAP IS AT EITHER OF THE CENTER POSITIONS, IF count_also is set to != 1 returns true */
short int lm_Centergap (short int count_also_spaced_kmers, short int kmer_length, short int gap_position)
{
if (count_also_spaced_kmers != 1) return (1);
if (gap_position == kmer_length / 2) return (1);
if (kmer_length % 2 == 1 && gap_position == kmer_length / 2 - 1) return (1);
else return (0);
}


/* ADDED: selection correction for gapped seeds. lm_Localmax compares a gapped k-mer with its neighbours in
   gap length and gap position, but when the half across the gap carries no signal those neighbours are
   independent cells with the same mean, so the largest of them stands ~3 sd above the others by chance and
   the comparison is passed by a fluctuation. Measured on simulated data: a noise partner reached 4.0-4.8 sd
   over its own background rate while a planted spaced dimer reached 10.7. The cell therefore has to clear a
   threshold widened for every gapped configuration the search could have returned, not merely beat its
   neighbours. Ungapped seeds are untouched. */
static int lm_gap_sel = 0;
static double lm_gap_sel_z = 4.0;
static int lm_gs_kmin = 0, lm_gs_kmax = -1;        /* k range the counts table was allocated for */
void tss_seeds_set_gap_selection(int on, double z) { lm_gap_sel = on; lm_gap_sel_z = z > 0 ? z : 4.0; }

/* ADDED: a gapped k-mer that carries a real half site inherits that half's enrichment, so measuring the whole
   cell against genome background cannot tell a true spaced pair from a half site beside noise. The test has to
   condition on one half: hold it fixed, take the partner distribution's shape from the background, and ask
   whether this partner stands above it by more than the largest of the partner configurations searched would
   stand by chance. Both halves are tested and the weaker one decides. */
static int lm_half_ok(long int *****results, short int file_number, short int L, short int p, short int g,
                      long int kmer, short int fix_left)
{
    short int wl = p, wr = L - p;                       /* bases left and right of the gap */
    short int wpart = fix_left ? wr : wl;               /* the partner being scored */
    if (wpart <= 0 || wl <= 0 || wr <= 0) return 1;
    long int npart = 1L << (2 * wpart);
    long int shift = 2 * wr;
    long int base = fix_left ? ((kmer >> shift) << shift) : (kmer & ((1L << shift) - 1));
    double s_tot = 0.0, b_tot = 0.0;
    for (long int v = 0; v < npart; v++) {
        long int idx = fix_left ? (base | v) : ((v << shift) | base);
        s_tot += (double)results[file_number][L][p][g][idx];
        b_tot += (double)results[0][L][p][g][idx];
    }
    if (s_tot <= 0.0 || b_tot <= 0.0) return 1;
    double expected = (double)results[0][L][p][g][kmer] * (s_tot / b_tot);
    if (expected < 1.0) expected = 1.0;
    double z = ((double)results[file_number][L][p][g][kmer] - expected) / sqrt(expected);
    double M = (double)npart * (double)L * (double)LM_MAX_GAP_LENGTH;   /* partners x positions x gaps */
    return z > sqrt(lm_gap_sel_z * lm_gap_sel_z + 2.0 * log(M));
}

static int lm_gap_selection_ok(long int *****results, short int file_number, short int L,
                               short int p, short int g, long int kmer)
{
    if (!lm_gap_sel || g <= 0) return 1;                       /* ungapped seeds are untouched */
    if (L < lm_gs_kmin || L > lm_gs_kmax || p <= 0 || p >= L || g > LM_MAX_GAP_LENGTH) return 1;
    if (!results[file_number][L] || !results[file_number][L][p] || !results[file_number][L][p][g]) return 1;
    if (!results[0][L] || !results[0][L][p] || !results[0][L][p][g]) return 1;
    return lm_half_ok(results, file_number, L, p, g, kmer, 1)
        && lm_half_ok(results, file_number, L, p, g, kmer, 0);
}

/* ----- copied from localmax-motif.c lines 675-1012 (lm_Localmax) ----- */
short int lm_Localmax(long int *****results, short int file_number, short int current_kmer_length,
                  short int shortest_kmer, short int longest_kmer_counted, short int current_gap_position,
                  short int current_gap_length, long int current_kmer, double kmer_length_difference_cutoff,
                  short int background_subtraction, double scale_factor)
{
    short int original_kmer_length = current_kmer_length;
    short int count_also_spaced_kmers = 1;
    short int too_long_kmer = longest_kmer_counted + 1;

    // Calculate initial kmer1_incidence
    double kmer1_incidence;   /* CHANGED: double */
    if (background_subtraction && !lm_legacy_scale) {   /* CHANGED: symmetric per-neighbor smoothed excess */
        kmer1_incidence = lm_smoothed_excess(results, file_number, current_kmer, current_kmer_length,
                                             current_gap_position, current_gap_length,
                                             background_subtraction, scale_factor);
    } else
    if (background_subtraction) {
        if (scale_factor >= 1.0) {
            long int background = lm_smooth_kmer_counts(results, 0, current_kmer, current_kmer_length, current_gap_position, current_gap_length, 1);
            kmer1_incidence = lm_smooth_kmer_counts(results, file_number, current_kmer, current_kmer_length, current_gap_position, current_gap_length, background_subtraction)
                             - background * (long int)scale_factor;
        } else {
            long int background = lm_smooth_kmer_counts(results, 0, current_kmer, current_kmer_length, current_gap_position, current_gap_length, 1);
            kmer1_incidence = lm_smooth_kmer_counts(results, file_number, current_kmer, current_kmer_length, current_gap_position, current_gap_length, background_subtraction)
                             * (long int)(1.0/scale_factor) - background;
        }
    } else {
        kmer1_incidence = lm_smooth_kmer_counts(results, file_number, current_kmer, current_kmer_length, current_gap_position, current_gap_length, background_subtraction);
    }

    long int compared_kmer = current_kmer;
    signed short int position;
    short int counter;
    short int first_half;
    long int lowbit = 1;
    long int highbit = 2;
    short int shift;
    short int true_gap_position = current_gap_position;
    short int true_gap_length = current_gap_length;
    short int start;
    short int end;
    short int left = 0;
    short int right = 1;
    signed short int position2;
    
    /* Substitution; HAMMING OF 1 */
    for(position=0; position < current_kmer_length; position++, lowbit <<= 2, highbit <<= 2) {
        compared_kmer = lowbit ^ current_kmer;
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
        
        compared_kmer = highbit ^ current_kmer;
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
        
        compared_kmer = lowbit ^ compared_kmer;
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
    }
    
    /* Shift */
    shift = (current_gap_length != 0);
    current_gap_position += shift;
    
    if (current_gap_length == 0 || (count_also_spaced_kmers == 2 - LM_SHIFTED_GAP_POSITIONS && current_gap_position < current_kmer_length)
        || (current_kmer_length % 2 == 1 && count_also_spaced_kmers == 1 && current_gap_position == current_kmer_length / 2 + 1)) {
        
        compared_kmer = (current_kmer >> 2) & lowmask_ULL[current_kmer_length-1];
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
        
        lowbit >>= 2; highbit >>= 2;
        compared_kmer = lowbit ^ compared_kmer;
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
        
        compared_kmer = highbit ^ compared_kmer;
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
        
        compared_kmer = lowbit ^ compared_kmer;
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
    }
    
    current_gap_position -= shift;
    current_gap_position -= shift;
    if (current_gap_length == 0 || (count_also_spaced_kmers == 2 - LM_SHIFTED_GAP_POSITIONS && current_gap_position > 0)
        || (current_kmer_length % 2 == 1 && count_also_spaced_kmers == 1 && current_gap_position == current_kmer_length / 2)) {
        
        compared_kmer = (current_kmer << 2) & lowmask_ULL[current_kmer_length-1];
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
        
        lowbit = 1; highbit = 2;
        compared_kmer = lowbit ^ compared_kmer;
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
        
        compared_kmer = highbit ^ compared_kmer;
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
        
        compared_kmer = lowbit ^ compared_kmer;
        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
    }
    
    current_gap_position += shift;
    lowbit = 1; highbit = 2;
    if (count_also_spaced_kmers != 0) {
        if(current_gap_position == 0) current_gap_position = current_kmer_length / 2;
        
        /* Longer Gap */
        current_gap_length++;
        if (current_gap_length < Nlength - current_kmer_length && current_gap_length < LM_MAX_GAP_LENGTH && true_gap_length != 0) {
            compared_kmer = (current_kmer & highmask_ULL[current_kmer_length-current_gap_position]) | ((current_kmer << 2) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
            
            for(first_half = 0; first_half < 2; first_half++) {
                if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                
                compared_kmer = lowbit ^ compared_kmer;
                if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                
                compared_kmer = highbit ^ compared_kmer;
                if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                
                compared_kmer = lowbit ^ compared_kmer;
                if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                
                compared_kmer = ((current_kmer >> 2) & highmask_ULL[current_kmer_length-current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                lowbit <<= ((current_kmer_length - 1)*2); highbit <<= ((current_kmer_length - 1)*2);
            }
        }
        
        /* Shorter Gap */
        current_gap_length--;
        current_gap_length--;
        
        lowbit = 1; highbit = 2;
        lowbit <<= ((current_kmer_length - true_gap_position - 1)*2); highbit <<= ((current_kmer_length - true_gap_position - 1)*2);
        if (current_gap_length == 0) current_gap_position = 0;
        if (current_gap_length >= 0) {
            compared_kmer = (current_kmer & highmask_ULL[current_kmer_length - true_gap_position]) | ((current_kmer >> 2) & (lowmask_ULL[current_kmer_length-true_gap_position-1]));
            
            for(first_half = 0; first_half < 2; first_half++) {
                if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                
                compared_kmer = lowbit ^ compared_kmer;
                if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                
                compared_kmer = highbit ^ compared_kmer;
                if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                
                compared_kmer = lowbit ^ compared_kmer;
                if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                
                compared_kmer = lowmask_ULL[current_kmer_length-1] & ((current_kmer << 2) & highmask_ULL[current_kmer_length - true_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-true_gap_position-1]));
                lowbit <<= 2; highbit <<= 2;
            }
        }
        /* Different gap positions */
                current_gap_length = true_gap_length;
                if ((count_also_spaced_kmers == 2 || (count_also_spaced_kmers == 1 && current_kmer_length % 2 == 1)) && true_gap_length > 0) {
                    current_gap_position = true_gap_position + 1;
                    lowbit = 1; highbit = 2;
                    lowbit <<= ((current_kmer_length - current_gap_position)*2); highbit <<= ((current_kmer_length - current_gap_position)*2);
                    /* CHANGED: guard index -1 (gap position = k, odd k <= 3); the value was not used in that case */
                    compared_kmer = (current_kmer & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (current_kmer_length-current_gap_position-1 >= 0 ? lowmask_ULL[current_kmer_length-current_gap_position-1] : 0));

                    for(first_half = 0; first_half < 2; first_half++) {
                        if (current_gap_position < current_kmer_length && current_gap_position > 0 && (count_also_spaced_kmers == 2 ||
                            (count_also_spaced_kmers == 1 && ((current_gap_position == current_kmer_length / 2) || current_gap_position == current_kmer_length / 2 + 1)))) {
                            
                            if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                            compared_kmer = lowbit ^ compared_kmer;
                            if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                            compared_kmer = highbit ^ compared_kmer;
                            if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                            compared_kmer = lowbit ^ compared_kmer;
                            if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                        }
                        
                        current_gap_position--;
                        current_gap_position--;
                        compared_kmer = ((current_kmer) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                        lowbit <<= 2; highbit <<= 2;
                    }
                }
                
                start = 1;
                end = current_kmer_length;
                
                /* Compare ungapped kmer to all single gaps */
                if (count_also_spaced_kmers != 0 && true_gap_length == 0) {
                    if(count_also_spaced_kmers == 1) {
                        start = current_kmer_length / 2;
                        end = start + 1 + (current_kmer_length % 2);
                    }
                    
                    for(current_gap_position = start, current_gap_length = 1; current_gap_position < end; current_gap_position++) {
                        compared_kmer = (current_kmer & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer << 2) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                        
                        for(lowbit = 1, highbit = 2, first_half = 0; first_half < 2; first_half++) {
                            if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                            compared_kmer = lowbit ^ compared_kmer;
                            if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                            compared_kmer = highbit ^ compared_kmer;
                            if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                            compared_kmer = lowbit ^ compared_kmer;
                            if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                            
                            compared_kmer = ((current_kmer >> 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                            lowbit <<= ((current_kmer_length - 1)*2); highbit <<= ((current_kmer_length - 1)*2);
                        }
                    }
                }
            }

            /* Compare with shorter kmer */
            current_gap_position = true_gap_position;
            current_gap_length = true_gap_length;
            current_kmer_length--;
            end = current_kmer_length;
            if (current_kmer_length >= shortest_kmer) {
                if(current_gap_length == 0) {
                    if (count_also_spaced_kmers != 0) {
                        if(count_also_spaced_kmers == 1) {
                            start = current_kmer_length / 2;
                            end = start + 1 + (current_kmer_length % 2);
                        }
                        for(current_gap_position = start, current_gap_length = 1; current_gap_position < end; current_gap_position++) {
                            compared_kmer = ((current_kmer >> 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                            if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                        }
                    }
                }

                current_gap_position = true_gap_position;
                current_gap_length = true_gap_length;
                
                if (count_also_spaced_kmers != 1) {left = 1; right = 1;}
                if (current_gap_position == current_kmer_length / 2 && current_kmer_length % 2 == 0 && count_also_spaced_kmers == 1) {left = 1; right = 0;}
                if (current_kmer_length % 2 == 1 && count_also_spaced_kmers == 1) left = 1;
                
                /* Left part */
                if (current_gap_position < current_kmer_length) {
                    if (left == 1 || true_gap_length == 0) {
                        compared_kmer = (current_kmer >> 2);
                        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                    }
                }
                
                /* Right part */
                if (current_gap_position != 1 && right == 1) {
                    if (current_gap_position > 0) current_gap_position--;
                    compared_kmer = (current_kmer & lowmask_ULL[current_kmer_length-1]);
                    if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                }
                
                current_gap_position = true_gap_position;
                
                /* Shorter with longer gap */
                if(count_also_spaced_kmers != 0 && true_gap_position != 0 && current_gap_length < LM_MAX_GAP_LENGTH) {
                    current_gap_length++;
                    if (current_gap_position < current_kmer_length && left == 1) {
                        compared_kmer = ((current_kmer >> 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                    }
                    
                    if(current_gap_position > 1 && right == 1) {
                        current_gap_position--;
                        compared_kmer = ((current_kmer >> 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                    }
                    current_gap_length--;
                    current_gap_position++;
                }

                /* Compare hanging single base to ungapped kmer */
                current_gap_position = true_gap_position;
                current_gap_length = true_gap_length;
                if(current_gap_position == 1) {
                    current_gap_length = 0;
                    current_gap_position = 0;
                    compared_kmer = (current_kmer & lowmask_ULL[current_kmer_length-1]);
                    if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                }
                else if(current_kmer_length-current_gap_position == 0) {
                    current_gap_length = 0;
                    current_gap_position = 0;
                    compared_kmer = (current_kmer >> 2);
                    if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                }
            }

            current_gap_position = true_gap_position;
            current_gap_length = true_gap_length;
            
            /* Compare with longer kmer */
            current_kmer_length++;
            current_kmer_length++;
            if (current_kmer_length < too_long_kmer) {
                compared_kmer = (current_kmer << 2);
                for(lowbit = 1, highbit = 2, first_half = 0; first_half < 2; first_half++) {
                    if(count_also_spaced_kmers != 1 || true_gap_length == 0 ||
                       (first_half == 1 || (count_also_spaced_kmers == 1 && current_gap_position == current_kmer_length / 2))) {
                        
                        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                        compared_kmer = lowbit ^ compared_kmer;
                        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                        compared_kmer = highbit ^ compared_kmer;
                        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                        compared_kmer = lowbit ^ compared_kmer;
                        if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                    }
                    
                    compared_kmer = current_kmer;
                    lowbit <<= ((current_kmer_length - 1)*2); highbit <<= ((current_kmer_length - 1)*2);
                    if (true_gap_length == 0) continue;
                    current_gap_position++;
                    if (current_gap_position > current_kmer_length || (count_also_spaced_kmers == 1 && current_gap_position != (current_kmer_length / 2 + (current_kmer_length % 2)))) break;
                }
                
                current_gap_position = true_gap_position;
                current_gap_length = true_gap_length;
                /* Longer with shorter gap */
                        if(count_also_spaced_kmers != 0 && true_gap_length >= 1) {
                            current_gap_length--;
                            lowbit = 1; highbit = 2;
                            lowbit <<= ((current_kmer_length - current_gap_position-1)*2); highbit <<= ((current_kmer_length - current_gap_position-1)*2);
                            compared_kmer = ((current_kmer << 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                            if (current_gap_length == 0) current_gap_position = 0;
                            
                            for(first_half = 0; first_half < 2; first_half++) {
                                if (current_gap_position < current_kmer_length && (current_gap_position == 0 || lm_Centergap (count_also_spaced_kmers, current_kmer_length, current_gap_position))) {
                                    if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                                    compared_kmer = lowbit ^ compared_kmer;
                                    if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                                    compared_kmer = highbit ^ compared_kmer;
                                    if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                                    compared_kmer = lowbit ^ compared_kmer;
                                    if(lm_check_kmer(results, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length)) return 0;
                                }
                                
                                current_gap_position++;
                                if (current_gap_position > current_kmer_length || current_gap_position == 1) break;
                                compared_kmer = ((current_kmer << 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                            }
                            current_gap_length++;
                        }
                    }
                    current_gap_position = true_gap_position;
                    if (!lm_gap_selection_ok(results, file_number, current_kmer_length,
                                             true_gap_position, true_gap_length, current_kmer)) return 0;   /* ADDED */
                    return 1;
                }

/* ----- copied from localmax-motif.c lines 1692-1767 (lm_allocate_5d_results) ----- */
uint64_t***** lm_allocate_5d_results(int shortest_kmer, int longest_kmer, int broader_gaps) {
    uint64_t***** results = malloc(LM_NUM_FILES * sizeof(uint64_t****));
    lm_gs_kmin = shortest_kmer; lm_gs_kmax = longest_kmer;   /* ADDED: range the gap filter may index */
    
    for (int f = 0; f < LM_NUM_FILES; f++) {
        results[f] = malloc((longest_kmer + 1) * sizeof(uint64_t***));
        
        for (int k = shortest_kmer; k <= longest_kmer; k++) {
            if (k <= 0) continue;
            
            uint64_t total_kmers = 1ULL << (2 * k);
            
            // Calculate center positions
            int centers[4] = {-1, -1, -1, -1};  // Store up to 4 centers
            int num_centers = 0;
            
            if (broader_gaps && k > 3) {
                if (k % 2 == 0) {
                    // For even length, allocate 3 center positions
                    centers[0] = (k / 2) - 1;  // Left of center
                    centers[1] = k / 2;        // Center
                    centers[2] = (k / 2) + 1;  // Right of center
                    num_centers = 3;
                } else {
                    // For odd length, allocate 4 center positions
                    centers[0] = ((k - 1) / 2) - 1;  // Left of centers
                    centers[1] = (k - 1) / 2;        // First center
                    centers[2] = ((k - 1) / 2) + 1;  // Second center
                    centers[3] = ((k - 1) / 2) + 2;  // Right of centers
                    num_centers = 4;
                }
            } else {
                // Original behavior
                if (k % 2 == 0) {
                    centers[0] = k / 2;
                    num_centers = 1;
                } else {
                    centers[0] = (k - 1) / 2;
                    centers[1] = ((k - 1) / 2) + 1;
                    num_centers = 2;
                }
            }
            
            // Allocate array for gap positions
            results[f][k] = malloc((k + 1) * sizeof(uint64_t**));
            for (int g = 0; g <= k; g++) {
                results[f][k][g] = NULL;  // Initialize all to NULL
            }
            
            // Allocate position 0 for ungapped kmers
            results[f][k][0] = malloc(sizeof(uint64_t*));
            results[f][k][0][0] = calloc(total_kmers + 1, sizeof(uint64_t));  // +1 for total at the end
            if (!results[f][k][0][0]) {
                return NULL;   /* CHANGED: was fprintf + exit(1) */
            }
            
            // Allocate memory for each center position
            for (int i = 0; i < num_centers; i++) {
                int center = centers[i];
                if (center != -1) {
                    results[f][k][center] = malloc((LM_MAX_GAP_LENGTH + 1) * sizeof(uint64_t*));
                    for (int l = 1; l <= LM_MAX_GAP_LENGTH; l++) {
                        results[f][k][center][l] = calloc(total_kmers + 1, sizeof(uint64_t));  // +1 for total at the end
                        if (!results[f][k][center][l]) {
                            return NULL;   /* CHANGED: was fprintf + exit(1) */
                        }
                    }
                }
            }
        }
    }
    return results;
}

/* ----- copied from localmax-motif.c lines 1858-1867 (lm_calculate_position_ic) ----- */
// Calculate information content (2-entropy) from array of 4 frequencies
double lm_calculate_position_ic(double freqs[4]) {
   double ic = 0.0;
   for(int i = 0; i < 4; i++) {
       if(freqs[i] > 0) {
           ic -= freqs[i] * log2(freqs[i]);
       }
   }
   return 2.0 - ic;
}

/* ----- copied from localmax-motif.c lines 1869-1897 (lm_calculate_position_variance) ----- */
double lm_calculate_position_variance(const uint64_t counts[4])
{
    // Number of data points
    const int n = 4;

    // 1) Compute the mean of all four values
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        sum += (double)counts[i];
    }
    double mean = sum / (double)n;

    // 2) Sum up the squared differences from the mean
    double var_sum = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = (double)counts[i] - mean;
        var_sum += diff * diff;
    }

    // 3) Sample variance = var_sum / (n - 1)
    //    Sample standard deviation = sqrt(sample variance)
    if (n > 1) {
        double sample_variance = var_sum / (double)(n);
        return sqrt(sample_variance);
    } else {
        // In a degenerate case (n <= 1), just return 0
        return 0.0;
    }
}

/* ----- copied from localmax-motif.c lines 1899-2030 (lm_print_kmer_statistics) ----- */
/* CHANGED: returns the printed statistics in out[4] = shift_ratio (-1 = NA), IC, avg_var %, exp_var % */
void lm_print_kmer_statistics(uint64_t***** results, int file_number, int kmer_length,
                        int gap_position, int gap_length, uint64_t kmer, double *out) {
   // Original kmer count
    //return;
    
   uint64_t orig_count = results[file_number][kmer_length][gap_position][gap_length][kmer];
   
   // 1. Calculate shift ratios - only for ungapped kmers
   uint64_t left_count = 0;
   uint64_t right_count = 0;
   double shift_ratio = 0.0;

    if (kmer_length < 4) shift_ratio = -1;
    else if (orig_count > 0) {  // Handle both gapped and ungapped kmers
        uint64_t max_count = 0;
        
        // Print original kmer and count
        // printf("\nOriginal: ");
        // Kmerprint(kmer, kmer_length, gap_position, gap_length);
        // printf(" Count: %lu", orig_count);

        // --- LEFT SHIFT (drop rightmost base) ---
        uint64_t shifted_kmer_l = kmer >> 2;
        for (int base = 0; base < 4; base++) {
            uint64_t candidate =
                ((uint64_t)base << (2 * (kmer_length - 1)))  // new leftmost base
                | shifted_kmer_l;                            // the remaining (k-1) bases

            uint64_t count_candidate;
            if (gap_length == 0) {
                count_candidate = results[file_number][kmer_length][0][0][candidate];
            } else {
                // For left shift, gap position moves right by 1
                count_candidate = results[file_number][kmer_length][gap_position + 1][gap_length][candidate];
            }
            
            // Print left-shifted candidate
            // printf("\nLeft shift: ");
            // if (gap_length == 0) Kmerprint(candidate, kmer_length, 0, 0);
            // else Kmerprint(candidate, kmer_length, gap_position + 1, gap_length);
            // printf(" Count: %lu", count_candidate);
            
            if (count_candidate > max_count) {
                max_count = count_candidate;
            }
        }

        // --- RIGHT SHIFT (drop leftmost base) ---
        uint64_t shifted_kmer_r =
            (kmer & ((1ULL << (2ULL * (kmer_length - 1))) - 1ULL)) << 2;

        for (int base = 0; base < 4; base++) {
            uint64_t candidate = shifted_kmer_r | (uint64_t)base;
            
            uint64_t count_candidate;
            if (gap_length == 0) {
                count_candidate = results[file_number][kmer_length][0][0][candidate];
            } else {
                // For right shift, gap position moves left by 1
                count_candidate = results[file_number][kmer_length][gap_position - 1][gap_length][candidate];
            }
            
            // Print right-shifted candidate
            // printf("\nRight shift: ");
            // if (gap_length == 0) Kmerprint(candidate, kmer_length, 0, 0);
            // else Kmerprint(candidate, kmer_length, gap_position - 1, gap_length);
            // printf(" Count: %lu", count_candidate);
            
            if (count_candidate > max_count) {
                max_count = count_candidate;
            }
        }

        // printf("\nMax shifted count: %lu\n", max_count);
        shift_ratio = (double)max_count / (double)orig_count;
    }
   
   // 2. Calculate IC and position-specific variance
   double total_ic = 0.0;
   double total_var = 0.0;
   int valid_positions = 0;
   
   // For each position
   for(int pos = 0; pos < kmer_length; pos++) {
       // Get counts for consensus and mutations at this position
       uint64_t pos_counts[4] = {0};  // A,C,G,T counts
       
       int shift = 2 * pos;
       
       // Get counts for consensus and all mutations at this position
       uint64_t base_mask = ~(3ULL << shift);
       for(int base = 0; base < 4; base++) {
           uint64_t mut_kmer = (kmer & base_mask) | ((uint64_t)base << shift);
           pos_counts[base] = results[file_number][kmer_length][gap_position][gap_length][mut_kmer];
       }
       
       // Calculate frequencies for IC
       double total = 0.0;
       double freqs[4] = {0.0};
       for(int i = 0; i < 4; i++) {
           total += (double)pos_counts[i];
       }
       if(total > 0.0) {
           for(int i = 0; i < 4; i++) {
               freqs[i] = (double)pos_counts[i]/total;
           }
       }
       
       total_ic += lm_calculate_position_ic(freqs);
       total_var += lm_calculate_position_variance(pos_counts);
       valid_positions++;
   }
   
   double avg_variance = valid_positions > 0 ? total_var/(double)valid_positions : 0.0;
   double exp_variance = sqrt((double)orig_count);  // Expected Poisson variance
   if (exp_variance == 0) exp_variance = 0.001;
    
   // Print tab-separated statistics
    /* CHANGED: values returned instead of printed (the CLI printed the same quantities, plus their difference) */
    out[0] = shift_ratio;
    out[1] = total_ic;
    out[2] = 100 * avg_variance/orig_count;
    out[3] = 100 * exp_variance/orig_count;
}
/* ========================================================================================================
   NEW CODE
   ======================================================================================================== */

/* ---------------- seed counting handle ---------------- */
typedef struct { int k, gp, gl; } SCfg;
typedef struct { int min_k, max_k; uint64_t *****res; SCfg *cfg; int ncfg; } SeedHandle;

/* configurations counted, as the localmax-motif consumer: ungapped k-mers, and gapped k-mers with gap lengths
   1..10 at the centre gap position(s) and (k > 3, LM_SHIFTED_GAP_POSITIONS) one position to each side */
static int seed_configs(int min_k, int max_k, SCfg *out)
{
    int n = 0;
    for (int k = min_k; k <= max_k; k++) out[n++] = (SCfg){ k, 0, 0 };
    for (int k = min_k; k <= max_k; k++) {
        int gp[4], ng;
        if (LM_SHIFTED_GAP_POSITIONS && k > 3) {
            if (k % 2 == 0) { ng = 3; gp[0] = k / 2 - 1; gp[1] = k / 2; gp[2] = k / 2 + 1; }
            else { ng = 4; gp[0] = (k - 1) / 2 - 1; gp[1] = (k - 1) / 2; gp[2] = (k - 1) / 2 + 1; gp[3] = (k - 1) / 2 + 2; }
        } else if (k % 2 == 0) { ng = 1; gp[0] = k / 2; }
        else { ng = 2; gp[0] = k / 2; gp[1] = k / 2 + 1; }
        for (int i = 0; i < ng; i++) for (int gl = 1; gl <= LM_MAX_GAP_LENGTH; gl++) out[n++] = (SCfg){ k, gp[i], gl };
    }
    return n;
}

void *tss_seeds_new(int min_k, int max_k)
{
    if (min_k < 1 || max_k < min_k || max_k + LM_MAX_GAP_LENGTH > 32) return NULL;
    GenerateMask();
    SeedHandle *h = calloc(1, sizeof *h);
    if (!h) return NULL;
    h->min_k = min_k; h->max_k = max_k;
    h->cfg = malloc(sizeof(SCfg) * (size_t)(max_k - min_k + 1) * (1 + 4 * LM_MAX_GAP_LENGTH));
    h->res = (uint64_t *****)lm_allocate_5d_results(min_k, max_k, LM_SHIFTED_GAP_POSITIONS);
    if (!h->cfg || !h->res) { free(h->cfg); free(h); return NULL; }   /* (partial allocation of res leaks) */
    h->ncfg = seed_configs(min_k, max_k, h->cfg);
    return h;
}

void tss_seeds_free(void *hv)
{
    SeedHandle *h = hv;
    if (!h) return;
    for (int f = 0; f < LM_NUM_FILES; f++) {
        for (int k = h->min_k; k <= h->max_k; k++) {
            uint64_t ***kk = h->res[f][k];
            for (int g = 0; g <= k; g++) {
                if (!kk[g]) continue;
                if (g == 0) { free(kk[0][0]); free(kk[0]); continue; }
                for (int l = 1; l <= LM_MAX_GAP_LENGTH; l++) free(kk[g][l]);
                free(kk[g]);
            }
            free(kk);
        }
        free(h->res[f]);
    }
    free(h->res); free(h->cfg); free(h);
}

int tss_seeds_nconfigs(void *hv) { return ((SeedHandle *)hv)->ncfg; }
void tss_seeds_config(void *hv, int i, int *out) { SeedHandle *h = hv; out[0] = h->cfg[i].k; out[1] = h->cfg[i].gp; out[2] = h->cfg[i].gl; }
/* count array of a configuration (4^k counts + total); file 0 = background, 1 = signal */
uint64_t *tss_seeds_array(void *hv, int file, int k, int gp, int gl) { return ((SeedHandle *)hv)->res[file][k][gp][gl]; }

/* ---- counting: ACGT runs of a batch are encoded once per strand, then threads take configurations ---- */
typedef struct { size_t off, len, woff; } SRun;
typedef struct {
    SeedHandle *h; int file; const char *buf; SRun *runs; int nruns;
    uint64_t *fw, *rv;                 /* encoded forward / reverse complement bitstreams */
    atomic_int *next; int phase;       /* phase 0: encode runs, phase 1: count configurations */
    char *tmp; size_t tmpcap; int err;
} SWork;

static void *seed_worker(void *arg)
{
    SWork *w = arg;
    for (;;) {
        int i = atomic_fetch_add(w->next, 1);
        if (w->phase == 0) {
            if (i >= w->nruns) break;
            SRun *r = &w->runs[i];
            const char *s = w->buf + r->off;
            size_t bl;
            encode_dna_sequence(s, w->fw + r->woff, &bl);                  /* run contains only ACGT */
            if (r->len + 1 > w->tmpcap) {
                char *nt = realloc(w->tmp, r->len + 1);
                if (!nt) { w->err = 1; break; }
                w->tmp = nt; w->tmpcap = r->len + 1;
            }
            for (size_t j = 0; j < r->len; j++) {
                char c = s[r->len - 1 - j];
                w->tmp[j] = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
            }
            w->tmp[r->len] = '\0';
            encode_dna_sequence(w->tmp, w->rv + r->woff, &bl);
        } else {
            if (i >= w->h->ncfg) break;
            SCfg c = w->h->cfg[i];
            uint64_t *arr = w->h->res[w->file][c.k][c.gp][c.gl];
            for (int j = 0; j < w->nruns; j++) {
                SRun *r = &w->runs[j];
                if (r->len < (size_t)(c.k + c.gl)) continue;   /* as the consumer for gapped k-mers; also avoids the
                                                                   size_t underflow of count_kmers for short reads */
                count_kmers(arr, w->fw + r->woff, r->len, c.k, c.gp, c.gl);
                count_kmers(arr, w->rv + r->woff, r->len, c.k, c.gp, c.gl);
            }
        }
    }
    return NULL;
}

static int seed_batch(SeedHandle *h, int file, const char *buf, SRun *runs, int nruns, size_t words,
                      SWork *sw, pthread_t *th, int nthreads)
{
    uint64_t *fw = calloc(words, sizeof(uint64_t)), *rv = calloc(words, sizeof(uint64_t));
    if (!fw || !rv) { free(fw); free(rv); return -1; }
    atomic_int next;
    for (int phase = 0; phase < 2; phase++) {
        atomic_store(&next, 0);
        for (int t = 0; t < nthreads; t++) {
            sw[t].h = h; sw[t].file = file; sw[t].buf = buf; sw[t].runs = runs; sw[t].nruns = nruns;
            sw[t].fw = fw; sw[t].rv = rv; sw[t].next = &next; sw[t].phase = phase;
        }
        int started = start_threads(th, nthreads, seed_worker, sw, sizeof(SWork));
        if (started == 0) seed_worker(&sw[0]);
        for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
        for (int t = 0; t < nthreads; t++) if (sw[t].err) { free(fw); free(rv); return -1; }
    }
    free(fw); free(rv);
    return 0;
}

#define SBATCH_BYTES (64u << 20)

/* counts all configurations of one file (0 = background, 1 = signal). Sequences: FASTA or one per line,
   plain or gzipped, optional region mask (see Regions). skip_nonacgt: drop records (or mask intervals) with any
   non-ACGT base, as localmax-motif does; otherwise count within ACGT runs (k-mers with N are never counted).
   cnt_out [5] = records, bases, ACGT bases used, skipped (skip mode), records not in mask. */
int tss_seeds_count(void *hv, int file, const char *path, int skip_nonacgt, int nthreads, long *cnt_out,
                    const char *reg_names, int reg_n, const int64_t *reg_off, const int64_t *reg_st,
                    const int64_t *reg_en, int *reg_found, int reg_invert)
{
    SeedHandle *h = hv;
    if (!h || (file != 0 && file != 1) || nthreads < 1) return -2;
    int rc = 0;
    SeqIn in = {0}; char *hdr = NULL, *seq = NULL, *buf = NULL; size_t hcap = 0, scap = 0, slen = 0, bufcap = SBATCH_BYTES;
    SRun *runs = NULL; int nruns = 0, runcap = 1 << 16; size_t used = 0, words = 0;
    SWork *sw = calloc(nthreads, sizeof(SWork)); pthread_t *th = malloc(sizeof(pthread_t) * nthreads);
    long nrec = 0, nbases = 0, nacgt = 0, nskipped = 0, nnoreg = 0;
    Regions R; int rinit = regions_init(&R, reg_names, reg_n, reg_off, reg_st, reg_en, reg_found, reg_invert);
    buf = malloc(bufcap); runs = malloc(sizeof(SRun) * runcap);
    if (!sw || !th || !buf || !runs || rinit) { rc = -1; goto done; }
    if ((rc = seqin_open(&in, path))) goto done;

    while (seqin_next(&in, &hdr, &hcap, &seq, &scap, &slen)) {
        nrec++; nbases += (long)slen;
        int ci = regions_lookup(&R, hdr);
        if (ci == -1) nnoreg++;
        for (int64_t rj = 0; rj < regions_count(&R, ci); rj++) {
            size_t lo, hi;
            regions_range(&R, ci, rj, slen, &lo, &hi);
            if (skip_nonacgt) {
                size_t j = lo; while (j < hi && encode_base(seq[j]) != UINT64_MAX) j++;
                if (j < hi) { nskipped++; continue; }
            }
            size_t i = lo;
            while (i < hi) {
                while (i < hi && encode_base(seq[i]) == UINT64_MAX) i++;
                size_t a = i;
                while (i < hi && encode_base(seq[i]) != UINT64_MAX) i++;
                size_t len = i - a;
                if (len == 0) continue;
                nacgt += (long)len;
                if (nruns > 0 && (used + len + 1 > bufcap || nruns == runcap)) {
                    if (seed_batch(h, file, buf, runs, nruns, words, sw, th, nthreads)) { rc = -1; goto done; }
                    used = 0; nruns = 0; words = 0;
                }
                if (len + 1 > bufcap) {
                    char *nb = realloc(buf, len + 1);
                    if (!nb) { rc = -1; goto done; }
                    buf = nb; bufcap = len + 1;
                }
                memcpy(buf + used, seq + a, len); buf[used + len] = '\0';
                runs[nruns++] = (SRun){ used, len, words };
                used += len + 1;
                words += (2 * len + 63) / 64 + 2;
            }
        }
    }
    if (nruns > 0 && seed_batch(h, file, buf, runs, nruns, words, sw, th, nthreads)) { rc = -1; goto done; }
    cnt_out[0] = nrec; cnt_out[1] = nbases; cnt_out[2] = nacgt; cnt_out[3] = nskipped; cnt_out[4] = nnoreg;

done:
    seqin_close(&in);
    free(R.names); free(hdr); free(seq); free(buf); free(runs); free(th);
    if (sw) for (int t = 0; t < nthreads; t++) free(sw[t].tmp);
    free(sw);
    return rc;
}

/* ---- local maxima, in the order localmax-motif prints them ---- */
typedef struct {
    uint64_t kmer; int32_t k, gap_position, gap_length, localmax;
    uint64_t background, signal; double scale, shift_ratio, ic, avg_var, exp_var;
} SeedRec;

/* as print_kmers_single_config(): k-mers with signal count >= threshold; is local max computed by Localmax()
   with scale = signal total / background total of the configuration. only_localmax = 1 as the CLI. */
int tss_seeds_collect(void *hv, double threshold, double length_diff_cutoff, int background_correction,
                      int only_localmax, void **out, size_t *nout)
{
    SeedHandle *h = hv;
    *out = NULL; *nout = 0;
    size_t n = 0, cap = 1024;
    SeedRec *recs = malloc(sizeof(SeedRec) * cap);
    if (!recs) return -1;
    for (int pass = 0; pass < 2; pass++)                        /* ungapped first, then gapped (as the CLI) */
    for (int k = h->min_k; k <= h->max_k; k++) {
        int gps[2], ngp = 0;
        if (pass == 0) { gps[0] = 0; ngp = 1; }
        else if (k % 2 == 0) { gps[0] = k / 2; ngp = 1; }
        else { gps[0] = k / 2; gps[1] = k / 2 + 1; ngp = 2; }
        for (int gi = 0; gi < ngp; gi++)
        for (int gl = pass == 0 ? 0 : 1; gl <= (pass == 0 ? 0 : LM_MAX_GAP_LENGTH); gl++) {
            int gp = gps[gi];
            uint64_t total_kmers = 1ULL << (2 * k);
            uint64_t *sig = h->res[1][k][gp][gl], *bg = h->res[0][k][gp][gl];
            double scale = (double)sig[total_kmers] / (double)bg[total_kmers];
            for (uint64_t kmer = 0; kmer < total_kmers; kmer++) {
                if (!(sig[kmer] >= threshold)) continue;
                short int lm;
                if (lm_shard_len == 2) {   /* ADDED: both length rules over the same counts, union of the two */
                    lm_shard_len = 0;
                    lm = lm_Localmax((long int *****)h->res, 1, k, h->min_k, h->max_k, gp, gl, kmer,
                                     length_diff_cutoff, background_correction, scale);
                    if (lm != 1) {
                        lm_shard_len = 1;
                        short int lm2 = lm_Localmax((long int *****)h->res, 1, k, h->min_k, h->max_k, gp, gl, kmer,
                                                    length_diff_cutoff, background_correction, scale);
                        if (lm2 == 1) lm = 1;
                    }
                    lm_shard_len = 2;
                } else
                lm = lm_Localmax((long int *****)h->res, 1, k, h->min_k, h->max_k, gp, gl, kmer,
                                 length_diff_cutoff, background_correction, scale);
                if (only_localmax && lm != 1) continue;
                if (n == cap) {
                    SeedRec *nr = realloc(recs, sizeof(SeedRec) * cap * 2);
                    if (!nr) { free(recs); return -1; }
                    recs = nr; cap *= 2;
                }
                SeedRec *r = &recs[n++];
                double st[4] = { NAN, NAN, NAN, NAN };
                if (lm == 1) lm_print_kmer_statistics(h->res, 1, k, gp, gl, kmer, st);   /* CLI: only for local maxima */
                *r = (SeedRec){ kmer, k, gp, gl, lm == 1, bg[kmer], sig[kmer], scale, st[0], st[1], st[2], st[3] };
            }
        }
    }
    *out = recs; *nout = n;
    return 0;
}
