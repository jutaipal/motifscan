//
// extend.c — seed extension (seedextender) for the tss_motif library; included by tss_lib.c.
//
// Functions copied from seedextender.c (github.com/jutaipal/seedextender), names prefixed se_ (types SE_).
// They include the conditional mode (-cond) and the input fixes developed for seedextender_cond.c:
//   - extensions containing N (or any non-ACGT base) are not counted (were counted as A); input uppercased
//   - conditional mode: an extension is accepted only if its added bases explain sites beyond passive
//     carry-over from the shorter k-mer (incremental excess D = s_long - p0 * s_short >= z * sd, p0 = background
//     conditional frequency shrunk towards 0.25 per base); same-length comparisons use excess counts
// Further changes for the library are marked CHANGED. Seeds are passed directly with their background and
// signal counts, so the column mix-up of seedextender's table reader (background/signal read from columns 2/3,
// written by autoseed to 3/4) does not arise.
//

static FILE *se_out;   /* CHANGED (new): k-mer strings are printed here (in-memory stream) */


// CONSTANTS
#define SE_MAX_KMER_LEN 100
#define SE_MAX_LINE_LEN 1024
#define SE_MAX_ADDED_LEN 12
#define SE_SHIFTED_GAP_POSITIONS 0    // count also gap positions that are shifted from center
#define SE_MAX_GAP_LENGTH 10

/* (global masks mask_ULL, lowmask_ULL, highmask_ULL, Nlength: identical copies in the library core) */

/* ADDED: conditional mode (-cond), subtraction only. A longer k-mer (or an extension of the seed) is accepted
   only if its added bases explain sites beyond passive carry-over from the shorter k-mer:
       incremental excess  D = s_long - p0 * s_short,   p0 = background conditional b_long / b_short
   (p0 shrunk towards 0.25^added_bases with se_cond_prior pseudo-observations), and D >= se_cond_z * sd, where sd
   combines binomial noise of the signal and the uncertainty of p0. Extensions that just follow a repeat
   consensus (equally conserved in background) have D ~ 0 and stop. Same-length comparisons use excess counts
   s - b * (signal/background seed occurrences). */
static int se_cond_mode = 0;
static double se_cond_z = 4.0;
static double se_cond_prior = 20.0;          /* background pseudo-observations at the expected frequency */
static long se_cond_k1_sig, se_cond_k1_bg;      /* raw counts of the k-mer being tested in se_Mergedkmer_Localmax */
static double se_cond_scale = 1.0;           /* signal / background seed occurrences */
static long *se_seed_occ[2];                 /* seed occurrences per file (both strands) */
/* ADDED: shard mode (se_cond_mode 2), subtraction only: score = smoothed excess (smooth 2, signal - lambda x
   background) - E0 / 4^added (sphere share of the seed excess E0); the seed itself scores 0; local max = no
   neighbour (Hamming 1, shorter, longer, containing the seed) with a higher score */
static double se_shard_lambda = 1.0, se_shard_E0 = 0.0, se_shard_k1 = 0.0;
void tss_ext_set_shard_lambda(double lam) { se_shard_lambda = lam; }
/* ADDED (experiments): shard variants. null 0 = uniform (1/4 per added base), 1 = flank composition (estimated
   from the single-base extensions of all seeds, or given); smooth 0 = raw counts, 1 = seedextender's blend of
   the count and the top-10 Hamming-1 neighbours, 2 = blend with the mean of ALL neighbours (no selection bias);
   col > 0 = every added position's 4 excesses must reject its composition null by a G test above this cutoff;
   mt = 1 widens the z gate for the number of candidates of that length (z^2 + 2 ln 4^a). */
static int se_shard_null = 0, se_shard_smooth = 1, se_shard_mt = 0;
/* ADDED: the multiple-testing widening pays for the 4^a base assignments but not for the gap configurations
   enumerated by se_move_gaps. With a flat partner distribution the largest of those configurations is high by
   sqrt(2 ln M) on its own, so the gap enumeration has to be counted in M as well. se_gap_mult[a] holds the
   number of gap configurations the search visits at added length a for the current seed. */
static int se_shard_gapmt = 0;
static long se_gap_mult[64];
void tss_ext_set_shard_gapmt(int on) { se_shard_gapmt = on; }
static double se_shard_col = 0.0, se_shard_ic = 0.0, se_shard_f[4] = {.25, .25, .25, .25};
void tss_ext_set_shard_ic(double bits) { se_shard_ic = bits; }   /* ADDED: minimum information per added position */
/* ADDED: parent-anchored null. The seed-anchored null E0 / 4^a inherits whatever the earlier added positions
   gained, so a non-informative position after an informative one still scores positive (the local-max rule
   still rejects it, but the ranking is wrong). Anchored at the parent the null is e(parent) / 4, one step at a
   time. The parent's excesses for one (seed, added_length, gap configuration) are at most 4^3 = 64 numbers, so
   they are computed once into a one-entry cache and reused across the 4^a children. */
static int se_shard_parent = 0;
void tss_ext_set_shard_parent(int on) { se_shard_parent = on; }
static struct { int l, a, g0, g1, g2, filled; double v[64]; } se_pcache = {-1, -1, -1, -1, -1, 0};
void tss_ext_set_shard_opts(int null_mode, int smooth_mode, double col_cut, int mt, const double *freq)
{
    se_shard_null = null_mode; se_shard_smooth = smooth_mode; se_shard_col = col_cut; se_shard_mt = mt;
    if (freq) { double s = freq[0] + freq[1] + freq[2] + freq[3];
                for (int i = 0; i < 4; i++) se_shard_f[i] = s > 0 ? freq[i] / s : .25; }
    else for (int i = 0; i < 4; i++) se_shard_f[i] = .25;
}
void tss_ext_get_shard_freq(double *out) { for (int i = 0; i < 4; i++) out[i] = se_shard_f[i]; }

static int se_cond_supported(long sL, long bL, long sS, long bS, int nadd)
{
    if (sL > sS) sL = sS;
    if (bL > bS) bL = bS;
    double q = pow(0.25, nadd);
    double nb = bS + se_cond_prior;
    double p0 = (bL + se_cond_prior * q) / nb;
    double d = sL - p0 * sS;                                       /* incremental excess (sites) */
    double var = sS * p0 * (1 - p0) + (double)sS * sS * p0 * (1 - p0) / nb;
    return d > 0 && d >= se_cond_z * sqrt(var);
}

/* STRUCTURE DEFINITIONS */
typedef struct {
    char *sequence;
    int kmer_length;
    int background_count;
    int signal_count;
} SE_LocalMaxEntry;

typedef struct {
    SE_LocalMaxEntry *entries;
    int num_entries;
} SE_LocalMaxTable;

typedef struct {
    int original_kmer_number;
    int original_kmer_value;
    int original_kmer_length;
    int original_gap_position;
    int original_gap_length;
    int added_length;
    int max_length;
    int triplegap_kmer_value;
    int gap_pos[3];
    int gap_len[3];
    int debug;
} SE_SingleAndTripleGapKmer;

typedef struct {
   __uint128_t kmer_value;
   short int kmer_length;
   short int gap_position;
   short int gap_length;
} SE_MergedKmer;

/* SUBROUTINE THAT PRINTS KMER (USES NO MASK) */
/* CHANGED: prints to se_out (in-memory stream) instead of stdout */
void se_Kmerprint (__uint128_t print_sequence_value, short int kmer_length, short int gap_position, short int gap_length)
{
    for (kmer_length--; kmer_length >= 0; kmer_length--, gap_position--)
    {   if (gap_position == 0) for(int i = 0; i < gap_length; i++) fprintf(se_out, "n");
        fprintf(se_out, "%c","ACGT"[(print_sequence_value >> (kmer_length * 2)) & 3]);
    }
}

/* CHANGED: prints to se_out (in-memory stream) instead of stdout */
void se_Triplegap_kmerprint(SE_SingleAndTripleGapKmer* triplegapkmer) {
    // Calculate gap lengths based on original kmer
    (*triplegapkmer).gap_len[0] = (*triplegapkmer).original_gap_position;
    (*triplegapkmer).gap_len[1] = (*triplegapkmer).original_gap_length + (*triplegapkmer).gap_pos[0] - (*triplegapkmer).gap_pos[2];
    (*triplegapkmer).gap_len[2] = (*triplegapkmer).original_kmer_length + (*triplegapkmer).original_gap_length -
                                  (*triplegapkmer).gap_len[0] - (*triplegapkmer).gap_len[1] +
                                  (*triplegapkmer).gap_pos[0] - (*triplegapkmer).gap_pos[2];

    // Print padding for alignment
    for (int i = 0; i <= (*triplegapkmer).max_length - (*triplegapkmer).gap_pos[0]; i++) {
        fprintf(se_out, " ");
    }

    // Iterate through the positions in the triplegap kmer
    for (int i = 0; i <= (*triplegapkmer).added_length; i++) {
        // Print the first gap section (dots)
        if (i == (*triplegapkmer).gap_pos[0]) {
            for (int j = 0; j < (*triplegapkmer).gap_len[0]; j++) {
                fprintf(se_out, ".");
            }
        }

        // Print the second gap section (n's for original gap content)
        if (i == (*triplegapkmer).gap_pos[1]) {
            for (int j = 0; j < (*triplegapkmer).gap_len[1]; j++) {
                fprintf(se_out, "n");
            }
        }

        // Print the third gap section (dots)
        if (i == (*triplegapkmer).gap_pos[2]) {
            for (int j = 0; j < (*triplegapkmer).gap_len[2]; j++) {
                fprintf(se_out, ".");
            }
        }

        // Print the bases from the triplegap kmer
        if (i < (*triplegapkmer).added_length) {
            // Extract the correct base and print
            int base = ((*triplegapkmer).triplegap_kmer_value >> (((*triplegapkmer).added_length - i - 1) * 2)) & 3;
            fprintf(se_out, "%c", "ACGT"[base]);
        }
    }

    // Flush the output to ensure the print is displayed
    // fflush(stdout);
}

/* SUBROUTINE THAT GENERATES 128 bit BITMASKS FOR NUCLEOTIDES, KMER STRINGS AND DELETIONS */


// Binary search in sorted array
int se_find_index(long int *indices, int n, long int target) {
   int l = 0, r = n - 1;
   while (l <= r) {
       int m = (l + r) / 2;
       if (indices[m] == target) return 1;
       if (indices[m] < target) l = m + 1;
       else r = m - 1;
   }
   return 0;
}

// Merges original kmer and triplegap kmer (in SE_SingleAndTripleGapKmer structure) to one merged kmer
void se_Merge_kmers(SE_SingleAndTripleGapKmer* triplegap_kmer, SE_MergedKmer* merged, short int print_kmer) {
    // Initialize merged kmer value
    merged->kmer_value = 0;
    merged->kmer_length = triplegap_kmer->original_kmer_length + triplegap_kmer->added_length;

    int original_pos = 0; // Position tracker for the original kmer
    int current_pos = 0;  // Position tracker for the merged kmer

    for (int i = 0; i <= triplegap_kmer->added_length; i++) {
        // Handle first gap section (dots)
        if (i == triplegap_kmer->gap_pos[0]) {
            for (int j = 0; j < triplegap_kmer->gap_len[0]; j++) {
                merged->kmer_value = (merged->kmer_value << 2) |
                    ((triplegap_kmer->original_kmer_value >> ((triplegap_kmer->original_kmer_length - original_pos - 1) * 2)) & 3);
                original_pos++;
                current_pos++;
            }
        }

        // Handle middle gap section (n's)
        if (i == triplegap_kmer->gap_pos[1]) {
            merged->gap_position = current_pos;
            merged->gap_length = triplegap_kmer->gap_len[1];
            //if (merged->gap_length == 0) merged->gap_position = 0;  // Sets gap position to 0 if gap length is 0 to make representation compatible with rest of the code
            current_pos += triplegap_kmer->gap_len[1];
        }

        // Handle second gap section (dots)
        if (i == triplegap_kmer->gap_pos[2]) {
            for (int j = 0; j < triplegap_kmer->gap_len[2]; j++) {
                merged->kmer_value = (merged->kmer_value << 2) |
                    ((triplegap_kmer->original_kmer_value >> ((triplegap_kmer->original_kmer_length - original_pos - 1) * 2)) & 3);
                original_pos++;
                current_pos++;
            }
        }

        // Insert bases from the triplegap kmer
        if (i < triplegap_kmer->added_length) {
            merged->kmer_value = (merged->kmer_value << 2) |
                ((triplegap_kmer->triplegap_kmer_value >> ((triplegap_kmer->added_length - i - 1) * 2)) & 3);
            current_pos++;
        }
    }

    // Handle remaining original kmer bases after gaps
    while (original_pos < triplegap_kmer->original_kmer_length) {
        merged->kmer_value = (merged->kmer_value << 2) |
            ((triplegap_kmer->original_kmer_value >> ((triplegap_kmer->original_kmer_length - original_pos - 1) * 2)) & 3);
        original_pos++;
        current_pos++;
    }
    //if (merged->gap_length == 0) printf (" %i ", merged->gap_position);
    
    // Print the merged kmer for verification
    if (print_kmer == 1) se_Kmerprint(merged->kmer_value, merged->kmer_length, merged->gap_position, merged->gap_length);
}

// Helper function to extract a base from kmer_value
int se_Get_Base(__uint128_t kmer, int pos, int length) {
    // Each base is represented by 2 bits
    // Position 0 is the leftmost base
    /* CHANGED: a position outside the k-mer has no base (-1, matches no base). The original shifted by a
       negative amount here (undefined; on x86 it returned A), so alignments running past the end of the
       longer k-mer could match when the compared base was A. */
    if (pos < 0 || pos >= length) return -1;
    return (kmer >> ((length - pos - 1) * 2)) & 3;
}


// Convert a position in the read containing the gap to a position in the bit representation of the gapped kmer
int se_Map_read_pos_to_gapped_kmer(int pos, int gap_pos, int gap_len) {
    if (pos <= gap_pos || gap_len == 0 || gap_pos == 0) return pos;
    else return pos - gap_len;
}

// Compare bases at given positions in two kmers
int se_Compare_bases(long long kmer1, int pos1, int len1,
                 long long kmer2, int pos2, int len2) {
    return se_Get_Base(kmer1, pos1, len1) == se_Get_Base(kmer2, pos2, len2);
}

// Helper function to check if position is in gap
int se_Is_in_gap(int pos, int gap_pos, int gap_len) {
    return (pos > gap_pos && pos <= gap_pos + gap_len);
}

// Compare bases in gapped kmers using actual positions from mapper
int se_Compare_bases_in_gapped_kmers(long long kmer1, int pos1, int gap_pos1, int gap_len1,
                                 long long kmer2, int pos2, int gap_pos2, int gap_len2,
                                 int len1, int len2) {
    
    // Jump over gap in original kmer by adjusting pos 1 and 2 if pos 1 is over gap pos 1
    if (pos1 > gap_pos1)
    {
        pos1 += gap_len1;
        pos2 += gap_len1;
    }
    
    /*/ Check if positions are in gaps
    int in_gap1 = se_Is_in_gap(pos1, gap_pos1, gap_len1);
    int in_gap2 = se_Is_in_gap(pos2, gap_pos2, gap_len2);
    
    if (in_gap1) return 1;  // N matches anything
    if (in_gap2) return in_gap1;  // X only matches N */
    
    // Remap to get actual positions in bit representation
    int actual_pos1 = se_Map_read_pos_to_gapped_kmer(pos1, gap_pos1, gap_len1);
    int actual_pos2 = se_Map_read_pos_to_gapped_kmer(pos2, gap_pos2, gap_len2);
    
    return se_Compare_bases(kmer1, actual_pos1, len1, kmer2, actual_pos2, len2);
}

// kmer aligner
int se_old_align_kmers(long long original_kmer, int original_length, int original_gap_pos, int original_gap_len,
              long long merged_kmer, int merged_length, int merged_gap_pos, int merged_gap_len) {
   
   // Try each possible starting position in merged kmer
   for (int start_pos = 0; start_pos <= merged_length - original_length; start_pos++) {
       int match = 1;
       
       // For each position in original kmer space
       for (int i = 0; i < original_length; i++) {
           // Compare using gapped positions, adjusting merged position by start_pos
           if (!se_Compare_bases_in_gapped_kmers(
                   original_kmer, i, original_gap_pos, original_gap_len,
                   merged_kmer, i + start_pos,
                   merged_gap_pos, merged_gap_len,
                   original_length, merged_length)) {
               match = 0;
               break;
           }
       }
       
       if (match) return start_pos;
   }
   
   return -1;
}

// kmer aligner
int se_align_kmers(long long original_kmer, int original_length, int original_gap_pos, int original_gap_len,
                long long merged_kmer, int merged_length, int merged_gap_pos, int merged_gap_len) {
    // Try each possible starting position in merged kmer
    int start_pos;
    int match = 1;
    for (start_pos = 0 ; start_pos <= merged_length - original_length; start_pos++) {
        //printf("%i:", start_pos);
        match = 1;
        int offset = start_pos;
        // For each position in original kmer space
        for (int i = 0; i < original_length; i++) {
            //printf("%i-", i);
            if (i == original_gap_pos) {offset += original_gap_len - merged_gap_len; /*printf("*");*/}
            if (!se_Compare_bases(original_kmer, i, original_length,
                               merged_kmer, offset + i, merged_length)) {match--; break;}
        }
        if (match) return start_pos;
    }
    return -1;
}

// helper function to map read position to gapped kmer in SE_MergedKmer structure
int se_Map_read_pos_to_merged_kmer(SE_MergedKmer* m, int read_pos)
{
    if (read_pos <= m->gap_position || m->gap_length == 0 || m->gap_position == 0) return read_pos;
    else return read_pos-m->gap_length;
}

// Function to extract triplegap sequence value from SE_MergedKmer
long long se_Get_triplegap_sequence_value(SE_SingleAndTripleGapKmer* o, SE_MergedKmer* m) {
   long long triplegap_value = 0;
   int read_pos = 0;
   
   // Before first gap
   for (int i = 0; i < o->gap_pos[0]; i++) {
       int base = se_Get_Base(m->kmer_value, se_Map_read_pos_to_merged_kmer(m, read_pos++), m->kmer_length);
       if (base < 0) return -1;   /* CHANGED: position outside the merged k-mer -> invalid alignment */
       triplegap_value = (triplegap_value << 2) | base;
   }
   read_pos += o->gap_len[0];
   
   // Between first and second gap
   for (int i = o->gap_pos[0]; i < o->gap_pos[1]; i++) {
       int base = se_Get_Base(m->kmer_value, se_Map_read_pos_to_merged_kmer(m, read_pos++), m->kmer_length);
       if (base < 0) return -1;   /* CHANGED: position outside the merged k-mer -> invalid alignment */
       triplegap_value = (triplegap_value << 2) | base;
   }
   read_pos += o->gap_len[1];
   
   // Between second and third gap
   for (int i = o->gap_pos[1]; i < o->gap_pos[2]; i++) {
       int base = se_Get_Base(m->kmer_value, se_Map_read_pos_to_merged_kmer(m, read_pos++), m->kmer_length);
       if (base < 0) return -1;   /* CHANGED: position outside the merged k-mer -> invalid alignment */
       triplegap_value = (triplegap_value << 2) | base;
   }
   read_pos += o->gap_len[2];
   
   // After third gap
   for (int i = o->gap_pos[2]; i < o->added_length; i++) {
       int base = se_Get_Base(m->kmer_value, se_Map_read_pos_to_merged_kmer(m, read_pos++), m->kmer_length);
       if (base < 0) return -1;   /* CHANGED: position outside the merged k-mer -> invalid alignment */
       triplegap_value = (triplegap_value << 2) | base;
   }
   
   return triplegap_value;
}

// one-sided kmer alignment routine where gap of original kmer is N that can match any base or X, and gap in merged kmer is X, which can match only N
int se_Align_to_identify_triplegapkmer(SE_SingleAndTripleGapKmer* o, SE_MergedKmer* m) {
   // Find alignment position
    
    if(o->debug == 1) {
        printf (" *** aligning ");
        se_Kmerprint(o->original_kmer_value, o->original_kmer_length, o->original_gap_position, o->original_gap_length);
        printf(" to ");
        se_Kmerprint(m->kmer_value, m->kmer_length, m->gap_position, m->gap_length);
    }
   int pos = se_align_kmers(o->original_kmer_value, o->original_kmer_length,
                        o->original_gap_position, o->original_gap_length,
                        m->kmer_value, m->kmer_length,
                        m->gap_position, m->gap_length);
   
    if(o->debug == 1) printf (" align pos: %i ", pos);
    if (pos < 0)
    {
        if(o->debug == 1) printf ("\t**FAILED TO ALIGN** ");
        return 0;
    }
        
    short int original_right_half_length = o->original_kmer_length - o->original_gap_position;
    short int fill = o->original_gap_length - m->gap_length;
    short int left_fill = m->gap_position - o->original_gap_position - pos;
    if (m->gap_length == 0) left_fill = 0;  // if the gap is completely filled, m->gap position is zero which would mess up the calculation
    short int right_fill = fill - left_fill;
    short int total_length_difference = m->kmer_length + m->gap_length - o->original_kmer_length - o->original_gap_length;
    
    short int gap_position_start = o->original_gap_position + pos;  // position in merged kmer coordinate where original gap starts
    
    o->added_length = m->kmer_length - o->original_kmer_length;
    
    o->gap_pos[0] = pos;
    o->gap_pos[1] = o->gap_pos[0] + left_fill;
    o->gap_pos[2] = o->gap_pos[0] + fill;
    

    //o->gap_pos[2] = o->gap_pos[1] + right_fill;
    //o->gap_pos[2] = o->added_length - (total_length_difference - pos);
    //o->gap_pos[2] = m->gap_length - o->original_gap_length - pos;  // math from above
    //o->gap_pos[2] = o->added_length - (o->gap_pos[0] - fill + left_fill);
    

    o->gap_len[0] = o->original_gap_position;
    //o->gap_len[1] = m->gap_length - left_fill;
    o->gap_len[1] = o->original_gap_length - fill;
    o->gap_len[2] = original_right_half_length;
   
    //printf("\nCalculated triplegap positions: %d,%d,%d lengths: %d,%d,%d",o->gap_pos[0], o->gap_pos[1], o->gap_pos[2],o->gap_len[0], o->gap_len[1], o->gap_len[2]); fflush(stdout);
    
    //printf (" %i ", o->triplegap_kmer_value);
    //se_Kmerprint(m->kmer_value, m->kmer_length, m->gap_position, m->gap_length);
    long long tv = se_Get_triplegap_sequence_value(o, m);
    if (tv < 0) return 0;   /* CHANGED: alignment needs bases outside the merged k-mer -> not comparable */
    o->triplegap_kmer_value = tv;
    //printf ("-%i ", o->triplegap_kmer_value);
    
    if(o->debug > 1)
    {
        // Test by merging back
        SE_MergedKmer merged_result;
        se_Merge_kmers(o, &merged_result, 0);
        
        printf("\nMerge test - Original: ");
        se_Triplegap_kmerprint(o);
        printf("\n");
        se_Kmerprint(m->kmer_value, m->kmer_length, m->gap_position, m->gap_length);
        printf(" Result: ");
        se_Kmerprint(merged_result.kmer_value, merged_result.kmer_length, merged_result.gap_position, merged_result.gap_length);
        fflush(stdout);
        
        //if (merged_result.kmer_value != m->kmer_value || merged_result.kmer_length != m->kmer_length || merged_result.gap_position != m->gap_position || merged_result.gap_length != m->gap_length) {return 0;}
    }
    return 1;
}

// Subroutine to find correct triplegap kmer when merged kmer and original kmer are known. Used for index mapping from 5d kmer index using file number, kmer length, gap position, gap length and kmer value to triplegap style 7d array using file number, original kmer number, triplegap kmer length, the three gap positions and triplegap kmer value.
short int se_Identify_triplegapkmer(SE_SingleAndTripleGapKmer* o, SE_MergedKmer* m) {
   
    // printf("\nKmer ");
    // se_Kmerprint (m->kmer_value, m->kmer_length, m->gap_position, m->gap_length);
    // printf("  Index %i,%i,%i converted to ", m->kmer_length, m->gap_position, m->gap_length);
    // Define triplegap_length, gap_fill, bases_added_to_ends
    int triplegap_length = m->kmer_length - o->original_kmer_length;
    o->added_length = triplegap_length;
    int gap_fill = o->original_gap_length - m->gap_length;
    int total_append = o->added_length - gap_fill;

    
    SE_MergedKmer merged_result;
    // printf("Input triplegap Gap Positions: %d, %d, %d\n", o->gap_pos[0], o->gap_pos[1], o->gap_pos[2]);
    // printf("Input triplegap Gap Lengths: %d, %d, %d\n", o->gap_len[0], o->gap_len[1], o->gap_len[2]);
    
    // printf("\n Merged kmer: ");
    // se_Kmerprint(m->kmer_value, m->kmer_length, m->gap_position, m->gap_length);
    
    // printf("\tTriplegap Length: %d\t", triplegap_length);
    // printf("Gap Fill: %d\t", gap_fill);
    // printf("Total Bases Added to Ends: %d\n", total_append);

    // Iterate through all possible triplegap shifts
    for(int left_append = total_append; left_append >= 0; left_append--) {
        
        int invalid_pattern = 0;
        // Define gap positions and lengths
        o->gap_pos[0] = left_append;
        o->gap_len[0] = o->original_gap_position;
        
        o->gap_pos[1] = m->gap_position - o->original_gap_position;
        int left_side_gap_fill_length = o->gap_pos[1] - o->gap_pos[0];
        // disallows if gap positions not ordered
        if (left_side_gap_fill_length < 0) invalid_pattern = 10;
        // disallows if too many bases added to gap
        if (left_side_gap_fill_length > gap_fill) invalid_pattern++;
        o->gap_len[1] = o->original_gap_length - gap_fill + left_side_gap_fill_length;
        
        o->gap_pos[2] = o->added_length - left_append - 1;
        // disallows if wrong number of bases added to gap
        if (o->gap_pos[2] - o->gap_pos[0] != gap_fill) invalid_pattern += 2;
        o->gap_len[2] = o->original_kmer_length - o->original_gap_position;

        // printf("\n--- Testing triplegap with %d bases on the left ---\n", left_append);
        // printf("Triplegap Gap Positions: %d, %d, %d\n", o->gap_pos[0], o->gap_pos[1], o->gap_pos[2]);
        // printf("Triplegap Gap Lengths: %d, %d, %d\n", o->gap_len[0], o->gap_len[1], o->gap_len[2]);
        
        // if (invalid_pattern) printf ("\nInvalid pattern %i", invalid_pattern);
        
        // Extract triplegap_kmer_value from merged_kmer_value based on gap_pos and gap_len
        // printf("\n");
        long long triplegap_kmer_value = 0;
        int current_pos = 0;

        // Extract bases before first gap
        for (int i = 0; i < o->gap_pos[0]; i++) {
            if (current_pos >= m->kmer_length) {
                // printf("Invalid position %d. Skipping.\n", current_pos);
                triplegap_kmer_value = -1;
                break;
            }
            int base = se_Get_Base(m->kmer_value, current_pos, m->kmer_length);
            triplegap_kmer_value = (triplegap_kmer_value << 2) | base;
            // printf("%c", "ACGT"[base]);
            current_pos++;
        }
        if (triplegap_kmer_value == -1) continue;

        // Skip first gap
        current_pos += o->gap_len[0];
        // printf("-");

        // Extract bases between first and second gap
        for (int i = o->gap_pos[0]; i < o->gap_pos[1]; i++) {
            if (current_pos >= m->kmer_length) {
                // printf("Invalid position %d. Skipping.\n", current_pos);
                triplegap_kmer_value = -1;
                break;
            }
            int base = se_Get_Base(m->kmer_value, current_pos, m->kmer_length);
            triplegap_kmer_value = (triplegap_kmer_value << 2) | base;
            // printf("%c", "ACGT"[base]);
            current_pos++;
        }
        if (triplegap_kmer_value == -1) continue;

        // Skip second gap
        current_pos += o->gap_len[1];
        // printf("-");

        // Extract bases between second and third gap
        for (int i = o->gap_pos[1]; i < o->gap_pos[2]; i++) {
            if (current_pos >= m->kmer_length) {
                // printf("Invalid position %d. Skipping.\n", current_pos);
                triplegap_kmer_value = -1;
                break;
            }
            int base = se_Get_Base(m->kmer_value, current_pos, m->kmer_length);
            triplegap_kmer_value = (triplegap_kmer_value << 2) | base;
            // printf("%c", "ACGT"[base]);
            current_pos++;
        }
        if (triplegap_kmer_value == -1) continue;

        // Skip third gap
        current_pos += o->gap_len[2];
        // printf("-");

        // Extract bases after third gap
        for (int i = o->gap_pos[2]; i < o->added_length; i++) {
           if (current_pos >= m->kmer_length) {
               triplegap_kmer_value = -1;
               break;
           }
           int base = se_Get_Base(m->kmer_value, current_pos, m->kmer_length);
           triplegap_kmer_value = (triplegap_kmer_value << 2) | base;
           current_pos++;
        }
        if (triplegap_kmer_value == -1) continue;
        
        // Define a triplegap_kmer SE_SingleAndTripleGapKmer struct
        SE_SingleAndTripleGapKmer triplegap_kmer;
        triplegap_kmer.original_kmer_value = o->original_kmer_value;
        triplegap_kmer.original_kmer_length = o->original_kmer_length;
        triplegap_kmer.original_gap_position = o->original_gap_position;
        triplegap_kmer.original_gap_length = o->original_gap_length;
        triplegap_kmer.added_length = triplegap_length;
        triplegap_kmer.max_length = o->max_length;
        triplegap_kmer.triplegap_kmer_value = triplegap_kmer_value;
        triplegap_kmer.gap_pos[0] = o->gap_pos[0];
        triplegap_kmer.gap_pos[1] = o->gap_pos[1];
        triplegap_kmer.gap_pos[2] = o->gap_pos[2];
        triplegap_kmer.gap_len[0] = o->gap_len[0];
        triplegap_kmer.gap_len[1] = o->gap_len[1];
        triplegap_kmer.gap_len[2] = o->gap_len[2];

        //printf("\n");
        //se_Triplegap_kmerprint(&triplegap_kmer);
        //printf("  for triplegap Kmer Value: %d\n", triplegap_kmer.triplegap_kmer_value);

        // Call se_Merge_kmers
        se_Merge_kmers(&triplegap_kmer, &merged_result, 0);

        //se_Kmerprint(merged_result.kmer_value, merged_result.kmer_length, merged_result.gap_position, merged_result.gap_length);
        
        // printf("\tMerged Kmer Value: %llu\t", (unsigned long long)merged_result.kmer_value);
        // printf("Length: %d\t", merged_result.kmer_length);
        // printf("Gap Position: %d\t", merged_result.gap_position);
        // printf("Gap Length: %d\n", merged_result.gap_length);

        // Compare to input merged kmer
        if(merged_result.kmer_value == m->kmer_value &&
           merged_result.kmer_length == m->kmer_length &&
           merged_result.gap_position == m->gap_position &&
           merged_result.gap_length == m->gap_length)
        {
            //printf("\nMatch found when %d bases on the left!\n", left_append);
            // Print the triplegap kmer
            //se_Triplegap_kmerprint(&triplegap_kmer);
            //printf("**match** at %i,%i,%i,%i", o->added_length, o->gap_pos[0], o->gap_pos[1], o->gap_pos[2]);
            //printf("-- because of match %lu:%lu,%i:%i,%i:%i,%i:%i", (long int) merged_result.kmer_value, (long int) m->kmer_value, merged_result.kmer_length, m->kmer_length, merged_result.gap_position, m->gap_position, merged_result.gap_length, m->gap_length);
            return 1;
        }
    }

    //printf("\nNo matching triplegap kmer found.\n");
    //printf("NO MATCH at len %i:%i,%i,%i", o->added_length, o->gap_pos[0], o->gap_pos[1], o->gap_pos[2]);
    //printf("-- because of mismatch %lu:%lu,%i:%i,%i:%i,%i:%i", (long int) merged_result.kmer_value, (long int) m->kmer_value, merged_result.kmer_length, m->kmer_length, merged_result.gap_position, m->gap_position, merged_result.gap_length, m->gap_length);
    //printf(" Correct: ");
    //se_Kmerprint (m->kmer_value, m->kmer_length, m->gap_position, m->gap_length);
    //printf(" vs ");
    //se_Kmerprint (merged_result.kmer_value, merged_result.kmer_length, merged_result.gap_position, merged_result.gap_length);
    return 0;
}


// Index packer to generate one int describing the four indexing parameters
long int se_pack_index(int l, int len, int p1, int p2, int p3) {
    // Each field is shifted enough to avoid overlap, assuming they stay within expected ranges
    return (long int)l   * 1000000000000L
         + (long int)len * 1000000000L
         + (long int)p1  * 100000L
         + (long int)p2  * 1000L
         + (long int)p3;
}

// check if memory allocated. This does not work because alignment can generate sets of gap positions that are not allocated
int se_Kmer_out_of_range(long int *******counts, SE_SingleAndTripleGapKmer *gap_iter, int file_number)
{
    // Check top-level pointer for file
    if (!counts || !counts[file_number]) return 1;

    // Check second dimension: original_kmer_number
    if (!counts[file_number][gap_iter->original_kmer_number]) return 1;

    // Check third dimension: added_length
    if (!counts[file_number][gap_iter->original_kmer_number][gap_iter->added_length]) return 1;

    // Check gap positions
    if (!counts[file_number][gap_iter->original_kmer_number][gap_iter->added_length][gap_iter->gap_pos[0]]) return 1;
    if (!counts[file_number][gap_iter->original_kmer_number][gap_iter->added_length][gap_iter->gap_pos[0]][gap_iter->gap_pos[1]]) return 1;
    if (!counts[file_number][gap_iter->original_kmer_number][gap_iter->added_length][gap_iter->gap_pos[0]][gap_iter->gap_pos[1]][gap_iter->gap_pos[2]]) return 1;

    // If we get here, it's allocated
    return 0;
}

int se_Kmer_out_of_range_binary(long int *******counts, SE_SingleAndTripleGapKmer *gap_iter, int file_number) {
   long int *index_array = counts[0][0][0][0][0][0];
   if (!index_array) return 1;
   
   long int idx = se_pack_index(gap_iter->original_kmer_number, gap_iter->added_length, gap_iter->gap_pos[0],
                           gap_iter->gap_pos[1], gap_iter->gap_pos[2]);
   
   int left = 2;
   int right = (int)index_array[1];
   printf("Search idx %ld in array size %ld, ", idx, index_array[1]); fflush(stdout);
   
   while (left <= right) {
       int mid = (left + right) / 2;
       long int mid_idx = index_array[mid];
       
       if (mid_idx == idx) {
           printf("FOUND at %d\n", mid); fflush(stdout);
           return 0;
       }
       if (mid_idx < idx) left = mid + 1;
       else right = mid - 1;
   }
   printf("not found\n"); fflush(stdout);
   return 1;
}

// simple linear search for counted triplegap kmers (to prevent access of unallocated memory)
int se_Kmer_out_of_range_linear(long int *******counts, SE_SingleAndTripleGapKmer *gap_iter, int file_number) {
   long int *index_array = counts[0][0][0][0][0][0];
   if (!index_array) return 1;
   
   long int idx = se_pack_index(gap_iter->original_kmer_number, gap_iter->added_length, gap_iter->gap_pos[0],
                           gap_iter->gap_pos[1], gap_iter->gap_pos[2]);
   
    
   //printf("Linear search idx %ld in allocation size %ld, array size %ld, compared to index ", idx, index_array[0], index_array[1]); fflush(stdout);
   
// number of objects is: counts[0][0][0][0][0][0][1] - 1
   for (int i = 2; i <= index_array[1]; i++) {
       //printf ("%ld ", index_array[i]);
       if (index_array[i] == idx) {
         //  printf("FOUND at %d\n", i); fflush(stdout);
           return 0;
       }
   }
   //printf("not found\n"); fflush(stdout);
   return 1;
}


// Comparison function for qsort (descending order)
static int se_compare_counts(const void *a, const void *b) {
    return (*(long int*)b - *(long int*)a); // Sort in descending order
}

// Comparison function for qsort (ascending order)
int se_compare_longs(const void *a, const void *b) {
    return (*(long int *)a < *(long int *)b) ? -1 : (*(long int *)a > *(long int *)b);
}


// smooths counts if smooth parameter is set to 2
long int se_smooth_kmer_counts(long int *******results,
                          SE_SingleAndTripleGapKmer *g,
                          short int file_number,
                          short int smooth) {
    
    // Return 0 if memory is not allocated
    if (se_Kmer_out_of_range_linear(results, g, file_number)) return 0;
    
    long int kmer = g->triplegap_kmer_value;
    
    // Return unsmoothed count if smooth is 0
    if (smooth != 2) {
        /* int dummy;   // debugging uninitialized value from stack allocation
        if (file_number > -999) dummy = 1;
        if (g->original_kmer_number > -999) dummy = 1;
        if (g->added_length > -999) dummy = 1;
        if (g->gap_pos[0] > -999) dummy = 1;
        if (g->gap_pos[1] > -999) dummy = 1;
        if (g->gap_pos[2] > -999) dummy = 1;
        if (kmer > -999) dummy = 1; */
        return results[file_number][g->original_kmer_number][g->added_length][g->gap_pos[0]][g->gap_pos[1]][g->gap_pos[2]][kmer];
    }
    
    // Get original kmer count
    long int original_count = results[file_number][g->original_kmer_number][g->added_length][g->gap_pos[0]][g->gap_pos[1]][g->gap_pos[2]][kmer];
    
    // Store neighbor counts (excluding original kmer)
    long int neighbor_counts[3 * g->added_length]; // Max neighbors: 3 options per position
    int count = 0;
    
    // Generate all Hamming distance 1 neighbors
    long int lowbit = 1;  // For A-C or G-T transitions
    long int highbit = 2; // For A-G or C-T transitions
    long int compared_kmer;
    
    for(short int position = 0; position < g->added_length; position++, lowbit <<= 2, highbit <<= 2) {
        // First substitution (A↔C, G↔T)
        compared_kmer = lowbit ^ kmer;
        neighbor_counts[count++] = results[file_number][g->original_kmer_number][g->added_length][g->gap_pos[0]][g->gap_pos[1]][g->gap_pos[2]][compared_kmer];
        
        // Second substitution (A↔G, C↔T)
        compared_kmer = highbit ^ kmer;
        neighbor_counts[count++] = results[file_number][g->original_kmer_number][g->added_length][g->gap_pos[0]][g->gap_pos[1]][g->gap_pos[2]][compared_kmer];
        
        // Third substitution (A↔T, C↔G)
        compared_kmer = lowbit ^ compared_kmer;
        neighbor_counts[count++] = results[file_number][g->original_kmer_number][g->added_length][g->gap_pos[0]][g->gap_pos[1]][g->gap_pos[2]][compared_kmer];
    }
    
    // Sort counts in descending order
    qsort(neighbor_counts, count, sizeof(long int), se_compare_counts);
    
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

static double se_shard_smoothed(long int *******results, SE_SingleAndTripleGapKmer *g, short int file)
{   /* ADDED: smoothing variants */
    if (se_shard_smooth == 0) return (double)se_smooth_kmer_counts(results, g, file, 0);
    if (se_shard_smooth != 2) return (double)se_smooth_kmer_counts(results, g, file, 2);
    if (se_Kmer_out_of_range_linear(results, g, file)) return 0.0;
    long int *tab = results[file][g->original_kmer_number][g->added_length][g->gap_pos[0]][g->gap_pos[1]][g->gap_pos[2]];
    long int kmer = g->triplegap_kmer_value, sum = 0;
    int cnt = 0;
    for (short int pos = 0; pos < g->added_length; pos++)
        for (int b = 0; b < 4; b++) {
            long int nb = (kmer & ~(3L << (2 * pos))) | ((long)b << (2 * pos));
            if (nb != kmer) { sum += tab[nb]; cnt++; }
        }
    return (tab[kmer] + (cnt ? (double)sum / cnt : 0.0)) / 2.0;
}

static int se_compare_doubles_desc(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) ? 1 : (da > db) ? -1 : 0;
}

static double se_shard_excess(long int *******results, SE_SingleAndTripleGapKmer *g)   /* ADDED */
{
    if (se_shard_smooth == 0 || se_shard_smooth == 2) {
        /* Linear (raw or mean of all neighbors): commutes with subtraction */
        return se_shard_smoothed(results, g, 1) - se_shard_lambda * se_shard_smoothed(results, g, 0);
    }
    /* F46 fix for top10 (nonlinear): subtract background per neighbor BEFORE sorting top 10 */
    int oob1 = se_Kmer_out_of_range_linear(results, g, 1);
    int oob0 = se_Kmer_out_of_range_linear(results, g, 0);
    if (oob1 && oob0) return 0.0;
    long int *t1 = oob1 ? NULL : results[1][g->original_kmer_number][g->added_length][g->gap_pos[0]][g->gap_pos[1]][g->gap_pos[2]];
    long int *t0 = oob0 ? NULL : results[0][g->original_kmer_number][g->added_length][g->gap_pos[0]][g->gap_pos[1]][g->gap_pos[2]];
    long int kmer = g->triplegap_kmer_value;
    double orig = (t1 ? (double)t1[kmer] : 0.0) - se_shard_lambda * (t0 ? (double)t0[kmer] : 0.0);
    double nb_exc[3 * 20];
    int count = 0;
    for (short int pos = 0; pos < g->added_length; pos++)
        for (int b = 0; b < 4; b++) {
            long int nb = (kmer & ~(3L << (2 * pos))) | ((long)b << (2 * pos));
            if (nb != kmer)
                nb_exc[count++] = (t1 ? (double)t1[nb] : 0.0) - se_shard_lambda * (t0 ? (double)t0[nb] : 0.0);
        }
    if (count == 0) return orig;
    qsort(nb_exc, count, sizeof(double), se_compare_doubles_desc);
    int top_n = (count < 10) ? count : 10;
    double sum = 0.0;
    for (int i = 0; i < top_n; i++) sum += nb_exc[i];
    return 0.5 * (orig + sum / (double)top_n);
}

static double se_shard_null_share(long int kmer, short int added_length)   /* ADDED */
{
    if (se_shard_null == 0) return pow(0.25, added_length);
    double q = 1.0;
    for (short int pos = 0; pos < added_length; pos++) q *= se_shard_f[(kmer >> (2 * pos)) & 3];
    return q;
}

static double se_shard_parent_excess(long int *******results, SE_SingleAndTripleGapKmer *g)
{   /* ADDED: the better of the two parents (outermost added base dropped at either end) */
    short int a = g->added_length;
    if (a <= 1) return se_shard_E0;
    if (!(se_pcache.filled && se_pcache.l == g->original_kmer_number && se_pcache.a == a
          && se_pcache.g0 == g->gap_pos[0] && se_pcache.g1 == g->gap_pos[1] && se_pcache.g2 == g->gap_pos[2])) {
        SE_SingleAndTripleGapKmer q = *g;
        q.added_length = a - 1;
        long int n = 1L << (2 * (a - 1));
        for (long int v = 0; v < n; v++) { q.triplegap_kmer_value = v; se_pcache.v[v] = se_shard_excess(results, &q); }
        se_pcache.l = g->original_kmer_number; se_pcache.a = a;
        se_pcache.g0 = g->gap_pos[0]; se_pcache.g1 = g->gap_pos[1]; se_pcache.g2 = g->gap_pos[2];
        se_pcache.filled = 1;
    }
    long int k = g->triplegap_kmer_value;
    double p1 = se_pcache.v[k >> 2], p2 = se_pcache.v[k & ((1L << (2 * (a - 1))) - 1)];
    return p1 > p2 ? p1 : p2;
}

static double se_shard_score(long int *******results, SE_SingleAndTripleGapKmer *g)   /* ADDED */
{
    if (g->added_length == 0) return 0.0;
    if (se_shard_parent) {
        double par = se_shard_parent_excess(results, g);
        if (par < 0) par = 0;
        return se_shard_excess(results, g) - par * (se_shard_null == 0 ? 0.25
                                                    : se_shard_f[(g->triplegap_kmer_value >> (2 * (g->added_length - 1))) & 3]);
    }
    return se_shard_excess(results, g) - se_shard_E0 * se_shard_null_share(g->triplegap_kmer_value, g->added_length);
}

static int se_shard_columns_informative(long int *******results, SE_SingleAndTripleGapKmer *g)
{   /* ADDED: G test per added position: are the 4 excesses further from the composition null than se_shard_col? */
    if (se_shard_col <= 0.0 && se_shard_ic <= 0.0) return 1;
    SE_SingleAndTripleGapKmer t = *g;
    long int kmer = g->triplegap_kmer_value;
    for (short int pos = 0; pos < g->added_length; pos++) {
        double e[4], tot = 0.0;
        for (int b = 0; b < 4; b++) {
            t.triplegap_kmer_value = (kmer & ~(3L << (2 * pos))) | ((long)b << (2 * pos));
            e[b] = se_shard_excess(results, &t);
            if (e[b] < 0) e[b] = 0;
            tot += e[b];
        }
        if (tot <= 0) return 0;
        double G = 0.0, ic = 0.0;
        for (int b = 0; b < 4; b++) {
            double pb = e[b] / tot, exp_b = tot * se_shard_f[b];
            if (e[b] > 0 && exp_b > 0) G += 2.0 * e[b] * log(e[b] / exp_b);
            if (pb > 0) ic += pb * log2(pb / se_shard_f[b]);       /* ADDED: information of this column, in bits */
        }
        if (se_shard_col > 0.0 && G < se_shard_col) return 0;
        if (se_shard_ic > 0.0 && ic < se_shard_ic) return 0;
    }
    return 1;
}

// inline function to check if another kmer count is higher than current kmer
static inline int se_check_kmer(
    long int *******results,
    SE_SingleAndTripleGapKmer *orig_kmer,
    short int file_number,
    short int current_kmer_length,
    short int current_gap_position,
    short int current_gap_length,
    long int compared_kmer,
    long int kmer1_incidence,
    int background_subtraction,
    double scale_factor,
    double kmer_length_difference_cutoff,
    short int original_kmer_length,
    short int robust)  // Added parameter
{
    
    SE_MergedKmer full_kmer;
    full_kmer.kmer_value = compared_kmer;
    full_kmer.kmer_length = current_kmer_length;
    full_kmer.gap_position = current_gap_position;
    full_kmer.gap_length = current_gap_length;
    
    if (orig_kmer->debug > 2) {
        printf(" ");
        se_Kmerprint(compared_kmer, current_kmer_length, current_gap_position, current_gap_length);
        printf(" ");
        se_Kmerprint(orig_kmer->original_kmer_value, orig_kmer->original_kmer_length, orig_kmer->original_gap_position, orig_kmer->original_gap_length);
        printf(" ");
        se_Triplegap_kmerprint(orig_kmer);
        printf(" Count: %li", (long int) kmer1_incidence);
        
    }
    
    // convert index from 5d to 7d
    short int map_index = se_Align_to_identify_triplegapkmer(orig_kmer, &full_kmer);
    if (map_index == 0) return 0;
    
    if (se_cond_mode == 2) return se_shard_score(results, orig_kmer) > se_shard_k1;   /* ADDED: shard mode */
    if (se_cond_mode) {   /* ADDED */
        long s2 = se_smooth_kmer_counts(results, orig_kmer, 1, 0), b2 = se_smooth_kmer_counts(results, orig_kmer, 0, 0);
        if (current_kmer_length == original_kmer_length)         /* same length: larger excess over background wins */
            return (s2 - b2 * se_cond_scale) > (se_cond_k1_sig - se_cond_k1_bg * se_cond_scale);
        if (current_kmer_length > original_kmer_length)          /* longer wins if its extra base is enriched */
            return se_cond_supported(s2, b2, se_cond_k1_sig, se_cond_k1_bg, current_kmer_length - original_kmer_length);
        if (s2 < se_cond_k1_sig || b2 < se_cond_k1_bg) return 0;       /* shorter not counted: no comparison */
        return !se_cond_supported(se_cond_k1_sig, se_cond_k1_bg, s2, b2, original_kmer_length - current_kmer_length); /* shorter wins if our extra base is not enriched */
    }
    long int kmer2_incidence = se_smooth_kmer_counts(results, orig_kmer, file_number, background_subtraction);
    if (robust) kmer2_incidence += (int) sqrt(kmer2_incidence);
    
    long int background;

    if (orig_kmer->debug == 1) {
        printf(" **");
        se_Kmerprint(full_kmer.kmer_value, full_kmer.kmer_length, full_kmer.gap_position, full_kmer.gap_length);
        printf(" ");
        se_Kmerprint(orig_kmer->original_kmer_value, orig_kmer->original_kmer_length, orig_kmer->original_gap_position, orig_kmer->original_gap_length);
        printf(" pos:len %i:%i,%i:%i,%i:%i ", orig_kmer->gap_pos[0], orig_kmer->gap_len[0], orig_kmer->gap_pos[1], orig_kmer->gap_len[1], orig_kmer->gap_pos[2], orig_kmer->gap_len[2]);
        se_Triplegap_kmerprint(orig_kmer);
        printf(" Counts: %li vs %li, index %i **\t", (long int) kmer1_incidence, (long int) kmer2_incidence, map_index);
        
    }
    

    
    if (background_subtraction) {
        if (scale_factor >= 1.0) {
            background = se_smooth_kmer_counts(results, orig_kmer, 0, background_subtraction);
            kmer2_incidence -= background * (long int)scale_factor;
        } else {
            background = se_smooth_kmer_counts(results, orig_kmer, 0, background_subtraction);
            kmer2_incidence = kmer2_incidence * (long int)(1.0/scale_factor) - background;
        }
    }
    
    // Regular comparison for same length kmers
    if (current_kmer_length == original_kmer_length) {
        if (orig_kmer->debug == -1 && kmer2_incidence == kmer1_incidence && kmer1_incidence > 1000) {
            printf (" self? ");
            se_Kmerprint(full_kmer.kmer_value, full_kmer.kmer_length, full_kmer.gap_position, full_kmer.gap_length);
            printf(" ");
            se_Triplegap_kmerprint(orig_kmer);
        }
        return (kmer2_incidence > kmer1_incidence);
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

/* SUBROUTINE THAT DETERMINES IF GAP IS AT EITHER OF THE CENTER POSITIONS, IF count_also is set to != 1 returns true */
short int se_Centergap (short int count_also_spaced_kmers, short int kmer_length, short int gap_position)
{
if (count_also_spaced_kmers != 1) return (1);
if (gap_position == kmer_length / 2) return (1);
if (kmer_length % 2 == 1 && gap_position == kmer_length / 2 - 1) return (1);
else return (0);
}

/* Localmax algorithm adapted to the merged kmer approach */
short int se_Mergedkmer_Localmax(long int *******results, SE_SingleAndTripleGapKmer *gap_iter, SE_MergedKmer *merged_kmer,
                            short int background_subtraction,
                            double scale_factor, short int robust, double kmer_length_difference_cutoff) {

    // only consider signal counts
    short int file_number = 1;
    
   long int current_kmer = merged_kmer->kmer_value;
   short int current_kmer_length = merged_kmer->kmer_length;
   short int shortest_kmer = 1;
    short int longest_kmer_counted = gap_iter->original_kmer_length + gap_iter->max_length; // input here are the extended kmers, so original gapped kmer + max added length input parameter is the correct value;
   short int current_gap_position = merged_kmer->gap_position;
   short int current_gap_length = merged_kmer->gap_length;
    
    short int original_kmer_length = current_kmer_length;
    short int count_also_spaced_kmers = 2;
    short int too_long_kmer = longest_kmer_counted + 1;

    if (se_cond_mode) {   /* ADDED */
        se_cond_k1_sig = se_smooth_kmer_counts(results, gap_iter, 1, 0);
        se_cond_k1_bg = se_smooth_kmer_counts(results, gap_iter, 0, 0);
    }
    if (se_cond_mode == 2) se_shard_k1 = se_shard_score(results, gap_iter);   /* ADDED: shard mode */
    // Calculate initial kmer1_incidence
    long int kmer1_incidence;
    if (background_subtraction) {
        long int background = se_smooth_kmer_counts(results, gap_iter, 0, background_subtraction);
        if (scale_factor >= 1.0) {
            kmer1_incidence = se_smooth_kmer_counts(results, gap_iter, file_number, background_subtraction)
                             - background * (long int)scale_factor;
        } else {
            kmer1_incidence = se_smooth_kmer_counts(results, gap_iter, file_number, background_subtraction)
                             * (long int)(1.0/scale_factor) - background;
        }
    } else {
        kmer1_incidence = se_smooth_kmer_counts(results, gap_iter, file_number, background_subtraction);
    }

    //if (robust) kmer1_incidence -= sqrt(kmer1_incidence);
    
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

    short int number_of_comparisons;

    //gap_iter->debug = 0;
    if (gap_iter->debug == 1) printf (" len:%i", current_kmer_length);
    /* Substitution; HAMMING OF 1 */
    for(position=0, number_of_comparisons = 0; position < current_kmer_length; position++, lowbit <<= 2, highbit <<= 2) {
        
        compared_kmer = lowbit ^ current_kmer;
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
        
        compared_kmer = highbit ^ current_kmer;
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
        
        //gap_iter->debug = -1;
        compared_kmer = lowbit ^ compared_kmer;
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
        number_of_comparisons++;

    }
    //gap_iter->debug = 0;
    
    /* Shift */
    shift = (current_gap_length != 0);
    current_gap_position += shift;
    
    if (current_gap_length == 0 || (count_also_spaced_kmers == 2 - SE_SHIFTED_GAP_POSITIONS && current_gap_position < current_kmer_length)
        || (current_kmer_length % 2 == 1 && count_also_spaced_kmers == 1 && current_gap_position == current_kmer_length / 2 + 1)) {
        
        compared_kmer = (current_kmer >> 2) & lowmask_ULL[current_kmer_length-1];
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
        
        lowbit >>= 2; highbit >>= 2;
        compared_kmer = lowbit ^ compared_kmer;
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
        
        compared_kmer = highbit ^ compared_kmer;
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
        
        compared_kmer = lowbit ^ compared_kmer;
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
    }
    
    current_gap_position -= shift;
    current_gap_position -= shift;
    if (current_gap_length == 0 || (count_also_spaced_kmers == 2 - SE_SHIFTED_GAP_POSITIONS && current_gap_position > 0)
        || (current_kmer_length % 2 == 1 && count_also_spaced_kmers == 1 && current_gap_position == current_kmer_length / 2)) {
        
        compared_kmer = (current_kmer << 2) & lowmask_ULL[current_kmer_length-1];
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
        
        lowbit = 1; highbit = 2;
        compared_kmer = lowbit ^ compared_kmer;
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
        
        compared_kmer = highbit ^ compared_kmer;
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
        
        compared_kmer = lowbit ^ compared_kmer;
        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
    }
    
    current_gap_position += shift;
    lowbit = 1; highbit = 2;
    if (count_also_spaced_kmers != 0) {
        if(current_gap_position == 0) current_gap_position = current_kmer_length / 2;
        
        /* Longer Gap */
        current_gap_length++;
        if (current_gap_length < Nlength - current_kmer_length && current_gap_length < SE_MAX_GAP_LENGTH && true_gap_length != 0) {
            compared_kmer = (current_kmer & highmask_ULL[current_kmer_length-current_gap_position]) | ((current_kmer << 2) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
            
            for(first_half = 0; first_half < 2; first_half++) {
                if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                
                compared_kmer = lowbit ^ compared_kmer;
                if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                
                compared_kmer = highbit ^ compared_kmer;
                if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                
                compared_kmer = lowbit ^ compared_kmer;
                if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                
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
                if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                
                compared_kmer = lowbit ^ compared_kmer;
                if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                
                compared_kmer = highbit ^ compared_kmer;
                if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                
                compared_kmer = lowbit ^ compared_kmer;
                if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                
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
                    compared_kmer = (current_kmer & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));

                    for(first_half = 0; first_half < 2; first_half++) {
                        if (current_gap_position < current_kmer_length && current_gap_position > 0 && (count_also_spaced_kmers == 2 ||
                            (count_also_spaced_kmers == 1 && ((current_gap_position == current_kmer_length / 2) || current_gap_position == current_kmer_length / 2 + 1)))) {
                            
                            if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                            compared_kmer = lowbit ^ compared_kmer;
                            if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                            compared_kmer = highbit ^ compared_kmer;
                            if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                            compared_kmer = lowbit ^ compared_kmer;
                            if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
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
                            if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                            compared_kmer = lowbit ^ compared_kmer;
                            if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                            compared_kmer = highbit ^ compared_kmer;
                            if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                            compared_kmer = lowbit ^ compared_kmer;
                            if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                            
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
                            if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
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
                        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                    }
                }
                
                /* Right part */
                if (current_gap_position != 1 && right == 1) {
                    if (current_gap_position > 0) current_gap_position--;
                    compared_kmer = (current_kmer & lowmask_ULL[current_kmer_length-1]);
                    if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                }
                
                current_gap_position = true_gap_position;
                
                /* Shorter with longer gap */
                if(count_also_spaced_kmers != 0 && true_gap_position != 0 && current_gap_length < SE_MAX_GAP_LENGTH) {
                    current_gap_length++;
                    if (current_gap_position < current_kmer_length && left == 1) {
                        compared_kmer = ((current_kmer >> 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                    }
                    
                    if(current_gap_position > 1 && right == 1) {
                        current_gap_position--;
                        compared_kmer = ((current_kmer >> 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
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
                    if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                }
                else if(current_kmer_length-current_gap_position == 0) {
                    current_gap_length = 0;
                    current_gap_position = 0;
                    compared_kmer = (current_kmer >> 2);
                    if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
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
                        
                        //gap_iter->debug = 1;
                        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                        compared_kmer = lowbit ^ compared_kmer;
                        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                        compared_kmer = highbit ^ compared_kmer;
                        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                        compared_kmer = lowbit ^ compared_kmer;
                        if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                        //gap_iter->debug = 0;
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
                //gap_iter->debug = 1;
                        if(count_also_spaced_kmers != 0 && true_gap_length >= 1) {
                            current_gap_length--;
                            lowbit = 1; highbit = 2;
                            lowbit <<= ((current_kmer_length - current_gap_position-1)*2); highbit <<= ((current_kmer_length - current_gap_position-1)*2);
                            compared_kmer = ((current_kmer << 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                            if (current_gap_length == 0) current_gap_position = 0;
                            
                            for(first_half = 0; first_half < 2; first_half++) {
                                if (current_gap_position < current_kmer_length && (current_gap_position == 0 || se_Centergap (count_also_spaced_kmers, current_kmer_length, current_gap_position))) {
                                    if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                                    compared_kmer = lowbit ^ compared_kmer;
                                    if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                                    compared_kmer = highbit ^ compared_kmer;
                                    if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                                    compared_kmer = lowbit ^ compared_kmer;
                                    if(se_check_kmer(results, gap_iter, file_number, current_kmer_length, current_gap_position, current_gap_length, compared_kmer, kmer1_incidence, background_subtraction, scale_factor, kmer_length_difference_cutoff, original_kmer_length, robust)) return 0;
                                }
                                
                                current_gap_position++;
                                if (current_gap_position > current_kmer_length || current_gap_position == 1) break;
                                compared_kmer = ((current_kmer << 2) & highmask_ULL[current_kmer_length - current_gap_position]) | ((current_kmer) & (lowmask_ULL[current_kmer_length-current_gap_position-1]));
                            }
                            current_gap_length++;
                        }
                    //gap_iter->debug = 0;
                    }
                    current_gap_position = true_gap_position;
                    return 1;
                }

void se_Test_Compute_triplegap_kmer(SE_SingleAndTripleGapKmer* o, SE_MergedKmer* merged_kmer) {
se_Identify_triplegapkmer(o, merged_kmer);
}

// iterator that finds allowed gap patterns for a triplegapped fill kmer straddling a gapped kmer
short int se_move_gaps(SE_SingleAndTripleGapKmer* iter) {

    // reiterates until allowed pattern found
    for (;;)
    {
        
        if((*iter).gap_pos[2] < (*iter).added_length) { ((*iter).gap_pos[2])++;}
        
        else if ((*iter).gap_pos[1] < (*iter).added_length) { ((*iter).gap_pos[1])++; (*iter).gap_pos[2] = (*iter).gap_pos[1];}
        
        else if ((*iter).gap_pos[0] < (*iter).added_length) { ((*iter).gap_pos[0])++; (*iter).gap_pos[1] = (*iter).gap_pos[0]; (*iter).gap_pos[2] = (*iter).gap_pos[0];}
        
        else if ((*iter).added_length >= (*iter).max_length) return 0;
        
        else {
            (*iter).added_length++;
            for (int i = 0; i < 3; i++) (*iter).gap_pos[i] = 0;
            }
        
        // allowed patterns have fewer or equal number of bases within the original gap. All cases with fewer bases are allowed.
        if ((*iter).gap_pos[2] - (*iter).gap_pos[0] < (*iter).original_gap_length) break;
        // but only one case where the gap is completely filled is allowed
        if ((*iter).gap_pos[2] - (*iter).gap_pos[0] == (*iter).original_gap_length && (*iter).gap_pos[1] == (*iter).gap_pos[0]) break;
        
    }
    
    //
    //se_Triplegap_kmerprint(iter);
    
    // calculates filler triplegap kmer lengths based on original kmer
    // first gap is always as long as the first half of the original kmer
    (*iter).gap_len[0] = (*iter).original_gap_position;
    
    // second gap is shorter than original gap length (sum of lengths of the filler kmer bases in the gap)
    (*iter).gap_len[1] = (*iter).original_gap_length + (*iter).gap_pos[0] - (*iter).gap_pos[2];
    
    // last gap must end at original kmer lenght + original gap length (total original kmer width)
    // (*iter).gap_len[2] = (*iter).original_kmer_length + (*iter).original_gap_length - (*iter).gap_len[0] - (*iter).gap_len[1] + (*iter).gap_pos[0] - (*iter).gap_pos[2];
    
    // and more simply, last gap jumps over the right part of the original kmer
    (*iter).gap_len[2] = (*iter).original_kmer_length - (*iter).original_gap_position;
    // (*iter).gap_len[2] = (*iter).original_kmer_length + (*iter).original_gap_length - (*iter).gap_len[0] - (*iter).gap_len[1] + (*iter).gap_pos[0] - (*iter).gap_pos[2];
    
    
    //printf("\nOrig kmer ");
    //se_Kmerprint(iter->original_kmer_value, iter->original_kmer_length, iter->original_gap_position, iter->original_gap_length); fflush(stdout);
    //printf(":added lengths-%i:%i gap pos:lengths %i:%i,%i:%i,%i:%i", (*iter).original_kmer_length, (*iter).added_length, (*iter).gap_pos[0], (*iter).gap_len[0], (*iter).gap_pos[1], (*iter).gap_len[1], (*iter).gap_pos[2], (*iter).gap_len[2]);
    
    return 1;
    }

void se_Set_original_kmer_value(const char* sequence, SE_SingleAndTripleGapKmer* gap_info) {
   gap_info->original_kmer_value = 0;
   
   for(int i = 0; i < strlen(sequence); i++) {
       if(sequence[i] != 'n') {
           gap_info->original_kmer_value = gap_info->original_kmer_value << 2;
           switch(sequence[i]) {
               case 'A': gap_info->original_kmer_value |= 0; break;
               case 'C': gap_info->original_kmer_value |= 1; break;
               case 'G': gap_info->original_kmer_value |= 2; break;
               case 'T': gap_info->original_kmer_value |= 3; break;
           }
       }
   }
}

static void se_count_gap_configs(const SE_SingleAndTripleGapKmer *init)
{
    for (int i = 0; i < 64; i++) se_gap_mult[i] = 0;
    SE_SingleAndTripleGapKmer g = *init;
    do { if (g.added_length >= 0 && g.added_length < 64) se_gap_mult[g.added_length]++; } while (se_move_gaps(&g));
}

// Get gap info from sequence and set kmer value
void se_Set_original_gap_info_and_init(const char* sequence, SE_SingleAndTripleGapKmer* g, short int max_length, short int input_kmer_number) {
    g->added_length = 0;
    g->max_length = max_length;
    g->original_gap_position = 0;
    g->original_gap_length = 0;
    g->original_kmer_value = 0;
    g->original_kmer_number = input_kmer_number;
    g->debug = 0;
    
    for(int i = 0; i < 3; i++) {
        g->gap_pos[i] = 0;
        g->gap_len[i] = 0;
    }
    
    // First count length and find gap
    int seq_len = strlen(sequence);
    for(int i = 0; i < seq_len; i++) {
        if(sequence[i] == 'n') {
            if(g->original_gap_length == 0) {
                g->original_gap_position = i;
            }
            (g->original_gap_length)++;
        }
    }
    g->original_kmer_length = seq_len - g->original_gap_length;
    
    se_Set_original_kmer_value(sequence, g);
    // Build value using bit shifts

    // se_Kmerprint(g->original_kmer_value, g->original_kmer_length, g->original_gap_position, g->original_gap_length); fflush(stdout);
}

long int******* se_allocate_counts(int num_files, SE_LocalMaxTable* table, int max_extension) {
    
    int num_local_max = table->num_entries;
    long total_bytes = 0;
    
    // Dimension 1: top-level array of pointers
    long int******* counts = calloc(num_files, sizeof(*counts));
    if (!counts) {
        return NULL;   /* CHANGED: was fprintf + exit */
    }
    total_bytes += num_files * sizeof(*counts);

    for (int f = 0; f < num_files; f++) {
        // Dimension 2
        if (!counts[f]) {
            counts[f] = calloc(num_local_max, sizeof(*counts[f]));
            if (!counts[f]) {
                return NULL;   /* CHANGED: was fprintf + exit */
            }
            total_bytes += num_local_max * sizeof(*counts[f]);
        }

        for (int l = 0; l < num_local_max; l++) {
            // Dimension 3
            if (!counts[f][l]) {
                counts[f][l] = calloc(SE_MAX_ADDED_LEN + 1, sizeof(*counts[f][l]));
                if (!counts[f][l]) {
                    return NULL;   /* CHANGED: was fprintf + exit */
                }
                total_bytes += (SE_MAX_ADDED_LEN + 1) * sizeof(*counts[f][l]);
            }

            // Initialize gap iterator for this local max entry
            SE_SingleAndTripleGapKmer gap_iter;
            se_Set_original_gap_info_and_init(table->entries[l].sequence, &gap_iter, max_extension, l);

            // printf("\nAllocating for local max: %s\n", table->entries[l].sequence);
            // printf("Original gap pos=%d len=%d\n", gap_iter.original_gap_position, gap_iter.original_gap_length);
            
            // Allocate space for index
            // Allocate counts[0][0][0] if not already allocated
            if (!counts[0][0][0]) {
                counts[0][0][0] = calloc(1, sizeof(*counts[0][0][0]));
         
            // Allocate counts[0][0][0][0] if not already allocated
            if (!counts[0][0][0][0]) {
                counts[0][0][0][0] = calloc(1, sizeof(*counts[0][0][0][0]));
            }
            // Allocate counts[0][0][0][0][0] if not already allocated
            if (!counts[0][0][0][0][0]) {
                counts[0][0][0][0][0] = calloc(1, sizeof(*counts[0][0][0][0][0]));
            }
            // Allocate counts[0][0][0][0][0][0] if not already allocated
            if (!counts[0][0][0][0][0][0]) {
                short int initial_indices = 100;
                counts[0][0][0][0][0][0] = calloc(initial_indices, sizeof(long int));
                counts[0][0][0][0][0][0][0] = initial_indices;  // size of allocation
                counts[0][0][0][0][0][0][1] = 1;                // number of indices found + 1 (as two slots used for allocation and last position)
            }
            }
            // Initialize the first index to indicate number of indices
            
            // Allocate for each gap pattern
            do {
                int len = gap_iter.added_length;
                int seq_space = 1 << (2 * len); // 4^len

                long int *index_array = counts[0][0][0][0][0][0];
                long int current_count = index_array[1];
                long int idx = se_pack_index(gap_iter.original_kmer_number, len, gap_iter.gap_pos[0], gap_iter.gap_pos[1], gap_iter.gap_pos[2]);

                if (index_array[1] >= index_array[0] - 2) {
                    long int number_of_indices = 2 * index_array[0];
                   // printf("\nReallocating to size %li", number_of_indices); fflush(stdout);
                   //printf("Array count before realloc: %ld\n", index_array[0]); fflush(stdout);
                    counts[0][0][0][0][0][0] = realloc(counts[0][0][0][0][0][0], number_of_indices * sizeof(long int));
                    index_array = counts[0][0][0][0][0][0];
                    index_array[0] = number_of_indices;
                    // printf("Array count after realloc: %ld, indices %ld\n", index_array[0], index_array[1]); fflush(stdout);
                }
                index_array[1]++;
                index_array[index_array[1]] = idx;

                //printf(" added packed index %ld at position %ld", idx, index_array[1]); fflush(stdout);
                
                // Dimension 4
                if (!counts[f][l][len]) {
                    counts[f][l][len] = calloc(len + 1, sizeof(*counts[f][l][len]));
                    if (!counts[f][l][len]) {
                        return NULL;   /* CHANGED: was fprintf + exit */
                    }
                    total_bytes += (len + 1) * sizeof(*counts[f][l][len]);
                }

                // Dimension 5
                if (!counts[f][l][len][gap_iter.gap_pos[0]]) {
                    counts[f][l][len][gap_iter.gap_pos[0]] = calloc(len + 1, sizeof(*counts[f][l][len][gap_iter.gap_pos[0]]));
                    if (!counts[f][l][len][gap_iter.gap_pos[0]]) {
                        return NULL;   /* CHANGED: was fprintf + exit */
                    }
                    total_bytes += (len + 1) * sizeof(*counts[f][l][len][gap_iter.gap_pos[0]]);
                }

                // Dimension 6
                if (!counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]]) {
                    counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]] =
                        calloc(len + 1, sizeof(*counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]]));
                    if (!counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]]) {
                        return NULL;   /* CHANGED: was fprintf + exit */
                    }
                    total_bytes += (len + 1) * sizeof(*counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]]);
                }

                // Dimension 7
                if (!counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]][gap_iter.gap_pos[2]]) {
                    counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]][gap_iter.gap_pos[2]] =
                        calloc(seq_space, sizeof(*counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]][gap_iter.gap_pos[2]]));
                    if (!counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]][gap_iter.gap_pos[2]]) {
                        return NULL;   /* CHANGED: was fprintf + exit */
                    }
                    total_bytes += seq_space * sizeof(*counts[f][l][len][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]][gap_iter.gap_pos[2]]);
                }

                // printf("Allocating pattern: len=%d gaps=%d,%d,%d seq_space=%d\n",len,gap_iter.gap_pos[0],gap_iter.gap_pos[1],gap_iter.gap_pos[2],seq_space);
                
                // add original kmer counts to 7d matrix
                // if (f == 1 && !counts[f][l][0][0][0][0]) counts[f][l][0][0][0][0] = calloc (3, sizeof(long int));
                // if (f == 1) counts[f][l][0][0][0][0][0] = table->entries[l].signal_count;
                
            } while (se_move_gaps(&gap_iter));
        }
    }

    // printf("Total memory allocated: %ld bytes (%.2f MB)\n",total_bytes, total_bytes / (1024.0 * 1024.0));
    long int *index_array = counts[0][0][0][0][0][0];
    //printf("\nSorting"); fflush(stdout);
    return counts;
}



// Function to read local maxima table


// Function to check if character is a valid nucleotide (including IUPAC codes)


// Function to check if string is a valid kmer


// Function to read local maxima table


// Helper function to convert sequence to index


void se_find_extended_kmers(
   const char* sequence,
   int seq_len,
   const SE_LocalMaxEntry* local_max,
   int local_max_idx,
   int file_num,
   long int******* counts,
   int max_length)
{
   int local_max_len = strlen(local_max->sequence);
   char *extracted_bases = malloc(SE_MAX_KMER_LEN + 1);
   char *rc_sequence = malloc(seq_len + 1);

   // Build reverse complement
   for(int i = 0; i < seq_len; i++) {
       switch(sequence[seq_len - 1 - i]) {
           case 'A': rc_sequence[i] = 'T'; break;
           case 'T': rc_sequence[i] = 'A'; break;
           case 'G': rc_sequence[i] = 'C'; break;
           case 'C': rc_sequence[i] = 'G'; break;
           case 'n': rc_sequence[i] = 'n'; break;
           default : rc_sequence[i] = sequence[seq_len - 1 - i];
       }
   }
   rc_sequence[seq_len] = '\0';

   const char* sequences[2] = {sequence, rc_sequence};

   // printf("\nProcessing local max: %s (length %d)\n", local_max->sequence, local_max_len); fflush(stdout);

   // Find gap position and length in local max
   int gap_position = 0, gap_length = 0;
   for(int i = 0; i < local_max_len; i++) {
       if(local_max->sequence[i] == 'n') {
           if(gap_length == 0) gap_position = i;
           gap_length++;
       }
   }

   for(int seq_idx = 0; seq_idx < 2; seq_idx++) {
       const char* current_seq = sequences[seq_idx];

       for(int pos = 0; pos < seq_len - local_max_len + 1; pos++) {
           // Check for match with the local max sequence
           int match = 1;
           for(int i = 0; i < local_max_len; i++) {
               if(local_max->sequence[i] != 'n' &&
                  current_seq[pos + i] != local_max->sequence[i]) {
                   match = 0;
                   break;
               }
           }

           if(match) {
               se_seed_occ[file_num][local_max_idx]++;   /* ADDED */
               // printf("\nFound match at position %d in %s sequence\n", pos, seq_idx == 0 ? "forward" : "reverse");

               // Initialize gap iterator for this match
               SE_SingleAndTripleGapKmer gap_iter;
               gap_iter.original_kmer_length = local_max_len-gap_length;
               gap_iter.original_gap_position = gap_position;
               gap_iter.original_gap_length = gap_length;
               gap_iter.added_length = 0;
               gap_iter.max_length = max_length;
               for(int i = 0; i < 3; i++) {
                   gap_iter.gap_pos[i] = 0;
                   gap_iter.gap_len[i] = 0;
               }
               // runs iterator once to initialize and get rid of added length 0
               se_move_gaps(&gap_iter);
               
               // Try each possible gap pattern
               do {
                   int start_pos = pos - gap_iter.added_length;
                   int end_pos = pos + local_max_len + gap_iter.added_length;

                   {
                       //printf("\nTrying pattern: len=%d pos:len at %d:%d,%d:%d,%d:%d\n",gap_iter.added_length, gap_iter.gap_pos[0], gap_iter.gap_len[0], gap_iter.gap_pos[1], gap_iter.gap_len[1], gap_iter.gap_pos[2], gap_iter.gap_len[2]);
                       //printf("Match context in %ibp seq: ", seq_len);
                       // for(int i = start_pos; i < end_pos; i++) {
                       //   if(i == pos) printf("[");
                       //    if(i >= 0 && i < seq_len) printf("%c", current_seq[i]);
                       //    if(i == pos + local_max_len - 1) printf("]");
                       //}
                       // printf("\n");
                       //if (gap_iter.added_length == 2) exit(0);
                       
                       // Extract bases according to current gap pattern
                       int base_count = 0;
                       
                       int read_pos = pos - gap_iter.gap_pos[0];
                       
                       // continues if beginning of extracted kmer is outside bounds
                       if (read_pos < 0) continue;
                       // continues if end of extracted kmer is outside bounds
                       if (pos + gap_iter.original_kmer_length + gap_iter.original_gap_length + (gap_iter.added_length - gap_iter.gap_pos[2]) > seq_len) continue;
                   
                       for (int i = 0; i < gap_iter.gap_pos[0]; i++) {
                           // printf ("%c", current_seq[read_pos]);
                           extracted_bases[base_count++] = current_seq[read_pos++];
                       }
                       // printf ("-");
                   
                       read_pos += gap_iter.gap_len[0];
                       for (int i = gap_iter.gap_pos[0]; i < gap_iter.gap_pos[1]; i++) {
                           // printf ("%c", current_seq[read_pos]);
                           extracted_bases[base_count++] = current_seq[read_pos++];
                       }
                       // printf ("-");
                   
                       read_pos += gap_iter.gap_len[1];
                       for (int i = gap_iter.gap_pos[1]; i < gap_iter.gap_pos[2]; i++) {
                           // printf ("%c", current_seq[read_pos]);
                           extracted_bases[base_count++] = current_seq[read_pos++];
                       }
                       // printf ("-");
                       
                       read_pos += gap_iter.gap_len[2];
                       //if (gap_iter.gap_len[2] < 0) printf("\negative value for gap 3");
                                       for (; base_count < gap_iter.added_length; ) {
                                           //printf ("%c", current_seq[read_pos]);
                                           extracted_bases[base_count++] = current_seq[read_pos++];
                                           }
                       // printf ("\n");
                       
                       extracted_bases[base_count] = '\0';
                       /* ADDED: skip extensions containing N or other non-ACGT (were counted as A) */
                       if (strspn(extracted_bases, "ACGT") != (size_t)base_count) continue;


                       // Convert to index
                       long int seq_index = 0;
                       for(int i = 0; i < base_count; i++) {
                           seq_index = seq_index << 2;
                           switch(extracted_bases[i]) {
                               case 'A': seq_index += 0; break;
                               case 'C': seq_index += 1; break;
                               case 'G': seq_index += 2; break;
                               case 'T': seq_index += 3; break;
                           }
                       }
                       // printf("\nSequence index: %ld\n", seq_index);

                       // if (gap_iter.added_length == 1) { printf("For kmer %s extracted: %s index %ld gaps: %d,%d,%d len: %d,%d,%d base_count: %d\n", local_max->sequence, extracted_bases, seq_index, gap_iter.gap_pos[0], gap_iter.gap_pos[1], gap_iter.gap_pos[2], gap_iter.gap_len[0], gap_iter.gap_len[1], gap_iter.gap_len[2], base_count);}
                       
                       //printf("Incrementing: len=%d gaps=%d,%d,%d\n", gap_iter.added_length, gap_iter.gap_pos[0], gap_iter.gap_pos[1], gap_iter.gap_pos[2]);
                       // fflush(stdout);
                       
                       if (!counts[file_num][local_max_idx][gap_iter.added_length]
                           [gap_iter.gap_pos[0]][gap_iter.gap_pos[1]]
                           [gap_iter.gap_pos[2]]) ;   /* CHANGED: was printf("\nMemory not allocated!") to stdout (cannot happen: all patterns allocated) */
                       
                       else counts[file_num][local_max_idx][gap_iter.added_length]
                             [gap_iter.gap_pos[0]][gap_iter.gap_pos[1]]
                             [gap_iter.gap_pos[2]][seq_index]++;
                       
                       // printf("\nNext step"); fflush(stdout);
                       
                   }
               } while(se_move_gaps(&gap_iter));
           }
       }
   }

   free(extracted_bases);
   free(rc_sequence);
}



// Calculate information content (2-entropy) from array of 4 frequencies
double se_calculate_position_ic(double freqs[4]) {
   double ic = 0.0;
   for(int i = 0; i < 4; i++) {
       if(freqs[i] > 0) {
           ic -= freqs[i] * log2(freqs[i]);
       }
   }
   return 2.0 - ic;
}

double se_calculate_position_variance(const uint64_t counts[4])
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

/* CHANGED: returns the printed statistics in out[4] = IC, avg_var %, exp_var %, difference % */
short int se_print_kmer_statistics(long int *count_array, int file_number, int kmer_length, long int kmer, double *out) {
   // Original kmer count
    //return;
    
   uint64_t orig_count = count_array[kmer];
      
   // 2. Calculate IC and position-specific variance
   double total_ic = 0.0;
   double total_var = 0.0;
   int valid_positions = 0;
   int hamming_max = 1;
    long int kmer1_count = count_array[kmer];
    
   // For each position
   for(int pos = 0; pos < kmer_length; pos++) {
       // Get counts for consensus and mutations at this position
       uint64_t pos_counts[4] = {0};  // A,C,G,T counts
       
       int shift = 2 * pos;
       
       // Get counts for consensus and all mutations at this position
       uint64_t base_mask = ~(3ULL << shift);
       for(int base = 0; base < 4; base++) {
           uint64_t mut_kmer = (kmer & base_mask) | ((uint64_t)base << shift);
           pos_counts[base] = count_array[mut_kmer];
           if (pos_counts[base] > kmer1_count) hamming_max = 0;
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
       
       total_ic += se_calculate_position_ic(freqs);
       total_var += se_calculate_position_variance(pos_counts);
       valid_positions++;
   }
   
   double avg_variance = valid_positions > 0 ? total_var/(double)valid_positions : 0.0;
   double exp_variance = sqrt((double)orig_count);  // Expected Poisson variance
   if (exp_variance == 0) exp_variance = 0.001;
    
   // Print tab-separated statistics
/* CHANGED: values returned instead of printed */
    out[0] = total_ic;
    out[1] = 100 * avg_variance/orig_count;
    out[2] = 100 * exp_variance/orig_count;
    out[3] = 100 * avg_variance/orig_count - 100 * exp_variance/orig_count;
 
    return hamming_max;
}



/* ========================================================================================================
   NEW CODE
   ======================================================================================================== */

typedef struct { SE_LocalMaxTable table; long int *******counts; long *occ[2]; int max_ext; } ExtHandle;

/* seeds: '\0'-separated k-mers (ACGT, one block of 'n' allowed), with their background and signal counts */
void *tss_ext_new(const char *seeds_blob, int nseeds, const long *bg_counts, const long *sig_counts, int max_extension)
{
    if (nseeds < 1 || max_extension < 1 || max_extension > SE_MAX_ADDED_LEN) return NULL;
    GenerateMask();
    ExtHandle *h = calloc(1, sizeof *h);
    if (!h) return NULL;
    h->max_ext = max_extension;
    h->table.num_entries = nseeds;
    h->table.entries = calloc(nseeds, sizeof(SE_LocalMaxEntry));
    h->occ[0] = calloc(nseeds, sizeof(long)); h->occ[1] = calloc(nseeds, sizeof(long));
    if (!h->table.entries || !h->occ[0] || !h->occ[1]) goto fail;
    for (int i = 0; i < nseeds; i++) {
        h->table.entries[i].sequence = strdup(seeds_blob);
        h->table.entries[i].kmer_length = (int)strlen(seeds_blob);
        h->table.entries[i].background_count = (int)bg_counts[i];
        h->table.entries[i].signal_count = (int)sig_counts[i];
        seeds_blob += strlen(seeds_blob) + 1;
    }
    h->counts = se_allocate_counts(2, &h->table, max_extension);
    if (!h->counts) goto fail;
    return h;
fail:
    if (h->table.entries) for (int i = 0; i < nseeds; i++) free(h->table.entries[i].sequence);
    free(h->table.entries); free(h->occ[0]); free(h->occ[1]); free(h);
    return NULL;
}

void tss_ext_free(void *hv)
{
    ExtHandle *h = hv;
    if (!h) return;
    long int *******c = h->counts;
    if (c) {
        long int *index_array = c[0][0][0] && c[0][0][0][0] && c[0][0][0][0][0] ? c[0][0][0][0][0][0] : NULL;
        for (int f = 0; f < 2; f++) {
            for (int l = 0; l < h->table.num_entries; l++) {
                long int *****cl = c[f][l];
                if (!cl) continue;
                for (int len = 0; len <= SE_MAX_ADDED_LEN; len++) {
                    if (!cl[len]) continue;
                    int top = len == 0 ? 0 : len;
                    for (int a = 0; a <= top; a++) {
                        if (!cl[len][a]) continue;
                        for (int b = 0; b <= top; b++) {
                            if (!cl[len][a][b]) continue;
                            for (int d = 0; d <= top; d++)
                                if (cl[len][a][b][d] && cl[len][a][b][d] != index_array) free(cl[len][a][b][d]);
                            free(cl[len][a][b]);
                        }
                        free(cl[len][a]);
                    }
                    free(cl[len]);
                }
                free(cl);
            }
            free(c[f]);
        }
        free(index_array);
        free(c);
    }
    for (int i = 0; i < h->table.num_entries; i++) free(h->table.entries[i].sequence);
    free(h->table.entries); free(h->occ[0]); free(h->occ[1]); free(h);
}

/* ---- counting: threads take seeds; each seed's count arrays and occurrence counter belong to one thread ---- */
typedef struct { size_t off, len; } ERun;
typedef struct { ExtHandle *h; int file; const char *buf; ERun *runs; int nruns; atomic_int *next; } EWork;

static void *ext_worker(void *arg)
{
    EWork *w = arg;
    for (;;) {
        int l = atomic_fetch_add(w->next, 1);
        if (l >= w->h->table.num_entries) break;
        for (int j = 0; j < w->nruns; j++)
            se_find_extended_kmers(w->buf + w->runs[j].off, (int)w->runs[j].len, &w->h->table.entries[l], l, w->file,
                                   w->h->counts, w->h->max_ext);
    }
    return NULL;
}

static void ext_batch(ExtHandle *h, int file, const char *buf, ERun *runs, int nruns, EWork *ew, pthread_t *th, int nthreads)
{
    atomic_int next;
    atomic_store(&next, 0);
    for (int t = 0; t < nthreads; t++) ew[t] = (EWork){ h, file, buf, runs, nruns, &next };
    int started = start_threads(th, nthreads, ext_worker, ew, sizeof(EWork));
    if (started == 0) ext_worker(&ew[0]);
    for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
}

#define EBATCH_BYTES (64u << 20)

/* counts extensions of all seeds in one file (0 = background, 1 = signal); input, masks and skip mode as
   tss_seeds_count. cnt_out [5] = records, bases, ACGT bases used, skipped (skip mode), records not in mask. */
int tss_ext_count(void *hv, int file, const char *path, int skip_nonacgt, int nthreads, long *cnt_out,
                  const char *reg_names, int reg_n, const int64_t *reg_off, const int64_t *reg_st,
                  const int64_t *reg_en, int *reg_found, int reg_invert)
{
    ExtHandle *h = hv;
    if (!h || (file != 0 && file != 1) || nthreads < 1) return -2;
    int rc = 0;
    SeqIn in = {0}; char *hdr = NULL, *seq = NULL, *buf = NULL; size_t hcap = 0, scap = 0, slen = 0, bufcap = EBATCH_BYTES;
    ERun *runs = NULL; int nruns = 0, runcap = 1 << 16; size_t used = 0;
    EWork *ew = calloc(nthreads, sizeof(EWork)); pthread_t *th = malloc(sizeof(pthread_t) * nthreads);
    long nrec = 0, nbases = 0, nacgt = 0, nskipped = 0, nnoreg = 0;
    Regions R; int rinit = regions_init(&R, reg_names, reg_n, reg_off, reg_st, reg_en, reg_found, reg_invert);
    buf = malloc(bufcap); runs = malloc(sizeof(ERun) * runcap);
    se_seed_occ[0] = h->occ[0]; se_seed_occ[1] = h->occ[1];          /* occurrence counters of this handle */
    if (!ew || !th || !buf || !runs || rinit) { rc = -1; goto done; }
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
            while (i < hi) {                          /* ACGT runs: extensions never span a non-ACGT base */
                while (i < hi && encode_base(seq[i]) == UINT64_MAX) i++;
                size_t a = i;
                while (i < hi && encode_base(seq[i]) != UINT64_MAX) i++;
                size_t len = i - a;
                if (len == 0) continue;
                if (len > INT_MAX - 1) { rc = -6; goto done; }
                nacgt += (long)len;
                if (nruns > 0 && (used + len + 1 > bufcap || nruns == runcap)) {
                    ext_batch(h, file, buf, runs, nruns, ew, th, nthreads);
                    used = 0; nruns = 0;
                }
                if (len + 1 > bufcap) {
                    char *nb = realloc(buf, len + 1);
                    if (!nb) { rc = -1; goto done; }
                    buf = nb; bufcap = len + 1;
                }
                memcpy(buf + used, seq + a, len); buf[used + len] = '\0';
                runs[nruns++] = (ERun){ used, len };
                used += len + 1;
            }
        }
    }
    if (nruns > 0) ext_batch(h, file, buf, runs, nruns, ew, th, nthreads);
    cnt_out[0] = nrec; cnt_out[1] = nbases; cnt_out[2] = nacgt; cnt_out[3] = nskipped; cnt_out[4] = nnoreg;
done:
    seqin_close(&in);
    free(R.names); free(hdr); free(seq); free(buf); free(runs); free(th); free(ew);
    return rc;
}

/* sets the seeds' background and signal counts (used by the non-conditional High criterion and No_change rows) */
void tss_ext_set_seed_counts(void *hv, const long *bg, const long *sig)
{
    ExtHandle *h = hv;
    for (int i = 0; i < h->table.num_entries; i++) { h->table.entries[i].background_count = (int)bg[i]; h->table.entries[i].signal_count = (int)sig[i]; }
}

void tss_ext_occurrences(void *hv, long *bg_out, long *sig_out)
{
    ExtHandle *h = hv;
    for (int i = 0; i < h->table.num_entries; i++) { bg_out[i] = h->occ[0][i]; sig_out[i] = h->occ[1][i]; }
}

/* ---- output: one record per line seedextender prints ---- */
typedef struct {
    int32_t seed, added_length, hamming_max, high, localmax, no_change;
    int64_t background, signal, seed_signal;
    double ic, avg_var, exp_var, var_diff;
    char kmer[80]; char pattern[160];
} ExtRec;

static void se_capture(char *dst, size_t cap, char **mbuf, size_t *msz, size_t start)
{
    fflush(se_out);
    size_t n = *msz > start ? *msz - start : 0;
    if (n >= cap) n = cap - 1;
    memcpy(dst, *mbuf + start, n); dst[n] = '\0';
}

/* As seedextender's output loop: for every seed, every counted extension with signal count > print_cutoff;
   High = count criterion (conditional mode: also incremental excess vs the seed); Localmax only if High.
   A seed with no High extension by one base gets a No_change record (seed itself, Localmax). */
int tss_ext_collect(void *hv, long print_cutoff, double length_diff_cutoff, int robust, int conditional,
                    double z, double prior, void **out, size_t *nout)
{
    ExtHandle *h = hv;
    *out = NULL; *nout = 0;
    char *mbuf = NULL; size_t msz = 0;
    se_out = open_memstream(&mbuf, &msz);
    size_t n = 0, cap = 4096;
    ExtRec *recs = malloc(sizeof(ExtRec) * cap);
    if (!se_out || !recs) { if (se_out) fclose(se_out); free(mbuf); free(recs); return -1; }
    se_cond_mode = conditional == 2 ? 2 : (conditional ? 1 : 0); se_cond_z = z;   /* CHANGED: 2 = shard mode */ se_cond_prior = prior;
    se_seed_occ[0] = h->occ[0]; se_seed_occ[1] = h->occ[1];
    long int *******counts = h->counts;
    short int background_subtraction = 0, scale_factor = 1;          /* as seedextender main() */

    if (se_cond_mode == 2 && se_shard_null == 1 && se_shard_f[0] == .25 && se_shard_f[1] == .25
        && se_shard_f[2] == .25 && se_shard_f[3] == .25) {   /* ADDED: flank composition from the data itself */
        double acc[4] = {0, 0, 0, 0};
        for (int l = 0; l < h->table.num_entries; l++) {
            SE_SingleAndTripleGapKmer gi;
            se_Set_original_gap_info_and_init(h->table.entries[l].sequence, &gi, h->max_ext, l);
            double lam = se_shard_lambda;
            do {
                if (gi.added_length != 1) continue;
                long int *tab = counts[1][l][1][gi.gap_pos[0]][gi.gap_pos[1]][gi.gap_pos[2]];
                long int *tbg = counts[0][l][1][gi.gap_pos[0]][gi.gap_pos[1]][gi.gap_pos[2]];
                for (int b = 0; b < 4; b++) {
                    double e = (double)tab[b] - lam * (double)tbg[b];
                    if (e > 0) acc[b] += e;
                }
            } while (se_move_gaps(&gi));
        }
        double s = acc[0] + acc[1] + acc[2] + acc[3];
        if (s > 0) for (int i = 0; i < 4; i++) se_shard_f[i] = acc[i] / s;
        fprintf(se_out, "shard flank composition A %.3f C %.3f G %.3f T %.3f\n",
                se_shard_f[0], se_shard_f[1], se_shard_f[2], se_shard_f[3]);
    }

    for (int l = 0; l < h->table.num_entries; l++) {
        SE_MergedKmer merged_kmer;
        SE_SingleAndTripleGapKmer gap_iter;
        se_Set_original_gap_info_and_init(h->table.entries[l].sequence, &gap_iter, h->max_ext, l);
        if (se_shard_gapmt) se_count_gap_configs(&gap_iter);   /* ADDED: gap configurations for this seed */
        qsort(counts[0][0][0][0][0][0] + 2, counts[0][0][0][0][0][0][1] - 1, sizeof(long int), se_compare_longs);
        short int by1_extended_kmer_has_higher_counts = 0;
        long S = h->occ[1][l], B = h->occ[0][l];
        se_cond_scale = B > 0 ? (double)S / (double)B : 1.0;
        se_shard_E0 = S - se_shard_lambda * B;                         /* ADDED: shard mode seed excess */
        se_pcache.filled = 0;                                          /* ADDED: parent cache is per seed */
        do {
            long int total_number_of_kmers = 1 << (2 * gap_iter.added_length);
            for (long int kmer = 0; kmer < total_number_of_kmers; kmer++) {
                long int background_count = counts[0][l][gap_iter.added_length][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]][gap_iter.gap_pos[2]][kmer];
                long int signal_count = counts[1][l][gap_iter.added_length][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]][gap_iter.gap_pos[2]][kmer];
                if (signal_count > print_cutoff) {
                    if (n == cap) {
                        ExtRec *nr = realloc(recs, sizeof(ExtRec) * cap * 2);
                        if (!nr) { free(recs); fclose(se_out); free(mbuf); return -1; }
                        recs = nr; cap *= 2;
                    }
                    ExtRec *r = &recs[n++];
                    memset(r, 0, sizeof *r);
                    gap_iter.triplegap_kmer_value = kmer;
                    fflush(se_out); size_t st = msz;
                    se_Merge_kmers(&gap_iter, &merged_kmer, 1);
                    se_capture(r->kmer, sizeof r->kmer, &mbuf, &msz, st);
                    fflush(se_out); st = msz;
                    se_Triplegap_kmerprint(&gap_iter);
                    se_capture(r->pattern, sizeof r->pattern, &mbuf, &msz, st);
                    r->seed = l; r->added_length = gap_iter.added_length;
                    r->background = background_count; r->signal = signal_count;
                    r->seed_signal = h->table.entries[l].signal_count;
                    double stv[4];
                    r->hamming_max = se_print_kmer_statistics(counts[1][l][gap_iter.added_length][gap_iter.gap_pos[0]][gap_iter.gap_pos[1]][gap_iter.gap_pos[2]],
                                                              1, gap_iter.added_length, gap_iter.triplegap_kmer_value, stv) ? 1 : 0;
                    r->ic = stv[0]; r->avg_var = stv[1]; r->exp_var = stv[2]; r->var_diff = stv[3];
                    short int higher_than_original = signal_count > (h->table.entries[l].signal_count * pow(length_diff_cutoff, gap_iter.added_length));
                    if (se_cond_mode)
                        higher_than_original = signal_count > S * pow(length_diff_cutoff, gap_iter.added_length)
                                               && se_cond_supported(signal_count, background_count, S, B, gap_iter.added_length);
                    if (se_cond_mode == 2) {   /* ADDED: beats the seed beyond noise: score > z x sd (Poisson, raw counts) */
                        double zz = se_cond_z;
                        if (se_shard_mt) zz = sqrt(zz * zz + 2.0 * log(4.0) * gap_iter.added_length);
                        /* ADDED: pay for the gap configurations searched as well as the base assignments */
                        if (se_shard_gapmt && se_gap_mult[gap_iter.added_length] > 1)
                            zz = sqrt(zz * zz + 2.0 * log((double)se_gap_mult[gap_iter.added_length]));
                        higher_than_original = se_shard_score(counts, &gap_iter) >
                            zz * sqrt(signal_count + se_shard_lambda * se_shard_lambda * background_count + 1.0)
                            && se_shard_columns_informative(counts, &gap_iter);
                    }
                    if (higher_than_original) {
                        r->high = 1;
                        if (gap_iter.added_length == 1) by1_extended_kmer_has_higher_counts = 1;
                    }
                    SE_SingleAndTripleGapKmer temp = gap_iter;
                    if (higher_than_original && se_Mergedkmer_Localmax(counts, &temp, &merged_kmer, background_subtraction,
                                                                       scale_factor, robust, length_diff_cutoff)) r->localmax = 1;
                }
            }
        } while (se_move_gaps(&gap_iter));
        if (by1_extended_kmer_has_higher_counts == 0) {
            if (n == cap) {
                ExtRec *nr = realloc(recs, sizeof(ExtRec) * cap * 2);
                if (!nr) { free(recs); fclose(se_out); free(mbuf); return -1; }
                recs = nr; cap *= 2;
            }
            ExtRec *r = &recs[n++];
            memset(r, 0, sizeof *r);
            r->seed = l; r->no_change = 1; r->hamming_max = 1; r->high = 1; r->localmax = 1;
            r->background = h->table.entries[l].background_count; r->signal = h->table.entries[l].signal_count;
            r->seed_signal = h->table.entries[l].signal_count;
            r->ic = r->avg_var = r->exp_var = r->var_diff = NAN;
            snprintf(r->kmer, sizeof r->kmer, "%s", h->table.entries[l].sequence);
            snprintf(r->pattern, sizeof r->pattern, "No_change");
        }
    }
    fclose(se_out); se_out = NULL; free(mbuf);
    se_cond_mode = 0;
    *out = recs; *nout = n;
    return 0;
}
