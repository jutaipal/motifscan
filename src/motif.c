//
// motif.c — PWM generation from IUPAC seeds (localmax-motif motif mode) and motif similarity (motifsimilarity)
// for the tss_motif library; included by tss_lib.c.
//
// Copied functions are marked. Behaviour of localmax-motif that is reproduced only in legacy mode
// (motif_legacy = 1, for tests against the program):
//   - strands: after reverse_complement_bitstream() the "forward" scan reads the reverse complement and the
//     scratch copy of the forward strand is overwritten by the first match's Multinomial_add_..., so for reads
//     with a match on the first-scanned strand that strand is counted twice and the other strand not at all;
//   - k-mer counts for lambda: forward strand counted twice (no effect on lambda, a ratio);
//   - background correction always applied (-noback was ignored), lambda override ignored.
// Default: both strands scanned independently, k-mers counted on both strands, options honoured.
//

#define FLANK_WIDTH 5
#define MM_TILE 30000           /* match positions and counts are short int in the copied code */
#define MM_TILE_EXT 50          /* >= seed width + 2 * FLANK_WIDTH (seed width <= 29) */

/* ----- copied unchanged from localmax-motif.c lines 92-133 (count_pwm structure and functions) ----- */
/* COUNT PWM */
struct count_pwm {char *name; short int width; long int max_counts; double **incidence; double enrichment;};
short int count_pwm_clear (struct count_pwm *i, char *name, short int width, double initial_value)
{
short int maximum_width = MAX_WIDTH_OF_PWM;
short int counter;
short int counter2;
strcpy ((*i).name, name);
(*i).enrichment = 0;
(*i).width = width;
(*i).max_counts = initial_value;
for (counter = 0; counter < 5; counter++)
{
for (counter2 = 0; counter2 < maximum_width; counter2++) (*i).incidence[counter][counter2] = initial_value;
}
return(0);
}
short int count_pwm_init (struct count_pwm *i, char *name, short int width, double initial_value)
{
short int maximum_width = MAX_WIDTH_OF_PWM;
short int counter;
short int counter2;
(*i).name = malloc(1000);
strcpy ((*i).name, name);
(*i).width = width;
(*i).max_counts = initial_value;
(*i).incidence = malloc(sizeof(double *) * 5 + 5);
for (counter = 0; counter < 5; counter++)
{
(*i).incidence[counter] = malloc(sizeof(double) * maximum_width + 5);
for (counter2 = 0; counter2 < maximum_width; counter2++) (*i).incidence[counter][counter2] = initial_value;
}
return(0);
}
short int count_pwm_free (struct count_pwm *i)
{
    short int counter;
    free((*i).name);
    for (counter = 0; counter < 5; counter++) free((*i).incidence[counter]);
    free((*i).incidence);
    return(0);
}

/* ----- copied from localmax-motif.c lines 182-227 (Iupac_to_pwm); one line CHANGED (free) ----- */
/* SUBROUTINE THAT GENERATES PWM FROM IUPAC */
short int Iupac_to_pwm(struct normalized_pwm *n, char *searchstring)
{
short int counter;
short int pwm_position;
short int current_match_position;
short int nucleotide_value;
(*n).width =  strlen(searchstring);

char **canbe;
canbe = malloc(sizeof(char *) * 4 + 5);
for (counter = 0; counter < 4; counter++) canbe[counter] = malloc(200);
strcpy (canbe[0], "100010101001111");
strcpy (canbe[1], "010001100110111");
strcpy (canbe[2], "001010010111011");
strcpy (canbe[3], "000101011011101");

char *conversion_string;
conversion_string = malloc(sizeof(char)*3 + 5);
conversion_string[0] = '\0';
conversion_string[1] = '\0';

char *nucleotide_iupac = "ACGTRYMKWSBDHVN";
short int iupac_length = 15;
    
/* BUILDS PWM */
for(pwm_position = 0; pwm_position < (*n).width; pwm_position++)
{
// substitutes to allow lower case n
    if (searchstring[pwm_position] == 'n') searchstring[pwm_position] = 'N';
    
//printf("\n");
for(current_match_position = 0; (current_match_position < iupac_length) & (searchstring[pwm_position] != nucleotide_iupac[current_match_position]); current_match_position++)
;
    //if(current_match_position == iupac_length) {strcat(seed_story, "\n** SEED ERROR: defective IUPAC"); printf("%s", seed_story); fflush(stdout); exit(1);}
for (nucleotide_value = 0; nucleotide_value < 4; nucleotide_value++)
{
conversion_string[0] = canbe[nucleotide_value][current_match_position];
(*n).fraction[nucleotide_value][pwm_position] = atof(conversion_string) - 1;
}
}

for (counter = 0; counter < 4; counter++) free(canbe[counter]);
free(canbe);   /* CHANGED: was not freed (37 bytes leaked per seed) */
free(conversion_string);
return(0);
}

/* ----- copied unchanged from localmax-motif.c lines 355-460 (Multinomial_add_to_pwm_from_bitstream) ----- */
short int Multinomial_add_to_pwm_from_bitstream(struct count_pwm *p, struct normalized_pwm *qp,
                                              short int match_position, double score, double cut_off,
                                              uint64_t *bitstream, uint64_t *temp_bitstream, size_t sequence_length,
                                              struct normalized_pwm *background_pwm, double weight,     /* CHANGED: weight */
                                              int last_base) {   /* CHANGED: 1 = also the read's first base (see loop) */
    
    //printf("\nDebugging add_to_pwm: seq_length=%zu, match_position=%d, pwm width=%d\n", sequence_length, match_position, (*p).width);
    
    short int pwm_position;
    short int seed_position;
    short int background_position;
    short int query_position = 0;
    short int in_seed;
    uint64_t main_reg = 0;
    uint64_t source_reg = 0;
    const int shift_amount = 2;
    uint64_t nucleotide;
    size_t last_source_block_moved = 0;
    size_t current_block = 0;

    __atomic_add_fetch(&((*p).max_counts), 1, __ATOMIC_SEQ_CST);
    //(*p).max_counts++;
    
    size_t bitstream_length = (sequence_length * 2 + 63) / 64;
    for(int i = 0; i < bitstream_length; i++) temp_bitstream[i] = bitstream[i]; // copies bitstream
    uint64_t *current_bitstream = temp_bitstream;
    
    // Load initial blocks
    if (bitstream_length > 0) {
        main_reg = *current_bitstream++;
        bitstream_length--;
    }
    if (bitstream_length > 0) {
        source_reg = *current_bitstream++;
        bitstream_length--;
    }

    size_t total_blocks = (sequence_length + 31) / 32;  // How many blocks we should have
    size_t total_number_of_blocks_left_to_move_to_source = total_blocks - 2;
    size_t remaining_bits_in_main = 64;
    
    signed short int shifted_match_position = sequence_length - match_position - (*qp).width - 1;
    short int offset = 0;
    if (sequence_length - match_position <= FLANK_WIDTH + (*qp).width) offset = (*qp).width + FLANK_WIDTH - (sequence_length - match_position);
    
    pwm_position = 2 * FLANK_WIDTH + (*qp).width - offset;
    //printf("\nOffset: %i", offset);
    
    /* CHANGED: localmax-motif stops at sequence_length > 1, so the first base of the oriented read is never added
       (a site starting there loses that column); last_base = 1 (non-legacy) includes it, 0 = as the program */
    for (; shifted_match_position + (*qp).width + FLANK_WIDTH >= 0 && sequence_length > (last_base ? 0u : 1u); shifted_match_position--, sequence_length--)
    {

        // shift collect bases from -10 until +10 bp flanking the seed match
        if (shifted_match_position < FLANK_WIDTH)
        {
            nucleotide = main_reg & 0x3;
            seed_position = pwm_position - FLANK_WIDTH;
            if (seed_position > 0 && seed_position <= (*qp).width) in_seed = 1;
            else {in_seed = 0; seed_position = 0;} // to prevent segfault
            
            // EXCLUDES CONSENSUS IF THERE IS MISMATCH
            if (in_seed == 1 && score <= cut_off + 1 && (*qp).fraction[nucleotide][seed_position-1] == 0)
            {
                // printf("\nExcluding nucleotide %c from PWM position %i, shifted match %i, seed position %i", "ACGT"[nucleotide], pwm_position, shifted_match_position, seed_position);
                // (*p).incidence[nucleotide][pwm_position]++;
                pwm_position--;
            }
            else
            {
                // printf("\nAdding nucleotide %c to PWM position %i, shifted match %i", "ACGT"[nucleotide], pwm_position, shifted_match_position);

                #ifdef __clang__
                __atomic_add_fetch(&((*p).incidence[nucleotide][pwm_position]), weight, __ATOMIC_SEQ_CST);   /* CHANGED: was 1.0 */
                #else
                (*p).incidence[nucleotide][pwm_position] += weight; // NOT SAFE FOR MULTITHREADING IF ADDED  (CHANGED: was 1.0)
                #endif

                pwm_position--;
            }
            }
        
            // Shift bits
            uint64_t new_bits = (source_reg & 0x3) << (64 - shift_amount);
            main_reg = (main_reg >> shift_amount) | new_bits;
            source_reg >>= shift_amount;
            remaining_bits_in_main -= 2;

            // Handle last block transition
            if (last_source_block_moved == 0 && remaining_bits_in_main == 0 &&
                total_number_of_blocks_left_to_move_to_source == 0) {
                remaining_bits_in_main = (sequence_length % 32) * 2;
                last_source_block_moved = 1;
            }
            
            // Load next block if needed
            if (last_source_block_moved == 0 && remaining_bits_in_main == 0 &&
                total_number_of_blocks_left_to_move_to_source > 0) {
                source_reg = *current_bitstream++;
                total_number_of_blocks_left_to_move_to_source--;
                remaining_bits_in_main = 64;
                current_block++;
            }

        
        }
    
    return(0);
}
/* ========================================================================================================
   NEW CODE: data handle, counting, lambda, output
   ======================================================================================================== */
typedef struct { size_t woff, len, own_lo, own_hi, coff; } MTile;   /* own: match starts (forward coordinates);
                                                                       coff: forward bases (0-3) in codes[] */
typedef struct {
    MTile *tiles[2]; int ntiles[2]; uint64_t *fw[2], *rv[2]; size_t maxlen;
    uint64_t *kc[2]; int kl; long reads[2]; int legacy;
    uint8_t *codes[2]; size_t ccap[2], cused[2];
    double dr[4][4];        /* dinucleotide correction P(x) P(y) / P(xy), background, both strands */
    double gp[4][4];        /* dinucleotide probabilities of the correction model (background or user table) */
    float *tcnt[2];         /* per tile: dinucleotide counts of the tile core, both strands [ntiles][16] */
    double *tdr[2];         /* per tile: local factors [ntiles][16] (tss_motif_set_dinuc) */
    double tile_L[2], tile_L2[2];   /* sum(L_t) and sum(L_t^2) of tile core lengths for sequence-level variance */
} MotifData;

static void mm_free(MotifData *d)
{
    if (!d) return;
    for (int f = 0; f < 2; f++) { free(d->tiles[f]); free(d->fw[f]); free(d->rv[f]); free(d->kc[f]); free(d->codes[f]);
                                  free(d->tcnt[f]); free(d->tdr[f]); }
    free(d);
}
void tss_motif_data_free(void *h) { mm_free(h); }

/* factors P(x) P(y) / P(xy) from dinucleotide probabilities p[16] (1 where P(xy) = 0) */
static void mm_factors(const double *p, double *out)
{
    double px[4] = {0};
    for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++) px[x] += p[x * 4 + y];
    for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++)
        out[x * 4 + y] = p[x * 4 + y] > 0 ? px[x] * px[y] / p[x * 4 + y] : 1.0;
}

/* ADDED: correction model. table[16] = dinucleotide counts or frequencies (first base * 4 + second; NULL = the
   background sequences, both strands). Local factors per tile: P_local(xy) = (n_xy + prior * P(xy)) / (N + prior),
   n = dinucleotides of the tile core (the region or read; long sequences: 30 kb tiles), both strands. */
void tss_motif_set_dinuc(void *h, const double *table, double prior)
{
    MotifData *d = h;
    double p[16] = {0}, tot = 0;
    if (table) for (int i = 0; i < 16; i++) { p[i] = table[i] > 0 ? table[i] : 0; tot += p[i]; }
    else
        for (int ti = 0; ti < d->ntiles[0]; ti++)
            for (int i = 0; i < 16; i++) { p[i] += d->tcnt[0][(size_t)ti * 16 + i]; tot += d->tcnt[0][(size_t)ti * 16 + i]; }
    for (int i = 0; i < 16; i++) p[i] = tot > 0 ? p[i] / tot : 1.0 / 16;
    double f[16];
    mm_factors(p, f);
    for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++) { d->dr[x][y] = f[x * 4 + y]; d->gp[x][y] = p[x * 4 + y]; }
    if (prior < 0) prior = 0;
    for (int fi = 0; fi < 2; fi++)
        for (int ti = 0; ti < d->ntiles[fi]; ti++) {
            const float *c = d->tcnt[fi] + (size_t)ti * 16;
            double n = 0, q[16];
            for (int i = 0; i < 16; i++) n += c[i];
            for (int i = 0; i < 16; i++) q[i] = (n + prior) > 0 ? (c[i] + prior * p[i]) / (n + prior) : p[i];
            mm_factors(q, d->tdr[fi] + (size_t)ti * 16);
        }
}

/* adds one sequence (ACGT only) to file f: tiles (fwd + reverse complement bitstreams) and k-mer counts */
static int mm_add_sequence(MotifData *d, int f, const char *s, size_t len, size_t *tcap, size_t *wcap, size_t *wused,
                           uint64_t **tmp, size_t *tmpw)
{
    /* k-mer counts for lambda (as the consumer: only sequences at least k long) */
    size_t need = (2 * len + 63) / 64 + 2;
    if (need > *tmpw) {
        uint64_t *nt = realloc(*tmp, sizeof(uint64_t) * need * 2);
        if (!nt) return -1;
        *tmp = nt; *tmpw = need;
    }
    if (len >= (size_t)d->kl) {
        size_t bl;
        char *c = malloc(len + 1);
        if (!c) return -1;
        memcpy(c, s, len); c[len] = '\0';
        memset(*tmp, 0, sizeof(uint64_t) * need * 2);
        encode_dna_sequence(c, *tmp, &bl);
        count_kmers(d->kc[f], *tmp, len, d->kl, 0, 0);
        if (d->legacy) count_kmers(d->kc[f], *tmp, len, d->kl, 0, 0);      /* forward counted twice */
        else {
            reverse_complement_bitstream(*tmp, *tmp + need, len);
            count_kmers(d->kc[f], *tmp, len, d->kl, 0, 0);
        }
        free(c);
    }
    /* tiles */
    for (size_t lo = 0; lo < len || (len == 0 && lo == 0); lo += MM_TILE) {
        if (len == 0) break;
        size_t hi = lo + MM_TILE < len ? lo + MM_TILE : len;
        size_t a = lo > MM_TILE_EXT ? lo - MM_TILE_EXT : 0, b = hi + MM_TILE_EXT < len ? hi + MM_TILE_EXT : len;
        size_t tl = b - a, words = (2 * tl + 63) / 64 + 2;
        if ((size_t)d->ntiles[f] == *tcap) {
            size_t nc = *tcap ? *tcap * 2 : 1024;
            MTile *nt = realloc(d->tiles[f], sizeof(MTile) * nc);
            if (!nt) return -1;
            d->tiles[f] = nt; *tcap = nc;
        }
        while (*wused + words > *wcap) {
            size_t nc = *wcap ? *wcap * 2 : (1u << 20);
            uint64_t *nf = realloc(d->fw[f], sizeof(uint64_t) * nc), *nr = nf ? realloc(d->rv[f], sizeof(uint64_t) * nc) : NULL;
            if (nf) d->fw[f] = nf;
            if (!nf || !nr) return -1;
            d->rv[f] = nr; *wcap = nc;
        }
        while (d->cused[f] + tl > d->ccap[f]) {                    /* forward bases for the dinucleotide weights */
            size_t nc = d->ccap[f] ? d->ccap[f] * 2 : (1u << 20);
            uint8_t *nb = realloc(d->codes[f], nc);
            if (!nb) return -1;
            d->codes[f] = nb; d->ccap[f] = nc;
        }
        for (size_t i = 0; i < tl; i++) d->codes[f][d->cused[f] + i] = (uint8_t)encode_base(s[a + i]);
        char *c = malloc(tl + 1);
        if (!c) return -1;
        memcpy(c, s + a, tl); c[tl] = '\0';
        uint64_t *fw = d->fw[f] + *wused, *rv = d->rv[f] + *wused;
        memset(fw, 0, sizeof(uint64_t) * words); memset(rv, 0, sizeof(uint64_t) * words);
        size_t bl;
        encode_dna_sequence(c, fw, &bl);
        memcpy(rv, fw, sizeof(uint64_t) * words);
        reverse_complement_bitstream(rv, *tmp, tl);      /* as the consumer: reverse complement of the bitstream */
        free(c);
        d->tiles[f][d->ntiles[f]++] = (MTile){ *wused, tl, lo - a, hi - a, d->cused[f] };
        d->cused[f] += tl;
        *wused += words;
        if (tl > d->maxlen) d->maxlen = tl;
    }
    return 0;
}

/* loads background (file 0) and signal (file 1). skip_nonacgt: sequences (or mask intervals) with any
   non-ACGT base are not used (localmax-motif); otherwise ACGT runs are used. cnt_out [4] = sequences used
   background, signal; records not in mask background, signal. */
void *tss_motif_data_new(const char *bg_path, const char *sig_path, int kmer_length, int skip_nonacgt, int legacy,
                         long *cnt_out, int *err,
                         const char *bn, int bnn, const int64_t *boff, const int64_t *bst, const int64_t *ben, int *bfound, int binv,
                         const char *sn, int snn, const int64_t *soff, const int64_t *sst, const int64_t *sen, int *sfound, int sinv)
{
    *err = 0;
    if (kmer_length < 1 || kmer_length > 13) { *err = -2; return NULL; }
    GenerateMask();
    MotifData *d = calloc(1, sizeof *d);
    if (!d) { *err = -1; return NULL; }
    d->kl = kmer_length; d->legacy = legacy;
    uint64_t *tmp = NULL; size_t tmpw = 0;
    char *hdr = NULL, *seq = NULL; size_t hcap = 0, scap = 0, slen = 0;
    for (int f = 0; f < 2; f++) {
        const char *path = f == 0 ? bg_path : sig_path;
        Regions R;
        int ri = f == 0 ? regions_init(&R, bn, bnn, boff, bst, ben, bfound, binv) : regions_init(&R, sn, snn, soff, sst, sen, sfound, sinv);
        d->kc[f] = calloc(((size_t)1 << (2 * kmer_length)) + 1, sizeof(uint64_t));
        SeqIn in = {0};
        if (ri || !d->kc[f]) { free(R.names); *err = -1; break; }
        if (seqin_open(&in, path)) { free(R.names); *err = -10; break; }
        size_t tcap = 0, wcap = 0, wused = 0; long noreg = 0;
        while (!*err && seqin_next(&in, &hdr, &hcap, &seq, &scap, &slen)) {
            int ci = regions_lookup(&R, hdr);
            if (ci == -1) noreg++;
            for (int64_t rj = 0; rj < regions_count(&R, ci) && !*err; rj++) {
                size_t lo, hi;
                regions_range(&R, ci, rj, slen, &lo, &hi);
                if (skip_nonacgt) {
                    size_t j = lo; while (j < hi && encode_base(seq[j]) != UINT64_MAX) j++;
                    if (j < hi || hi == lo) continue;
                    d->reads[f]++;
                    if (mm_add_sequence(d, f, seq + lo, hi - lo, &tcap, &wcap, &wused, &tmp, &tmpw)) *err = -1;
                    continue;
                }
                int used = 0;
                size_t i = lo;
                while (i < hi && !*err) {
                    while (i < hi && encode_base(seq[i]) == UINT64_MAX) i++;
                    size_t a = i;
                    while (i < hi && encode_base(seq[i]) != UINT64_MAX) i++;
                    if (i > a) { used = 1; if (mm_add_sequence(d, f, seq + a, i - a, &tcap, &wcap, &wused, &tmp, &tmpw)) *err = -1; }
                }
                d->reads[f] += used;
            }
        }
        seqin_close(&in); free(R.names);
        cnt_out[f] = d->reads[f]; cnt_out[2 + f] = noreg;
        if (*err) break;
    }
    free(tmp); free(hdr); free(seq);
    if (*err) { mm_free(d); return NULL; }
    /* ADDED: dinucleotide counts per tile core (both strands; cores do not overlap) for both files; the
       background (file 0) total is the default correction model (tss_motif_set_dinuc) */
    for (int f = 0; f < 2; f++) {
        d->tcnt[f] = calloc((size_t)(d->ntiles[f] ? d->ntiles[f] : 1) * 16, sizeof(float));
        d->tdr[f] = calloc((size_t)(d->ntiles[f] ? d->ntiles[f] : 1) * 16, sizeof(double));
        if (!d->tcnt[f] || !d->tdr[f]) { *err = -1; mm_free(d); return NULL; }
        for (int ti = 0; ti < d->ntiles[f]; ti++) {
            MTile *T = &d->tiles[f][ti];
            double dl = (double)(T->own_hi - T->own_lo);
            d->tile_L[f] += dl;
            d->tile_L2[f] += dl * dl;
            const uint8_t *cc = d->codes[f] + T->coff;
            float *c = d->tcnt[f] + (size_t)ti * 16;
            for (size_t j = T->own_lo; j < T->own_hi && j + 1 < T->len; j++) {
                c[cc[j] * 4 + cc[j + 1]] += 1; c[(3 - cc[j + 1]) * 4 + (3 - cc[j])] += 1;
            }
        }
    }
    tss_motif_set_dinuc(d, NULL, 200.0);
    return d;
}

/* lambda and size factor of the background correction, as in PWM_generator_consumer */
static void mm_lambda(MotifData *d, double lambda_in, double *lambda_out, double *sizefactor_out)
{
    size_t kmer_count_size = (1ULL << (2 * d->kl));
    uint64_t total_bg = 0, total_sig = 0;
    for (size_t i = 0; i < kmer_count_size; i++) { total_bg += d->kc[0][i]; total_sig += d->kc[1][i]; }
    double lambda = 1.0, sizefactor = 1.0;
    if (total_bg > 0 && total_sig > 0) {
        uint64_t *bg_sorted = malloc(kmer_count_size * sizeof(uint64_t)), *sig_sorted = malloc(kmer_count_size * sizeof(uint64_t));
        if (bg_sorted && sig_sorted) {
            for (size_t i = 0; i < kmer_count_size; i++) { bg_sorted[i] = d->kc[0][i]; sig_sorted[i] = d->kc[1][i]; }
            qsort(bg_sorted, kmer_count_size, sizeof(uint64_t), lm_compare_counts);
            qsort(sig_sorted, kmer_count_size, sizeof(uint64_t), lm_compare_counts);
            size_t quartile_size = kmer_count_size / 4, middle_start = quartile_size, middle_end = 3 * quartile_size;
            uint64_t bg_middle_sum = 0, sig_middle_sum = 0;
            for (size_t i = middle_start; i < middle_end; i++) { bg_middle_sum += bg_sorted[i]; sig_middle_sum += sig_sorted[i]; }
            if (lambda_in > 0 && !d->legacy) lambda = lambda_in;            /* the program's override was ignored */
            else if (bg_middle_sum > 0 && total_bg > 0 && total_sig > 0) {
                double bg_fraction = (double)bg_middle_sum / total_bg, sig_fraction = (double)sig_middle_sum / total_sig;
                if (bg_fraction > 0) lambda = sig_fraction / bg_fraction;
            }
            if (lambda <= 0.0 || lambda > 10.0) lambda = 1.0;
            sizefactor = (double)total_bg / total_sig;
        }
        free(bg_sorted); free(sig_sorted);
    }
    *lambda_out = lambda; *sizefactor_out = sizefactor;
}

typedef struct {
    MotifData *d; const char *const *seeds; int nseeds; int multinomial; atomic_int *next;
    double *out; int *width; long *matched; double *matched_var; int err; int dinuc;
} MWork;

#define MM_OUTW 40     /* MAX_WIDTH_OF_PWM: output columns per seed */

static void *mm_worker(void *arg)
{
    MWork *w = arg;
    MotifData *d = w->d;
    struct match m;
    m.position = malloc(sizeof(short int) * (d->maxlen + 16));
    m.score = malloc(sizeof(double) * (d->maxlen + 16));
    uint64_t *scratch = malloc(sizeof(uint64_t) * ((2 * d->maxlen + 63) / 64 + 4));
    if (!m.position || !m.score || !scratch) { w->err = 1; goto out; }
    for (;;) {
        int si = atomic_fetch_add(w->next, 1);
        if (si >= w->nseeds) break;
        char seed[64];
        snprintf(seed, sizeof seed, "%s", w->seeds[si]);
        struct normalized_pwm qp;
        normalized_pwm_init(&qp, (char *)"pwm_for_multinomial", 20, 0);
        Iupac_to_pwm(&qp, seed);
        struct lookahead *la = NULL;                               /* early exit: same matches, faster */
        if (use_lookahead && (la = malloc(sizeof *la))) make_lookahead(&qp, la);
        double cutoff = 0 - (double)w->multinomial - 0.0001;
        struct count_pwm cp[2];
        for (int i = 0; i < 2; i++) count_pwm_init(&cp[i], qp.name, qp.width + 2 * FLANK_WIDTH + 1, 0.0);
        for (int f = 0; f < 2; f++) {
            long matched = 0;
            double sum_x2 = 0.0, sum_xl = 0.0;
            struct count_pwm *outp = &cp[f];
            for (int t = 0; t < d->ntiles[f]; t++) {
                MTile *T = &d->tiles[f][t];
                uint64_t *A = d->fw[f] + T->woff, *R = d->rv[f] + T->woff;
                long thits = 0;
                if (d->legacy) {               /* reproduce the program: see header */
                    short int n1 = Findpwmmatch_from_bitstream(&qp, cutoff, R, T->len, &m, la);
                    if (n1) {
                        thits += m.position[0];
                        for (int i = 1; i <= m.position[0]; i++)
                            Multinomial_add_to_pwm_from_bitstream(outp, &qp, m.position[i], m.score[i], cutoff, R, scratch, T->len, NULL, 1.0, 0);
                    }
                    uint64_t *second = n1 ? R : A;
                    if (Findpwmmatch_from_bitstream(&qp, cutoff, second, T->len, &m, la)) {
                        thits += m.position[0];
                        for (int i = 1; i <= m.position[0]; i++)
                            Multinomial_add_to_pwm_from_bitstream(outp, &qp, m.position[i], m.score[i], cutoff, second, scratch, T->len, NULL, 1.0, 0);
                    }
                } else {
                    for (int s = 0; s < 2; s++) {
                        uint64_t *bs = s ? R : A;
                        short int n = Findpwmmatch_from_bitstream(&qp, cutoff, bs, T->len, &m, la);
                        for (int i = 1; i <= n; i++) {
                            size_t p = (size_t)m.position[i];
                            size_t start = s ? T->len - p - qp.width : p;   /* forward-strand start */
                            if (start < T->own_lo || start >= T->own_hi) continue;
                            thits++;
                            double wt = 1.0;               /* dinucleotide correction: site + 5 flanking bases */
                            if (w->dinuc) {                /* 1: site + flanks, 2: site, 3: site, local model */
                                const uint8_t *cc = d->codes[f] + T->coff;
                                size_t fl = w->dinuc == 1 ? FLANK_WIDTH : 0;
                                size_t s0 = start >= fl ? start - fl : 0;
                                size_t s1 = start + qp.width + fl; if (s1 > T->len) s1 = T->len;
                                const double *lf = d->tdr[f] + (size_t)t * 16;
                                if (w->dinuc == 3) for (size_t j = s0; j + 1 < s1; j++) wt *= lf[cc[j] * 4 + cc[j + 1]];
                                else for (size_t j = s0; j + 1 < s1; j++) wt *= d->dr[cc[j]][cc[j + 1]];
                            }
                            Multinomial_add_to_pwm_from_bitstream(outp, &qp, m.position[i], m.score[i], cutoff, bs, scratch, T->len, NULL, wt, 1);
                        }
                    }
                }
                matched += thits;
                if (thits > 0) {
                    double dx = (double)thits;
                    double dl = (double)(T->own_hi - T->own_lo);
                    sum_x2 += dx * dx;
                    sum_xl += dx * dl;
                }
            }
            w->matched[2 * si + f] = matched;
            if (w->matched_var) {
                /* ADDED: sequence-level variance sum_t (X_t - r * L_t)^2 floored at Poisson S.
                   Equals S under independent Poisson hits; inflates automatically for overdispersed
                   repeats/clustered hits and within-sequence strand correlation (palindromes). */
                double var = (double)matched;
                if (d->tile_L[f] > 0.0) {
                    double r = (double)matched / d->tile_L[f];
                    double vseq = sum_x2 - 2.0 * r * sum_xl + r * r * d->tile_L2[f];
                    if (vseq > var) var = vseq;
                }
                w->matched_var[2 * si + f] = var;
            }
        }
        int W = cp[1].width;
        w->width[si] = W;
        for (int b = 0; b < 4; b++)
            for (int c = 0; c < MM_OUTW; c++) {
                w->out[((size_t)si * 2 + 1) * 4 * MM_OUTW + b * MM_OUTW + c] = c < W ? cp[1].incidence[b][c] : 0;
                w->out[((size_t)si * 2 + 0) * 4 * MM_OUTW + b * MM_OUTW + c] = c < W ? cp[0].incidence[b][c] : 0;
            }
        free(la);
        count_pwm_free(&cp[0]); count_pwm_free(&cp[1]);
        free(qp.name); free(qp.seed); free(qp.information_content); free(qp.position_score); free(qp.original_position);
        free(qp.total_counts_for_column); for (int i = 0; i < 5; i++) free(qp.fraction[i]); free(qp.fraction);
    }
out:
    free(m.position); free(m.score); free(scratch);
    return NULL;
}

/* PWM counts for seeds (IUPAC, n = N). out [nseeds][2 files][4][40]: raw counts (0 = background, 1 = signal);
   width[nseeds] = seed width + 11 (column 0 unused, as printed by the program from column 1).
   lambda_sf [2] = lambda, size factor (corrected signal = signal * size factor - lambda * background). */
int tss_motif_counts_var(void *h, const char *seeds_blob, int nseeds, int multinomial, double lambda_in, int nthreads,
                         double *out, int *width, long *matched, double *matched_var, double *lambda_sf, int dinuc)
{
    MotifData *d = h;
    if (!d || nseeds < 1 || multinomial < 0 || nthreads < 1) return -2;
    const char **seeds = malloc(sizeof(char *) * nseeds);
    MWork *mw = calloc(nthreads, sizeof(MWork)); pthread_t *th = malloc(sizeof(pthread_t) * nthreads);
    if (!seeds || !mw || !th) { free(seeds); free(mw); free(th); return -1; }
    for (int i = 0; i < nseeds; i++) { seeds[i] = seeds_blob; seeds_blob += strlen(seeds_blob) + 1; }
    atomic_int next; atomic_store(&next, 0);
    for (int t = 0; t < nthreads; t++) mw[t] = (MWork){ d, seeds, nseeds, multinomial, &next, out, width, matched,
                                                         matched_var, 0, d->legacy ? 0 : dinuc };
    int started = start_threads(th, nthreads, mm_worker, mw, sizeof(MWork));
    if (started == 0) mm_worker(&mw[0]);
    for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
    int rc = 0;
    for (int t = 0; t < nthreads; t++) if (mw[t].err) rc = -1;
    mm_lambda(d, lambda_in, &lambda_sf[0], &lambda_sf[1]);
    free(seeds); free(mw); free(th);
    return rc;
}

int tss_motif_counts(void *h, const char *seeds_blob, int nseeds, int multinomial, double lambda_in, int nthreads,
                     double *out, int *width, long *matched, double *lambda_sf, int dinuc)
{
    return tss_motif_counts_var(h, seeds_blob, nseeds, multinomial, lambda_in, nthreads,
                                out, width, matched, NULL, lambda_sf, dinuc);
}

void tss_motif_reads(void *h, long *out) { MotifData *d = h; out[0] = d->reads[0]; out[1] = d->reads[1]; }

void tss_motif_dinuc_table(void *h, double *out) { MotifData *d = h; for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++) out[x * 4 + y] = d->dr[x][y]; }

/* ========================================================================================================
   ADDED: adjacent dinucleotide counts for ADMs, as spacek40 (Multinomial_add_to_dinucleotide_matrix with
   multinomial 2): sites within 2 mismatches of the seed; the dinucleotide at seed positions j, j+1 of a site is
   counted only if the site has no mismatch outside the pair (outside = 0, default; outside = k: sites within 2 + k
   mismatches with at most k outside the pair). (spacek tests score > -2.0001 + c, c = pair
   positions matching a non-N seed column: the same for seeds without N; for a pair next to an N column it
   would also count sites with one mismatch elsewhere.)
   one_per_read = 1: as spacek, only reads (tiles) with exactly one such site on both strands, a site found on
   both strands (palindrome) counted once (forward; spacek alternates strands); 0: every site on both strands
   (as the PWM counts). Pairs run over the site and FLANK_WIDTH bases each side (flank bases never mismatch):
   out [nseeds][2 files][MM_OUTW - 1][16] counts (0 = background, 1 = signal), pair p = positions p - 5, p - 4
   relative to the seed start (p = 0 .. width + 8); width[nseeds] = seed width; matched[nseeds * 2] = sites used.
   ======================================================================================================== */
typedef struct {
    MotifData *d; const char *const *seeds; int nseeds; int one; atomic_int *next;
    double *out; int *width; long *matched; int err; int outside;
} AWork;

static void *adm_worker(void *arg)
{
    AWork *w = arg;
    MotifData *d = w->d;
    struct match m;
    m.position = malloc(sizeof(short int) * (d->maxlen + 16));
    m.score = malloc(sizeof(double) * (d->maxlen + 16));
    size_t *st = malloc(sizeof(size_t) * 2 * (d->maxlen + 16));
    double *sc = malloc(sizeof(double) * 2 * (d->maxlen + 16));
    int *sd = malloc(sizeof(int) * 2 * (d->maxlen + 16));
    if (!m.position || !m.score || !st || !sc || !sd) { w->err = 1; goto out; }
    for (;;) {
        int si = atomic_fetch_add(w->next, 1);
        if (si >= w->nseeds) break;
        char seed[64];
        snprintf(seed, sizeof seed, "%s", w->seeds[si]);
        struct normalized_pwm qp;
        normalized_pwm_init(&qp, (char *)"pwm_for_adm", 20, 0);
        Iupac_to_pwm(&qp, seed);
        int W = qp.width;
        w->width[si] = W;
        struct lookahead *la = NULL;
        if (use_lookahead && (la = malloc(sizeof *la))) make_lookahead(&qp, la);
        const double cutoff = 0 - 2.0 - w->outside - 0.0001;   /* 2 in the pair + outside elsewhere */
        for (int f = 0; f < 2; f++) {
            double *o = w->out + ((size_t)si * 2 + f) * (MM_OUTW - 1) * 16;
            for (int k = 0; k < (MM_OUTW - 1) * 16; k++) o[k] = 0;
            long used = 0;
            for (int t = 0; t < d->ntiles[f]; t++) {
                MTile *T = &d->tiles[f][t];
                uint64_t *A = d->fw[f] + T->woff, *R = d->rv[f] + T->woff;
                const uint8_t *cc = d->codes[f] + T->coff;
                int ns = 0;
                for (int s = 0; s < 2; s++) {
                    short int n = Findpwmmatch_from_bitstream(&qp, cutoff, s ? R : A, T->len, &m, la);
                    for (int i = 1; i <= n; i++) {
                        size_t p = (size_t)m.position[i];
                        size_t start = s ? T->len - p - W : p;
                        if (start < T->own_lo || start >= T->own_hi) continue;
                        if (w->one && s) {                 /* palindrome: same site on both strands -> once */
                            int dup = 0;
                            for (int k = 0; k < ns; k++) if (sd[k] == 0 && st[k] == start) { dup = 1; break; }
                            if (dup) continue;
                        }
                        st[ns] = start; sc[ns] = m.score[i]; sd[ns] = s; ns++;
                    }
                }
                if (w->one && ns != 1) continue;
                for (int k = 0; k < ns; k++) {
                    int b[64];                             /* site with FLANK_WIDTH bases each side, -1 = off tile */
                    for (int j = -FLANK_WIDTH; j < W + FLANK_WIDTH; j++) {
                        long q = sd[k] ? (long)st[k] + W - 1 - j : (long)st[k] + j;
                        b[j + FLANK_WIDTH] = (q < 0 || q >= (long)T->len) ? -1 : (sd[k] ? 3 - cc[q] : cc[q]);
                    }
                    used++;
                    for (int j = -FLANK_WIDTH; j + 1 < W + FLANK_WIDTH; j++) {
                        int x = b[j + FLANK_WIDTH], y = b[j + 1 + FLANK_WIDTH];
                        if (x < 0 || y < 0) continue;
                        int in = (j >= 0 && j < W && qp.fraction[x][j] != 0) + (j + 1 >= 0 && j + 1 < W && qp.fraction[y][j + 1] != 0);
                        if (-sc[k] - in < w->outside + 0.5)            /* <= outside mismatches elsewhere */
                            o[(j + FLANK_WIDTH) * 16 + x * 4 + y] += 1;
                    }
                }
            }
            w->matched[2 * si + f] = used;
        }
        free(la);
        free(qp.name); free(qp.seed); free(qp.information_content); free(qp.position_score); free(qp.original_position);
        free(qp.total_counts_for_column); for (int i = 0; i < 5; i++) free(qp.fraction[i]); free(qp.fraction);
    }
out:
    free(m.position); free(m.score); free(st); free(sc); free(sd);
    return NULL;
}

int tss_motif_adm_counts(void *h, const char *seeds_blob, int nseeds, int one_per_read, int nthreads,
                         double *out, int *width, long *matched, int outside)
{
    MotifData *d = h;
    if (!d || nseeds < 1 || nthreads < 1 || outside < 0 || outside > 2) return -2;
    const char **seeds = malloc(sizeof(char *) * nseeds);
    AWork *aw = calloc(nthreads, sizeof(AWork)); pthread_t *th = malloc(sizeof(pthread_t) * nthreads);
    if (!seeds || !aw || !th) { free(seeds); free(aw); free(th); return -1; }
    for (int i = 0; i < nseeds; i++) {
        seeds[i] = seeds_blob; seeds_blob += strlen(seeds_blob) + 1;
        if (strlen(seeds[i]) > 20) { free(seeds); free(aw); free(th); return -2; }
    }
    atomic_int next; atomic_store(&next, 0);
    for (int t = 0; t < nthreads; t++) aw[t] = (AWork){ d, seeds, nseeds, one_per_read, &next, out, width, matched, 0, outside };
    int started = start_threads(th, nthreads, adm_worker, aw, sizeof(AWork));
    if (started == 0) adm_worker(&aw[0]);
    for (int t = 0; t < started; t++) pthread_join(th[t], NULL);
    int rc = 0;
    for (int t = 0; t < nthreads; t++) if (aw[t].err) rc = -1;
    free(seeds); free(aw); free(th);
    return rc;
}

/* ADDED: lambda and size factor of the loaded data (as tss_motif_counts reports them) */
void tss_motif_lambda(void *h, double lambda_in, double *out) { mm_lambda(h, lambda_in, &out[0], &out[1]); }
