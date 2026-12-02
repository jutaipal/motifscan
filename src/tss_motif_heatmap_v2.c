//
// tss_motif_heatmap.c
//
// Maps TF motif matches (bestmotif inlined HT-/CAP-SELEX PWM database) on FASTA reads,
// aligns hit positions to the TSS given in the read header (..._pos_N), and writes
// position x motif matrices (raw hits, potential matches, and normalized versions)
// for heatmap plotting / hierarchical clustering.
//
// Sources (copied unchanged, marked below):
//   localmax-motif.c  https://github.com/jutaipal/localmax-motif  (bitstream encoding, PWM scanning)
//   bestmotif.c       https://github.com/jutaipal/bestmotif       (PWM loading/normalization/log-ratio, motif database)
//
// Third-party motif data: 20 profiles in INLINED_MOTIFS (names starting "MA") are from
// JASPAR (https://jaspar.elixir.no/), CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/).
// Original references are listed above the INLINED_MOTIFS table.
//
// Compile: gcc -O3 -march=native -pthread -o tss_motif_heatmap tss_motif_heatmap.c -lm
// (-ffast-math intentionally NOT used: it can reorder the score summation and change
//  hits that lie exactly at the cutoff.)

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <pthread.h>
#include <inttypes.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <ctype.h>
#include <unistd.h>
#include <sys/types.h>
#include <stdatomic.h>

#define MAX(x, y) ((x) > (y) ? (x) : (y))

/* constants as in localmax-motif.c */
#define MAX_SEQ_LEN 500
#define MAX_WIDTH_OF_PWM 40

/* GLOBAL VARIABLES (from localmax-motif.c) */
uint64_t mask_ULL[42][42];   /* PRIMARY mask_ULL FOR EACH SEPARATE NUCLEOTIDE */
uint64_t lowmask_ULL[42];    /* LOW MASK FOR EACH KMER */
uint64_t highmask_ULL[42];   /* HIGH MASK FOR EACH KMER */
short int Nlength = 32;              /* LENGTH OF MASK */

/* GLOBALS (from bestmotif.c) */
double pseudocount = 0.0001;
short int max_width_of_pwm = MAX_WIDTH_OF_PWM; /* bestmotif uses 256; here bounded by localmax normalized_pwm_init allocation */

/* ===== copied unchanged from localmax-motif.c lines 77-90 ===== */
struct match {short int *position; double *score;};
short int match_init (struct match *i, short int width)
{
short int maximum_width = MAX_SEQ_LEN*2+10;
short int counter;
(*i).position = malloc(sizeof(short int) * maximum_width + 5);
(*i).score = malloc(sizeof(double) * maximum_width + 5);
for (counter = 0; counter < maximum_width; counter++)
{
(*i).position[counter] = 0;
(*i).score[counter] = 0;
}
return(0);
}

/* ===== copied unchanged from localmax-motif.c lines 136-169 ===== */
struct normalized_pwm {char *name; char *seed; short int width; long int max_counts; double *information_content; short int *original_position; double *position_score; long int *total_counts_for_column; double **fraction; double enrichment; short int negative_values_allowed;};
short int normalized_pwm_init (struct normalized_pwm *i, char *name, short int width, double initial_value)
{
short int maximum_width = MAX_WIDTH_OF_PWM;
short int counter;
short int counter2;
(*i).enrichment = 0;
(*i).negative_values_allowed = 0;
(*i).name = malloc(100);
strcpy ((*i).name, name);
(*i).seed = malloc(1000);
strcpy ((*i).seed, "UNKNOWN");
(*i).width = width;
(*i).max_counts = initial_value;
(*i).fraction = malloc(sizeof(double *) * 5 + 5);
(*i).information_content = malloc(sizeof(double) * maximum_width + 5);
(*i).position_score = malloc(sizeof(double) * maximum_width + 5);
(*i).original_position = malloc(sizeof(short int) * maximum_width + 5);
(*i).total_counts_for_column = malloc(sizeof(long int) * maximum_width + 5);

for (counter = 0; counter < 5; counter++)
{
(*i).fraction[counter] = malloc(sizeof(double) * maximum_width + 5);
for (counter2 = 0; counter2 < maximum_width; counter2++) (*i).fraction[counter][counter2] = initial_value;
}
for (counter2 = 0; counter2 < maximum_width; counter2++)
{
(*i).information_content[counter2] = 0;
(*i).position_score[counter2] = 0;
(*i).original_position[counter2] = counter2;
(*i).total_counts_for_column[counter2] = 0;
}
return(0);
}

/* ADDED (not in localmax-motif.c): lookahead for early exit. The PWM is cut into blocks of up to 4
   adjacent columns; tab[b][i] = score of block b for the 4^n bases encoded in bits i (one table lookup
   replaces n column additions). Blocks are visited in order of selectivity; suffix[k] = sum of the maxima
   of the blocks not yet visited. A position is skipped only when even the best remaining bases cannot
   reach the cutoff (with LOOKAHEAD_EPS margin for floating-point rounding); every position that is not
   skipped is scored by the original loop in the original column order, so reported scores and the
   >= cut_off decision are unchanged. */
#define LOOKAHEAD_EPS 1e-9
#define LA_MAXB ((MAX_WIDTH_OF_PWM + 3) / 4)
struct lookahead {
    short int nblocks;
    short int shift[LA_MAXB];        /* bit offset of block (visit order) in main_reg */
    uint64_t imask[LA_MAXB];         /* 4^n - 1 */
    double suffix[LA_MAXB + 1];
    double tab[LA_MAXB][256];
};

/* ===== copied from localmax-motif.c lines 274-353; ONLY CHANGE: optional lookahead argument `la`
   (NULL = original behaviour) and the marked early-exit block ===== */
short int Findpwmmatch_from_bitstream(struct normalized_pwm *p, double cut_off,
                                    uint64_t *bitstream, size_t sequence_length,
                                    struct match *match, const struct lookahead *la) {
   
    //PrintNormalizedMotif(p);
    //printf("\nCutoff: %f", cut_off);
    //printf("\nSequence length: %li", sequence_length);
    //printf("\nSeed motif width: %hi", (*p).width);
    
    uint64_t main_reg = 0;
    uint64_t source_reg = 0;
    const int shift_amount = 2;
    short int number_of_matches = 0;
    short int nucleotide;
    size_t current_position = 0;
    double score;
    signed short int pwm_position;
    size_t last_source_block_moved = 0;
    size_t current_block = 0;
    
    size_t bitstream_length = (sequence_length * 2 + 63) / 64;
    uint64_t *current_bitstream = bitstream;

    // Load initial blocks
    if (bitstream_length > 0) {
        main_reg = *current_bitstream++;
        bitstream_length--;
    }
    if (bitstream_length > 0) {
        source_reg = *current_bitstream++;
        bitstream_length--;
    }

    size_t total_blocks = (sequence_length + 31) / 32;
    size_t total_number_of_blocks_left_to_move_to_source = total_blocks - 2;
    size_t remaining_bits_in_main = 64;
    
    // Process all possible positions
    while (current_position + (*p).width <= sequence_length) {
        /* ADDED: early exit (see struct lookahead) */
        short int skip = 0;
        if (la) {
            double bound = 0;
            for (short int k = 0; k < la->nblocks; k++) {
                bound += la->tab[k][(main_reg >> la->shift[k]) & la->imask[k]];
                if (bound + la->suffix[k+1] < cut_off - LOOKAHEAD_EPS) { skip = 1; break; }
            }
        }
        if (!skip) {   /* ADDED condition; block below is the original scoring code */
        // Calculate score for current position
        for (score = 0, pwm_position = (*p).width-1; pwm_position >= 0; pwm_position--) {
            nucleotide = (main_reg & mask_ULL[1][pwm_position]) >> (2 * pwm_position);
            score += (*p).fraction[nucleotide][(*p).width-1-pwm_position];
        }
        //printf("\nScore %f at position: %lu", score, sequence_length - current_position - (*p).width);
        // Record match if score exceeds cutoff
        if (score >= cut_off - LOOKAHEAD_EPS) {   /* CHANGED: >= with rounding margin (a site scoring exactly the cutoff,
                                                     e.g. the consensus at frac=1, can sum 1 ulp below it) */
            number_of_matches++;
            (*match).score[number_of_matches] = score;
            (*match).position[number_of_matches] = sequence_length - current_position - (*p).width;
            //printf("\nMatch!! Score %f at position: %hi",score, (*match).position[number_of_matches]);
        }
        }   /* ADDED: end of if (!skip) */

        // Shift bits
        uint64_t new_bits = (source_reg & 0x3) << (64 - shift_amount);
        main_reg = (main_reg >> shift_amount) | new_bits;
        source_reg >>= shift_amount;
        remaining_bits_in_main -= 2;
        current_position++;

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
    
    (*match).position[0] = number_of_matches;
    return number_of_matches;
}

/* ===== copied unchanged from localmax-motif.c lines 1422-1443 ===== */

/* SUBROUTINE THAT GENERATES 128 bit BITMASKS FOR NUCLEOTIDES, KMER STRINGS AND DELETIONS */
void GenerateMask ()
{
    short int counter;
    short int start_position;
    short int position;
    short int current_kmer_length;
    /* PRIMARY mask_ULL FOR EACH SEPARATE NUCLEOTIDE */
    for (mask_ULL[1][0] = 3ULL, counter = 0; counter < Nlength; counter++) mask_ULL[1][counter+1] = mask_ULL[1][counter] << 2;
    /* GENERATES mask_ULLS FOR EXTRACTION OF EACH KMER STRING */
    for(current_kmer_length = 2; current_kmer_length <= Nlength; current_kmer_length++)
    {
        for (start_position = 0; start_position < Nlength-current_kmer_length; start_position++)
        {
            for (mask_ULL[current_kmer_length][start_position]=mask_ULL[1][start_position], position = start_position+1; position < current_kmer_length+start_position; position++) {mask_ULL[current_kmer_length][start_position] += mask_ULL[1][position];}
        }
    }
    /* GENERATES HIGH AND LOW mask_ULLS FOR DELETIONS */
    for (lowmask_ULL[0] = mask_ULL[1][0], position = 1; position < Nlength-2; position++) lowmask_ULL[position] = lowmask_ULL[position-1]+mask_ULL[1][position];
    for (highmask_ULL[Nlength-2] = mask_ULL[1][Nlength-2], position = Nlength-3; position > 0; position--) highmask_ULL[position] = highmask_ULL[position+1]+mask_ULL[1][position];
}

/* ===== copied unchanged from localmax-motif.c lines 1446-1455 ===== */
// Function to encode a DNA character to 2-bit representation.
uint64_t encode_base(char base) {
    switch (base) {
        case 'A': return 0x0ULL; // 00
        case 'C': return 0x1ULL; // 01
        case 'G': return 0x2ULL; // 10
        case 'T': return 0x3ULL; // 11
        default: {/*printf("\nError in DNA sequence");*/return UINT64_MAX;} // Return max if invalid character
    }
}

/* ===== copied unchanged from localmax-motif.c lines 1495-1552 ===== */
short int encode_dna_sequence(const char *dna_sequence, uint64_t *bitstream, size_t *bitstream_length) {
    size_t dna_length = strlen(dna_sequence);
    *bitstream_length = (2 * dna_length + 63) / 64;
    memset(bitstream, 0, (*bitstream_length) * sizeof(uint64_t));
    
    // printf("DEBUG: Encoding sequence of length %zu\n", dna_length);
    
    // Initial encoding
    size_t block;
    for (size_t i = 0; i < dna_length; i++) {
        uint64_t encoded_base = encode_base(dna_sequence[i]);
        if (encoded_base == UINT64_MAX) return (0); // DEFECTIVE SEQUENCE
        block = (*bitstream_length) - 1 - i * 2 / 64;
        size_t offset = 62 - (i * 2 % 64);
        bitstream[block] |= (encoded_base << offset);
    }
    bitstream[(*bitstream_length)] = 0;  // add 0 block after so that shifting last block will not bring in garbage seq

    // printf("\nAfter initial encoding:\n");
    // for (size_t i = 0; i < *bitstream_length; i++) {
        // print_bitstream_as_dna(bitstream, i, dna_length);
    // }

    // Handle short sequences
    if (dna_length <= 32) {
        bitstream[0] = bitstream[0] >> (64 - 2 * dna_length);
        // printf("\nAfter short sequence adjustment:\n");
        // print_bitstream_as_dna(bitstream, 0, dna_length);
    }
    
    // Handle longer sequences
    if (dna_length > 32 && dna_length % 32 != 0) {
        size_t left_shift = (dna_length * 2) % 64;
        size_t right_shift = 64 - left_shift;
        
        /*printf("\nBefore shifting blocks:\n");
        for (size_t i = 0; i < *bitstream_length; i++) {
            print_bitstream_as_dna(bitstream, i, dna_length);
            }*/
        
        uint64_t low_bits;
        //Shift blocks maintaining proper bit transitions
        for (size_t block = 0; block < (*bitstream_length); block++) {
            // Get high bits from next block that need to be brought into this block
            uint64_t high_bits = bitstream[block + 1] << left_shift;
            low_bits = (bitstream[block] >> right_shift);
            // Shift current block right and OR in the high bits from next block
            bitstream[block] = low_bits | high_bits;
        }
        
        /*printf("\nAfter shifting blocks:\n");
        for (size_t i = 0; i < *bitstream_length; i++) {
            print_bitstream_as_dna(bitstream, i, dna_length);
        }*/
        
    }
    return(1);
}

/* ===== copied unchanged from bestmotif.c lines 47-55 ===== */

typedef struct {
    const char *name;
    short int width;
    const double matrix[4][128];
} InlinedMotif;

extern const InlinedMotif INLINED_MOTIFS[];
extern const int INLINED_MOTIFS_COUNT;

/* ===== copied unchanged from bestmotif.c lines 176-199 ===== */
/* SUBROUTINE THAT RENORMALIZES NORMALIZED PWM (ROWS IN EACH COLUMN ADD TO 1) */
short int Normalize_pwm (struct normalized_pwm *n)
{
    short int counter;
    short int position;
    double total_nucleotides = 0;
    double normalized_value = 0;
    for (position = 0; position < (*n).width; position++)
    {
        for (counter = 0, total_nucleotides = 0; counter < 4; counter++)
        {
            if ((*n).fraction[counter][position] > 0) total_nucleotides += (*n).fraction[counter][position];
            else if ((*n).negative_values_allowed == 1) total_nucleotides += -(*n).fraction[counter][position];
        }

        for (counter = 0; counter < 4; counter++)
        {
            normalized_value = ((double) (*n).fraction[counter][position]) / total_nucleotides;
            if ((normalized_value < 0) && ((*n).negative_values_allowed == 0)) normalized_value = 0;
            (*n).fraction[counter][position] = normalized_value;
        }
    }
    return (0);
}

/* ===== copied unchanged from bestmotif.c lines 237-251 ===== */

/* Load inlined motif counts into normalized_pwm (mutable working copy) */
static void Load_inlined_pwm(struct normalized_pwm *p, const InlinedMotif *m)
{
    if (m->width > max_width_of_pwm) {
        fprintf(stderr, "Motif %s width %d exceeds max_width_of_pwm=%d (increase it)\n",
                m->name, (int)m->width, (int)max_width_of_pwm);
        exit(2);
    }
    strcpy(p->name, m->name);
    p->width = m->width;
    for (short int b = 0; b < 4; b++)
        for (short int pos = 0; pos < m->width; pos++)
            p->fraction[b][pos] = m->matrix[b][pos];
}

/* ===== copied unchanged from bestmotif.c lines 415-429 ===== */

/* SUBROUTINE THAT CONVERTS A PWM TO A LOG RATIO PWM (DEFINES SPECIFICITY OF EACH NUCLEOTIDE AT EACH POSITION) */
short int Log_ratio_pwm (struct normalized_pwm *p)
{
    short int line = 0;
    short int pwm_position = 0;
    for (pwm_position = 0; pwm_position < (*p).width; pwm_position++)
    {
        for(line = 0; line <= 3; line++)
        {
            (*p).fraction[line][pwm_position] = log10(((*p).fraction[line][pwm_position] + pseudocount) / (pseudocount + 1 - (*p).fraction[line][pwm_position]));
        }
    }
    return(0);
}


/* ========================================================================= */
/* NEW CODE: TSS-aligned motif position matrices                             */
/* ========================================================================= */

#define MAX_READ_LEN (MAX_SEQ_LEN*2)      /* match_init arrays hold MAX_SEQ_LEN*2+10 entries */
#define REL_OFF MAX_READ_LEN              /* index offset for TSS-relative coordinate rel0 */
#define REL_N (2*MAX_READ_LEN+2)          /* rel0 in [-(MAX_READ_LEN-1), MAX_READ_LEN-1] */
#define CHUNK_READS 100000
#define BS_WORDS ((2*MAX_READ_LEN+63)/64 + 1)  /* +1: encode_dna_sequence writes one extra zero word */

/* rel0 = centre_index - tss_index (0 = TSS base). Printed label: rel0>=0 -> rel0+1, else rel0 (no 0). */
static int rel_label(int rel0) { return rel0 >= 0 ? rel0 + 1 : rel0; }

typedef struct {
    const char *name;
    int width;
    int centre_offset;          /* (width-1)/2 : centre base, left one if width is even */
    struct normalized_pwm fwd;  /* log-ratio PWM, + strand */
    struct normalized_pwm rc;   /* reverse complement of fwd, scored on the same bitstream = - strand */
    double minscore, maxscore, cutoff;
    struct lookahead la_fwd, la_rc;   /* ADDED: early-exit tables for fwd / rc */
} Motif;

/* ADDED: early exit on (default) / off (-nolookahead); results are identical either way */
int use_lookahead = 1;

/* ADDED: builds the lookahead for a log-ratio PWM. Blocks = columns [4j, 4j+4) (last block may be
   shorter). Column c is stored at bits 2*(width-1-c) of main_reg (as in Findpwmmatch_from_bitstream).
   Visit order: largest (max - mean) block score first, i.e. where a random sequence loses most. */
static void make_lookahead(const struct normalized_pwm *p, struct lookahead *la)
{
    short int w = p->width, nb = (w + 3) / 4, order[LA_MAXB];
    double gain[LA_MAXB], bmax[LA_MAXB], tab[LA_MAXB][256];
    for (short int j = 0; j < nb; j++) {
        short int c0 = 4 * j, n = (short int)(w - c0 < 4 ? w - c0 : 4);
        int nidx = 1 << (2 * n);
        double mx = -INFINITY, sum = 0;
        for (int i = 0; i < nidx; i++) {
            double v = 0;
            for (short int c = c0; c < c0 + n; c++) v += p->fraction[(i >> (2 * (c0 + n - 1 - c))) & 3][c];
            tab[j][i] = v; sum += v; if (v > mx) mx = v;
        }
        bmax[j] = mx; gain[j] = mx - sum / nidx; order[j] = j;
    }
    for (short int i = 1; i < nb; i++) {                /* insertion sort by gain, stable */
        short int b = order[i], k = i;
        while (k > 0 && gain[order[k-1]] < gain[b]) { order[k] = order[k-1]; k--; }
        order[k] = b;
    }
    la->nblocks = nb;
    for (short int k = 0; k < nb; k++) {
        short int j = order[k], c0 = 4 * j, n = (short int)(w - c0 < 4 ? w - c0 : 4);
        la->shift[k] = (short int)(2 * (w - c0 - n));
        la->imask[k] = (1ULL << (2 * n)) - 1;
        memcpy(la->tab[k], tab[j], sizeof(double) * (1 << (2 * n)));
    }
    la->suffix[nb] = 0;
    for (short int k = nb - 1; k >= 0; k--) la->suffix[k] = la->suffix[k+1] + bmax[order[k]];
}

typedef struct { int len; int tss0; uint32_t rid; } ReadInfo;

/* ---- per-read hit dump record (binary, 12 bytes, naturally aligned) ----
   rid = global 0-based index among kept reads (see PREFIX_reads.tsv)
   ms  = selected-motif index * 2 + strand (0 = +, 1 = -); motif index = row order of PREFIX_motifs.tsv
   pos = TSS-relative label of the motif centre (same convention as the matrices: no 0)
   score = log-ratio (log10) score of the match
   numpy: np.dtype([('rid','<u4'),('ms','<u2'),('pos','<i2'),('score','<f4')]) */
typedef struct { uint32_t rid; uint16_t ms; int16_t pos; float score; } HitRec;
#define HITBUF 65536

/* ---------------- FASTA reader (multi-line sequences) ---------------- */
typedef struct { FILE *f; char *line; size_t lcap; int pending; } Fasta;

static void ensure_cap(char **buf, size_t *cap, size_t need)
{
    if (need <= *cap) return;
    size_t nc = *cap ? *cap : 256;
    while (nc < need) nc *= 2;
    char *nb = realloc(*buf, nc);
    if (!nb) { fprintf(stderr, "Out of memory\n"); exit(2); }
    *buf = nb; *cap = nc;
}

/* returns 1 if a record was read, 0 at EOF. Sequence is uppercased, whitespace removed. */
static int seq_softmask = 0;   /* ADDED: 1 = lowercase (soft-masked) bases read as N */
static int fasta_next(Fasta *fa, char **hdr, size_t *hcap, char **seq, size_t *scap, size_t *slen)
{
    ssize_t n;
    if (!fa->pending) {
        while ((n = getline(&fa->line, &fa->lcap, fa->f)) != -1)
            if (fa->line[0] == '>') { fa->pending = 1; break; }
        if (!fa->pending) return 0;
    }
    size_t hl = strlen(fa->line);
    while (hl > 0 && (fa->line[hl-1] == '\n' || fa->line[hl-1] == '\r' || fa->line[hl-1] == ' ' || fa->line[hl-1] == '\t')) fa->line[--hl] = '\0';
    ensure_cap(hdr, hcap, hl + 1);
    strcpy(*hdr, fa->line + 1);
    fa->pending = 0;
    *slen = 0;
    ensure_cap(seq, scap, 1);
    while ((n = getline(&fa->line, &fa->lcap, fa->f)) != -1) {
        if (fa->line[0] == '>') { fa->pending = 1; break; }
        ensure_cap(seq, scap, *slen + (size_t)n + 1);
        for (ssize_t i = 0; i < n; i++) {
            unsigned char c = (unsigned char)fa->line[i];
            if (isspace(c)) continue;
            (*seq)[(*slen)++] = (char)(seq_softmask && islower(c) ? 'N' : toupper(c));   /* CHANGED: soft mask */
        }
    }
    (*seq)[*slen] = '\0';
    return 1;
}

/* parses N from the LAST "pos_N" in header; N must be followed by end of header. returns 0 on failure */
static int parse_pos(const char *hdr, long *pos)
{
    const char *p = NULL, *q = hdr;
    while ((q = strstr(q, "pos_")) != NULL) { p = q; q++; }
    if (!p || !isdigit((unsigned char)p[4])) return 0;
    char *end;
    long v = strtol(p + 4, &end, 10);
    while (*end == ' ' || *end == '\t') end++;
    if (*end != '\0') return 0;
    *pos = v;
    return 1;
}

/* ---------------- scanning threads ---------------- */
typedef struct {
    int tid, nthreads;
    Motif *motifs; int nm;
    uint64_t *bits; ReadInfo *ri; int nreads;
    uint64_t *hits;              /* [nm][2][REL_N] */
    atomic_int *next_motif;      /* dynamic work queue over motifs (load balance) */
    FILE *dump;                  /* per-thread hit dump file, NULL if not dumping */
    HitRec *dbuf; int dn;        /* per-thread dump buffer */
} Work;

static void dump_flush(Work *w)
{
    if (w->dn) { fwrite(w->dbuf, sizeof(HitRec), (size_t)w->dn, w->dump); w->dn = 0; }
}

static void *scan_worker(void *arg)
{
    Work *w = (Work *)arg;
    struct match m;
    match_init(&m, 0);
    /* work is taken one motif at a time from a shared atomic counter: each motif (and so each
       row of hits[]) is owned by exactly one thread, as with the former static stripe, but slow
       motifs no longer hold up a whole stripe */
    for (;;) {
        int mi = atomic_fetch_add(w->next_motif, 1);
        if (mi >= w->nm) break;
        Motif *M = &w->motifs[mi];
        uint64_t *hf = w->hits + ((size_t)mi * 2 + 0) * REL_N;
        uint64_t *hr = w->hits + ((size_t)mi * 2 + 1) * REL_N;
        for (int r = 0; r < w->nreads; r++) {
            int L = w->ri[r].len, t0 = w->ri[r].tss0;
            if (L < M->width) continue;
            uint64_t *bs = w->bits + (size_t)r * BS_WORDS;
            for (int s = 0; s < 2; s++) {
                short int n = Findpwmmatch_from_bitstream(s ? &M->rc : &M->fwd, M->cutoff, bs, (size_t)L, &m,
                                                          use_lookahead ? (s ? &M->la_rc : &M->la_fwd) : NULL);
                uint64_t *h = s ? hr : hf;
                for (int i = 1; i <= n; i++) {
                    int rel0 = m.position[i] + M->centre_offset - t0;
                    h[rel0 + REL_OFF]++;
                    if (w->dump) {
                        if (w->dn == HITBUF) dump_flush(w);
                        w->dbuf[w->dn++] = (HitRec){ w->ri[r].rid, (uint16_t)(mi * 2 + s),
                                                     (int16_t)rel_label(rel0), (float)m.score[i] };
                    }
                }
            }
        }
    }
    if (w->dump) dump_flush(w);
    free(m.position); free(m.score);
    return NULL;
}

/* ---------------- chunk reader (producer) ---------------- */
typedef struct {
    Fasta fa; int posbase; long force_pos;
    int64_t **potdiff;           /* [width] -> difference array, NULL if width unused */
    FILE *reads_out;             /* PREFIX_reads.tsv when dumping hits, else NULL */
    char *hdr, *seq; size_t hcap, scap;
    long n_total, n_kept, n_nopos, n_badbase, n_long, n_tss, n_empty;
    int eof;
} Reader;

/* fills one chunk; same per-read logic and counters as before, now callable so that reading the
   next chunk can overlap with scanning the current one */
static int fill_chunk(Reader *R, uint64_t *bits, ReadInfo *ri)
{
    int nreads = 0; size_t slen = 0;
    while (nreads < CHUNK_READS) {
        if (!fasta_next(&R->fa, &R->hdr, &R->hcap, &R->seq, &R->scap, &slen)) { R->eof = 1; break; }
        R->n_total++;
        long pos;
        if (slen == 0) { R->n_empty++; continue; }
        if (R->force_pos >= 0) pos = R->force_pos;
        else if (!parse_pos(R->hdr, &pos)) { R->n_nopos++; continue; }
        if (slen > MAX_READ_LEN) { R->n_long++; continue; }
        long t0 = pos - R->posbase;
        if (t0 < 0 || t0 >= (long)slen) { R->n_tss++; continue; }
        size_t bl;
        uint64_t *bs = bits + (size_t)nreads * BS_WORDS;
        if (encode_dna_sequence(R->seq, bs, &bl) == 0) { R->n_badbase++; continue; }  /* any non-ACGT base -> read skipped */
        ri[nreads].len = (int)slen; ri[nreads].tss0 = (int)t0; ri[nreads].rid = (uint32_t)R->n_kept;
        if (R->reads_out) fprintf(R->reads_out, "%u\t%s\t%d\t%ld\n", (unsigned)R->n_kept, R->hdr, (int)slen, t0);
        /* potential matches: every centre position at which a full motif of width w fits in this read */
        for (int w = 1; w <= MAX_WIDTH_OF_PWM; w++) {
            if (!R->potdiff[w] || (int)slen < w) continue;
            int co = (w - 1) / 2;
            int lo = co - (int)t0 + REL_OFF;
            int hi = ((int)slen - w + co) - (int)t0 + REL_OFF;
            R->potdiff[w][lo]++; R->potdiff[w][hi + 1]--;
        }
        nreads++; R->n_kept++;
    }
    return nreads;
}

/* ---------------- output ---------------- */
enum { OUT_RAW, OUT_POT, OUT_SITE, OUT_ROW, OUT_TOTAL };

static void write_matrix(const char *prefix, const char *suffix, int kind, int pcl,
                         Motif *motifs, int nm, uint64_t *hits, int64_t **pot,
                         int cmin, int cmax, double total_mean)
{
    char fn[4096];
    snprintf(fn, sizeof fn, "%s_%s.%s", prefix, suffix, pcl ? "pcl" : "tsv");
    FILE *f = fopen(fn, "w");
    if (!f) { fprintf(stderr, "Cannot write %s\n", fn); exit(2); }
    if (pcl) fprintf(f, "UNIQID\tNAME\tGWEIGHT"); else fprintf(f, "row");
    for (int c = cmin; c <= cmax; c++) fprintf(f, "\t%d", rel_label(c - REL_OFF));
    fprintf(f, "\n");
    if (pcl) { fprintf(f, "EWEIGHT\t\t"); for (int c = cmin; c <= cmax; c++) fprintf(f, "\t1"); fprintf(f, "\n"); }
    const char *na = pcl ? "" : "NA";
    for (int mi = 0; mi < nm; mi++) {
        int64_t *pw = pot[motifs[mi].width];
        for (int s = 0; s < 2; s++) {
            uint64_t *h = hits + ((size_t)mi * 2 + s) * REL_N;
            double rowmean = 0; long ncol = 0;
            if (kind == OUT_ROW) {
                for (int c = cmin; c <= cmax; c++) if (pw[c] > 0) { rowmean += (double)h[c] / (double)pw[c]; ncol++; }
                rowmean = ncol ? rowmean / ncol : 0;
            }
            if (pcl) fprintf(f, "%s_%c\t%s_%c\t1", motifs[mi].name, s ? '-' : '+', motifs[mi].name, s ? '-' : '+');
            else fprintf(f, "%s_%c", motifs[mi].name, s ? '-' : '+');
            for (int c = cmin; c <= cmax; c++) {
                if (kind == OUT_RAW) { fprintf(f, "\t%" PRIu64, h[c]); continue; }
                if (kind == OUT_POT) { fprintf(f, "\t%" PRId64, pw[c]); continue; }
                if (pw[c] <= 0) { fprintf(f, "\t%s", na); continue; }
                double site = (double)h[c] / (double)pw[c];
                if (kind == OUT_SITE) fprintf(f, "\t%.6g", site);
                else if (kind == OUT_ROW) { if (rowmean > 0) fprintf(f, "\t%.6g", site / rowmean); else fprintf(f, "\t%s", na); }
                else { if (total_mean > 0) fprintf(f, "\t%.6g", site / total_mean); else fprintf(f, "\t%s", na); }
            }
            fprintf(f, "\n");
        }
    }
    fclose(f);
    fprintf(stderr, "Wrote %s\n", fn);
}

static void usage(const char *p)
{
    fprintf(stderr,
        "Usage: %s -posbase=0|1 [options] reads.fa|-\n"
        "  -posbase=0|1   REQUIRED. pos_N in header is the 0-based (0) or 1-based (1) index of the +1 (TSS) base\n"
        "  -pos=N         force TSS (+1) position N for ALL reads, ignoring pos_ in headers (N uses the -posbase convention)\n"
        "  -all           scan all inlined motifs (default)\n"
        "  -tf=A,B,...    scan only motifs with these exact names\n"
        "  -tflist=FILE   scan only motifs named in FILE (one exact name per line)\n"
        "  -frac=F        cutoff = min + F*(max-min) of each motif's log-ratio score (default 0.8)\n"
        "  -score=X       fixed log-ratio (log10) score cutoff (instead of -frac)\n"
        "  -win=max|N     positions -N..+N around TSS (default max = all positions with potential matches)\n"
        "  -t=N           threads (default: number of CPUs)\n"
        "  -o=PREFIX      output prefix (default tss_motif)\n"
        "  -pcl           also write Cluster 3.0 (.pcl) versions of the matrices\n"
        "  -nolookahead   score every position fully (slower; results are identical)\n"
        "  -hits          also dump every match: PREFIX_hits.bin (12-byte records rid,ms,pos,score;\n"
        "                 ms = motif row in PREFIX_motifs.tsv * 2 + strand, 0 = +, 1 = -) and\n"
        "                 PREFIX_reads.tsv (rid, header, length, 0-based TSS). One line per match, so\n"
        "                 use -tf/-tflist unless you really want all 0 motifs.\n"
        "Reads with any non-ACGT base, without a trailing pos_N, longer than %d bp, or with TSS outside the read are skipped.\n",
        p, MAX_READ_LEN);
}

#ifndef TSS_LIB   /* main() is excluded when built as the Python library (tss_lib.c) */
int main(int argc, char *argv[])
{
    int posbase = -1, use_score = 0, use_frac = 0, win = -1, pcl = 0, dump = 0;
    long force_pos = -1;   /* -pos=N: same TSS position for all reads */
    long nthreads = sysconf(_SC_NPROCESSORS_ONLN); if (nthreads < 1) nthreads = 1;
    double frac = 0.8, score_cut = 0;
    const char *tfarg = NULL, *tflist = NULL, *prefix = "tss_motif", *infile = NULL;

    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        if (strncmp(a, "-posbase=", 9) == 0) posbase = atoi(a + 9);
        else if (strncmp(a, "-pos=", 5) == 0) { force_pos = atol(a + 5); if (force_pos < 0 || !isdigit((unsigned char)a[5])) { fprintf(stderr, "Error: -pos must be a non-negative integer\n"); return 2; } }
        else if (strcmp(a, "-all") == 0) { /* default */ }
        else if (strncmp(a, "-tf=", 4) == 0) tfarg = a + 4;
        else if (strncmp(a, "-tflist=", 8) == 0) tflist = a + 8;
        else if (strncmp(a, "-frac=", 6) == 0) { frac = atof(a + 6); use_frac = 1; }
        else if (strncmp(a, "-score=", 7) == 0) { score_cut = atof(a + 7); use_score = 1; }
        else if (strncmp(a, "-win=", 5) == 0) { win = strcmp(a + 5, "max") == 0 ? -1 : atoi(a + 5); }
        else if (strncmp(a, "-t=", 3) == 0) nthreads = atol(a + 3);
        else if (strncmp(a, "-o=", 3) == 0) prefix = a + 3;
        else if (strcmp(a, "-pcl") == 0) pcl = 1;
        else if (strcmp(a, "-hits") == 0) dump = 1;
        else if (strcmp(a, "-nolookahead") == 0) use_lookahead = 0;   /* ADDED */
        else if (strcmp(a, "-h") == 0) { usage(argv[0]); return 0; }
        else if (a[0] == '-' && a[1] != '\0') { fprintf(stderr, "Unknown option %s\n", a); usage(argv[0]); return 2; }
        else infile = a;
    }
    if (posbase != 0 && posbase != 1) { fprintf(stderr, "Error: -posbase=0 or -posbase=1 is required\n"); usage(argv[0]); return 2; }
    if (!infile) { usage(argv[0]); return 2; }
    if (use_score && use_frac) { fprintf(stderr, "Error: use either -score or -frac, not both\n"); return 2; }
    if (tfarg && tflist) { fprintf(stderr, "Error: use either -tf or -tflist, not both\n"); return 2; }
    if (!use_score && (frac < 0 || frac > 1)) { fprintf(stderr, "Error: -frac must be within 0..1\n"); return 2; }
    if (win == 0 || win < -1) { fprintf(stderr, "Error: -win must be max or a positive integer\n"); return 2; }
    if (nthreads < 1) nthreads = 1;

    GenerateMask();

    /* ----- motif selection (exact names) ----- */
    int *sel = malloc(sizeof(int) * INLINED_MOTIFS_COUNT);
    int nm = 0;
    if (tfarg || tflist) {
        char *names = NULL; size_t ncap = 0;
        if (tfarg) { ensure_cap(&names, &ncap, strlen(tfarg) + 1); strcpy(names, tfarg); }
        else {
            FILE *tf = fopen(tflist, "r");
            if (!tf) { fprintf(stderr, "Cannot open %s\n", tflist); return 2; }
            size_t used = 0; char *ln = NULL; size_t lc = 0; ssize_t n;
            ensure_cap(&names, &ncap, 1); names[0] = '\0';
            while ((n = getline(&ln, &lc, tf)) != -1) {
                while (n > 0 && isspace((unsigned char)ln[n-1])) ln[--n] = '\0';
                if (n == 0) continue;
                ensure_cap(&names, &ncap, used + n + 2);
                if (used) names[used++] = ',';
                memcpy(names + used, ln, n); used += n; names[used] = '\0';
            }
            free(ln); fclose(tf);
        }
        for (char *tok = strtok(names, ","); tok; tok = strtok(NULL, ",")) {
            int found = -1;
            for (int k = 0; k < INLINED_MOTIFS_COUNT; k++) if (strcmp(INLINED_MOTIFS[k].name, tok) == 0) { found = k; break; }
            if (found < 0) { fprintf(stderr, "Error: motif name not found (exact match required): %s\n", tok); return 2; }
            for (int k = 0; k < nm; k++) if (sel[k] == found) { fprintf(stderr, "Error: motif listed twice: %s\n", tok); return 2; }
            sel[nm++] = found;
        }
        free(names);
    } else {
        for (int k = 0; k < INLINED_MOTIFS_COUNT; k++) sel[nm++] = k;
    }
    if (nm == 0) { fprintf(stderr, "No motifs selected\n"); return 2; }

    /* ----- build log-ratio PWMs (bestmotif: Load_inlined_pwm -> Normalize_pwm -> Log_ratio_pwm) ----- */
    Motif *motifs = calloc(nm, sizeof(Motif));
    int width_used[MAX_WIDTH_OF_PWM + 1] = {0};
    for (int k = 0; k < nm; k++) {
        const InlinedMotif *im = &INLINED_MOTIFS[sel[k]];
        Motif *M = &motifs[k];
        if (im->width < 1 || im->width > 32) { fprintf(stderr, "Motif %s width %d not supported (1..32)\n", im->name, im->width); return 2; }
        M->name = im->name; M->width = im->width; M->centre_offset = (im->width - 1) / 2;
        normalized_pwm_init(&M->fwd, (char *)"motif", im->width, 0);
        Load_inlined_pwm(&M->fwd, im);
        Normalize_pwm(&M->fwd);
        Log_ratio_pwm(&M->fwd);
        normalized_pwm_init(&M->rc, (char *)"motif_rc", im->width, 0);
        M->minscore = 0; M->maxscore = 0;
        for (int j = 0; j < im->width; j++) {
            double mn = INFINITY, mx = -INFINITY;
            for (int b = 0; b < 4; b++) {
                double v = M->fwd.fraction[b][j];
                if (!isfinite(v)) { fprintf(stderr, "Motif %s has non-finite PWM value\n", im->name); return 2; }
                M->rc.fraction[3 - b][im->width - 1 - j] = v;   /* A<->T, C<->G, reversed */
                if (v < mn) mn = v;
                if (v > mx) mx = v;
            }
            M->minscore += mn; M->maxscore += mx;
        }
        M->cutoff = use_score ? score_cut : M->minscore + frac * (M->maxscore - M->minscore);
        make_lookahead(&M->fwd, &M->la_fwd); make_lookahead(&M->rc, &M->la_rc);   /* ADDED */
        width_used[im->width] = 1;
    }

    /* ----- counters ----- */
    uint64_t *hits = calloc((size_t)nm * 2 * REL_N, sizeof(uint64_t));
    int64_t *potdiff[MAX_WIDTH_OF_PWM + 1] = {0};
    for (int w = 1; w <= MAX_WIDTH_OF_PWM; w++) if (width_used[w]) potdiff[w] = calloc(REL_N + 1, sizeof(int64_t));
    if (!hits) { fprintf(stderr, "Out of memory\n"); return 2; }

    /* two chunk buffers: the reader fills one while the workers scan the other */
    uint64_t *bits[2]; ReadInfo *ri[2];
    for (int b = 0; b < 2; b++) {
        bits[b] = malloc(sizeof(uint64_t) * BS_WORDS * (size_t)CHUNK_READS);
        ri[b] = malloc(sizeof(ReadInfo) * CHUNK_READS);
        if (!bits[b] || !ri[b]) { fprintf(stderr, "Out of memory\n"); return 2; }
    }
    char fn[4096];
    Reader R = {0};
    R.posbase = posbase; R.force_pos = force_pos; R.potdiff = potdiff;
    R.fa.f = strcmp(infile, "-") == 0 ? stdin : fopen(infile, "r");
    if (!R.fa.f) { fprintf(stderr, "Cannot open %s\n", infile); return 2; }
    pthread_t *th = malloc(sizeof(pthread_t) * nthreads);
    Work *wk = calloc(nthreads, sizeof(Work));
    atomic_int next_motif;

    /* hit dump: one file per thread (no locking), concatenated at the end */
    FILE **parts = NULL;
    if (dump) {
        snprintf(fn, sizeof fn, "%s_reads.tsv", prefix);
        R.reads_out = fopen(fn, "w");
        if (!R.reads_out) { fprintf(stderr, "Cannot write %s\n", fn); return 2; }
        fprintf(R.reads_out, "rid\tname\tlength\ttss0\n");
        parts = malloc(sizeof(FILE *) * nthreads);
        for (long t = 0; t < nthreads; t++) {
            snprintf(fn, sizeof fn, "%s_hits.part%ld", prefix, t);
            parts[t] = fopen(fn, "w+b");
            if (!parts[t]) { fprintf(stderr, "Cannot write %s\n", fn); return 2; }
            wk[t].dbuf = malloc(sizeof(HitRec) * HITBUF);
            if (!wk[t].dbuf) { fprintf(stderr, "Out of memory\n"); return 2; }
        }
    }

    int cur = 0;
    int nreads = fill_chunk(&R, bits[cur], ri[cur]);
    while (nreads > 0) {
        atomic_store(&next_motif, 0);
        for (long t = 0; t < nthreads; t++) {
            wk[t].tid = (int)t; wk[t].nthreads = (int)nthreads;
            wk[t].motifs = motifs; wk[t].nm = nm;
            wk[t].bits = bits[cur]; wk[t].ri = ri[cur]; wk[t].nreads = nreads;
            wk[t].hits = hits; wk[t].next_motif = &next_motif;
            wk[t].dump = dump ? parts[t] : NULL; wk[t].dn = 0;
            pthread_create(&th[t], NULL, scan_worker, &wk[t]);
        }
        /* producer: read the next chunk into the other buffer while the workers scan this one */
        int nxt = 1 - cur;
        int nreads_next = R.eof ? 0 : fill_chunk(&R, bits[nxt], ri[nxt]);
        for (long t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        fprintf(stderr, "\rReads processed: %ld (kept %ld)", R.n_total, R.n_kept);
        cur = nxt; nreads = nreads_next;
    }
    fprintf(stderr, "\n");
    if (R.fa.f != stdin) fclose(R.fa.f);
    long n_total = R.n_total, n_kept = R.n_kept, n_nopos = R.n_nopos, n_badbase = R.n_badbase,
         n_long = R.n_long, n_tss = R.n_tss, n_empty = R.n_empty;
    if (dump) {
        fclose(R.reads_out);
        snprintf(fn, sizeof fn, "%s_hits.bin", prefix);
        FILE *hb = fopen(fn, "wb");
        if (!hb) { fprintf(stderr, "Cannot write %s\n", fn); return 2; }
        char *cp = malloc(1 << 20); uint64_t nrec = 0;
        for (long t = 0; t < nthreads; t++) {
            rewind(parts[t]);
            size_t n;
            while ((n = fread(cp, 1, 1 << 20, parts[t])) > 0) { fwrite(cp, 1, n, hb); nrec += n; }
            fclose(parts[t]);
            snprintf(fn, sizeof fn, "%s_hits.part%ld", prefix, t); remove(fn);
        }
        free(cp); fclose(hb);
        snprintf(fn, sizeof fn, "%s_hits.bin", prefix);
        fprintf(stderr, "Wrote %s (%" PRIu64 " matches)\n", fn, nrec / sizeof(HitRec));
    }

    /* prefix-sum potential */
    int64_t *pot[MAX_WIDTH_OF_PWM + 1] = {0};
    for (int w = 1; w <= MAX_WIDTH_OF_PWM; w++) {
        if (!potdiff[w]) continue;
        pot[w] = calloc(REL_N + 1, sizeof(int64_t));
        int64_t run = 0;
        for (int c = 0; c < REL_N; c++) { run += potdiff[w][c]; pot[w][c] = run; }
    }

    /* columns: union of positions with potential > 0 over selected motif widths, limited by -win */
    int cmin = REL_N, cmax = -1;
    for (int w = 1; w <= MAX_WIDTH_OF_PWM; w++) {
        if (!pot[w]) continue;
        for (int c = 0; c < REL_N; c++) if (pot[w][c] > 0) { if (c < cmin) cmin = c; if (c > cmax) cmax = c; }
    }
    if (cmax < 0) { fprintf(stderr, "No usable reads/positions\n"); return 1; }
    if (win > 0) {
        int wlo = -win + REL_OFF, whi = (win - 1) + REL_OFF;   /* labels -win .. +win */
        if (cmin < wlo) cmin = wlo;
        if (cmax > whi) cmax = whi;
        if (cmin > cmax) { fprintf(stderr, "Window contains no positions\n"); return 1; }
    }

    /* total mean of site-normalized values over all rows and output columns with potential > 0 */
    double tsum = 0; long tn = 0;
    for (int mi = 0; mi < nm; mi++) for (int s = 0; s < 2; s++) {
        uint64_t *h = hits + ((size_t)mi * 2 + s) * REL_N; int64_t *pw = pot[motifs[mi].width];
        for (int c = cmin; c <= cmax; c++) if (pw[c] > 0) { tsum += (double)h[c] / (double)pw[c]; tn++; }
    }
    double total_mean = tn ? tsum / tn : 0;

    const char *suf[5] = { "raw", "potential", "site", "row", "total" };
    for (int k = 0; k < 5; k++) {
        write_matrix(prefix, suf[k], k, 0, motifs, nm, hits, pot, cmin, cmax, total_mean);
        if (pcl) write_matrix(prefix, suf[k], k, 1, motifs, nm, hits, pot, cmin, cmax, total_mean);
    }

    /* per-motif info + run summary */
    snprintf(fn, sizeof fn, "%s_motifs.tsv", prefix);
    FILE *f = fopen(fn, "w");
    fprintf(f, "motif\twidth\tmin_score\tmax_score\tcutoff\thits_plus\thits_minus\n");
    for (int mi = 0; mi < nm; mi++) {
        uint64_t hp = 0, hm = 0;
        for (int c = cmin; c <= cmax; c++) { hp += hits[((size_t)mi*2+0)*REL_N + c]; hm += hits[((size_t)mi*2+1)*REL_N + c]; }
        fprintf(f, "%s\t%d\t%.6f\t%.6f\t%.6f\t%" PRIu64 "\t%" PRIu64 "\n", motifs[mi].name, motifs[mi].width,
                motifs[mi].minscore, motifs[mi].maxscore, motifs[mi].cutoff, hp, hm);
    }
    fclose(f);
    fprintf(stderr, "Wrote %s\n", fn);

    snprintf(fn, sizeof fn, "%s_summary.txt", prefix);
    f = fopen(fn, "w");
    if (force_pos >= 0) fprintf(f, "forced_pos\t%ld\n", force_pos);
    fprintf(f, "input\t%s\nposbase\t%d\nthreshold\t%s\nthreshold_value\t%g\nwindow\t%s\n", infile, posbase,
            use_score ? "score" : "frac", use_score ? score_cut : frac, win > 0 ? "N" : "max");
    if (win > 0) fprintf(f, "window_N\t%d\n", win);
    fprintf(f, "first_position\t%d\nlast_position\t%d\nmotifs\t%d\n", rel_label(cmin - REL_OFF), rel_label(cmax - REL_OFF), nm);
    fprintf(f, "reads_total\t%ld\nreads_kept\t%ld\nskipped_empty\t%ld\nskipped_no_pos\t%ld\nskipped_too_long\t%ld\nskipped_tss_outside_read\t%ld\nskipped_non_ACGT\t%ld\n",
            n_total, n_kept, n_empty, n_nopos, n_long, n_tss, n_badbase);
    fprintf(f, "total_mean_site\t%.6g\n", total_mean);
    fclose(f);
    fprintf(stderr, "Wrote %s\n", fn);
    fprintf(stderr, "Reads: total %ld, kept %ld, skipped: empty %ld, no pos_ %ld, >%d bp %ld, TSS outside read %ld, non-ACGT %ld\n",
            n_total, n_kept, n_empty, n_nopos, MAX_READ_LEN, n_long, n_tss, n_badbase);
    return 0;
}
#endif /* TSS_LIB */

/* ===== copied unchanged from bestmotif.c lines 1457-13789 ===== */
/* AUTO-GENERATED MOTIF DATABASE */
/* AUTO-GENERATED MOTIF DATABASE */

/* JASPAR-derived profiles (JASPAR, https://jaspar.elixir.no/, CC BY 4.0,
   https://creativecommons.org/licenses/by/4.0/; matrices unchanged except inlining).
   Per profile: original reference PMID (JASPAR "medline") ; data type / source as given by JASPAR.
     MA2503.1 Banp           PMID 39225042 ; ChIP-seq / PMID 34234345
     MA1116.2 RBPJ           PMID 23651858 ; ChIP-seq / PMID 29126285
     MA0137.4 STAT1          PMID 17558387 ; ChIP-seq / ENCODE
     MA0144.3 STAT3          PMID 18555785 ; ChIP-seq / ENCODE
     MA1624.2 Stat5a         PMID 10594041 ; ChIP-seq / PMID 30462313
     MA0520.2 Stat6          PMID 21828071 ; ChIP-seq / PAZAR
     MA0517.2 STAT1::STAT2   PMID 16319195 ; ChIP-seq / ENCODE
     MA0107.1 RELA           PMID 1406630  ; SELEX
     MA0101.1 REL            PMID 1406630  ; SELEX
     MA0060.4 NFYA           PMID 9469818  ; ChIP-seq / PMID 29126285
     MA0108.3 TBP            PMID 2329577  ; (not listed)
     MA0113.4 NR3C1          PMID 15563547 ; HT-SELEX / PMID 23332764
     MA1106.2 HIF1A          PMID 20061373 ; ChIP-seq / PMID 29126285
     MA0150.3 Nfe2l2         PMID 17916232 ; ChIP-seq / PAZAR
     MA0147.4 MYC            PMID 18555785 ; ChIP-seq / PMID 29126285
     MA1573.2 Thap11         PMID 20581084 ; ReMap
     MA0106.3 TP53           PMID 1588974  ; HT-SELEX / PMID 23332764
     MA0079.5 SP1            PMID 22021377 ; ChIP-seq / PMID 27852650
     MA0039.5 KLF4           PMID 28473536 ; ChIP-seq / ReMap
     MA0090.4 TEAD1          PMID 23332764 ; ChIP-seq / ReMap
*/

const InlinedMotif INLINED_MOTIFS[1260] =
{
{
"ALX4_EOMES_CAP-SELEX_TGCACG40NTTG_AAD_NGYGYTAAYNNNNNNTNACACNN_1_3",
23,
{
{1410, 1273, 45, 51, 890, 1109, 5733, 5733, 1038, 1349, 2797, 2051, 2212, 992, 1228, 232, 1650, 5733, 16, 5733, 1162, 1435, 801},
{2030, 1756, 2474, 3, 4030, 740, 0, 296, 2013, 717, 927, 856, 808, 1276, 870, 507, 1486, 172, 5733, 74, 5733, 2682, 1357},
{2102, 5733, 182, 5733, 221, 1196, 159, 394, 344, 690, 388, 757, 754, 1589, 601, 144, 1450, 2448, 0, 1749, 803, 417, 59},
{191, 3279, 3259, 34, 1703, 5733, 350, 296, 3720, 2977, 1621, 2070, 1958, 1876, 3034, 5733, 1147, 1134, 4, 66, 582, 1199, 3516},
}
},
{
"ALX4_HT-SELEX_TCTATT40NCAT_KW_CYAATTAN_1_3",
8,
{
{1311, 521, 6476, 6476, 0, 0, 6476, 1726},
{6476, 2809, 885, 0, 0, 804, 123, 2284},
{2902, 782, 549, 0, 0, 366, 1054, 1532},
{2393, 3667, 300, 0, 6476, 6476, 64, 936},
}
},
{
"ALX4_TBX21_CAP-SELEX_TGGCAC40NAAG_AAD_RGGTGNTAATNNNNNNNNNCASYNN_1_3",
25,
{
{8738, 4635, 14, 25, 3, 1810, 4278, 12428, 12428, 247, 3893, 7204, 5617, 4412, 4113, 2296, 625, 2881, 6147, 29, 12428, 94, 1425, 2350, 5474},
{21, 1322, 206, 1503, 0, 4089, 257, 6, 97, 1637, 1602, 292, 1860, 4210, 2288, 2717, 4285, 4836, 103, 12428, 65, 7449, 6704, 1991, 3851},
{3689, 12428, 12428, 106, 12428, 560, 5755, 94, 831, 432, 1424, 2997, 301, 843, 3946, 2684, 46, 3798, 4520, 3, 1640, 4979, 2621, 3132, 1068},
{1488, 695, 879, 12428, 29, 5969, 12428, 45, 56, 12428, 5510, 1934, 4649, 2963, 2082, 4731, 7472, 912, 1658, 154, 147, 70, 5723, 4955, 2035},
}
},
{
"ARNT2_HT-SELEX_TCTGTC40NCAA_KT_RTCACGTGMN_1_2",
10,
{
{11781, 9572, 505, 40622, 0, 84, 651, 14, 18559, 7892},
{4265, 4901, 40622, 122, 40622, 0, 932, 0, 22063, 12448},
{28841, 9525, 115, 532, 0, 40622, 111, 40622, 3912, 12031},
{1951, 40622, 0, 460, 148, 0, 40622, 971, 7159, 8251},
}
},
{
"ARNTL_BHLHA15_CAP-SELEX_TGGTCT40NCTT_AAC_RKCACGTGNNNMCATATGKN_2_3",
20,
{
{3140, 1140, 230, 8704, 1, 291, 0, 304, 2336, 4381, 564, 2720, 159, 8291, 99, 8549, 69, 49, 464, 1952},
{1207, 1498, 8720, 35, 8569, 117, 72, 5, 5989, 742, 4858, 5270, 8708, 163, 1110, 870, 503, 85, 2065, 731},
{4530, 2277, 0, 4, 254, 8709, 35, 8716, 130, 1606, 1795, 1244, 84, 1055, 1191, 910, 13, 8601, 4762, 2831},
{1263, 5973, 0, 494, 38, 9, 8705, 12, 263, 1989, 1502, 99, 50, 294, 8582, 54, 8713, 298, 2422, 3204},
}
},
{
"AR_HT-SELEX_TCTTCT20NCTG_AD_RRGWACANNNTGTWCYY_2_4",
17,
{
{1094, 939, 8, 1197, 2167, 4, 1997, 199, 561, 755, 33, 0, 22, 1195, 7, 32, 430},
{167, 17, 0, 291, 5, 2189, 20, 1228, 611, 250, 277, 4, 4, 112, 2166, 1542, 1092},
{1555, 2221, 3837, 184, 3, 5, 273, 328, 991, 1673, 8, 3618, 0, 230, 0, 2, 343},
{286, 19, 6, 1027, 3, 2, 11, 712, 509, 207, 2529, 1, 2768, 1094, 8, 829, 913},
}
},
{
"ASCL2_HT-SELEX_TTCTCC40NAGA_KAE_ACACGACGCN_1_4",
10,
{
{993, 0, 993, 2, 290, 993, 27, 222, 193, 255},
{250, 993, 83, 993, 130, 124, 993, 7, 993, 124},
{232, 10, 116, 65, 993, 13, 11, 993, 114, 367},
{96, 33, 36, 83, 56, 33, 49, 0, 158, 247},
}
},
{
"ATF2_FLI1_TACAGA40NAGAT_YYIII_NTGACGTMACCGGAWRYN_2_3",
18,
{
{248, 139, 142, 509, 61, 126, 110, 254, 511, 115, 96, 26, 22, 542, 380, 266, 70, 120},
{64, 136, 106, 103, 519, 54, 129, 254, 11, 508, 520, 31, 43, 33, 22, 46, 166, 132},
{169, 126, 472, 102, 79, 522, 146, 77, 94, 123, 47, 546, 546, 37, 13, 275, 71, 199},
{68, 508, 330, 135, 131, 56, 518, 68, 74, 143, 31, 38, 29, 30, 166, 28, 352, 99},
}
},
{
"ATF2_TBX4_TTAGAG40NCGG_YWII_NAGGTGACGTGTNRN_1_3",
15,
{
{925, 2690, 312, 56, 6, 10, 2690, 100, 7, 11, 135, 832, 111, 1630, 464},
{330, 161, 137, 20, 34, 1, 36, 2690, 4, 115, 10, 366, 581, 272, 878},
{911, 713, 2690, 2690, 11, 2690, 66, 1030, 2690, 14, 2690, 220, 829, 1060, 588},
{524, 337, 149, 7, 2690, 10, 247, 152, 18, 2690, 19, 2690, 1169, 472, 760},
}
},
{
"ATF2_TBX4_TTAGAG40NCGG_YWII_NAGGTGTKACGTMAN_1_3",
15,
{
{192, 641, 187, 44, 36, 49, 18, 14, 641, 12, 129, 82, 218, 641, 52},
{107, 90, 174, 46, 100, 18, 36, 31, 7, 641, 23, 46, 423, 23, 286},
{227, 219, 641, 641, 51, 641, 16, 398, 233, 47, 641, 10, 51, 143, 120},
{115, 112, 122, 35, 641, 4, 641, 243, 59, 147, 21, 641, 30, 81, 183},
}
},
{
"ATF3_FOXA1_TGAGAG40NTGTG_YWII_NTGACGNNNNYAAAYAN_1_3",
17,
{
{179, 1, 14, 346, 0, 72, 20, 180, 308, 66, 29, 346, 346, 346, 20, 346, 102},
{29, 11, 37, 7, 346, 20, 25, 132, 1, 54, 241, 95, 166, 61, 198, 62, 60},
{132, 0, 346, 5, 10, 346, 0, 23, 10, 166, 20, 53, 59, 121, 24, 69, 48},
{7, 346, 121, 5, 67, 37, 303, 11, 27, 61, 106, 76, 79, 81, 148, 55, 137},
}
},
{
"ATF4_CEBPB_CAP-SELEX_TCCATG40NCAC_AT_NNATGAYGCAAYN_1_3",
13,
{
{26435, 20470, 115596, 0, 0, 115596, 0, 0, 0, 115596, 115596, 0, 49096},
{22378, 27371, 14307, 0, 0, 0, 63088, 0, 115596, 82, 66, 47969, 29182},
{46068, 43860, 43333, 179, 115596, 0, 210, 115596, 84, 115, 0, 0, 22191},
{20714, 23895, 0, 115596, 0, 0, 52507, 0, 0, 0, 63, 67626, 15127},
}
},
{
"ATF4_TBX21_TAGCAT40NAGG_YYI_NTGACGTGTGAN_1_3",
12,
{
{587, 147, 249, 1461, 199, 55, 62, 159, 547, 355, 1461, 638},
{393, 156, 144, 4, 1461, 8, 189, 53, 295, 490, 355, 278},
{368, 116, 1461, 83, 827, 1461, 39, 1461, 257, 1461, 355, 152},
{112, 1461, 275, 64, 553, 34, 1461, 104, 1461, 732, 380, 393},
}
},
{
"ATF6B_ETV4_TAACTA40NCTGT_YSIII_NNMGGAWRTGACGTNNN_1_3",
17,
{
{294, 165, 139, 6, 9, 785, 486, 291, 13, 55, 785, 42, 63, 81, 185, 251, 153},
{96, 348, 647, 9, 7, 14, 95, 33, 34, 52, 41, 785, 36, 124, 226, 75, 244},
{252, 200, 30, 785, 785, 5, 55, 495, 20, 785, 66, 66, 785, 64, 297, 256, 162},
{143, 73, 12, 4, 9, 40, 299, 2, 785, 84, 46, 69, 43, 785, 77, 202, 226},
}
},
{
"ATF6B_HT-SELEX_TTCTGT40NAAC_KP_TGCCACGTCAYN_1_3",
12,
{
{1982, 365, 4407, 217, 21938, 16, 31, 4, 287, 21938, 417, 4153},
{8224, 94, 21938, 21938, 135, 21938, 73, 56, 21938, 137, 13028, 11544},
{1656, 21938, 36, 6, 3, 21, 21938, 136, 113, 248, 2722, 3308},
{21938, 524, 54, 245, 0, 26, 25, 21938, 29, 30, 8910, 2932},
}
},
{
"ATF6B_TBX21_TTTCAA40NTGA_YYI_NTGACGNAGGTGTKAN_1_3",
16,
{
{195, 32, 18, 457, 33, 38, 9, 457, 63, 1, 2, 0, 58, 7, 457, 178},
{48, 70, 91, 18, 457, 6, 14, 3, 134, 0, 12, 0, 56, 101, 34, 46},
{181, 26, 457, 118, 66, 457, 28, 43, 457, 457, 2, 457, 16, 388, 61, 68},
{33, 457, 85, 163, 26, 22, 405, 14, 56, 1, 457, 0, 457, 69, 18, 164},
}
},
{
"ATF7_HT-SELEX_TCCAAG40NAAC_KP_NRTGACGTCAYN_1_4",
12,
{
{4518, 12945, 0, 412, 20965, 0, 662, 0, 6256, 20965, 863, 4653},
{4621, 2455, 4, 0, 0, 20965, 0, 0, 20965, 0, 7989, 6870},
{7142, 8019, 6, 20965, 0, 11, 20965, 0, 0, 0, 2472, 4777},
{4685, 813, 20965, 6335, 14, 672, 0, 20965, 432, 0, 12975, 4666},
}
},
{
"ATOH1_BACH2_TTCGGG40NGAG_YACIIII_NCATATGNNNNNNNNTGASTCAN_1_3",
23,
{
{261, 42, 818, 20, 818, 24, 9, 71, 100, 291, 217, 253, 165, 137, 395, 1, 2, 818, 47, 22, 120, 818, 74},
{261, 818, 16, 168, 339, 106, 16, 268, 290, 184, 154, 131, 265, 323, 135, 13, 2, 108, 408, 2, 818, 5, 253},
{240, 11, 102, 337, 147, 17, 818, 231, 141, 176, 148, 211, 185, 254, 244, 2, 818, 4, 409, 151, 8, 10, 112},
{55, 14, 47, 818, 11, 818, 35, 248, 287, 166, 298, 222, 203, 104, 43, 818, 67, 11, 55, 818, 6, 2, 379},
}
},
{
"ATOH1_ELF5_TTCGGG40NGAG_YYI_NMGGAAGTNNNNNATATG_2_3",
18,
{
{61, 115, 42, 26, 211, 209, 127, 92, 93, 39, 106, 55, 10, 213, 13, 215, 36, 55},
{84, 100, 57, 63, 41, 55, 60, 101, 28, 56, 26, 86, 186, 32, 57, 99, 56, 51},
{45, 65, 220, 222, 46, 38, 197, 106, 78, 68, 68, 59, 16, 63, 143, 82, 48, 213},
{34, 24, 44, 44, 39, 65, 44, 193, 24, 60, 24, 24, 12, 40, 195, 38, 216, 38},
}
},
{
"ATOH1_EVX2_TTCGGG40NGAG_YZIIII_NTAATTANNNNNNCAKMTGN_1_3",
20,
{
{55, 23, 301, 301, 8, 20, 301, 58, 49, 71, 51, 144, 128, 35, 301, 18, 142, 32, 18, 15},
{87, 74, 165, 10, 8, 51, 9, 59, 108, 57, 107, 38, 68, 301, 9, 21, 159, 16, 16, 69},
{125, 15, 56, 5, 10, 30, 26, 114, 97, 122, 59, 92, 74, 13, 25, 154, 25, 15, 301, 67},
{35, 301, 18, 8, 301, 301, 14, 71, 48, 52, 85, 26, 32, 16, 19, 147, 9, 301, 16, 149},
}
},
{
"ATOH1_FOXA1_TTCGGG40NGAG_YWII_NRYAAACANNNNCATATGN_2_3",
19,
{
{117, 71, 21, 242, 250, 265, 52, 259, 104, 83, 103, 116, 6, 270, 4, 240, 13, 9, 11},
{34, 37, 99, 70, 96, 45, 222, 54, 48, 51, 27, 94, 271, 7, 29, 99, 19, 9, 81},
{32, 192, 28, 36, 28, 51, 36, 55, 58, 35, 125, 52, 7, 12, 82, 30, 7, 268, 81},
{89, 35, 171, 57, 55, 43, 166, 41, 63, 104, 17, 11, 5, 12, 250, 4, 268, 16, 99},
}
},
{
"ATOH1_FOXD2_TCCATG40NCAC_YWI_NWRNRYAAACANCAGCTGTYN_2_3",
21,
{
{144, 383, 1026, 671, 814, 444, 1257, 1261, 1271, 109, 1274, 820, 83, 1289, 110, 1130, 55, 32, 189, 112, 412},
{369, 129, 94, 209, 204, 546, 291, 225, 141, 1274, 37, 303, 1327, 13, 247, 1073, 94, 20, 400, 518, 181},
{117, 82, 275, 221, 510, 154, 82, 72, 160, 89, 239, 137, 1, 51, 1135, 199, 45, 1327, 318, 144, 440},
{696, 926, 148, 226, 112, 753, 362, 207, 38, 294, 27, 67, 42, 174, 863, 102, 1321, 63, 1172, 756, 293},
}
},
{
"ATOH1_HOXB5_TCCATG40NCAC_YVIII_NTAATTANNNNCAKMTGN_1_3",
18,
{
{206, 131, 1410, 1410, 33, 137, 1410, 449, 161, 557, 606, 89, 1410, 44, 951, 94, 58, 77},
{385, 596, 757, 108, 79, 205, 79, 353, 590, 123, 380, 1410, 22, 132, 460, 103, 44, 329},
{587, 75, 176, 65, 122, 460, 462, 387, 243, 571, 287, 42, 97, 489, 98, 25, 1410, 408},
{232, 1410, 148, 64, 1410, 1410, 184, 221, 416, 160, 137, 31, 54, 921, 37, 1410, 66, 597},
}
},
{
"ATOH1_HOXC10_TTCGGG40NGAG_YAEIII_NYMRTAAANNNNNCATATGN_1_3",
20,
{
{87, 16, 67, 156, 5, 276, 276, 276, 162, 55, 54, 88, 117, 12, 276, 1, 276, 13, 0, 16},
{51, 86, 209, 8, 13, 9, 9, 32, 33, 100, 55, 65, 89, 276, 1, 15, 116, 34, 1, 57},
{122, 25, 8, 119, 6, 9, 8, 9, 21, 75, 111, 83, 58, 0, 15, 49, 30, 0, 276, 92},
{16, 189, 28, 23, 276, 85, 15, 16, 59, 45, 55, 39, 12, 0, 5, 276, 0, 276, 6, 111},
}
},
{
"ATOH1_ONECUT1_TCCATG40NCAC_YJII_CATATGNNNNNNATCGAT_1_3",
18,
{
{448, 6873, 155, 6873, 235, 49, 415, 1096, 2346, 1616, 1700, 1905, 6873, 335, 242, 1654, 6873, 441},
{6873, 57, 956, 1915, 732, 29, 1804, 2090, 1601, 1235, 1254, 696, 98, 131, 6873, 66, 93, 1068},
{68, 885, 2196, 1100, 58, 6873, 2208, 706, 1566, 1453, 1762, 1994, 379, 39, 190, 6873, 125, 112},
{88, 245, 6873, 73, 6873, 358, 2446, 2980, 1360, 2569, 2157, 2278, 387, 6873, 2914, 113, 444, 6873},
}
},
{
"ATOH1_POU2F2_TTCGGG40NGAG_YAAIIII_CATATGCTAATY_1_3",
12,
{
{124, 654, 4, 654, 5, 3, 21, 249, 654, 654, 189, 257},
{654, 19, 26, 7, 8, 5, 654, 58, 74, 76, 95, 281},
{100, 76, 28, 1, 4, 654, 377, 8, 119, 42, 180, 268},
{60, 69, 654, 2, 654, 15, 462, 654, 93, 77, 654, 373},
}
},
{
"ATOH1_TBX21_TCCATG40NCAC_YYI_NAGGTGTNANCATATGNYN_1_3",
19,
{
{890, 1810, 254, 12, 12, 9, 529, 105, 1810, 1365, 32, 1810, 3, 1810, 129, 15, 64, 193, 527},
{167, 100, 433, 44, 117, 18, 658, 296, 15, 266, 1810, 9, 111, 489, 82, 9, 322, 876, 454},
{360, 284, 1810, 1810, 6, 1810, 193, 1148, 111, 146, 20, 76, 832, 255, 12, 1810, 703, 457, 530},
{392, 193, 325, 44, 1810, 3, 1810, 261, 6, 32, 5, 67, 1810, 11, 1810, 73, 720, 934, 299},
}
},
{
"BACH2_FOXD2_TCACTT40NTTG_YWI_NTGASTCANNNNRYAAACAN_1_3",
20,
{
{1238, 4, 6, 1949, 115, 24, 140, 1949, 21, 456, 1589, 1035, 1249, 121, 1949, 1949, 1949, 0, 1949, 639},
{139, 4, 6, 183, 1121, 5, 1949, 0, 1168, 22, 46, 476, 28, 754, 308, 57, 3, 1949, 46, 442},
{514, 1, 1949, 4, 828, 298, 3, 5, 8, 0, 309, 97, 700, 1, 2, 0, 21, 0, 91, 388},
{59, 1949, 81, 8, 31, 1949, 5, 5, 751, 1471, 6, 341, 14, 1195, 131, 27, 10, 154, 211, 480},
}
},
{
"BACH2_HT-SELEX_TTCGAG40NGCG_KR_NWANCATGASTCATSNTWN_2_2",
19,
{
{26746, 38327, 59307, 12404, 9369, 62993, 1, 6, 67846, 50, 3, 115, 68264, 47, 4522, 19650, 18457, 23586, 15261},
{12203, 8823, 5534, 21218, 61580, 260, 7, 0, 1088, 37438, 20, 68215, 2, 11634, 35220, 17682, 13438, 10703, 15623},
{13720, 9605, 8490, 21257, 6727, 15304, 1, 68240, 13, 30785, 856, 0, 11, 2028, 30498, 19155, 7650, 8221, 11268},
{15601, 24469, 15405, 13391, 8116, 0, 68266, 54, 6, 18, 67975, 3, 0, 63746, 5274, 11783, 54749, 39012, 26118},
}
},
{
"BACH2_HT-SELEX_TTCGAG40NGCG_KR_NWWNNATGACGTCAYNNWWN_2_2",
20,
{
{178, 202, 250, 50, 15, 324, 4, 96, 323, 0, 0, 0, 0, 322, 0, 2, 106, 65, 79, 76},
{32, 11, 11, 85, 196, 0, 0, 0, 0, 324, 0, 0, 320, 15, 63, 100, 94, 25, 9, 33},
{50, 26, 27, 93, 114, 0, 0, 326, 1, 0, 327, 0, 116, 0, 0, 189, 68, 1, 3, 46},
{61, 90, 46, 93, 0, 3, 317, 0, 0, 0, 0, 323, 0, 0, 259, 31, 54, 236, 224, 166},
}
},
{
"BARHL1_ELK3_TCTATT40NCAT_YAFI_NCGGAANCGTTTAN_1_3",
14,
{
{85, 110, 27, 85, 279, 279, 91, 17, 87, 128, 1, 8, 279, 52},
{89, 279, 33, 52, 35, 25, 63, 279, 6, 43, 8, 22, 8, 50},
{80, 38, 279, 279, 29, 18, 103, 2, 279, 23, 12, 2, 12, 127},
{26, 67, 50, 110, 58, 59, 23, 103, 9, 279, 279, 279, 48, 51},
}
},
{
"BARHL1_ELK3_TCTATT40NCAT_YAFI_NTAAACGGAAGTN_1_3",
13,
{
{94, 48, 319, 319, 319, 2, 0, 8, 319, 319, 123, 52, 91},
{66, 21, 8, 8, 286, 319, 3, 15, 27, 27, 83, 126, 28},
{64, 54, 36, 21, 82, 3, 319, 319, 15, 36, 319, 52, 99},
{95, 319, 62, 10, 33, 8, 6, 8, 81, 107, 27, 319, 101},
}
},
{
"BARHL1_FOXD2_TCTATT40NCAT_YWI_NCGTTTANNNNNRYAAACAN_1_3",
20,
{
{53, 62, 208, 147, 3, 8, 237, 42, 21, 64, 173, 96, 112, 37, 237, 237, 237, 4, 237, 86},
{89, 237, 36, 74, 6, 51, 31, 80, 103, 18, 5, 45, 19, 95, 57, 32, 7, 237, 12, 52},
{53, 21, 237, 26, 3, 3, 24, 96, 22, 2, 52, 44, 125, 7, 3, 8, 23, 3, 41, 35},
{43, 83, 34, 237, 237, 237, 53, 19, 91, 153, 7, 53, 13, 142, 37, 18, 6, 31, 57, 64},
}
},
{
"BARHL1_MEF2C_TTGCGA40NTACG_YAFIII_CCATAAAYGG_1_3",
10,
{
{396, 203, 684, 196, 684, 684, 684, 48, 183, 322},
{684, 684, 411, 19, 0, 0, 28, 336, 18, 270},
{285, 341, 261, 20, 0, 7, 142, 28, 684, 684},
{257, 476, 523, 684, 102, 54, 405, 348, 108, 287},
}
},
{
"BARHL1_MEF2D_TTGCGA40NTACG_YAEII_CCTAATTAGG_1_3",
10,
{
{123, 45, 108, 179, 179, 56, 16, 179, 136, 69},
{179, 179, 174, 23, 7, 2, 10, 24, 45, 65},
{92, 42, 31, 16, 0, 6, 25, 162, 179, 179},
{49, 144, 179, 20, 59, 179, 179, 133, 43, 109},
}
},
{
"BARHL1_TBX4_TCTATT40NCAT_YWII_NCGTTTAGGTGWNRN_1_3",
15,
{
{34, 28, 47, 44, 10, 44, 154, 51, 8, 16, 22, 59, 4, 71, 31},
{42, 154, 15, 52, 11, 13, 0, 20, 23, 41, 18, 25, 36, 20, 30},
{42, 21, 154, 27, 37, 52, 1, 154, 154, 27, 154, 22, 69, 84, 33},
{37, 61, 16, 154, 154, 154, 9, 23, 25, 154, 12, 96, 45, 22, 60},
}
},
{
"BARHL1_TBX6_TCTATT40NCAT_YAAII_NRGTGTTAATTGN_1_3",
13,
{
{109, 46, 33, 30, 15, 90, 54, 234, 234, 155, 81, 94, 47},
{26, 62, 29, 83, 24, 131, 49, 7, 32, 54, 134, 52, 61},
{61, 187, 234, 29, 234, 56, 97, 27, 33, 180, 150, 234, 66},
{38, 54, 55, 234, 13, 234, 234, 24, 14, 234, 234, 79, 59},
}
},
{
"BARHL1_TCF12_TTGCGA40NTACG_YADIII_NTAATTGNNNNCACCTGN_1_3",
18,
{
{222, 200, 789, 789, 610, 367, 377, 189, 132, 156, 344, 0, 789, 1, 7, 7, 3, 16},
{249, 109, 61, 34, 176, 386, 180, 235, 152, 271, 101, 789, 0, 789, 789, 7, 0, 284},
{165, 68, 96, 55, 327, 370, 789, 155, 266, 110, 322, 0, 2, 113, 40, 0, 789, 207},
{153, 789, 64, 56, 789, 789, 134, 210, 238, 252, 22, 0, 1, 60, 6, 789, 10, 281},
}
},
{
"BARHL1_TEAD4_TTGCGA40NTACG_YJII_NCATTCCNNCAATTAN_1_3",
16,
{
{24, 51, 62, 2, 51, 21, 18, 31, 22, 70, 62, 62, 8, 21, 62, 14},
{3, 62, 4, 5, 8, 62, 62, 8, 9, 62, 52, 19, 4, 22, 40, 12},
{32, 16, 4, 4, 17, 9, 19, 10, 22, 62, 32, 13, 10, 8, 26, 25},
{2, 16, 2, 62, 62, 8, 23, 12, 8, 45, 17, 35, 62, 62, 34, 10},
}
},
{
"BARHL1_TEAD4_TTGCGA40NTACG_YJII_NCATTCCNNCGTTTAN_1_3",
16,
{
{22, 32, 44, 0, 37, 8, 11, 21, 22, 16, 35, 32, 10, 21, 44, 15},
{1, 44, 2, 0, 7, 44, 44, 0, 7, 44, 2, 27, 4, 5, 8, 4},
{19, 8, 1, 1, 12, 7, 6, 8, 2, 8, 44, 2, 2, 4, 5, 16},
{2, 2, 1, 44, 44, 6, 22, 16, 13, 26, 2, 44, 44, 44, 13, 10},
}
},
{
"BARHL1_TEAD4_TTGCGA40NTACG_YJII_NTAAACGNNNNCATTCCN_1_3",
18,
{
{16, 21, 77, 77, 77, 14, 37, 13, 15, 11, 35, 39, 77, 7, 30, 15, 19, 37},
{18, 9, 7, 7, 6, 77, 13, 27, 17, 35, 6, 77, 4, 0, 1, 77, 77, 8},
{10, 2, 4, 4, 22, 11, 77, 15, 20, 11, 32, 8, 3, 3, 19, 10, 5, 8},
{33, 77, 49, 2, 33, 62, 28, 22, 25, 19, 4, 8, 1, 77, 77, 17, 28, 23},
}
},
{
"BARHL1_TEAD4_TTGCGA40NTACG_YJII_NTAATTGNNNNCATTCCN_1_3",
18,
{
{18, 100, 121, 121, 62, 65, 71, 22, 15, 17, 59, 67, 121, 2, 73, 30, 27, 49},
{36, 10, 28, 6, 11, 33, 98, 50, 32, 57, 1, 121, 0, 2, 5, 121, 121, 13},
{36, 79, 11, 12, 43, 36, 121, 19, 22, 24, 52, 21, 6, 4, 18, 14, 5, 18},
{30, 121, 13, 11, 121, 121, 56, 30, 53, 23, 8, 5, 3, 121, 121, 30, 62, 41},
}
},
{
"BARHL2_FLI1_TTGGGT40NGGC_YYIII_NSCGGAAGTNNNCGTTTAN_1_3",
19,
{
{55, 15, 25, 0, 0, 112, 112, 66, 9, 28, 44, 30, 13, 63, 45, 1, 8, 112, 25},
{9, 78, 112, 0, 1, 1, 0, 8, 35, 23, 18, 28, 112, 6, 21, 3, 4, 6, 24},
{32, 35, 2, 112, 112, 1, 2, 112, 52, 39, 38, 33, 6, 112, 7, 1, 1, 10, 36},
{17, 6, 0, 0, 1, 2, 34, 4, 112, 22, 13, 21, 23, 12, 112, 112, 112, 19, 28},
}
},
{
"BARHL2_HT-SELEX_TATTGT20NGTG_AC_TAAWYGNNNNTAAWYG_1_3",
16,
{
{276, 3235, 3235, 1542, 458, 719, 669, 480, 670, 643, 297, 3235, 3235, 1644, 363, 900},
{74, 12, 11, 110, 1314, 154, 872, 936, 899, 1034, 82, 14, 8, 77, 1374, 145},
{16, 65, 18, 427, 376, 3235, 893, 441, 1128, 441, 25, 67, 10, 439, 325, 3235},
{3235, 280, 15, 1693, 1921, 464, 801, 1378, 538, 1118, 3235, 433, 27, 1591, 1861, 525},
}
},
{
"BARHL2_HT-SELEX_TCTCCA40NGGA_KT_NTAAACGNY_1_2",
9,
{
{4276, 0, 20920, 20920, 20920, 0, 371, 4445, 2131},
{8681, 0, 0, 0, 0, 20920, 0, 2682, 4972},
{2493, 0, 0, 0, 345, 0, 20920, 10570, 2067},
{5469, 20920, 1100, 0, 3445, 7432, 581, 3223, 15948},
}
},
{
"BARHL2_TBX4_TTGGAC40NGTG_YWII_NTAAAMGGTGTNRN_1_3",
14,
{
{190, 266, 790, 790, 790, 500, 72, 92, 18, 111, 377, 109, 515, 221},
{207, 198, 151, 82, 154, 289, 96, 83, 124, 104, 300, 222, 103, 211},
{121, 166, 168, 123, 295, 81, 790, 790, 34, 790, 160, 196, 275, 154},
{271, 790, 403, 122, 569, 292, 79, 81, 790, 139, 790, 262, 184, 204},
}
},
{
"BARHL2_TGIF2LX_TTGGAC40NGTG_YVII_NTGWCATAAAYGN_1_3",
13,
{
{167, 89, 68, 277, 6, 506, 124, 506, 506, 506, 48, 189, 139},
{130, 97, 57, 49, 506, 43, 107, 92, 100, 132, 279, 114, 103},
{99, 46, 506, 22, 73, 193, 92, 96, 75, 226, 30, 506, 110},
{110, 506, 37, 229, 35, 103, 506, 209, 81, 443, 228, 176, 154},
}
},
{
"BARX1_HT-SELEX_TATTCG20NCTG_AC_CNATTAAAWANCNATTA_2_3",
17,
{
{420, 734, 1696, 7, 7, 1841, 1720, 1668, 885, 1662, 587, 290, 628, 1716, 4, 24, 1860},
{1863, 696, 305, 9, 66, 8, 115, 194, 67, 189, 619, 2124, 520, 396, 4, 74, 13},
{245, 540, 235, 4, 6, 16, 148, 165, 102, 297, 559, 259, 1026, 191, 0, 5, 36},
{735, 186, 134, 2200, 2166, 71, 416, 572, 1033, 454, 395, 293, 74, 213, 2101, 2097, 157},
}
},
{
"BARX2_HT-SELEX_TAGTTA40NGTG_KZ_NWWAAYCATTAN_1_2",
12,
{
{8675, 16962, 18517, 28388, 28388, 2814, 15759, 28388, 7, 19, 28388, 6425},
{6473, 3613, 69, 30, 3348, 16934, 28388, 49, 0, 2051, 325, 9281},
{6745, 3632, 47, 99, 2920, 1342, 5135, 10009, 41, 0, 415, 7422},
{6494, 11426, 9871, 7507, 2847, 11453, 3452, 0, 28388, 28388, 4259, 5260},
}
},
{
"BATF_HT-SELEX_TTACAG40NGTG_KAE_NMATGACACN_1_3b0",
10,
{
{90, 218, 430, 20, 0, 430, 0, 430, 3, 85},
{96, 211, 124, 236, 89, 114, 430, 0, 430, 57},
{178, 122, 171, 37, 430, 82, 11, 113, 41, 194},
{65, 38, 22, 430, 0, 53, 125, 0, 28, 93},
}
},
{
"BBX_HT-SELEX_TGGACT40NAAT_KS_TGAWCNNNGWTCA_1_4",
13,
{
{105, 17, 1345, 978, 18, 503, 195, 192, 70, 368, 21, 6, 1345},
{0, 0, 55, 0, 1345, 124, 474, 529, 113, 27, 4, 1345, 54},
{60, 1345, 0, 23, 120, 546, 452, 124, 1345, 1, 29, 0, 0},
{1345, 1, 32, 367, 70, 173, 224, 500, 15, 977, 1345, 28, 84},
}
},
{
"BCL11B_HT-SELEX_TTCACC40NGCT_KT_GTGAACRNNNNNNYTACAC_1_4",
19,
{
{0, 2, 0, 848, 848, 1, 168, 58, 230, 304, 256, 251, 202, 4, 0, 848, 0, 848, 6},
{1, 14, 2, 4, 2, 848, 1, 452, 155, 42, 204, 209, 170, 697, 9, 2, 848, 2, 848},
{848, 1, 848, 2, 1, 0, 679, 139, 133, 343, 166, 151, 371, 0, 0, 1, 3, 0, 6},
{0, 848, 22, 0, 0, 0, 3, 198, 330, 159, 222, 237, 104, 151, 848, 0, 7, 0, 4},
}
},
{
"BCL6B_HT-SELEX_TGAAGC40NCTA_KR_NYGCTTTCKAGGAATN_2_2",
16,
{
{7526, 8189, 7167, 407, 6316, 1679, 0, 0, 79, 39752, 1564, 0, 39224, 39588, 9430, 8400},
{10275, 12027, 468, 39542, 570, 3342, 0, 39807, 2250, 36, 6, 53, 59, 43, 9065, 7976},
{11352, 8091, 36392, 73, 13, 1190, 9, 0, 22904, 23, 39020, 39584, 790, 61, 971, 10416},
{10697, 21306, 2316, 702, 37065, 37519, 39850, 182, 16019, 146, 115, 463, 425, 527, 30115, 13059},
}
},
{
"BCL6B_HT-SELEX_TGAAGC40NCTA_KR_RYGTAATCGAGGAATW_2_2",
16,
{
{2029, 288, 1, 17, 4780, 4762, 4, 1, 0, 4904, 115, 1, 4876, 4902, 1117, 1453},
{1003, 2733, 1, 1579, 313, 329, 0, 4909, 27, 0, 1, 4, 2, 1, 1078, 1226},
{2415, 1295, 4909, 1, 16, 30, 0, 0, 4524, 1, 4856, 4906, 57, 6, 66, 1530},
{789, 1739, 0, 4691, 143, 981, 4911, 1, 1353, 13, 4, 11, 21, 24, 4105, 2427},
}
},
{
"BCL6B_HT-SELEX_TGCGGG20NGA_AC_TGCTTTCTAGGAATTMM_2_4",
17,
{
{0, 3, 0, 0, 0, 0, 0, 0, 280, 0, 0, 289, 290, 0, 0, 113, 183},
{19, 0, 367, 0, 0, 0, 384, 12, 0, 0, 0, 0, 0, 2, 16, 243, 146},
{0, 186, 0, 0, 0, 2, 0, 34, 0, 173, 171, 2, 0, 0, 0, 9, 7},
{207, 1, 2, 212, 213, 212, 0, 214, 0, 0, 0, 0, 0, 215, 211, 0, 0},
}
},
{
"BHLHA15_EN2_TTTATG40NTAA_YRIII_TAATTANNNCATATG_1_3",
15,
{
{3, 39, 39, 0, 9, 39, 9, 12, 0, 17, 39, 28, 39, 10, 20},
{9, 8, 6, 2, 2, 0, 12, 3, 20, 39, 9, 31, 9, 16, 15},
{0, 0, 2, 3, 0, 9, 14, 12, 13, 9, 12, 4, 19, 3, 39},
{39, 9, 2, 39, 39, 0, 5, 13, 6, 0, 23, 39, 20, 39, 14},
}
},
{
"BHLHA15_TBX21_TTTATG40NTAA_YYI_NCATATGGTGTGAN_1_3",
14,
{
{31, 14, 99, 11, 99, 227, 8, 7, 9, 7, 13, 33, 99, 49},
{35, 99, 11, 23, 11, 12, 1, 8, 32, 9, 84, 45, 19, 21},
{28, 17, 32, 29, 12, 23, 99, 99, 15, 99, 9, 99, 29, 5},
{6, 12, 11, 99, 6, 99, 4, 26, 99, 2, 99, 96, 39, 24},
}
},
{
"BHLHB2_FLI1_TGCAGG40NTCTA_YYIII_NRCCGGAARTCACGMN_2_3",
16,
{
{3421, 6872, 2739, 2101, 6, 20, 10045, 9889, 3022, 111, 736, 9958, 746, 981, 863, 335},
{2203, 910, 9723, 9858, 5, 3, 20, 203, 241, 483, 9812, 732, 9930, 533, 1297, 186},
{2382, 3008, 2431, 79, 10049, 10047, 17, 18, 7015, 482, 956, 1431, 698, 9890, 781, 8946},
{2042, 1477, 480, 9, 8, 65, 41, 2543, 25, 9995, 668, 719, 1033, 488, 20036, 580},
}
},
{
"BHLHB5_TBX6_TCGCTA40NTCG_YAAII_NCATATGNNNNGGTGTNRN_1_3",
19,
{
{535, 156, 2009, 2, 2009, 50, 1, 14, 214, 554, 836, 713, 5, 54, 23, 551, 134, 1093, 464},
{609, 2009, 6, 11, 40, 296, 5, 446, 480, 301, 304, 862, 84, 534, 1, 659, 531, 219, 380},
{814, 6, 432, 48, 37, 9, 2009, 1038, 214, 656, 538, 2009, 2009, 56, 2009, 425, 579, 916, 649},
{51, 7, 130, 2009, 5, 2009, 111, 510, 1100, 498, 331, 439, 28, 2009, 0, 2009, 764, 378, 516},
}
},
{
"BHLHB8_ISX_TAGCGT40NTCA_YUIIII_NTAATTRNNNNCAKMTGN_1_3",
18,
{
{32, 31, 192, 192, 13, 24, 62, 52, 35, 81, 69, 37, 192, 15, 123, 24, 22, 11},
{57, 31, 8, 2, 9, 54, 25, 51, 51, 28, 62, 192, 15, 20, 69, 30, 18, 49},
{57, 17, 36, 8, 12, 62, 130, 64, 45, 42, 52, 23, 44, 76, 18, 21, 192, 70},
{46, 192, 35, 2, 192, 192, 24, 25, 61, 41, 8, 19, 27, 116, 24, 192, 33, 62},
}
},
{
"BHLHB8_TBX21_TAGCGT40NTCA_YYI_NMCAGCTGKNNAGGTGTNAN_2_3",
20,
{
{267, 284, 23, 454, 7, 354, 21, 37, 12, 59, 166, 430, 48, 19, 6, 5, 40, 10, 428, 180},
{62, 133, 460, 14, 59, 395, 40, 13, 102, 115, 49, 30, 59, 10, 46, 1, 80, 54, 12, 92},
{84, 135, 47, 32, 433, 83, 18, 456, 184, 100, 144, 83, 415, 458, 10, 461, 20, 255, 149, 97},
{47, 36, 22, 38, 314, 59, 449, 32, 242, 186, 101, 64, 67, 14, 458, 3, 420, 141, 32, 91},
}
},
{
"BHLHE22_FLI1_TACGAT40NCCG_YYIII_ACCGGAWRYNNNNCATATGN_1_3",
20,
{
{305, 98, 107, 1, 0, 305, 184, 108, 28, 69, 80, 124, 79, 29, 305, 4, 305, 21, 2, 11},
{48, 305, 305, 0, 1, 3, 15, 29, 134, 83, 88, 36, 116, 305, 8, 2, 18, 121, 26, 85},
{196, 131, 17, 305, 305, 2, 3, 197, 45, 109, 65, 114, 94, 6, 104, 13, 11, 4, 305, 119},
{79, 23, 1, 0, 1, 2, 122, 20, 172, 45, 72, 31, 16, 4, 29, 305, 2, 305, 23, 91},
}
},
{
"BHLHE22_GMEB2_TACGAT40NCCG_YRI_NACGTRNCATATGNYN_1_3",
16,
{
{88, 359, 2, 3, 7, 233, 140, 4, 359, 0, 359, 5, 1, 7, 30, 65},
{27, 17, 359, 0, 69, 6, 139, 359, 0, 5, 4, 77, 1, 83, 114, 58},
{82, 240, 0, 359, 6, 126, 75, 0, 81, 6, 2, 0, 359, 154, 28, 111},
{163, 9, 2, 0, 359, 6, 5, 5, 14, 359, 0, 359, 3, 115, 245, 125},
}
},
{
"BHLHE22_TGIF2LX_TAACAG40NGGC_YVII_NCATATGNNNNNTGTCAN_1_3",
18,
{
{799, 104, 2090, 441, 2090, 288, 25, 73, 177, 1212, 324, 162, 36, 10, 87, 3, 2090, 607},
{615, 2090, 35, 23, 63, 583, 20, 529, 485, 235, 803, 1505, 239, 6, 23, 2090, 11, 589},
{601, 24, 328, 54, 52, 26, 2090, 702, 109, 442, 648, 199, 9, 2090, 3, 7, 51, 318},
{76, 46, 108, 2090, 15, 2090, 93, 787, 1319, 202, 315, 224, 2090, 0, 2090, 0, 48, 576},
}
},
{
"BSX_HT-SELEX_TGTATA40NGGT_KO_NTCGTTAN_1_2",
8,
{
{678, 1246, 0, 1084, 97, 208, 2470, 786},
{977, 473, 2470, 0, 215, 380, 203, 683},
{674, 1100, 0, 2470, 285, 125, 364, 537},
{140, 2470, 0, 0, 2470, 2470, 0, 464},
}
},
{
"CDX1_HES7_TCACTC40NCAG_YKIII_CACGTGNCATAAA_1_3",
13,
{
{14, 29, 12, 15, 13, 9, 0, 13, 29, 0, 29, 29, 29},
{29, 11, 29, 14, 19, 2, 23, 29, 3, 3, 4, 4, 0},
{3, 25, 11, 29, 10, 29, 0, 0, 9, 1, 6, 1, 3},
{4, 2, 9, 8, 29, 0, 6, 4, 1, 29, 6, 8, 9},
}
},
{
"CDX1_SOX11_TCACTC40NCAG_YUIII_NAACAATAAAAN_1_3",
12,
{
{108, 397, 397, 0, 397, 397, 1, 397, 397, 397, 397, 79},
{96, 162, 25, 397, 42, 10, 6, 35, 181, 205, 341, 181},
{132, 234, 91, 6, 0, 19, 0, 99, 114, 83, 246, 64},
{62, 114, 37, 24, 11, 0, 397, 78, 58, 95, 152, 73},
}
},
{
"CDX1_TEAD4_TCACTC40NCAG_YJII_NYMRTAAACATTCCN_1_3",
15,
{
{18, 5, 30, 51, 3, 64, 64, 64, 52, 64, 9, 30, 12, 10, 23},
{16, 40, 34, 9, 7, 19, 17, 2, 64, 6, 8, 9, 64, 64, 8},
{23, 6, 2, 14, 2, 5, 8, 6, 13, 5, 4, 13, 9, 9, 17},
{7, 25, 14, 3, 64, 48, 20, 5, 13, 3, 64, 64, 13, 12, 17},
}
},
{
"CDX1_TGIF2LX_TCGACG40NTAA_YVII_NTGTCATAAAAN_1_3",
12,
{
{94, 89, 56, 66, 41, 348, 27, 348, 348, 348, 348, 86},
{127, 121, 17, 72, 348, 7, 47, 76, 66, 103, 322, 111},
{87, 73, 348, 7, 5, 82, 44, 44, 69, 58, 252, 82},
{40, 348, 0, 348, 3, 20, 348, 131, 155, 123, 396, 69},
}
},
{
"CDX2_HT-SELEX_TGGCCT40NTAT_KO_NYAATAAAN_1_4b0",
9,
{
{604, 0, 2853, 2853, 0, 2853, 2853, 2853, 584},
{588, 1861, 4386, 345, 0, 581, 440, 1490, 1016},
{1358, 0, 371, 768, 0, 209, 13, 615, 658},
{303, 992, 775, 157, 2853, 1311, 1030, 976, 595},
}
},
{
"CEBPB_ETV1_TAGTCA40NTCT_YRIIII_NCCGGAWRNNNCGYAAN_1_3",
17,
{
{121, 104, 78, 27, 28, 260, 159, 87, 2, 23, 98, 63, 84, 60, 260, 260, 32},
{34, 260, 260, 9, 35, 35, 41, 37, 27, 18, 20, 260, 41, 153, 107, 54, 91},
{65, 121, 43, 260, 260, 43, 21, 173, 13, 112, 91, 70, 260, 64, 54, 68, 50},
{40, 40, 12, 18, 19, 70, 101, 10, 218, 106, 50, 167, 41, 107, 65, 80, 87},
}
},
{
"CEBPB_FOXD2_TCCTCT40NGTC_YWI_NTTRYGTAAACAN_1_3",
13,
{
{389, 193, 321, 679, 362, 373, 253, 1252, 1252, 1252, 70, 1252, 337},
{310, 371, 46, 30, 658, 78, 685, 335, 129, 210, 1252, 302, 315},
{448, 139, 72, 573, 135, 1252, 20, 8, 18, 303, 67, 381, 241},
{105, 1252, 1252, 90, 595, 53, 1252, 77, 76, 373, 320, 468, 359},
}
},
{
"CEBPE_TBX21_TGGGCT40NGTT_YYI_NAGGTGTYGCAAN_1_3",
13,
{
{1224, 3292, 1009, 298, 21, 65, 757, 57, 1347, 1065, 3292, 3292, 391},
{422, 451, 882, 173, 71, 26, 62, 1496, 21, 3292, 260, 380, 1073},
{836, 1023, 3292, 3292, 15, 3292, 355, 346, 3292, 100, 559, 153, 600},
{811, 763, 1057, 178, 3292, 229, 3292, 1797, 79, 1455, 210, 652, 1229},
}
},
{
"CEBPE_TGIF2LX_TGGGCT40NGTT_YVII_NATTGTGACATN_1_3",
12,
{
{220, 1282, 125, 102, 650, 212, 44, 1282, 246, 1282, 145, 369},
{353, 390, 123, 75, 70, 838, 109, 96, 1282, 1, 982, 341},
{357, 1117, 101, 265, 1282, 70, 1282, 24, 13, 177, 634, 298},
{352, 140, 1282, 1282, 426, 1282, 55, 1184, 10, 14, 1282, 274},
}
},
{
"CEBPG_CREB3L1_CAP-SELEX_TGACTT40NGGT_AS_NGCCACGCAAYN_1_3",
12,
{
{48, 155, 106, 271, 940, 0, 0, 0, 940, 940, 15, 397},
{232, 58, 940, 940, 0, 940, 0, 940, 0, 51, 417, 380},
{92, 940, 99, 184, 0, 0, 940, 1, 57, 6, 0, 100},
{569, 0, 189, 304, 0, 40, 0, 147, 0, 0, 523, 63},
}
},
{
"CEBPG_ELF1_CAP-SELEX_TATGAC40NTCA_AS_TTGCGYAANNSCGGAAGN_2_3",
18,
{
{40, 1, 130, 8, 80, 92, 247, 281, 0, 118, 0, 90, 16, 0, 270, 259, 43, 63},
{52, 30, 19, 214, 6, 148, 108, 17, 49, 22, 96, 238, 18, 4, 16, 2, 7, 11},
{0, 154, 237, 26, 241, 0, 33, 0, 37, 27, 165, 11, 266, 264, 25, 9, 252, 32},
{244, 234, 27, 70, 36, 99, 0, 0, 177, 97, 29, 8, 4, 13, 29, 50, 20, 158},
}
},
{
"CEBPG_HT-SELEX_TAAAAT20NCG_AC_NTTRCGCAAY_1_2",
10,
{
{9338, 59, 48, 7112, 222, 784, 533, 16319, 16319, 54},
{2135, 47, 8, 5, 16319, 313, 16319, 153, 0, 6486},
{4546, 0, 973, 9207, 145, 16319, 0, 5, 13, 301},
{300, 16319, 16319, 474, 771, 191, 910, 15, 9, 9833},
}
},
{
"CENPB_HT-SELEX_TGCTGT20NGTC_AD_CCCGCNTNNNRCGAA_1_3",
15,
{
{685, 100, 2, 173, 12, 2209, 297, 1706, 1293, 2168, 3686, 284, 872, 5580, 5580},
{5580, 5580, 5580, 186, 5580, 629, 433, 1638, 1767, 822, 694, 5580, 85, 582, 286},
{3, 4, 1, 5580, 1423, 1147, 0, 1157, 1479, 760, 1893, 11, 5580, 61, 59},
{734, 144, 14, 210, 2557, 1595, 5580, 1079, 1041, 1830, 597, 100, 0, 1903, 201},
}
},
{
"CLOCK_EVX1_CAP-SELEX_TCTTAC40NGCG_AX_ATRATYANNNNCACGTG_1_3b0",
17,
{
{850, 2, 558, 850, 36, 10, 850, 5, 164, 92, 446, 54, 850, 0, 260, 12, 7},
{101, 51, 196, 24, 96, 522, 43, 434, 341, 208, 277, 850, 0, 850, 2, 154, 0},
{368, 0, 291, 2, 70, 230, 282, 133, 132, 390, 122, 0, 239, 1, 850, 16, 850},
{139, 850, 191, 12, 850, 328, 254, 277, 213, 159, 4, 2, 7, 226, 0, 850, 37},
}
},
{
"CLOCK_EVX1_CAP-SELEX_TCTTAC40NGCG_AX_CACGTGNNNTAATKAT_1_3b1",
16,
{
{1, 1859, 5, 13, 24, 4, 22, 350, 74, 190, 1859, 1859, 9, 280, 1859, 59},
{1859, 27, 1859, 0, 55, 3, 542, 507, 274, 320, 341, 46, 197, 458, 14, 39},
{0, 70, 0, 1859, 22, 1859, 100, 971, 1331, 29, 88, 12, 27, 1431, 1, 98},
{0, 0, 117, 4, 1859, 15, 1195, 30, 179, 1859, 37, 0, 1859, 427, 0, 1859},
}
},
{
"CLOCK_EVX1_CAP-SELEX_TCTTAC40NGCG_AX_TAATTANNNNNNCACGTG_1_3b0",
18,
{
{91, 612, 612, 19, 476, 612, 92, 52, 230, 259, 120, 245, 240, 612, 3, 33, 0, 0},
{213, 211, 9, 9, 307, 12, 25, 213, 37, 223, 324, 100, 612, 29, 612, 7, 68, 0},
{132, 314, 2, 46, 132, 19, 105, 75, 269, 59, 142, 210, 31, 76, 5, 612, 16, 612},
{612, 59, 31, 612, 612, 25, 390, 272, 76, 70, 26, 56, 0, 59, 174, 2, 612, 34},
}
},
{
"CLOCK_EVX1_CAP-SELEX_TCTTAC40NGCG_AX_YRATTANNNNNNNCACGTG_1_3b0",
19,
{
{75, 532, 966, 116, 680, 966, 191, 240, 228, 326, 174, 211, 537, 149, 966, 4, 256, 8, 6},
{478, 241, 159, 36, 475, 35, 81, 142, 258, 336, 115, 152, 208, 966, 5, 966, 18, 238, 44},
{81, 434, 41, 34, 546, 88, 235, 223, 348, 147, 392, 294, 142, 9, 208, 25, 966, 24, 966},
{488, 24, 184, 966, 966, 53, 459, 361, 132, 157, 284, 309, 78, 20, 46, 463, 28, 966, 48},
}
},
{
"CLOCK_FIGLA_CAP-SELEX_TCGGCA40NAGC_AX_NCASSTGKNNNNNNNNCACGTGN_1_2",
23,
{
{2177, 656, 9897, 89, 403, 116, 44, 611, 1873, 3125, 1670, 1937, 3283, 4095, 2535, 4370, 1360, 9897, 121, 3460, 426, 226, 1159},
{3950, 9897, 119, 4692, 5969, 308, 6, 2580, 3288, 2899, 2903, 3021, 2248, 2192, 1593, 2238, 9897, 163, 9897, 355, 2788, 23, 2514},
{2560, 70, 547, 5204, 3928, 16, 9897, 5230, 1776, 2630, 2755, 2446, 1695, 1917, 3731, 2432, 47, 4179, 499, 9897, 772, 9897, 1387},
{1210, 43, 358, 842, 177, 9897, 336, 4667, 2960, 1242, 2570, 2492, 2670, 1693, 2038, 857, 5, 176, 1519, 16, 9897, 1973, 4837},
}
},
{
"CLOCK_FIGLA_CAP-SELEX_TCGGCA40NAGC_AX_NCASSTGKNNNNNNNNNCACGTGN_1_2",
24,
{
{1972, 223, 9646, 8, 773, 195, 341, 1575, 2127, 2143, 1502, 2656, 2955, 2156, 2657, 2620, 3500, 919, 9646, 7, 2848, 1653, 332, 546},
{4235, 9646, 188, 4098, 4861, 542, 4, 3018, 2618, 2087, 3137, 2858, 2423, 2689, 1394, 1127, 1105, 9646, 229, 9646, 795, 2410, 94, 4604},
{2243, 103, 567, 5548, 4786, 63, 9646, 4600, 2217, 3430, 2085, 1832, 2261, 2593, 3962, 2805, 4560, 207, 2770, 394, 9646, 108, 9646, 2587},
{1197, 21, 88, 481, 67, 9646, 976, 5046, 2684, 1986, 2922, 2300, 2007, 2208, 1634, 3094, 481, 299, 1191, 2837, 143, 9646, 1475, 1910},
}
},
{
"CLOCK_FOXA1_TTGCTT40NCCA_YWII_NRYAAAYANNNNCACGTGN_1_3",
19,
{
{68, 33, 6, 142, 142, 142, 3, 142, 64, 56, 64, 105, 11, 142, 0, 17, 0, 3, 6},
{3, 18, 63, 27, 44, 8, 91, 6, 30, 17, 6, 23, 142, 1, 142, 2, 8, 1, 41},
{17, 109, 1, 6, 2, 7, 0, 11, 19, 17, 42, 11, 0, 8, 3, 142, 1, 142, 38},
{55, 14, 80, 8, 6, 8, 52, 1, 30, 53, 31, 3, 2, 2, 14, 0, 142, 8, 58},
}
},
{
"CLOCK_FOXD2_TCTGAA40NCAT_YWI_NCACGTGNNNNNNNRTAAACAN_1_3",
22,
{
{308, 47, 646, 5, 111, 3, 4, 0, 54, 174, 48, 175, 592, 439, 424, 122, 646, 646, 646, 4, 646, 172},
{254, 646, 4, 646, 6, 13, 0, 95, 322, 139, 165, 1, 1, 142, 0, 196, 67, 21, 1, 646, 11, 189},
{83, 4, 8, 0, 646, 1, 646, 134, 85, 289, 37, 11, 49, 42, 222, 5, 3, 0, 6, 0, 12, 37},
{1, 9, 0, 82, 8, 646, 67, 418, 185, 45, 397, 459, 4, 23, 5, 646, 7, 8, 2, 31, 95, 249},
}
},
{
"CLOCK_HT-SELEX_TTGAAT40NTAC_KN_NMCAYGTGYN_1_2",
10,
{
{3925, 7278, 1148, 14920, 0, 589, 0, 20, 701, 3665},
{1873, 7642, 14920, 0, 13984, 0, 1259, 0, 8428, 4844},
{6288, 2194, 0, 802, 0, 14920, 0, 14920, 1537, 3063},
{2835, 777, 0, 62, 935, 0, 14920, 382, 6492, 3348},
}
},
{
"CLOCK_ISL2_TCTGAA40NCAT_YUIII_NCAMTTANNNNNNCACGTGN_1_3",
20,
{
{83, 45, 405, 165, 58, 71, 405, 134, 49, 136, 95, 104, 170, 40, 405, 6, 52, 10, 10, 38},
{72, 405, 240, 240, 36, 159, 37, 72, 132, 65, 83, 77, 86, 405, 5, 405, 2, 14, 0, 95},
{163, 28, 44, 24, 77, 65, 76, 127, 119, 117, 95, 90, 139, 2, 7, 3, 405, 1, 405, 68},
{87, 197, 65, 41, 405, 405, 89, 73, 105, 87, 132, 133, 11, 1, 6, 34, 3, 405, 30, 205},
}
},
{
"CLOCK_Methyl-HT-SELEX_TAAATA40NTAT_KN_NMCAYGYGYN_1_2",
10,
{
{3082, 6073, 954, 9208, 0, 2053, 0, 769, 667, 2558},
{760, 3135, 9208, 0, 3145, 0, 3995, 223, 3445, 2541},
{3589, 2310, 122, 977, 0, 9208, 0, 9208, 1335, 1508},
{1777, 772, 140, 0, 6063, 0, 5213, 608, 5764, 2601},
}
},
{
"CLOCK_NHLH1_CAP-SELEX_TAGATT40NACA_AX_NNCAGCTGNNNNNNCACGTGNN_1_2",
22,
{
{181, 105, 53, 908, 39, 185, 84, 12, 194, 54, 295, 114, 273, 368, 56, 908, 3, 47, 21, 0, 27, 237},
{461, 96, 908, 82, 121, 908, 66, 14, 436, 175, 330, 461, 266, 199, 908, 0, 908, 5, 109, 1, 266, 475},
{205, 542, 27, 45, 908, 394, 54, 908, 138, 302, 219, 152, 247, 339, 0, 27, 18, 908, 7, 908, 258, 166},
{60, 165, 59, 35, 165, 81, 908, 37, 140, 377, 64, 181, 122, 1, 0, 5, 147, 7, 908, 15, 356, 30},
}
},
{
"CLOCK_NHLH1_CAP-SELEX_TAGATT40NACA_AX_NRCAGCTGNNNNNCACGTGNN_1_2",
21,
{
{226, 221, 61, 795, 41, 158, 72, 42, 182, 76, 140, 256, 291, 16, 795, 1, 20, 12, 0, 3, 271},
{336, 23, 795, 19, 245, 795, 14, 24, 335, 242, 366, 291, 261, 795, 0, 795, 12, 15, 0, 293, 306},
{50, 573, 0, 11, 795, 288, 7, 795, 36, 308, 139, 145, 244, 0, 28, 0, 795, 7, 795, 205, 115},
{183, 156, 12, 15, 153, 107, 795, 4, 242, 169, 149, 103, 0, 0, 2, 38, 6, 795, 138, 294, 104},
}
},
{
"CLOCK_RUNX2_TTGCTT40NCCA_YII_NACCRCARCACGTGN_1_3",
15,
{
{337, 779, 18, 44, 118, 62, 779, 330, 115, 779, 0, 21, 1, 2, 54},
{38, 180, 779, 779, 44, 779, 85, 19, 779, 11, 779, 0, 24, 0, 300},
{377, 123, 43, 35, 660, 41, 96, 449, 0, 6, 1, 779, 2, 779, 120},
{26, 157, 18, 23, 37, 53, 46, 4, 4, 0, 18, 0, 779, 13, 304},
}
},
{
"CLOCK_TBX3_CAP-SELEX_TGGCCA40NTTC_AX_GGTGTGNNNNNCACGTG_1_3b0",
17,
{
{381, 43, 28, 62, 153, 272, 629, 435, 346, 343, 242, 65, 1448, 0, 150, 26, 0},
{1051, 121, 351, 33, 189, 447, 117, 134, 439, 428, 359, 1448, 0, 1448, 0, 6, 28},
{1448, 1448, 65, 1448, 77, 1448, 457, 391, 245, 542, 680, 4, 68, 3, 1448, 10, 1448},
{124, 35, 1448, 29, 1448, 656, 245, 487, 418, 135, 167, 0, 28, 82, 4, 1448, 112},
}
},
{
"CLOCK_TEAD4_TTGCTT40NCCA_YJII_CACGTGNNNNNNNNATTCC_1_3",
19,
{
{113, 349, 8, 99, 22, 41, 34, 71, 94, 91, 84, 54, 160, 82, 349, 22, 157, 39, 44},
{349, 26, 349, 12, 210, 9, 130, 128, 113, 91, 109, 153, 14, 229, 17, 25, 21, 349, 349},
{14, 105, 13, 349, 17, 349, 64, 79, 69, 87, 76, 69, 164, 30, 54, 10, 170, 56, 24},
{38, 17, 83, 8, 349, 90, 121, 71, 74, 80, 80, 73, 11, 9, 14, 349, 349, 56, 91},
}
},
{
"CPSF4_HT-SELEX_TTGTCC40NTAG_KZ_MCCNCCNCCNCCCCNCCCCCNCCAN_2_4",
25,
{
{287, 20, 306, 659, 4, 223, 709, 17, 67, 997, 9, 32, 19, 11, 642, 80, 24, 118, 7, 21, 770, 140, 12, 1471, 530},
{1006, 1503, 1360, 167, 1505, 1502, 63, 1506, 1508, 81, 1512, 1513, 1510, 1516, 74, 1471, 1509, 1461, 1513, 1515, 163, 1515, 1508, 336, 140},
{125, 17, 103, 212, 15, 151, 508, 7, 57, 305, 2, 23, 12, 10, 450, 12, 16, 47, 7, 4, 476, 15, 13, 16, 431},
{139, 11, 62, 477, 34, 61, 234, 13, 152, 132, 23, 2, 30, 14, 348, 2, 12, 25, 20, 4, 106, 2, 0, 15, 414},
}
},
{
"CREB1_ELF1_TAACTG40NCGCG_YADIIII_NCGGAAGTNNTGACGN_1_3",
16,
{
{13, 32, 19, 0, 37, 37, 4, 6, 6, 16, 0, 0, 37, 3, 6, 0},
{14, 37, 0, 14, 0, 8, 8, 6, 28, 6, 0, 1, 0, 37, 0, 16},
{9, 6, 37, 37, 6, 13, 37, 10, 3, 16, 4, 37, 4, 0, 37, 4},
{1, 29, 3, 4, 15, 10, 5, 37, 0, 0, 37, 2, 0, 3, 0, 17},
}
},
{
"CREB1_FLI1_TAACTG40NCGCG_YYIII_NACCGGAARTACGTCAN_2_3",
17,
{
{496, 1298, 373, 371, 16, 18, 1492, 1411, 799, 65, 1259, 155, 175, 150, 501, 1464, 129},
{293, 212, 1309, 1411, 7, 7, 8, 42, 125, 665, 270, 1455, 78, 184, 1372, 145, 566},
{383, 496, 334, 32, 1492, 1489, 18, 22, 658, 120, 1228, 101, 1469, 107, 213, 187, 212},
{321, 366, 113, 19, 22, 25, 25, 443, 46, 1342, 246, 169, 120, 1469, 199, 171, 587},
}
},
{
"CREB1_FLI1_TAACTG40NCGCG_YYIII_NRTGACGTACCGGAARYN_2_3",
18,
{
{192, 399, 82, 148, 872, 64, 141, 157, 844, 180, 180, 20, 15, 895, 835, 383, 58, 258},
{201, 129, 143, 171, 78, 874, 78, 351, 50, 787, 844, 12, 21, 9, 41, 48, 276, 169},
{208, 440, 111, 811, 117, 75, 867, 117, 141, 225, 25, 893, 893, 18, 18, 499, 104, 328},
{297, 81, 872, 303, 122, 129, 112, 782, 89, 82, 25, 12, 12, 17, 215, 25, 584, 143},
}
},
{
"CREB1_HT-SELEX_TTTGAC40NGGT_KR_NRTGACGTN_1_4",
9,
{
{1234, 2486, 0, 54, 6821, 0, 0, 39, 3411},
{1789, 169, 53, 88, 37, 6821, 0, 1977, 537},
{2156, 4335, 0, 6821, 131, 0, 6821, 0, 2312},
{1641, 125, 6821, 131, 0, 0, 0, 6821, 560},
}
},
{
"CREB1_HT-SELEX_TTTGAC40NGGT_KR_NTGACGCGTCAN_1_4",
12,
{
{41, 15, 33, 109, 0, 51, 0, 5, 18, 9, 109, 9},
{12, 19, 35, 24, 109, 3, 109, 1, 13, 109, 14, 39},
{46, 20, 109, 0, 0, 109, 8, 109, 16, 29, 5, 22},
{10, 109, 18, 33, 5, 5, 80, 0, 109, 25, 14, 40},
}
},
{
"CREB1_IRF7_TAACTG40NCGCG_YAEIIII_NRTGACGNNNCGAAAN_1_3",
16,
{
{1904, 3536, 133, 93, 7204, 7, 359, 786, 5639, 2102, 1000, 565, 7204, 7204, 7204, 2065},
{984, 337, 205, 112, 15, 7204, 22, 179, 375, 711, 7204, 138, 182, 157, 302, 1397},
{2366, 3669, 14, 7204, 68, 57, 7204, 8, 363, 1315, 1232, 7204, 150, 141, 106, 2854},
{1950, 134, 7204, 636, 18, 364, 0, 6230, 827, 3077, 1314, 184, 295, 243, 591, 887},
}
},
{
"CREB3L1_ELF1_TAGGGT40NGTT_YADIIII_NMYACGTNNNCGGAWRY_1_3",
17,
{
{9, 24, 7, 63, 0, 8, 15, 15, 13, 19, 12, 18, 11, 63, 46, 30, 11},
{11, 39, 41, 3, 63, 5, 10, 13, 13, 18, 63, 11, 18, 14, 17, 13, 23},
{24, 5, 5, 16, 0, 63, 4, 20, 16, 25, 11, 63, 63, 19, 7, 33, 10},
{19, 6, 22, 0, 8, 4, 63, 14, 22, 1, 2, 14, 16, 17, 17, 9, 40},
}
},
{
"CREB3L1_HT-SELEX_TCTTTA40NGGA_KX_TGCCACGTGTACR_1_4",
13,
{
{73, 21, 21, 0, 337, 0, 15, 25, 186, 95, 337, 20, 164},
{185, 0, 337, 337, 0, 337, 0, 94, 122, 191, 144, 337, 132},
{31, 337, 3, 4, 0, 1, 337, 0, 337, 279, 340, 71, 173},
{337, 23, 0, 0, 2, 0, 0, 337, 41, 337, 123, 67, 47},
}
},
{
"CREB3L4_ELK3_TTCACG40NAGT_YAFI_NACGTGGAAGTN_1_3",
12,
{
{50, 488, 15, 2, 20, 0, 0, 488, 488, 63, 186, 82},
{180, 1, 488, 9, 191, 0, 0, 455, 100, 290, 313, 111},
{194, 43, 14, 488, 0, 488, 488, 10, 147, 488, 271, 182},
{63, 12, 23, 2, 488, 4, 106, 22, 147, 105, 488, 114},
}
},
{
"CREB3L4_ELK3_TTCACG40NAGT_YAFI_NACGTGNCCGGAWRYN_1_3",
16,
{
{80, 266, 23, 36, 24, 34, 84, 35, 55, 12, 12, 266, 189, 123, 12, 41},
{77, 20, 266, 16, 30, 211, 11, 266, 266, 2, 3, 1, 11, 70, 62, 30},
{62, 47, 20, 266, 18, 266, 144, 20, 9, 266, 266, 1, 15, 143, 46, 80},
{47, 24, 24, 48, 266, 35, 28, 10, 6, 1, 7, 27, 77, 9, 204, 114},
}
},
{
"CREB3L4_ETV1_TCTCAC40NCTG_YRIIII_NACGTGGNNCGGAWRY_1_3",
16,
{
{30, 148, 33, 18, 28, 37, 32, 86, 33, 33, 2, 2, 148, 107, 41, 17},
{40, 31, 148, 9, 46, 22, 31, 31, 65, 148, 3, 2, 0, 8, 6, 50},
{60, 64, 54, 148, 38, 148, 148, 21, 40, 8, 148, 148, 7, 11, 107, 41},
{18, 26, 33, 8, 148, 34, 91, 10, 11, 5, 2, 6, 7, 42, 7, 99},
}
},
{
"CREB3_HT-SELEX_TCACAT40NATG_KW_NGCCACGTGKMN_1_3",
12,
{
{241, 372, 413, 204, 1553, 17, 11, 0, 330, 76, 723, 453},
{414, 114, 1553, 1553, 0, 1553, 3, 106, 330, 161, 831, 564},
{316, 1553, 110, 276, 31, 1, 1553, 0, 1553, 709, 239, 339},
{582, 341, 174, 226, 5, 26, 2, 1553, 183, 845, 319, 198},
}
},
{
"CREB5_SOX11_TCCAGA40NCTCC_YUIII_NACAATGACGTMAN_1_3",
14,
{
{666, 1778, 172, 1778, 1778, 230, 250, 1778, 90, 998, 387, 882, 1778, 345},
{411, 237, 1778, 269, 141, 65, 92, 116, 1778, 222, 713, 896, 473, 624},
{485, 320, 293, 288, 212, 6, 1778, 271, 326, 1778, 204, 344, 545, 278},
{216, 244, 436, 135, 105, 1778, 377, 141, 499, 78, 1778, 288, 1131, 532},
}
},
{
"CREB5_TBX21_TAGAGC40NTAG_YYI_NAGGTGTNARTGACGTMN_2_3",
18,
{
{133, 302, 47, 4, 9, 5, 47, 14, 278, 229, 28, 28, 303, 13, 57, 39, 155, 154},
{40, 15, 48, 14, 28, 6, 82, 72, 21, 44, 58, 23, 19, 302, 23, 88, 126, 54},
{87, 81, 301, 316, 4, 316, 45, 162, 138, 75, 13, 291, 44, 29, 298, 46, 98, 56},
{56, 40, 43, 17, 313, 2, 291, 68, 32, 30, 295, 154, 20, 58, 17, 280, 31, 52},
}
},
{
"CREM_RFX3_TCATAG40NGGT_YSII_NGTTGCTACGTCAN_1_3",
14,
{
{68, 102, 94, 148, 255, 46, 19, 668, 5, 0, 12, 132, 668, 4},
{264, 80, 128, 53, 63, 668, 53, 0, 668, 0, 7, 668, 25, 378},
{199, 668, 167, 68, 668, 21, 28, 15, 31, 668, 75, 36, 9, 39},
{137, 69, 668, 668, 45, 286, 668, 23, 31, 0, 668, 35, 4, 247},
}
},
{
"CREM_TEAD4_TACCAA40NTTA_YJII_NRCATTCCNNNNTGACGTN_2_3",
19,
{
{75, 182, 127, 372, 15, 135, 19, 24, 157, 90, 119, 116, 57, 57, 366, 19, 72, 73, 135},
{131, 14, 343, 8, 12, 9, 373, 367, 30, 103, 84, 68, 74, 64, 39, 371, 37, 151, 116},
{75, 191, 47, 46, 11, 65, 29, 28, 92, 110, 75, 155, 51, 323, 59, 28, 363, 48, 73},
{99, 19, 12, 9, 377, 339, 21, 59, 101, 78, 104, 42, 362, 192, 38, 54, 27, 308, 57},
}
},
{
"CRX_HT-SELEX_TATATA40NGCT_KX_NTAATCCN_1_4",
8,
{
{1009, 0, 4540, 4540, 0, 0, 234, 794},
{1755, 0, 0, 0, 0, 4540, 4540, 1206},
{888, 0, 173, 0, 870, 342, 575, 1683},
{889, 4540, 0, 0, 4540, 0, 105, 857},
}
},
{
"CTCF_HT-SELEX_TAGCGA20NGCT_AJ_NGCGCCMYCTAGYGGTN_2_4",
17,
{
{5423, 2600, 0, 64, 641, 46, 5823, 87, 0, 37, 10566, 90, 183, 2, 406, 2660, 4213},
{546, 371, 8052, 0, 9591, 10107, 5201, 7091, 8872, 49, 290, 1616, 5157, 0, 114, 4936, 3590},
{1733, 11366, 0, 12480, 8, 0, 207, 0, 1, 23, 1625, 9828, 0, 8472, 7463, 143, 2456},
{4208, 632, 505, 86, 46, 0, 241, 3888, 0, 14151, 1355, 764, 7952, 121, 2221, 9766, 1302},
}
},
{
"CUX1_FLI1_TATTCA40NTCAG_YYIII_NRCCGGAWRTNNNNNATCGATN_2_3",
22,
{
{419, 1057, 383, 327, 5, 20, 1579, 1173, 858, 174, 371, 438, 278, 252, 449, 1502, 139, 180, 1080, 1542, 322, 484},
{378, 94, 1396, 1509, 16, 7, 25, 56, 47, 520, 480, 466, 446, 300, 176, 139, 224, 1486, 255, 152, 182, 346},
{459, 448, 321, 32, 1579, 1579, 9, 12, 706, 159, 489, 510, 511, 316, 489, 229, 146, 170, 1257, 228, 166, 340},
{322, 302, 133, 19, 14, 16, 45, 391, 52, 1379, 239, 165, 344, 711, 465, 204, 1553, 398, 203, 232, 1458, 409},
}
},
{
"CUX1_FOXI1_CAP-SELEX_TCCTCT40NGTC_AY_RTAAACANNNNNATCRATN_1_3",
19,
{
{149, 61, 307, 307, 307, 31, 307, 73, 65, 102, 50, 116, 307, 0, 0, 89, 307, 32, 73},
{50, 44, 190, 82, 26, 307, 58, 124, 72, 101, 71, 23, 0, 3, 307, 9, 0, 4, 57},
{158, 29, 34, 44, 44, 26, 26, 47, 98, 58, 89, 95, 20, 6, 0, 219, 0, 0, 46},
{20, 307, 22, 57, 163, 85, 26, 64, 73, 47, 97, 74, 19, 307, 28, 1, 15, 307, 131},
}
},
{
"CUX1_HOXA13_CAP-SELEX_TCGGTA40NTGA_AY_ATCRATNNNNYCRTAAA_1_3",
17,
{
{556, 0, 10, 52, 556, 7, 20, 487, 35, 29, 22, 163, 305, 1, 556, 556, 556},
{0, 0, 556, 32, 0, 0, 245, 26, 245, 290, 275, 556, 17, 15, 261, 41, 4},
{6, 0, 0, 505, 0, 19, 6, 15, 44, 221, 39, 108, 251, 16, 35, 16, 20},
{48, 556, 57, 2, 9, 556, 285, 28, 232, 16, 281, 171, 10, 556, 125, 63, 32},
}
},
{
"CUX1_HOXB13_CAP-SELEX_TACGCA40NAAT_AY_SYMRTAAANATYGATN_1_3",
16,
{
{476, 169, 1159, 1380, 0, 2677, 2677, 2677, 771, 2677, 0, 18, 7, 2677, 157, 390},
{1688, 1209, 1518, 33, 52, 36, 106, 101, 891, 0, 0, 1745, 8, 35, 184, 1326},
{989, 102, 88, 1296, 35, 173, 13, 85, 145, 0, 0, 0, 2677, 85, 0, 196},
{107, 1467, 605, 37, 2677, 550, 246, 129, 871, 84, 2677, 932, 0, 65, 2677, 764},
}
},
{
"CUX1_HT-SELEX_TAGCAG40NACT_AI_ATCRATNNNNNATCRAT_1_3",
17,
{
{18540, 327, 448, 5977, 18540, 1598, 7788, 7150, 4224, 3402, 6466, 18540, 245, 353, 7775, 18540, 1425},
{217, 549, 18540, 268, 196, 565, 4732, 5224, 6088, 3307, 1417, 217, 338, 18540, 308, 198, 414},
{645, 252, 307, 12562, 221, 195, 2182, 3370, 4885, 3606, 6842, 639, 184, 235, 10764, 246, 165},
{948, 18540, 1083, 219, 332, 18540, 3837, 2796, 3344, 8224, 3814, 793, 18540, 371, 196, 478, 18540},
}
},
{
"CUX1_HT-SELEX_TAGCAG40NACT_AI_ATCRATNNNNNNATCRAT_1_3",
18,
{
{15138, 262, 395, 4465, 15138, 1235, 5584, 6339, 3781, 3599, 3168, 5521, 15138, 209, 237, 6338, 15138, 1203},
{139, 380, 15138, 172, 125, 487, 4483, 3897, 4679, 4805, 2399, 1022, 156, 345, 15138, 242, 188, 307},
{384, 170, 271, 10673, 190, 159, 1547, 2393, 4113, 3851, 2939, 5784, 461, 182, 184, 8801, 251, 150},
{888, 15138, 1086, 115, 283, 15138, 3525, 2510, 2566, 2884, 6633, 2812, 612, 15138, 492, 184, 423, 15138},
}
},
{
"CUX1_HT-SELEX_TTAGCG40NAGA_KP_NYATYGATYN_1_3",
10,
{
{4091, 5259, 19987, 478, 16, 1584, 19987, 251, 4398, 7652},
{4160, 6490, 65, 1607, 12541, 0, 30, 507, 10382, 3716},
{5934, 5703, 699, 373, 162, 19987, 1259, 0, 1764, 5697},
{5803, 13497, 98, 19987, 7446, 145, 57, 19987, 9605, 2922},
}
},
{
"CUX1_NHLH1_CAP-SELEX_TGCTAT40NCAG_AY_NNCAGCTGNNNNNNNNATCGATN_1_3",
23,
{
{168, 73, 4, 709, 23, 77, 0, 0, 54, 12, 173, 191, 200, 349, 196, 303, 709, 34, 14, 86, 709, 43, 124},
{362, 39, 709, 10, 6, 709, 3, 25, 580, 158, 291, 378, 375, 135, 222, 25, 0, 5, 709, 0, 0, 20, 250},
{131, 549, 0, 6, 709, 32, 13, 709, 27, 287, 119, 21, 78, 83, 127, 99, 1, 3, 11, 709, 1, 0, 120},
{49, 48, 9, 5, 14, 0, 709, 6, 48, 252, 125, 119, 56, 142, 164, 281, 38, 709, 634, 5, 5, 709, 215},
}
},
{
"CUX1_NHLH1_CAP-SELEX_TGCTAT40NCAG_AY_NNCAGCTGNNNNNNNNNATYGATN_1_3",
24,
{
{442, 162, 0, 1489, 0, 5, 15, 9, 263, 128, 294, 196, 406, 585, 347, 283, 253, 1489, 71, 0, 145, 1489, 86, 305},
{688, 156, 1489, 14, 131, 1489, 15, 13, 1144, 204, 621, 643, 638, 486, 418, 369, 435, 10, 3, 963, 33, 15, 123, 762},
{174, 929, 0, 5, 1489, 37, 15, 1489, 18, 524, 326, 159, 138, 217, 330, 284, 291, 20, 17, 93, 1489, 7, 0, 163},
{185, 243, 3, 20, 32, 0, 1489, 0, 65, 634, 248, 491, 307, 202, 394, 554, 511, 40, 1489, 526, 0, 1, 1489, 259},
}
},
{
"CUX1_PITX1_CAP-SELEX_TGGCAG40NCCT_AY_GGATTANNNNATCRATN_1_3",
17,
{
{579, 237, 2302, 27, 87, 2302, 870, 468, 320, 480, 2302, 18, 11, 1102, 2302, 262, 1007},
{360, 156, 631, 24, 216, 29, 509, 797, 428, 241, 104, 26, 2302, 51, 13, 6, 338},
{2302, 2302, 23, 1, 7, 47, 288, 829, 546, 809, 217, 15, 3, 1200, 18, 5, 648},
{323, 263, 192, 2302, 2302, 155, 635, 209, 1008, 772, 231, 2302, 108, 41, 82, 2302, 308},
}
},
{
"CUX1_POU2F2_TATTCA40NTCAG_YAAIIII_NATCGATTATGCAAATNN_2_3",
18,
{
{958, 2859, 270, 264, 909, 2887, 509, 59, 2940, 31, 19, 51, 2656, 2848, 2935, 138, 299, 2000},
{395, 149, 216, 2615, 231, 123, 57, 72, 3, 31, 33, 2800, 12, 31, 16, 82, 253, 145},
{850, 271, 240, 226, 2670, 88, 85, 65, 6, 33, 2916, 44, 22, 190, 37, 60, 663, 291},
{737, 347, 2850, 1074, 147, 146, 2816, 2866, 6, 2922, 75, 295, 837, 159, 58, 2855, 1725, 504},
}
},
{
"CUX1_RFX5_CAP-SELEX_TTCACG40NAGT_AY_RATCRATNNNNNNNNNNRGYAAC_1_3b0",
23,
{
{360, 870, 2, 21, 423, 870, 145, 383, 207, 214, 270, 219, 160, 306, 64, 320, 33, 658, 179, 51, 870, 870, 24},
{148, 2, 2, 870, 12, 0, 0, 171, 121, 232, 285, 123, 210, 135, 648, 184, 147, 77, 56, 518, 58, 37, 870},
{510, 8, 1, 2, 447, 4, 0, 165, 365, 270, 115, 285, 137, 344, 83, 115, 24, 212, 870, 18, 107, 63, 19},
{173, 40, 870, 35, 36, 40, 870, 150, 177, 154, 199, 242, 363, 85, 76, 250, 666, 37, 111, 352, 86, 153, 107},
}
},
{
"CUX1_RFX5_CAP-SELEX_TTCACG40NAGT_AY_RATCRATNNNNNNNNNRGYAAC_1_3b0",
22,
{
{1163, 2106, 1, 1, 589, 2106, 51, 922, 1126, 310, 285, 410, 424, 59, 493, 158, 1611, 163, 55, 2106, 2106, 38},
{105, 0, 2, 2106, 3, 1, 3, 177, 458, 932, 365, 413, 536, 1648, 974, 97, 80, 82, 833, 61, 59, 2106},
{943, 16, 1, 0, 1518, 6, 2, 796, 224, 400, 835, 349, 945, 204, 456, 27, 495, 2106, 27, 106, 40, 42},
{103, 49, 2106, 30, 24, 11, 2106, 211, 298, 465, 622, 933, 202, 195, 184, 1824, 92, 106, 1273, 77, 107, 160},
}
},
{
"CUX1_SOX15_CAP-SELEX_TGCTTC40NTTA_AY_ATCRATNNNNNNNNSYATTGTT_1_3b0",
22,
{
{87, 0, 0, 34, 87, 3, 39, 15, 35, 15, 29, 13, 22, 18, 12, 12, 87, 2, 4, 7, 32, 30},
{0, 4, 87, 1, 0, 3, 8, 30, 21, 25, 20, 16, 20, 22, 48, 47, 8, 2, 5, 5, 11, 47},
{3, 0, 1, 53, 4, 0, 19, 27, 17, 18, 18, 21, 31, 31, 39, 4, 9, 4, 4, 87, 9, 34},
{6, 87, 8, 0, 4, 87, 22, 15, 14, 29, 21, 37, 13, 16, 31, 40, 49, 87, 87, 4, 87, 87},
}
},
{
"CUX1_SOX15_CAP-SELEX_TGCTTC40NTTA_AY_NATCRATNNNNNNNAACAATRS_1_3b0",
22,
{
{29, 102, 1, 1, 45, 102, 10, 39, 34, 29, 29, 27, 24, 17, 102, 102, 5, 102, 102, 52, 44, 30},
{5, 2, 0, 102, 1, 0, 0, 18, 21, 30, 41, 18, 21, 30, 48, 10, 102, 4, 5, 8, 12, 51},
{36, 3, 1, 0, 57, 0, 1, 30, 23, 24, 16, 27, 27, 30, 63, 4, 8, 10, 3, 2, 58, 51},
{32, 2, 102, 13, 0, 5, 102, 15, 24, 20, 16, 30, 30, 26, 21, 60, 11, 7, 9, 102, 13, 17},
}
},
{
"CUX1_SOX15_CAP-SELEX_TGCTTC40NTTA_AY_NATCRATNNNNNNNNAACAATRS_1_3b0",
23,
{
{25, 94, 1, 1, 48, 94, 6, 44, 29, 29, 15, 22, 23, 35, 30, 94, 94, 3, 94, 94, 47, 42, 34},
{13, 0, 1, 94, 0, 0, 4, 21, 30, 31, 35, 11, 23, 17, 10, 32, 10, 94, 4, 3, 7, 12, 45},
{41, 4, 3, 1, 47, 0, 1, 19, 21, 15, 22, 38, 17, 15, 36, 41, 12, 7, 8, 3, 4, 52, 49},
{14, 2, 94, 9, 0, 5, 94, 11, 14, 19, 22, 24, 30, 27, 19, 23, 53, 20, 7, 11, 94, 4, 15},
}
},
{
"CUX1_SRF_CAP-SELEX_TGAAAT40NCAA_AY_NCCATAYWNGGWNNNNATCRATN_1_3",
23,
{
{1676, 242, 12, 3785, 660, 3785, 584, 3118, 2437, 232, 128, 1180, 1303, 1656, 171, 1225, 3785, 5, 43, 2001, 3785, 166, 1340},
{598, 3785, 3785, 534, 131, 324, 2066, 40, 178, 30, 108, 840, 1725, 531, 180, 142, 8, 4, 3785, 45, 6, 9, 370},
{1024, 168, 0, 1144, 46, 712, 173, 96, 207, 3785, 3785, 428, 562, 980, 1162, 1885, 78, 16, 18, 1783, 5, 2, 691},
{487, 143, 375, 1943, 3785, 343, 1719, 666, 963, 8, 228, 2605, 195, 618, 2271, 533, 135, 3785, 246, 7, 369, 3785, 1383},
}
},
{
"CUX1_TBX21_CAP-SELEX_TGGCAC40NAAG_AY_NTCACACMNNNATCRATN_1_3",
18,
{
{144, 83, 286, 968, 0, 968, 38, 499, 134, 18, 490, 968, 0, 2, 364, 968, 108, 420},
{126, 190, 968, 35, 968, 14, 968, 469, 285, 292, 26, 5, 9, 968, 4, 0, 0, 330},
{378, 21, 293, 52, 13, 99, 20, 151, 35, 119, 298, 0, 178, 0, 604, 0, 3, 157},
{321, 968, 65, 44, 20, 11, 8, 324, 514, 539, 154, 0, 968, 7, 5, 16, 968, 61},
}
},
{
"CUX1_TBX21_CAP-SELEX_TGGCAC40NAAG_AY_TMACACCYAATA_1_3",
12,
{
{379, 233, 1327, 0, 1327, 58, 52, 87, 1327, 1327, 42, 1327},
{324, 1093, 59, 1327, 16, 1327, 1327, 853, 180, 29, 37, 518},
{23, 200, 395, 0, 331, 2, 96, 0, 613, 97, 0, 373},
{1327, 30, 119, 0, 0, 19, 64, 473, 329, 99, 1327, 522},
}
},
{
"CUX1_TBX3_CAP-SELEX_TGGGCT40NGTT_AY_AGGTGTGNNNNATCRAT_1_3b0",
17,
{
{219, 47, 15, 2, 25, 22, 30, 55, 77, 45, 17, 219, 0, 2, 132, 219, 27},
{4, 57, 9, 52, 5, 24, 36, 52, 40, 10, 7, 2, 0, 219, 2, 0, 0},
{104, 219, 219, 20, 219, 15, 219, 99, 62, 47, 181, 12, 0, 0, 87, 0, 0},
{19, 22, 2, 219, 0, 219, 94, 12, 40, 117, 12, 2, 219, 6, 0, 17, 219},
}
},
{
"CUX2_HT-SELEX_TCCACC40NTTA_KP_NTGATCGATYRN_1_3",
12,
{
{988, 480, 2844, 7576, 103, 109, 1800, 7576, 575, 1106, 4362, 1297},
{3840, 1715, 386, 26, 113, 7576, 34, 173, 402, 2498, 633, 1211},
{1366, 403, 7576, 165, 24, 68, 7576, 732, 163, 300, 3214, 3252},
{1381, 7576, 1675, 147, 7576, 1639, 108, 38, 7576, 5078, 881, 1815},
}
},
{
"DLX1_ELF1_TTACTA40NCTGA_YADIIII_NMGGAAGYAATTAN_1_3",
14,
{
{26, 56, 12, 23, 169, 169, 39, 5, 169, 169, 1, 11, 169, 48},
{88, 112, 10, 7, 5, 9, 29, 71, 33, 18, 19, 13, 11, 41},
{36, 9, 169, 169, 17, 19, 169, 6, 37, 29, 7, 30, 23, 19},
{19, 5, 6, 8, 44, 21, 23, 97, 18, 27, 169, 169, 28, 61},
}
},
{
"DLX1_ELK3_TGTATA40NGGT_YAFI_NYAATTAMCGGAWRYN_1_3",
16,
{
{272, 9, 625, 625, 13, 64, 625, 124, 69, 37, 29, 625, 584, 172, 110, 272},
{93, 68, 28, 8, 25, 110, 8, 500, 625, 26, 83, 54, 61, 73, 105, 64},
{166, 29, 37, 11, 26, 108, 178, 102, 39, 625, 625, 29, 25, 453, 162, 182},
{93, 557, 27, 11, 625, 625, 2, 95, 14, 92, 73, 108, 41, 92, 519, 108},
}
},
{
"DLX1_FOXA1_TTACTA40NCTGA_YWII_NYAAACANYAATTAN_1_3",
15,
{
{133, 48, 449, 449, 449, 55, 449, 100, 18, 449, 449, 39, 32, 449, 136},
{32, 195, 151, 240, 41, 449, 60, 116, 224, 40, 33, 22, 22, 21, 112},
{220, 28, 65, 55, 103, 70, 114, 170, 15, 51, 19, 6, 27, 59, 79},
{63, 254, 83, 105, 87, 195, 76, 62, 224, 19, 20, 449, 449, 38, 122},
}
},
{
"DLX1_MEIS3_TGTATA40NGGT_YRIIII_NTGACANNNTAATTRN_1_3",
16,
{
{152, 134, 47, 529, 29, 529, 118, 73, 149, 80, 529, 529, 54, 81, 232, 91},
{88, 104, 44, 35, 529, 29, 119, 178, 113, 141, 79, 38, 49, 123, 19, 195},
{111, 97, 529, 90, 34, 184, 178, 189, 90, 37, 161, 42, 71, 165, 297, 137},
{177, 529, 40, 241, 66, 58, 114, 90, 177, 529, 55, 24, 529, 529, 26, 105},
}
},
{
"DLX1_TBX4_TGTATA40NGGT_YWII_NAGGTGTAATTAN_1_3",
13,
{
{216, 903, 143, 67, 90, 61, 5, 903, 903, 32, 155, 903, 322},
{189, 109, 165, 100, 83, 22, 285, 552, 1, 16, 54, 29, 92},
{301, 406, 903, 903, 272, 903, 6, 1022, 1, 10, 42, 169, 208},
{198, 232, 142, 22, 903, 18, 903, 417, 75, 903, 903, 91, 281},
}
},
{
"DLX2_HT-SELEX_TGGGAG40NAGG_KW_NYAATTAN_1_2",
8,
{
{2551, 0, 14972, 14972, 0, 0, 14972, 2718},
{4220, 7449, 0, 0, 0, 0, 0, 4201},
{6284, 0, 0, 0, 0, 0, 0, 3547},
{1917, 7523, 0, 0, 14972, 14972, 0, 4506},
}
},
{
"DLX2_TEAD4_TCCAGA40NGTA_YJII_NRCATTCCNNNNTAATTRN_1_3",
19,
{
{5, 29, 13, 46, 3, 30, 5, 7, 15, 7, 15, 9, 26, 46, 46, 19, 31, 22, 5},
{18, 4, 46, 6, 3, 1, 46, 46, 4, 10, 10, 11, 22, 14, 7, 22, 22, 14, 21},
{11, 17, 8, 10, 1, 13, 12, 2, 10, 13, 10, 16, 12, 22, 5, 17, 27, 24, 11},
{12, 9, 5, 2, 46, 46, 3, 21, 16, 16, 11, 10, 46, 8, 6, 46, 46, 12, 9},
}
},
{
"DLX2_TGIF2LX_TTGACT40NAGT_YVII_NTGTCAAATTAN_1_3",
12,
{
{225, 106, 70, 224, 4, 882, 882, 882, 150, 281, 882, 252},
{348, 292, 51, 95, 882, 308, 395, 209, 178, 272, 109, 191},
{181, 51, 882, 69, 6, 54, 199, 192, 179, 305, 441, 198},
{128, 882, 33, 882, 7, 543, 254, 380, 882, 882, 128, 240},
}
},
{
"DLX2_TGIF2LX_TTGACT40NAGT_YVII_NYAATTATGTCAN_1_3",
13,
{
{225, 108, 1345, 1345, 79, 59, 1345, 214, 132, 970, 128, 1345, 369},
{340, 728, 494, 115, 43, 182, 101, 917, 197, 149, 1345, 191, 358},
{447, 46, 181, 93, 77, 121, 219, 70, 1345, 194, 234, 217, 219},
{333, 617, 267, 117, 1345, 1345, 26, 1345, 81, 1345, 133, 264, 400},
}
},
{
"DLX4_ELK1_TCTATA40NCCTA_YRII_NTAATTRCCGGAWRTN_1_3",
16,
{
{70, 65, 335, 335, 53, 77, 179, 31, 17, 1, 1, 335, 241, 82, 32, 78},
{62, 55, 29, 25, 37, 84, 4, 335, 335, 0, 0, 3, 11, 22, 109, 71},
{104, 38, 88, 46, 87, 110, 156, 55, 1, 335, 335, 4, 1, 254, 34, 107},
{98, 335, 50, 26, 335, 335, 17, 30, 2, 1, 2, 4, 95, 18, 335, 79},
}
},
{
"DLX4_Methyl-HT-SELEX_TACTGT40NCGC_KV_NTCGTTAN_1_1",
8,
{
{712, 371, 838, 2689, 110, 436, 2638, 793},
{811, 485, 2638, 0, 73, 136, 0, 442},
{1011, 445, 351, 2638, 0, 0, 254, 557},
{104, 2638, 581, 0, 2638, 2638, 414, 846},
}
},
{
"DLX4_TEAD4_TCTATA40NCCTA_YJII_TAATTAACATTCC_2_3",
13,
{
{121, 681, 696, 100, 53, 696, 700, 197, 741, 47, 372, 117, 124},
{455, 130, 207, 115, 95, 154, 131, 710, 43, 56, 70, 715, 696},
{69, 112, 96, 46, 55, 260, 388, 114, 140, 47, 179, 143, 72},
{605, 199, 137, 743, 737, 210, 158, 42, 61, 739, 692, 103, 272},
}
},
{
"DLX5_RUNX2_TGGGTC40NGACT_YII_ACCGCAATTA_1_3",
10,
{
{1853, 724, 921, 613, 71, 1853, 1853, 115, 171, 1853},
{357, 1853, 1853, 650, 1853, 55, 29, 44, 103, 57},
{431, 651, 598, 1853, 23, 34, 69, 33, 32, 134},
{356, 583, 788, 413, 1089, 92, 45, 1853, 1853, 214},
}
},
{
"DMBX1_FOXD2_TACATC40NATA_YWI_NTAATCCNNNNNNNNRYAAACAN_1_3",
23,
{
{42, 22, 184, 184, 24, 32, 28, 19, 35, 29, 33, 24, 56, 139, 78, 105, 9, 184, 184, 184, 2, 184, 53},
{66, 14, 3, 1, 11, 184, 184, 70, 70, 71, 71, 64, 9, 4, 53, 9, 75, 25, 12, 5, 184, 9, 59},
{34, 6, 18, 3, 35, 30, 45, 54, 34, 37, 53, 7, 2, 36, 21, 79, 2, 1, 1, 4, 4, 13, 31},
{41, 184, 18, 3, 184, 14, 67, 41, 45, 46, 28, 90, 117, 4, 33, 1, 110, 12, 6, 6, 10, 28, 41},
}
},
{
"DMBX1_TEAD3_TGTCTC40NAACT_YZI_NGGATTAACATTCCN_1_3",
15,
{
{321, 450, 166, 1334, 1, 42, 1334, 1334, 301, 1334, 3, 467, 21, 39, 589},
{517, 240, 234, 143, 12, 100, 14, 46, 1334, 5, 1, 1, 1334, 1334, 98},
{325, 1334, 1334, 22, 8, 21, 17, 84, 39, 20, 3, 74, 46, 14, 279},
{171, 125, 133, 42, 1334, 1334, 58, 186, 4, 0, 1334, 1334, 21, 345, 368},
}
},
{
"DMRT1_HT-SELEX_TCTCCT40NCCT_KV_NNTYGNTACATN_1_3",
12,
{
{5426, 4928, 3301, 1366, 0, 4710, 4601, 11961, 15, 11961, 4457, 2058},
{1685, 1314, 1985, 4904, 0, 3890, 847, 0, 11961, 0, 2184, 2731},
{2378, 2196, 879, 2648, 11961, 0, 213, 169, 0, 333, 1325, 1895},
{2472, 3524, 11961, 7057, 0, 3375, 11961, 0, 0, 1912, 11961, 5278},
}
},
{
"DMRTC2_HT-SELEX_TCACAT40NATG_KS_RAACGATACA_1_4",
10,
{
{523, 1686, 1686, 60, 0, 1686, 15, 1686, 28, 1686},
{363, 61, 65, 1686, 0, 268, 0, 0, 1686, 253},
{1162, 138, 14, 50, 1686, 0, 0, 0, 0, 192},
{252, 162, 196, 1290, 0, 602, 1686, 0, 0, 29},
}
},
{
"DPF1_HT-SELEX_TTGCTT40NCCA_KP_NCTATAGGTGN_1_3",
11,
{
{613, 3266, 0, 7766, 0, 7766, 279, 116, 187, 1798, 3458},
{812, 7766, 1909, 0, 0, 0, 740, 42, 3630, 367, 2205},
{2785, 1545, 0, 9, 0, 94, 7766, 7766, 3522, 7766, 1005},
{3557, 3, 7766, 56, 7766, 0, 908, 30, 7766, 941, 1098},
}
},
{
"DPRX_HT-SELEX_TCGAAG30NAAT_AI_NRGATAATCYN_1_2",
11,
{
{870, 1356, 335, 3781, 0, 3781, 3781, 49, 352, 270, 643},
{1110, 508, 338, 1057, 35, 384, 48, 8, 3781, 2611, 1189},
{1230, 2425, 3781, 229, 14, 393, 0, 272, 153, 351, 1134},
{571, 364, 348, 612, 3781, 0, 0, 3781, 140, 1171, 816},
}
},
{
"DRGX_FOXD2_TGTAGT40NGAT_YWI_NTAATTRNRTAAACAN_1_3",
16,
{
{318, 512, 1552, 1552, 106, 373, 895, 640, 841, 136, 1552, 1552, 1552, 54, 1552, 539},
{448, 509, 404, 324, 433, 168, 101, 318, 168, 528, 543, 152, 111, 1552, 217, 330},
{396, 280, 496, 513, 168, 45, 656, 328, 711, 12, 25, 27, 234, 67, 312, 273},
{389, 1552, 431, 123, 1552, 1552, 54, 266, 168, 1552, 368, 94, 260, 337, 406, 409},
}
},
{
"DRGX_ONECUT1_TGTAGT40NGAT_YJII_TAATTANNNTCGAT_1_3",
14,
{
{449, 1062, 1062, 311, 416, 1062, 335, 286, 860, 180, 148, 467, 1062, 97},
{764, 513, 173, 281, 611, 432, 247, 176, 54, 115, 1062, 42, 80, 193},
{314, 584, 249, 221, 692, 953, 191, 211, 72, 169, 160, 1062, 42, 34},
{1062, 491, 176, 1062, 1062, 593, 288, 389, 75, 1062, 606, 133, 119, 1062},
}
},
{
"DRGX_TGIF2LX_TGTAGT40NGAT_YVII_NMTGTCAATTAN_1_3",
12,
{
{1517, 1978, 638, 259, 591, 51, 6617, 6617, 750, 1188, 6617, 1726},
{1726, 4638, 1669, 159, 309, 6617, 149, 1428, 505, 1675, 759, 1626},
{2069, 1957, 185, 6617, 148, 63, 150, 671, 505, 837, 1106, 1777},
{1304, 1127, 6617, 139, 6617, 308, 173, 958, 6617, 6617, 1703, 1488},
}
},
{
"DRGX_TGIF2LX_TGTAGT40NGAT_YVII_NYAATTANTGTCAN_1_3",
14,
{
{179, 283, 1418, 1418, 82, 522, 1418, 335, 121, 75, 567, 93, 1418, 530},
{259, 1000, 349, 222, 137, 514, 159, 513, 642, 46, 125, 1418, 88, 313},
{149, 169, 247, 150, 72, 307, 393, 531, 46, 1418, 77, 140, 121, 246},
{832, 418, 226, 130, 1418, 1418, 284, 39, 1418, 46, 1418, 88, 127, 328},
}
},
{
"DUXA_HT-SELEX_TTCACA20NTA_AF_NTRAYNTAATCAN_1_2",
13,
{
{224, 241, 655, 1014, 136, 12, 23, 1014, 1014, 0, 0, 1014, 364},
{313, 285, 5, 6, 394, 392, 344, 56, 7, 1, 1014, 29, 178},
{194, 111, 359, 11, 125, 193, 116, 47, 10, 5, 3, 52, 283},
{283, 1014, 12, 5, 620, 417, 1014, 22, 7, 1014, 108, 92, 189},
}
},
{
"DUXA_TBX21_TATAGT40NAGG_YYI_NAGGTGTGNNNNTGATTA_1_3",
18,
{
{193, 700, 153, 11, 1, 0, 134, 41, 666, 287, 178, 75, 77, 149, 700, 3, 112, 700},
{97, 22, 65, 10, 50, 1, 113, 202, 3, 92, 123, 63, 55, 1, 7, 14, 29, 117},
{93, 46, 700, 700, 0, 700, 14, 700, 12, 58, 274, 296, 30, 700, 7, 3, 170, 215},
{317, 28, 162, 3, 700, 0, 700, 362, 18, 262, 124, 267, 700, 17, 1, 700, 700, 229},
}
},
{
"DUXA_TBX4_TATAGT40NAGG_YWII_NTGATTRNNNNNNNNNYNACACCTN_1_3",
25,
{
{164, 95, 42, 819, 14, 28, 472, 389, 397, 3, 7, 488, 273, 178, 229, 233, 139, 250, 819, 5, 819, 15, 85, 84, 157},
{240, 72, 17, 12, 7, 78, 21, 147, 198, 1, 306, 63, 173, 249, 274, 229, 463, 253, 61, 819, 10, 819, 819, 87, 368},
{218, 24, 819, 7, 6, 60, 347, 215, 175, 3, 14, 106, 166, 234, 160, 223, 65, 184, 87, 0, 76, 25, 172, 49, 52},
{196, 819, 2, 15, 819, 819, 70, 67, 48, 812, 492, 163, 207, 157, 157, 134, 356, 131, 236, 9, 1, 1, 82, 819, 242},
}
},
{
"E2F1_ELK1_CAP-SELEX_TATGTA40NTGT_AX_SGCGCNNNNNCGGAAGN_1_2",
17,
{
{243, 27, 26, 64, 72, 10, 194, 615, 982, 710, 77, 28, 11, 1384, 1384, 245, 62},
{553, 85, 1384, 25, 1384, 577, 592, 87, 19, 374, 1384, 4, 21, 25, 75, 214, 331},
{831, 1384, 45, 1384, 653, 642, 188, 367, 89, 84, 57, 1384, 1384, 40, 43, 1384, 198},
{47, 24, 63, 54, 113, 155, 410, 316, 295, 217, 36, 15, 42, 57, 326, 35, 793},
}
},
{
"E2F1_ELK1_CAP-SELEX_TATGTA40NTGT_AX_SGCGCNNNNNNNNNNCGGAAGN_1_2",
22,
{
{116, 35, 24, 37, 52, 109, 349, 361, 296, 315, 222, 256, 282, 534, 217, 157, 3, 17, 1251, 1251, 185, 87},
{619, 67, 1251, 64, 1251, 438, 367, 203, 261, 272, 305, 237, 259, 73, 594, 1251, 2, 16, 20, 50, 145, 200},
{632, 1251, 81, 1251, 379, 519, 189, 270, 267, 295, 359, 478, 414, 471, 349, 97, 1251, 1251, 45, 54, 1251, 159},
{65, 47, 50, 61, 189, 186, 346, 416, 426, 369, 366, 280, 295, 173, 90, 56, 0, 27, 52, 242, 23, 804},
}
},
{
"E2F1_ELK1_CAP-SELEX_TATGTA40NTGT_AX_SGCGCNNNNNNNNNNNCGGAAGN_1_2",
23,
{
{154, 42, 22, 50, 91, 57, 269, 396, 307, 238, 257, 184, 309, 292, 460, 160, 144, 0, 13, 1158, 1158, 198, 52},
{554, 67, 1158, 71, 1158, 366, 398, 147, 215, 253, 231, 284, 221, 180, 71, 568, 1158, 11, 7, 27, 50, 152, 197},
{604, 1158, 103, 1158, 306, 537, 182, 260, 295, 352, 350, 378, 391, 407, 442, 312, 68, 1158, 1158, 38, 31, 1158, 115},
{130, 54, 80, 79, 189, 198, 309, 355, 342, 315, 320, 312, 237, 280, 185, 118, 7, 13, 21, 15, 238, 41, 794},
}
},
{
"E2F1_EOMES_CAP-SELEX_TGCACG40NTTG_AX_NGGTGTGNNNGGCGCSNNNCRC_1_3",
22,
{
{273, 419, 47, 28, 3, 153, 39, 455, 510, 250, 61, 0, 5, 7, 0, 0, 60, 279, 145, 0, 525, 35},
{186, 222, 50, 124, 0, 194, 71, 51, 27, 0, 284, 30, 701, 0, 701, 265, 179, 128, 80, 701, 33, 701},
{190, 701, 701, 108, 701, 62, 701, 68, 34, 176, 701, 701, 9, 701, 133, 436, 100, 93, 237, 3, 176, 193},
{52, 106, 24, 701, 4, 701, 130, 127, 130, 282, 102, 0, 0, 0, 4, 73, 363, 202, 240, 86, 80, 268},
}
},
{
"E2F1_EOMES_CAP-SELEX_TGCACG40NTTG_AX_RGGTGTNNNGGCGSNNTNNCRSNN_1_3",
24,
{
{1742, 601, 175, 125, 3, 1099, 372, 1913, 744, 253, 0, 2, 0, 4, 122, 1093, 529, 690, 1054, 25, 1504, 506, 402, 683},
{420, 1340, 288, 1171, 8, 728, 720, 32, 232, 585, 85, 2873, 11, 1934, 1282, 420, 217, 537, 28, 2873, 74, 1493, 659, 566},
{1131, 2873, 2873, 55, 2873, 1301, 1163, 743, 609, 2873, 2873, 0, 2873, 940, 692, 457, 74, 936, 998, 24, 1369, 1381, 1106, 912},
{769, 426, 139, 2873, 45, 2873, 618, 185, 1288, 71, 0, 0, 7, 9, 777, 902, 2873, 710, 793, 231, 107, 1148, 706, 712},
}
},
{
"E2F1_HES7_CAP-SELEX_TAAGGG40NACC_AX_RRCRCGYGYNNNNSGCGCSN_1_3",
20,
{
{298, 271, 24, 1098, 0, 33, 8, 4, 64, 172, 460, 484, 160, 118, 40, 0, 46, 9, 31, 462},
{328, 156, 1399, 18, 1399, 4, 307, 94, 972, 993, 143, 94, 339, 442, 90, 1399, 1, 1399, 786, 494},
{1101, 1128, 7, 301, 38, 1399, 0, 1399, 342, 144, 638, 240, 158, 957, 1399, 18, 1399, 238, 613, 95},
{220, 146, 25, 41, 35, 4, 1092, 12, 427, 89, 158, 581, 742, 16, 51, 12, 0, 70, 176, 349},
}
},
{
"E2F1_HES7_CAP-SELEX_TAAGGG40NACC_AX_SRCRCGYGSYNNNNSGCGCSN_1_3",
21,
{
{159, 239, 74, 426, 23, 16, 41, 22, 49, 48, 203, 150, 388, 377, 85, 53, 6, 68, 23, 8, 237},
{234, 90, 781, 18, 781, 26, 60, 20, 444, 396, 56, 268, 32, 141, 138, 16, 781, 28, 781, 462, 376},
{547, 542, 14, 355, 9, 781, 27, 781, 337, 71, 346, 100, 74, 100, 644, 781, 17, 781, 107, 320, 55},
{28, 31, 32, 12, 28, 8, 721, 20, 115, 385, 176, 263, 287, 163, 0, 2, 19, 9, 88, 164, 114},
}
},
{
"E2F1_NHLH1_CAP-SELEX_TGCTTT40NAGA_AX_SGCGCCNNNNNNNNNNNNCAGCTGNN_1_3b1",
26,
{
{63, 0, 7, 7, 2, 88, 360, 129, 267, 338, 100, 187, 188, 138, 186, 170, 255, 110, 9, 879, 31, 8, 71, 13, 100, 21},
{421, 30, 879, 41, 879, 879, 103, 308, 189, 241, 349, 181, 88, 74, 23, 345, 452, 27, 879, 18, 123, 879, 20, 11, 624, 172},
{458, 879, 4, 879, 12, 836, 116, 118, 227, 103, 194, 405, 322, 361, 588, 218, 94, 648, 0, 4, 879, 30, 31, 879, 147, 382},
{0, 3, 0, 5, 124, 77, 300, 325, 195, 197, 236, 105, 281, 306, 82, 147, 78, 94, 7, 54, 22, 10, 879, 9, 8, 303},
}
},
{
"E2F2_HT-SELEX_TTCAAG40NGCC_KV_GCGCGCGCGYW_1_3b0",
11,
{
{66, 221, 210, 60, 37, 9, 252, 70, 1705, 745, 5123},
{31, 9712, 29, 9712, 92, 9712, 120, 9712, 2878, 3655, 1217},
{9712, 426, 9712, 154, 9712, 12, 9712, 567, 9712, 873, 993},
{224, 509, 3, 155, 23, 69, 149, 173, 1304, 6057, 4588},
}
},
{
"E2F3_DRGX_CAP-SELEX_TTATAA40NGTG_AAA_SGCGCTAATTKN_1_2",
12,
{
{128, 5, 26, 5, 3, 13, 1293, 1293, 29, 26, 325, 196},
{544, 75, 1293, 0, 1293, 337, 49, 0, 0, 20, 176, 450},
{750, 1293, 1, 1293, 109, 28, 38, 2, 19, 58, 829, 373},
{150, 8, 19, 4, 21, 1293, 0, 18, 1293, 1293, 464, 275},
}
},
{
"E2F3_FOXI1_CAP-SELEX_TCCTCT40NGTC_AAA_NNMCACCGCGCCCMN_1_3",
15,
{
{400, 449, 1953, 155, 2250, 45, 53, 101, 17, 209, 39, 88, 608, 1615, 355},
{411, 155, 297, 2250, 121, 2250, 2250, 154, 2250, 233, 2250, 2250, 2250, 635, 1558},
{400, 1563, 133, 80, 6, 57, 186, 2250, 0, 2250, 49, 0, 32, 126, 184},
{1040, 82, 101, 217, 55, 13, 124, 68, 51, 83, 54, 92, 75, 296, 154},
}
},
{
"E2F3_FOXO6_CAP-SELEX_TCCGAA40NGGC_AAA_NMATGACACGCGCCMNN_2_3",
17,
{
{152, 474, 480, 73, 0, 611, 7, 606, 1, 16, 37, 29, 122, 21, 79, 315, 77},
{126, 92, 176, 69, 54, 0, 613, 29, 598, 67, 613, 62, 585, 609, 516, 169, 377},
{232, 110, 40, 42, 606, 6, 15, 17, 41, 607, 55, 602, 8, 1, 19, 58, 76},
{100, 51, 135, 587, 59, 15, 125, 6, 0, 1, 9, 36, 0, 23, 6, 68, 81},
}
},
{
"E2F3_HT-SELEX_TTACAT20NACA_AF_NNAAATGGCGCCAAAANN_2_4",
18,
{
{14836, 19063, 21577, 22031, 20106, 4901, 501, 5, 10, 21, 7, 10, 21554, 21631, 21677, 20878, 6227, 3794},
{2518, 374, 44, 43, 30, 63, 5049, 11, 24105, 18, 23427, 23428, 282, 23, 9, 56, 6249, 5728},
{4831, 3719, 75, 53, 854, 10400, 34974, 35721, 0, 36551, 0, 406, 0, 51, 24, 47, 3615, 9709},
{2338, 450, 1831, 3968, 5368, 21178, 1726, 0, 15, 6, 0, 21, 239, 848, 968, 2485, 9645, 8492},
}
},
{
"E2F3_ONECUT2_CAP-SELEX_TTGAAG40NCTC_AAA_NNSGCGCSNNNATCGAYN_1_3",
18,
{
{1424, 1113, 467, 0, 19, 0, 2, 902, 1402, 1143, 839, 3918, 50, 106, 26, 3918, 253, 563},
{463, 356, 1776, 269, 3918, 11, 3918, 2099, 1352, 392, 77, 20, 35, 3918, 51, 16, 1468, 1058},
{732, 1431, 2142, 3918, 23, 3918, 132, 1820, 376, 777, 56, 22, 9, 157, 3918, 43, 225, 671},
{1300, 1018, 610, 2, 22, 13, 27, 428, 788, 1606, 2946, 40, 3918, 1842, 28, 0, 2450, 1627},
}
},
{
"E2F3_ONECUT2_CAP-SELEX_TTGAAG40NCTC_AAA_NNSGCGCSNNNNATCGAYN_1_3",
19,
{
{670, 556, 238, 59, 25, 18, 4, 136, 709, 742, 563, 245, 1903, 232, 31, 26, 1903, 113, 211},
{248, 149, 822, 17, 1903, 59, 1903, 937, 496, 164, 132, 141, 0, 17, 1903, 0, 15, 744, 701},
{315, 591, 1081, 1903, 37, 1903, 122, 966, 160, 267, 126, 96, 0, 0, 121, 1903, 11, 130, 314},
{670, 608, 275, 0, 33, 0, 10, 177, 539, 730, 1082, 1421, 109, 1903, 595, 2, 0, 1159, 678},
}
},
{
"E2F3_TBX21_CAP-SELEX_TGGCAC40NAAG_AAA_NGGTGTGNNGGCGCSN_1_3b1",
16,
{
{202, 160, 30, 4, 5, 87, 59, 389, 147, 67, 0, 33, 9, 15, 22, 55},
{54, 113, 13, 78, 0, 155, 267, 0, 11, 148, 5, 392, 10, 392, 179, 56},
{94, 392, 392, 11, 392, 42, 392, 0, 118, 392, 392, 61, 392, 75, 213, 61},
{42, 86, 111, 392, 0, 392, 201, 4, 117, 73, 78, 20, 9, 73, 60, 221},
}
},
{
"E2F3_TBX21_CAP-SELEX_TGGCAC40NAAG_AAA_NGGTGTGNNNGGCGCSN_1_3b1",
17,
{
{213, 92, 37, 35, 4, 39, 13, 286, 254, 70, 52, 5, 6, 0, 8, 20, 51},
{15, 49, 33, 105, 9, 51, 127, 10, 26, 52, 406, 0, 377, 5, 377, 171, 46},
{70, 377, 377, 74, 377, 88, 377, 46, 44, 76, 377, 377, 51, 377, 102, 206, 20},
{79, 69, 45, 377, 3, 377, 111, 35, 52, 179, 142, 0, 17, 0, 10, 52, 260},
}
},
{
"E2F7_HT-SELEX_TACGAA40NAGA_KP_NTTTCCCGCCAAAN_2_3",
14,
{
{24681, 1769, 0, 0, 0, 71, 52, 0, 31, 68, 73737, 74755, 70192, 51128},
{13378, 0, 0, 0, 73592, 72434, 73456, 225, 73519, 73825, 0, 0, 0, 0},
{10906, 1513, 0, 0, 0, 0, 68, 73333, 0, 0, 0, 0, 0, 0},
{24585, 65328, 73569, 74083, 0, 1, 0, 40, 0, 0, 0, 0, 4004, 25224},
}
},
{
"E2F7_HT-SELEX_TCACAC20NACA_Y_TTTTCCCGCCAAAW_2_4",
14,
{
{222, 38, 0, 0, 0, 0, 0, 2, 0, 0, 912, 930, 859, 608},
{72, 7, 3, 1, 960, 961, 965, 1, 986, 977, 0, 1, 2, 2},
{182, 18, 0, 0, 2, 10, 0, 995, 0, 17, 0, 3, 0, 2},
{577, 891, 963, 957, 0, 0, 0, 0, 0, 1, 5, 6, 43, 292},
}
},
{
"E2F8_HT-SELEX_GGCTT14N_U_TTTCCCGCCAAA_2_4",
12,
{
{3, 0, 0, 0, 0, 0, 4, 0, 2, 80, 83, 79},
{3, 3, 0, 98, 96, 97, 7, 96, 93, 1, 0, 2},
{1, 0, 1, 0, 0, 1, 119, 0, 4, 3, 0, 1},
{87, 90, 92, 1, 3, 0, 0, 1, 0, 1, 0, 4},
}
},
{
"EBF1_HT-SELEX_TATAAG20NCG_AC_NNTCCCNNGGGANN_1_3",
14,
{
{1110, 257, 37, 0, 3, 0, 562, 777, 21, 107, 6, 1544, 604, 250},
{115, 276, 232, 1544, 1544, 1544, 391, 77, 6, 8, 0, 17, 586, 364},
{166, 334, 0, 3, 4, 0, 63, 208, 1544, 1544, 1544, 84, 145, 81},
{153, 678, 1544, 1, 18, 6, 529, 482, 0, 0, 22, 24, 209, 849},
}
},
{
"EGR1_ELK3_TCAAAT40NCTG_YAFI_NCCGCCCACGCACTTCCGN_2_3",
19,
{
{296, 227, 5, 199, 1, 2, 25, 913, 1, 82, 15, 933, 152, 223, 178, 48, 67, 126, 49},
{224, 899, 953, 8, 953, 953, 933, 203, 953, 24, 934, 27, 742, 56, 162, 948, 927, 197, 360},
{43, 35, 9, 844, 0, 3, 5, 3, 0, 923, 2, 57, 23, 20, 116, 35, 57, 840, 293},
{390, 20, 8, 19, 2, 0, 51, 25, 2, 27, 36, 30, 421, 890, 940, 85, 86, 270, 251},
}
},
{
"EGR1_ERG_TGCTAA40NAACA_YYII_NCGCCCACNCTTCCGNYN_1_3",
18,
{
{40, 15, 77, 8, 13, 16, 120, 4, 56, 0, 35, 16, 4, 0, 5, 5, 15, 28},
{55, 120, 57, 120, 120, 120, 100, 120, 7, 120, 0, 4, 120, 120, 2, 43, 55, 40},
{12, 9, 120, 12, 7, 5, 12, 3, 51, 3, 0, 1, 0, 0, 120, 54, 4, 31},
{13, 21, 39, 7, 8, 47, 12, 8, 7, 33, 120, 120, 0, 0, 35, 19, 66, 21},
}
},
{
"EGR1_FLI1_TGCTAA40NAACA_YYIII_NCGCCCACGNYTTCCGNYN_1_3",
19,
{
{175, 45, 278, 12, 0, 46, 476, 0, 157, 235, 11, 66, 4, 7, 0, 8, 23, 87, 125},
{212, 476, 18, 476, 476, 476, 186, 476, 445, 176, 320, 4, 9, 476, 476, 31, 148, 167, 186},
{47, 23, 476, 7, 1, 2, 20, 1, 476, 38, 34, 1, 7, 5, 0, 476, 232, 31, 73},
{42, 64, 88, 8, 5, 153, 7, 4, 296, 27, 156, 476, 476, 8, 5, 172, 73, 309, 92},
}
},
{
"EGR1_GABPA_TCAAAT40NCTG_YYIIII_NCGCCCACGNYTTCCGNYN_2_3",
19,
{
{74, 8, 54, 8, 24, 14, 179, 6, 40, 32, 36, 35, 35, 19, 17, 27, 21, 33, 38},
{104, 192, 48, 193, 192, 183, 69, 193, 79, 128, 149, 38, 72, 188, 192, 87, 67, 99, 61},
{8, 10, 173, 6, 11, 8, 19, 3, 161, 12, 32, 11, 24, 15, 44, 171, 65, 18, 26},
{9, 11, 35, 11, 10, 36, 19, 10, 78, 22, 40, 177, 187, 22, 19, 62, 42, 89, 68},
}
},
{
"EGR1_HOXA2_TCAAAT40NCTG_YJI_MCGCCCNNNNNAATTAN_2_3",
17,
{
{840, 88, 513, 117, 330, 144, 1439, 76, 140, 50, 747, 1774, 1842, 403, 703, 1679, 313},
{1067, 1920, 576, 1915, 1869, 1819, 401, 1812, 110, 1692, 140, 752, 336, 605, 831, 674, 850},
{94, 122, 1699, 218, 139, 100, 32, 14, 1613, 72, 77, 130, 133, 218, 701, 612, 459},
{135, 170, 177, 85, 74, 319, 58, 28, 67, 116, 966, 602, 710, 1789, 1484, 445, 307},
}
},
{
"EGR1_HT-SELEX_TCTCTT20NGA_Y_NMCGCCCMCGCANN_2_2",
14,
{
{478, 850, 5, 275, 0, 4, 0, 1039, 5, 52, 16, 1340, 521, 515},
{462, 654, 1504, 14, 1521, 1525, 1487, 547, 1530, 31, 1501, 136, 464, 367},
{295, 60, 12, 2233, 12, 0, 15, 0, 0, 2542, 19, 280, 234, 269},
{681, 90, 30, 92, 19, 7, 100, 6, 2, 103, 64, 212, 648, 775},
}
},
{
"EGR1_RFX3_TCAAAT40NCTG_YSII_NCCWTRRCAACNCRCCCMCKYN_1_3",
22,
{
{126, 9, 27, 297, 8, 176, 50, 48, 367, 367, 2, 160, 11, 96, 4, 0, 20, 260, 0, 48, 7, 166},
{73, 367, 367, 42, 8, 2, 46, 367, 0, 1, 367, 122, 367, 15, 367, 367, 367, 106, 367, 12, 272, 131},
{85, 14, 0, 19, 1, 191, 316, 23, 29, 11, 0, 50, 0, 271, 1, 4, 5, 1, 2, 294, 7, 54},
{82, 21, 19, 70, 367, 0, 4, 13, 38, 5, 45, 35, 8, 51, 8, 0, 40, 0, 13, 73, 95, 15},
}
},
{
"EGR1_RUNX2_TGCTAA40NAACA_YII_NCGCCCACNNNNNTGCGGN_2_3",
19,
{
{2907, 16, 441, 16, 7, 4, 2933, 7, 2126, 48, 721, 2265, 219, 93, 282, 188, 733, 216, 141},
{119, 3044, 169, 3041, 3042, 3046, 214, 3047, 30, 2977, 131, 83, 171, 1213, 362, 2982, 617, 573, 486},
{6, 7, 3027, 33, 16, 1, 22, 0, 865, 3, 2120, 161, 31, 91, 3012, 198, 2916, 2975, 69},
{15, 20, 27, 46, 5, 191, 9, 2, 26, 19, 74, 538, 2626, 2987, 193, 270, 320, 380, 2351},
}
},
{
"EGR1_TBX21_TCAAAT40NCTG_YYI_NCGCCCACGCNACACCT_1_3",
17,
{
{380, 72, 259, 1, 1, 37, 702, 0, 49, 11, 381, 702, 5, 702, 9, 107, 32},
{160, 702, 39, 702, 702, 702, 252, 702, 40, 702, 36, 83, 702, 4, 702, 702, 99},
{74, 7, 702, 0, 0, 19, 14, 0, 702, 0, 269, 56, 0, 40, 10, 35, 11},
{88, 19, 148, 0, 5, 130, 8, 2, 49, 154, 16, 54, 3, 8, 5, 60, 702},
}
},
{
"EGR1_TBX21_TCAAAT40NCTG_YYI_NTCACACCTMCGCCCACGCN_2_3",
20,
{
{184, 65, 346, 806, 0, 859, 18, 109, 105, 351, 49, 402, 5, 4, 21, 786, 1, 421, 124, 292},
{153, 202, 770, 133, 864, 45, 864, 846, 275, 489, 847, 34, 863, 863, 842, 496, 864, 120, 779, 266},
{113, 27, 278, 194, 2, 27, 15, 60, 21, 24, 19, 763, 1, 5, 5, 17, 0, 742, 129, 160},
{414, 825, 52, 77, 5, 13, 8, 109, 797, 274, 60, 210, 1, 5, 159, 9, 2, 190, 185, 147},
}
},
{
"EGR1_TBX6_TCAAAT40NCTG_YAAII_NYNACACCYNNNNNNNCRCCCMCGCN_2_3",
26,
{
{241, 193, 424, 1469, 69, 1532, 107, 223, 222, 385, 369, 349, 456, 294, 331, 754, 52, 424, 10, 61, 26, 1060, 9, 361, 47, 879},
{533, 519, 686, 439, 1646, 240, 1640, 1546, 525, 612, 741, 742, 641, 634, 646, 752, 1621, 29, 1636, 1642, 1593, 587, 1648, 139, 1544, 208},
{360, 121, 441, 243, 52, 253, 65, 275, 89, 188, 209, 325, 318, 337, 170, 60, 10, 1141, 11, 86, 30, 14, 11, 1452, 63, 360},
{522, 1080, 106, 340, 130, 120, 81, 192, 1057, 471, 337, 240, 242, 391, 509, 90, 42, 173, 27, 13, 184, 34, 27, 189, 161, 210},
}
},
{
"EGR1_TEAD4_TGCTAA40NAACA_YJII_NCRCCCACRCAMATTCCN_2_3",
18,
{
{852, 145, 826, 43, 38, 77, 2035, 15, 572, 53, 2221, 666, 2329, 54, 639, 201, 74, 1084},
{1179, 2269, 36, 2339, 2343, 2204, 836, 2349, 79, 2297, 29, 1679, 41, 63, 82, 2295, 2164, 135},
{73, 20, 1406, 12, 10, 59, 69, 10, 1625, 71, 407, 41, 25, 16, 166, 68, 53, 304},
{245, 223, 231, 69, 10, 295, 55, 47, 250, 214, 42, 46, 95, 2332, 2129, 74, 578, 827},
}
},
{
"EHF_HT-SELEX_TCTTGA20NGTG_AG_NACCCGGAAGTA_2_3",
12,
{
{461, 895, 171, 125, 166, 2, 0, 942, 942, 197, 36, 708},
{175, 34, 1224, 1280, 1288, 1, 0, 4, 10, 29, 73, 119},
{143, 33, 221, 291, 16, 1458, 1464, 1, 9, 1329, 29, 330},
{304, 121, 146, 8, 7, 0, 0, 2, 4, 13, 1142, 224},
}
},
{
"ELF1_HOXA2_TTCATT40NTAT_YJI_NTAATTNNGGAAGYN_1_3",
15,
{
{20, 65, 292, 292, 132, 95, 115, 99, 0, 2, 292, 292, 102, 42, 85},
{74, 76, 70, 58, 22, 98, 28, 159, 2, 10, 15, 14, 20, 65, 40},
{115, 93, 142, 45, 66, 110, 143, 33, 292, 292, 7, 34, 292, 59, 114},
{82, 292, 56, 51, 292, 292, 6, 1, 6, 4, 21, 42, 14, 226, 53},
}
},
{
"ELF1_IRF8_TTACAA40NGGAG_YQIIII_NCCGGAAGYGAAACYN_1_3",
16,
{
{1207, 563, 574, 36, 789, 1615, 1615, 546, 9, 22, 1615, 1615, 1615, 53, 272, 791},
{149, 1615, 1615, 8, 9, 0, 8, 400, 756, 16, 46, 12, 11, 1615, 509, 208},
{163, 850, 97, 1615, 1615, 5, 1, 1615, 5, 1615, 27, 11, 15, 379, 47, 324},
{96, 114, 27, 5, 3, 123, 131, 288, 859, 12, 29, 147, 36, 64, 1105, 292},
}
},
{
"ELF1_RUNX2_TTACAA40NGGAG_YII_NMGGAWRTTGCGGTW_1_3",
15,
{
{89, 74, 3, 0, 271, 229, 61, 1, 42, 6, 21, 20, 18, 32, 86},
{62, 197, 0, 2, 0, 7, 12, 8, 22, 44, 271, 21, 14, 7, 87},
{110, 24, 271, 271, 13, 0, 210, 2, 35, 271, 85, 271, 271, 37, 15},
{10, 3, 2, 10, 26, 42, 9, 271, 271, 12, 68, 14, 24, 271, 185},
}
},
{
"ELF1_TBX21_TTCATT40NTAT_YYI_NAGGTGTNAYWTCCGGN_2_3",
17,
{
{799, 2104, 411, 44, 20, 43, 293, 88, 2361, 394, 691, 175, 118, 166, 107, 191, 394},
{254, 142, 329, 107, 253, 22, 563, 474, 23, 1431, 66, 91, 2373, 2365, 182, 756, 316},
{914, 741, 2213, 2389, 41, 2418, 276, 798, 228, 397, 266, 155, 248, 200, 2228, 2052, 999},
{455, 289, 366, 119, 2381, 30, 2155, 1062, 40, 802, 1669, 2366, 150, 162, 583, 561, 712},
}
},
{
"ELF1_TGIF2LX_TTCATT40NTAT_YVII_TGWCAGGAAGT_1_3",
11,
{
{39, 27, 102, 2, 162, 15, 13, 162, 162, 26, 25},
{20, 14, 4, 162, 57, 17, 37, 29, 66, 29, 51},
{35, 162, 14, 11, 21, 162, 162, 33, 49, 162, 85},
{162, 14, 60, 11, 0, 15, 27, 49, 79, 17, 162},
}
},
{
"ELF2_FOXD2_TTATGG40NCCA_YWI_NWANGYAAACACGGAARYN_2_3",
19,
{
{147, 372, 771, 432, 867, 149, 831, 852, 851, 21, 797, 290, 79, 72, 842, 826, 376, 127, 291},
{325, 69, 84, 162, 111, 311, 92, 32, 8, 830, 191, 785, 49, 47, 68, 56, 145, 239, 107},
{70, 20, 194, 81, 558, 25, 45, 18, 10, 26, 141, 47, 844, 839, 59, 13, 470, 74, 322},
{312, 474, 77, 180, 57, 530, 95, 39, 7, 133, 7, 38, 78, 29, 38, 112, 34, 598, 135},
}
},
{
"ELF2_HT-SELEX_TTAGCT40NCCT_KR_NACCCGGAAGTN_1_3",
12,
{
{1429, 4560, 3468, 1270, 607, 6, 12, 4560, 4560, 325, 201, 1527},
{1020, 840, 4560, 4560, 4560, 6, 0, 8, 0, 0, 823, 665},
{945, 812, 1236, 4122, 52, 4560, 4560, 5, 0, 4560, 194, 1701},
{1166, 1833, 2016, 0, 0, 0, 6, 0, 156, 0, 4560, 666},
}
},
{
"ELF2_IRF7_TTCTCC40NAGA_YAEIIII_NWCGAAASCGGAAGTN_2_3",
16,
{
{7422, 6481, 2075, 1856, 11081, 11540, 11142, 994, 1132, 119, 3264, 11671, 11280, 3790, 1440, 4237},
{952, 2757, 10234, 1825, 314, 193, 1382, 4560, 11547, 13, 11, 65, 57, 1000, 2033, 921},
{1945, 3375, 4493, 11407, 3269, 351, 954, 7044, 98, 11665, 11139, 199, 24, 10647, 320, 5438},
{1357, 4323, 2494, 1140, 481, 1370, 1306, 32, 244, 19, 40, 143, 531, 303, 10910, 1080},
}
},
{
"ELF2_ONECUT1_TTATGG40NCCA_YJII_ATCGATNNNCGGAARY_1_3",
16,
{
{1363, 15, 26, 842, 1363, 38, 832, 617, 188, 334, 14, 40, 1363, 1363, 624, 257},
{8, 5, 1363, 15, 15, 20, 83, 213, 753, 1363, 28, 15, 69, 86, 237, 496},
{61, 18, 4, 1363, 3, 6, 102, 222, 366, 51, 1363, 1363, 15, 11, 739, 174},
{24, 1363, 152, 9, 80, 1363, 347, 310, 56, 42, 37, 20, 271, 325, 52, 867},
}
},
{
"ELF2_TBX6_TTATGG40NCCA_YAAII_NYNACACCNNNNNNCGGAARN_1_3",
21,
{
{42, 38, 56, 195, 25, 195, 35, 59, 32, 47, 71, 115, 46, 38, 78, 3, 9, 195, 195, 59, 30},
{56, 67, 53, 59, 195, 33, 195, 195, 35, 59, 38, 19, 64, 97, 195, 6, 13, 8, 25, 48, 44},
{49, 27, 59, 61, 27, 38, 32, 95, 25, 42, 45, 27, 30, 59, 16, 195, 195, 10, 3, 136, 21},
{48, 128, 27, 68, 23, 18, 40, 60, 103, 47, 42, 34, 55, 2, 6, 10, 13, 18, 28, 9, 100},
}
},
{
"ELF2_TEAD4_TTCTCC40NAGA_YJII_NGGAATGCGGAARN_2_3",
14,
{
{11848, 10018, 2612, 30685, 33808, 629, 676, 1554, 1186, 1245, 32651, 30211, 8643, 5360},
{6679, 1976, 3726, 3067, 302, 3827, 2726, 33361, 919, 582, 1824, 2406, 4687, 7397},
{4778, 29481, 32208, 1360, 358, 1284, 33108, 398, 33955, 33891, 2222, 1914, 22696, 5555},
{10812, 2548, 1992, 6824, 1147, 32512, 864, 1132, 439, 731, 2386, 6274, 2765, 15805},
}
},
{
"ELF3_HT-SELEX_TACATC40NATA_KP_NATAACGGATGYN_1_3",
13,
{
{347, 2037, 112, 2037, 2037, 7, 4, 6, 2037, 0, 41, 44, 581},
{679, 11, 63, 37, 307, 2037, 4, 4, 12, 14, 11, 1583, 446},
{822, 24, 8, 486, 403, 0, 2037, 2037, 0, 5, 2037, 217, 638},
{190, 93, 2037, 14, 0, 0, 0, 6, 0, 2037, 6, 454, 372},
}
},
{
"ELF3_HT-SELEX_TACATC40NATA_KP_NATKGCGGATGYN_1_3",
13,
{
{245, 1714, 113, 403, 501, 0, 5, 0, 1714, 283, 0, 82, 443},
{781, 1, 7, 78, 4, 1714, 9, 1, 3, 14, 10, 1370, 430},
{554, 20, 36, 717, 1714, 0, 1714, 1714, 0, 0, 1714, 237, 564},
{135, 30, 1714, 997, 0, 0, 1, 3, 6, 1714, 0, 344, 277},
}
},
{
"ELF3_HT-SELEX_TACATC40NATA_KP_NATRCGGATGYN_1_3",
12,
{
{206, 1409, 375, 740, 3, 1, 7, 1409, 2143, 12, 55, 332},
{418, 0, 48, 20, 1409, 0, 0, 1, 10, 0, 1101, 362},
{293, 64, 90, 670, 0, 1409, 1409, 0, 8, 1409, 115, 522},
{491, 1061, 1409, 15, 0, 0, 11, 7, 1409, 0, 309, 193},
}
},
{
"ELF3_HT-SELEX_TATGTA40NTGT_KW_NTGTGCGGATGCN_1_3",
13,
{
{54, 12, 9, 0, 58, 0, 0, 0, 302, 0, 7, 3, 84},
{97, 17, 2, 2, 3, 302, 1, 1, 0, 0, 0, 302, 75},
{112, 47, 302, 0, 302, 1, 302, 302, 1, 0, 302, 25, 120},
{40, 302, 8, 302, 0, 0, 0, 0, 0, 302, 1, 84, 23},
}
},
{
"ELF4_FOXA1_TAGCCC40NCATA_YWII_NRYAAACAMGGAWRN_1_3",
15,
{
{32, 37, 10, 98, 98, 98, 9, 98, 38, 0, 8, 98, 77, 35, 17},
{12, 17, 40, 30, 42, 17, 98, 42, 61, 5, 9, 6, 10, 17, 19},
{18, 62, 19, 31, 15, 20, 15, 33, 19, 98, 98, 8, 2, 63, 15},
{36, 7, 58, 27, 29, 26, 72, 6, 13, 7, 6, 18, 21, 15, 47},
}
},
{
"ELF4_HOXB2_TCTAGA40NCGA_YUI_NTMATTANNMGGAAGTN_1_3",
17,
{
{24, 67, 141, 193, 30, 21, 193, 16, 22, 69, 0, 0, 193, 193, 32, 10, 57},
{77, 22, 53, 18, 11, 25, 0, 26, 125, 124, 2, 2, 5, 0, 8, 32, 30},
{78, 25, 37, 47, 20, 96, 20, 72, 45, 13, 193, 193, 0, 34, 193, 20, 94},
{14, 193, 8, 4, 193, 193, 26, 79, 1, 1, 0, 1, 0, 5, 0, 193, 12},
}
},
{
"ELF4_HOXB5_TCTAGA40NCGA_YVIII_NMGGAAGNWAATTRN_1_3",
15,
{
{14, 23, 11, 5, 60, 60, 14, 4, 27, 60, 60, 14, 22, 33, 13},
{22, 37, 6, 3, 4, 13, 6, 13, 20, 27, 9, 10, 22, 3, 20},
{20, 4, 60, 60, 4, 8, 60, 14, 16, 38, 19, 33, 67, 28, 15},
{4, 4, 4, 7, 4, 6, 1, 29, 34, 16, 22, 60, 60, 8, 13},
}
},
{
"ELF4_POU2F2_TAGCCC40NCATA_YAAIIII_NCGGAWATGCWAATN_1_3",
15,
{
{60, 159, 30, 29, 237, 74, 237, 2, 9, 12, 140, 237, 237, 33, 34},
{71, 237, 24, 31, 12, 15, 1, 10, 8, 237, 1, 7, 3, 18, 55},
{78, 68, 237, 237, 14, 1, 15, 3, 237, 40, 7, 24, 9, 15, 54},
{29, 42, 23, 24, 33, 163, 7, 237, 15, 59, 98, 25, 16, 237, 95},
}
},
{
"ELF4_TBX21_TCTAGA40NCGA_YYI_NAGGTGTKANNNNGGAAGTN_1_3",
20,
{
{47, 132, 13, 5, 4, 0, 28, 8, 132, 71, 39, 26, 32, 6, 5, 132, 132, 29, 37, 28},
{12, 6, 14, 6, 17, 0, 34, 14, 4, 9, 19, 26, 57, 6, 6, 11, 8, 13, 47, 17},
{52, 33, 132, 132, 5, 132, 32, 100, 29, 28, 53, 60, 34, 132, 132, 5, 19, 132, 58, 70},
{21, 15, 15, 5, 132, 5, 132, 32, 9, 24, 21, 20, 9, 1, 6, 18, 29, 6, 132, 17},
}
},
{
"ELF4_TBX4_TCTAGA40NCGA_YWII_MGGAAGNNNRGGTGTNR_1_3",
17,
{
{77, 7, 9, 217, 217, 33, 22, 34, 55, 160, 49, 17, 23, 9, 80, 20, 113},
{140, 5, 11, 14, 14, 21, 33, 23, 15, 15, 36, 10, 35, 5, 77, 55, 24},
{53, 217, 217, 15, 27, 217, 89, 101, 113, 57, 217, 217, 42, 217, 102, 98, 104},
{19, 7, 11, 19, 34, 6, 73, 59, 33, 36, 43, 16, 217, 12, 217, 43, 28},
}
},
{
"ELF4_TGIF2LX_TCTAGA40NCGA_YVII_NMGGAAGTGWCAN_1_3",
13,
{
{154, 293, 28, 23, 881, 881, 208, 28, 102, 452, 97, 881, 193},
{363, 587, 18, 32, 37, 50, 109, 81, 53, 62, 881, 73, 160},
{295, 96, 881, 881, 32, 56, 881, 28, 881, 94, 149, 368, 364},
{69, 16, 19, 39, 36, 92, 28, 881, 25, 429, 91, 109, 163},
}
},
{
"ELF5_OTP_TGACCG40NTGCT_YPIII_MGGAARYNNNTAATTR_1_3",
16,
{
{326, 23, 9, 652, 652, 174, 88, 245, 215, 101, 86, 652, 652, 27, 69, 464},
{326, 27, 35, 27, 38, 48, 132, 121, 139, 187, 315, 122, 12, 33, 125, 30},
{81, 652, 652, 17, 16, 478, 61, 170, 225, 141, 33, 82, 19, 38, 112, 188},
{16, 34, 51, 50, 111, 26, 520, 116, 73, 223, 652, 70, 28, 652, 652, 89},
}
},
{
"ELK1_EOMES_CAP-SELEX_TGAGTC40NAAC_AAA_RGGTGNGANNNNNNNNTNNCACCGGAAGY_2_2",
29,
{
{852, 760, 106, 62, 26, 281, 313, 1439, 510, 468, 385, 211, 547, 346, 213, 429, 248, 299, 552, 35, 1474, 121, 330, 1, 0, 1530, 1394, 493, 237},
{448, 428, 266, 756, 3, 460, 681, 109, 353, 215, 315, 402, 199, 306, 262, 216, 507, 527, 166, 1476, 22, 1491, 1492, 1, 0, 12, 79, 353, 628},
{566, 1352, 1464, 110, 1530, 209, 1347, 644, 536, 489, 449, 373, 469, 584, 561, 565, 237, 536, 525, 34, 940, 310, 24, 1530, 1530, 1, 0, 1347, 295},
{247, 465, 117, 1408, 19, 580, 778, 232, 131, 357, 381, 543, 316, 293, 494, 320, 1431, 168, 287, 74, 4, 74, 0, 0, 1, 31, 470, 26, 857},
}
},
{
"ELK1_EOMES_CAP-SELEX_TGAGTC40NAAC_AAA_RSCGGAANNAGGYGYNA_1_2",
17,
{
{232, 28, 25, 1, 1, 386, 386, 13, 8, 386, 105, 30, 22, 41, 59, 59, 386},
{16, 286, 386, 0, 1, 0, 1, 55, 62, 76, 103, 55, 128, 7, 155, 88, 33},
{154, 100, 7, 386, 386, 9, 8, 318, 21, 275, 386, 386, 19, 386, 75, 157, 101},
{33, 14, 5, 1, 3, 1, 14, 0, 294, 72, 106, 48, 258, 16, 231, 82, 43},
}
},
{
"ELK1_EOMES_CAP-SELEX_TGAGTC40NAAC_AAA_TNRCACCGGAAGN_1_2",
13,
{
{1266, 2443, 5841, 693, 9374, 455, 1022, 19, 0, 9374, 9374, 2594, 938},
{2514, 4353, 875, 9374, 135, 9374, 9374, 0, 12, 27, 306, 2124, 2544},
{1422, 1780, 3533, 768, 3140, 780, 47, 9374, 9374, 5, 20, 9374, 1610},
{9374, 798, 1433, 552, 152, 98, 12, 8, 45, 106, 2233, 380, 4281},
}
},
{
"ELK1_EVX1_CAP-SELEX_TGGAAT40NAAT_AAD_RSCGGWANNNNYMATTA_1_3",
17,
{
{705, 218, 309, 94, 76, 697, 1132, 972, 122, 200, 379, 133, 614, 1132, 42, 112, 1132},
{219, 752, 1132, 12, 36, 40, 39, 18, 108, 172, 145, 424, 518, 112, 34, 197, 64},
{427, 380, 59, 1132, 1132, 7, 59, 119, 61, 484, 397, 174, 111, 254, 0, 78, 82},
{279, 170, 44, 0, 80, 435, 49, 23, 841, 277, 212, 708, 130, 81, 1132, 1132, 162},
}
},
{
"ELK1_FOXD2_TACTCT40NAAC_YWI_NCCGGAWGTTTAYNTWN_2_3",
17,
{
{528, 329, 237, 123, 231, 1106, 380, 47, 6, 83, 259, 871, 22, 147, 45, 826, 499},
{148, 908, 1054, 148, 156, 78, 13, 3, 56, 22, 30, 39, 528, 124, 231, 17, 54},
{297, 479, 223, 1115, 1079, 101, 1, 1127, 10, 97, 271, 712, 62, 232, 44, 43, 462},
{159, 233, 173, 179, 224, 193, 752, 2, 1119, 1109, 1064, 321, 597, 630, 1056, 304, 118},
}
},
{
"ELK1_FOXI1_CAP-SELEX_TAGTCA40NTCT_AAA_RSCGGAANNRTMAAYAN_1_3",
17,
{
{4184, 278, 681, 16, 0, 5129, 5129, 1351, 146, 2269, 545, 3108, 5129, 5129, 10, 5129, 718},
{160, 3473, 5129, 98, 28, 13, 0, 457, 1105, 40, 428, 2021, 788, 66, 3868, 104, 1187},
{945, 1656, 14, 5129, 5129, 0, 0, 3305, 24, 2860, 260, 0, 20, 479, 0, 84, 1486},
{802, 237, 9, 1, 10, 32, 193, 16, 3854, 58, 5129, 12, 456, 127, 1260, 493, 1737},
}
},
{
"ELK1_FOXI1_CAP-SELEX_TAGTCA40NTCT_AAA_RSCGGAANRWMAACAN_1_3",
16,
{
{512, 116, 0, 0, 176, 1043, 1043, 14, 183, 304, 672, 1043, 1043, 0, 1043, 251},
{0, 793, 1043, 0, 0, 4, 0, 252, 607, 5, 371, 32, 13, 1043, 18, 2},
{531, 251, 0, 1043, 1043, 0, 4, 741, 860, 17, 0, 22, 528, 0, 1, 340},
{10, 0, 7, 23, 0, 36, 35, 36, 18, 739, 9, 0, 0, 170, 211, 450},
}
},
{
"ELK1_HOXA3_CAP-SELEX_TCTGTG40NAGA_AAA_NCCGGWNNNNNNNNNNNSCATTAN_1_2",
24,
{
{525, 66, 94, 12, 0, 453, 663, 655, 26, 76, 227, 138, 356, 60, 142, 429, 132, 180, 369, 795, 32, 73, 795, 194},
{22, 795, 795, 21, 28, 28, 10, 31, 169, 46, 86, 135, 78, 213, 310, 76, 428, 502, 795, 78, 58, 186, 60, 341},
{125, 139, 11, 795, 795, 0, 38, 69, 69, 269, 426, 260, 139, 84, 58, 60, 101, 293, 337, 229, 32, 66, 96, 174},
{123, 9, 4, 21, 0, 342, 84, 39, 531, 403, 56, 263, 222, 439, 285, 230, 135, 336, 170, 58, 795, 795, 199, 86},
}
},
{
"ELK1_HT-SELEX_TCGGAA20NAGT_AG_ACCGGAAGTN_1_2",
10,
{
{6600, 892, 357, 0, 0, 6600, 6600, 1280, 514, 2118},
{878, 6600, 6600, 8, 0, 13, 105, 592, 1609, 1014},
{1952, 788, 17, 6600, 6600, 0, 5, 6600, 442, 2023},
{1632, 274, 0, 0, 20, 37, 869, 110, 6600, 1445},
}
},
{
"ELK1_HT-SELEX_TGAGTG20NTGA_AG_NACTTCCGSCGGAARMN_2_3",
17,
{
{680, 2650, 5, 237, 1, 1, 0, 8, 4, 31, 15, 8, 2887, 2844, 896, 293, 848},
{1305, 92, 3802, 0, 5, 4004, 3945, 19, 1983, 4137, 22, 22, 17, 38, 458, 1830, 633},
{748, 249, 227, 18, 0, 0, 0, 4152, 2130, 13, 4124, 4196, 36, 17, 2683, 334, 1410},
{885, 28, 198, 3595, 3651, 3, 2, 24, 4, 73, 10, 9, 8, 270, 38, 2421, 674},
}
},
{
"ELK1_IRF8_TCCTTG40NTGGC_YQIIII_NRYTTCCGGNNCGAAACYN_2_3",
19,
{
{1692, 6683, 201, 2523, 301, 27, 19, 22, 1543, 4019, 3256, 325, 172, 10021, 9977, 10076, 326, 630, 3173},
{5384, 1196, 7830, 106, 79, 10171, 10171, 117, 1393, 455, 923, 9080, 55, 311, 101, 121, 9661, 4818, 1488},
{940, 3142, 632, 248, 43, 17, 37, 9961, 7470, 78, 1696, 415, 10169, 228, 309, 98, 2312, 636, 3964},
{2162, 651, 2106, 9195, 10152, 24, 17, 574, 4006, 5627, 4303, 2659, 43, 179, 848, 186, 258, 5122, 1553},
}
},
{
"ELK1_IRF8_TCCTTG40NTGGC_YQIIII_NYGAAASYGAAACCGGAWGYN_2_3",
21,
{
{460, 157, 140, 2192, 2161, 2194, 219, 30, 124, 2125, 2091, 2043, 26, 64, 97, 217, 2167, 1832, 688, 225, 733},
{843, 1636, 140, 75, 42, 17, 1080, 939, 11, 104, 23, 11, 2140, 2182, 65, 107, 57, 54, 1076, 771, 285},
{512, 415, 2180, 629, 63, 175, 1000, 72, 2192, 24, 17, 8, 192, 24, 2200, 2176, 53, 149, 1572, 276, 759},
{389, 466, 38, 264, 237, 92, 258, 1204, 2, 11, 700, 184, 38, 94, 44, 92, 142, 361, 189, 1385, 427},
}
},
{
"ELK1_ISX_TACTCT40NAAC_YUIIII_NCGGAWGNNNYAATTAN_1_3",
17,
{
{50, 64, 5, 2, 268, 201, 87, 38, 64, 33, 22, 268, 268, 6, 26, 268, 58},
{106, 268, 6, 3, 7, 16, 82, 73, 39, 84, 147, 65, 42, 3, 54, 14, 55},
{79, 19, 268, 268, 12, 10, 268, 41, 125, 99, 23, 34, 10, 4, 23, 87, 108},
{33, 13, 3, 6, 20, 67, 25, 115, 39, 51, 120, 45, 7, 268, 268, 51, 46},
}
},
{
"ELK1_ONECUT1_TACTCT40NAAC_YJII_NCGGAASNGATCGATN_1_3",
16,
{
{237, 335, 46, 18, 1072, 1072, 215, 151, 389, 1072, 5, 2, 293, 1072, 59, 313},
{298, 1072, 20, 35, 26, 121, 554, 319, 103, 32, 2, 1072, 22, 2, 10, 238},
{401, 120, 1072, 1072, 92, 47, 518, 419, 1072, 408, 3, 5, 1072, 10, 11, 356},
{137, 112, 13, 26, 91, 387, 93, 183, 84, 42, 1072, 7, 27, 33, 1072, 165},
}
},
{
"ELK1_ONECUT2_CAP-SELEX_TCCAGG40NTAG_AAA_RSCGGAASNGRTCGATAN_2_2",
18,
{
{468, 126, 44, 0, 4, 773, 781, 20, 94, 71, 589, 33, 29, 164, 769, 91, 560, 240},
{92, 610, 776, 2, 11, 4, 4, 448, 439, 25, 35, 15, 781, 38, 15, 31, 183, 278},
{272, 118, 26, 785, 785, 5, 7, 335, 134, 769, 174, 20, 33, 733, 64, 20, 249, 144},
{78, 9, 4, 5, 9, 25, 37, 9, 117, 27, 30, 785, 25, 43, 55, 760, 134, 122},
}
},
{
"ELK1_RUNX2_TCCTTG40NTGGC_YII_NCCGGAAGTTGCGGTTN_2_3",
17,
{
{396, 187, 97, 1, 0, 930, 930, 358, 20, 156, 89, 85, 100, 71, 65, 159, 530},
{100, 802, 842, 1, 61, 7, 15, 248, 190, 65, 164, 750, 45, 150, 94, 209, 70},
{346, 228, 41, 930, 930, 4, 10, 725, 20, 188, 923, 129, 915, 924, 114, 329, 83},
{89, 126, 6, 2, 22, 13, 282, 45, 924, 856, 40, 403, 95, 71, 909, 819, 247},
}
},
{
"ELK1_SOX11_TCCTTG40NTGGC_YUIII_NCCGGAACAAWRN_1_3",
13,
{
{599, 608, 273, 133, 152, 1592, 1592, 99, 1592, 1592, 701, 703, 268},
{128, 1592, 1592, 214, 44, 145, 0, 1592, 162, 365, 377, 252, 498},
{355, 656, 85, 1592, 1592, 103, 0, 291, 141, 285, 122, 890, 552},
{511, 252, 64, 103, 507, 141, 59, 44, 461, 232, 892, 220, 274},
}
},
{
"ELK1_SREBF2_CAP-SELEX_TCTTTG40NACT_AAA_RSCGGAANTSRCGTGA_1_2",
16,
{
{533, 175, 13, 3, 0, 973, 973, 122, 12, 74, 436, 30, 51, 88, 51, 973},
{53, 779, 973, 17, 12, 10, 11, 2, 30, 481, 10, 973, 68, 127, 48, 37},
{439, 193, 15, 973, 973, 1, 8, 848, 15, 492, 537, 114, 973, 31, 973, 86},
{290, 50, 59, 0, 34, 31, 204, 0, 973, 82, 10, 113, 5, 973, 45, 186},
}
},
{
"ELK1_TBX21_TACTCT40NAAC_YYI_NAGGTGTGAMCGGAAGTN_2_3",
18,
{
{245, 706, 126, 21, 14, 8, 94, 84, 803, 411, 119, 30, 39, 797, 764, 116, 59, 151},
{84, 33, 94, 14, 61, 5, 157, 134, 10, 357, 792, 19, 45, 41, 48, 53, 147, 75},
{367, 263, 719, 805, 22, 810, 120, 703, 71, 104, 81, 808, 802, 61, 123, 783, 155, 432},
{115, 93, 105, 31, 797, 18, 722, 215, 13, 70, 37, 60, 41, 51, 183, 61, 733, 153},
}
},
{
"ELK1_TCF7L1_TCCTTG40NTGGC_YAFII_NCCGGANNNNNATCAAA_1_3",
17,
{
{35, 10, 5, 0, 6, 50, 35, 20, 0, 21, 2, 50, 37, 6, 50, 50, 50},
{0, 50, 50, 0, 4, 9, 3, 17, 3, 7, 26, 17, 19, 50, 20, 1, 26},
{0, 0, 0, 50, 50, 8, 2, 14, 3, 7, 12, 11, 20, 0, 21, 14, 12},
{16, 8, 0, 3, 20, 11, 10, 0, 44, 14, 9, 30, 50, 20, 21, 10, 7},
}
},
{
"ELK3_GCM1_TGGTAT40NTGA_YACII_NRTGNGGGCGGAAGTN_2_3",
16,
{
{289, 856, 154, 667, 180, 135, 26, 12, 100, 102, 60, 1563, 1397, 370, 267, 356},
{346, 328, 183, 257, 734, 70, 11, 63, 1576, 53, 126, 203, 202, 210, 711, 194},
{627, 668, 296, 1363, 322, 1570, 1609, 1606, 160, 1600, 1596, 333, 385, 1496, 871, 776},
{351, 120, 1508, 29, 377, 143, 30, 9, 333, 105, 141, 379, 850, 132, 1255, 286},
}
},
{
"ELK3_HOXA2_TGGTAT40NTGA_YJI_NTAATTRNNNCGGAARTN_1_3",
18,
{
{7, 16, 208, 208, 13, 32, 186, 25, 118, 7, 17, 2, 2, 208, 208, 120, 26, 39},
{76, 35, 16, 16, 20, 34, 20, 142, 19, 173, 208, 8, 1, 3, 1, 24, 59, 33},
{26, 17, 50, 25, 16, 61, 22, 24, 39, 24, 1, 208, 208, 2, 8, 88, 22, 86},
{99, 208, 12, 27, 208, 208, 23, 17, 32, 4, 6, 3, 12, 52, 26, 27, 208, 50},
}
},
{
"ELK3_HOXB2_TGGTAT40NTGA_YUI_NTAATTANNNNCGGAAGTN_2_3",
19,
{
{92, 115, 851, 859, 27, 90, 961, 94, 558, 512, 83, 18, 13, 5, 1038, 1032, 75, 52, 193},
{385, 101, 516, 63, 120, 174, 23, 771, 101, 15, 739, 1036, 12, 14, 9, 24, 68, 178, 38},
{310, 205, 427, 370, 161, 153, 318, 52, 273, 219, 206, 12, 1036, 1035, 10, 11, 1009, 49, 615},
{251, 1034, 91, 216, 1002, 997, 574, 121, 106, 292, 10, 29, 7, 26, 73, 43, 70, 988, 192},
}
},
{
"ELK3_HT-SELEX_TCCCTG40NGTA_KS_NTCGTAAATGCN_1_2",
12,
{
{22, 44, 0, 0, 10, 264, 264, 264, 0, 79, 35, 152},
{124, 52, 264, 0, 6, 3, 6, 0, 44, 55, 264, 53},
{92, 21, 0, 264, 76, 8, 5, 0, 23, 264, 28, 24},
{26, 264, 5, 0, 264, 6, 0, 0, 264, 29, 34, 35},
}
},
{
"EMX1_HT-SELEX_TCGCAT30NACT_AI_YMATTARYTAATKR_1_3",
14,
{
{186, 1120, 1591, 12, 88, 1591, 728, 156, 192, 1591, 1591, 106, 203, 1112},
{629, 471, 73, 40, 91, 15, 288, 1039, 46, 13, 13, 44, 115, 63},
{84, 100, 28, 23, 30, 34, 863, 228, 33, 65, 23, 76, 572, 479},
{962, 135, 69, 1591, 1591, 116, 104, 552, 1591, 42, 8, 1591, 1019, 129},
}
},
{
"EN1_HT-SELEX_TATATA40NGCT_KR_NYAATTAN_1_4",
8,
{
{470, 0, 4955, 4955, 0, 0, 4955, 803},
{1684, 2935, 0, 0, 0, 702, 0, 1538},
{2043, 4, 395, 0, 0, 176, 69, 1982},
{758, 2020, 0, 0, 4955, 4955, 0, 632},
}
},
{
"EN1_HT-SELEX_TGACCT20NCCA_W_TAATTRSNYAATTA_2_4",
14,
{
{35, 317, 345, 51, 55, 192, 37, 79, 19, 348, 364, 41, 72, 348},
{46, 23, 16, 60, 57, 21, 263, 114, 230, 111, 72, 61, 51, 21},
{34, 113, 54, 107, 132, 233, 257, 117, 23, 75, 62, 40, 67, 80},
{434, 95, 45, 428, 411, 20, 2, 137, 243, 40, 62, 421, 395, 56},
}
},
{
"EN2_SIX6_TTACTT40NGTAT_YVI_NGGTATAAGTAN_1_3",
12,
{
{46, 84, 26, 8, 294, 0, 294, 294, 17, 43, 294, 84},
{82, 136, 8, 11, 0, 13, 26, 52, 14, 49, 177, 68},
{84, 294, 294, 6, 57, 0, 15, 37, 294, 84, 176, 90},
{82, 138, 3, 294, 1, 294, 57, 29, 9, 294, 178, 52},
}
},
{
"EOMES_HT-SELEX_TGTAAA30NAAG_AI_NAGGTGTGAAAWN_1_3",
13,
{
{4526, 9832, 1775, 23, 19, 9, 495, 210, 9832, 9832, 9832, 5649, 2501},
{911, 158, 1004, 92, 600, 8, 1540, 550, 28, 1956, 4337, 1960, 2577},
{2274, 1259, 9832, 9832, 50, 9832, 98, 9832, 99, 1022, 2941, 1966, 1954},
{2122, 653, 1305, 94, 9832, 3, 9832, 980, 24, 3351, 3781, 4183, 2800},
}
},
{
"EOMES_HT-SELEX_TGTAAA30NAAG_AI_TCACACCTNNNNAGGTGTGA_2_3",
20,
{
{103, 980, 2071, 1, 2155, 88, 540, 425, 720, 588, 661, 977, 2078, 730, 75, 26, 5, 303, 190, 2257},
{154, 2147, 39, 2467, 28, 2419, 2160, 674, 476, 769, 552, 249, 165, 709, 139, 730, 13, 778, 377, 30},
{67, 615, 566, 6, 344, 99, 628, 203, 449, 672, 711, 814, 547, 2631, 3026, 73, 3029, 81, 2839, 130},
{2950, 177, 198, 18, 2, 41, 633, 2723, 1002, 624, 744, 576, 366, 714, 128, 2682, 3, 2783, 658, 56},
}
},
{
"EOMES_RUNX2_TAGAAA40NCAG_YII_NYMACACCNNNACCGCMM_1_3",
18,
{
{3, 6, 45, 57, 5, 57, 7, 12, 6, 6, 9, 57, 8, 12, 28, 9, 48, 49},
{5, 10, 12, 14, 57, 16, 57, 57, 35, 11, 5, 22, 57, 57, 34, 57, 9, 8},
{13, 2, 4, 6, 1, 5, 2, 7, 1, 3, 41, 16, 12, 2, 57, 4, 6, 13},
{36, 47, 1, 7, 1, 3, 1, 1, 15, 37, 2, 14, 7, 12, 11, 3, 7, 5},
}
},
{
"EOMES_TEAD4_TAGAAA40NCAG_YJII_AGGYGTGANATTCC_2_3",
14,
{
{447, 235, 50, 16, 41, 163, 102, 499, 205, 502, 69, 179, 92, 118},
{117, 243, 116, 149, 27, 271, 194, 10, 211, 46, 31, 55, 479, 476},
{217, 412, 491, 19, 504, 135, 459, 114, 81, 50, 40, 117, 134, 92},
{211, 322, 76, 360, 35, 420, 176, 19, 12, 42, 501, 475, 112, 240},
}
},
{
"ERF_CLOCK_CAP-SELEX_TCCAGA40NGTA_AAC_CACGTGNNNNNSRGGAARNN_1_3b0",
20,
{
{4, 38, 0, 0, 2, 0, 4, 7, 5, 3, 22, 6, 31, 0, 1, 38, 38, 15, 4, 11},
{38, 1, 38, 0, 3, 0, 4, 15, 12, 5, 0, 26, 82, 0, 2, 0, 1, 0, 12, 17},
{0, 0, 0, 38, 3, 38, 14, 4, 8, 27, 14, 12, 6, 38, 38, 3, 1, 22, 8, 6},
{0, 0, 11, 1, 38, 4, 14, 11, 13, 3, 2, 1, 3, 0, 0, 0, 13, 2, 13, 4},
}
},
{
"ERF_FOXI1_CAP-SELEX_TAGTCA40NTCT_AAC_TGTTKMCGGAWRN_1_2",
13,
{
{183, 452, 97, 196, 84, 509, 77, 2, 59, 954, 697, 314, 73},
{189, 48, 180, 88, 90, 445, 954, 24, 79, 130, 41, 76, 205},
{326, 954, 97, 317, 338, 122, 20, 954, 954, 99, 60, 640, 237},
{954, 96, 954, 954, 616, 22, 7, 20, 108, 195, 257, 80, 439},
}
},
{
"ERF_HES7_CAP-SELEX_TGTGAA40NTAC_AAC_NCCGGAANNNNNNCACGYGNN_1_3b1",
21,
{
{97, 41, 47, 0, 0, 217, 217, 52, 21, 51, 46, 5, 85, 4, 217, 7, 23, 5, 12, 18, 44},
{41, 217, 217, 2, 0, 1, 5, 28, 56, 35, 84, 33, 16, 217, 15, 217, 7, 79, 18, 85, 114},
{58, 36, 3, 217, 217, 2, 9, 129, 26, 84, 42, 173, 90, 1, 44, 15, 217, 13, 217, 66, 28},
{20, 13, 0, 2, 5, 6, 59, 7, 114, 47, 45, 5, 25, 4, 19, 0, 45, 137, 23, 47, 32},
}
},
{
"ERF_HES7_CAP-SELEX_TGTGAA40NTAC_AAC_NNCACGTGNNNNCCGGAANN_1_3b1",
20,
{
{18, 13, 7, 122, 3, 6, 15, 5, 5, 15, 22, 47, 23, 34, 2, 9, 122, 122, 21, 18},
{17, 22, 122, 14, 122, 5, 68, 0, 86, 34, 44, 17, 122, 122, 0, 0, 0, 19, 9, 26},
{34, 34, 7, 24, 0, 122, 2, 122, 16, 16, 31, 28, 45, 1, 122, 122, 11, 14, 93, 8},
{53, 53, 0, 8, 0, 5, 122, 0, 15, 56, 24, 29, 26, 1, 2, 2, 7, 38, 0, 70},
}
},
{
"ERF_HES7_CAP-SELEX_TGTGAA40NTAC_AAC_NNCACGTGNNNNNCCGGAANN_1_3b1",
21,
{
{21, 50, 2, 130, 18, 0, 11, 3, 9, 11, 39, 23, 62, 17, 17, 0, 0, 130, 130, 48, 11},
{14, 34, 130, 3, 130, 2, 46, 3, 32, 42, 26, 20, 38, 130, 130, 0, 0, 2, 24, 7, 48},
{68, 35, 15, 28, 9, 130, 2, 130, 57, 14, 44, 50, 15, 75, 0, 130, 130, 5, 2, 66, 14},
{26, 10, 5, 24, 5, 0, 130, 0, 32, 63, 19, 36, 14, 0, 0, 9, 0, 0, 30, 8, 55},
}
},
{
"ERF_HOXA3_CAP-SELEX_TCTGTG40NAGA_AAC_RSCGGAWNNNNNNNYMATTA_1_3",
20,
{
{504, 179, 60, 0, 0, 628, 451, 230, 47, 204, 158, 260, 166, 132, 232, 280, 628, 8, 65, 628},
{71, 426, 628, 0, 0, 7, 66, 46, 165, 124, 130, 116, 129, 134, 336, 348, 185, 34, 83, 50},
{124, 202, 13, 628, 628, 0, 0, 338, 100, 160, 201, 115, 199, 242, 101, 62, 119, 18, 13, 64},
{86, 0, 2, 0, 5, 0, 177, 13, 317, 139, 138, 137, 134, 121, 292, 83, 95, 628, 628, 165},
}
},
{
"ERF_HOXB13_CAP-SELEX_TGCGAC40NGGT_AAC_NNMGGAARNNRTAAAN_1_2",
16,
{
{741, 450, 545, 19, 28, 2141, 2141, 845, 69, 619, 1067, 21, 2141, 2141, 2141, 696},
{427, 960, 1597, 4, 0, 49, 284, 193, 795, 634, 94, 175, 213, 18, 463, 501},
{656, 484, 249, 2141, 2141, 28, 84, 1296, 93, 335, 1074, 98, 355, 86, 284, 503},
{316, 247, 35, 7, 36, 41, 725, 37, 1184, 554, 287, 2141, 1253, 294, 428, 441},
}
},
{
"ERF_NHLH1_CAP-SELEX_TCTCGT40NGCC_AAC_NNCAGCTGCCGGAWRYN_2_3",
17,
{
{156, 0, 5, 324, 1, 26, 10, 1, 0, 12, 27, 4, 324, 241, 113, 0, 105},
{81, 14, 317, 0, 11, 301, 20, 12, 316, 327, 0, 10, 21, 0, 3, 108, 82},
{81, 290, 14, 0, 288, 2, 13, 317, 6, 11, 325, 313, 3, 11, 176, 16, 74},
{7, 21, 18, 0, 28, 8, 324, 15, 8, 1, 7, 26, 12, 84, 40, 210, 65},
}
},
{
"ERF_PITX1_CAP-SELEX_TCGAGC40NAAT_AAC_NSCGGANNNNNGGMTTA_1_3b0",
17,
{
{36, 24, 42, 5, 3, 99, 55, 18, 12, 27, 21, 64, 31, 62, 1, 26, 99},
{13, 68, 99, 7, 2, 5, 4, 9, 34, 17, 20, 21, 15, 37, 13, 18, 21},
{27, 31, 28, 99, 99, 11, 4, 68, 17, 30, 34, 99, 99, 16, 8, 10, 18},
{23, 20, 15, 0, 7, 11, 37, 4, 35, 25, 24, 27, 13, 19, 99, 99, 33},
}
},
{
"ERF_PITX1_CAP-SELEX_TCGAGC40NAAT_AAC_NSCGGANNNNNNGGMTTA_1_3b0",
18,
{
{33, 18, 34, 0, 2, 133, 79, 35, 26, 35, 42, 25, 47, 26, 80, 14, 33, 133},
{15, 73, 133, 0, 3, 12, 6, 8, 34, 30, 21, 22, 32, 10, 53, 11, 26, 13},
{52, 60, 22, 133, 133, 10, 5, 76, 32, 36, 52, 53, 133, 133, 13, 7, 8, 14},
{34, 9, 10, 9, 6, 6, 43, 14, 42, 32, 17, 34, 33, 35, 20, 133, 133, 37},
}
},
{
"ERF_SREBF2_CAP-SELEX_TCTTTG40NACT_AAC_NNCACGTGACMGGAARNN_1_3u",
18,
{
{93, 1, 3, 138, 0, 0, 0, 3, 138, 1, 45, 0, 2, 138, 138, 32, 2, 42},
{9, 3, 138, 7, 138, 10, 1, 6, 10, 138, 93, 1, 10, 0, 9, 13, 7, 34},
{37, 3, 0, 12, 17, 138, 0, 138, 3, 5, 1, 138, 138, 3, 1, 106, 55, 56},
{0, 131, 2, 1, 2, 0, 138, 0, 5, 12, 2, 2, 6, 11, 20, 9, 74, 7},
}
},
{
"ERF_SREBF2_CAP-SELEX_TCTTTG40NACT_AAC_NSCGGAARNCACGTGNN_1_2",
17,
{
{73, 93, 58, 5, 2, 373, 373, 227, 4, 37, 373, 0, 0, 30, 0, 299, 7},
{99, 211, 373, 7, 15, 7, 61, 0, 4, 373, 2, 373, 96, 10, 0, 0, 111},
{122, 162, 1, 373, 373, 0, 0, 146, 13, 7, 4, 5, 373, 8, 373, 24, 8},
{78, 17, 34, 0, 14, 31, 73, 1, 352, 12, 1, 15, 5, 373, 10, 50, 246},
}
},
{
"ERG_FOXO1_TAGGAC40NCGGT_YIII_NMGGAAATAAYAN_2_3",
13,
{
{129, 173, 0, 0, 550, 568, 524, 36, 493, 511, 26, 520, 167},
{367, 388, 74, 38, 69, 112, 33, 397, 131, 172, 387, 90, 148},
{41, 18, 540, 544, 80, 0, 258, 0, 353, 213, 56, 169, 114},
{31, 9, 0, 91, 0, 0, 0, 452, 4, 54, 173, 39, 138},
}
},
{
"ERG_HT-SELEX_TAGAGC40NTAG_KT_NACCGGATATCCGGTN_1_2",
16,
{
{523, 1681, 229, 175, 2, 1, 1681, 825, 1681, 0, 6, 1, 2, 58, 384, 333},
{350, 170, 1681, 1681, 4, 2, 0, 124, 0, 1, 1681, 1681, 11, 195, 504, 488},
{460, 514, 221, 13, 1681, 1681, 1, 0, 118, 1, 0, 4, 1681, 1681, 146, 339},
{348, 358, 57, 0, 1, 3, 0, 1681, 805, 1681, 0, 2, 203, 203, 1681, 521},
}
},
{
"ERG_TBX6_TGAATG40NTAG_YAAII_RSMGGAARYNNNRGGTGTNRN_2_3",
21,
{
{1315, 386, 641, 18, 11, 2805, 2515, 831, 187, 560, 612, 755, 1819, 377, 0, 11, 6, 381, 158, 1948, 1017},
{197, 1646, 2148, 10, 13, 40, 78, 107, 965, 366, 618, 385, 155, 508, 16, 202, 0, 541, 743, 92, 529},
{1325, 1023, 106, 2820, 2820, 52, 55, 1946, 473, 1432, 1140, 1090, 868, 2494, 2822, 17, 2817, 310, 1101, 778, 836},
{429, 136, 38, 26, 26, 39, 764, 37, 1646, 464, 451, 592, 296, 96, 9, 2746, 5, 2375, 820, 158, 440},
}
},
{
"ESR1_HT-SELEX_TAGAGT20NCG_W_NAGGTCAMSRTGACCTN_2_4",
17,
{
{232, 402, 0, 2, 0, 1, 471, 108, 127, 235, 0, 2, 491, 0, 15, 0, 35},
{65, 6, 0, 0, 0, 452, 0, 338, 223, 88, 23, 0, 1, 460, 455, 143, 68},
{101, 206, 623, 638, 3, 0, 30, 53, 340, 284, 1, 632, 1, 2, 0, 7, 209},
{88, 0, 34, 0, 549, 2, 0, 23, 65, 13, 510, 0, 0, 0, 0, 502, 204},
}
},
{
"ESR2_TBX21_TCCCGG40NTAC_YYI_NAGGTGTGAGGTCAN_2_3",
15,
{
{2149, 7064, 1549, 0, 0, 7, 744, 183, 7727, 3213, 1091, 412, 1210, 7585, 2502},
{1643, 151, 246, 7, 480, 0, 933, 941, 16, 436, 980, 779, 7245, 672, 1226},
{2676, 954, 5749, 7696, 5, 7728, 83, 7437, 200, 6892, 7644, 347, 832, 1261, 333},
{1264, 249, 1027, 51, 7437, 0, 7265, 832, 77, 2550, 586, 7703, 797, 806, 3670},
}
},
{
"ESR2_TTCATA40NTCA_YT_NGGTCANNNNNNNNTGACCN_1_3",
20,
{
{27, 28, 20, 23, 22, 97, 26, 32, 31, 18, 24, 25, 36, 32, 15, 12, 97, 21, 36, 13},
{23, 28, 23, 18, 97, 16, 23, 19, 20, 39, 19, 30, 21, 18, 21, 5, 36, 97, 97, 28},
{26, 97, 97, 18, 16, 25, 17, 20, 23, 21, 36, 21, 17, 23, 9, 97, 6, 25, 33, 18},
{21, 24, 21, 97, 27, 20, 31, 26, 23, 18, 18, 22, 23, 24, 97, 11, 13, 23, 19, 38},
}
},
{
"ESRRA_HT-SELEX_TAGACC40NAGT_KO_NYCAAGGTCAN_1_3",
11,
{
{585, 831, 426, 3617, 3617, 4, 3, 320, 0, 3617, 769},
{1011, 1345, 3617, 0, 42, 16, 4, 4, 3617, 49, 1097},
{1106, 941, 1454, 70, 62, 3617, 3617, 527, 268, 893, 507},
{915, 2272, 141, 27, 0, 146, 3, 3617, 441, 60, 1244},
}
},
{
"ESRRA_HT-SELEX_TGACGA30NGCA_AI_RAGGTCANTCAAGGTCA_2_4",
17,
{
{5090, 5450, 110, 16, 247, 41, 4930, 1255, 1532, 373, 5566, 5621, 9, 1, 311, 6, 5553},
{40, 59, 181, 36, 51, 6144, 44, 706, 1661, 6006, 5, 9, 3, 3, 16, 6079, 18},
{400, 117, 5849, 5800, 646, 123, 1441, 416, 854, 895, 91, 25, 5673, 5709, 584, 122, 517},
{77, 40, 146, 31, 4771, 572, 362, 2928, 3565, 304, 17, 1, 158, 30, 4952, 556, 40},
}
},
{
"ESRRA_HT-SELEX_TGACGA30NGCA_AI_SAAGGTCANNTSAAGGTCA_2_4",
19,
{
{2551, 20301, 21186, 310, 64, 1504, 33, 19833, 6121, 6302, 1602, 1442, 20884, 21772, 167, 57, 1822, 32, 20894},
{15116, 97, 96, 90, 44, 145, 23593, 156, 6691, 5663, 8111, 13760, 57, 123, 21, 84, 93, 23628, 89},
{7045, 2332, 564, 22192, 23030, 1919, 1403, 4643, 2236, 3200, 3149, 9401, 1526, 332, 21822, 22617, 2518, 735, 5241},
{1124, 620, 12, 1395, 30, 20065, 1990, 375, 7452, 7019, 16183, 826, 768, 10, 1169, 42, 19605, 2726, 231},
}
},
{
"ESRRG_TBX21_TTGAAC40NGCT_YYI_NAGGTGTGAAGGTCAN_2_3",
16,
{
{5736, 14039, 1126, 3, 2, 4, 34, 76, 14882, 14892, 3062, 1151, 1025, 2426, 12695, 1985},
{1721, 191, 4032, 863, 255, 6, 944, 2850, 8, 52, 411, 477, 2192, 13906, 356, 4998},
{4820, 2111, 12717, 14785, 9, 14892, 11, 14101, 53, 207, 14760, 14807, 3667, 2236, 4748, 2186},
{2617, 573, 653, 21, 14854, 11, 14184, 477, 4, 103, 920, 1711, 14452, 1535, 887, 5726},
}
},
{
"ESX1_FOXD2_TAGCAA40NCGA_YWI_NTAATTANNRYAAACAN_1_3",
17,
{
{192, 122, 704, 704, 345, 51, 704, 532, 333, 316, 65, 704, 704, 704, 24, 704, 271},
{205, 174, 29, 21, 199, 128, 5, 23, 133, 75, 249, 78, 55, 55, 704, 61, 150},
{146, 36, 108, 39, 107, 34, 17, 112, 122, 388, 17, 11, 11, 53, 32, 63, 84},
{161, 704, 106, 15, 704, 704, 106, 38, 115, 60, 455, 86, 36, 131, 80, 92, 199},
}
},
{
"ESX1_IRF8_TTCGTC40NTGCG_YQIIII_NYGAAASYAATTRN_1_3",
14,
{
{602, 116, 256, 1988, 1988, 1988, 71, 53, 1988, 1988, 171, 378, 1585, 697},
{426, 1307, 125, 185, 156, 137, 1552, 387, 187, 175, 164, 434, 131, 368},
{382, 73, 1988, 106, 146, 154, 436, 26, 346, 159, 143, 211, 403, 490},
{578, 681, 336, 155, 349, 192, 179, 1601, 111, 154, 1988, 1988, 272, 433},
}
},
{
"ESX1_TEAD4_TTCGTC40NTGCG_YJII_CATTCCNNNNNTAATTA_2_3",
17,
{
{1003, 1577, 253, 778, 535, 478, 588, 453, 543, 426, 664, 343, 1508, 1505, 236, 326, 1314},
{1439, 90, 83, 121, 1507, 1437, 159, 330, 311, 520, 319, 315, 200, 405, 423, 333, 429},
{306, 206, 75, 411, 405, 311, 305, 342, 389, 447, 238, 147, 310, 277, 167, 274, 959},
{254, 102, 1580, 1453, 373, 815, 551, 478, 361, 211, 382, 1517, 460, 346, 1524, 1485, 560},
}
},
{
"ETS1_HT-SELEX_TGTAAA20NGA_AF_NCCGGAWRYRYWTCCGGN_2_3",
18,
{
{201, 79, 262, 6, 1, 2152, 1089, 431, 10, 1324, 2, 365, 7, 2, 1, 25, 60, 454},
{113, 1911, 1725, 0, 0, 0, 9, 2, 600, 576, 1788, 4, 1, 1852, 1847, 78, 550, 772},
{2950, 42, 3, 3510, 3448, 12, 1, 2721, 310, 267, 3, 0, 0, 0, 2, 3383, 2429, 314},
{83, 1, 0, 0, 0, 21, 1486, 20, 1966, 1, 133, 2377, 2811, 0, 2, 254, 510, 823},
}
},
{
"ETV1_TEAD4_TGGACT40NAACT_YJII_NRCATWCCGGAART_1_3",
14,
{
{484, 1042, 1092, 2312, 334, 1380, 88, 40, 229, 59, 2312, 2312, 1266, 196},
{607, 188, 2312, 219, 225, 56, 2312, 2312, 45, 184, 37, 469, 94, 655},
{544, 1270, 538, 406, 254, 286, 152, 8, 2312, 2312, 82, 129, 1046, 305},
{677, 254, 268, 134, 2312, 932, 26, 14, 301, 212, 61, 620, 78, 2312},
}
},
{
"ETV2_BHLHA15_CAP-SELEX_TCGAGT40NACT_AAA_RSCGGANNCATATGK_1_3b0",
15,
{
{75, 12, 17, 0, 0, 119, 96, 63, 6, 119, 5, 119, 11, 0, 2},
{12, 80, 119, 0, 2, 0, 2, 36, 119, 2, 5, 5, 13, 2, 7},
{45, 40, 3, 119, 119, 0, 0, 18, 2, 11, 4, 6, 7, 119, 76},
{20, 5, 2, 0, 0, 2, 22, 2, 7, 10, 119, 7, 119, 18, 43},
}
},
{
"ETV2_CEBPD_CAP-SELEX_TGTAGA40NTGT_AAA_RSCGGANNTTGCGYAAN_1_2",
17,
{
{789, 351, 352, 39, 44, 1312, 634, 501, 2, 3, 910, 66, 227, 246, 1312, 1312, 98},
{322, 868, 1312, 21, 19, 21, 193, 119, 1, 5, 7, 1312, 107, 677, 397, 2, 509},
{523, 444, 90, 1312, 1312, 36, 31, 676, 4, 177, 1312, 78, 1312, 12, 12, 19, 273},
{365, 91, 26, 14, 8, 71, 454, 16, 1312, 1312, 164, 261, 64, 635, 22, 11, 431},
}
},
{
"ETV2_CLOCK_CAP-SELEX_TCGGGC40NAAT_AAA_NNCACGTGNNNNNCCGGAWRY_1_3",
21,
{
{3910, 5907, 1088, 13630, 5, 1819, 99, 8, 705, 2377, 4277, 1511, 5634, 4469, 3678, 2, 10, 13630, 5681, 4795, 1063},
{2284, 4216, 13630, 72, 13630, 0, 1169, 1, 4007, 4990, 3310, 4637, 2301, 13630, 13630, 5, 6, 3, 1159, 2296, 7648},
{5424, 2591, 30, 1322, 83, 13630, 62, 13630, 4307, 2882, 2668, 3260, 2771, 2682, 718, 13630, 13630, 7, 123, 8835, 3636},
{2012, 916, 82, 70, 1095, 37, 13630, 1356, 4610, 3380, 3375, 4223, 2924, 1287, 6, 4, 10, 12, 7949, 990, 5981},
}
},
{
"ETV2_DLX2_CAP-SELEX_TCGAAT40NAGG_AAA_RCCGGAANNNNNNYAATTA_1_3",
19,
{
{419, 116, 23, 0, 0, 537, 537, 319, 0, 186, 141, 156, 77, 26, 537, 537, 0, 23, 537},
{51, 537, 537, 0, 0, 0, 20, 9, 109, 73, 123, 199, 188, 213, 86, 126, 0, 18, 2},
{117, 187, 4, 537, 537, 0, 0, 177, 44, 127, 239, 133, 137, 12, 47, 15, 0, 52, 197},
{71, 68, 4, 0, 0, 0, 206, 32, 385, 151, 33, 49, 134, 324, 57, 101, 537, 537, 47},
}
},
{
"ETV2_DLX2_CAP-SELEX_TCGAAT40NAGG_AAA_RCCGGAANNNNNYAATTA_1_2",
18,
{
{299, 154, 173, 1, 0, 480, 480, 156, 87, 136, 151, 89, 36, 480, 480, 11, 20, 480},
{78, 480, 480, 0, 0, 6, 30, 83, 137, 122, 129, 141, 314, 169, 135, 26, 93, 26},
{181, 240, 20, 480, 480, 0, 2, 212, 70, 147, 139, 188, 32, 115, 29, 3, 20, 95},
{95, 75, 0, 1, 0, 5, 127, 29, 186, 75, 61, 62, 166, 121, 44, 480, 480, 105},
}
},
{
"ETV2_DLX3_CAP-SELEX_TAGAGC40NTAG_AAA_RSCGGAANNNNNNNTAATKR_1_3",
20,
{
{1493, 283, 329, 15, 0, 2277, 2277, 815, 113, 683, 718, 569, 505, 536, 417, 2277, 2277, 204, 484, 1156},
{140, 1743, 2277, 0, 4, 5, 75, 115, 824, 408, 514, 668, 610, 408, 301, 125, 128, 199, 421, 165},
{784, 533, 24, 2277, 2277, 2, 23, 1344, 187, 921, 748, 656, 669, 660, 122, 354, 64, 267, 579, 1121},
{373, 103, 3, 9, 29, 2, 714, 3, 1154, 264, 296, 384, 493, 672, 2277, 250, 81, 2277, 1698, 163},
}
},
{
"ETV2_DLX3_CAP-SELEX_TAGAGC40NTAG_AAA_TAATTRNNNNCGGAARYN_1_3",
18,
{
{411, 2071, 2071, 92, 488, 765, 455, 953, 1226, 513, 300, 7, 0, 2071, 2071, 763, 182, 627},
{346, 122, 28, 215, 608, 333, 615, 233, 125, 809, 2071, 5, 7, 15, 54, 59, 785, 358},
{144, 309, 38, 636, 1505, 1307, 786, 306, 213, 382, 32, 2071, 2071, 22, 0, 1309, 224, 767},
{2071, 121, 40, 2071, 2071, 322, 216, 579, 507, 367, 0, 8, 27, 25, 750, 21, 1286, 320},
}
},
{
"ETV2_EOMES_CAP-SELEX_TCAGCA40NCTC_AAA_RCCGGANNNNNNNNNNNACACCTN_1_3",
24,
{
{1408, 342, 282, 0, 0, 1979, 1055, 539, 76, 726, 573, 537, 605, 571, 357, 158, 610, 1979, 3, 1979, 59, 388, 228, 519},
{122, 1979, 1979, 3, 0, 0, 125, 109, 919, 387, 551, 595, 357, 571, 579, 548, 886, 135, 1979, 6, 1979, 1979, 656, 471},
{572, 194, 5, 1979, 1979, 0, 2, 1314, 122, 641, 425, 417, 417, 339, 494, 101, 379, 433, 6, 298, 46, 332, 140, 296},
{240, 59, 1, 0, 0, 0, 797, 18, 862, 225, 431, 430, 600, 499, 549, 1172, 104, 323, 5, 6, 31, 390, 1979, 693},
}
},
{
"ETV2_FIGLA_CAP-SELEX_TGTGAT40NGCA_AAA_NNCAGGTGNNNNNMCGGAARYN_2_2",
22,
{
{1104, 1016, 157, 3572, 56, 177, 87, 70, 235, 452, 1865, 1169, 2167, 1148, 613, 26, 38, 3619, 3216, 971, 330, 887},
{691, 966, 3618, 229, 2298, 2768, 112, 86, 1122, 809, 452, 394, 208, 1937, 3426, 14, 51, 73, 262, 342, 1340, 631},
{940, 1204, 103, 190, 3114, 2953, 71, 3620, 1316, 475, 1034, 1071, 591, 927, 196, 3626, 3626, 77, 96, 2499, 752, 1375},
{893, 442, 68, 163, 181, 84, 3631, 157, 955, 1891, 277, 993, 661, 1069, 15, 8, 116, 79, 1527, 122, 2003, 734},
}
},
{
"ETV2_GSC2_CAP-SELEX_TCAAGA40NCGC_AAA_RCCGGANNNNNNNNNNTAATCCN_1_3",
23,
{
{667, 46, 54, 0, 0, 914, 482, 259, 36, 268, 347, 147, 191, 165, 275, 198, 88, 914, 914, 28, 72, 33, 119},
{58, 914, 914, 0, 0, 0, 105, 55, 426, 331, 380, 272, 191, 476, 311, 410, 11, 0, 15, 25, 914, 914, 425},
{247, 271, 15, 914, 914, 0, 0, 567, 43, 163, 116, 234, 258, 159, 220, 182, 0, 27, 9, 82, 149, 261, 186},
{178, 40, 1, 0, 5, 12, 327, 33, 409, 152, 71, 261, 273, 115, 108, 124, 914, 13, 0, 914, 95, 241, 184},
}
},
{
"ETV2_GSC2_CAP-SELEX_TCAAGA40NCGC_AAA_RCCGGANNNNNNNNNTAATCCN_1_3",
22,
{
{867, 116, 140, 13, 1, 1107, 685, 476, 122, 371, 241, 306, 179, 284, 319, 187, 1107, 1107, 21, 103, 125, 75},
{211, 1107, 1107, 0, 2, 6, 100, 108, 296, 250, 423, 380, 516, 321, 403, 41, 12, 7, 53, 1107, 1107, 269},
{240, 113, 0, 1107, 1107, 7, 0, 523, 19, 369, 350, 282, 228, 376, 139, 12, 52, 12, 94, 109, 290, 313},
{159, 50, 9, 0, 0, 0, 323, 0, 669, 117, 93, 138, 184, 126, 245, 1107, 53, 15, 1107, 120, 324, 450},
}
},
{
"ETV2_GSC2_CAP-SELEX_TCAAGA40NCGC_AAA_RCCGGANNNNNNNNTAATCCN_1_3",
21,
{
{412, 213, 148, 3, 9, 691, 495, 350, 59, 103, 149, 182, 200, 86, 92, 691, 691, 65, 191, 177, 254},
{101, 691, 691, 0, 6, 7, 68, 7, 271, 184, 322, 302, 274, 436, 32, 9, 0, 33, 691, 691, 177},
{279, 212, 1, 691, 691, 0, 0, 335, 69, 272, 154, 132, 65, 52, 0, 27, 5, 211, 150, 162, 122},
{151, 49, 0, 0, 0, 13, 127, 0, 292, 132, 66, 75, 151, 117, 691, 34, 0, 691, 85, 356, 138},
}
},
{
"ETV2_HES7_CAP-SELEX_TAGTGC40NATG_AAA_NNCACGTGNNNNNCGGAWRY_1_3",
20,
{
{887, 1098, 112, 5079, 11, 30, 296, 58, 170, 950, 1005, 2099, 738, 840, 6, 2, 5079, 3519, 1591, 349},
{648, 1141, 5079, 179, 5079, 0, 2922, 0, 2102, 2130, 918, 391, 2971, 5079, 12, 80, 7, 273, 340, 2228},
{2763, 2306, 10, 2178, 45, 5079, 183, 5079, 1584, 1139, 1830, 1805, 1202, 115, 5079, 5079, 16, 0, 3489, 474},
{781, 533, 41, 411, 17, 19, 5079, 64, 1223, 860, 1327, 784, 169, 36, 29, 13, 56, 1560, 121, 2851},
}
},
{
"ETV2_HES7_CAP-SELEX_TAGTGC40NATG_AAA_RSCGGAANNNNNNCACGTGNN_1_3",
21,
{
{2354, 513, 460, 8, 0, 4056, 4056, 1091, 187, 1341, 1085, 535, 673, 123, 4056, 7, 2, 139, 30, 169, 515},
{334, 2870, 4056, 36, 0, 18, 63, 324, 1635, 470, 780, 694, 918, 4056, 34, 4056, 29, 1494, 22, 1800, 1858},
{1702, 1186, 7, 4056, 4056, 0, 2, 2630, 379, 1454, 1343, 2334, 2108, 25, 1907, 0, 4056, 95, 4056, 903, 808},
{724, 263, 0, 12, 242, 41, 1018, 10, 1856, 791, 847, 493, 357, 11, 218, 46, 0, 4056, 17, 1184, 875},
}
},
{
"ETV2_HES7_CAP-SELEX_TAGTGC40NATG_AAA_RSCGGAANNNNNNNCACGTGNN_1_3",
22,
{
{2283, 842, 770, 0, 13, 3892, 3892, 1318, 274, 635, 1275, 979, 913, 863, 63, 3892, 11, 26, 247, 30, 197, 446},
{565, 2611, 3892, 17, 0, 10, 119, 345, 1484, 651, 830, 1036, 516, 878, 3892, 42, 3892, 20, 1757, 13, 1746, 1846},
{1609, 1281, 17, 3892, 3892, 28, 0, 2191, 378, 2038, 1024, 888, 2004, 1814, 0, 2678, 0, 3892, 95, 3892, 1087, 687},
{719, 293, 6, 0, 4, 66, 1805, 37, 1756, 567, 763, 988, 459, 337, 21, 436, 15, 33, 3892, 52, 862, 912},
}
},
{
"ETV2_HOXB13_CAP-SELEX_TGTGCA40NCCG_AAA_NCCGGAANYATAAAN_1_3",
15,
{
{2545, 725, 599, 0, 0, 4791, 4791, 2114, 722, 4791, 8, 4791, 4791, 4791, 1478},
{720, 4791, 4791, 0, 0, 13, 804, 1649, 2627, 70, 270, 166, 49, 773, 1879},
{953, 838, 42, 4791, 4791, 12, 14, 1003, 47, 1344, 0, 231, 16, 312, 624},
{573, 284, 6, 3, 0, 0, 2050, 25, 2164, 76, 4791, 2611, 326, 442, 810},
}
},
{
"ETV2_NHLH1_CAP-SELEX_TGAGAG40NCGC_AAA_NCCGGAANNNNNNCAGCTGNN_1_3",
21,
{
{2234, 1933, 2162, 3, 0, 4247, 4247, 802, 321, 1441, 1731, 1371, 181, 19, 4247, 27, 25, 25, 8, 169, 92},
{241, 4247, 4247, 1, 8, 175, 425, 612, 374, 212, 826, 2033, 151, 4247, 10, 69, 4247, 0, 0, 3806, 930},
{449, 2299, 57, 4247, 4247, 13, 15, 2831, 2001, 1851, 887, 473, 3559, 0, 0, 4247, 0, 4, 4247, 112, 1713},
{1324, 974, 5, 8, 0, 56, 3633, 2, 1552, 744, 803, 370, 357, 49, 0, 22, 0, 4247, 18, 159, 1513},
}
},
{
"ETV2_NHLH1_CAP-SELEX_TGAGAG40NCGC_AAA_NGCAGCTGCCGGAWRYN_1_3",
17,
{
{2917, 659, 2, 6371, 0, 20, 8, 152, 5, 0, 0, 39, 6371, 4638, 1657, 5, 1717},
{2203, 190, 6371, 3, 1680, 6371, 5, 5, 6371, 6371, 17, 5, 0, 222, 94, 2378, 1156},
{1093, 6371, 0, 122, 6371, 170, 8, 6371, 36, 0, 6371, 6371, 0, 0, 4715, 2, 1263},
{159, 261, 5, 0, 141, 4, 6371, 20, 0, 4, 2, 5, 219, 1734, 794, 3994, 2235},
}
},
{
"ETV2_ONECUT2_CAP-SELEX_TACTAC40NGCC_AAA_NRTCRATANCGGAARYN_1_3",
17,
{
{826, 1169, 0, 38, 943, 1708, 71, 1708, 494, 347, 0, 0, 1708, 1708, 639, 69, 495},
{210, 34, 22, 1708, 53, 19, 21, 34, 847, 1708, 8, 0, 21, 158, 120, 574, 381},
{472, 539, 12, 17, 765, 104, 9, 157, 269, 59, 1708, 1708, 0, 17, 1069, 310, 560},
{200, 79, 1708, 33, 55, 9, 1708, 87, 98, 5, 3, 21, 31, 592, 0, 1134, 272},
}
},
{
"ETV2_ONECUT2_CAP-SELEX_TACTAC40NGCC_AAA_RCCGGAANNNNNATCGATN_1_3",
19,
{
{1109, 364, 200, 8, 0, 1767, 1767, 580, 80, 395, 445, 324, 1767, 40, 52, 11, 1767, 73, 60},
{182, 1767, 1767, 4, 2, 1, 47, 70, 665, 396, 426, 493, 3, 12, 1767, 0, 0, 432, 811},
{658, 504, 9, 1767, 1767, 0, 6, 1085, 214, 635, 625, 219, 42, 12, 31, 1767, 0, 72, 88},
{304, 79, 0, 7, 0, 11, 584, 31, 808, 340, 271, 731, 86, 1767, 480, 0, 11, 1767, 808},
}
},
{
"ETV2_ONECUT2_CAP-SELEX_TACTAC40NGCC_AAA_RCCGGAANNNNNNATCGATN_1_3",
20,
{
{2118, 605, 483, 3, 0, 3073, 3073, 829, 318, 1014, 890, 887, 650, 3073, 59, 41, 407, 3073, 270, 443},
{168, 3073, 3073, 8, 0, 14, 90, 225, 1014, 511, 670, 690, 472, 39, 5, 3073, 24, 17, 791, 888},
{955, 1076, 25, 3073, 3073, 8, 1, 1981, 320, 1083, 964, 785, 1027, 744, 11, 46, 3073, 15, 104, 524},
{619, 136, 1, 17, 12, 0, 1066, 38, 1421, 464, 549, 711, 924, 190, 3073, 849, 27, 79, 3073, 1218},
}
},
{
"ETV2_RFX5_CAP-SELEX_TGCTCT40NTTA_AAA_NACTTCCGGYNNNNGCAACSN_2_2",
21,
{
{423, 1652, 7, 781, 11, 6, 0, 22, 312, 298, 321, 418, 541, 536, 442, 155, 1887, 1912, 84, 499, 468},
{842, 358, 1837, 6, 0, 1921, 1921, 24, 970, 1044, 616, 576, 512, 469, 159, 1854, 124, 164, 1908, 982, 678},
{330, 786, 83, 71, 5, 8, 2, 1875, 1351, 262, 792, 567, 349, 652, 1849, 78, 129, 71, 86, 829, 560},
{325, 119, 495, 1764, 1920, 2, 2, 222, 386, 778, 191, 359, 519, 264, 137, 523, 144, 108, 64, 250, 215},
}
},
{
"ETV2_RFX5_CAP-SELEX_TGCTCT40NTTA_AAA_NCCGGAAGYNNCNTAGCAACS_2_2",
21,
{
{384, 85, 50, 0, 0, 1168, 1101, 366, 47, 366, 308, 54, 424, 42, 1062, 70, 34, 1168, 1168, 7, 190},
{162, 1149, 1165, 0, 0, 0, 30, 104, 601, 339, 344, 1076, 375, 207, 53, 13, 1168, 19, 8, 1168, 490},
{349, 38, 8, 1168, 1168, 1, 0, 926, 94, 173, 493, 181, 264, 18, 338, 1168, 4, 54, 7, 0, 503},
{273, 1, 0, 0, 2, 0, 187, 4, 566, 290, 23, 92, 104, 1073, 5, 2, 41, 12, 14, 14, 127},
}
},
{
"ETV2_RFX5_CAP-SELEX_TGCTCT40NTTA_AAA_NNNTTCCGSNNNNGCAACNN_1_2",
20,
{
{101, 440, 0, 222, 17, 0, 0, 47, 37, 101, 257, 159, 242, 112, 185, 751, 751, 28, 113, 199},
{240, 41, 443, 0, 34, 751, 751, 4, 124, 188, 153, 248, 84, 69, 751, 52, 120, 751, 162, 153},
{227, 228, 16, 26, 27, 11, 0, 751, 627, 33, 101, 125, 400, 751, 47, 115, 66, 39, 436, 289},
{183, 42, 293, 751, 751, 0, 0, 54, 132, 430, 240, 219, 25, 70, 313, 78, 80, 36, 39, 111},
}
},
{
"ETV2_RFX5_CAP-SELEX_TGCTCT40NTTA_AAA_RNCGGAANNNNNNNNNGCAACN_1_2",
22,
{
{589, 100, 118, 3, 0, 815, 815, 206, 28, 67, 164, 260, 84, 231, 54, 440, 196, 100, 815, 815, 54, 131},
{124, 550, 815, 2, 2, 56, 15, 44, 304, 194, 295, 164, 522, 296, 219, 42, 40, 815, 47, 35, 815, 149},
{226, 158, 29, 815, 815, 0, 3, 537, 51, 440, 153, 294, 94, 160, 50, 324, 815, 29, 59, 41, 29, 500},
{65, 8, 3, 4, 3, 2, 396, 27, 432, 114, 203, 98, 114, 128, 491, 8, 41, 191, 39, 62, 27, 35},
}
},
{
"ETV2_SOX15_CAP-SELEX_TTCGCC40NGAC_AAA_RSCGGAANNNNNNNYWTTGT_1_3",
20,
{
{441, 122, 44, 6, 0, 782, 782, 192, 68, 225, 257, 186, 79, 8, 106, 518, 116, 41, 152, 83},
{85, 551, 782, 5, 9, 0, 21, 51, 181, 84, 213, 159, 144, 349, 401, 24, 71, 43, 89, 41},
{342, 231, 28, 782, 782, 11, 0, 525, 36, 344, 211, 284, 253, 224, 75, 63, 93, 52, 782, 38},
{127, 60, 31, 0, 2, 4, 289, 14, 497, 128, 101, 153, 306, 200, 381, 265, 782, 782, 77, 782},
}
},
{
"ETV2_SOX15_CAP-SELEX_TTCGCC40NGAC_AAA_RSCGGAANNNNNNYWTTGT_1_3",
19,
{
{314, 54, 71, 0, 4, 671, 671, 176, 15, 180, 114, 16, 9, 81, 503, 101, 27, 59, 90},
{78, 415, 671, 0, 5, 0, 21, 80, 218, 81, 171, 260, 316, 424, 16, 68, 51, 13, 47},
{356, 256, 40, 671, 671, 21, 0, 399, 68, 243, 277, 213, 161, 78, 50, 203, 54, 671, 40},
{63, 70, 36, 2, 0, 10, 132, 16, 370, 167, 109, 182, 185, 246, 168, 671, 671, 89, 671},
}
},
{
"ETV2_SOX15_CAP-SELEX_TTCGCC40NGAC_AAA_RSCGGAWNNNNNNACAATRN_1_3",
20,
{
{816, 100, 114, 4, 3, 1222, 885, 292, 135, 465, 455, 405, 572, 1222, 17, 1222, 1222, 617, 647, 137},
{114, 961, 1222, 0, 1, 12, 36, 37, 385, 257, 387, 120, 312, 26, 1222, 47, 19, 13, 175, 234},
{406, 261, 36, 1222, 1222, 8, 0, 907, 132, 275, 129, 608, 239, 49, 50, 33, 27, 2, 575, 749},
{94, 65, 9, 0, 0, 0, 337, 0, 570, 226, 251, 89, 98, 53, 140, 44, 53, 1222, 69, 102},
}
},
{
"ETV2_SOX15_CAP-SELEX_TTCGCC40NGAC_AAA_RSCGGAWNNNNNNNACAATRN_1_3",
21,
{
{950, 98, 234, 0, 0, 1356, 957, 557, 83, 342, 416, 530, 511, 629, 1356, 0, 1356, 1356, 757, 488, 190},
{176, 1146, 1356, 0, 5, 8, 24, 22, 584, 369, 300, 258, 135, 295, 16, 1356, 12, 0, 78, 168, 379},
{405, 210, 9, 1356, 1356, 5, 14, 756, 96, 361, 407, 162, 401, 254, 41, 114, 0, 67, 47, 868, 703},
{416, 49, 0, 0, 6, 3, 399, 22, 593, 284, 234, 405, 309, 179, 82, 202, 49, 61, 1356, 148, 84},
}
},
{
"ETV2_SREBF2_CAP-SELEX_TAAAGT40NAGC_AAA_RTCACGYSNCCGGAWN_1_2",
16,
{
{260, 31, 16, 411, 28, 47, 7, 1, 375, 25, 73, 11, 0, 411, 238, 106},
{88, 22, 411, 11, 411, 105, 223, 222, 4, 411, 411, 2, 68, 28, 62, 99},
{151, 17, 59, 92, 59, 411, 3, 189, 14, 56, 54, 411, 411, 34, 20, 150},
{6, 411, 7, 32, 16, 10, 188, 19, 19, 24, 10, 20, 5, 7, 173, 56},
}
},
{
"ETV2_SREBF2_CAP-SELEX_TAAAGT40NAGC_AAA_RTMRCGTGACGGAWGN_1_2",
16,
{
{202, 79, 53, 250, 5, 24, 13, 3, 363, 0, 7, 3, 363, 332, 198, 30},
{158, 37, 310, 6, 363, 6, 46, 0, 15, 363, 1, 1, 0, 45, 71, 116},
{161, 19, 334, 113, 141, 363, 9, 363, 32, 0, 363, 363, 19, 18, 363, 45},
{9, 363, 7, 22, 13, 1, 363, 0, 16, 25, 2, 33, 17, 31, 35, 172},
}
},
{
"ETV2_TCF3_CAP-SELEX_TGAAGC40NCTA_AAA_CASSTGNNCCGGAWRYN_1_3b0",
17,
{
{43, 728, 12, 23, 36, 36, 237, 475, 293, 109, 1, 1, 728, 444, 261, 76, 151},
{728, 53, 392, 353, 88, 31, 198, 67, 728, 728, 3, 0, 5, 59, 71, 322, 185},
{32, 81, 336, 376, 52, 728, 138, 97, 258, 24, 728, 728, 1, 9, 468, 124, 246},
{94, 38, 36, 18, 728, 68, 155, 90, 126, 4, 4, 0, 9, 284, 19, 407, 146},
}
},
{
"ETV2_TEF_CAP-SELEX_TCAGGG40NGCA_AAA_TTACGTNNNNNNNNNCCGGAANN_1_3",
23,
{
{0, 57, 1216, 0, 80, 61, 1125, 1155, 67, 230, 489, 333, 221, 322, 845, 43, 44, 0, 9, 1216, 1216, 489, 0},
{10, 13, 117, 1216, 13, 93, 46, 52, 676, 548, 487, 512, 297, 240, 124, 1216, 1216, 20, 11, 1, 4, 3, 499},
{33, 103, 132, 22, 1216, 64, 13, 3, 204, 300, 206, 181, 487, 258, 158, 57, 0, 1216, 1216, 0, 17, 725, 102},
{1216, 1216, 0, 114, 1, 1216, 32, 5, 269, 138, 35, 190, 211, 396, 89, 101, 0, 1, 0, 67, 271, 0, 616},
}
},
{
"ETV3_HT-SELEX_TTATTC40NGAA_KV_NNAGGAANNNNNNNTTCCTNN_1_3",
21,
{
{40, 5, 98, 0, 0, 98, 98, 33, 3, 14, 6, 8, 72, 0, 21, 3, 1, 0, 1, 13, 27},
{15, 39, 1172, 0, 0, 0, 4, 0, 1, 7, 30, 60, 2, 63, 0, 0, 98, 98, 3, 28, 9},
{25, 30, 7, 98, 98, 0, 1, 65, 2, 53, 51, 5, 27, 0, 7, 0, 0, 0, 1081, 44, 0},
{17, 24, 0, 0, 0, 3, 14, 0, 92, 24, 10, 25, 0, 36, 98, 98, 1, 0, 98, 14, 66},
}
},
{
"ETV4_FOXO1_TCCGCG40NGTTC_YIII_NCGGAWGTAAAYAN_1_3",
14,
{
{133, 205, 40, 35, 614, 352, 232, 74, 614, 614, 614, 51, 614, 183},
{308, 614, 20, 23, 13, 40, 32, 156, 238, 181, 74, 382, 90, 130},
{136, 54, 614, 614, 14, 18, 614, 57, 109, 74, 154, 42, 104, 111},
{37, 40, 30, 41, 32, 263, 0, 614, 110, 123, 110, 232, 148, 191},
}
},
{
"ETV4_RFX3_TCAGCC40NTTC_YSII_NMGGAAGNGTTGYYAN_1_3",
16,
{
{48, 63, 16, 22, 275, 275, 52, 21, 8, 7, 52, 38, 3, 3, 275, 49},
{114, 212, 35, 16, 44, 76, 68, 70, 3, 17, 92, 10, 192, 174, 13, 20},
{97, 90, 275, 275, 99, 48, 275, 56, 275, 38, 32, 275, 29, 16, 56, 57},
{16, 51, 7, 18, 53, 130, 38, 129, 3, 275, 275, 18, 84, 101, 50, 150},
}
},
{
"ETV4_TGIF2LX_TCAGCC40NTTC_YVII_NRCCGGATGTCAN_1_3",
13,
{
{97, 335, 163, 162, 29, 6, 474, 337, 18, 140, 134, 474, 102},
{109, 60, 474, 474, 12, 24, 61, 57, 11, 38, 474, 136, 125},
{180, 139, 231, 42, 474, 474, 39, 11, 474, 10, 234, 178, 133},
{89, 116, 61, 15, 7, 6, 26, 474, 0, 474, 81, 80, 114},
}
},
{
"ETV5_EVX1_CAP-SELEX_TCGTGA40NGTC_AY_RSCGGWAATNNNNNATTAN_1_3",
19,
{
{146, 34, 117, 0, 4, 191, 265, 265, 14, 62, 67, 48, 28, 78, 265, 17, 47, 265, 64},
{65, 97, 265, 0, 0, 0, 0, 4, 52, 40, 18, 59, 87, 82, 38, 0, 62, 15, 35},
{119, 169, 24, 265, 265, 0, 42, 40, 20, 99, 163, 96, 61, 76, 56, 2, 26, 33, 94},
{51, 27, 3, 0, 7, 74, 25, 7, 265, 64, 18, 62, 89, 30, 99, 265, 265, 75, 72},
}
},
{
"ETV5_FOXO1_TCATGA40NCCTG_YIII_NCCGTAAACAN_1_3",
11,
{
{186, 395, 122, 40, 34, 490, 490, 490, 90, 490, 130},
{85, 490, 490, 8, 39, 41, 55, 93, 490, 185, 119},
{59, 270, 146, 490, 840, 9, 5, 285, 74, 191, 100},
{160, 222, 77, 0, 490, 18, 42, 37, 401, 188, 142},
}
},
{
"ETV5_HOXA2_CAP-SELEX_TCGGCG40NACG_AY_RSCGGWAATKNNNNNNNNMATTA_2_3",
23,
{
{653, 274, 424, 25, 46, 1005, 1415, 1488, 84, 113, 383, 291, 302, 401, 469, 413, 256, 200, 503, 1340, 20, 139, 1411},
{132, 812, 1343, 72, 109, 24, 23, 32, 201, 225, 252, 404, 371, 257, 334, 279, 414, 444, 845, 182, 37, 431, 47},
{719, 594, 148, 1501, 1493, 0, 117, 117, 58, 1005, 654, 543, 349, 409, 309, 425, 525, 363, 424, 368, 20, 97, 195},
{272, 145, 137, 22, 47, 499, 113, 16, 1439, 429, 219, 269, 486, 441, 396, 391, 313, 501, 212, 105, 1487, 1339, 259},
}
},
{
"ETV5_ONECUT1_TTCGCC40NGAC_YJII_NATCGATNNNNNCCGGAWGYN_1_3",
21,
{
{239, 692, 5, 7, 189, 692, 57, 183, 248, 180, 141, 383, 65, 85, 0, 7, 692, 395, 226, 94, 94},
{41, 65, 9, 692, 8, 7, 37, 135, 158, 97, 132, 42, 692, 692, 0, 3, 22, 36, 165, 189, 116},
{337, 72, 13, 6, 692, 31, 18, 103, 178, 256, 272, 163, 290, 4, 692, 692, 22, 29, 692, 83, 320},
{75, 32, 692, 49, 14, 30, 692, 271, 108, 159, 147, 104, 36, 1, 8, 3, 31, 297, 53, 503, 162},
}
},
{
"ETV5_ONECUT1_TTCGCC40NGAC_YJII_NCCGGAAGNNNNNNATCGATN_1_3",
21,
{
{430, 171, 60, 0, 1, 706, 706, 280, 43, 369, 124, 220, 115, 310, 706, 21, 7, 75, 706, 11, 155},
{90, 706, 706, 3, 2, 12, 44, 86, 73, 156, 283, 99, 118, 53, 3, 6, 706, 13, 11, 40, 352},
{108, 179, 9, 706, 706, 6, 23, 706, 295, 98, 239, 227, 236, 142, 7, 8, 24, 706, 35, 4, 46},
{78, 99, 3, 0, 0, 4, 86, 38, 295, 83, 60, 160, 237, 201, 16, 706, 168, 17, 6, 706, 153},
}
},
{
"ETV5_RUNX2_TCATGA40NCCTG_YII_NCCGCANNCCGGAWGYN_1_3",
17,
{
{545, 121, 81, 398, 43, 674, 524, 572, 22, 33, 1, 0, 674, 557, 140, 6, 141},
{38, 674, 674, 186, 674, 110, 61, 33, 674, 674, 0, 13, 0, 5, 158, 491, 24},
{15, 93, 117, 674, 227, 93, 65, 29, 35, 3, 674, 674, 1, 3, 674, 31, 49},
{76, 100, 68, 56, 57, 124, 24, 40, 5, 2, 2, 1, 1, 117, 9, 183, 460},
}
},
{
"ETV5_TCF3_CAP-SELEX_TCGTCC40NGCC_AY_RNCGGAAGNNNNNCASSTGN_1_2",
20,
{
{76, 33, 55, 3, 5, 214, 214, 70, 23, 53, 45, 49, 60, 17, 214, 0, 23, 6, 12, 39},
{43, 57, 214, 0, 7, 10, 36, 51, 52, 38, 34, 48, 26, 214, 7, 60, 68, 10, 6, 40},
{138, 95, 52, 214, 214, 6, 27, 214, 56, 89, 104, 83, 105, 14, 19, 154, 146, 12, 214, 73},
{53, 29, 6, 2, 3, 9, 158, 11, 84, 35, 31, 35, 22, 6, 20, 10, 0, 214, 14, 62},
}
},
{
"ETV6_HT-SELEX_TGAGTG20NGA_AF_CCGGAASCGGAAGTN_2_3",
15,
{
{496, 758, 39, 133, 3611, 3599, 346, 110, 15, 2, 3644, 3668, 300, 15, 1076},
{3347, 4186, 78, 121, 12, 72, 1320, 4209, 1, 1, 3, 10, 51, 1151, 360},
{875, 274, 2663, 2682, 22, 34, 1640, 11, 2656, 2657, 69, 6, 2565, 56, 1413},
{373, 189, 61, 43, 44, 18, 2, 303, 1, 0, 7, 7, 4, 2360, 245},
}
},
{
"ETV7_HT-SELEX_TCTCTG40NGAA_KAE_NMGGAARNNYTTCCKN_1_3",
16,
{
{2801, 4836, 43, 12, 17686, 17686, 3944, 608, 11612, 263, 447, 340, 10, 26, 1727, 1973},
{7595, 12850, 20, 14, 80, 218, 1003, 4938, 530, 13878, 46, 18, 17686, 17686, 3535, 5348},
{5333, 3532, 17686, 17686, 16, 39, 13742, 518, 4963, 1018, 271, 73, 18, 25, 12887, 7644},
{1957, 1720, 8, 19, 337, 446, 235, 11622, 580, 3808, 17686, 17686, 6, 28, 4799, 2721},
}
},
{
"ETV7_HT-SELEX_TCTCTG40NGAA_KAE_NYTTCCSGGAARN_1_3",
13,
{
{7200, 213, 1498, 946, 185, 113, 474, 107, 38, 13318, 13318, 6150, 1799},
{871, 7277, 83, 21, 13318, 13318, 6574, 109, 56, 108, 512, 794, 3571},
{3545, 721, 526, 129, 42, 127, 6744, 13318, 13318, 29, 100, 7168, 837},
{1701, 6041, 13318, 13318, 61, 142, 536, 110, 207, 979, 1540, 281, 7111},
}
},
{
"ETV7_TBX21_CAP-SELEX_TTTCTG40NTAG_AV_NSCGGAARNNNNNNTCACACNN_1_2",
22,
{
{146, 21, 127, 0, 0, 394, 394, 228, 66, 121, 119, 190, 101, 77, 11, 150, 394, 1, 394, 16, 53, 46},
{147, 296, 394, 0, 0, 3, 13, 47, 200, 101, 96, 74, 123, 71, 33, 394, 15, 394, 0, 394, 198, 64},
{79, 98, 28, 394, 394, 1, 0, 166, 12, 118, 145, 47, 56, 68, 9, 111, 136, 6, 161, 4, 81, 41},
{22, 11, 15, 1, 0, 3, 0, 1, 115, 54, 34, 83, 114, 178, 394, 17, 35, 0, 0, 2, 62, 244},
}
},
{
"ETV7_TBX21_CAP-SELEX_TTTCTG40NTAG_AV_NSCGGAARNNNNNTCACACNN_1_2",
21,
{
{112, 37, 62, 2, 0, 341, 341, 136, 35, 133, 111, 43, 104, 3, 74, 341, 0, 341, 31, 63, 22},
{142, 270, 341, 0, 0, 38, 7, 28, 142, 76, 139, 110, 89, 20, 341, 44, 341, 2, 341, 210, 94},
{67, 71, 14, 341, 341, 0, 0, 205, 20, 115, 63, 98, 48, 3, 44, 107, 2, 79, 24, 26, 43},
{20, 9, 0, 0, 0, 7, 9, 2, 144, 16, 29, 90, 101, 341, 41, 50, 7, 0, 0, 43, 183},
}
},
{
"EVX1_TBX20_TGAATT40NTAA_YWIIII_NGGTGTTAATGTGTTN_2_3",
16,
{
{1772, 1102, 70, 26, 76, 740, 129, 3925, 3986, 99, 81, 475, 159, 562, 336, 1379},
{181, 476, 231, 393, 16, 609, 37, 4, 28, 585, 250, 260, 65, 601, 879, 200},
{1113, 3265, 3873, 31, 3985, 156, 50, 312, 103, 235, 3786, 339, 3964, 928, 1530, 1301},
{933, 1137, 336, 3918, 34, 3663, 3973, 140, 51, 3829, 1015, 3840, 126, 3650, 3357, 1120},
}
},
{
"EVX1_TBX21_TTCATC40NCTT_YYI_AGGTGNTAATKAGGTGTNAN_1_3",
20,
{
{1213, 369, 11, 5, 7, 213, 125, 1213, 1213, 98, 8, 1213, 93, 8, 2, 16, 154, 80, 1213, 506},
{41, 268, 28, 104, 3, 471, 23, 2, 2, 221, 52, 11, 101, 16, 127, 2, 436, 216, 24, 146},
{271, 1213, 1213, 3, 1213, 3, 8, 445, 0, 148, 668, 146, 1213, 1213, 0, 1213, 78, 647, 226, 252},
{304, 234, 29, 1213, 8, 525, 1213, 11, 0, 1213, 545, 67, 177, 10, 1213, 13, 1213, 270, 104, 309},
}
},
{
"EVX1_TEAD4_TGAATT40NTAA_YJII_YAATTANNNNNNNNATTCC_1_3",
19,
{
{45, 185, 185, 101, 90, 185, 53, 56, 82, 57, 57, 45, 97, 54, 185, 16, 150, 62, 45},
{76, 76, 24, 28, 119, 30, 43, 55, 37, 57, 52, 65, 12, 117, 3, 5, 16, 185, 185},
{24, 51, 11, 14, 45, 26, 30, 30, 27, 29, 24, 32, 61, 9, 10, 5, 64, 51, 32},
{109, 35, 45, 185, 185, 47, 60, 44, 40, 43, 51, 43, 16, 6, 3, 185, 185, 52, 73},
}
},
{
"EVX2_ELF1_TCGCTT40NTCT_YADIIII_NMGGAAGTAATTAN_2_3",
14,
{
{72, 124, 15, 16, 395, 402, 62, 17, 321, 375, 86, 104, 381, 125},
{175, 283, 6, 27, 13, 34, 44, 102, 136, 78, 82, 160, 66, 57},
{140, 53, 411, 403, 26, 41, 395, 32, 193, 156, 110, 132, 89, 147},
{24, 23, 27, 37, 51, 38, 20, 381, 56, 45, 396, 373, 78, 82},
}
},
{
"EVX2_FOXA1_TCGCTT40NTCT_YWII_NTAATTRNNNNNNRYAAAYAN_1_3",
21,
{
{35, 32, 213, 213, 24, 41, 204, 29, 20, 48, 65, 123, 91, 44, 5, 213, 213, 213, 1, 213, 79},
{58, 94, 65, 16, 5, 62, 1, 30, 88, 72, 12, 13, 12, 7, 73, 61, 21, 8, 130, 6, 43},
{102, 12, 40, 9, 12, 32, 9, 122, 69, 50, 11, 62, 22, 169, 0, 4, 7, 19, 6, 15, 39},
{18, 213, 15, 23, 213, 213, 9, 32, 36, 44, 125, 16, 89, 10, 140, 30, 4, 49, 83, 12, 52},
}
},
{
"EVX2_GMEB2_TCGCTT40NTCT_YRI_NACGTCAATTAN_1_3",
12,
{
{43, 164, 18, 33, 19, 78, 164, 164, 8, 24, 164, 34},
{27, 31, 164, 12, 47, 164, 52, 36, 5, 47, 1, 28},
{32, 144, 38, 164, 51, 16, 80, 14, 4, 25, 12, 59},
{62, 31, 21, 5, 164, 130, 28, 12, 164, 164, 19, 43},
}
},
{
"EVX2_PAX2_TCGCTT40NTCT_YZII_NGTCACGSNYCATTAN_1_3",
16,
{
{138, 60, 331, 77, 1095, 45, 180, 41, 296, 46, 267, 1095, 81, 14, 1095, 347},
{579, 44, 226, 1095, 18, 1095, 30, 764, 417, 311, 1095, 0, 122, 122, 11, 375},
{239, 1095, 30, 33, 54, 22, 1095, 331, 196, 8, 337, 156, 128, 16, 321, 356},
{138, 421, 1095, 423, 29, 294, 11, 24, 185, 784, 68, 1, 1095, 1095, 85, 17},
}
},
{
"EVX2_PAX2_TCGCTT40NTCT_YZII_YMATTACACGSNYSANYRN_2_3",
19,
{
{467, 1410, 2616, 52, 85, 2460, 618, 2481, 61, 194, 54, 1026, 95, 148, 2498, 508, 113, 925, 889},
{863, 1099, 221, 169, 332, 146, 2349, 541, 2540, 78, 2144, 340, 672, 1392, 72, 762, 673, 83, 1120},
{402, 692, 479, 58, 447, 126, 294, 484, 43, 2668, 573, 226, 20, 1289, 1031, 532, 122, 1755, 689},
{1729, 316, 162, 2707, 2560, 1223, 1290, 652, 744, 63, 41, 1141, 2043, 190, 35, 931, 2017, 198, 35},
}
},
{
"Esrra_HT-SELEX_TAGCTC20NCG_AC_RAGGTCANTCAAGGTCA_2_4",
17,
{
{222, 728, 0, 0, 160, 0, 788, 4, 5, 220, 779, 778, 0, 6, 5, 0, 792},
{0, 0, 0, 3, 0, 782, 0, 96, 128, 709, 0, 0, 0, 0, 1, 876, 21},
{231, 25, 862, 850, 6, 45, 115, 365, 21, 66, 0, 5, 880, 879, 0, 4, 64},
{314, 0, 2, 18, 785, 408, 0, 347, 773, 0, 0, 0, 3, 0, 779, 126, 0},
}
},
{
"FERD3L_HT-SELEX_TAAATT40NCTG_KW_GYNNCAGCTGNNAC_1_3",
14,
{
{2158, 450, 14384, 15390, 36, 29605, 0, 3649, 81, 0, 1268, 103, 29605, 0},
{68, 20049, 2443, 9363, 29605, 126, 841, 29605, 129, 0, 3878, 8664, 809, 29605},
{29605, 348, 12703, 3142, 0, 118, 29605, 471, 210, 29605, 3395, 5920, 9815, 0},
{225, 9557, 74, 1710, 0, 144, 4691, 0, 29605, 0, 21065, 14919, 958, 48},
}
},
{
"FEV_TEAD4_TTGCTC40NGAA_YJII_NCCGGAAATNNNNNRMATTCCN_1_3",
22,
{
{248, 99, 85, 14, 8, 716, 716, 716, 7, 326, 56, 53, 129, 167, 435, 253, 716, 6, 376, 47, 39, 296},
{76, 716, 716, 10, 9, 0, 173, 22, 210, 40, 505, 331, 97, 152, 56, 463, 5, 1, 3, 716, 716, 46},
{310, 137, 36, 716, 716, 14, 2, 228, 29, 236, 87, 108, 91, 244, 281, 51, 38, 26, 104, 62, 4, 163},
{83, 61, 2, 5, 26, 25, 15, 9, 716, 114, 69, 224, 399, 153, 111, 0, 3, 716, 716, 52, 206, 210},
}
},
{
"FIGLA_BACH2_TTAGCG40NAGA_YACIIII_NCACCTGNNRTGASTCAN_1_3",
18,
{
{153, 13, 596, 15, 48, 14, 22, 110, 109, 419, 3, 6, 596, 32, 11, 32, 596, 32},
{211, 596, 14, 596, 596, 16, 11, 141, 275, 74, 3, 0, 84, 349, 3, 596, 3, 207},
{136, 14, 13, 317, 578, 29, 596, 170, 131, 178, 3, 596, 2, 248, 84, 0, 8, 88},
{96, 14, 8, 36, 14, 596, 17, 175, 81, 13, 596, 24, 11, 14, 596, 2, 3, 270},
}
},
{
"FIGLA_ETV1_TTAGCG40NAGA_YRIIII_NCAGGTGNCGGAWRYN_1_3",
16,
{
{95, 21, 351, 13, 28, 8, 23, 53, 83, 13, 9, 351, 236, 76, 25, 79},
{83, 351, 43, 177, 125, 9, 4, 116, 351, 9, 14, 13, 20, 30, 120, 56},
{115, 15, 35, 351, 351, 16, 351, 149, 39, 351, 351, 23, 20, 275, 46, 139},
{57, 10, 16, 40, 14, 351, 25, 33, 36, 6, 17, 15, 115, 14, 231, 77},
}
},
{
"FIGLA_ETV1_TTAGCG40NAGA_YRIIII_NCAGGTGNNCGGAWRYN_1_3",
17,
{
{112, 19, 434, 18, 29, 6, 16, 123, 71, 114, 7, 9, 434, 273, 95, 30, 97},
{105, 434, 51, 259, 188, 17, 5, 36, 163, 434, 7, 15, 15, 40, 44, 142, 82},
{144, 20, 32, 434, 434, 16, 434, 204, 160, 49, 434, 434, 26, 20, 339, 90, 168},
{73, 17, 13, 33, 17, 434, 31, 71, 40, 23, 8, 13, 26, 161, 13, 292, 87},
}
},
{
"FIGLA_EVX2_TTAGCG40NAGA_YZIIII_CAGGTRATTA_1_3",
10,
{
{123, 378, 75, 84, 3, 65, 378, 80, 210, 378},
{378, 69, 253, 198, 25, 38, 187, 48, 175, 159},
{134, 88, 378, 378, 0, 313, 298, 64, 182, 211},
{123, 98, 74, 48, 378, 5, 303, 378, 378, 206},
}
},
{
"FIGLA_FLI1_TTAGCG40NAGA_YYIII_NCGGAARCAGGTGN_1_3",
14,
{
{97, 210, 5, 7, 479, 479, 224, 13, 479, 57, 137, 35, 56, 77},
{178, 479, 7, 8, 20, 58, 73, 479, 70, 252, 332, 77, 30, 115},
{150, 115, 479, 479, 19, 31, 255, 17, 130, 479, 479, 58, 479, 153},
{53, 46, 12, 23, 19, 218, 24, 112, 47, 87, 101, 479, 117, 134},
}
},
{
"FIGLA_FOXD3_TGACGG40NCTC_YWIIII_NCACCTGNRYAAAYAN_1_3",
16,
{
{55, 21, 211, 45, 5, 3, 60, 75, 122, 49, 211, 211, 211, 7, 211, 55},
{58, 211, 1, 211, 211, 2, 2, 33, 35, 91, 67, 55, 20, 172, 34, 48},
{56, 1, 9, 191, 68, 0, 211, 36, 89, 3, 7, 7, 35, 7, 48, 48},
{42, 10, 9, 27, 21, 211, 6, 66, 15, 119, 48, 25, 25, 38, 46, 61},
}
},
{
"FIGLA_HT-SELEX_AGATA14N_U_NNCACCTGNN_1_4",
10,
{
{886, 690, 0, 1780, 0, 9, 56, 36, 154, 455},
{270, 693, 1780, 46, 1780, 1780, 0, 33, 225, 283},
{175, 160, 0, 0, 527, 311, 17, 1780, 569, 289},
{449, 237, 29, 14, 0, 0, 1780, 65, 832, 753},
}
},
{
"FIGLA_ONECUT1_TGACGG40NCTC_YJII_CASSTGNNNNNNATCGAT_1_3",
18,
{
{96, 1255, 24, 112, 21, 26, 260, 341, 350, 285, 258, 340, 1255, 105, 48, 222, 1255, 123},
{1255, 53, 641, 597, 55, 20, 312, 267, 329, 359, 371, 174, 59, 81, 1255, 70, 71, 216},
{33, 66, 614, 659, 53, 1255, 376, 305, 274, 331, 329, 383, 216, 91, 75, 1255, 66, 95},
{33, 56, 90, 20, 1255, 72, 307, 343, 303, 280, 297, 359, 106, 1255, 330, 55, 89, 1255},
}
},
{
"FIGLA_TEAD4_TTAGCG40NAGA_YJII_NCASSTGNNNATTCCN_1_3",
16,
{
{287, 80, 1042, 38, 92, 26, 38, 161, 444, 292, 1042, 135, 802, 177, 201, 366},
{311, 1042, 46, 629, 536, 62, 25, 351, 104, 594, 126, 98, 112, 1042, 1042, 160},
{273, 14, 64, 413, 506, 41, 1042, 242, 395, 124, 188, 86, 515, 242, 148, 236},
{172, 23, 24, 78, 31, 1042, 73, 288, 98, 33, 68, 1042, 1042, 150, 385, 279},
}
},
{
"FLI1_ETV7_CAP-SELEX_TTTACT40NACA_AAC_NSMGGACGGAYNTCCKSN_2_2",
18,
{
{1195, 545, 1188, 52, 57, 3646, 1591, 32, 0, 3654, 969, 1215, 28, 18, 8, 126, 437, 616},
{812, 1776, 2253, 0, 8, 49, 2986, 0, 33, 28, 847, 11, 8, 3654, 3628, 603, 1317, 939},
{999, 1501, 585, 3644, 3631, 64, 21, 3652, 3653, 18, 19, 1195, 7, 1, 0, 2400, 1846, 1035},
{652, 509, 161, 32, 22, 24, 17, 6, 28, 4, 2473, 1238, 3641, 7, 61, 1039, 753, 1069},
}
},
{
"FLI1_FOXI1_CAP-SELEX_TACGGT40NTAC_AAC_RCCGGATGTTKWY_1_3",
13,
{
{2125, 937, 522, 0, 0, 3657, 1697, 446, 41, 247, 284, 2879, 230},
{607, 3657, 3657, 2, 18, 8, 2, 6, 139, 65, 25, 495, 2244},
{1532, 1195, 0, 3657, 3657, 3, 21, 3657, 9, 559, 1277, 372, 967},
{1183, 370, 0, 12, 29, 8, 3657, 11, 3657, 3657, 2380, 778, 1413},
}
},
{
"FLI1_TBX21_TTAAAT40NAAT_YYI_NCCGGAWRTNACACCTN_2_3",
17,
{
{1793, 859, 605, 459, 530, 2060, 1322, 828, 13, 705, 1869, 0, 2041, 18, 90, 63, 622},
{69, 1894, 1975, 420, 228, 210, 68, 224, 239, 1140, 138, 2064, 0, 2063, 1818, 301, 769},
{137, 446, 172, 1982, 1942, 176, 100, 1093, 0, 174, 281, 0, 59, 14, 240, 49, 187},
{64, 168, 377, 630, 204, 202, 731, 685, 1892, 43, 107, 0, 0, 13, 171, 1862, 485},
}
},
{
"FOSL1_HT-SELEX_TGACGG40NCTC_KAE_NRTGANTCAYN_1_4",
11,
{
{168, 654, 0, 0, 972, 389, 91, 28, 972, 40, 200},
{208, 73, 26, 76, 168, 62, 66, 972, 10, 351, 374},
{383, 318, 0, 972, 33, 101, 109, 61, 45, 130, 232},
{213, 45, 972, 17, 83, 421, 972, 0, 3, 621, 167},
}
},
{
"FOXA1_HT-SELEX_TTCTAA40NAAT_KN_TRNGTAAACA_1_3b1",
10,
{
{960, 813, 444, 173, 8, 1455, 1455, 1455, 4, 1455},
{285, 128, 128, 16, 623, 545, 526, 41, 1455, 20},
{163, 642, 222, 1455, 29, 21, 10, 59, 40, 97},
{1455, 150, 661, 67, 1455, 46, 104, 41, 822, 18},
}
},
{
"FOXA2_HT-SELEX_TAGCTG40NCTA_KT_NWNWGTMAATATTKRYNYWN_2_4",
20,
{
{724, 1351, 982, 1128, 366, 116, 1172, 3127, 3232, 4, 3159, 89, 113, 420, 1758, 383, 906, 485, 1661, 840},
{920, 796, 762, 567, 132, 853, 2059, 331, 12, 334, 19, 53, 27, 33, 69, 2178, 775, 1372, 422, 770},
{797, 464, 908, 780, 3042, 52, 37, 0, 19, 0, 329, 77, 292, 1402, 1438, 211, 772, 512, 736, 856},
{821, 1559, 609, 1733, 266, 3006, 160, 44, 93, 3179, 1, 3213, 3142, 1762, 93, 936, 807, 1611, 1275, 796},
}
},
{
"FOXA2_ISX_TCACCA40NATG_YUIIII_NTAATTRNNNNGYAAAYAN_1_3",
19,
{
{70, 55, 420, 420, 43, 55, 141, 120, 185, 179, 123, 128, 7, 420, 420, 420, 1, 420, 132},
{135, 52, 15, 5, 30, 112, 46, 119, 51, 41, 79, 35, 171, 167, 77, 10, 272, 25, 93},
{95, 22, 76, 6, 29, 140, 279, 90, 20, 120, 86, 420, 3, 10, 12, 31, 4, 41, 70},
{120, 420, 47, 21, 420, 420, 27, 91, 164, 80, 132, 66, 248, 49, 34, 166, 148, 35, 125},
}
},
{
"FOXA2_ISX_TCACCA40NATG_YUIIII_NTAATTRNNNNNGYAAAYAN_1_3",
20,
{
{90, 67, 461, 461, 24, 93, 190, 122, 187, 223, 150, 117, 155, 7, 461, 461, 461, 4, 461, 164},
{152, 60, 22, 7, 15, 76, 39, 120, 52, 31, 105, 104, 45, 210, 164, 136, 13, 286, 19, 102},
{102, 16, 65, 15, 45, 228, 271, 126, 41, 35, 116, 114, 461, 5, 15, 7, 29, 1, 31, 89},
{116, 461, 75, 23, 461, 461, 32, 92, 180, 171, 90, 126, 62, 251, 44, 30, 124, 175, 38, 106},
}
},
{
"FOXA2_ONECUT1_TCACCA40NATG_YJII_GTAAAYANATCRAT_1_3",
14,
{
{40, 23, 175, 175, 175, 6, 175, 85, 175, 22, 25, 75, 175, 23},
{31, 71, 174, 32, 3, 122, 16, 13, 10, 14, 175, 10, 9, 22},
{175, 24, 5, 16, 5, 3, 27, 56, 26, 10, 7, 99, 6, 7},
{43, 175, 27, 23, 25, 53, 33, 21, 18, 175, 34, 6, 9, 175},
}
},
{
"FOXA2_TEAD4_TAGGTC40NACG_YJII_TRTTTNNNNNNNNCATTCC_1_3",
19,
{
{10, 39, 12, 7, 9, 34, 4, 19, 8, 32, 19, 12, 31, 19, 65, 3, 46, 4, 6},
{13, 2, 7, 10, 14, 5, 43, 16, 17, 6, 13, 23, 2, 65, 1, 3, 1, 65, 65},
{5, 26, 0, 32, 20, 23, 8, 10, 13, 5, 18, 15, 29, 7, 5, 3, 16, 7, 4},
{65, 1, 65, 65, 65, 3, 10, 20, 26, 22, 15, 16, 3, 2, 0, 65, 65, 7, 29},
}
},
{
"FOXB1_ELF5_TAAGGG40NACC_YYI_NRYAAATAAGGAARTN_2_3",
16,
{
{265, 305, 56, 1150, 1253, 1273, 35, 1269, 1185, 86, 67, 1265, 1200, 515, 310, 615},
{88, 96, 433, 407, 161, 20, 964, 53, 334, 68, 136, 47, 228, 74, 294, 122},
{330, 936, 56, 145, 57, 33, 64, 83, 198, 1270, 1260, 83, 63, 757, 245, 355},
{596, 130, 841, 67, 106, 56, 972, 16, 109, 73, 170, 77, 203, 43, 995, 188},
}
},
{
"FOXB1_HT-SELEX_TGAGCA30NCGA_AI_GAATGACACRGCGN_2_3",
14,
{
{143, 500, 524, 0, 27, 533, 17, 540, 4, 350, 101, 104, 106, 351},
{88, 53, 4, 13, 0, 12, 682, 2, 675, 47, 18, 603, 61, 123},
{704, 63, 18, 5, 849, 10, 0, 14, 11, 258, 791, 91, 705, 87},
{147, 41, 25, 786, 11, 5, 79, 0, 5, 34, 29, 58, 191, 60},
}
},
{
"FOXB1_ISX_TGCCGG40NCAG_YUIIII_NTAATGNNNNGTAAAYAN_1_3",
18,
{
{237, 210, 1010, 1010, 40, 280, 353, 450, 618, 297, 170, 10, 1010, 1010, 1010, 0, 1010, 296},
{286, 91, 30, 28, 210, 268, 281, 80, 58, 60, 27, 377, 513, 139, 13, 654, 32, 248},
{219, 47, 68, 41, 34, 1010, 162, 25, 222, 149, 1010, 8, 10, 2, 18, 10, 49, 195},
{268, 1010, 111, 68, 1010, 494, 214, 455, 112, 504, 45, 1010, 26, 35, 64, 356, 39, 270},
}
},
{
"FOXB1_RUNX2_TAAGGG40NACC_YII_NAACCGCANNNNRYAAAYAN_2_3",
20,
{
{1056, 1757, 1887, 230, 287, 644, 115, 1857, 752, 566, 795, 917, 911, 92, 1883, 1816, 1917, 69, 1914, 804},
{197, 240, 257, 1918, 1898, 321, 1893, 550, 717, 29, 118, 386, 278, 936, 808, 360, 140, 724, 171, 233},
{54, 309, 156, 169, 129, 1800, 123, 251, 336, 96, 725, 101, 1001, 9, 16, 20, 87, 76, 72, 180},
{629, 274, 103, 109, 127, 136, 150, 149, 131, 1245, 298, 532, 103, 999, 77, 147, 53, 1204, 150, 719},
}
},
{
"FOXB1_TBX21_TGCCGG40NCAG_YYI_NAGGTGTTRTTTACWYWN_2_3",
18,
{
{1000, 2563, 639, 141, 82, 200, 419, 80, 1510, 251, 221, 142, 2523, 499, 1632, 299, 1413, 974},
{369, 198, 659, 253, 296, 115, 235, 68, 1, 160, 31, 85, 34, 2556, 305, 1074, 119, 350},
{732, 602, 2406, 2677, 77, 2713, 158, 89, 1241, 54, 954, 936, 980, 129, 215, 217, 287, 720},
{653, 438, 656, 313, 2687, 194, 2620, 2737, 18, 2663, 2535, 2458, 167, 906, 995, 1572, 1233, 710},
}
},
{
"FOXB1_TBX21_TGCCGG40NCAG_YYI_NAGGTGTWRWGTAAAYA_2_3",
17,
{
{839, 1892, 551, 151, 117, 124, 285, 410, 1389, 643, 636, 78, 1813, 1832, 1951, 17, 1951},
{281, 238, 573, 239, 335, 130, 322, 159, 40, 81, 101, 518, 881, 708, 51, 1039, 74},
{474, 428, 1737, 1982, 115, 2011, 70, 126, 617, 266, 1897, 38, 95, 51, 87, 81, 118},
{431, 342, 530, 230, 1965, 95, 1925, 1570, 76, 1303, 413, 1922, 208, 292, 200, 962, 195},
}
},
{
"FOXB1_TFAP2C_TAAGGG40NACC_YXIIII_NGTAAATAGCCNNNGGCN_2_3",
18,
{
{146, 209, 98, 639, 665, 690, 24, 666, 94, 2, 2, 61, 126, 291, 265, 6, 95, 214},
{118, 133, 519, 349, 333, 70, 275, 175, 226, 704, 691, 217, 218, 127, 9, 11, 575, 141},
{171, 659, 123, 98, 87, 95, 44, 130, 628, 3, 2, 163, 220, 210, 662, 706, 458, 189},
{272, 174, 641, 114, 129, 88, 668, 138, 117, 4, 205, 266, 144, 79, 4, 0, 129, 164},
}
},
{
"FOXB1_TGIF2LX_TGCCGG40NCAG_YVII_NYMAATATTGACAN_1_3",
14,
{
{581, 106, 1480, 1765, 1765, 13, 1765, 51, 46, 14, 1765, 8, 1765, 105},
{298, 1186, 285, 149, 84, 147, 8, 16, 4, 0, 6, 1765, 80, 780},
{590, 47, 23, 64, 60, 33, 172, 53, 9, 1765, 24, 15, 193, 212},
{296, 579, 138, 80, 111, 1765, 15, 1765, 1765, 187, 31, 64, 176, 669},
}
},
{
"FOXC2_ELK3_TGACGT40NAGC_YAFI_NRMMGGAARNRHAAAYAN_1_3",
18,
{
{97, 187, 90, 69, 66, 111, 290, 290, 168, 24, 145, 59, 290, 290, 290, 21, 290, 105},
{85, 54, 201, 221, 39, 30, 23, 16, 24, 125, 47, 66, 123, 46, 43, 186, 36, 51},
{55, 103, 55, 6, 290, 290, 9, 0, 122, 30, 145, 16, 17, 52, 22, 9, 25, 61},
{53, 83, 53, 12, 12, 63, 35, 81, 40, 111, 13, 165, 92, 37, 30, 104, 21, 73},
}
},
{
"FOXC2_HT-SELEX_TCAGAA40NAGG_KO_NWANRTAAACAN_1_4",
12,
{
{684, 1648, 3239, 957, 1533, 350, 3239, 3239, 3239, 0, 3239, 1460},
{837, 938, 1120, 1253, 18, 2348, 1499, 326, 0, 3239, 0, 849},
{815, 270, 1365, 466, 1706, 0, 9, 15, 145, 0, 27, 325},
{902, 1591, 512, 563, 0, 3239, 2, 63, 0, 268, 0, 605},
}
},
{
"FOXC2_HT-SELEX_TGAGTG30NTGA_AI_RTAAAYAAACA_1_3",
11,
{
{5819, 2704, 12889, 12889, 12889, 83, 12889, 12889, 12889, 1180, 12889},
{1413, 1991, 1385, 471, 47, 4849, 184, 218, 195, 12889, 590},
{7070, 207, 147, 258, 892, 24, 46, 120, 398, 609, 740},
{1727, 12889, 127, 272, 78, 8040, 38, 324, 888, 3364, 777},
}
},
{
"FOXC2_TBX21_TGACGT40NAGC_YYI_NWRNRYAAACATNACACCTN_2_3",
20,
{
{163, 537, 827, 687, 973, 561, 1408, 1425, 1430, 261, 1411, 91, 388, 1280, 10, 1442, 66, 258, 160, 382},
{205, 324, 172, 297, 124, 305, 349, 166, 51, 1288, 72, 178, 506, 82, 1451, 6, 1445, 1299, 261, 469},
{478, 237, 559, 253, 474, 68, 119, 89, 36, 122, 128, 14, 206, 416, 9, 107, 44, 186, 75, 131},
{604, 827, 206, 213, 136, 1086, 446, 308, 168, 809, 285, 1391, 350, 143, 15, 11, 21, 370, 1274, 468},
}
},
{
"FOXC2_TCF3_TGACGT40NAGC_YIII_NCACCTGNAATAAYAN_1_3",
16,
{
{699, 18, 1752, 11, 22, 4, 70, 751, 1752, 1752, 1150, 1752, 1752, 7, 1752, 508},
{303, 1752, 30, 1752, 1752, 52, 10, 329, 344, 228, 1087, 52, 7, 1125, 22, 452},
{605, 7, 44, 501, 111, 11, 1752, 168, 385, 22, 15, 30, 93, 18, 97, 284},
{146, 14, 25, 32, 41, 1752, 10, 504, 78, 81, 1752, 17, 22, 628, 60, 508},
}
},
{
"FOXD2_HT-SELEX_TCGCCG40NTGC_KO_NAACAATAAYAWWN_1_4",
14,
{
{2223, 4851, 4851, 393, 4851, 4851, 38, 4851, 4851, 0, 4851, 1443, 1032, 1815},
{1014, 83, 9, 4851, 113, 348, 307, 13, 0, 3036, 3, 537, 607, 612},
{229, 9, 256, 1553, 855, 0, 13, 4, 21, 0, 730, 418, 415, 972},
{1385, 2516, 87, 100, 7, 20, 4851, 0, 73, 1815, 55, 3408, 3819, 1452},
}
},
{
"FOXD2_TBX6_TGTTTC40NTTA_YAAII_NTGTTTNYNNNNNNGGTGTGRN_2_3",
22,
{
{59, 65, 40, 47, 43, 211, 120, 47, 60, 19, 137, 97, 54, 184, 77, 0, 7, 0, 34, 35, 230, 118},
{36, 85, 51, 74, 42, 73, 4, 129, 53, 44, 13, 30, 72, 15, 69, 5, 46, 1, 66, 177, 14, 51},
{108, 64, 296, 75, 151, 177, 101, 62, 90, 32, 46, 101, 94, 74, 278, 303, 8, 306, 32, 197, 66, 56},
{99, 288, 28, 295, 288, 252, 76, 166, 99, 207, 106, 75, 83, 30, 39, 16, 299, 0, 290, 289, 36, 77},
}
},
{
"FOXD3_HT-SELEX_TTGCTT40NCCA_KO_NYWAYRTAAACN_1_4b0",
12,
{
{235, 158, 339, 834, 167, 326, 0, 834, 834, 834, 0, 421},
{275, 418, 144, 111, 422, 82, 53, 142, 234, 44, 834, 64},
{237, 132, 60, 408, 78, 509, 0, 37, 35, 170, 9, 92},
{87, 417, 495, 95, 413, 0, 834, 24, 135, 80, 115, 257},
}
},
{
"FOXG1_HT-SELEX_TGGTTC20NGA_AA_ATAAACAANWGTAAACA_2_4",
17,
{
{233, 3, 248, 248, 248, 0, 248, 249, 14, 129, 19, 2, 253, 253, 253, 0, 262},
{0, 9, 5, 0, 0, 186, 0, 0, 33, 2, 0, 0, 0, 0, 0, 196, 1},
{169, 0, 0, 0, 0, 0, 0, 2, 23, 112, 447, 0, 0, 0, 0, 0, 0},
{2, 308, 0, 0, 2, 4, 0, 0, 224, 151, 0, 311, 0, 0, 0, 0, 1},
}
},
{
"FOXG1_Methyl-HT-SELEX_TAGGCC40NTAT_KS_NAYRTAAACAN_1_4",
11,
{
{2582, 6256, 0, 912, 275, 6256, 6256, 6256, 0, 6256, 1592},
{1350, 603, 5482, 31, 3290, 3208, 1956, 172, 6256, 109, 2161},
{682, 2330, 226, 5344, 0, 81, 118, 276, 0, 1582, 656},
{1643, 494, 774, 0, 6256, 157, 246, 62, 754, 23, 1847},
}
},
{
"FOXI1_ELF2_TTATAA40NGTG_YSIII_NAGAAAACCGAAWN_2_3",
14,
{
{169, 459, 134, 601, 609, 602, 613, 7, 64, 17, 606, 598, 236, 273},
{248, 67, 49, 10, 25, 12, 3, 608, 601, 23, 15, 11, 52, 215},
{149, 110, 519, 46, 0, 21, 5, 5, 63, 606, 88, 16, 27, 18},
{43, 114, 39, 40, 11, 14, 0, 10, 0, 13, 10, 5, 332, 103},
}
},
{
"FOXI1_ELF2_TTATAA40NGTG_YSIII_NRTAAACAGGAAGTN_2_3",
15,
{
{65, 124, 114, 335, 331, 346, 28, 345, 64, 51, 352, 341, 197, 139, 109},
{115, 63, 127, 114, 69, 40, 343, 133, 51, 34, 30, 41, 106, 184, 56},
{73, 228, 105, 53, 40, 69, 26, 17, 346, 352, 36, 32, 305, 92, 124},
{105, 32, 327, 62, 110, 65, 67, 2, 52, 54, 41, 78, 65, 287, 70},
}
},
{
"FOXI1_GCM1_TTATAA40NGTG_YACII_NRTAAATANGGGYN_1_3",
14,
{
{81, 167, 100, 547, 547, 547, 4, 547, 193, 123, 2, 6, 107, 186},
{153, 73, 124, 159, 89, 17, 86, 33, 176, 86, 5, 6, 245, 97},
{123, 380, 84, 59, 72, 34, 3, 78, 99, 547, 547, 547, 76, 139},
{190, 38, 547, 66, 52, 4, 547, 2, 79, 253, 19, 30, 301, 124},
}
},
{
"FOXI1_HT-SELEX_TCGGAA20NGA_AF_NTGTTTACRGTAAAYAN_2_4",
17,
{
{1781, 45, 378, 0, 59, 7, 2838, 6, 915, 68, 549, 2911, 2912, 2833, 19, 2767, 2422},
{113, 4, 8, 25, 0, 0, 11, 2414, 2, 80, 13, 471, 31, 0, 2439, 115, 166},
{1043, 0, 5248, 0, 1201, 859, 0, 7, 3453, 4809, 11, 0, 0, 37, 3, 5, 99},
{161, 3310, 0, 3508, 2671, 3412, 11, 49, 0, 98, 3519, 0, 8, 81, 34, 40, 265},
}
},
{
"FOXI1_TCF3_TTATAA40NGTG_YIII_NRTAAACAGGTGN_1_3",
13,
{
{551, 902, 501, 2309, 2309, 2309, 0, 2309, 130, 336, 23, 14, 59},
{444, 216, 785, 761, 552, 186, 2309, 18, 587, 271, 15, 14, 725},
{676, 1406, 216, 318, 98, 383, 0, 4, 2309, 2309, 18, 2309, 404},
{638, 363, 2309, 363, 326, 16, 3, 0, 117, 51, 2309, 13, 1121},
}
},
{
"FOXJ2_HOXB13_CAP-SELEX_TACGCA40NAAT_AAF_NTTTATNRNTMAACA_1_2",
15,
{
{26, 12, 33, 118, 281, 56, 47, 148, 36, 163, 173, 281, 281, 10, 281},
{37, 10, 0, 24, 0, 126, 42, 0, 25, 71, 108, 12, 0, 281, 1},
{53, 18, 0, 5, 37, 0, 104, 133, 186, 114, 11, 27, 40, 1, 46},
{165, 281, 281, 281, 36, 281, 88, 98, 34, 281, 21, 54, 0, 93, 75},
}
},
{
"FOXJ2_HOXB13_CAP-SELEX_TACGCA40NAAT_AAF_RTAAACAYNRTAAAN_1_2b0",
15,
{
{101, 120, 213, 213, 213, 28, 213, 39, 65, 118, 31, 213, 213, 213, 94},
{52, 99, 100, 87, 12, 213, 63, 92, 91, 18, 41, 20, 20, 35, 46},
{111, 53, 8, 7, 40, 18, 47, 22, 14, 95, 12, 39, 7, 19, 36},
{22, 213, 24, 45, 29, 60, 12, 120, 42, 56, 213, 89, 37, 51, 37},
}
},
{
"FOXJ2_HOXB13_CAP-SELEX_TACGCA40NAAT_AAF_RTAAACWNATWAAA_1_3b1",
14,
{
{311, 0, 763, 763, 763, 16, 399, 296, 763, 0, 565, 763, 763, 763},
{71, 139, 184, 132, 33, 763, 130, 175, 13, 24, 22, 2, 28, 224},
{453, 126, 33, 46, 145, 42, 67, 0, 245, 134, 0, 0, 0, 153},
{68, 763, 12, 64, 0, 0, 364, 296, 19, 763, 198, 0, 18, 169},
}
},
{
"FOXJ2_HOXB13_CAP-SELEX_TACGCA40NAAT_AAF_TTTWATNRNMAACA_1_3b1",
14,
{
{272, 7, 24, 270, 888, 28, 111, 465, 151, 357, 888, 888, 88, 888},
{60, 74, 0, 94, 0, 360, 25, 92, 246, 531, 277, 0, 888, 175},
{416, 89, 11, 53, 0, 66, 319, 424, 141, 0, 38, 56, 20, 162},
{888, 888, 888, 619, 156, 888, 433, 37, 350, 33, 111, 192, 159, 67},
}
},
{
"FOXJ2_HT-SELEX_TATGCT40NACT_KR_NWWGTTGTAAAYAN_2_2",
14,
{
{22238, 19285, 820, 24229, 385, 138, 578, 1562, 67265, 69395, 71228, 539, 69097, 22596},
{10779, 13605, 469, 0, 0, 131, 0, 1016, 10608, 4710, 500, 37367, 1653, 14853},
{12406, 16539, 855, 60431, 75, 286, 71240, 523, 62, 0, 522, 3047, 1643, 16974},
{26325, 35153, 70441, 961, 71518, 71541, 356, 70485, 104, 301, 0, 33360, 2075, 17326},
}
},
{
"FOXJ2_HT-SELEX_TGACGA20NGA_W_RTAAACAATAAAYA_2_3",
14,
{
{1450, 447, 4130, 4328, 4383, 28, 4410, 3690, 1228, 3649, 4377, 4435, 411, 4512},
{154, 200, 557, 52, 16, 4041, 4, 31, 164, 1806, 149, 356, 3979, 25},
{5450, 61, 3, 6, 8, 4, 8, 1926, 40, 87, 56, 73, 20, 68},
{16, 6373, 117, 67, 18, 519, 14, 25, 6354, 250, 43, 107, 299, 46},
}
},
{
"FOXJ2_HT-SELEX_TGACGA20NGA_W_RTAAACAA_1_2",
8,
{
{615, 113, 1440, 1440, 1440, 20, 1440, 1440},
{52, 251, 256, 90, 0, 1440, 0, 424},
{825, 21, 19, 0, 2, 2, 13, 200},
{16, 1440, 8, 17, 28, 124, 0, 430},
}
},
{
"FOXJ2_HT-SELEX_TGACGA20NGA_W_RTAAACAWMAACA_2_3",
13,
{
{3291, 725, 9548, 9788, 9848, 145, 9888, 4312, 6039, 9568, 9926, 1388, 10064},
{277, 897, 530, 217, 88, 8538, 26, 238, 2998, 789, 328, 8951, 241},
{12429, 125, 46, 131, 57, 56, 327, 135, 98, 219, 363, 181, 356},
{60, 14145, 681, 578, 105, 1656, 9, 7924, 1395, 1336, 130, 1143, 246},
}
},
{
"FOXJ2_PITX1_CAP-SELEX_TGGCAG40NCCT_AAF_NTAATCCNNWMAACA_1_3b1",
15,
{
{51, 16, 387, 387, 0, 0, 0, 60, 129, 274, 181, 387, 387, 135, 387},
{160, 39, 0, 0, 0, 387, 387, 194, 41, 58, 206, 86, 11, 387, 0},
{36, 15, 16, 0, 0, 26, 36, 81, 114, 70, 16, 21, 67, 28, 103},
{140, 387, 32, 46, 387, 0, 51, 53, 104, 113, 37, 18, 77, 69, 62},
}
},
{
"FOXJ2_PITX1_CAP-SELEX_TGGCAG40NCCT_AAF_TAAACAGGATTA_1_3b1",
12,
{
{48, 189, 189, 189, 23, 189, 26, 41, 189, 0, 4, 189},
{23, 3, 0, 3, 189, 29, 0, 7, 24, 0, 19, 16},
{0, 0, 8, 12, 6, 16, 189, 189, 9, 0, 2, 12},
{189, 58, 28, 28, 63, 60, 47, 0, 0, 189, 189, 11},
}
},
{
"FOXJ3_TBX21_CAP-SELEX_TCCTCC40NCTC_AAE_NNGYGNNNNNNNNWAACAACACNN_1_3",
24,
{
{5000, 3741, 802, 23, 227, 2084, 1527, 7195, 4630, 3261, 4731, 4282, 5200, 4024, 10235, 10235, 26, 10235, 10235, 28, 10235, 726, 2351, 2704},
{1182, 2321, 4135, 3213, 0, 1622, 2072, 64, 1964, 1209, 1964, 835, 1271, 1433, 824, 28, 10235, 191, 482, 10235, 31, 10235, 4865, 2749},
{2364, 3275, 10235, 106, 10235, 512, 2690, 2599, 1480, 2039, 1321, 3143, 1466, 257, 29, 3324, 80, 331, 258, 0, 1997, 1342, 1119, 595},
{1689, 898, 1178, 7022, 20, 6017, 3945, 376, 2161, 3725, 2218, 1974, 2297, 6211, 979, 885, 1780, 87, 405, 412, 0, 140, 1899, 4187},
}
},
{
"FOXJ3_TBX21_CAP-SELEX_TCCTCC40NCTC_AAE_WAACAACACMY_1_3",
11,
{
{4839, 11123, 11123, 226, 11123, 11123, 712, 11123, 1847, 3359, 3438},
{1926, 726, 0, 11123, 269, 492, 11123, 86, 11123, 7764, 3585},
{277, 215, 1445, 54, 374, 349, 224, 1030, 475, 1164, 445},
{6284, 930, 915, 2461, 55, 1043, 430, 267, 156, 2453, 7538},
}
},
{
"FOXK1_HT-SELEX_GACAG14N_S_CGGACACAAT_2_4",
10,
{
{49, 47, 6, 3046, 0, 3126, 0, 3248, 3306, 133},
{3958, 34, 67, 0, 4193, 0, 3344, 15, 0, 11},
{97, 5536, 5202, 3, 0, 2, 23, 23, 6, 219},
{53, 0, 178, 0, 0, 0, 33, 40, 35, 3772},
}
},
{
"FOXK1_HT-SELEX_TACCGA40NATA_KO_NWYGTAAAYAN_1_2b0",
11,
{
{1013, 2027, 1045, 1320, 354, 2992, 2992, 2992, 0, 2992, 1267},
{503, 388, 1042, 175, 380, 1252, 566, 78, 2129, 52, 541},
{560, 793, 929, 2992, 104, 92, 43, 174, 0, 160, 440},
{915, 965, 1950, 0, 2992, 91, 314, 145, 862, 126, 744},
}
},
{
"FOXM1_TGACTG40NATG_YT_NYGCATCAYAACRN_1_3",
14,
{
{24, 7, 6, 0, 68, 0, 7, 68, 12, 68, 68, 7, 57, 19},
{6, 15, 6, 68, 4, 3, 68, 12, 20, 8, 6, 68, 0, 10},
{17, 15, 68, 0, 22, 4, 3, 8, 0, 20, 8, 3, 11, 20},
{21, 52, 6, 3, 6, 68, 2, 3, 48, 7, 5, 7, 2, 19},
}
},
{
"FOXN2_HT-SELEX_TGTCAG40NGAC_KV_NNGCGTSNNNNNSACGCNN_1_4b0",
19,
{
{159, 122, 29, 45, 122, 50, 68, 152, 108, 157, 180, 87, 75, 530, 75, 57, 16, 115, 153},
{112, 174, 19, 530, 22, 82, 386, 128, 143, 118, 99, 193, 154, 44, 530, 16, 530, 94, 121},
{124, 106, 530, 21, 530, 50, 144, 172, 102, 116, 142, 121, 376, 62, 23, 530, 26, 183, 101},
{136, 128, 26, 44, 64, 530, 78, 78, 177, 139, 109, 129, 65, 56, 128, 31, 33, 138, 154},
}
},
{
"FOXO1_ETV7_CAP-SELEX_TTGGTG40NTAC_AS_RWMAACAGGNNNNNNTTCCNN_1_2",
21,
{
{467, 410, 409, 967, 967, 7, 967, 101, 5, 872, 468, 381, 185, 429, 65, 223, 74, 4, 8, 109, 128},
{355, 164, 557, 60, 8, 967, 94, 5, 6, 15, 293, 170, 346, 154, 612, 5, 3, 967, 967, 170, 351},
{499, 115, 3, 5, 54, 12, 50, 967, 967, 6, 27, 317, 116, 267, 92, 166, 23, 2, 0, 416, 302},
{27, 557, 75, 11, 12, 69, 0, 6, 2, 74, 179, 98, 319, 116, 197, 967, 967, 27, 44, 272, 187},
}
},
{
"FOXO1_HOXB13_CAP-SELEX_TGCGAC40NGGT_AS_GWMAACANNSYMRTAAA_1_2",
17,
{
{314, 145, 100, 289, 289, 17, 289, 103, 93, 54, 39, 137, 192, 0, 289, 289, 289},
{228, 43, 189, 126, 7, 289, 10, 102, 88, 201, 156, 152, 10, 10, 23, 0, 69},
{289, 24, 9, 0, 34, 1, 14, 24, 71, 88, 8, 6, 96, 1, 16, 3, 15},
{16, 143, 19, 21, 7, 69, 16, 60, 37, 28, 133, 63, 14, 289, 98, 23, 46},
}
},
{
"FOXO1_HOXB13_CAP-SELEX_TGCGAC40NGGT_AS_RWMAACASYMRTWAAA_1_2",
16,
{
{75, 80, 80, 177, 177, 0, 177, 34, 13, 79, 98, 28, 119, 177, 177, 177},
{51, 30, 97, 55, 25, 177, 16, 117, 101, 99, 7, 15, 0, 1, 7, 96},
{102, 19, 0, 6, 24, 5, 1, 60, 13, 8, 79, 8, 8, 3, 5, 56},
{12, 97, 14, 30, 6, 31, 6, 27, 76, 34, 19, 177, 58, 32, 5, 90},
}
},
{
"FOXO1_HT-SELEX_TTCAGC20NTA_AF_GTAAACATGTTTAC_2_3",
14,
{
{155, 44, 283, 303, 312, 0, 311, 3, 18, 0, 1, 0, 310, 2},
{11, 5, 56, 8, 1, 269, 1, 1, 0, 0, 1, 0, 5, 279},
{338, 3, 0, 0, 0, 1, 2, 0, 535, 0, 7, 61, 12, 0},
{1, 404, 0, 1, 1, 16, 4, 428, 1, 426, 426, 416, 12, 35},
}
},
{
"FOXO1_HT-SELEX_TTCAGC20NTA_AF_TTTCCCCACACG_2_3",
12,
{
{112, 117, 30, 8, 11, 0, 8, 557, 2, 554, 48, 237},
{101, 38, 62, 482, 484, 486, 487, 8, 491, 24, 479, 140},
{138, 36, 40, 6, 3, 3, 6, 6, 0, 5, 42, 646},
{685, 742, 763, 20, 11, 4, 9, 9, 1, 0, 51, 156},
}
},
{
"FOXO1_SPDEF_CAP-SELEX_TTCTAC40NCGA_AS_WMSCGGATGTKNW_1_2",
13,
{
{187, 138, 37, 114, 8, 4, 308, 39, 86, 0, 79, 82, 112},
{29, 169, 237, 308, 0, 9, 0, 22, 16, 31, 33, 0, 40},
{39, 129, 70, 77, 308, 308, 0, 0, 308, 11, 77, 98, 82},
{121, 56, 5, 44, 10, 0, 51, 308, 9, 308, 231, 127, 196},
}
},
{
"FOXO1_TBX21_TTTGCG40NGCT_YYI_NAGGTGTNATAAACAN_1_3",
16,
{
{38, 126, 51, 2, 6, 0, 21, 6, 126, 86, 126, 126, 126, 111, 126, 41},
{18, 3, 37, 10, 1, 3, 54, 28, 1, 37, 65, 1, 53, 126, 15, 21},
{28, 7, 126, 126, 0, 126, 5, 65, 38, 10, 4, 33, 69, 65, 7, 33},
{41, 26, 20, 4, 126, 0, 126, 28, 0, 126, 7, 32, 58, 67, 44, 30},
}
},
{
"FOXP1_HT-SELEX_TACCCT40NTTA_KT_NTGTTTRNNNNNNNNNNNNNNNNWCAACAN_1_4",
30,
{
{1514, 177, 1628, 118, 237, 1, 3449, 19, 809, 3055, 610, 1317, 1723, 1528, 1510, 1486, 1743, 739, 1172, 4766, 269, 1832, 1421, 4587, 2583, 5930, 5930, 0, 5930, 1884},
{1218, 131, 2, 253, 25, 0, 64, 3202, 2012, 207, 980, 1650, 1948, 1665, 1344, 1541, 1454, 2274, 1824, 134, 2358, 676, 1982, 409, 5930, 88, 2, 5930, 68, 1597},
{1477, 48, 5930, 16, 1155, 1791, 2480, 824, 1505, 2006, 214, 1921, 1507, 1587, 1457, 1205, 1656, 1338, 2159, 552, 101, 2904, 2174, 348, 6, 24, 108, 4, 86, 975},
{1720, 5930, 0, 5930, 5930, 5930, 978, 1885, 1604, 663, 4126, 1041, 752, 1149, 1618, 1698, 1077, 1579, 775, 478, 3202, 518, 352, 1342, 132, 187, 104, 1259, 258, 1473},
}
},
{
"FOXP3_HT-SELEX_TTACGA40NTCC_KAE_NAWTTGTAYGACAAATN_2_4",
17,
{
{282, 2189, 633, 89, 0, 1, 0, 2351, 0, 5, 2353, 0, 2269, 2280, 1899, 178, 526},
{856, 0, 0, 2, 0, 0, 3, 0, 336, 1, 0, 2190, 0, 1, 1, 0, 641},
{732, 13, 2, 0, 0, 2343, 1, 0, 0, 2292, 0, 4, 329, 1, 0, 3, 823},
{475, 162, 1714, 2245, 2342, 0, 2341, 6, 2022, 7, 0, 360, 0, 17, 483, 2195, 354},
}
},
{
"FOXR2_HT-SELEX_TTAGAG40NCGG_KX_NYRTAWACATAAATNNN_1_4",
17,
{
{917, 176, 1085, 32, 1502, 995, 1502, 1, 1502, 7, 1502, 1502, 1502, 549, 809, 592, 649},
{100, 632, 136, 320, 2, 30, 1, 1502, 11, 1, 1, 127, 4, 185, 150, 283, 272},
{351, 70, 417, 2, 1, 244, 168, 0, 5, 2, 1, 88, 4, 214, 533, 56, 180},
{134, 870, 18, 1502, 0, 506, 5, 163, 5, 1502, 6, 368, 4, 1502, 10, 570, 400},
}
},
{
"Foxc1_HT-SELEX_CCCCT14N_T_RTAAAYA_1_4",
7,
{
{601, 46, 990, 990, 990, 7, 990},
{15, 150, 195, 21, 6, 765, 0},
{389, 0, 26, 41, 0, 0, 6},
{0, 990, 5, 38, 18, 224, 0},
}
},
{
"Foxg1_HT-SELEX_TATCTG20NTCG_AF_ATAAACAAGTRTAAACA_2_4",
17,
{
{2936, 0, 2975, 2966, 2851, 4, 2968, 2992, 2114, 182, 639, 0, 3065, 3124, 3131, 0, 3063},
{26, 91, 0, 0, 0, 4104, 0, 0, 1276, 161, 0, 6, 1673, 0, 6, 4194, 6},
{529, 7, 0, 7, 0, 0, 0, 0, 3783, 132, 3925, 0, 0, 0, 0, 0, 6},
{7, 4689, 0, 0, 7, 59, 0, 924, 92, 4627, 0, 4633, 0, 0, 0, 73, 0},
}
},
{
"Foxg1_HT-SELEX_TATCTG20NTCG_AF_NMGGACACAATC_2_4",
12,
{
{54, 51, 0, 0, 147, 9, 154, 0, 154, 138, 12, 6},
{119, 124, 0, 1, 0, 220, 7, 219, 12, 23, 6, 176},
{20, 8, 275, 280, 0, 2, 2, 0, 9, 14, 17, 15},
{5, 45, 2, 3, 13, 7, 0, 3, 7, 5, 241, 48},
}
},
{
"GATA1_HT-SELEX_TTATAT40NACC_KN_GATAANNNNNTTATC_1_4b0",
15,
{
{44, 534, 2, 534, 534, 23, 147, 137, 100, 297, 9, 8, 534, 16, 33},
{41, 12, 24, 9, 35, 71, 53, 131, 260, 135, 7, 9, 6, 12, 534},
{534, 14, 2, 7, 15, 145, 247, 134, 55, 77, 42, 11, 29, 10, 33},
{34, 12, 534, 3, 1, 295, 87, 132, 119, 25, 534, 534, 2, 534, 42},
}
},
{
"GATA2_ELF5_TGAGTC40NAAC_YYI_NGATAAGGAAGTN_1_3",
13,
{
{205, 110, 457, 36, 457, 457, 0, 11, 457, 457, 196, 166, 143},
{124, 45, 7, 105, 47, 59, 5, 9, 10, 15, 47, 155, 55},
{46, 457, 21, 44, 115, 42, 457, 457, 11, 21, 457, 140, 159},
{82, 69, 36, 457, 11, 0, 4, 3, 6, 52, 12, 457, 100},
}
},
{
"GATA2_HT-SELEX_TGAGGT40NTCC_KR_NYGATAASN_1_2",
9,
{
{2140, 2466, 0, 7207, 0, 7207, 7207, 83, 2083},
{1251, 4301, 0, 0, 0, 813, 2676, 3855, 1543},
{3109, 654, 7207, 0, 0, 96, 1607, 3351, 2857},
{707, 2905, 0, 0, 7207, 406, 2055, 1371, 724},
}
},
{
"GATA2_ONECUT1_TCTTCG40NGAT_YJII_MGATAANATCGAT_1_3",
13,
{
{251, 153, 544, 71, 544, 544, 123, 544, 72, 43, 293, 544, 68},
{293, 85, 60, 80, 139, 186, 78, 34, 62, 544, 12, 41, 54},
{94, 544, 84, 55, 123, 185, 207, 50, 48, 22, 544, 60, 44},
{248, 143, 140, 544, 199, 199, 136, 36, 544, 185, 110, 30, 544},
}
},
{
"GATA2_TEAD4_TGAGTC40NAAC_YJII_MGATAANNRCATTCCWN_1_3",
17,
{
{9, 0, 41, 10, 41, 41, 15, 16, 26, 16, 41, 1, 60, 1, 6, 15, 11},
{32, 9, 13, 6, 5, 22, 11, 9, 1, 41, 0, 2, 2, 41, 41, 12, 13},
{2, 41, 5, 3, 14, 6, 9, 5, 15, 1, 0, 1, 4, 2, 3, 8, 13},
{12, 4, 4, 41, 17, 15, 6, 11, 3, 0, 0, 41, 41, 2, 9, 27, 4},
}
},
{
"GATA3_FLI1_TGCGGA40NCGA_YYIII_NRSCGGAWRNAGATAAN_1_3",
17,
{
{73, 162, 41, 45, 0, 0, 224, 183, 66, 11, 224, 34, 224, 18, 224, 224, 21},
{50, 10, 170, 224, 0, 0, 0, 5, 7, 61, 50, 14, 9, 16, 28, 37, 62},
{59, 62, 54, 6, 224, 224, 0, 2, 158, 48, 54, 224, 23, 14, 24, 47, 116},
{42, 25, 14, 1, 1, 0, 0, 41, 2, 104, 54, 9, 15, 224, 47, 40, 25},
}
},
{
"GATA3_HT-SELEX_TTCGTT40NGCC_KX_NGATAACGATCW_1_3",
12,
{
{657, 9, 1347, 6, 1347, 1347, 143, 433, 1347, 47, 35, 433},
{376, 8, 1, 0, 7, 2, 1347, 76, 23, 44, 1347, 41},
{2, 1347, 3, 6, 2, 42, 534, 1347, 28, 43, 33, 182},
{313, 10, 8, 1347, 82, 0, 139, 0, 33, 1347, 37, 914},
}
},
{
"GATA3_HT-SELEX_TTCGTT40NGCC_KX_NGATAAGATCW_1_3",
11,
{
{983, 24, 2075, 4, 2075, 2075, 0, 2075, 130, 158, 684},
{657, 29, 17, 31, 48, 62, 1108, 78, 100, 2075, 39},
{1, 2075, 30, 9, 29, 0, 2075, 69, 139, 126, 419},
{433, 16, 26, 2075, 57, 2, 0, 6, 2075, 22, 1391},
}
},
{
"GATA3_ONECUT1_TAACTG40NGTA_YJII_MGATAANNNNNNATCGATN_1_3",
19,
{
{528, 235, 849, 130, 849, 849, 169, 226, 217, 274, 327, 221, 849, 45, 47, 255, 849, 46, 229},
{321, 37, 65, 34, 300, 197, 194, 199, 215, 174, 291, 69, 25, 61, 849, 30, 11, 100, 290},
{49, 849, 55, 25, 58, 299, 250, 266, 244, 197, 78, 246, 42, 23, 48, 849, 25, 13, 45},
{414, 216, 68, 849, 463, 421, 235, 157, 173, 204, 153, 313, 49, 849, 286, 14, 36, 849, 285},
}
},
{
"GATA3_TEAD4_TGCGGA40NCGA_YJII_MGATAANNRMATWCC_1_3",
15,
{
{102, 38, 167, 24, 167, 167, 26, 37, 66, 37, 167, 2, 40, 19, 16},
{64, 24, 31, 31, 19, 53, 75, 62, 8, 130, 6, 5, 1, 167, 167},
{13, 167, 20, 17, 15, 48, 46, 42, 101, 38, 6, 3, 17, 18, 0},
{56, 21, 34, 167, 35, 63, 21, 25, 15, 0, 4, 167, 127, 22, 46},
}
},
{
"GATA4_ONECUT1_TTATGA40NCAG_YJII_ATCGATNNNMGATAA_1_3",
15,
{
{806, 54, 51, 181, 806, 77, 272, 181, 135, 475, 152, 806, 33, 806, 806},
{23, 12, 806, 17, 49, 63, 200, 188, 230, 331, 50, 162, 23, 405, 126},
{25, 28, 15, 806, 21, 20, 62, 198, 202, 92, 806, 32, 71, 156, 154},
{38, 806, 119, 47, 45, 806, 272, 239, 238, 304, 54, 111, 806, 256, 402},
}
},
{
"GATA4_TBX20_TATAAC40NCGG_YWIIII_NHGATAACACCN_1_3",
12,
{
{203, 298, 26, 715, 1, 715, 715, 35, 715, 309, 504, 167},
{154, 225, 51, 49, 22, 53, 57, 715, 62, 715, 715, 195},
{250, 20, 715, 25, 5, 20, 105, 119, 503, 365, 549, 121},
{108, 192, 31, 44, 715, 105, 89, 46, 52, 204, 522, 231},
}
},
{
"GATA4_TBX21_TTATGA40NCAG_YYI_NAGGTGTGAGATAAN_1_3",
15,
{
{91, 282, 21, 4, 1, 0, 7, 89, 282, 153, 282, 57, 282, 282, 25},
{48, 5, 18, 0, 6, 0, 55, 61, 2, 44, 1, 17, 15, 47, 80},
{42, 41, 282, 282, 2, 282, 29, 282, 20, 282, 29, 12, 28, 106, 126},
{101, 377, 47, 3, 282, 0, 282, 344, 3, 71, 57, 282, 148, 24, 51},
}
},
{
"GATA4_TBX6_TTATGA40NCAG_YAAII_NTTATCNNNNNNNNGGTGTNRN_1_3",
22,
{
{16, 21, 27, 130, 29, 11, 52, 20, 31, 41, 26, 40, 47, 85, 31, 5, 2, 4, 32, 8, 102, 48},
{46, 22, 6, 7, 7, 130, 0, 48, 27, 33, 22, 19, 19, 8, 34, 4, 11, 0, 31, 31, 12, 27},
{44, 12, 9, 20, 15, 12, 34, 31, 37, 26, 37, 28, 35, 25, 130, 130, 0, 130, 19, 47, 28, 28},
{23, 130, 130, 12, 130, 14, 43, 31, 34, 29, 44, 43, 28, 12, 22, 13, 130, 5, 130, 44, 14, 27},
}
},
{
"GATA4_TEAD4_TATAAC40NCGG_YJII_TTATCTNNCATWCC_1_3",
14,
{
{68, 19, 68, 6, 9, 27, 16, 28, 19, 68, 2, 14, 9, 6},
{19, 3, 8, 3, 68, 3, 23, 6, 68, 4, 5, 5, 68, 68},
{13, 5, 1, 3, 1, 34, 17, 30, 13, 7, 1, 7, 7, 5},
{68, 68, 6, 68, 4, 68, 12, 4, 5, 3, 68, 54, 14, 14},
}
},
{
"GATA5_FLI1_TTAGAC40NCAG_YYIII_NCGGAANNNNNNNNNNGATAAN_1_3",
22,
{
{39, 71, 2, 3, 344, 344, 143, 19, 91, 86, 96, 84, 92, 59, 105, 107, 45, 344, 62, 344, 344, 41},
{198, 344, 0, 6, 8, 36, 24, 100, 98, 115, 65, 53, 76, 80, 105, 90, 29, 42, 57, 34, 99, 96},
{91, 13, 344, 344, 8, 3, 168, 40, 118, 89, 115, 121, 81, 95, 87, 27, 344, 61, 32, 71, 122, 156},
{16, 5, 0, 2, 12, 183, 8, 184, 36, 54, 68, 85, 94, 109, 47, 120, 31, 41, 344, 83, 179, 50},
}
},
{
"GATA5_HT-SELEX_TCCTCG40NCAG_KP_NWGATAASRN_1_2",
10,
{
{3034, 9376, 0, 17949, 0, 17949, 17949, 1099, 6780, 4846},
{6046, 5609, 0, 0, 0, 270, 1083, 7692, 4137, 4424},
{5266, 891, 17949, 0, 0, 65, 1789, 10256, 11169, 4875},
{3603, 8572, 0, 0, 17949, 1390, 1499, 1452, 1613, 3804},
}
},
{
"GATA6_FOXA1_TCGCGA40NCATT_YWII_NGATAARYAAAYAN_1_3",
14,
{
{135, 95, 366, 51, 366, 366, 136, 12, 366, 366, 366, 14, 366, 114},
{99, 110, 209, 19, 46, 31, 52, 201, 125, 131, 37, 209, 68, 73},
{30, 366, 97, 14, 40, 102, 230, 10, 25, 66, 58, 27, 89, 80},
{103, 51, 138, 366, 56, 104, 44, 165, 53, 62, 79, 157, 77, 99},
}
},
{
"GATA6_SOX11_TCGCGA40NCATT_YUIII_NAGATAACAAWRN_1_3",
13,
{
{303, 1082, 88, 1082, 114, 1082, 1082, 13, 1082, 1082, 449, 376, 273},
{273, 946, 275, 138, 208, 77, 0, 1082, 50, 200, 172, 304, 315},
{311, 259, 1082, 151, 247, 105, 11, 128, 130, 124, 96, 706, 367},
{195, 976, 167, 89, 1082, 70, 16, 172, 42, 134, 633, 182, 127},
}
},
{
"GATA6_TBX21_TGACCA40NTCC_YYI_AGGTGTGATAA_1_3",
11,
{
{1246, 332, 95, 46, 15, 497, 23, 1246, 326, 1246, 1246},
{144, 186, 52, 153, 12, 789, 58, 5, 127, 140, 138},
{572, 1246, 1246, 100, 1246, 39, 1246, 23, 89, 282, 389},
{339, 340, 76, 1246, 12, 1246, 79, 19, 1246, 282, 522},
}
},
{
"GATA6_TBX21_TGACCA40NTCC_YYI_NGATAAGGTGTNRN_1_3",
14,
{
{570, 99, 1480, 208, 1480, 1480, 103, 98, 114, 101, 450, 77, 1012, 469},
{336, 66, 99, 125, 161, 21, 222, 100, 283, 51, 488, 343, 86, 211},
{147, 1480, 175, 150, 110, 124, 1480, 1480, 183, 1480, 460, 597, 468, 390},
{427, 96, 100, 1480, 261, 104, 103, 98, 1480, 56, 1480, 463, 157, 409},
}
},
{
"GATA6_TGIF2LX_TGACCA40NTCC_YVII_NTGWCAGATAAN_1_3",
12,
{
{129, 92, 99, 246, 63, 452, 30, 452, 17, 452, 452, 62},
{120, 117, 46, 25, 452, 50, 58, 90, 89, 188, 154, 129},
{120, 88, 452, 46, 74, 38, 452, 85, 34, 199, 251, 212},
{83, 452, 27, 207, 51, 96, 25, 75, 452, 219, 218, 49},
}
},
{
"GCM1_CEBPB_CAP-SELEX_TGCAGG40NTCG_AX_ATRSGGGNNNNTTRCGYAAN_1_3",
20,
{
{1484, 114, 361, 290, 212, 0, 0, 227, 632, 192, 723, 0, 0, 285, 0, 33, 0, 1484, 1484, 6},
{165, 81, 24, 1164, 172, 28, 32, 413, 142, 353, 107, 3, 0, 5, 1484, 10, 1096, 22, 0, 685},
{235, 57, 1123, 320, 1484, 1484, 1484, 7, 411, 397, 682, 2, 14, 1199, 0, 1484, 0, 7, 14, 101},
{19, 1484, 0, 137, 161, 33, 10, 836, 299, 541, 0, 1484, 1484, 8, 32, 34, 388, 0, 7, 692},
}
},
{
"GCM1_ELF1_CAP-SELEX_TTTCAC40NGTG_AX_NNMGGAARTGCKGGN_1_3",
15,
{
{226, 313, 278, 6, 14, 1205, 1205, 803, 42, 313, 378, 127, 0, 22, 45},
{197, 302, 927, 0, 0, 53, 56, 49, 62, 39, 1205, 20, 11, 5, 295},
{387, 533, 46, 1205, 1205, 54, 100, 403, 72, 1205, 210, 757, 1205, 1205, 226},
{395, 57, 16, 20, 73, 87, 146, 0, 1205, 3, 156, 448, 73, 21, 639},
}
},
{
"GCM1_ELF1_CAP-SELEX_TTTCAC40NGTG_AX_NRCCCRNNCGGAAGNN_1_3",
16,
{
{83, 272, 0, 37, 38, 140, 6, 359, 9, 0, 14, 480, 480, 81, 20, 131},
{201, 46, 480, 480, 480, 0, 378, 29, 480, 29, 0, 31, 0, 72, 70, 76},
{82, 208, 44, 47, 78, 340, 11, 94, 12, 480, 480, 0, 0, 480, 65, 196},
{114, 28, 0, 0, 51, 61, 85, 0, 0, 0, 22, 0, 47, 0, 325, 78},
}
},
{
"GCM1_ELK1_CAP-SELEX_TTCGCT40NCTT_AU_RKRNRGGCGGAARCGGAAGNN_2_3",
21,
{
{1078, 122, 484, 298, 140, 47, 2, 23, 30, 5, 1636, 1590, 605, 200, 59, 86, 1647, 1233, 306, 90, 551},
{324, 92, 179, 553, 9, 6, 68, 1867, 74, 5, 33, 30, 595, 1750, 64, 95, 177, 283, 363, 252, 293},
{167, 87, 430, 130, 561, 597, 599, 7, 592, 591, 9, 10, 298, 36, 574, 560, 34, 55, 569, 273, 255},
{12, 1351, 22, 507, 85, 9, 17, 65, 0, 29, 14, 126, 21, 275, 8, 77, 107, 608, 103, 777, 185},
}
},
{
"GCM1_ELK3_CAP-SELEX_TTGGGT40NGGC_AU_ACCCGCANCCGGAAGN_2_3",
16,
{
{535, 0, 8, 164, 0, 4, 621, 185, 0, 8, 0, 6, 632, 639, 65, 4},
{45, 632, 628, 498, 25, 605, 0, 110, 634, 636, 37, 17, 26, 70, 85, 216},
{176, 0, 0, 0, 627, 14, 0, 247, 54, 3, 635, 641, 21, 1, 566, 42},
{35, 7, 0, 19, 12, 121, 12, 93, 18, 0, 11, 52, 35, 100, 26, 373},
}
},
{
"GCM1_FIGLA_CAP-SELEX_TCGAAC40NGAT_AU_CASSTGNNCCCGCAY_1_2",
15,
{
{30, 1107, 19, 28, 41, 70, 182, 623, 13, 50, 164, 406, 12, 1107, 80},
{1107, 125, 629, 667, 165, 94, 289, 112, 1107, 1107, 1107, 401, 1107, 254, 514},
{12, 56, 478, 440, 76, 1107, 428, 260, 22, 47, 43, 1107, 65, 96, 207},
{20, 48, 47, 30, 1107, 66, 208, 112, 23, 24, 150, 224, 341, 96, 593},
}
},
{
"GCM1_FIGLA_CAP-SELEX_TCGAAC40NGAT_AU_CASSTGNNNNNNNNNNNTGCGGG_1_2",
23,
{
{21, 1495, 16, 26, 87, 16, 102, 279, 384, 254, 345, 277, 282, 387, 304, 234, 697, 131, 459, 311, 211, 16, 17},
{1495, 64, 544, 564, 55, 0, 298, 285, 325, 428, 267, 343, 337, 313, 274, 414, 174, 157, 114, 1495, 94, 45, 19},
{78, 78, 951, 930, 85, 1495, 639, 505, 501, 434, 477, 496, 487, 450, 531, 502, 535, 341, 1495, 397, 1495, 1495, 1495},
{36, 46, 41, 15, 1495, 22, 456, 426, 284, 378, 405, 379, 388, 344, 385, 344, 88, 1495, 10, 410, 355, 61, 32},
}
},
{
"GCM1_FIGLA_CAP-SELEX_TCGAAC40NGAT_AU_CASSTGNNNNNNNNNNTGCGGG_1_2",
22,
{
{22, 1446, 16, 10, 45, 20, 153, 313, 312, 219, 287, 352, 315, 296, 250, 652, 157, 481, 336, 178, 11, 7},
{1446, 59, 478, 563, 65, 6, 277, 255, 281, 381, 264, 275, 302, 294, 355, 180, 117, 89, 1446, 75, 52, 2},
{69, 124, 968, 883, 70, 1446, 534, 462, 561, 499, 590, 455, 452, 506, 526, 560, 175, 1446, 462, 1446, 1446, 1446},
{59, 90, 37, 11, 1446, 51, 482, 417, 292, 347, 305, 364, 377, 351, 316, 54, 1446, 10, 400, 405, 84, 31},
}
},
{
"GCM1_FIGLA_CAP-SELEX_TCGAAC40NGAT_AU_CASSTGNNNNNNNNTGCGGG_1_2",
20,
{
{55, 1693, 18, 45, 23, 35, 120, 468, 425, 240, 409, 374, 257, 747, 146, 430, 339, 199, 46, 30},
{1693, 26, 548, 635, 61, 13, 265, 277, 324, 426, 375, 323, 417, 233, 180, 60, 1693, 91, 44, 17},
{82, 130, 1144, 1058, 25, 1693, 731, 441, 613, 505, 527, 562, 621, 601, 214, 1693, 444, 1693, 1693, 1693},
{64, 95, 46, 12, 1693, 17, 577, 507, 331, 522, 382, 434, 398, 112, 1693, 24, 516, 422, 93, 14},
}
},
{
"GCM1_FIGLA_CAP-SELEX_TCGAAC40NGAT_AU_CASSTGNNNNNNNTGCGGG_1_2",
19,
{
{92, 1391, 4, 20, 50, 44, 121, 300, 335, 326, 300, 226, 635, 154, 430, 425, 161, 44, 35},
{1391, 63, 482, 472, 51, 32, 237, 210, 283, 266, 267, 354, 256, 231, 108, 1391, 47, 39, 20},
{79, 147, 909, 918, 108, 1391, 646, 413, 498, 473, 481, 562, 446, 179, 1391, 423, 1391, 1391, 1391},
{95, 62, 77, 41, 1391, 24, 386, 469, 275, 326, 343, 248, 54, 1391, 24, 455, 397, 86, 24},
}
},
{
"GCM1_FLI1_TTGTGA40NTCCC_YYIII_NSCGGATGCGGGYN_1_3",
14,
{
{1592, 447, 520, 41, 31, 3326, 209, 216, 78, 108, 77, 72, 262, 1186},
{144, 2408, 3326, 32, 126, 272, 14, 1388, 3326, 39, 169, 48, 1325, 447},
{874, 918, 198, 3326, 3326, 95, 3, 3326, 144, 3326, 3326, 3326, 173, 1061},
{715, 120, 115, 100, 135, 237, 3326, 1, 674, 444, 88, 104, 2001, 633},
}
},
{
"GCM1_FOXI1_CAP-SELEX_TAGTCA40NTCT_AU_NTGTTGATRNGGGN_1_3",
14,
{
{661, 214, 338, 172, 69, 31, 1978, 36, 977, 179, 203, 24, 91, 211},
{195, 152, 21, 81, 116, 0, 111, 82, 0, 1183, 0, 0, 8, 776},
{843, 146, 1978, 334, 236, 1978, 185, 56, 1001, 482, 1978, 1978, 1978, 243},
{279, 1978, 20, 1978, 1978, 246, 115, 1978, 0, 134, 54, 0, 26, 748},
}
},
{
"GCM1_FOXO1_CAP-SELEX_TATGGT40NATA_AU_RTMAATAMGGGYRN_1_3b0",
14,
{
{23, 42, 44, 127, 127, 0, 127, 70, 6, 0, 1, 5, 74, 11},
{5, 10, 83, 15, 2, 2, 2, 56, 7, 2, 1, 42, 12, 23},
{104, 25, 9, 16, 12, 4, 33, 23, 127, 127, 127, 4, 53, 61},
{5, 127, 8, 2, 2, 127, 0, 11, 20, 0, 0, 85, 13, 31},
}
},
{
"GCM1_HOXA13_CAP-SELEX_TCCACT40NTGT_AU_RKRNGGGNNATAAA_1_2",
14,
{
{568, 40, 237, 111, 86, 20, 16, 20, 550, 904, 77, 904, 904, 904},
{119, 61, 47, 544, 17, 27, 19, 88, 257, 42, 83, 84, 100, 116},
{335, 109, 667, 138, 904, 904, 904, 30, 46, 342, 42, 179, 105, 375},
{36, 794, 3, 111, 24, 11, 1, 766, 50, 108, 904, 287, 107, 137},
}
},
{
"GCM1_HOXA2_CAP-SELEX_TCACAG40NGTT_AX_RTRSGGGNNTAATKR_1_3",
15,
{
{477, 0, 258, 119, 95, 4, 15, 54, 114, 156, 772, 772, 27, 37, 433},
{61, 0, 32, 477, 19, 4, 17, 414, 172, 72, 0, 0, 81, 255, 156},
{295, 10, 514, 296, 772, 772, 772, 69, 330, 115, 320, 31, 222, 365, 340},
{31, 772, 5, 171, 48, 10, 8, 236, 156, 772, 61, 0, 772, 408, 112},
}
},
{
"GCM1_HOXA2_TGAGAG40NCGC_YJI_NWRYKGGTAGYAATTAN_2_3",
17,
{
{226, 74, 143, 91, 35, 137, 49, 32, 366, 72, 13, 370, 405, 16, 20, 405, 89},
{20, 32, 49, 326, 44, 84, 21, 154, 131, 192, 108, 184, 37, 21, 39, 30, 49},
{80, 49, 261, 44, 240, 391, 400, 136, 235, 312, 16, 69, 51, 53, 41, 37, 228},
{82, 327, 23, 71, 166, 41, 77, 353, 107, 127, 300, 37, 29, 388, 397, 42, 41},
}
},
{
"GCM1_HT-SELEX_TCCAGT20NGAC_AE_ATGCGGGYRCCCGCAT_2_4",
16,
{
{1748, 97, 1386, 479, 328, 8, 2, 1, 1364, 29, 10, 1417, 164, 37, 2072, 1036},
{319, 401, 97, 2161, 40, 6, 19, 703, 12, 2162, 2133, 2000, 154, 2202, 311, 1222},
{693, 112, 1572, 150, 2172, 2684, 2676, 54, 955, 34, 20, 39, 2699, 93, 49, 1051},
{99, 3033, 20, 639, 1512, 42, 4, 2013, 8, 4, 13, 477, 701, 864, 243, 2423},
}
},
{
"GCM1_HT-SELEX_TGAGCA20NCGA_Y_NATGCGGGTA_1_4",
10,
{
{322, 2590, 6, 442, 107, 94, 0, 2, 30, 2590},
{879, 99, 3, 26, 2590, 4, 0, 1, 491, 492},
{623, 413, 11, 2590, 127, 2590, 2590, 2590, 15, 915},
{766, 57, 2590, 2, 100, 478, 1, 0, 2590, 568},
}
},
{
"GCM1_MAX_CAP-SELEX_TTAGTC40NTCC_AU_NNCACGTGNNNGCGGGYN_1_3",
18,
{
{1109, 380, 22, 3835, 38, 47, 42, 34, 246, 1749, 145, 634, 887, 375, 70, 41, 376, 1330},
{604, 1183, 3835, 11, 3835, 4, 101, 0, 1246, 364, 312, 202, 3835, 127, 174, 115, 1490, 402},
{1768, 1258, 101, 98, 79, 3835, 54, 3835, 1822, 992, 116, 3835, 965, 3835, 3835, 3835, 271, 1430},
{353, 1014, 46, 53, 104, 0, 3835, 0, 520, 730, 3263, 46, 690, 1568, 501, 284, 2345, 674},
}
},
{
"GCM1_MAX_CAP-SELEX_TTAGTC40NTCC_AU_NNCACGTGNNNNNNNNNNRTGCGGGYRN_1_3",
28,
{
{809, 583, 0, 2499, 2, 30, 4, 37, 365, 269, 493, 774, 479, 582, 536, 515, 406, 623, 1725, 96, 387, 276, 281, 0, 0, 70, 1374, 450},
{363, 521, 2499, 0, 2499, 0, 26, 0, 446, 324, 797, 661, 1022, 215, 588, 187, 1123, 338, 186, 67, 58, 2499, 26, 0, 4, 1420, 452, 704},
{874, 1165, 2, 15, 0, 2499, 4, 2499, 947, 684, 236, 709, 756, 1281, 921, 1625, 461, 1017, 775, 40, 2499, 190, 2499, 2499, 2499, 80, 1125, 790},
{454, 230, 9, 20, 41, 18, 2499, 14, 741, 1222, 973, 355, 243, 421, 455, 172, 509, 522, 36, 2499, 0, 108, 545, 5, 0, 1079, 359, 557},
}
},
{
"GCM1_MAX_CAP-SELEX_TTAGTC40NTCC_AU_RTGCGGGNNNNNNNCACGTGN_1_3",
21,
{
{4499, 356, 1798, 977, 468, 2, 0, 217, 1661, 1012, 1288, 1507, 2070, 859, 49, 6219, 10, 347, 64, 4, 941},
{886, 177, 221, 6219, 138, 15, 11, 1805, 917, 1181, 1574, 863, 1708, 1419, 6219, 0, 6219, 0, 32, 5, 1474},
{1721, 257, 6219, 709, 6219, 6219, 6219, 324, 2729, 3055, 2223, 2579, 1530, 2968, 12, 115, 62, 6219, 14, 6219, 2585},
{235, 6219, 5, 461, 975, 43, 15, 3873, 912, 972, 1134, 1271, 911, 974, 0, 48, 362, 3, 6219, 23, 1220},
}
},
{
"GCM1_NHLH1_CAP-SELEX_TCTCGT40NGCC_AX_NCAGCTGNNNNNNNNTRCGGG_1_3b1",
21,
{
{7, 11, 178, 12, 16, 12, 3, 25, 19, 50, 17, 46, 42, 24, 77, 32, 37, 20, 33, 7, 0},
{24, 178, 16, 27, 178, 3, 0, 66, 9, 19, 72, 63, 80, 53, 25, 12, 12, 178, 8, 17, 3},
{106, 30, 0, 178, 8, 7, 178, 35, 105, 29, 49, 27, 51, 55, 67, 44, 141, 33, 178, 178, 178},
{40, 11, 5, 8, 11, 178, 0, 51, 45, 80, 40, 41, 5, 45, 9, 178, 0, 61, 44, 2, 0},
}
},
{
"GCM1_NHLH1_CAP-SELEX_TCTCGT40NGCC_AX_NCAGCTGNNNNNNNTRCGGG_1_3b1",
20,
{
{17, 14, 244, 12, 24, 11, 0, 51, 17, 33, 48, 37, 3, 124, 47, 76, 156, 72, 0, 1},
{28, 244, 0, 41, 244, 0, 17, 94, 1, 35, 97, 85, 128, 44, 13, 25, 244, 0, 19, 0},
{142, 26, 1, 244, 112, 6, 244, 27, 156, 138, 24, 50, 89, 67, 36, 168, 48, 244, 244, 244},
{56, 0, 10, 0, 33, 244, 0, 71, 70, 38, 75, 71, 23, 9, 244, 0, 67, 29, 6, 1},
}
},
{
"GCM1_ONECUT2_CAP-SELEX_TCCAGG40NTAG_AU_RTGCGGGNNATCGATR_1_3",
16,
{
{1403, 137, 485, 317, 85, 4, 0, 810, 1658, 2038, 31, 7, 530, 2038, 23, 1262},
{358, 253, 53, 2038, 58, 0, 0, 361, 22, 16, 66, 2038, 110, 24, 24, 428},
{635, 205, 2038, 296, 2038, 2038, 2038, 218, 265, 122, 35, 0, 2038, 83, 52, 777},
{119, 2038, 26, 726, 49, 6, 35, 649, 93, 81, 2038, 53, 83, 107, 2038, 479},
}
},
{
"GCM1_PITX1_CAP-SELEX_TCGAGC40NAAT_AU_GGATTANNNNNNNNNTGCGGG_1_3b1",
21,
{
{0, 0, 101, 15, 22, 101, 24, 12, 23, 17, 16, 18, 18, 13, 48, 3, 0, 0, 9, 7, 2},
{9, 13, 38, 0, 6, 0, 26, 32, 27, 18, 21, 3, 23, 18, 23, 0, 1, 101, 9, 1, 2},
{101, 101, 22, 0, 14, 5, 47, 51, 32, 43, 49, 59, 26, 32, 33, 0, 101, 32, 101, 101, 101},
{20, 16, 9, 101, 101, 2, 4, 6, 19, 23, 15, 21, 34, 38, 0, 101, 0, 9, 11, 2, 2},
}
},
{
"GCM1_PITX1_CAP-SELEX_TCGAGC40NAAT_AU_GGATTANNNNNNNTGCGGG_1_3b1",
19,
{
{21, 18, 127, 8, 29, 127, 24, 33, 26, 25, 20, 9, 66, 12, 22, 32, 0, 0, 8},
{0, 23, 20, 1, 0, 18, 7, 20, 32, 16, 30, 43, 13, 11, 0, 127, 7, 6, 0},
{127, 127, 29, 5, 14, 0, 49, 54, 47, 39, 51, 42, 43, 7, 127, 41, 127, 127, 127},
{3, 27, 7, 127, 127, 23, 47, 21, 22, 48, 26, 33, 6, 127, 0, 29, 18, 1, 18},
}
},
{
"GCM1_PITX1_CAP-SELEX_TCGAGC40NAAT_AU_GGATTANNNNNNTGCGGG_1_3b1",
18,
{
{21, 4, 143, 0, 18, 143, 45, 20, 27, 11, 0, 65, 26, 28, 15, 25, 0, 4},
{0, 7, 36, 0, 20, 0, 19, 26, 32, 38, 31, 8, 7, 0, 143, 4, 4, 4},
{143, 143, 19, 17, 26, 11, 29, 74, 56, 82, 106, 40, 7, 143, 14, 143, 143, 143},
{4, 8, 21, 143, 143, 10, 49, 22, 27, 11, 6, 30, 143, 6, 26, 15, 2, 0},
}
},
{
"GCM1_SOX2_CAP-SELEX_TATGAT40NACA_AX_RTRSGGGNNNATTGTKY_1_3",
17,
{
{481, 2, 203, 7, 14, 0, 0, 86, 197, 34, 636, 15, 2, 13, 0, 59, 95},
{16, 8, 1, 540, 10, 8, 0, 245, 175, 408, 18, 29, 0, 21, 5, 150, 343},
{155, 15, 433, 97, 636, 636, 636, 26, 216, 15, 5, 49, 34, 636, 6, 202, 83},
{1, 636, 3, 103, 13, 0, 12, 279, 48, 179, 24, 636, 636, 1, 636, 434, 293},
}
},
{
"GCM1_SPDEF_CAP-SELEX_TTCTAC40NCGA_AU_RTRSKGGCGGANNNNNATCCNNN_2_3u",
23,
{
{210, 28, 174, 169, 65, 35, 25, 91, 19, 13, 617, 149, 93, 58, 285, 52, 363, 50, 17, 30, 2, 20, 98},
{85, 58, 73, 337, 21, 12, 41, 602, 2, 3, 0, 86, 88, 229, 72, 236, 19, 34, 615, 609, 16, 107, 162},
{375, 119, 415, 220, 456, 616, 613, 15, 618, 623, 63, 36, 352, 88, 201, 130, 259, 26, 57, 50, 467, 372, 228},
{10, 561, 28, 81, 139, 18, 0, 22, 0, 4, 64, 347, 83, 242, 60, 199, 409, 625, 111, 25, 133, 118, 130},
}
},
{
"GCM1_SPDEF_CAP-SELEX_TTCTAC40NCGA_AU_RTRSKGGCGGANNNNNNATCCNNN_2_3u",
24,
{
{229, 43, 130, 190, 40, 1, 11, 21, 0, 16, 514, 102, 94, 29, 105, 138, 46, 425, 14, 32, 3, 15, 8, 56},
{56, 35, 30, 228, 16, 9, 0, 504, 5, 0, 8, 156, 58, 137, 182, 46, 226, 33, 50, 506, 509, 2, 108, 151},
{264, 99, 375, 206, 285, 521, 513, 7, 512, 513, 0, 40, 274, 132, 145, 250, 158, 163, 28, 18, 0, 452, 295, 179},
{29, 477, 14, 37, 218, 5, 7, 12, 12, 20, 39, 219, 91, 220, 86, 83, 87, 143, 511, 24, 19, 49, 107, 132},
}
},
{
"GCM1_TBX21_CAP-SELEX_TCCTAT40NAGA_AU_AGGTGTNRTRCGGGNN_1_3",
16,
{
{1588, 232, 0, 55, 29, 278, 140, 916, 122, 189, 117, 51, 2, 26, 171, 195},
{210, 206, 48, 494, 1, 183, 703, 83, 26, 20, 1588, 0, 3, 0, 488, 271},
{448, 1588, 1588, 186, 1588, 311, 485, 671, 211, 1399, 343, 1588, 1588, 1588, 312, 549},
{351, 214, 72, 1588, 21, 1588, 259, 12, 1588, 2, 289, 16, 17, 0, 617, 573},
}
},
{
"GCM1_TBX21_CAP-SELEX_TCCTAT40NAGA_AU_RGGTGWKNNNNNNNNNTNNCRTRNGGGN_2_3",
28,
{
{2260, 932, 199, 38, 130, 516, 479, 2968, 1281, 931, 880, 1079, 1135, 1208, 1046, 773, 435, 1628, 1605, 259, 3462, 214, 2290, 331, 665, 47, 11, 697},
{365, 657, 90, 1342, 46, 1215, 1141, 235, 1280, 1019, 1174, 1236, 1246, 1113, 841, 659, 996, 1607, 456, 5668, 69, 521, 127, 2998, 107, 138, 155, 2209},
{1290, 2436, 2703, 202, 2778, 334, 1619, 726, 659, 920, 594, 772, 799, 828, 837, 1072, 166, 619, 1161, 147, 722, 78, 1346, 521, 2658, 2678, 2692, 251},
{1181, 736, 335, 4535, 48, 3843, 1545, 248, 1112, 1191, 1775, 1167, 1033, 1095, 1525, 1614, 4436, 661, 687, 206, 20, 4679, 42, 933, 203, 148, 117, 1608},
}
},
{
"GCM2_DLX2_CAP-SELEX_TGTGCT40NCGG_AAB_RTRCGGGNNNNNTAATTR_1_3u",
18,
{
{548, 99, 279, 277, 88, 5, 1, 160, 206, 321, 221, 225, 163, 795, 795, 72, 92, 389},
{98, 71, 43, 795, 28, 0, 4, 298, 171, 96, 161, 144, 233, 64, 16, 27, 150, 22},
{247, 15, 516, 380, 795, 795, 795, 50, 183, 183, 212, 155, 24, 90, 0, 86, 162, 406},
{40, 795, 0, 187, 135, 1, 0, 286, 235, 195, 201, 270, 795, 57, 11, 795, 795, 76},
}
},
{
"GCM2_DLX3_CAP-SELEX_TCGAGA40NGAT_AAB_RTRCGGGNNNNNNTAATKR_1_3",
19,
{
{2925, 75, 1338, 1320, 437, 0, 0, 621, 1271, 968, 1283, 893, 925, 1109, 4120, 4120, 511, 844, 1959},
{671, 305, 206, 4120, 36, 24, 26, 1275, 904, 812, 766, 1114, 709, 763, 354, 32, 467, 534, 437},
{1195, 133, 2782, 1341, 4120, 4120, 4120, 347, 825, 1088, 875, 1019, 1008, 359, 647, 232, 793, 937, 2161},
{163, 4120, 0, 836, 361, 6, 59, 1877, 1120, 1253, 1196, 1094, 1479, 4120, 586, 429, 4120, 3183, 861},
}
},
{
"GCM2_DRGX_CAP-SELEX_TGAGTG40NTGA_AAB_RTRSGGGNAATTAN_1_3",
14,
{
{2040, 140, 1241, 528, 192, 0, 28, 310, 2880, 2880, 220, 513, 2880, 645},
{253, 208, 205, 1961, 27, 0, 6, 544, 879, 245, 77, 319, 135, 461},
{840, 235, 1639, 919, 2880, 2880, 2880, 164, 773, 262, 449, 190, 392, 1092},
{138, 2880, 0, 207, 302, 24, 43, 1861, 1238, 273, 2880, 2880, 941, 682},
}
},
{
"GCM2_DRGX_CAP-SELEX_TGAGTG40NTGA_AAB_RTRSGGGNNAATTAN_1_3",
15,
{
{1284, 184, 458, 219, 58, 0, 0, 175, 264, 1610, 1610, 63, 277, 1610, 356},
{159, 78, 134, 1185, 56, 11, 0, 774, 345, 562, 169, 187, 297, 97, 78},
{326, 185, 1152, 425, 1610, 1610, 1610, 217, 373, 492, 336, 100, 192, 272, 700},
{50, 1610, 29, 179, 0, 6, 0, 445, 629, 204, 612, 1610, 1610, 632, 476},
}
},
{
"GCM2_E2F8_CAP-SELEX_TGTTAT40NATG_AAB_NTRYGGGNNNTGGCGGGARN_2_3",
20,
{
{444, 39, 270, 122, 85, 0, 0, 130, 259, 333, 189, 41, 38, 72, 48, 10, 64, 566, 339, 326},
{37, 59, 63, 356, 0, 0, 0, 79, 32, 26, 116, 272, 41, 570, 17, 0, 59, 121, 32, 45},
{62, 70, 306, 265, 569, 583, 563, 41, 105, 121, 197, 535, 572, 156, 583, 577, 578, 30, 164, 65},
{40, 551, 0, 123, 43, 27, 45, 332, 186, 103, 487, 111, 14, 112, 63, 47, 97, 68, 123, 146},
}
},
{
"GCM2_EOMES_CAP-SELEX_TGTCGT40NGCG_AAB_RTGCGGGNAGGTGNNN_1_3",
16,
{
{2048, 26, 743, 215, 445, 17, 27, 784, 2946, 1361, 74, 75, 67, 488, 416, 1989},
{476, 198, 50, 2946, 0, 0, 28, 784, 270, 779, 100, 347, 27, 455, 588, 28},
{897, 195, 2946, 404, 2946, 2946, 2946, 93, 709, 2946, 2946, 145, 2946, 219, 1259, 545},
{47, 2946, 30, 335, 75, 11, 0, 1285, 1130, 801, 475, 2946, 255, 1783, 683, 383},
}
},
{
"GCM2_FIGLA_CAP-SELEX_TCTCTT40NTCG_AAB_NCASSTGNNNNNNNNRTRCGGG_1_3",
22,
{
{448, 17, 1642, 37, 10, 0, 26, 118, 414, 465, 295, 330, 456, 326, 222, 1340, 27, 423, 215, 131, 0, 0},
{574, 1642, 0, 516, 741, 5, 2, 285, 184, 407, 462, 496, 209, 429, 359, 146, 9, 76, 1642, 10, 0, 12},
{298, 54, 162, 1126, 901, 104, 1642, 566, 412, 286, 364, 414, 365, 430, 589, 302, 26, 1219, 251, 1642, 1642, 1642},
{322, 0, 69, 13, 41, 1642, 53, 674, 632, 485, 521, 402, 612, 457, 472, 99, 1642, 7, 294, 57, 0, 44},
}
},
{
"GCM2_HES7_CAP-SELEX_TGGTGA40NGTT_AAB_RTRNKGGTNNNGCACGYGNN_1_3",
20,
{
{7336, 1033, 4610, 2407, 1749, 31, 16, 2164, 3639, 1391, 2213, 5113, 801, 11770, 166, 1339, 1626, 389, 1133, 2300},
{2352, 1301, 1669, 4498, 1836, 19, 0, 6338, 2519, 3393, 2719, 2758, 11770, 376, 11770, 138, 4609, 88, 4183, 3978},
{4434, 1872, 7161, 2743, 7158, 11770, 11770, 3057, 3469, 2608, 5068, 11770, 43, 2660, 105, 11770, 681, 11770, 1903, 2744},
{1995, 11770, 1, 2123, 4612, 177, 95, 11770, 2144, 4378, 1771, 1414, 25, 810, 504, 168, 7162, 1786, 4551, 2749},
}
},
{
"GCM2_MAX_CAP-SELEX_TGCCTG40NTCC_AAB_NTRNGGGNNNCACGTG_1_3",
16,
{
{327, 37, 152, 107, 166, 11, 46, 48, 283, 244, 56, 613, 24, 125, 0, 10},
{122, 72, 15, 365, 20, 52, 14, 187, 97, 104, 613, 0, 613, 43, 66, 36},
{130, 112, 461, 87, 613, 613, 613, 42, 171, 149, 20, 32, 125, 613, 81, 613},
{33, 613, 3, 54, 177, 10, 41, 336, 61, 115, 34, 135, 352, 57, 613, 55},
}
},
{
"GCM2_ONECUT2_CAP-SELEX_TGTCTA40NTCG_AAB_RTRCGGGNNNNNNATCRATN_1_3",
20,
{
{1246, 0, 594, 295, 117, 13, 0, 176, 521, 554, 460, 411, 620, 1443, 89, 28, 500, 1443, 64, 641},
{40, 90, 44, 1443, 4, 2, 12, 613, 248, 309, 292, 384, 53, 113, 4, 1443, 13, 0, 90, 169},
{197, 10, 850, 348, 1443, 1443, 1443, 75, 330, 300, 312, 313, 594, 265, 15, 78, 943, 0, 6, 299},
{44, 1443, 0, 183, 94, 2, 0, 580, 344, 280, 379, 336, 175, 113, 1443, 307, 28, 96, 1443, 335},
}
},
{
"GCM2_PITX1_CAP-SELEX_TCTTTC40NTTG_AAB_RTRCGGGNNGATTA_1_3",
14,
{
{1421, 192, 640, 558, 459, 21, 0, 304, 423, 52, 2099, 16, 153, 2099},
{412, 273, 195, 2099, 108, 11, 9, 576, 117, 63, 458, 74, 335, 50},
{678, 291, 1459, 574, 2099, 2099, 2099, 333, 1465, 2099, 190, 30, 97, 228},
{135, 2099, 69, 460, 539, 37, 9, 887, 94, 347, 205, 2099, 2099, 325},
}
},
{
"GCM2_PITX1_CAP-SELEX_TCTTTC40NTTG_AAB_RTRCGGGSGATTAN_1_3",
14,
{
{4134, 766, 2033, 3425, 1538, 0, 7, 588, 53, 6672, 0, 670, 6672, 1756},
{1557, 996, 719, 6672, 17, 0, 12, 3401, 74, 1562, 146, 585, 205, 1037},
{2538, 646, 4639, 1641, 6672, 6672, 6672, 3271, 6672, 149, 44, 133, 523, 2372},
{702, 6672, 18, 2618, 740, 0, 23, 766, 250, 128, 6672, 6672, 1556, 1507},
}
},
{
"GCM2_SOX15_CAP-SELEX_TCGCCA40NCCT_AAB_ATRCGGGYNNNNNYWTTGTNN_1_3u",
21,
{
{281, 18, 94, 69, 26, 0, 2, 33, 115, 62, 50, 31, 36, 32, 161, 27, 10, 65, 34, 54, 63},
{78, 32, 5, 281, 0, 0, 0, 107, 48, 73, 32, 73, 137, 184, 9, 7, 6, 16, 14, 51, 52},
{69, 14, 187, 106, 281, 281, 281, 23, 44, 55, 106, 60, 38, 9, 16, 0, 18, 281, 5, 12, 77},
{1, 281, 3, 75, 18, 0, 0, 174, 74, 91, 92, 118, 71, 97, 120, 281, 281, 11, 281, 164, 89},
}
},
{
"GCM2_SOX15_CAP-SELEX_TCGCCA40NCCT_AAB_RTRCGGGNNNNNNNYWTTGTNN_1_3u",
22,
{
{206, 23, 77, 72, 39, 8, 0, 13, 89, 72, 79, 58, 18, 9, 53, 177, 35, 32, 44, 38, 21, 56},
{37, 13, 12, 257, 10, 3, 3, 79, 36, 48, 51, 36, 58, 89, 122, 27, 25, 29, 33, 23, 72, 39},
{51, 43, 180, 118, 257, 257, 257, 25, 66, 43, 56, 60, 63, 58, 35, 41, 24, 9, 257, 12, 48, 17},
{18, 257, 2, 46, 30, 0, 0, 141, 66, 94, 71, 103, 118, 101, 135, 80, 257, 257, 44, 257, 116, 144},
}
},
{
"GCM2_SOX15_CAP-SELEX_TCGCCA40NCCT_AAB_RTRCGGGNNNNRNACAAWN_1_3u",
19,
{
{242, 51, 77, 43, 12, 0, 0, 17, 133, 58, 97, 203, 144, 284, 2, 284, 284, 95, 143},
{47, 40, 0, 284, 13, 4, 0, 82, 25, 73, 66, 55, 62, 14, 284, 30, 6, 11, 24},
{42, 0, 207, 59, 284, 284, 284, 29, 44, 72, 84, 81, 37, 23, 18, 8, 12, 0, 112},
{24, 284, 4, 72, 43, 8, 4, 156, 81, 81, 37, 86, 41, 55, 32, 13, 13, 189, 5},
}
},
{
"GCM2_SOX15_CAP-SELEX_TCGCCA40NCCT_AAB_RTRCGGGNNNRNACAAWN_1_3u",
18,
{
{288, 30, 108, 68, 0, 0, 0, 69, 72, 178, 259, 186, 367, 0, 367, 367, 90, 138},
{58, 14, 10, 367, 1, 1, 3, 145, 82, 82, 70, 30, 15, 367, 24, 14, 15, 9},
{79, 0, 260, 102, 367, 367, 367, 23, 168, 56, 109, 75, 35, 13, 0, 0, 12, 174},
{9, 367, 0, 38, 14, 23, 4, 130, 46, 50, 100, 76, 49, 94, 22, 47, 278, 46},
}
},
{
"GCM2_TBX21_CAP-SELEX_TGTTCA40NCTG_AAB_AGGTGTNNNGSGGGN_1_3",
15,
{
{4220, 553, 86, 0, 233, 731, 325, 2600, 1768, 1077, 583, 124, 23, 225, 640},
{244, 152, 0, 33, 18, 87, 2552, 35, 25, 173, 1842, 47, 7, 31, 1076},
{723, 4220, 4220, 351, 4220, 439, 959, 1556, 11, 4220, 2379, 4220, 4220, 4220, 461},
{1207, 805, 0, 4220, 0, 4220, 384, 29, 2416, 65, 653, 227, 40, 39, 2043},
}
},
{
"GCM2_TBX21_CAP-SELEX_TGTTCA40NCTG_AAB_NNNCGGGNNNGGTGTNN_1_3",
17,
{
{3703, 0, 104, 1748, 120, 0, 40, 158, 105, 3536, 642, 447, 424, 487, 721, 754, 3537},
{87, 59, 0, 3908, 398, 90, 0, 2794, 837, 0, 273, 232, 252, 153, 1147, 157, 100},
{5, 107, 3195, 572, 3908, 3908, 3908, 132, 148, 224, 3908, 3908, 800, 3908, 243, 2856, 154},
{113, 3754, 611, 446, 93, 274, 220, 825, 2818, 151, 485, 180, 3908, 65, 3908, 141, 116},
}
},
{
"GCM2_TEF_CAP-SELEX_TGACAG40NACA_AAB_RTRCGGGNNNNTTACGTAA_1_3",
19,
{
{471, 11, 221, 58, 0, 0, 6, 20, 50, 90, 247, 0, 0, 701, 5, 262, 10, 701, 701},
{65, 0, 8, 701, 32, 0, 7, 209, 44, 37, 156, 0, 6, 0, 701, 13, 32, 19, 0},
{230, 64, 480, 291, 701, 701, 701, 116, 293, 446, 299, 0, 99, 55, 0, 701, 5, 17, 0},
{0, 701, 8, 101, 94, 0, 6, 356, 314, 127, 0, 701, 701, 32, 367, 0, 701, 0, 14},
}
},
{
"GFI1B_HT-SELEX_TTCTCA40NCCT_KR_NMAATCACNGCANNNCACTMN_2_2",
21,
{
{3531, 11772, 17270, 17280, 0, 0, 16358, 1475, 5099, 2496, 544, 13440, 4201, 2016, 827, 723, 16823, 1844, 1664, 4081, 4693},
{4799, 5136, 1, 18, 16, 17280, 110, 15689, 167, 344, 16544, 4203, 5942, 6505, 3856, 16374, 222, 15294, 197, 11692, 5327},
{3750, 935, 2, 4, 6, 9, 34, 5192, 4107, 16385, 352, 4049, 2599, 3444, 5075, 2150, 463, 1234, 110, 2864, 4050},
{5200, 668, 24, 1, 17280, 0, 3346, 43, 7907, 713, 3021, 5563, 4538, 5316, 7521, 1169, 1513, 3936, 16793, 2949, 3210},
}
},
{
"GLI2_FLI1_TCGTCT40NGGTG_YYIII_NGACCACCCANNCTTCCGN_2_3",
19,
{
{11, 10, 33, 7, 5, 37, 5, 6, 9, 30, 5, 27, 3, 12, 3, 3, 2, 4, 1},
{13, 21, 20, 36, 37, 13, 37, 37, 35, 15, 7, 3, 33, 3, 3, 37, 37, 13, 11},
{9, 35, 14, 3, 3, 2, 3, 4, 11, 22, 5, 4, 1, 4, 4, 1, 0, 33, 14},
{4, 7, 4, 1, 5, 13, 3, 5, 12, 16, 21, 3, 16, 37, 37, 0, 1, 13, 11},
}
},
{
"GLI2_FLI1_TCGTCT40NGGTG_YYIII_NRYWTCCGGNCCACMCACN_2_3",
19,
{
{12, 60, 9, 46, 6, 0, 3, 3, 5, 51, 34, 29, 96, 25, 52, 23, 97, 30, 20},
{43, 23, 58, 3, 8, 106, 106, 8, 34, 32, 100, 102, 37, 102, 53, 99, 47, 92, 36},
{16, 41, 7, 9, 9, 0, 2, 105, 101, 8, 14, 19, 30, 25, 9, 20, 36, 34, 38},
{35, 12, 45, 60, 105, 3, 2, 25, 12, 14, 19, 18, 24, 22, 11, 29, 32, 27, 13},
}
},
{
"GLI2_HT-SELEX_TAAGTA40NTGA_AI_GACCACMCACNNNG_1_3",
14,
{
{493, 8874, 366, 20, 8874, 27, 2879, 951, 8874, 3084, 2751, 3073, 2434, 1913},
{514, 2471, 8874, 8874, 1040, 8874, 5995, 8874, 201, 8874, 1627, 1286, 3219, 3195},
{8874, 1540, 16, 25, 642, 17, 41, 177, 1575, 2189, 3679, 2058, 1040, 8874},
{1138, 16, 79, 26, 1034, 2, 13, 1193, 267, 2103, 818, 2457, 2181, 2154},
}
},
{
"GLI2_HT-SELEX_TAAGTA40NTGA_AI_GCGACCACNCTG_1_3",
12,
{
{348, 128, 16, 1437, 6, 0, 1437, 5, 709, 314, 671, 843},
{184, 1437, 10, 148, 1437, 1437, 21, 1437, 386, 1437, 117, 221},
{1437, 116, 1437, 29, 6, 8, 6, 9, 233, 92, 215, 1437},
{203, 83, 36, 15, 8, 4, 14, 5, 109, 137, 1437, 308},
}
},
{
"GLI2_SOX11_TCGTCT40NGGTG_YUIII_NRCCCACCGAACAMN_2_3",
15,
{
{116, 249, 415, 200, 137, 541, 57, 54, 79, 572, 575, 20, 573, 333, 146},
{219, 211, 429, 496, 559, 183, 571, 571, 48, 82, 40, 585, 45, 233, 124},
{159, 294, 140, 124, 52, 50, 36, 5, 570, 15, 12, 6, 40, 85, 73},
{96, 124, 126, 88, 76, 72, 59, 20, 52, 25, 6, 4, 16, 69, 247},
}
},
{
"GLI3_RFX3_TTTGCT40NCGT_YSII_NCCACCCACGTTGYYAYRNNNNN_2_3",
23,
{
{322, 105, 23, 369, 40, 134, 53, 351, 27, 15, 61, 41, 20, 23, 19, 354, 27, 118, 117, 81, 156, 197, 26},
{25, 389, 381, 48, 389, 384, 388, 42, 335, 0, 17, 59, 2, 279, 210, 8, 102, 10, 96, 134, 32, 136, 244},
{39, 26, 27, 10, 38, 34, 29, 68, 49, 389, 8, 3, 389, 23, 11, 23, 29, 269, 143, 35, 60, 26, 64},
{4, 14, 23, 19, 5, 15, 14, 80, 29, 2, 347, 382, 3, 104, 179, 56, 276, 6, 34, 140, 141, 30, 56},
}
},
{
"GLI3_RFX3_TTTGCT40NCGT_YSII_NRCCACMCACGTTGYYAN_2_3",
18,
{
{39, 371, 92, 74, 552, 35, 135, 71, 495, 47, 29, 95, 93, 68, 44, 35, 508, 64},
{93, 80, 563, 563, 51, 555, 436, 555, 55, 510, 51, 35, 172, 3, 431, 326, 76, 126},
{368, 157, 23, 65, 65, 32, 38, 15, 139, 60, 569, 20, 4, 567, 38, 84, 138, 65},
{71, 21, 16, 13, 31, 12, 0, 20, 41, 31, 14, 568, 536, 4, 104, 237, 127, 317},
}
},
{
"GLIS1_HT-SELEX_TTCGGT20NGA_R_NGACCCCCCACGANGN_2_4",
16,
{
{3236, 3, 6314, 0, 4, 0, 3, 0, 6, 6781, 0, 7, 5759, 2846, 7, 857},
{1842, 44, 0, 4807, 4769, 4796, 4817, 4702, 4505, 3, 4549, 0, 4, 1340, 5, 3054},
{100, 8617, 6, 2, 2, 11, 5, 0, 5, 160, 0, 10081, 32, 0, 9572, 1344},
{891, 1016, 8, 0, 3, 0, 2, 7, 2, 6, 0, 51, 2024, 2786, 24, 1029},
}
},
{
"GLIS1_HT-SELEX_TTTGTA40NTCC_KS_NACCCCCCACGWMGN_2_3",
15,
{
{101, 1032, 19, 11, 182, 1, 211, 5, 1100, 20, 423, 736, 477, 70, 309},
{393, 355, 1162, 1169, 1058, 1170, 1122, 1158, 38, 1155, 285, 130, 596, 352, 542},
{324, 189, 0, 4, 4, 6, 5, 5, 355, 37, 943, 261, 100, 992, 105},
{350, 14, 29, 0, 183, 6, 0, 29, 19, 20, 160, 364, 326, 131, 211},
}
},
{
"GMEB1_HT-SELEX_TCTGCT40NTGT_KX_NKACGTANNNTACGTMN_1_4",
17,
{
{115, 562, 8890, 14, 26, 14, 8890, 5649, 2571, 185, 373, 8890, 20, 318, 93, 6786, 5676},
{517, 578, 22, 8890, 10, 1241, 1804, 2810, 1861, 262, 732, 19, 8890, 11, 1078, 2104, 2491},
{2509, 1866, 1078, 7, 8890, 35, 709, 252, 2001, 2529, 1851, 1258, 17, 8890, 33, 508, 612},
{5749, 7025, 98, 331, 20, 8890, 375, 179, 2457, 5915, 8890, 18, 31, 8, 8890, 566, 111},
}
},
{
"GMEB2_HT-SELEX_TGGATG20NGA_O_WRCGTAACCACGYN_1_4",
14,
{
{551, 716, 3, 1, 0, 1042, 1042, 166, 15, 1042, 0, 0, 1, 698},
{7, 0, 1042, 0, 33, 26, 53, 1042, 1042, 4, 1042, 57, 176, 0},
{85, 325, 1, 1042, 0, 356, 5, 351, 11, 31, 0, 1042, 1, 4},
{490, 1, 0, 1, 1042, 1, 22, 49, 139, 2, 0, 1, 866, 339},
}
},
{
"GRHL1_HT-SELEX_TCCAAC20NTA_Q_AACCGGWNNNWCCGGTT_2_3",
17,
{
{2101, 2238, 0, 157, 555, 26, 763, 520, 565, 1455, 1776, 2, 492, 678, 0, 389, 201},
{142, 99, 1828, 1824, 402, 24, 274, 675, 451, 164, 67, 1774, 1728, 137, 91, 130, 581},
{950, 160, 122, 237, 2797, 3717, 103, 137, 406, 390, 199, 0, 263, 3549, 3812, 53, 171},
{464, 239, 5, 599, 927, 0, 2296, 1226, 1376, 637, 750, 1, 344, 368, 4, 3316, 2896},
}
},
{
"GRHL1_HT-SELEX_TCCAAC20NTA_Q_NAACCGGTTN_1_3",
10,
{
{8451, 15112, 15112, 8, 1223, 1735, 3, 1498, 827, 2249},
{1887, 288, 77, 15112, 15112, 541, 0, 336, 2961, 4766},
{2358, 1444, 215, 0, 161, 15112, 15112, 60, 124, 1135},
{2416, 960, 662, 6, 771, 1291, 5, 15112, 15112, 6962},
}
},
{
"GSC2_FLI1_TTTCTA40NCAT_YYIII_NTAATMCTTCCGGTN_1_3",
15,
{
{62, 60, 434, 434, 42, 205, 0, 42, 5, 0, 0, 1, 33, 136, 96},
{178, 56, 54, 32, 83, 228, 434, 2, 1, 434, 434, 19, 138, 349, 134},
{86, 19, 70, 30, 153, 82, 13, 25, 1, 0, 0, 434, 434, 60, 98},
{108, 434, 43, 40, 434, 36, 63, 434, 434, 0, 1, 75, 125, 434, 107},
}
},
{
"GSC2_HT-SELEX_TTGTGG40NCGG_KO_YTAATCCN_1_3b0",
8,
{
{1165, 294, 3019, 3019, 257, 911, 1249, 472},
{1624, 0, 20, 0, 70, 3019, 3019, 685},
{902, 0, 93, 164, 746, 1459, 1253, 1123},
{1396, 3019, 515, 0, 3019, 1044, 1534, 739},
}
},
{
"GSC2_TEAD4_TTTCTA40NCAT_YJII_NMRTTAACATTCCN_1_3",
14,
{
{68, 208, 258, 91, 78, 350, 350, 87, 350, 12, 163, 9, 26, 147},
{46, 142, 187, 143, 81, 168, 19, 350, 2, 0, 3, 350, 350, 43},
{138, 577, 92, 63, 49, 183, 182, 33, 31, 2, 53, 22, 8, 56},
{98, 175, 143, 350, 350, 127, 29, 3, 0, 350, 350, 11, 108, 105},
}
},
{
"GSC_MEIS3_TGCCAC40NGCC_YRIIII_NTGACANTAATCYN_1_3",
14,
{
{40, 34, 3, 170, 0, 170, 10, 18, 170, 170, 23, 39, 28, 32},
{39, 44, 4, 11, 170, 6, 89, 33, 27, 7, 25, 170, 119, 50},
{42, 15, 170, 11, 2, 43, 42, 9, 61, 6, 45, 25, 44, 54},
{50, 170, 5, 27, 0, 18, 29, 170, 23, 7, 170, 30, 52, 35},
}
},
{
"GSC_ONECUT1_TGCCAC40NGCC_YJII_ATCGATNNNTAATCC_1_3",
15,
{
{3410, 8, 10, 1556, 3410, 376, 1371, 752, 869, 424, 3410, 3410, 249, 588, 1001},
{50, 17, 3410, 119, 10, 8, 641, 1184, 1050, 151, 106, 15, 212, 3410, 3410},
{532, 4, 19, 3410, 5, 5, 1010, 781, 917, 24, 623, 54, 391, 604, 1712},
{128, 3410, 31, 104, 137, 3410, 389, 694, 574, 3410, 633, 31, 3410, 913, 1557},
}
},
{
"GSC_TBX20_TATAGT40NATAA_YWIIII_NGTGTTAATCCN_1_3",
12,
{
{1698, 949, 539, 403, 3339, 380, 4612, 4612, 232, 390, 284, 280},
{929, 1846, 2873, 377, 2747, 114, 0, 22, 135, 4612, 4612, 295},
{1110, 4612, 283, 4612, 503, 155, 172, 39, 476, 2917, 505, 3795},
{874, 1139, 4612, 246, 4612, 4612, 58, 47, 4612, 590, 1769, 241},
}
},
{
"GSC_TBX21_TGCCAC40NGCC_YYI_NAGGTGTGANGGATTAN_1_3",
17,
{
{272, 900, 34, 0, 3, 0, 28, 48, 900, 358, 339, 144, 900, 7, 8, 900, 146},
{61, 4, 23, 1, 10, 0, 87, 141, 1, 66, 84, 13, 34, 1, 29, 4, 68},
{278, 258, 900, 900, 1, 900, 29, 900, 166, 416, 900, 900, 10, 2, 8, 23, 486},
{289, 15, 57, 3, 900, 0, 900, 612, 2, 60, 20, 95, 17, 900, 900, 51, 200},
}
},
{
"GSX1_TBX4_TCAAAG40NGAG_YWII_NTAATKAGGTGTNRN_1_3",
15,
{
{448, 446, 2371, 2371, 333, 512, 2371, 1079, 19, 50, 73, 951, 165, 1677, 660},
{663, 160, 123, 49, 403, 58, 15, 375, 156, 138, 20, 895, 592, 137, 572},
{331, 122, 365, 210, 184, 1303, 486, 2371, 2371, 23, 2371, 292, 706, 694, 584},
{929, 2371, 256, 62, 2371, 1069, 44, 491, 44, 2371, 29, 2371, 908, 312, 554},
}
},
{
"GSX2_ONECUT1_TTGTAG40NTCT_YJII_ATCGATWAATTR_1_3",
12,
{
{1133, 127, 106, 426, 1133, 31, 560, 1133, 1133, 148, 238, 647},
{45, 82, 1133, 91, 118, 45, 133, 162, 78, 83, 673, 91},
{100, 113, 106, 1133, 63, 47, 22, 230, 60, 125, 296, 486},
{129, 1133, 251, 151, 127, 1133, 573, 242, 247, 1133, 1133, 148},
}
},
{
"GSX2_TBX4_TTGTAG40NTCT_YWII_NAGGTGTTAAYKAGGTGN_2_3",
18,
{
{184, 696, 205, 37, 44, 22, 234, 159, 722, 758, 103, 170, 730, 292, 75, 84, 129, 184},
{117, 102, 262, 82, 237, 33, 334, 65, 9, 14, 176, 39, 21, 159, 173, 156, 58, 193},
{286, 282, 685, 744, 33, 763, 61, 33, 133, 38, 71, 445, 236, 677, 736, 65, 750, 118},
{184, 166, 118, 54, 746, 17, 697, 714, 44, 4, 560, 300, 89, 191, 85, 730, 86, 276},
}
},
{
"GSX2_TCF7L1_TCGCGT40NCGG_YAFII_NATCAAANNNYAATTAN_1_3",
17,
{
{54, 146, 9, 59, 146, 146, 146, 50, 55, 30, 41, 146, 146, 4, 37, 146, 52},
{36, 9, 9, 146, 12, 20, 29, 33, 23, 40, 74, 54, 23, 0, 31, 7, 25},
{12, 16, 11, 43, 11, 23, 27, 41, 27, 54, 10, 35, 18, 4, 18, 20, 46},
{44, 17, 146, 202, 22, 46, 39, 22, 41, 22, 72, 61, 18, 146, 146, 14, 22},
}
},
{
"HES1_HT-SELEX_TCTTTC20NTTG_AL_GNCACGTGNC_1_3",
10,
{
{188, 219, 27, 994, 3, 11, 28, 8, 118, 167},
{210, 229, 994, 7, 994, 2, 479, 8, 426, 994},
{994, 430, 10, 485, 2, 994, 6, 994, 231, 221},
{162, 115, 11, 21, 9, 2, 994, 22, 219, 180},
}
},
{
"HES5_TEAD4_TCTACG40NCTC_YJII_NCACGYGNNNNNNCATTCCN_1_3",
20,
{
{67, 61, 223, 2, 9, 8, 65, 12, 36, 63, 70, 49, 100, 93, 223, 7, 114, 6, 12, 112},
{30, 223, 20, 223, 3, 62, 55, 103, 99, 68, 62, 81, 11, 223, 1, 3, 2, 223, 223, 18},
{120, 7, 84, 7, 223, 2, 223, 47, 41, 56, 34, 53, 99, 23, 21, 4, 47, 12, 3, 37},
{6, 42, 20, 72, 8, 161, 40, 61, 47, 37, 57, 39, 13, 1, 1, 223, 223, 10, 75, 57},
}
},
{
"HES7_ETV5_TCTCTA40NCGAT_YJII_NGGCACGYGNCCGGAASYN_2_3",
19,
{
{255, 200, 169, 29, 2243, 481, 479, 21, 75, 603, 46, 257, 57, 98, 2235, 1820, 272, 543, 1263},
{262, 118, 140, 2276, 3, 2267, 1, 551, 1, 616, 2264, 2246, 77, 123, 312, 96, 871, 829, 158},
{50, 2248, 2154, 43, 79, 25, 2274, 26, 2275, 486, 38, 73, 1967, 2265, 48, 42, 1314, 326, 716},
{1709, 52, 77, 10, 38, 37, 17, 1724, 39, 572, 55, 30, 407, 252, 181, 911, 61, 961, 141},
}
},
{
"HESX1_HT-SELEX_TCTTCT20NCTG_Z_NTAATTRGYAATTAN_2_3",
15,
{
{255, 21, 1185, 1176, 11, 22, 420, 182, 15, 1167, 1200, 20, 87, 1186, 471},
{472, 28, 1, 1, 4, 17, 2, 0, 872, 46, 40, 27, 41, 2, 99},
{183, 11, 18, 6, 14, 22, 1014, 1301, 15, 33, 31, 7, 7, 24, 416},
{460, 1242, 37, 3, 1247, 1225, 8, 129, 552, 53, 21, 1222, 1218, 32, 311},
}
},
{
"HIC1_HT-SELEX_TAGAGA40NCGC_KS_NRTGCCAMCN_1_3",
10,
{
{674, 1883, 0, 0, 0, 51, 4280, 2609, 514, 574},
{1669, 221, 0, 0, 4280, 4280, 3256, 1671, 4280, 1803},
{872, 2398, 0, 4280, 66, 0, 0, 598, 448, 987},
{1066, 6, 4280, 0, 0, 0, 63, 717, 555, 916},
}
},
{
"HIC2_HT-SELEX_TGAGCA20NGA_AC_RTGCCMNNN_1_4",
9,
{
{2606, 0, 494, 23, 435, 1466, 2493, 770, 760},
{394, 117, 354, 4891, 4891, 3425, 710, 2200, 1732},
{2285, 0, 4891, 14, 0, 0, 1290, 1237, 1001},
{367, 4891, 151, 0, 59, 0, 399, 684, 1398},
}
},
{
"HINFP1_HT-SELEX_TCAAGG20NGAA_W_CAACGTCCGCNN_2_3",
12,
{
{23, 285, 276, 1, 0, 0, 0, 0, 0, 1, 85, 77},
{340, 131, 45, 388, 14, 0, 404, 413, 31, 395, 55, 84},
{106, 113, 217, 97, 484, 0, 13, 0, 472, 15, 188, 154},
{100, 53, 17, 7, 10, 470, 0, 3, 21, 12, 97, 107},
}
},
{
"HINFP1_HT-SELEX_TCAAGG20NGAA_W_GCGGACSNNNNNNSGTCCGC_2_4",
20,
{
{54, 0, 0, 0, 1875, 0, 0, 13, 179, 231, 21, 1389, 1069, 0, 0, 8, 0, 2, 0, 3},
{2, 2068, 0, 0, 1, 1968, 293, 723, 804, 620, 1524, 28, 324, 1657, 0, 1, 1703, 1798, 4, 1789},
{2995, 0, 2000, 2601, 0, 2, 2261, 321, 296, 1502, 109, 425, 595, 318, 2116, 5, 0, 0, 2032, 13},
{22, 0, 0, 8, 5, 0, 11, 1361, 1162, 23, 525, 75, 14, 0, 2, 2272, 0, 0, 2, 17},
}
},
{
"HINFP1_HT-SELEX_TCAAGG20NGAA_W_GCGGACSNNSNNSGTCCGC_2_4",
19,
{
{133, 6, 0, 1, 2541, 0, 0, 103, 130, 30, 1483, 1459, 6, 0, 0, 4, 0, 1, 10},
{34, 2779, 0, 17, 14, 2634, 934, 758, 503, 1528, 498, 277, 2182, 0, 8, 2415, 2373, 2, 2558},
{2939, 0, 3293, 3783, 0, 2, 2369, 670, 816, 1438, 464, 931, 533, 2938, 24, 0, 0, 2926, 34},
{0, 3, 0, 23, 0, 2, 3, 1851, 2031, 95, 230, 41, 0, 0, 3192, 0, 2, 0, 3},
}
},
{
"HMBOX1_HT-SELEX_TCCTGG20NCG_Z_NYTAGTTAMN_1_4",
10,
{
{487, 122, 75, 1231, 2, 26, 237, 1231, 753, 202},
{449, 683, 25, 0, 51, 1, 50, 4, 478, 542},
{194, 186, 63, 367, 1231, 5, 8, 17, 130, 370},
{101, 547, 1231, 44, 5, 1231, 1231, 102, 140, 117},
}
},
{
"HMBOX1_HT-SELEX_TTAGCT40NCCT_KT_NCTAGTTAN_1_4",
9,
{
{3051, 259, 322, 7504, 0, 0, 1056, 7504, 1754},
{1852, 7504, 65, 752, 0, 14, 904, 36, 2772},
{2402, 1372, 21, 2828, 7504, 221, 268, 314, 2139},
{199, 1185, 7504, 0, 0, 7504, 7504, 170, 840},
}
},
{
"HMX2_HT-SELEX_TCGGGT40NAAG_KZ_NCCAMTTAAN_1_3",
10,
{
{7533, 4648, 450, 13838, 4430, 0, 573, 13838, 13838, 3171},
{1999, 13838, 13838, 0, 9409, 0, 1457, 8, 749, 5033},
{2210, 7623, 137, 1844, 147, 0, 0, 663, 1350, 2619},
{2097, 4814, 48, 5, 479, 13838, 13838, 1453, 2199, 3015},
}
},
{
"HMX3_RUNX2_TACTGG40NGGA_YII_NRACCGCAATTAMN_1_3",
14,
{
{237, 453, 902, 19, 48, 267, 3, 902, 902, 339, 322, 902, 483, 99},
{270, 94, 48, 902, 902, 268, 902, 20, 113, 125, 217, 207, 419, 634},
{39, 449, 34, 6, 10, 902, 3, 85, 62, 214, 87, 188, 124, 40},
{356, 80, 16, 3, 10, 47, 4, 37, 89, 902, 902, 234, 171, 129},
}
},
{
"HNF1A_HT-SELEX_TGAGCA20NCGA_W_NRTTAATNATTAACN_1_2",
15,
{
{5209, 6981, 376, 2914, 14149, 14149, 1274, 3340, 14149, 711, 42, 14149, 14149, 1488, 3972},
{2441, 415, 1060, 2170, 3, 633, 423, 3750, 9, 13, 228, 237, 695, 14149, 3427},
{3490, 7168, 903, 544, 246, 8, 7, 4540, 339, 845, 4, 1337, 1095, 655, 2275},
{3009, 636, 14149, 14149, 14, 364, 14149, 2518, 651, 14149, 14149, 1638, 174, 914, 4475},
}
},
{
"HNF4A_HT-SELEX_TACCTT40NCGA_KO_NRGTCCAAAGGTCRN_1_3",
15,
{
{212, 301, 3, 2, 100, 7, 651, 651, 651, 0, 3, 0, 2, 465, 174},
{70, 7, 2, 1, 651, 651, 0, 1, 0, 0, 0, 4, 651, 5, 217},
{325, 350, 651, 17, 41, 4, 7, 2, 5, 651, 651, 24, 7, 186, 101},
{43, 7, 7, 651, 104, 15, 0, 3, 0, 1, 64, 651, 35, 9, 159},
}
},
{
"HNF4A_HT-SELEX_TACCTT40NCGA_KO_NRGTCCAAAGTCCRN_1_3",
15,
{
{169, 279, 2, 0, 71, 7, 529, 529, 529, 0, 0, 14, 0, 483, 179},
{70, 2, 2, 2, 529, 529, 3, 3, 2, 1, 1, 529, 529, 2, 168},
{252, 249, 529, 22, 27, 5, 17, 3, 7, 529, 2, 12, 0, 45, 60},
{39, 5, 2, 529, 64, 1, 0, 3, 10, 2, 529, 62, 8, 8, 122},
}
},
{
"HNF4A_HT-SELEX_TCCGTG40NTGC_AI_RRGGTCAAAGTCCRNN_1_3",
16,
{
{14045, 13892, 34, 3197, 869, 39, 36388, 36388, 36388, 40, 37, 494, 50, 30205, 12371, 8592},
{7433, 428, 38, 245, 1228, 36388, 26, 33, 42, 43, 62, 36388, 36388, 181, 9751, 9136},
{22343, 22496, 36388, 36388, 8136, 55, 556, 79, 540, 36388, 95, 305, 45, 6184, 4817, 7397},
{3351, 216, 45, 9533, 36388, 807, 16, 67, 34, 21, 36388, 4452, 525, 517, 9450, 11263},
}
},
{
"HOMEZ_HT-SELEX_TCGATC20NTAT_Y_NAAACGATNNAN_1_4",
12,
{
{914, 1492, 1492, 1492, 39, 23, 1492, 297, 177, 1009, 1492, 850},
{172, 28, 18, 71, 1492, 28, 0, 22, 105, 41, 357, 211},
{189, 73, 55, 4, 8, 1492, 9, 101, 168, 57, 197, 74},
{216, 226, 176, 190, 0, 63, 9, 1492, 1041, 384, 2166, 357},
}
},
{
"HOXA10_ETV1_TTTCTA40NCCAG_YRIIII_NTTTACGACCGGAWRN_1_3",
16,
{
{25, 30, 21, 48, 79, 10, 15, 79, 12, 2, 0, 0, 79, 38, 31, 8},
{12, 16, 5, 15, 30, 79, 3, 8, 79, 79, 0, 2, 2, 13, 8, 16},
{18, 23, 15, 7, 15, 13, 79, 20, 12, 1, 79, 79, 0, 3, 48, 12},
{25, 79, 79, 79, 5, 51, 15, 8, 9, 0, 0, 2, 5, 41, 5, 43},
}
},
{
"HOXA10_FLI1_TTTCTA40NCCAG_YYIII_NCCGGAARYNNNTTTAYKN_1_3",
19,
{
{1086, 573, 494, 4, 0, 1930, 1930, 1022, 117, 518, 583, 456, 287, 199, 1112, 1930, 358, 271, 827},
{124, 1930, 1930, 0, 0, 14, 55, 86, 746, 369, 427, 319, 222, 62, 116, 85, 883, 173, 128},
{477, 620, 22, 1930, 1930, 7, 9, 908, 192, 706, 560, 521, 292, 84, 145, 54, 131, 1312, 724},
{244, 120, 3, 4, 7, 30, 529, 13, 1185, 337, 360, 634, 1930, 1930, 1930, 40, 1047, 619, 251},
}
},
{
"HOXA10_GABPA_TGCGGT40NTCA_YYIIII_NCGGAARYMRTAAAN_1_3",
15,
{
{56, 54, 5, 13, 258, 258, 50, 17, 104, 127, 17, 258, 258, 258, 99},
{137, 258, 1, 13, 14, 36, 16, 76, 154, 17, 17, 34, 35, 67, 43},
{55, 20, 258, 258, 7, 13, 208, 2, 30, 131, 29, 43, 31, 56, 66},
{9, 5, 7, 20, 5, 46, 0, 182, 41, 11, 258, 169, 19, 63, 50},
}
},
{
"HOXA10_SOX11_TTTCTA40NCCAG_YUIII_NACAAWRNNYMRTAAAN_1_3",
17,
{
{647, 1174, 28, 1174, 1174, 535, 221, 166, 463, 81, 416, 708, 6, 1174, 1174, 1174, 717},
{145, 3, 1174, 1, 48, 38, 27, 287, 173, 389, 758, 21, 152, 25, 61, 90, 192},
{295, 18, 12, 8, 15, 8, 953, 654, 489, 39, 89, 466, 8, 25, 15, 51, 128},
{87, 27, 129, 3, 22, 639, 90, 67, 50, 785, 118, 110, 1174, 542, 53, 161, 137},
}
},
{
"HOXA10_TBX4_TGCGGT40NTCA_YWII_NAGGTGTNANRTCGTAAAN_2_3",
19,
{
{182, 719, 126, 7, 15, 14, 182, 55, 796, 203, 236, 36, 215, 364, 8, 766, 858, 792, 286},
{122, 57, 131, 39, 107, 10, 207, 185, 39, 117, 117, 125, 783, 22, 6, 18, 11, 109, 150},
{375, 370, 817, 848, 34, 865, 200, 357, 201, 367, 615, 51, 58, 817, 6, 52, 28, 80, 163},
{186, 157, 93, 39, 847, 10, 748, 269, 65, 179, 25, 834, 196, 38, 866, 567, 63, 151, 267},
}
},
{
"HOXA10_TBX4_TGCGGT40NTCA_YWII_NTTTAYKAGGTGNNRN_1_3",
16,
{
{251, 172, 65, 631, 1317, 50, 27, 1317, 180, 38, 48, 83, 219, 67, 670, 254},
{92, 53, 17, 50, 22, 440, 4, 10, 411, 107, 81, 60, 189, 347, 90, 282},
{317, 185, 33, 121, 69, 63, 905, 387, 1317, 1317, 110, 1317, 171, 491, 647, 450},
{658, 1317, 1317, 1317, 21, 877, 412, 48, 477, 80, 1317, 55, 738, 412, 199, 330},
}
},
{
"HOXA10_TBX4_TGCGGT40NTCA_YWII_NYMRTWAAAAAGGTGTNRN_2_3",
19,
{
{292, 199, 576, 775, 51, 836, 1386, 1370, 1285, 1241, 1205, 223, 28, 38, 43, 375, 106, 736, 269},
{229, 474, 778, 74, 54, 57, 15, 84, 125, 132, 228, 236, 113, 276, 14, 315, 342, 173, 338},
{749, 171, 143, 608, 30, 103, 57, 87, 291, 338, 513, 1319, 1383, 34, 1409, 299, 520, 623, 462},
{147, 871, 208, 107, 1410, 558, 133, 127, 356, 573, 327, 129, 74, 1359, 13, 1222, 450, 275, 349},
}
},
{
"HOXA10_TEAD4_TTTCTA40NCCAG_YJII_NYMRTAAANNNNNNNNATTCCWN_1_3",
23,
{
{425, 242, 502, 829, 74, 1433, 1433, 1433, 266, 678, 349, 172, 254, 241, 649, 487, 1433, 36, 663, 166, 139, 815, 419},
{336, 546, 931, 134, 107, 36, 179, 39, 199, 144, 588, 606, 232, 476, 75, 821, 10, 10, 37, 1433, 1433, 78, 315},
{534, 104, 76, 604, 93, 85, 31, 18, 58, 157, 249, 189, 268, 377, 632, 107, 87, 16, 330, 118, 45, 251, 307},
{138, 887, 134, 139, 1433, 321, 26, 51, 911, 453, 247, 466, 678, 339, 77, 19, 16, 1433, 1433, 111, 552, 618, 392},
}
},
{
"HOXA13_HT-SELEX_TACTGA40NACC_KP_NCCAATAAAAM_1_3",
11,
{
{294, 63, 0, 954, 954, 0, 954, 954, 954, 954, 196},
{351, 954, 954, 394, 0, 0, 0, 0, 0, 245, 758},
{290, 254, 0, 0, 0, 0, 17, 1, 0, 36, 102},
{18, 0, 54, 0, 0, 954, 0, 0, 0, 82, 194},
}
},
{
"HOXA13_HT-SELEX_TACTGA40NACC_KP_NCTCGTAAAAN_1_3",
11,
{
{1145, 414, 0, 0, 599, 0, 8159, 8159, 8159, 8159, 1521},
{2266, 8159, 0, 8159, 0, 0, 0, 3, 96, 2798, 3307},
{3045, 758, 28, 0, 8159, 41, 0, 0, 0, 711, 1103},
{1703, 0, 8159, 111, 0, 8159, 846, 0, 0, 2678, 2228},
}
},
{
"HOXA2_ONECUT1_TCGTGC40NACC_YJII_ATCGATNNNTAATTA_1_3",
15,
{
{2561, 182, 205, 608, 2561, 151, 616, 911, 701, 611, 2561, 2561, 288, 500, 2561},
{41, 69, 2561, 61, 67, 114, 489, 340, 514, 1476, 1779, 273, 249, 1149, 254},
{98, 33, 87, 2561, 77, 40, 125, 595, 669, 388, 892, 200, 236, 949, 859},
{151, 2561, 1348, 128, 137, 2561, 1331, 715, 677, 2561, 487, 226, 2561, 2561, 505},
}
},
{
"HOXA7_HT-SELEX_TCGCGC20NGA_AN_NYMATTAN_1_3",
8,
{
{1459, 1082, 4447, 8075, 2, 994, 8075, 3164},
{2291, 4990, 3628, 199, 0, 439, 478, 2086},
{3316, 310, 525, 622, 0, 0, 252, 1624},
{1009, 3085, 815, 306, 8075, 8075, 806, 1201},
}
},
{
"HOXA7_HT-SELEX_TGGCTA40NTCC_KR_NYAATTAN_1_4",
8,
{
{481, 0, 4227, 4227, 0, 159, 4227, 828},
{839, 2319, 3335, 83, 0, 0, 0, 1720},
{2302, 9, 417, 25, 0, 815, 0, 977},
{605, 1908, 226, 148, 4227, 4227, 0, 702},
}
},
{
"HOXA9_TEAD4_TACGAC40NGCTA_YJII_GAATGNNAATTA_1_3",
12,
{
{370, 1963, 1963, 16, 72, 74, 164, 1963, 1963, 1210, 827, 1963},
{372, 323, 22, 166, 215, 757, 668, 495, 265, 1087, 433, 277},
{1963, 47, 10, 25, 1963, 228, 673, 338, 626, 1696, 543, 1334},
{347, 899, 81, 1963, 833, 904, 458, 540, 463, 1963, 1963, 270},
}
},
{
"HOXB13_EOMES_CAP-SELEX_TCGTTT40NGTC_AAD_ANGTGTSNNATAAAN_1_2b0",
15,
{
{486, 110, 70, 32, 21, 210, 81, 132, 185, 486, 43, 486, 486, 486, 219},
{96, 88, 97, 117, 7, 127, 239, 120, 187, 18, 29, 29, 6, 89, 90},
{217, 188, 486, 20, 486, 139, 247, 66, 7, 98, 23, 41, 17, 43, 71},
{153, 100, 91, 486, 24, 486, 158, 169, 108, 63, 486, 225, 86, 90, 107},
}
},
{
"HOXB13_EOMES_CAP-SELEX_TCGTTT40NGTC_AAD_NNMRTAAANTMACACNN_1_2b0",
17,
{
{85, 61, 248, 329, 45, 462, 462, 462, 142, 98, 184, 462, 32, 462, 133, 105, 87},
{218, 204, 215, 15, 55, 27, 16, 90, 88, 126, 278, 89, 462, 22, 462, 192, 117},
{99, 34, 31, 133, 3, 33, 10, 30, 113, 56, 87, 173, 30, 140, 77, 56, 46},
{60, 163, 149, 45, 462, 201, 59, 146, 119, 462, 87, 96, 35, 19, 32, 108, 212},
}
},
{
"HOXB13_ETV1_CAP-SELEX_TCTACT40NACA_AAD_RSCGGAARYNNTAAAN_1_2",
16,
{
{95, 9, 43, 3, 0, 180, 180, 39, 0, 105, 85, 109, 180, 180, 180, 88},
{9, 133, 180, 0, 0, 0, 23, 39, 42, 17, 4, 12, 10, 3, 11, 21},
{85, 47, 8, 180, 180, 0, 0, 141, 0, 42, 27, 7, 20, 0, 2, 33},
{23, 4, 2, 0, 14, 7, 35, 0, 138, 14, 64, 180, 57, 5, 57, 37},
}
},
{
"HOXB13_ETV5_TCCCGC40NCGTA_YKII_NMGGAWGYMRTAAAN_1_3",
15,
{
{78, 82, 98, 137, 413, 232, 109, 0, 223, 245, 0, 413, 413, 413, 201},
{189, 331, 95, 99, 54, 57, 150, 113, 190, 5, 12, 0, 15, 32, 78},
{93, 65, 413, 413, 52, 48, 413, 7, 37, 168, 27, 29, 17, 27, 46},
{53, 42, 110, 96, 44, 181, 13, 300, 78, 23, 413, 177, 27, 29, 88},
}
},
{
"HOXB13_MEF2C_TCCCGC40NCGTA_YAFIII_CYWWATTAGGAAAC_1_3",
14,
{
{13, 3, 36, 26, 45, 14, 23, 45, 3, 0, 45, 45, 45, 7},
{45, 29, 16, 3, 0, 0, 1, 8, 0, 2, 10, 3, 3, 45},
{4, 0, 5, 10, 0, 0, 10, 5, 45, 45, 1, 3, 10, 16},
{10, 16, 10, 19, 16, 45, 45, 18, 0, 6, 21, 7, 10, 19},
}
},
{
"HOXB13_TBX21_CAP-SELEX_TTCATC40NCTT_AAD_ARGTGNNANNNMWTAAAN_1_3",
18,
{
{475, 94, 26, 0, 17, 10, 20, 475, 83, 86, 20, 131, 250, 203, 475, 475, 475, 105},
{22, 9, 40, 47, 18, 48, 69, 0, 100, 88, 21, 344, 21, 0, 10, 0, 0, 272},
{22, 382, 475, 51, 475, 29, 361, 0, 40, 59, 223, 0, 54, 10, 0, 0, 15, 75},
{78, 83, 32, 475, 23, 389, 26, 0, 253, 243, 212, 46, 225, 475, 71, 41, 48, 23},
}
},
{
"HOXB13_TBX21_CAP-SELEX_TTCATC40NCTT_AAD_ARGTGNNNNNNATAAA_1_3",
16,
{
{684, 226, 52, 71, 48, 138, 70, 497, 237, 79, 314, 684, 5, 684, 684, 684},
{0, 4, 54, 0, 0, 98, 93, 0, 212, 397, 117, 0, 0, 17, 21, 13},
{135, 458, 684, 111, 684, 41, 342, 172, 90, 51, 4, 0, 13, 39, 56, 0},
{115, 7, 17, 684, 17, 407, 179, 25, 145, 157, 250, 18, 684, 19, 0, 51},
}
},
{
"HOXB13_TBX3_CAP-SELEX_TGGCCA40NTTC_AAD_NNNRTAAANNTNACACYN_1_2",
18,
{
{106, 39, 156, 292, 0, 425, 425, 425, 151, 87, 53, 89, 425, 12, 425, 0, 85, 97},
{209, 201, 149, 16, 4, 0, 13, 8, 129, 120, 66, 190, 50, 425, 18, 425, 319, 124},
{95, 27, 19, 134, 5, 38, 0, 13, 66, 132, 55, 90, 139, 12, 150, 24, 72, 26},
{16, 157, 101, 0, 425, 118, 43, 7, 80, 87, 425, 56, 45, 29, 17, 0, 107, 179},
}
},
{
"HOXB13_TBX3_CAP-SELEX_TGGCCA40NTTC_AAD_NNNRTAAATCACACNN_1_2",
16,
{
{33, 16, 53, 149, 0, 249, 249, 249, 32, 66, 249, 0, 249, 9, 13, 49},
{141, 86, 131, 0, 6, 1, 5, 33, 35, 249, 0, 249, 0, 249, 125, 42},
{48, 22, 15, 100, 10, 17, 1, 2, 11, 78, 82, 7, 55, 3, 66, 17},
{27, 125, 50, 28, 249, 59, 0, 106, 249, 24, 72, 5, 11, 0, 44, 141},
}
},
{
"HOXB13_TEAD4_TCCCGC40NCGTA_YJII_NRGWATKYNCGTAAAWN_1_3",
17,
{
{104, 45, 47, 174, 268, 22, 10, 4, 99, 114, 231, 27, 268, 268, 268, 136, 72},
{46, 20, 61, 33, 13, 20, 16, 212, 46, 268, 39, 20, 25, 15, 57, 78, 50},
{28, 223, 268, 2, 2, 13, 176, 15, 34, 42, 268, 4, 54, 20, 29, 70, 68},
{89, 31, 38, 94, 4, 268, 92, 56, 88, 199, 48, 268, 172, 74, 136, 132, 78},
}
},
{
"HOXB13_TGIF2LX_TGCGAT40NGAT_YVII_NYMRTAAANNTGTCAN_1_3",
16,
{
{729, 599, 1923, 2887, 16, 4784, 4784, 4784, 1569, 714, 100, 78, 85, 23, 4784, 1209},
{2601, 2528, 2862, 82, 122, 259, 35, 136, 1261, 3394, 948, 43, 187, 4784, 160, 1557},
{1102, 187, 139, 1897, 16, 294, 33, 48, 632, 607, 54, 4784, 29, 57, 354, 926},
{352, 2256, 1250, 134, 4784, 1796, 274, 229, 1322, 70, 4784, 34, 4784, 27, 232, 1093},
}
},
{
"HOXB2_ELF1_CAP-SELEX_TTTAGG40NTCT_AY_NNYMATTANNNNNNNGGAAGNN_1_3",
22,
{
{692, 577, 727, 1756, 3484, 0, 343, 3484, 942, 501, 1339, 1425, 824, 810, 1106, 18, 22, 3484, 3484, 540, 437, 1017},
{804, 768, 1541, 1728, 255, 0, 1229, 75, 723, 970, 471, 315, 810, 1235, 2203, 0, 0, 44, 27, 428, 769, 483},
{1218, 1618, 774, 713, 892, 0, 76, 146, 1363, 1336, 934, 821, 902, 1260, 160, 3484, 3484, 15, 0, 3484, 547, 1456},
{770, 522, 1943, 272, 132, 3484, 3484, 349, 455, 677, 740, 923, 948, 180, 15, 18, 17, 23, 260, 36, 1731, 529},
}
},
{
"HOXB2_ELF1_CAP-SELEX_TTTAGG40NTCT_AY_NYMATTANNNNNNNNGGAAGNN_1_3",
22,
{
{571, 578, 1409, 2911, 37, 347, 2911, 630, 372, 590, 1084, 1404, 684, 645, 860, 7, 22, 2911, 2911, 431, 321, 907},
{655, 1251, 1502, 283, 26, 1184, 46, 688, 857, 676, 402, 197, 626, 1070, 1959, 0, 15, 3, 24, 377, 624, 428},
{1318, 788, 677, 715, 17, 72, 176, 1271, 1122, 996, 744, 601, 755, 1050, 97, 2911, 2911, 5, 20, 2911, 432, 1151},
{366, 1660, 193, 119, 2911, 2911, 291, 323, 561, 649, 682, 709, 846, 146, 0, 11, 0, 72, 132, 19, 1534, 426},
}
},
{
"HOXB2_ELF1_CAP-SELEX_TTTAGG40NTCT_AY_TAATKRNNNNGGAAGTN_1_3",
17,
{
{169, 1262, 1262, 33, 72, 833, 338, 286, 361, 330, 0, 0, 1262, 1262, 141, 311, 375},
{40, 107, 65, 329, 167, 99, 309, 332, 349, 873, 9, 0, 24, 31, 96, 548, 260},
{31, 390, 236, 232, 837, 429, 218, 251, 486, 53, 1262, 1262, 0, 1, 1262, 340, 475},
{1262, 302, 32, 1262, 426, 167, 397, 394, 66, 6, 4, 1, 22, 146, 2, 1262, 152},
}
},
{
"HOXB2_ESRRB_CAP-SELEX_TCCTCG40NCAG_AY_TAATKNNNNNNNNAAGGTCA_1_3",
20,
{
{33, 296, 296, 8, 1, 141, 62, 69, 95, 71, 28, 30, 6, 296, 296, 8, 0, 15, 0, 296},
{13, 45, 10, 42, 49, 21, 105, 78, 66, 65, 81, 35, 249, 0, 2, 3, 1, 0, 296, 0},
{6, 42, 0, 7, 127, 111, 68, 103, 66, 62, 75, 65, 38, 3, 0, 296, 296, 11, 0, 25},
{296, 0, 0, 296, 169, 23, 61, 45, 68, 98, 112, 165, 2, 0, 0, 0, 3, 296, 2, 0},
}
},
{
"HOXB2_ESRRB_CAP-SELEX_TCCTCG40NCAG_AY_TAATKRNNNNNNAAGGTCA_1_3",
19,
{
{44, 405, 405, 4, 0, 242, 85, 39, 117, 54, 45, 0, 405, 405, 9, 4, 0, 12, 405},
{37, 58, 0, 9, 27, 26, 149, 133, 67, 104, 124, 336, 5, 11, 2, 0, 3, 405, 0},
{10, 37, 4, 13, 200, 162, 96, 148, 99, 104, 28, 68, 44, 12, 405, 405, 43, 22, 64},
{405, 4, 0, 405, 205, 35, 74, 84, 122, 143, 208, 1, 16, 6, 8, 0, 405, 26, 1},
}
},
{
"HOXB2_ETV7_CAP-SELEX_TGAGGT40NTCC_AY_NSCGGAARNNNNNMATTAN_1_3",
19,
{
{214, 104, 260, 20, 0, 700, 700, 291, 144, 420, 233, 137, 41, 308, 700, 0, 0, 700, 219},
{171, 367, 700, 0, 0, 17, 29, 24, 92, 71, 193, 177, 270, 392, 56, 0, 0, 0, 135},
{233, 333, 72, 700, 700, 0, 2, 409, 0, 154, 212, 295, 90, 105, 161, 16, 23, 17, 301},
{83, 43, 25, 0, 2, 36, 15, 9, 491, 55, 63, 91, 299, 29, 5, 700, 700, 48, 45},
}
},
{
"HOXB2_ETV7_CAP-SELEX_TGAGGT40NTCC_AY_NSCGGAARNNNNNNMATTAN_1_3",
20,
{
{80, 45, 122, 3, 0, 226, 226, 48, 39, 108, 76, 70, 53, 0, 111, 226, 7, 0, 226, 40},
{49, 149, 226, 0, 0, 34, 49, 3, 33, 0, 46, 26, 50, 62, 115, 24, 0, 87, 5, 47},
{85, 77, 49, 226, 226, 0, 0, 178, 0, 100, 72, 132, 113, 16, 0, 138, 9, 3, 43, 121},
{13, 9, 13, 7, 12, 7, 7, 0, 167, 32, 31, 0, 10, 152, 23, 29, 226, 226, 7, 17},
}
},
{
"HOXB2_ETV7_CAP-SELEX_TGAGGT40NTCC_AY_TAATKNNNNGNNNNNNCTTCCNN_1_3",
23,
{
{17, 345, 345, 15, 35, 169, 54, 15, 111, 2, 16, 314, 254, 131, 38, 197, 0, 14, 32, 18, 4, 14, 75},
{36, 21, 16, 113, 13, 12, 136, 136, 192, 3, 6, 7, 29, 2, 100, 37, 345, 16, 6, 345, 345, 54, 153},
{13, 145, 35, 0, 248, 99, 81, 132, 29, 345, 323, 4, 8, 211, 32, 111, 44, 26, 6, 0, 11, 218, 108},
{345, 66, 15, 345, 96, 64, 74, 61, 13, 25, 0, 19, 54, 0, 174, 0, 100, 345, 345, 28, 3, 59, 9},
}
},
{
"HOXB2_HOXB13_CAP-SELEX_TGTGCA40NCCG_AY_NNATCATNGTAAA_1_3",
13,
{
{57, 287, 772, 0, 32, 772, 38, 0, 225, 0, 772, 772, 772},
{253, 387, 11, 32, 772, 115, 191, 708, 15, 16, 5, 0, 80},
{52, 77, 3, 0, 58, 46, 80, 0, 772, 1, 23, 1, 7},
{410, 21, 10, 772, 251, 0, 772, 86, 40, 772, 271, 9, 0},
}
},
{
"HOXB2_HOXB13_CAP-SELEX_TGTGCA40NCCG_AY_NNCGTAAAATTA_1_3",
12,
{
{80, 21, 62, 222, 6, 381, 381, 381, 381, 55, 20, 381},
{256, 47, 381, 6, 0, 15, 38, 81, 97, 110, 232, 29},
{39, 21, 2, 381, 0, 46, 7, 0, 91, 24, 98, 80},
{6, 292, 60, 0, 381, 79, 37, 1, 12, 381, 381, 5},
}
},
{
"HOXB2_HOXB13_CAP-SELEX_TGTGCA40NCCG_AY_NNMATCACATAAAN_1_3",
14,
{
{116, 86, 261, 725, 8, 0, 725, 387, 725, 0, 725, 725, 725, 388},
{325, 286, 464, 52, 49, 725, 350, 725, 21, 0, 43, 0, 28, 247},
{196, 89, 59, 15, 20, 0, 7, 0, 377, 4, 15, 1, 0, 23},
{89, 264, 54, 61, 725, 59, 44, 166, 21, 725, 117, 9, 0, 67},
}
},
{
"HOXB2_NHLH1_CAP-SELEX_TGAGAG40NCGC_AY_NYMATTANNNNNCAGCTGNN_1_3",
20,
{
{49, 13, 86, 202, 12, 17, 202, 19, 49, 55, 75, 15, 3, 202, 8, 0, 26, 0, 0, 4},
{55, 61, 117, 27, 2, 4, 8, 21, 3, 77, 72, 0, 202, 7, 0, 202, 5, 0, 155, 15},
{66, 41, 74, 87, 0, 29, 59, 108, 131, 45, 46, 160, 14, 0, 202, 0, 23, 202, 13, 166},
{33, 141, 8, 74, 202, 202, 32, 55, 19, 26, 9, 33, 0, 0, 17, 14, 202, 7, 35, 18},
}
},
{
"HOXB2_NHLH1_CAP-SELEX_TGAGAG40NCGC_AY_NYMATTANNNNNNCAGCTGNN_1_3",
21,
{
{76, 75, 95, 207, 12, 4, 207, 67, 39, 49, 49, 45, 34, 10, 207, 18, 0, 0, 6, 28, 1},
{31, 94, 112, 55, 0, 137, 0, 23, 66, 14, 89, 157, 29, 207, 0, 61, 207, 9, 9, 140, 27},
{67, 48, 89, 63, 7, 50, 45, 71, 92, 97, 8, 19, 117, 1, 0, 207, 9, 0, 207, 14, 100},
{32, 113, 0, 54, 207, 207, 84, 45, 11, 47, 60, 0, 27, 0, 4, 0, 0, 207, 0, 24, 78},
}
},
{
"HOXB2_NHLH1_CAP-SELEX_TGAGAG40NCGC_AY_NYMATTANNNNNNNCAGCTGNN_1_3",
22,
{
{63, 79, 132, 225, 15, 54, 225, 53, 19, 67, 40, 30, 78, 20, 4, 225, 0, 16, 24, 0, 37, 1},
{28, 97, 93, 21, 19, 118, 37, 33, 111, 20, 16, 21, 118, 22, 225, 13, 34, 225, 0, 6, 169, 0},
{65, 82, 38, 122, 26, 22, 9, 62, 28, 106, 93, 103, 31, 122, 0, 0, 225, 35, 0, 225, 0, 124},
{69, 128, 38, 40, 225, 225, 99, 76, 68, 33, 77, 71, 0, 60, 2, 14, 13, 9, 225, 0, 37, 116},
}
},
{
"HOXB2_PAX9_CAP-SELEX_TTAAAT40NAAT_AY_NNMATTAGTCACGCWTSRNTG_2_3",
21,
{
{97, 55, 148, 422, 19, 15, 423, 0, 25, 0, 440, 0, 0, 0, 256, 4, 0, 317, 66, 3, 34},
{171, 208, 230, 19, 48, 133, 148, 0, 0, 434, 8, 418, 0, 409, 28, 75, 182, 0, 168, 108, 3},
{101, 78, 142, 139, 14, 21, 83, 443, 7, 0, 0, 0, 443, 67, 10, 0, 261, 126, 118, 8, 338},
{75, 103, 107, 49, 441, 405, 76, 3, 431, 21, 0, 50, 0, 0, 176, 437, 4, 0, 91, 435, 178},
}
},
{
"HOXB2_PITX1_CAP-SELEX_TGGCCT40NTAT_AY_TAATKANNGGATTA_1_3",
14,
{
{29, 155, 155, 0, 0, 155, 30, 31, 2, 0, 155, 0, 6, 155},
{2, 46, 24, 35, 0, 40, 46, 4, 19, 0, 7, 17, 8, 1},
{0, 48, 4, 35, 71, 5, 34, 99, 155, 155, 12, 6, 17, 1},
{155, 10, 12, 155, 84, 31, 45, 22, 15, 17, 19, 155, 155, 24},
}
},
{
"HOXB2_PITX1_CAP-SELEX_TGGCCT40NTAT_AY_TAATKRNGGATTA_1_3",
13,
{
{52, 245, 245, 0, 31, 140, 45, 13, 15, 245, 0, 27, 245},
{18, 30, 0, 27, 34, 11, 50, 10, 58, 43, 16, 9, 0},
{46, 77, 0, 54, 118, 105, 95, 245, 245, 2, 11, 23, 13},
{245, 28, 23, 245, 127, 10, 55, 6, 17, 23, 245, 245, 0},
}
},
{
"HOXB2_PITX1_CAP-SELEX_TGGCCT40NTAT_AY_TAATKRNNNNGGATTA_1_3",
16,
{
{36, 269, 269, 48, 19, 144, 55, 55, 89, 95, 47, 0, 269, 18, 15, 269},
{49, 64, 0, 63, 53, 55, 89, 76, 58, 89, 7, 6, 48, 4, 0, 7},
{51, 104, 13, 37, 154, 124, 90, 78, 86, 41, 269, 269, 15, 0, 17, 2},
{269, 17, 28, 269, 114, 47, 35, 60, 36, 44, 27, 35, 0, 269, 269, 36},
}
},
{
"HOXB2_PITX1_CAP-SELEX_TGGCCT40NTAT_AY_TAATKRNRNGGATTA_1_3",
15,
{
{64, 219, 219, 11, 16, 130, 49, 117, 57, 17, 0, 219, 5, 20, 219},
{15, 37, 2, 24, 27, 3, 56, 13, 30, 18, 3, 24, 9, 15, 1},
{10, 63, 0, 3, 117, 89, 61, 102, 81, 219, 219, 25, 12, 22, 10},
{219, 52, 0, 219, 101, 4, 53, 36, 52, 18, 0, 18, 219, 219, 16},
}
},
{
"HOXB2_RFX5_CAP-SELEX_TGCTCT40NTTA_AY_SYMATTANNNNNNRGCAACN_1_2",
20,
{
{295, 199, 452, 1118, 1, 75, 1118, 262, 148, 306, 152, 361, 97, 622, 203, 120, 1118, 1118, 4, 227},
{529, 553, 666, 89, 5, 304, 23, 354, 484, 305, 585, 333, 332, 219, 46, 1118, 3, 20, 1118, 326},
{588, 147, 135, 184, 0, 21, 23, 348, 278, 356, 219, 228, 87, 496, 1118, 44, 71, 17, 9, 454},
{245, 565, 86, 23, 1118, 1118, 148, 153, 207, 150, 162, 195, 601, 46, 35, 434, 38, 11, 26, 111},
}
},
{
"HOXB2_RFX5_CAP-SELEX_TGCTCT40NTTA_AY_TAATKRNNNNGCAAC_1_2",
15,
{
{217, 1368, 1368, 30, 153, 907, 36, 381, 129, 664, 253, 94, 1368, 1368, 11},
{56, 57, 15, 346, 277, 188, 1060, 484, 338, 168, 41, 1368, 24, 15, 1368},
{40, 281, 60, 100, 519, 461, 175, 281, 73, 500, 1368, 22, 119, 50, 17},
{1368, 230, 10, 1368, 849, 147, 98, 222, 829, 37, 18, 444, 68, 39, 69},
}
},
{
"HOXB2_RFX5_CAP-SELEX_TGCTCT40NTTA_AY_TAATKRNNNNNGCAAC_1_2",
16,
{
{114, 1129, 1129, 46, 43, 790, 175, 148, 319, 117, 526, 197, 69, 1129, 1129, 0},
{21, 19, 0, 122, 144, 163, 544, 584, 358, 254, 163, 21, 1129, 20, 35, 1129},
{3, 182, 12, 40, 562, 339, 246, 255, 259, 120, 423, 1129, 29, 86, 35, 17},
{1129, 80, 0, 1129, 567, 149, 164, 142, 194, 638, 17, 20, 396, 61, 22, 52},
}
},
{
"HOXB2_SOX15_CAP-SELEX_TTCGCC40NGAC_AY_ACAAWRSNNNNNYMATTA_1_2",
18,
{
{201, 0, 201, 201, 50, 67, 58, 64, 86, 80, 48, 45, 37, 115, 201, 13, 27, 201},
{0, 201, 3, 2, 0, 22, 68, 76, 40, 38, 63, 56, 122, 86, 42, 4, 101, 13},
{13, 13, 11, 0, 3, 133, 133, 38, 44, 28, 58, 68, 31, 57, 26, 11, 38, 57},
{20, 65, 2, 25, 150, 38, 8, 22, 29, 55, 32, 31, 79, 25, 27, 201, 201, 28},
}
},
{
"HOXB2_SOX15_CAP-SELEX_TTCGCC40NGAC_AY_ACAAWRSNNNNYMATTA_1_2",
17,
{
{367, 0, 367, 367, 116, 145, 104, 112, 135, 94, 75, 52, 240, 367, 0, 56, 367},
{18, 367, 15, 7, 5, 27, 153, 89, 88, 115, 115, 207, 127, 37, 11, 127, 4},
{17, 1, 27, 10, 10, 222, 214, 104, 62, 92, 120, 59, 78, 34, 8, 38, 58},
{18, 51, 19, 11, 251, 36, 41, 62, 82, 66, 56, 160, 32, 0, 367, 367, 51},
}
},
{
"HOXB2_SOX15_CAP-SELEX_TTCGCC40NGAC_AY_ACAAWRSNNNYMATTA_1_2",
16,
{
{154, 0, 154, 154, 34, 75, 65, 71, 47, 8, 23, 97, 154, 0, 25, 154},
{13, 154, 0, 8, 6, 0, 59, 38, 58, 49, 89, 57, 8, 1, 66, 27},
{15, 15, 2, 14, 6, 79, 95, 25, 15, 70, 29, 9, 14, 5, 22, 16},
{27, 18, 0, 36, 120, 25, 21, 20, 34, 27, 65, 0, 1, 154, 154, 9},
}
},
{
"HOXB2_SOX15_CAP-SELEX_TTCGCC40NGAC_AY_NYMATTANNNNNACAATR_1_2",
18,
{
{20, 56, 94, 186, 10, 25, 186, 51, 21, 68, 78, 76, 186, 0, 186, 186, 63, 74},
{79, 90, 91, 10, 21, 63, 28, 39, 65, 48, 33, 64, 32, 186, 25, 4, 32, 3},
{54, 30, 26, 30, 10, 18, 64, 67, 56, 28, 42, 41, 27, 33, 8, 15, 0, 111},
{33, 96, 10, 18, 186, 186, 22, 30, 44, 42, 33, 5, 45, 45, 7, 47, 186, 30},
}
},
{
"HOXB2_SOX15_CAP-SELEX_TTCGCC40NGAC_AY_NYMATTANNNNNNACAATR_1_2",
19,
{
{24, 49, 107, 166, 24, 33, 166, 39, 46, 50, 71, 54, 78, 166, 30, 166, 166, 52, 54},
{67, 59, 59, 18, 9, 96, 14, 51, 59, 58, 55, 46, 15, 28, 166, 0, 5, 20, 33},
{63, 41, 28, 25, 9, 36, 68, 48, 31, 43, 18, 46, 44, 24, 0, 18, 21, 0, 112},
{12, 107, 26, 14, 166, 166, 42, 27, 30, 15, 22, 20, 29, 41, 30, 13, 33, 166, 22},
}
},
{
"HOXB2_SPDEF_CAP-SELEX_TTGCAA40NGTG_AY_ANCCGGATNNNNNNMATTA_1_3",
19,
{
{359, 104, 20, 76, 0, 2, 359, 115, 78, 0, 162, 49, 70, 59, 197, 359, 0, 14, 359},
{0, 219, 359, 359, 0, 0, 0, 4, 53, 143, 29, 157, 55, 92, 163, 18, 2, 54, 8},
{18, 34, 62, 5, 359, 359, 8, 0, 221, 3, 121, 110, 167, 5, 31, 42, 4, 20, 28},
{44, 3, 7, 5, 1, 5, 5, 359, 7, 220, 47, 43, 69, 203, 25, 15, 359, 359, 41},
}
},
{
"HOXB2_TBX21_CAP-SELEX_TGTAGC40NCCT_AY_NAGGTGNTAATKR_1_2",
13,
{
{970, 3744, 733, 74, 100, 47, 453, 973, 3744, 3744, 94, 268, 1542},
{410, 244, 773, 255, 509, 37, 948, 138, 14, 18, 407, 359, 501},
{1447, 1244, 3744, 3744, 70, 3744, 215, 294, 915, 38, 276, 2275, 2201},
{918, 484, 676, 112, 3744, 21, 2128, 3744, 68, 9, 3744, 1469, 934},
}
},
{
"HOXB2_TBX21_CAP-SELEX_TGTAGC40NCCT_AY_NGGTGTGNNNNNTMATTWGCRN_2_3",
22,
{
{498, 221, 22, 0, 4, 105, 206, 250, 268, 181, 274, 106, 276, 417, 793, 5, 25, 556, 443, 16, 618, 73},
{55, 195, 85, 152, 5, 133, 441, 142, 179, 122, 209, 138, 413, 393, 53, 22, 28, 59, 52, 819, 8, 451},
{155, 723, 814, 15, 832, 94, 679, 270, 245, 307, 205, 407, 214, 46, 150, 17, 1, 35, 734, 41, 207, 233},
{121, 121, 70, 821, 12, 791, 469, 168, 137, 219, 141, 179, 672, 102, 36, 831, 829, 267, 238, 60, 10, 73},
}
},
{
"HOXB2_TCF3_CAP-SELEX_TGAAGC40NCTA_AY_NCACCTGNNNNNMATTA_1_3",
17,
{
{819, 0, 2652, 1, 49, 5, 12, 560, 1051, 813, 514, 479, 863, 2652, 0, 97, 2652},
{834, 2652, 18, 2652, 2652, 17, 14, 1238, 831, 893, 1012, 1136, 1789, 394, 68, 1067, 82},
{886, 0, 7, 649, 799, 0, 2652, 324, 326, 376, 650, 333, 438, 490, 36, 146, 131},
{113, 0, 0, 73, 22, 2652, 20, 530, 445, 571, 477, 704, 191, 95, 2652, 2652, 305},
}
},
{
"HOXB5_Methyl-HT-SELEX_TTGTCT40NGCT_KO_RTCGTTAN_1_3",
8,
{
{933, 413, 141, 3376, 65, 453, 2281, 843},
{388, 487, 2281, 37, 148, 265, 41, 352},
{1348, 331, 143, 2281, 14, 117, 221, 596},
{91, 2281, 175, 15, 2281, 2281, 198, 490},
}
},
{
"HOXB7_Methyl-HT-SELEX_TACTCG40NCAA_KT_RTCGTTAN_1_3",
8,
{
{1799, 577, 30, 3448, 78, 811, 5757, 2568},
{484, 942, 5757, 0, 128, 105, 75, 757},
{3958, 62, 75, 5757, 0, 28, 102, 1144},
{145, 5757, 184, 0, 5757, 5757, 291, 1286},
}
},
{
"HOXB7_TEAD4_TCTTAA40NGCA_YJII_NYAATTRNCATWCYN_1_3",
15,
{
{71, 37, 230, 230, 67, 55, 140, 93, 87, 230, 15, 79, 106, 43, 83},
{52, 76, 135, 90, 54, 49, 31, 35, 230, 25, 20, 13, 230, 170, 34},
{67, 14, 59, 47, 34, 60, 90, 79, 35, 51, 12, 37, 60, 19, 39},
{40, 154, 94, 71, 230, 230, 45, 24, 27, 23, 230, 151, 67, 60, 74},
}
},
{
"HOXC10_IRF7_TTGTTC40NTCTA_YAEIIII_NATAAANCGAAAN_1_3",
13,
{
{252, 773, 131, 773, 773, 773, 337, 101, 73, 773, 773, 773, 240},
{237, 193, 292, 65, 11, 56, 135, 773, 23, 59, 31, 37, 197},
{140, 452, 250, 197, 37, 34, 101, 102, 773, 36, 39, 19, 205},
{144, 332, 773, 111, 57, 80, 201, 127, 34, 71, 51, 116, 132},
}
},
{
"HOXC10_Methyl-HT-SELEX_TGCAAA40NGAA_KX_NRTCGTAAAAN_1_4",
11,
{
{6288, 8925, 0, 0, 1482, 0, 36736, 36736, 36736, 36736, 6951},
{10471, 854, 0, 36736, 0, 0, 0, 0, 5, 8669, 14257},
{15608, 27812, 0, 0, 36736, 0, 3, 0, 0, 4574, 5375},
{4369, 0, 36736, 0, 2, 36736, 3047, 0, 14, 10741, 10152},
}
},
{
"HOXC10_PAX5_TTGTTC40NTCTA_YXII_NYGTYACGSNYMATTAANYN_2_3",
20,
{
{139, 131, 101, 223, 82, 498, 70, 150, 40, 138, 78, 114, 510, 74, 173, 501, 501, 85, 64, 130},
{132, 324, 54, 190, 313, 104, 505, 32, 316, 125, 223, 393, 23, 104, 75, 28, 184, 168, 272, 133},
{127, 161, 481, 82, 35, 69, 18, 502, 207, 140, 15, 135, 170, 87, 62, 166, 135, 103, 59, 89},
{137, 178, 191, 476, 209, 71, 225, 12, 30, 132, 300, 72, 16, 520, 490, 103, 24, 179, 245, 182},
}
},
{
"HOXC10_TBX21_CAP-SELEX_TGGCAC40NAAG_AZ_TMRCACYTMATWAA_1_3",
14,
{
{25, 391, 400, 0, 686, 123, 116, 12, 254, 686, 8, 493, 686, 686},
{78, 294, 11, 686, 14, 686, 398, 136, 432, 0, 5, 2, 0, 61},
{20, 21, 286, 0, 177, 17, 86, 7, 58, 69, 28, 0, 0, 1},
{686, 43, 55, 0, 8, 10, 288, 686, 0, 42, 686, 192, 27, 74},
}
},
{
"HOXC10_TBX21_TGTATG40NCGG_YYI_NAGGTGTNRTAAAWN_1_3",
15,
{
{167, 488, 94, 22, 19, 6, 45, 85, 345, 108, 488, 488, 488, 330, 115},
{58, 40, 71, 16, 56, 1, 174, 295, 2, 37, 24, 28, 95, 137, 121},
{153, 211, 488, 488, 47, 488, 21, 56, 143, 51, 42, 19, 82, 175, 123},
{110, 86, 82, 16, 488, 1, 488, 52, 6, 488, 264, 69, 143, 158, 130},
}
},
{
"HOXC10_TBX21_TGTATG40NCGG_YYI_NYMRTAAAAGGTGTNAN_2_3",
17,
{
{308, 258, 570, 695, 383, 1132, 1238, 1227, 1227, 173, 58, 36, 42, 228, 96, 1162, 602},
{183, 413, 629, 106, 204, 170, 95, 68, 57, 246, 54, 100, 16, 253, 248, 55, 189},
{655, 261, 253, 519, 223, 247, 195, 185, 163, 1152, 1263, 40, 1271, 170, 583, 338, 200},
{130, 785, 209, 371, 1197, 525, 159, 220, 110, 234, 77, 1257, 28, 1119, 347, 100, 283},
}
},
{
"HOXC11_FLI1_TCTTGT40NGATC_YYIII_NRYTTCCGGWNRTCGTAAAN_2_3",
20,
{
{222, 537, 102, 442, 377, 70, 40, 15, 305, 463, 376, 404, 89, 122, 466, 31, 858, 935, 923, 371},
{321, 182, 491, 145, 80, 944, 948, 9, 151, 71, 56, 355, 185, 935, 26, 27, 49, 29, 132, 154},
{139, 374, 141, 206, 159, 63, 11, 929, 750, 59, 93, 488, 68, 49, 889, 36, 49, 36, 90, 198},
{269, 138, 422, 849, 901, 3, 6, 98, 518, 466, 426, 36, 923, 123, 44, 951, 701, 99, 175, 229},
}
},
{
"HOXC11_FLI1_TCTTGT40NGATC_YYIII_NYMRTAAAANRCCGGAARTN_2_3",
20,
{
{364, 253, 553, 891, 67, 1376, 1518, 1540, 1367, 312, 1065, 389, 576, 1, 0, 1580, 1500, 849, 139, 395},
{333, 515, 999, 104, 109, 147, 105, 152, 385, 503, 161, 1382, 1441, 2, 2, 15, 50, 62, 645, 345},
{765, 113, 117, 655, 61, 104, 73, 114, 287, 266, 441, 490, 31, 1580, 1581, 0, 2, 719, 187, 555},
{117, 1022, 217, 120, 1568, 1141, 279, 244, 781, 500, 351, 69, 0, 1, 17, 2, 452, 46, 1345, 284},
}
},
{
"HOXC11_FLI1_TCTTGT40NGATC_YYIII_NYMRTAAANNRYTTCCGGYN_1_3",
20,
{
{556, 315, 630, 1143, 21, 1807, 1807, 1807, 497, 259, 1124, 56, 698, 9, 3, 0, 2, 133, 361, 473},
{371, 667, 1177, 136, 28, 99, 27, 271, 584, 618, 247, 927, 6, 0, 1807, 1807, 30, 772, 568, 436},
{720, 154, 148, 664, 19, 77, 15, 65, 247, 355, 683, 144, 64, 5, 0, 0, 1807, 1807, 275, 389},
{161, 1140, 340, 210, 1807, 1226, 207, 304, 479, 575, 179, 880, 1807, 1807, 0, 2, 649, 785, 1239, 510},
}
},
{
"HOXC11_IRF8_TCTTGT40NGATC_YQIIII_NYRAAANYKAAANNNNTTTTAYGAN_2_3",
25,
{
{64, 16, 5, 163, 163, 161, 10, 4, 4, 166, 164, 140, 5, 5, 52, 36, 47, 16, 0, 54, 166, 2, 9, 163, 3},
{47, 102, 0, 0, 3, 23, 120, 80, 3, 7, 1, 0, 63, 18, 56, 44, 15, 0, 0, 3, 0, 98, 0, 16, 85},
{10, 54, 161, 2, 2, 2, 12, 3, 161, 9, 4, 10, 93, 7, 31, 63, 25, 2, 0, 3, 0, 0, 161, 18, 44},
{44, 43, 0, 5, 64, 13, 23, 86, 4, 3, 19, 28, 5, 135, 26, 23, 163, 166, 163, 158, 5, 68, 25, 9, 34},
}
},
{
"HOXC11_ONECUT1_TTTACA40NGCT_YJII_NATCGATNNNNNMRTAAAN_1_3",
19,
{
{193, 1389, 112, 13, 526, 1389, 57, 225, 698, 559, 239, 373, 459, 906, 22, 1389, 1389, 1389, 808},
{105, 37, 48, 1389, 42, 7, 248, 115, 193, 78, 213, 381, 930, 57, 23, 39, 20, 79, 287},
{401, 59, 10, 108, 1389, 38, 36, 89, 53, 212, 790, 40, 108, 483, 91, 39, 47, 27, 96},
{690, 58, 1389, 899, 30, 42, 1389, 960, 445, 540, 147, 594, 216, 251, 1389, 366, 173, 88, 199},
}
},
{
"HOXC11_RUNX2_TCTTGT40NGATC_YII_NMRTAAAACCGCAN_1_3",
14,
{
{35, 41, 100, 12, 150, 150, 150, 150, 55, 102, 113, 55, 150, 72},
{32, 109, 5, 88, 14, 0, 1, 25, 150, 150, 56, 150, 27, 18},
{20, 9, 50, 6, 23, 13, 9, 13, 14, 28, 150, 47, 58, 37},
{63, 23, 40, 150, 82, 9, 7, 10, 54, 67, 46, 62, 67, 23},
}
},
{
"HOXC11_TBX20_TCTTGT40NGATC_YWIIII_NANGTGTTTACGAYN_1_3",
15,
{
{947, 2120, 460, 279, 203, 275, 111, 2, 1483, 2120, 12, 188, 2120, 119, 194},
{334, 434, 634, 581, 279, 42, 8, 0, 0, 0, 2120, 7, 5, 1009, 827},
{277, 700, 662, 2120, 77, 2120, 51, 4, 54, 26, 25, 2120, 87, 535, 807},
{561, 720, 364, 313, 2120, 406, 2120, 2120, 2120, 13, 830, 31, 20, 1111, 292},
}
},
{
"HOXC11_TBX20_TCTTGT40NGATC_YWIIII_NYNRTAAAANGTGTNRN_1_3",
17,
{
{231, 111, 196, 465, 100, 794, 794, 794, 794, 146, 183, 118, 139, 307, 128, 576, 273},
{174, 267, 507, 30, 46, 77, 22, 55, 166, 235, 231, 230, 15, 370, 90, 105, 183},
{374, 30, 19, 329, 27, 57, 12, 26, 78, 151, 794, 163, 794, 247, 201, 218, 88},
{16, 528, 73, 115, 794, 337, 125, 80, 162, 264, 183, 794, 92, 794, 375, 156, 250},
}
},
{
"HOXC11_TBX21_TTTACA40NGCT_YYI_NTTTAYKAGGTGTGAN_1_3",
16,
{
{602, 124, 102, 1568, 2629, 24, 33, 2629, 53, 1, 3, 9, 396, 91, 2629, 1466},
{180, 19, 4, 30, 8, 1839, 3, 1, 815, 99, 156, 0, 1798, 518, 34, 356},
{946, 149, 48, 53, 11, 53, 2439, 284, 2629, 2629, 2, 2629, 270, 2629, 411, 337},
{902, 2629, 2629, 2629, 23, 790, 190, 10, 812, 3, 2629, 2, 2629, 945, 50, 470},
}
},
{
"HOXC11_TEAD4_TCTTGT40NGATC_YJII_NYMRTAAAANNNRMATTCCN_1_3",
20,
{
{155, 63, 212, 328, 1, 639, 639, 639, 639, 136, 113, 202, 303, 99, 639, 28, 240, 86, 45, 341},
{162, 246, 427, 12, 12, 6, 10, 16, 54, 121, 104, 180, 41, 540, 2, 0, 10, 639, 639, 26},
{307, 3, 12, 311, 5, 6, 0, 2, 39, 39, 173, 66, 335, 39, 18, 11, 70, 57, 7, 37},
{16, 392, 30, 50, 639, 155, 30, 14, 217, 343, 249, 191, 26, 8, 6, 639, 639, 10, 140, 235},
}
},
{
"HOXD10_FOXO1_TAGCTG40NCTA_YIII_NRTAAAYANNNYMRTAAAN_1_3",
19,
{
{34, 68, 74, 133, 133, 133, 23, 133, 61, 42, 37, 26, 63, 87, 5, 133, 133, 133, 79},
{47, 18, 81, 80, 33, 16, 86, 14, 25, 17, 9, 44, 70, 2, 3, 10, 7, 12, 16},
{28, 65, 18, 7, 9, 35, 15, 29, 32, 60, 77, 12, 9, 47, 2, 5, 7, 6, 10},
{24, 14, 133, 33, 17, 23, 48, 24, 16, 15, 9, 90, 13, 11, 133, 74, 8, 11, 28},
}
},
{
"HOXD10_ONECUT1_TCTACT40NACA_YJII_NATCGATNNNNYAATAAAN_2_3",
19,
{
{11132, 51125, 927, 1000, 1659, 51342, 854, 1578, 25545, 18598, 11944, 1196, 47249, 48619, 793, 39722, 51167, 47672, 16720},
{9046, 142, 266, 43713, 150, 254, 683, 2318, 395, 306, 1005, 36541, 10659, 4104, 352, 2540, 630, 5210, 10568},
{2685, 250, 168, 543, 51088, 321, 200, 184, 490, 4587, 33871, 926, 3463, 6252, 126, 1907, 479, 1248, 11299},
{28634, 570, 51253, 22084, 227, 302, 51212, 47416, 25066, 28006, 4677, 14489, 2956, 2026, 51466, 26105, 3223, 6408, 12909},
}
},
{
"HOXD10_RUNX2_TAGCTG40NCTA_YII_NACCGCAATAAAN_1_3",
13,
{
{244, 470, 76, 150, 139, 10, 470, 470, 123, 470, 470, 470, 182},
{41, 77, 470, 470, 29, 470, 51, 22, 37, 41, 44, 251, 194},
{99, 80, 76, 127, 470, 1, 13, 33, 33, 33, 7, 46, 35},
{86, 10, 50, 88, 32, 89, 4, 36, 470, 271, 40, 86, 58},
}
},
{
"HOXD10_TBX21_TCTACT40NACA_YYI_NYMRTAAAAANAGGTGTNAN_2_3",
20,
{
{135, 100, 258, 393, 63, 555, 582, 552, 543, 470, 304, 566, 134, 22, 6, 9, 80, 22, 570, 309},
{116, 224, 312, 29, 97, 81, 65, 60, 154, 134, 70, 26, 57, 18, 57, 10, 107, 111, 15, 118},
{274, 84, 72, 196, 22, 54, 29, 65, 96, 156, 93, 66, 532, 586, 10, 589, 46, 266, 62, 58},
{68, 342, 81, 58, 590, 281, 81, 165, 149, 308, 127, 27, 72, 19, 586, 26, 559, 193, 24, 108},
}
},
{
"HOXD10_TBX4_TCTACT40NACA_YWII_NAGGTGTNRNNTTWAYKRN_1_3",
19,
{
{171, 503, 93, 4, 10, 28, 147, 30, 398, 93, 81, 97, 67, 114, 503, 83, 125, 310, 80},
{48, 31, 72, 14, 42, 16, 124, 123, 32, 130, 54, 30, 64, 45, 70, 167, 124, 53, 204},
{154, 104, 503, 503, 5, 503, 56, 160, 104, 120, 107, 125, 57, 35, 88, 84, 281, 192, 107},
{129, 44, 69, 17, 503, 10, 503, 190, 31, 159, 261, 503, 503, 389, 111, 335, 222, 115, 112},
}
},
{
"HOXD10_TEAD4_TAGCTG40NCTA_YJII_NYMRTAAANNNNNNCATTCCN_2_3",
21,
{
{271, 188, 592, 1007, 276, 1293, 1381, 1334, 769, 447, 313, 349, 209, 585, 648, 1386, 189, 583, 355, 332, 483},
{226, 477, 766, 76, 118, 144, 132, 235, 154, 290, 401, 360, 421, 60, 1251, 40, 63, 99, 1351, 1153, 144},
{779, 132, 106, 370, 140, 129, 103, 71, 120, 186, 349, 325, 371, 699, 122, 135, 55, 312, 245, 257, 236},
{138, 902, 139, 217, 1386, 523, 140, 615, 371, 490, 350, 380, 412, 70, 251, 84, 1406, 1258, 271, 561, 550},
}
},
{
"HOXD10_TFEC_TAGCTG40NCTA_YAGIIII_MRTAAANNNNNNNCACGTG_1_3",
19,
{
{17, 19, 0, 37, 37, 37, 8, 10, 8, 6, 8, 12, 5, 0, 37, 2, 5, 5, 11},
{20, 4, 8, 11, 14, 10, 8, 14, 9, 9, 10, 8, 5, 37, 2, 37, 7, 10, 1},
{5, 18, 9, 12, 3, 25, 6, 6, 9, 16, 11, 12, 14, 0, 1, 2, 37, 1, 37},
{7, 11, 37, 12, 14, 5, 15, 7, 11, 6, 7, 4, 13, 3, 7, 2, 0, 37, 3},
}
},
{
"HOXD11_HT-SELEX_TTCGAG40NGCG_KP_NRTCGTAAAANNTTAN_1_4",
16,
{
{768, 1335, 69, 100, 826, 0, 3952, 3952, 3952, 3952, 781, 657, 1064, 2875, 3952, 937},
{881, 744, 171, 3952, 6, 0, 63, 0, 180, 1264, 1320, 306, 242, 317, 69, 1141},
{1682, 2617, 11, 0, 3952, 14, 104, 17, 33, 1101, 924, 1265, 440, 525, 205, 386},
{621, 37, 3952, 195, 9, 3952, 1877, 261, 102, 1903, 927, 1725, 3952, 3952, 1099, 1489},
}
},
{
"HOXD12_ELK3_CAP-SELEX_TTGGGT40NGGC_AAB_NTTTAYNNCCGGAARNN_1_2",
17,
{
{255, 97, 126, 456, 1068, 52, 113, 748, 8, 83, 27, 9, 1068, 1068, 228, 117, 295},
{169, 67, 34, 47, 30, 470, 120, 3, 1068, 1068, 17, 8, 0, 20, 163, 238, 170},
{280, 201, 25, 156, 9, 74, 433, 300, 122, 94, 1068, 1068, 1, 0, 840, 134, 280},
{363, 1068, 1068, 1068, 15, 597, 401, 16, 0, 0, 17, 13, 27, 342, 26, 578, 323},
}
},
{
"HOXD12_EOMES_CAP-SELEX_TGAGTC40NAAC_AAB_AGGYGYGANNNNNNNNNNNNNNNTCRTWAA_2_3",
30,
{
{2679, 850, 41, 9, 5, 940, 60, 2753, 1035, 922, 1139, 786, 1659, 693, 1474, 204, 437, 732, 1965, 26, 2393, 247, 157, 26, 463, 1024, 71, 1942, 2699, 2422},
{650, 781, 192, 1800, 19, 1099, 770, 4, 897, 409, 704, 403, 307, 1047, 460, 658, 206, 1585, 50, 2648, 22, 2297, 2289, 750, 2676, 206, 0, 608, 88, 234},
{543, 2582, 2728, 0, 2770, 220, 2637, 574, 246, 1102, 615, 477, 196, 430, 240, 684, 149, 228, 505, 14, 306, 178, 286, 7, 442, 1389, 53, 73, 232, 341},
{342, 870, 211, 964, 0, 1630, 289, 26, 589, 335, 309, 1101, 605, 598, 594, 1222, 1975, 223, 247, 80, 47, 45, 35, 2306, 76, 353, 2765, 713, 248, 588},
}
},
{
"HOXD12_EOMES_CAP-SELEX_TGAGTC40NAAC_AAB_NNNACGANNNNNNTCGTNNN_1_3u",
20,
{
{79, 37, 178, 414, 12, 22, 414, 21, 0, 194, 222, 0, 139, 34, 34, 122, 0, 246, 306, 290},
{36, 23, 1, 0, 414, 18, 0, 48, 135, 39, 27, 331, 200, 2, 414, 14, 0, 25, 2, 45},
{61, 22, 32, 2, 17, 414, 12, 221, 273, 34, 23, 100, 84, 37, 0, 414, 4, 0, 24, 21},
{238, 331, 203, 18, 165, 9, 29, 123, 10, 147, 143, 0, 0, 414, 21, 3, 414, 156, 82, 58},
}
},
{
"HOXD12_FIGLA_CAP-SELEX_TCGAAC40NGAT_AAB_SYMRTAAANNNNCASSTGN_1_2",
19,
{
{136, 46, 213, 210, 0, 438, 438, 438, 209, 137, 108, 119, 7, 438, 3, 16, 0, 1, 58},
{97, 184, 224, 44, 0, 57, 22, 91, 49, 106, 93, 134, 438, 0, 183, 238, 17, 0, 53},
{341, 19, 79, 228, 0, 21, 9, 40, 73, 109, 127, 86, 25, 30, 255, 199, 0, 438, 193},
{38, 254, 97, 35, 438, 294, 51, 91, 107, 86, 110, 99, 4, 3, 0, 16, 438, 0, 134},
}
},
{
"HOXD12_HOXA3_CAP-SELEX_TCTGTG40NAGA_AAB_NTAATKRSNMRTAAAN_1_3",
16,
{
{201, 219, 1439, 1439, 166, 57, 455, 408, 18, 887, 1105, 17, 1439, 1439, 1439, 567},
{622, 65, 67, 70, 150, 183, 44, 630, 388, 552, 41, 0, 132, 12, 188, 412},
{200, 39, 199, 56, 493, 609, 985, 809, 20, 252, 334, 21, 0, 1, 48, 246},
{416, 1439, 486, 116, 1439, 830, 29, 77, 1013, 151, 127, 1439, 347, 173, 173, 215},
}
},
{
"HOXD12_HOXA3_CAP-SELEX_TCTGTG40NAGA_AAB_NTAATNRSNYMRTAAAN_1_3",
17,
{
{414, 372, 2106, 2106, 229, 409, 1070, 346, 514, 154, 728, 1212, 24, 2106, 2106, 2106, 723},
{687, 259, 180, 59, 488, 611, 251, 1282, 540, 441, 1379, 100, 0, 0, 6, 180, 617},
{315, 213, 212, 57, 513, 512, 1036, 824, 1040, 69, 295, 894, 66, 0, 0, 0, 336},
{690, 2106, 415, 314, 2106, 574, 289, 266, 13, 1665, 413, 81, 2106, 327, 231, 284, 431},
}
},
{
"HOXD12_TBX21_CAP-SELEX_TCCTAT40NAGA_AAB_NGGTGTNNNNNNNNNNNNNCACNTNNTWAN_1_2",
30,
{
{1000, 830, 19, 16, 56, 668, 187, 607, 416, 325, 225, 387, 135, 132, 197, 290, 532, 684, 1013, 40, 1787, 101, 383, 112, 616, 807, 158, 1301, 1787, 841},
{50, 414, 529, 804, 4, 680, 406, 43, 75, 329, 712, 353, 391, 646, 306, 297, 263, 651, 231, 1787, 15, 1787, 658, 289, 852, 117, 63, 296, 34, 303},
{579, 1787, 1787, 9, 1787, 303, 668, 513, 715, 611, 415, 651, 698, 226, 796, 313, 106, 295, 422, 18, 409, 813, 512, 69, 154, 700, 23, 125, 67, 211},
{158, 603, 154, 1787, 0, 1787, 525, 624, 582, 522, 436, 397, 564, 783, 488, 887, 886, 157, 121, 269, 57, 24, 234, 1787, 164, 162, 1787, 487, 303, 432},
}
},
{
"HOXD12_TEAD3_TCGGAC40NCCA_YZI_NYMRTAAATTCC_1_3",
12,
{
{199, 143, 323, 413, 96, 827, 827, 827, 182, 536, 156, 129},
{222, 338, 504, 136, 209, 32, 419, 41, 88, 118, 827, 827},
{317, 100, 81, 414, 68, 119, 26, 5, 55, 262, 165, 139},
{89, 489, 170, 146, 827, 122, 12, 20, 827, 827, 91, 228},
}
},
{
"HOXD12_TGIF2LX_TCACTG40NACC_YVII_NYMRTAAATGTCAN_1_3",
14,
{
{140, 75, 189, 252, 55, 500, 500, 500, 122, 39, 197, 23, 500, 137},
{94, 177, 312, 47, 60, 90, 66, 315, 224, 15, 40, 500, 42, 146},
{226, 38, 99, 248, 21, 62, 55, 93, 24, 500, 38, 38, 79, 117},
{41, 323, 102, 61, 500, 194, 88, 68, 500, 35, 500, 43, 53, 101},
}
},
{
"HOXD13_TEAD4_TACAGC40NCTT_YJII_NCCAATAAANNNCATTCCN_2_3",
19,
{
{42, 50, 112, 230, 232, 29, 236, 238, 232, 144, 22, 160, 39, 234, 10, 61, 32, 15, 136},
{35, 211, 204, 64, 10, 23, 15, 63, 95, 42, 56, 16, 238, 24, 10, 16, 240, 235, 41},
{30, 85, 91, 6, 13, 8, 15, 26, 16, 11, 46, 50, 26, 21, 6, 22, 10, 5, 39},
{133, 37, 97, 25, 25, 240, 62, 16, 80, 43, 116, 13, 11, 4, 238, 228, 18, 32, 23},
}
},
{
"HOXD3_CREM_TGTAAG40NACT_YLIII_NKACGTCATTAN_1_3",
12,
{
{192, 179, 1145, 127, 161, 38, 548, 1145, 28, 152, 1145, 339},
{252, 310, 106, 1145, 210, 53, 1145, 4, 109, 366, 102, 279},
{153, 456, 314, 266, 1145, 32, 32, 87, 43, 102, 136, 359},
{547, 689, 103, 276, 13, 1145, 30, 16, 1145, 1145, 205, 168},
}
},
{
"HOXD3_SOX11_TAAAGT40NTTCG_YUIII_NYAATTAACAAWGN_1_3",
14,
{
{139, 36, 365, 365, 60, 119, 365, 365, 7, 365, 365, 147, 227, 96},
{64, 199, 274, 98, 36, 80, 30, 9, 365, 22, 40, 40, 84, 93},
{105, 28, 104, 63, 50, 185, 87, 39, 31, 35, 29, 17, 365, 126},
{57, 166, 90, 41, 365, 365, 21, 32, 42, 47, 115, 217, 128, 49},
}
},
{
"HOXD4_GABPA_TTCTGG40NTGC_YYIIII_NCCGGAYAATTAN_1_3",
13,
{
{74, 29, 37, 10, 10, 116, 30, 116, 116, 6, 20, 116, 40},
{13, 116, 116, 11, 12, 34, 9, 46, 12, 2, 39, 3, 13},
{16, 34, 19, 116, 116, 20, 0, 38, 2, 1, 10, 8, 44},
{14, 9, 15, 12, 5, 47, 107, 11, 21, 116, 116, 17, 20},
}
},
{
"HOXD4_TBX4_TTCTGG40NTGC_YWII_NAGGTGWKTMATTAN_1_3",
15,
{
{236, 728, 147, 9, 10, 10, 203, 28, 202, 128, 728, 4, 18, 728, 263},
{61, 23, 178, 20, 67, 11, 24, 72, 216, 600, 10, 6, 56, 11, 89},
{255, 124, 728, 728, 1, 728, 51, 210, 69, 22, 17, 16, 56, 54, 248},
{176, 56, 52, 22, 728, 5, 525, 518, 728, 7, 0, 728, 728, 112, 128},
}
},
{
"HOXD9_TBX21_TAGGCT40NACC_YYI_NAGGTGTNAWTTTAYKN_1_3",
17,
{
{236, 793, 69, 0, 0, 1, 49, 15, 793, 483, 198, 208, 428, 793, 62, 111, 196},
{102, 12, 32, 2, 18, 0, 107, 111, 7, 156, 101, 35, 155, 19, 272, 82, 66},
{233, 102, 793, 793, 0, 793, 44, 594, 66, 78, 173, 79, 207, 240, 113, 500, 342},
{222, 32, 41, 4, 793, 1, 793, 74, 7, 310, 793, 793, 793, 79, 521, 293, 190},
}
},
{
"HSF1_HT-SELEX_TCTAAA40NCGC_KN_NGAANNTTCNNGAAN_1_3",
15,
{
{1729, 38, 5686, 5686, 655, 1477, 1106, 680, 12, 109, 2857, 14, 5686, 5686, 1026},
{1543, 59, 336, 316, 2150, 827, 303, 89, 5686, 975, 1305, 81, 880, 950, 1709},
{2264, 5686, 69, 202, 1056, 2961, 402, 998, 50, 1687, 1442, 5686, 120, 871, 1722},
{151, 43, 411, 873, 1826, 421, 5686, 5686, 0, 2915, 83, 58, 913, 1736, 1229},
}
},
{
"HSF5_FOXA1_TTCGCT40NCTT_YWII_NCGTTCTAWRYAAACAN_2_3",
17,
{
{719, 91, 422, 21, 13, 4, 8, 1245, 834, 379, 3, 1243, 1261, 1284, 0, 1282, 548},
{88, 1169, 27, 78, 4, 1286, 5, 6, 13, 6, 337, 143, 63, 4, 1056, 1, 196},
{370, 116, 1068, 6, 10, 2, 5, 97, 22, 903, 1, 4, 1, 7, 1, 11, 189},
{109, 123, 5, 1257, 1281, 5, 1286, 2, 441, 30, 949, 11, 7, 6, 509, 8, 354},
}
},
{
"HSF5_HT-SELEX_TATGCT40NACT_KT_NRCGTTCTAGAAYGYN_2_4",
16,
{
{970, 1478, 114, 195, 62, 37, 80, 7, 2101, 80, 2249, 2220, 0, 120, 102, 388},
{482, 93, 2073, 35, 67, 61, 2245, 159, 169, 69, 80, 67, 1259, 178, 651, 372},
{321, 697, 93, 2155, 54, 60, 87, 185, 204, 2239, 53, 125, 4, 2071, 188, 439},
{489, 111, 180, 0, 2237, 2244, 68, 2137, 9, 95, 47, 46, 999, 112, 1495, 1063},
}
},
{
"HSF5_HT-SELEX_TATGCT40NACT_KT_YNGAANNNNNNNNNNNNNAACRTTCNR_1_4",
27,
{
{511, 1231, 16, 4309, 4309, 3, 667, 478, 928, 1256, 1047, 781, 1009, 1099, 1070, 899, 906, 347, 4309, 4309, 117, 1309, 166, 18, 34, 36, 2867},
{1562, 1777, 57, 60, 53, 2864, 487, 1670, 965, 955, 1277, 1197, 1062, 1141, 1533, 1604, 1346, 1981, 948, 294, 4309, 30, 251, 0, 4309, 1500, 536},
{549, 1288, 4309, 419, 238, 85, 2636, 420, 886, 1488, 1117, 1464, 1290, 1107, 829, 1163, 1099, 827, 884, 570, 269, 3000, 18, 9, 26, 1442, 1442},
{2747, 13, 23, 24, 187, 1357, 519, 1742, 1530, 610, 867, 867, 948, 963, 877, 643, 958, 1155, 1139, 249, 157, 0, 4309, 4309, 2, 1330, 485},
}
},
{
"HSFY1_HT-SELEX_TACGGT40NTAC_KS_NCRTTCGAAWCRTTCGAWN_2_3",
19,
{
{9021, 2771, 10004, 205, 28, 4, 6, 26703, 24878, 20007, 1583, 8047, 327, 10, 1, 3, 25641, 15048, 7709},
{5089, 23000, 340, 538, 6, 26783, 1932, 0, 185, 3017, 24893, 120, 902, 9, 26781, 6047, 747, 6230, 5226},
{9613, 4257, 16667, 13, 0, 6, 25037, 59, 0, 2317, 3189, 18668, 0, 2, 6, 22591, 753, 755, 4993},
{3060, 1882, 37, 26354, 26759, 6, 2619, 194, 5071, 5048, 935, 57, 26074, 26775, 6, 5871, 2485, 9657, 8854},
}
},
{
"HSFY2_HT-SELEX_TCAGAG20NAGA_Y_WTTCGAAYG_1_3",
9,
{
{1877, 2499, 185, 1236, 0, 5948, 5948, 10, 751},
{906, 105, 158, 5948, 0, 7, 35, 4409, 989},
{792, 593, 87, 794, 5948, 7, 184, 95, 5948},
{4071, 5948, 5948, 13, 27, 57, 192, 1539, 774},
}
},
{
"Hic1_HT-SELEX_TCATCA20NCTA_Z_RTGCCANCYNRTGCCMNC_2_4",
18,
{
{1126, 1, 134, 0, 6, 2332, 952, 53, 194, 185, 1609, 0, 137, 0, 2, 2022, 1251, 89},
{155, 12, 7, 2889, 2835, 290, 767, 2770, 1851, 965, 35, 12, 12, 2887, 2845, 524, 602, 2612},
{1647, 14, 3160, 29, 1, 9, 1140, 100, 247, 591, 1210, 5, 3180, 49, 40, 9, 694, 80},
{140, 3293, 2, 1, 1, 109, 107, 116, 878, 1364, 55, 3342, 1, 6, 1, 70, 336, 219},
}
},
{
"Hoxc10_HT-SELEX_TATAGA20NGAG_Z_GYAATWAAAN_1_4",
10,
{
{851, 66, 3470, 3470, 110, 2602, 3470, 3470, 3470, 1644},
{593, 1668, 1190, 106, 0, 11, 0, 47, 335, 714},
{3470, 19, 360, 93, 27, 45, 0, 57, 294, 362},
{333, 1802, 248, 25, 3470, 868, 40, 116, 454, 749},
}
},
{
"ID4_HT-SELEX_CTACA14N_U_NRCACCTGNN_1_4",
10,
{
{311, 816, 0, 1500, 0, 25, 73, 51, 61, 324},
{284, 93, 1500, 0, 1500, 1500, 0, 36, 506, 605},
{376, 684, 0, 5, 125, 56, 0, 1500, 314, 236},
{529, 44, 0, 0, 0, 6, 1500, 0, 618, 334},
}
},
{
"IRF2_HT-SELEX_TTGCCC40NCTC_AAF_NAANCGAAASYR_1_3",
12,
{
{7533, 16106, 16106, 5264, 4194, 2362, 16106, 16106, 16106, 3830, 3288, 7288},
{1618, 893, 437, 3547, 16106, 94, 269, 8, 165, 7442, 7300, 1574},
{4450, 2728, 776, 3261, 2214, 16106, 375, 180, 129, 8664, 1873, 8819},
{2505, 5229, 3007, 4034, 9286, 144, 240, 1216, 145, 631, 8807, 1590},
}
},
{
"IRF3_HT-SELEX_TAAGTC40NCGT_KV_NSGAAANSGAAASSGAAASN_2_4",
20,
{
{18171, 4160, 7986, 41075, 41212, 41451, 8335, 4502, 4858, 41028, 40291, 41456, 2024, 2776, 2091, 40003, 41333, 41447, 4703, 11552},
{10241, 10453, 824, 284, 78, 449, 23534, 13883, 41, 138, 14, 32, 32753, 30418, 33, 1349, 213, 470, 32671, 8197},
{4483, 29636, 39062, 3585, 1996, 61, 7825, 22409, 40730, 1875, 155, 19, 8147, 6805, 41341, 1882, 169, 173, 6775, 6269},
{8963, 3120, 1061, 1910, 990, 1629, 2164, 11546, 91, 320, 2603, 2785, 2654, 8076, 15, 130, 2357, 1259, 2957, 15840},
}
},
{
"IRF3_HT-SELEX_TACTGA40NACC_KS_NCNGTTTCSNSGAAACSGAAASN_2_3",
23,
{
{3607, 935, 8683, 205, 120, 702, 152, 4, 2442, 5586, 1379, 902, 20385, 20053, 20638, 209, 1032, 1206, 17586, 19117, 20345, 2498, 3935},
{1013, 18797, 3896, 1299, 5, 107, 392, 20814, 9842, 6036, 10551, 1, 3, 1, 1, 20349, 16238, 6, 6660, 1803, 5281, 14301, 6593},
{6612, 769, 5934, 20249, 15, 0, 78, 3, 10741, 5915, 9468, 20225, 3160, 12, 7, 2056, 3706, 20690, 2762, 430, 655, 5778, 2969},
{9615, 2343, 2333, 795, 20843, 20563, 20735, 453, 511, 3310, 2546, 1, 69, 1785, 1248, 72, 3541, 79, 996, 3345, 2045, 2462, 7349},
}
},
{
"IRF4_HT-SELEX_TCAAGG20NCG_AD_NCGAAACCGAAACYN_1_3",
15,
{
{10448, 364, 350, 45331, 45331, 45331, 187, 27, 57, 45331, 45331, 45331, 829, 1377, 25202},
{18876, 45331, 66, 124, 8, 6, 45331, 45331, 6, 46, 11, 15, 45331, 17589, 4640},
{2105, 87, 45331, 91, 25, 4, 593, 4, 45331, 7, 23, 4, 4251, 253, 5644},
{13901, 5937, 31, 112, 444, 8, 497, 3801, 3, 5, 1002, 13, 80, 27742, 9846},
}
},
{
"IRF5_HT-SELEX_TAACAA20NCG_AD_NACCGAAACYN_1_3",
11,
{
{819, 1844, 388, 59, 9, 1844, 1844, 1844, 38, 106, 982},
{439, 177, 1844, 1844, 11, 0, 0, 28, 1844, 973, 398},
{147, 158, 181, 1, 1844, 4, 7, 0, 93, 45, 266},
{440, 115, 351, 34, 0, 0, 219, 0, 13, 871, 198},
}
},
{
"IRF6_HT-SELEX_TAGTTA40NGTG_KS_RGTWTCGNNNNNNYGAWACY_2_3",
20,
{
{13039, 56, 12, 11010, 10, 8, 422, 7219, 5045, 6375, 7659, 7246, 4628, 868, 115, 22443, 11084, 22501, 51, 658},
{1487, 1357, 6, 180, 79, 22385, 90, 3494, 4608, 3992, 5183, 3213, 6216, 13411, 39, 77, 15, 26, 21565, 6954},
{7481, 21417, 11, 2, 34, 39, 20997, 8250, 3116, 5803, 4404, 4839, 6711, 64, 22431, 85, 281, 29, 1305, 1322},
{844, 68, 22503, 11458, 22442, 155, 1237, 3548, 9743, 6341, 5267, 7213, 4957, 8327, 19, 29, 11368, 15, 70, 13927},
}
},
{
"IRF7_HT-SELEX_TATCGC20NGCG_AC_RAANCGAAAWTCGNTTY_1_3",
17,
{
{5101, 8486, 8486, 2837, 1149, 428, 8486, 8486, 8486, 5166, 17, 90, 678, 2643, 1306, 1269, 1224},
{1260, 119, 983, 2007, 8486, 3, 1, 4, 2, 839, 162, 8486, 710, 1785, 507, 816, 3423},
{3384, 721, 444, 1444, 808, 8486, 23, 3, 3, 14, 55, 9, 8486, 1850, 758, 161, 1139},
{852, 1129, 1416, 2198, 411, 12, 1, 77, 44, 3320, 8486, 263, 612, 2208, 8486, 8486, 5063},
}
},
{
"IRF8_FLI1_TACGGT40NTAC_YYIII_NYGAAACCGGAAGYN_1_3",
15,
{
{147, 60, 61, 584, 584, 584, 83, 90, 7, 188, 584, 584, 636, 88, 168},
{151, 407, 93, 124, 96, 19, 584, 584, 3, 19, 12, 47, 404, 259, 107},
{179, 110, 584, 217, 101, 30, 186, 12, 584, 584, 14, 8, 584, 144, 226},
{106, 177, 54, 93, 274, 38, 18, 16, 1, 20, 28, 243, 47, 325, 82},
}
},
{
"IRF8_FOXD3_TCGTAA40NCGG_YWIIII_NYGAAASNNNNNTGTTTRYN_1_3",
20,
{
{35, 10, 8, 144, 144, 144, 22, 36, 63, 38, 66, 70, 43, 86, 19, 29, 32, 90, 5, 31},
{30, 92, 7, 25, 4, 3, 89, 43, 14, 41, 22, 18, 29, 18, 11, 10, 11, 10, 74, 26},
{46, 9, 144, 6, 0, 9, 56, 18, 41, 30, 19, 27, 14, 144, 12, 39, 34, 54, 20, 40},
{34, 52, 5, 23, 22, 16, 7, 47, 26, 35, 37, 28, 144, 15, 144, 144, 144, 20, 70, 47},
}
},
{
"IRF8_HT-SELEX_TGGCGG20NGCT_Z_NCGAAACCGAAACY_1_3",
14,
{
{3515, 1243, 337, 9288, 9288, 9288, 556, 155, 147, 9288, 9288, 9288, 354, 945},
{2220, 9288, 27, 54, 4, 5, 9288, 9288, 4, 58, 2, 6, 9288, 3786},
{1114, 411, 9288, 32, 11, 1, 1442, 7, 9288, 12, 32, 11, 1756, 95},
{2438, 2536, 19, 20, 269, 32, 436, 3639, 0, 2, 599, 109, 153, 5501},
}
},
{
"IRF8_TBX21_TCGTAA40NCGG_YYI_NAGGTGTTASTTTCRN_2_3",
16,
{
{2597, 6361, 1942, 193, 79, 295, 792, 326, 7036, 504, 703, 648, 230, 166, 2337, 1576},
{911, 611, 1319, 463, 700, 95, 1051, 1975, 57, 3535, 132, 301, 259, 7154, 363, 1908},
{1892, 1605, 5941, 7044, 51, 7237, 470, 2094, 718, 3542, 327, 122, 316, 147, 4670, 1678},
{1885, 1291, 1938, 621, 7093, 287, 6848, 6264, 149, 468, 7020, 7074, 7139, 645, 714, 2123},
}
},
{
"IRF8_TEAD4_TACGGT40NTAC_YJII_CGAAACNNNNNNNNCATTCC_1_3",
20,
{
{10, 8, 132, 132, 132, 11, 29, 47, 48, 45, 44, 25, 30, 65, 70, 132, 27, 99, 30, 31},
{132, 7, 1, 7, 2, 132, 49, 18, 32, 30, 33, 49, 59, 16, 132, 25, 41, 34, 132, 132},
{4, 132, 8, 1, 4, 29, 4, 34, 16, 29, 21, 32, 18, 45, 42, 38, 15, 44, 34, 36},
{29, 2, 4, 31, 8, 7, 50, 33, 35, 29, 34, 25, 25, 5, 26, 26, 132, 132, 29, 33},
}
},
{
"IRX1_HT-SELEX_TGACAA40NACT_KO_NACAYGNNNNNNCRTGTN_1_4b0",
18,
{
{55, 204, 28, 204, 51, 96, 60, 54, 71, 58, 57, 65, 65, 127, 24, 30, 54, 69},
{22, 42, 204, 23, 78, 78, 44, 40, 32, 51, 50, 33, 204, 24, 88, 21, 58, 44},
{46, 60, 31, 79, 24, 204, 36, 53, 32, 28, 38, 58, 78, 76, 19, 204, 38, 24},
{81, 52, 37, 30, 125, 64, 64, 57, 68, 66, 60, 47, 97, 49, 204, 23, 204, 66},
}
},
{
"IRX1_Methyl-HT-SELEX_TCAGGT40NAGG_KO_NACGYGNNNNNNCRCGTN_1_4b0",
18,
{
{35, 133, 23, 73, 33, 106, 20, 44, 36, 34, 34, 54, 68, 51, 21, 23, 38, 41},
{18, 30, 133, 12, 86, 76, 46, 29, 24, 32, 34, 23, 133, 13, 133, 25, 67, 31},
{37, 60, 29, 133, 8, 133, 24, 30, 37, 26, 34, 32, 75, 83, 21, 133, 35, 18},
{43, 35, 29, 27, 48, 62, 43, 30, 35, 41, 32, 25, 114, 31, 83, 17, 133, 43},
}
},
{
"IRX1_TBX20_TATATG40NCTA_YWIIII_NGTGTNAACATN_1_3",
12,
{
{463, 467, 62, 127, 460, 396, 1815, 1815, 148, 1815, 1072, 312},
{473, 297, 384, 38, 316, 247, 71, 106, 1815, 254, 947, 264},
{574, 1815, 43, 1815, 150, 458, 224, 182, 160, 675, 448, 991},
{305, 610, 1815, 76, 1815, 714, 300, 159, 216, 423, 1815, 248},
}
},
{
"IRX2_HT-SELEX_TGCATC30NTAC_AI_NWACAYRACAWN_1_4",
12,
{
{3039, 7636, 15883, 652, 15883, 1435, 4765, 15883, 1503, 15883, 6986, 2507},
{3010, 697, 368, 15883, 309, 5994, 392, 600, 15883, 860, 4241, 3436},
{4859, 3158, 888, 365, 769, 462, 11118, 1067, 687, 1633, 1051, 7695},
{4975, 8247, 375, 472, 296, 9889, 2113, 1390, 1926, 2011, 8897, 2245},
}
},
{
"IRX5_HT-SELEX_TACGGG40NCTT_KW_NCRTGTNNNACAYGN_1_4",
15,
{
{645, 318, 1152, 131, 94, 227, 793, 456, 603, 1878, 41, 1878, 339, 720, 430},
{343, 1878, 104, 304, 52, 246, 381, 466, 118, 129, 1878, 63, 688, 559, 467},
{422, 563, 725, 45, 1878, 163, 84, 466, 292, 306, 43, 314, 56, 1878, 322},
{468, 705, 377, 1878, 18, 1878, 621, 490, 865, 206, 73, 111, 1190, 278, 659},
}
},
{
"IRX5_Methyl-HT-SELEX_TACTCT40NAAC_KW_NCGCGWNNNWCGCGN_1_4",
15,
{
{136, 22, 142, 18, 15, 95, 94, 64, 91, 200, 6, 163, 55, 65, 30},
{23, 239, 19, 239, 49, 65, 43, 65, 45, 32, 239, 4, 239, 24, 45},
{31, 42, 239, 3, 239, 20, 29, 56, 20, 37, 11, 239, 9, 239, 10},
{49, 69, 25, 181, 39, 144, 73, 53, 82, 39, 105, 39, 145, 29, 155},
}
},
{
"IRX5_TBX20_TTGGCG40NGGGA_YWIIII_TACAAGGTGTNR_1_3",
12,
{
{205, 278, 54, 278, 278, 41, 54, 5, 21, 50, 30, 242},
{36, 17, 278, 17, 44, 106, 31, 14, 2, 88, 72, 30},
{222, 50, 48, 49, 34, 278, 278, 6, 278, 15, 60, 37},
{278, 48, 49, 87, 111, 67, 65, 278, 7, 278, 117, 47},
}
},
{
"ISL1_HT-SELEX_TGCACG40NTTG_KR_SCACTTAN_1_4",
8,
{
{678, 0, 6361, 3232, 1, 808, 6361, 2619},
{2352, 6361, 0, 6361, 0, 753, 0, 1181},
{4009, 0, 0, 0, 92, 0, 0, 1903},
{833, 548, 0, 305, 6361, 6361, 759, 657},
}
},
{
"Irx3_HT-SELEX_TACTGC20NCG_Z_NWACATGAMAWN_1_4",
12,
{
{15, 330, 855, 0, 855, 50, 152, 855, 348, 855, 588, 563},
{462, 7, 0, 855, 0, 205, 9, 22, 507, 37, 100, 35},
{23, 133, 3, 0, 0, 8, 855, 40, 19, 10, 19, 19},
{356, 524, 1, 5, 0, 855, 29, 105, 69, 53, 267, 237},
}
},
{
"JDP2_EVX1_TGCTTT40NAGA_YPIIII_TGACTCNNNNNNNNNNNTAATTA_1_3",
23,
{
{0, 0, 4, 0, 1, 0, 3, 0, 2, 1, 1, 1, 1, 1, 1, 0, 0, 0, 4, 4, 0, 0, 4},
{0, 0, 0, 4, 0, 4, 0, 2, 1, 0, 0, 0, 0, 1, 1, 0, 2, 1, 2, 1, 1, 0, 0},
{0, 4, 0, 1, 2, 0, 0, 0, 0, 0, 1, 1, 0, 1, 2, 2, 1, 0, 2, 0, 0, 2, 0},
{4, 0, 0, 1, 4, 0, 0, 1, 0, 2, 0, 1, 1, 0, 0, 0, 1, 4, 1, 0, 4, 4, 0},
}
},
{
"JUND_HT-SELEX_TACCCA40NTGT_KS_NRTGACGCATN_1_4",
11,
{
{133, 490, 14, 49, 883, 16, 115, 11, 883, 174, 153},
{266, 30, 39, 114, 34, 883, 0, 883, 26, 471, 319},
{354, 393, 56, 883, 12, 62, 883, 20, 270, 93, 288},
{130, 61, 883, 62, 50, 133, 0, 150, 25, 883, 123},
}
},
{
"KLF10_HT-SELEX_TATGTA40NTGT_KR_RMCACRCCCMYNMCACRCCCMC_2_4",
22,
{
{4746, 6633, 633, 18751, 238, 13506, 1, 0, 0, 7545, 934, 2787, 7207, 890, 18980, 162, 11219, 12, 26, 10, 8399, 1021},
{2435, 12654, 19619, 1663, 19907, 11, 19995, 19994, 19244, 11403, 13118, 3192, 11150, 19414, 1558, 19883, 62, 19989, 20000, 18872, 10512, 18256},
{14086, 1299, 98, 1723, 3, 6234, 2, 0, 0, 587, 770, 11670, 1323, 173, 1232, 0, 8480, 9, 6, 10, 235, 398},
{1251, 1373, 485, 6, 157, 543, 0, 0, 2198, 2686, 6274, 2346, 3556, 519, 27, 266, 541, 1, 7, 3323, 3221, 3399},
}
},
{
"KLF10_Methyl-HT-SELEX_TCTAAC40NACC_KR_RMCACRCCCMYNMCACRCCCMC_2_4",
22,
{
{3958, 6500, 73, 18096, 0, 8212, 0, 7, 10, 6261, 508, 1688, 7235, 0, 18533, 0, 6078, 0, 21, 60, 6433, 1240},
{1527, 11837, 18727, 0, 18945, 0, 18926, 18930, 17758, 11299, 13209, 2054, 10552, 18944, 0, 18870, 31, 18922, 18913, 16668, 10995, 16596},
{14007, 436, 492, 882, 0, 10610, 0, 0, 0, 438, 274, 13947, 174, 0, 0, 0, 12708, 0, 26, 41, 257, 520},
{724, 1189, 0, 0, 0, 36, 0, 0, 3203, 2628, 5305, 1236, 2479, 0, 0, 0, 8, 0, 0, 5116, 3547, 3506},
}
},
{
"KLF12_Methyl-HT-SELEX_TAACTG40NGTA_KX_NGCCGACGCCCW_1_2",
12,
{
{174, 72, 34, 0, 83, 366, 0, 24, 0, 0, 0, 223},
{20, 5, 366, 366, 75, 25, 366, 5, 366, 366, 366, 66},
{141, 366, 107, 2, 366, 0, 0, 366, 0, 0, 1, 64},
{30, 10, 40, 0, 14, 2, 0, 3, 1, 2, 31, 143},
}
},
{
"KLF12_Methyl-HT-SELEX_TAACTG40NGTA_KX_NRCCACGCCCW_1_3",
11,
{
{2190, 5017, 367, 35, 15621, 0, 2941, 8, 27, 13, 9586},
{2687, 125, 15621, 15621, 1363, 15621, 45, 15621, 15621, 15621, 3388},
{5651, 10605, 35, 99, 214, 0, 15621, 0, 0, 7, 2487},
{5093, 74, 111, 27, 44, 5, 3, 7, 0, 1099, 6036},
}
},
{
"KLF13_FLI1_TGATGA40NCATT_YYIII_NCGGAARYGCCACGCCCN_2_3",
18,
{
{78, 64, 2, 3, 427, 397, 246, 28, 83, 109, 19, 398, 11, 235, 7, 20, 5, 166},
{256, 409, 4, 6, 1, 50, 31, 135, 20, 381, 423, 134, 426, 26, 423, 425, 394, 172},
{78, 5, 427, 427, 1, 14, 169, 17, 399, 42, 21, 20, 3, 328, 21, 10, 9, 13},
{15, 6, 2, 1, 8, 136, 10, 285, 31, 38, 23, 10, 33, 172, 101, 13, 132, 77},
}
},
{
"KLF13_FLI1_TGATGA40NCATT_YYIII_NRNCACGCCCCTTCCGNYN_2_3",
19,
{
{103, 120, 75, 60, 313, 27, 180, 17, 26, 75, 16, 29, 11, 2, 3, 15, 13, 64, 82},
{87, 72, 186, 332, 156, 341, 46, 342, 332, 332, 310, 10, 14, 343, 343, 28, 90, 136, 119},
{90, 189, 40, 36, 49, 15, 287, 17, 18, 43, 17, 7, 2, 2, 4, 326, 205, 10, 58},
{64, 84, 43, 56, 23, 35, 76, 14, 28, 108, 98, 336, 344, 6, 0, 74, 36, 196, 84},
}
},
{
"KLF13_HT-SELEX_TATATA40NGCT_KV_NRCCACGCCCMYN_1_2",
13,
{
{6497, 12717, 6069, 836, 25998, 0, 9583, 0, 17, 19, 11767, 3087, 5558},
{7958, 1533, 25998, 25998, 6947, 25998, 26, 25998, 25998, 25998, 14232, 19636, 9800},
{6301, 13282, 1990, 67, 475, 0, 25998, 0, 10, 23, 127, 1347, 4029},
{5243, 1109, 2109, 350, 118, 41, 845, 15, 0, 3485, 2976, 6363, 6612},
}
},
{
"KLF13_HT-SELEX_TGGACA20NGA_AE_NNGNNACGCCCMYTTTNN_2_4",
18,
{
{1508, 733, 1891, 496, 75, 2384, 0, 24, 0, 4, 1, 509, 3, 156, 247, 735, 404, 285},
{248, 46, 0, 923, 924, 0, 1353, 2, 1596, 1469, 1760, 1766, 638, 350, 235, 554, 176, 221},
{915, 796, 4630, 58, 2, 11, 7, 3028, 0, 0, 0, 0, 3, 54, 270, 841, 483, 1226},
{590, 1766, 59, 102, 61, 0, 3, 9, 7, 0, 16, 10, 1403, 2040, 2968, 2247, 1672, 560},
}
},
{
"KLF17_HT-SELEX_40NTAATTAATTTA_KAM_NMCCACGCWCCCMYY_2_3b0",
15,
{
{8969, 19057, 221, 144, 28922, 85, 7236, 4563, 19142, 827, 132, 221, 12266, 3892, 4465},
{14366, 9728, 30181, 30201, 197, 30107, 6958, 29153, 1076, 29551, 30200, 30199, 14825, 4873, 9629},
{3318, 2102, 122, 105, 84, 53, 24407, 104, 5176, 1410, 201, 80, 3845, 2368, 2851},
{3579, 2132, 114, 87, 2495, 423, 1243, 373, 8373, 220, 57, 233, 3318, 23588, 17959},
}
},
{
"KLF3_Methyl-HT-SELEX_TTATGG40NCCA_KAF_NRCCGCAGCCCN_1_3",
12,
{
{5169, 9424, 173, 4, 403, 161, 16054, 5398, 20, 3, 28, 6069},
{1466, 91, 16054, 16054, 92, 16054, 222, 634, 16054, 16054, 16054, 2555},
{8866, 6629, 6091, 14, 16054, 12, 8, 16054, 16, 12, 22, 3834},
{552, 29, 23, 18, 0, 67, 133, 67, 0, 1, 105, 3596},
}
},
{
"LBX2_HT-SELEX_TAATTC20NTTA_Y_AATTGGCCAATTA_2_4",
13,
{
{9, 11, 8, 69, 100, 28, 1, 4, 8, 9, 0, 0, 8},
{26, 16, 20, 4, 8, 40, 18, 20, 1, 0, 2, 3, 0},
{11, 25, 17, 128, 11, 21, 12, 10, 4, 3, 3, 4, 1},
{3, 125, 10, 15, 5, 30, 4, 58, 1, 1, 11, 15, 0},
}
},
{
"LBX2_SOX11_TTCAGT40NAAC_YUIII_NMACAAWGNYAATTAN_1_3",
16,
{
{382, 752, 1092, 13, 1092, 1092, 699, 648, 279, 130, 1092, 1092, 20, 234, 1092, 392},
{192, 339, 2, 1092, 12, 8, 44, 66, 362, 758, 644, 334, 31, 265, 155, 212},
{305, 318, 9, 36, 5, 10, 38, 1092, 434, 144, 442, 548, 23, 42, 264, 179},
{212, 182, 19, 83, 9, 9, 392, 50, 16, 334, 242, 237, 1092, 1092, 152, 309},
}
},
{
"LBX2_TBX21_TCATAC40NTTA_YYI_NTAATKAGGTGTNAN_1_3",
15,
{
{370, 374, 1947, 1947, 613, 552, 1947, 166, 23, 21, 17, 138, 116, 1947, 1002},
{420, 374, 149, 84, 1315, 236, 2, 99, 24, 105, 7, 739, 248, 23, 352},
{454, 421, 365, 150, 585, 899, 293, 1947, 1947, 8, 1947, 101, 1072, 274, 169},
{702, 1947, 306, 90, 1947, 1047, 28, 182, 36, 1947, 12, 1947, 511, 62, 424},
}
},
{
"LEF1_HT-SELEX_TGCACG40NTTG_KT_WCATCGRGRCGCTGW_2_4",
15,
{
{1373, 70, 1877, 377, 0, 4, 745, 8, 512, 8, 12, 216, 198, 145, 1154},
{37, 1876, 116, 9, 1877, 181, 5, 3, 140, 1877, 1, 1818, 68, 31, 49},
{198, 35, 73, 10, 3, 1879, 1105, 1877, 1246, 164, 1877, 148, 302, 1877, 92},
{389, 167, 34, 1771, 9, 2, 51, 0, 49, 7, 9, 34, 1615, 79, 680},
}
},
{
"LEF1_TEAD4_TGTCGA40NCCGA_YJII_NSWTCAAAGCATTCCN_2_3",
16,
{
{660, 275, 777, 359, 118, 1008, 1014, 1005, 109, 58, 1029, 49, 515, 174, 55, 371},
{210, 426, 54, 73, 1003, 235, 114, 96, 12, 991, 21, 29, 20, 945, 971, 49},
{88, 585, 51, 102, 156, 28, 28, 121, 1030, 124, 67, 8, 137, 152, 123, 169},
{82, 117, 238, 865, 51, 110, 112, 132, 9, 50, 86, 1028, 937, 271, 310, 451},
}
},
{
"LHX2_HT-SELEX_TCCAGT30NGAC_AI_YAATTANNCTAATTR_2_4",
15,
{
{1361, 52013, 55533, 1221, 1762, 51597, 22008, 17844, 6226, 3335, 55694, 56625, 596, 2045, 38656},
{27893, 10100, 601, 1008, 2304, 708, 22559, 16843, 68235, 3643, 1665, 326, 1296, 1391, 333},
{1421, 2909, 2439, 1662, 1369, 8773, 10793, 33124, 8871, 595, 1321, 711, 475, 11648, 26176},
{39447, 2307, 1133, 60411, 60102, 2102, 11491, 6021, 12571, 57114, 828, 399, 59072, 56331, 1209},
}
},
{
"LHX6_HT-SELEX_TCGGGG20NGGT_AF_NYTAATTARN_1_4",
10,
{
{1857, 529, 0, 4438, 4438, 0, 0, 4438, 1668, 548},
{769, 3015, 253, 90, 14, 98, 766, 0, 637, 1654},
{1548, 791, 28, 487, 0, 15, 108, 243, 2769, 728},
{264, 1422, 4438, 0, 0, 4438, 4438, 2, 194, 1507},
}
},
{
"LHX6_HT-SELEX_TCGGGG20NGGT_AF_TAATTAGYRYTRATTA_2_4",
16,
{
{15, 2564, 2661, 0, 0, 2692, 264, 236, 933, 57, 1, 1571, 2760, 0, 15, 2167},
{469, 68, 5, 3, 151, 4, 452, 1755, 401, 1591, 40, 19, 23, 54, 147, 11},
{5, 408, 5, 21, 29, 216, 3382, 343, 2213, 277, 6, 1442, 3, 5, 122, 844},
{2675, 22, 5, 2986, 2910, 0, 157, 1377, 84, 1461, 2923, 11, 0, 2874, 2766, 2},
}
},
{
"LHX6_HT-SELEX_TCGGGG20NGGT_AF_YRATTGCAATYR_2_4",
12,
{
{25, 578, 1368, 0, 0, 33, 0, 1414, 1418, 0, 0, 1390},
{36, 14, 43, 55, 54, 27, 2104, 41, 65, 98, 1200, 25},
{21, 1503, 78, 62, 79, 2595, 23, 70, 124, 0, 31, 12},
{2024, 7, 0, 2101, 2063, 9, 128, 0, 10, 2023, 879, 10},
}
},
{
"LHX9_Methyl-HT-SELEX_TCGTGC40NACC_KW_MTCGTTAN_1_3",
8,
{
{1405, 59, 0, 579, 0, 13, 3971, 1342},
{2566, 71, 3971, 0, 30, 40, 24, 388},
{971, 105, 0, 3971, 0, 0, 0, 1122},
{549, 3971, 3, 0, 3971, 3971, 129, 1119},
}
},
{
"LIN28B_HT-SELEX_TTTGAC40NGGT_KV_CGCGANNNNNCAGCG_1_4",
15,
{
{7, 77, 12, 10, 621, 168, 452, 127, 289, 348, 0, 621, 150, 1, 93},
{621, 0, 621, 0, 0, 10, 0, 76, 57, 87, 621, 81, 20, 621, 15},
{0, 621, 0, 621, 215, 18, 165, 94, 203, 143, 0, 321, 621, 21, 621},
{0, 2, 0, 41, 51, 425, 5, 324, 72, 43, 30, 188, 15, 0, 25},
}
},
{
"LMX1A_TGIF2LX_TCTTAC40NGCG_YVII_NYAATTANNTGTCAN_1_3",
15,
{
{161, 120, 898, 898, 152, 293, 898, 298, 175, 101, 95, 594, 70, 898, 258},
{169, 293, 286, 76, 106, 293, 71, 192, 392, 189, 83, 92, 898, 93, 223},
{178, 34, 211, 67, 61, 285, 245, 287, 195, 55, 898, 73, 153, 143, 195},
{390, 605, 202, 111, 898, 898, 98, 121, 136, 898, 120, 898, 90, 159, 222},
}
},
{
"LMX1B_ETV4_TACGGG40NCTT_YSIII_NSCGGAAATTRN_1_3",
12,
{
{786, 413, 437, 4, 14, 1714, 1714, 1714, 64, 554, 929, 548},
{158, 1116, 1714, 20, 32, 83, 167, 193, 236, 449, 95, 546},
{508, 598, 83, 1714, 1714, 16, 73, 759, 116, 1185, 785, 395},
{262, 136, 33, 13, 79, 398, 782, 61, 1714, 1714, 144, 225},
}
},
{
"LMX1B_HT-SELEX_TGAGGC20NGGA_Z_NYAATTAN_1_2",
8,
{
{866, 537, 4101, 4101, 314, 1349, 4101, 2104},
{965, 1414, 306, 60, 11, 410, 94, 662},
{982, 168, 329, 43, 45, 417, 20, 809},
{1287, 2687, 448, 182, 4101, 4101, 489, 525},
}
},
{
"LMX1B_IRF7_TACGGG40NCTT_YAEIIII_NTAATTAANNCGAAANYN_2_3",
18,
{
{300, 308, 1375, 1441, 125, 108, 1398, 1389, 906, 378, 379, 334, 1377, 1414, 1369, 389, 352, 575},
{292, 208, 178, 40, 135, 142, 14, 119, 185, 256, 1296, 256, 311, 242, 297, 283, 376, 182},
{319, 128, 153, 100, 69, 335, 196, 248, 105, 317, 347, 1396, 259, 210, 234, 545, 213, 506},
{542, 1321, 191, 89, 1436, 1383, 46, 157, 257, 503, 464, 263, 391, 326, 370, 235, 941, 191},
}
},
{
"LMX1B_TBX4_TAGGTA40NGAT_YWII_NAGGTGTTMATTAN_1_3",
14,
{
{779, 2377, 585, 138, 63, 91, 316, 137, 2346, 2377, 81, 284, 2377, 603},
{310, 274, 645, 154, 233, 61, 470, 320, 31, 105, 53, 141, 159, 726},
{781, 399, 2377, 2377, 44, 2377, 141, 198, 204, 128, 98, 645, 1185, 687},
{507, 384, 366, 149, 2377, 65, 2377, 2377, 81, 77, 2377, 2377, 515, 361},
}
},
{
"LMX1B_TEAD3_TACGGG40NCTT_YZI_NTAATTACATTCCN_1_3",
14,
{
{77, 26, 406, 406, 9, 38, 406, 416, 406, 12, 85, 31, 45, 123},
{75, 45, 68, 23, 36, 63, 5, 406, 12, 7, 13, 406, 406, 122},
{63, 21, 54, 9, 9, 45, 321, 74, 24, 2, 24, 40, 7, 44},
{191, 406, 93, 27, 406, 406, 8, 14, 18, 406, 406, 58, 161, 117},
}
},
{
"MAFA_FLI1_TTACAG40NGTG_YYIII_NTGCTGACGGAWRN_1_3",
14,
{
{12, 16, 6, 7, 6, 9, 47, 4, 5, 4, 47, 32, 17, 4},
{8, 14, 6, 47, 4, 0, 10, 47, 2, 9, 5, 7, 7, 11},
{10, 11, 47, 5, 9, 47, 8, 1, 47, 47, 7, 5, 29, 7},
{17, 47, 4, 9, 47, 7, 3, 4, 5, 11, 7, 14, 4, 25},
}
},
{
"MAFA_FOSB_TTACTT40NTAT_YWIII_YGCTGASTCAY_1_3",
11,
{
{215, 54, 359, 81, 93, 920, 289, 79, 134, 920, 83},
{337, 65, 920, 110, 62, 375, 285, 48, 920, 53, 518},
{120, 920, 56, 34, 920, 74, 635, 122, 41, 114, 107},
{583, 25, 89, 920, 256, 308, 110, 920, 30, 40, 402},
}
},
{
"MAFA_IRF7_TTACAG40NGTG_YAEIIII_NCGAAANYNGCTGAYN_2_3",
16,
{
{91, 75, 66, 285, 291, 289, 87, 73, 102, 48, 98, 71, 60, 282, 39, 65},
{68, 265, 91, 97, 38, 52, 82, 93, 67, 41, 274, 47, 45, 41, 196, 62},
{72, 93, 280, 66, 57, 40, 83, 69, 47, 284, 29, 27, 270, 53, 84, 103},
{72, 103, 55, 68, 56, 94, 51, 192, 86, 16, 42, 285, 130, 50, 87, 72},
}
},
{
"MAFF_FOSB_TATACC40NGCC_YWIII_WWWNTGCTGACGTCAYN_2_3",
17,
{
{4986, 4340, 3941, 2432, 1201, 131, 3172, 434, 573, 8699, 129, 1269, 237, 1670, 8708, 387, 1789},
{1048, 740, 1139, 1645, 2253, 157, 7760, 456, 179, 90, 8282, 423, 441, 8384, 124, 2582, 3822},
{2226, 1095, 985, 1568, 348, 8748, 214, 141, 7846, 252, 481, 8383, 183, 514, 910, 1506, 1314},
{2948, 3999, 4350, 3159, 7717, 80, 252, 8617, 3092, 216, 1367, 413, 8696, 437, 317, 5988, 1879},
}
},
{
"MAFF_HOXB5_TATACC40NGCC_YVIII_NTAATTANTGCTGAN_1_3",
15,
{
{16, 67, 195, 195, 66, 56, 195, 39, 20, 5, 36, 5, 26, 195, 18},
{92, 144, 95, 26, 9, 12, 29, 18, 30, 5, 195, 20, 11, 37, 97},
{57, 33, 65, 13, 24, 35, 11, 63, 6, 195, 6, 4, 195, 8, 23},
{30, 195, 36, 52, 195, 195, 57, 75, 195, 6, 7, 195, 40, 10, 56},
}
},
{
"MAFF_HT-SELEX_TGGAAT20NAAT_Z_NTGCTGASTCAGCAN_2_4",
15,
{
{132, 20, 0, 6, 11, 0, 378, 35, 39, 54, 413, 15, 0, 370, 239},
{102, 33, 9, 625, 24, 5, 9, 326, 0, 537, 2, 0, 609, 3, 59},
{80, 2, 742, 0, 6, 724, 0, 261, 15, 5, 19, 684, 5, 98, 48},
{236, 568, 0, 8, 588, 56, 33, 71, 563, 11, 11, 32, 5, 16, 163},
}
},
{
"MAFF_HT-SELEX_TTATTT40NCGT_KO_NYGCTGAYRTCAGCRN_2_4",
16,
{
{578, 153, 71, 230, 244, 215, 1848, 32, 322, 108, 605, 1852, 133, 57, 1377, 680},
{301, 449, 104, 1793, 144, 197, 60, 1533, 181, 144, 1702, 141, 93, 1876, 75, 392},
{431, 70, 1859, 62, 77, 1676, 187, 190, 1532, 92, 153, 189, 1774, 85, 441, 304},
{599, 1351, 45, 94, 1852, 641, 112, 325, 72, 1834, 228, 194, 217, 50, 232, 533},
}
},
{
"MAFF_TBX21_TATACC40NGCC_YYI_NTGCTGASGTGTNAWWN_1_3",
17,
{
{536, 114, 34, 295, 87, 98, 1911, 22, 36, 8, 26, 276, 17, 1911, 1172, 1024, 654},
{272, 323, 31, 1911, 41, 8, 18, 1129, 113, 234, 5, 132, 647, 225, 560, 349, 195},
{362, 40, 1911, 49, 36, 1911, 6, 782, 1911, 9, 1911, 796, 648, 183, 390, 360, 132},
{741, 1911, 20, 122, 1911, 274, 3, 179, 136, 1911, 8, 1911, 599, 78, 739, 887, 930},
}
},
{
"MAFF_TEAD4_TAAGCA40NGTC_YJII_NTCAGCAMATTCCN_1_3",
14,
{
{235, 31, 172, 1096, 6, 3, 1096, 441, 1096, 43, 155, 110, 136, 427},
{238, 20, 1096, 31, 9, 1096, 2, 654, 19, 4, 45, 1096, 1096, 145},
{582, 6, 11, 24, 1096, 0, 369, 150, 24, 21, 32, 164, 107, 286},
{41, 1096, 60, 36, 113, 11, 38, 80, 151, 1096, 1096, 245, 369, 238},
}
},
{
"MAFG_ELF1_TGTCGA40NGCA_YADIIII_NMGGAWRTGCTGAN_1_3",
14,
{
{22, 50, 48, 55, 101, 73, 31, 6, 3, 12, 8, 13, 101, 4},
{31, 52, 19, 19, 3, 15, 5, 15, 9, 101, 0, 5, 26, 52},
{26, 17, 101, 101, 10, 4, 71, 5, 101, 0, 15, 101, 10, 29},
{22, 7, 13, 31, 25, 28, 26, 101, 3, 4, 101, 26, 1, 17},
}
},
{
"MAFG_FOXA1_TGTCGA40NGCA_YWII_NTGCTGARYAAAYAN_2_3",
15,
{
{184, 276, 210, 122, 162, 697, 595, 171, 4, 578, 616, 596, 12, 643, 280},
{126, 402, 129, 617, 32, 130, 66, 90, 172, 360, 105, 13, 527, 29, 120},
{157, 119, 613, 56, 4, 543, 55, 452, 5, 19, 67, 348, 26, 69, 107},
{180, 531, 60, 156, 633, 101, 308, 75, 473, 58, 73, 97, 117, 39, 139},
}
},
{
"MAFG_HT-SELEX_TGTTAA40NACT_KAE_TGCTGACGYN_1_4",
10,
{
{193, 12, 434, 30, 81, 1946, 12, 1254, 374, 715},
{543, 23, 1946, 40, 28, 0, 1946, 158, 599, 158},
{64, 1946, 22, 0, 1946, 0, 146, 1946, 193, 756},
{1946, 7, 71, 1946, 533, 35, 695, 1050, 1346, 317},
}
},
{
"MAFG_HT-SELEX_TGTTAA40NACT_KAE_TGCTGANNNTGCR_1_4",
13,
{
{123, 9, 207, 29, 45, 1241, 65, 227, 336, 922, 187, 31, 793},
{478, 8, 1241, 28, 18, 45, 668, 240, 154, 681, 21, 1241, 100},
{39, 1241, 30, 10, 1241, 18, 240, 376, 424, 653, 1241, 45, 449},
{1241, 0, 40, 1241, 290, 71, 268, 397, 327, 1241, 12, 120, 199},
}
},
{
"MAFG_HT-SELEX_TTGTTC40NAAG_KN_NWWWNTGCTGACN_1_4",
13,
{
{9388, 12296, 10485, 8391, 4104, 0, 0, 34, 0, 0, 15044, 0, 3090},
{1078, 146, 34, 246, 2876, 1037, 0, 15044, 0, 0, 1, 15044, 798},
{2502, 1048, 124, 176, 3419, 17, 15044, 17, 0, 15044, 0, 606, 4535},
{2076, 2748, 4558, 6652, 4645, 15044, 2, 0, 15044, 131, 0, 1468, 6620},
}
},
{
"MAF_ELK3_TGATCT40NATG_YAFI_NGTCAGCGGAAWYN_1_3",
14,
{
{229, 275, 12, 476, 1116, 140, 11, 517, 672, 1116, 1116, 826, 89, 259},
{442, 365, 36, 1116, 14, 73, 1116, 26, 98, 11, 9, 160, 284, 140},
{70, 1116, 124, 41, 41, 1116, 0, 1116, 1116, 28, 15, 420, 310, 277},
{376, 133, 1116, 57, 0, 98, 10, 111, 189, 215, 300, 290, 832, 440},
}
},
{
"MAF_FLI1_TGCTCC40NCCG_YYIII_NCGGAARTGCTGACN_1_3",
15,
{
{85, 149, 23, 42, 524, 524, 285, 19, 25, 179, 40, 60, 524, 103, 136},
{326, 524, 15, 15, 1, 6, 17, 122, 42, 524, 26, 15, 25, 524, 74},
{86, 40, 524, 524, 4, 1, 238, 6, 524, 38, 10, 524, 29, 145, 181},
{28, 15, 8, 24, 4, 98, 25, 524, 3, 50, 524, 126, 23, 180, 133},
}
},
{
"MAF_IRF8_TGCTCC40NCCG_YQIIII_NCGAAACNNNNNNNTCAGCAN_1_3",
21,
{
{84, 93, 193, 319, 319, 319, 111, 48, 89, 59, 80, 137, 108, 63, 72, 72, 319, 40, 4, 319, 84},
{74, 319, 87, 38, 5, 19, 319, 149, 42, 153, 160, 73, 153, 70, 31, 319, 3, 9, 319, 9, 159},
{112, 32, 319, 21, 29, 17, 63, 30, 158, 84, 17, 66, 25, 177, 16, 11, 1, 319, 6, 65, 28},
{49, 111, 42, 36, 27, 48, 74, 92, 30, 23, 62, 42, 32, 9, 319, 11, 5, 53, 2, 17, 48},
}
},
{
"MAF_TBX21_TGATCT40NATG_YYI_NTGCTGACACCTN_1_3",
13,
{
{520, 289, 79, 524, 29, 188, 1706, 0, 1706, 76, 1130, 487, 440},
{290, 607, 81, 1706, 58, 114, 7, 1706, 11, 1706, 1706, 245, 526},
{388, 103, 1706, 64, 5, 1706, 16, 8, 168, 70, 1071, 292, 302},
{508, 1706, 89, 262, 1706, 64, 25, 22, 26, 81, 376, 1706, 438},
}
},
{
"MAX_HT-SELEX_TGACCT20NGA_Y_CACGTGNNNNNCACGTG_1_3",
17,
{
{44, 2459, 5, 198, 40, 7, 331, 549, 890, 994, 792, 22, 2459, 2, 303, 124, 4},
{2459, 11, 2459, 12, 134, 5, 948, 779, 762, 533, 802, 2459, 5, 2459, 24, 185, 2},
{1, 55, 12, 2459, 1, 2459, 720, 307, 373, 537, 539, 4, 59, 5, 2459, 12, 2459},
{2, 32, 142, 1, 2459, 30, 459, 822, 432, 395, 326, 2, 30, 109, 4, 2459, 54},
}
},
{
"MAX_TEAD4_TCTGCA40NAGAC_YJII_NCACGTGNNMATACCN_1_3",
16,
{
{36, 63, 374, 2, 49, 10, 2, 49, 117, 231, 374, 44, 374, 104, 178, 180},
{274, 374, 5, 374, 10, 35, 4, 149, 67, 142, 43, 117, 72, 374, 374, 28},
{45, 4, 14, 6, 374, 1, 374, 87, 102, 142, 82, 31, 52, 180, 66, 73},
{18, 14, 11, 106, 2, 374, 23, 90, 88, 18, 57, 374, 437, 56, 94, 93},
}
},
{
"MBNL2_HT-SELEX_TCTAAG40NTTA_KZ_NYGCTTYGCTTN_1_4",
12,
{
{804, 231, 300, 126, 341, 447, 427, 380, 52, 369, 446, 735},
{649, 1600, 449, 3056, 2982, 283, 1736, 519, 3056, 2136, 762, 1278},
{480, 30, 3056, 3, 23, 144, 53, 3056, 37, 187, 242, 233},
{1123, 1456, 233, 222, 3056, 3056, 1320, 200, 112, 3056, 3056, 810},
}
},
{
"MEF2A_HT-SELEX_TAATAG20NTA_Q_KCTAWAAATAGM_1_3",
12,
{
{166, 51, 0, 971, 517, 971, 971, 971, 0, 971, 165, 603},
{86, 971, 9, 3, 0, 2, 0, 4, 2, 2, 5, 368},
{475, 3, 0, 0, 2, 0, 0, 0, 0, 0, 971, 41},
{496, 51, 971, 4, 454, 155, 51, 39, 971, 1, 12, 95},
}
},
{
"MEF2B_HT-SELEX_TTAGCA40NGGT_KW_TGTTACCATATNNGG_1_4",
15,
{
{99, 0, 148, 7, 1963, 0, 0, 1963, 313, 1963, 661, 642, 197, 362, 17},
{326, 7, 5, 8, 13, 1963, 1963, 17, 24, 5, 58, 398, 385, 4, 17},
{59, 1963, 4, 0, 216, 2, 0, 61, 6, 8, 0, 118, 511, 1963, 1963},
{1963, 1, 1963, 1963, 134, 0, 233, 84, 1963, 137, 1963, 806, 870, 1, 224},
}
},
{
"MEIS1_ELF1_CAP-SELEX_TCCGAT40NAGC_AT_NTGCCGGAAGTN_1_2",
12,
{
{1581, 441, 348, 2046, 135, 54, 0, 4995, 4995, 1200, 1183, 1366},
{1582, 513, 381, 4995, 4995, 1, 0, 27, 98, 1074, 2365, 1060},
{1251, 179, 4995, 165, 7, 4995, 4995, 0, 12, 4995, 838, 1503},
{581, 4995, 152, 797, 4, 3, 0, 100, 403, 154, 4995, 1066},
}
},
{
"MEIS1_EVX1_CAP-SELEX_TCAAAA40NAAA_AT_TGACANNNNNTCATTA_1_3",
16,
{
{159, 0, 1015, 7, 1015, 58, 81, 12, 858, 912, 222, 347, 1015, 118, 40, 1015},
{30, 47, 26, 1015, 23, 40, 657, 27, 62, 56, 89, 1015, 50, 14, 5, 69},
{0, 1015, 7, 34, 120, 229, 233, 19, 75, 17, 67, 191, 218, 53, 99, 46},
{1015, 25, 198, 39, 78, 687, 43, 957, 19, 30, 1015, 199, 50, 1015, 1015, 58},
}
},
{
"MEIS1_MAX_CAP-SELEX_TATCTG40NTCG_AT_NTGACRNNNNNNCACGTGN_1_3",
19,
{
{17030, 5681, 698, 60505, 766, 38782, 2409, 11717, 12768, 10320, 17216, 16579, 329, 60505, 0, 3839, 1924, 0, 10604},
{11459, 6231, 1130, 1012, 60505, 315, 19969, 12358, 9312, 21224, 11765, 17050, 60505, 220, 60505, 95, 2155, 405, 30753},
{14581, 2845, 60505, 2768, 196, 21723, 16553, 28182, 11581, 16881, 21226, 22866, 183, 1100, 264, 60505, 152, 60505, 11387},
{17435, 60505, 1030, 12572, 2868, 925, 21573, 8248, 26844, 12080, 10298, 4008, 89, 153, 4318, 68, 60505, 393, 7760},
}
},
{
"MEIS1_ONECUT2_CAP-SELEX_TCCCTC40NTCC_AT_TGACAGNWAATCRATR_2_3",
16,
{
{2759, 703, 23606, 499, 22555, 1945, 10256, 13247, 21536, 23932, 217, 203, 9378, 23535, 2178, 11199},
{4570, 0, 22, 25028, 24, 4378, 4560, 754, 2891, 1092, 567, 24820, 263, 188, 87, 3129},
{1132, 24692, 2191, 66, 4631, 22336, 5445, 129, 1777, 3902, 161, 19, 15517, 281, 97, 12082},
{21020, 111, 332, 428, 314, 7063, 4896, 11809, 1968, 869, 25033, 366, 729, 2151, 24425, 5384},
}
},
{
"MEIS1_SOX2_CAP-SELEX_TATTCG40NCTG_AT_TGACAKNNNAACAATGN_1_3b1",
17,
{
{17, 5, 163, 0, 163, 14, 38, 15, 0, 163, 163, 0, 163, 163, 0, 35, 2},
{9, 0, 6, 163, 0, 9, 24, 18, 26, 14, 0, 163, 0, 44, 8, 40, 26},
{8, 163, 0, 5, 2, 59, 108, 28, 46, 0, 19, 24, 19, 5, 2, 163, 40},
{163, 0, 7, 0, 32, 103, 0, 102, 96, 11, 8, 26, 55, 0, 163, 29, 95},
}
},
{
"MEIS2_HT-SELEX_TCGCTG20NGA_AA_TTGACAGS_1_3",
8,
{
{408, 31, 0, 1351, 9, 1351, 83, 157},
{264, 3, 0, 3, 1351, 7, 98, 701},
{314, 40, 1351, 25, 0, 4, 1351, 650},
{1351, 1351, 0, 62, 5, 0, 67, 88},
}
},
{
"MEIS2_HT-SELEX_TCTACT40NACA_KAE_TGACANNTGTCA_1_3",
12,
{
{528, 61, 6868, 29, 6868, 87, 1049, 39, 150, 1177, 52, 6868},
{595, 334, 63, 6868, 6, 1938, 3835, 352, 29, 524, 6868, 262},
{248, 6868, 552, 22, 296, 3814, 1896, 8, 6868, 40, 291, 629},
{6868, 31, 1174, 120, 41, 1029, 88, 6868, 32, 6868, 70, 468},
}
},
{
"MEIS2_MSX2_TGATTC40NTAT_YSIIII_NTGACAAATTGN_1_3",
12,
{
{272, 143, 15, 882, 2, 882, 882, 882, 23, 91, 438, 216},
{127, 121, 3, 13, 882, 4, 184, 128, 58, 52, 27, 276},
{232, 53, 882, 75, 0, 22, 310, 155, 36, 68, 882, 277},
{251, 882, 5, 122, 8, 106, 208, 11, 882, 882, 41, 113},
}
},
{
"MEIS2_TBX20_TGATTC40NTAT_YWIIII_NRGGTGWTGACAN_1_3",
13,
{
{2264, 4742, 3256, 504, 297, 341, 3208, 376, 620, 7492, 2205, 7492, 1365},
{1354, 848, 2841, 1005, 2553, 79, 1345, 1920, 12, 23, 7492, 122, 759},
{2318, 2750, 7492, 7492, 308, 7492, 1719, 778, 7492, 497, 1105, 2903, 4202},
{1556, 1529, 2380, 1205, 7492, 49, 4284, 7492, 39, 497, 1650, 611, 1166},
}
},
{
"MEIS2_TEAD4_TGATTC40NTAT_YJII_NCATTCCNNNNTGWCAN_1_3",
17,
{
{184, 194, 542, 16, 240, 21, 92, 244, 212, 251, 157, 40, 66, 342, 33, 542, 146},
{85, 542, 7, 9, 12, 542, 542, 48, 117, 113, 125, 158, 34, 95, 542, 21, 95},
{269, 33, 33, 4, 123, 42, 11, 34, 128, 116, 184, 38, 542, 30, 106, 60, 176},
{4, 8, 4, 542, 542, 10, 207, 217, 86, 63, 76, 542, 59, 201, 66, 54, 125},
}
},
{
"MEOX2_HT-SELEX_TAGTTT30NTTT_AI_NTMATCATCATTAN_1_4",
14,
{
{1420, 459, 4640, 8150, 42, 292, 8150, 13, 2052, 8150, 82, 309, 8150, 3606},
{2884, 1339, 3510, 33, 27, 8150, 41, 100, 8150, 12, 31, 1597, 126, 918},
{2659, 116, 129, 76, 65, 110, 52, 19, 15, 160, 32, 34, 243, 1677},
{1186, 8150, 326, 33, 8150, 1417, 7, 8150, 119, 51, 8150, 8150, 386, 1949},
}
},
{
"MGA_DLX2_CAP-SELEX_TGCGGT40NTCA_AAD_SYAATTANWGGTGYGA_2_2",
16,
{
{247, 145, 1169, 1363, 0, 6, 1185, 554, 1085, 144, 23, 27, 18, 82, 83, 1383},
{523, 781, 0, 69, 3, 40, 16, 85, 51, 193, 47, 164, 8, 404, 12, 6},
{840, 76, 238, 145, 0, 0, 62, 337, 161, 1206, 1411, 19, 1395, 81, 1282, 84},
{44, 549, 301, 29, 1418, 1419, 394, 442, 303, 77, 0, 1354, 21, 1006, 307, 15},
}
},
{
"MGA_DLX3_CAP-SELEX_TGGGTG40NGGA_AAD_YNATTANRGGTGTGAN_1_2",
16,
{
{1601, 4005, 15940, 0, 61, 15940, 6449, 9688, 1422, 0, 0, 1, 4838, 241, 15940, 8576},
{9215, 4676, 1082, 77, 2417, 493, 2970, 761, 982, 1701, 1188, 1, 2540, 1797, 59, 810},
{2190, 5770, 4784, 1, 182, 2144, 3624, 6252, 15940, 15940, 0, 15940, 598, 15940, 3883, 4103},
{6725, 1489, 1343, 15940, 15940, 2870, 2898, 2798, 1400, 156, 15940, 0, 15940, 2278, 604, 2451},
}
},
{
"MGA_EVX1_CAP-SELEX_TCGTGA40NGTC_AAD_AGGTGNTAATKWNNNNTN_1_2",
18,
{
{1838, 296, 0, 96, 0, 767, 1, 1838, 1838, 57, 0, 995, 1146, 97, 804, 133, 183, 1363},
{106, 4, 8, 18, 0, 159, 3, 0, 1, 0, 18, 165, 377, 1169, 133, 2, 66, 2},
{1074, 1838, 1838, 0, 1838, 219, 58, 0, 67, 18, 1143, 324, 71, 463, 657, 96, 0, 96},
{488, 1, 0, 1838, 1, 692, 1838, 39, 7, 1838, 694, 843, 244, 108, 244, 1607, 1838, 377},
}
},
{
"MGA_HT-SELEX_TAGGGC20NGGT_Y_AGGTGTKANNTMACACCT_2_3",
18,
{
{1210, 194, 0, 1, 1, 80, 54, 1387, 564, 492, 6, 530, 1379, 0, 1417, 1, 26, 123},
{11, 121, 13, 198, 1, 201, 48, 2, 495, 203, 2, 948, 14, 1515, 1, 1551, 1319, 323},
{154, 1721, 2043, 2, 2100, 9, 1402, 14, 167, 552, 0, 18, 97, 0, 90, 11, 210, 22},
{59, 101, 1, 2022, 1, 1902, 556, 2, 412, 528, 2139, 48, 43, 0, 0, 1, 321, 1751},
}
},
{
"MGA_HT-SELEX_TAGGGC20NGGT_Y_GGYGTGANNNNTCACRCC_2_3",
18,
{
{995, 29, 38, 7, 348, 65, 2381, 1835, 1622, 809, 545, 74, 617, 2373, 3, 2145, 14, 117},
{1004, 120, 859, 2, 704, 383, 4, 186, 100, 141, 225, 87, 2364, 8, 2627, 63, 2681, 2375},
{2587, 3465, 29, 3589, 56, 3299, 81, 297, 155, 473, 424, 22, 435, 431, 0, 460, 66, 726},
{324, 27, 2623, 0, 3208, 507, 64, 295, 816, 1711, 2078, 3606, 79, 162, 6, 2, 17, 1048},
}
},
{
"MGA_PITX1_CAP-SELEX_TTCATT40NTAT_AAD_RGGTGNTAAKCCN_1_2",
13,
{
{580, 207, 4, 18, 41, 215, 150, 870, 870, 16, 200, 132, 199},
{89, 231, 53, 179, 16, 325, 5, 6, 0, 42, 870, 870, 110},
{289, 870, 870, 21, 870, 34, 25, 9, 11, 339, 160, 137, 408},
{113, 154, 23, 870, 0, 296, 870, 6, 4, 531, 199, 407, 152},
}
},
{
"MIXL1_HT-SELEX_TTAAGT40NCCT_KW_TAATYNRATTA_1_3",
11,
{
{1209, 11032, 11032, 502, 537, 2698, 6363, 11032, 0, 217, 11032},
{683, 0, 7, 1779, 4572, 2864, 2565, 335, 0, 2192, 140},
{195, 2160, 0, 303, 2585, 2771, 4669, 1669, 0, 32, 677},
{11032, 175, 0, 11032, 6459, 2698, 568, 501, 11032, 11032, 1217},
}
},
{
"MIXL1_TEAD4_TTGGCC40NTCG_YJII_TAATTANNNNNNCATTC_1_3",
17,
{
{47, 173, 173, 13, 13, 173, 60, 51, 45, 26, 52, 68, 90, 173, 33, 89, 65},
{85, 39, 5, 21, 17, 30, 24, 50, 28, 35, 43, 13, 173, 21, 14, 20, 173},
{53, 33, 7, 6, 26, 58, 42, 33, 33, 36, 30, 80, 33, 19, 8, 37, 45},
{173, 21, 19, 173, 173, 46, 46, 38, 66, 75, 47, 12, 35, 22, 173, 173, 66},
}
},
{
"MLX_ETV4_TCCAGC40NGTCC_YSIII_NSCGGAWRCACGTGN_1_3",
15,
{
{400, 157, 146, 25, 48, 843, 534, 257, 11, 843, 31, 58, 34, 51, 242},
{85, 575, 843, 29, 44, 45, 60, 151, 843, 19, 843, 35, 67, 46, 235},
{213, 267, 73, 843, 843, 58, 45, 585, 26, 100, 50, 843, 44, 843, 194},
{145, 84, 61, 43, 70, 76, 309, 59, 66, 34, 56, 19, 843, 74, 173},
}
},
{
"MLX_ETV4_TCCAGC40NGTCC_YSIII_NSCGGAWRNCACGTGN_1_3",
16,
{
{360, 167, 178, 40, 49, 889, 530, 390, 86, 47, 889, 11, 62, 26, 35, 245},
{105, 630, 889, 32, 64, 55, 110, 112, 145, 889, 13, 889, 14, 43, 22, 251},
{268, 259, 85, 889, 889, 63, 54, 499, 114, 32, 53, 25, 889, 18, 889, 186},
{156, 87, 64, 48, 66, 102, 359, 61, 544, 26, 14, 72, 20, 889, 43, 207},
}
},
{
"MLX_FOXA1_TCCAGC40NGTCC_YWII_NCACGTGNNNNNNNNRTAAAYAN_1_3",
23,
{
{143, 8, 754, 0, 31, 3, 2, 315, 168, 120, 246, 189, 291, 488, 301, 102, 28, 754, 754, 754, 13, 754, 338},
{140, 754, 17, 754, 0, 5, 2, 222, 233, 304, 158, 248, 31, 29, 32, 37, 434, 225, 114, 20, 554, 22, 197},
{237, 10, 7, 1, 754, 0, 754, 135, 121, 105, 286, 87, 25, 172, 90, 652, 26, 88, 18, 37, 7, 50, 64},
{235, 0, 8, 15, 0, 754, 10, 83, 232, 227, 64, 230, 407, 66, 331, 15, 754, 22, 49, 36, 200, 13, 155},
}
},
{
"MLX_GCM1_TTGTCT40NGCT_YACII_NRTGCGGGNNNCACGTGN_1_3",
18,
{
{46, 154, 32, 77, 78, 63, 11, 5, 34, 44, 54, 9, 300, 2, 2, 4, 1, 63},
{73, 50, 29, 37, 300, 12, 8, 6, 38, 47, 37, 300, 3, 300, 1, 7, 1, 74},
{97, 146, 61, 300, 119, 300, 300, 300, 106, 129, 133, 5, 15, 10, 300, 17, 300, 120},
{85, 25, 300, 4, 115, 70, 12, 18, 121, 79, 76, 13, 3, 8, 1, 300, 4, 43},
}
},
{
"MLX_HT-SELEX_TCCAAG40NAAC_KS_NCACGTGN_1_2",
8,
{
{13739, 0, 79075, 0, 0, 0, 0, 23888},
{16069, 79075, 0, 79075, 0, 0, 0, 25541},
{25364, 0, 0, 0, 79075, 0, 79075, 16407},
{23903, 0, 0, 0, 0, 79075, 0, 13239},
}
},
{
"MLX_ONECUT1_TTGTCT40NGCT_YJII_NCACGTGNNNNNNATCGATN_1_3",
20,
{
{791, 28, 3086, 3, 46, 27, 28, 544, 1089, 646, 541, 583, 827, 3086, 73, 55, 281, 3086, 167, 762},
{555, 3086, 23, 3086, 8, 29, 9, 1146, 660, 1497, 1203, 1042, 481, 47, 61, 3086, 58, 23, 486, 1185},
{1026, 11, 93, 13, 3086, 80, 3086, 500, 530, 344, 848, 580, 1066, 121, 12, 113, 3086, 48, 53, 228},
{714, 3, 3, 46, 1, 3086, 13, 896, 807, 599, 494, 880, 712, 118, 3086, 957, 24, 43, 3086, 910},
}
},
{
"MLX_TEAD4_TCCAGC40NGTCC_YJII_NCATTCCNNNNNNNNCACGTGN_1_3",
22,
{
{1360, 1492, 2803, 90, 1346, 111, 115, 1085, 772, 835, 845, 687, 680, 1028, 576, 27, 2803, 5, 100, 25, 19, 947},
{88, 2803, 47, 44, 65, 2803, 2803, 210, 643, 544, 694, 705, 492, 447, 449, 2803, 16, 2803, 21, 68, 13, 807},
{1256, 366, 211, 43, 481, 251, 98, 521, 625, 594, 686, 533, 834, 783, 653, 0, 23, 12, 2803, 8, 2803, 448},
{99, 69, 24, 2803, 2803, 120, 497, 987, 763, 830, 578, 878, 797, 545, 1125, 2, 8, 71, 12, 2803, 56, 602},
}
},
{
"MNX1_FOXO1_TCCTAC40NGAA_YIII_NRTAAACAAATTAN_2_3",
14,
{
{50, 89, 143, 178, 184, 180, 24, 169, 156, 172, 72, 125, 177, 47},
{54, 42, 122, 98, 66, 44, 181, 89, 153, 106, 68, 101, 33, 55},
{37, 91, 34, 35, 24, 53, 26, 49, 93, 88, 40, 63, 87, 34},
{48, 43, 165, 91, 42, 66, 75, 111, 90, 95, 180, 170, 66, 53},
}
},
{
"MNX1_GABPA_TTGCAG40NGAC_YYIIII_NCCGGAWRYAATTAN_1_3",
15,
{
{281, 147, 61, 5, 10, 505, 421, 141, 4, 505, 505, 40, 58, 505, 118},
{51, 505, 505, 3, 12, 21, 22, 38, 156, 206, 102, 67, 138, 30, 112},
{102, 116, 14, 505, 505, 7, 10, 364, 6, 252, 95, 45, 46, 72, 159},
{71, 35, 22, 4, 29, 40, 85, 9, 349, 86, 43, 505, 505, 83, 117},
}
},
{
"MSC_HT-SELEX_TACTTA40NCTA_KV_NNACAGCTGTNN_1_4",
12,
{
{157, 744, 1402, 5, 1402, 0, 165, 11, 0, 75, 77, 437},
{566, 212, 469, 1402, 13, 33, 1402, 54, 0, 283, 451, 274},
{305, 440, 450, 0, 69, 1402, 48, 58, 1402, 495, 142, 498},
{376, 6, 0, 0, 0, 99, 24, 1402, 3, 1402, 733, 194},
}
},
{
"MSX1_HT-SELEX_TGCGAA30NAGC_AI_NYAATTAAAANNYAATTA_2_3",
18,
{
{928, 290, 5087, 5281, 25, 619, 5332, 4671, 4630, 4383, 2915, 970, 499, 5279, 5477, 31, 249, 5548},
{2206, 4305, 544, 264, 25, 611, 61, 1025, 1501, 1181, 722, 2506, 4627, 380, 168, 29, 297, 68},
{2428, 144, 459, 116, 21, 86, 370, 1402, 1406, 1523, 840, 2311, 159, 798, 105, 27, 72, 486},
{866, 2049, 339, 55, 6965, 6442, 257, 1667, 1644, 2726, 1537, 608, 1412, 156, 90, 6788, 6617, 351},
}
},
{
"MTF1_HT-SELEX_TGATCC20NCTA_Y_TTTGCACACGNCAC_2_4",
14,
{
{1, 3, 1, 2, 1, 53, 2, 52, 0, 1, 9, 0, 46, 2},
{0, 5, 1, 1, 71, 0, 69, 3, 67, 0, 2, 63, 10, 62},
{4, 10, 0, 66, 0, 1, 2, 1, 0, 70, 42, 0, 7, 1},
{50, 40, 53, 0, 0, 1, 0, 1, 0, 1, 10, 8, 2, 3},
}
},
{
"MTF1_HT-SELEX_TGCGCA40NCAA_KP_NYTTTGCACACGRYNYN_2_3",
17,
{
{1391, 573, 34, 165, 0, 6, 10, 8363, 17, 8539, 6, 0, 2330, 1548, 1448, 1407, 1963},
{2828, 2082, 11, 113, 12, 8, 8585, 63, 8579, 74, 8588, 8, 353, 5465, 2679, 3339, 2038},
{2567, 620, 103, 146, 4, 8574, 0, 334, 1, 18, 5, 8579, 5287, 291, 2632, 1106, 2090},
{1799, 5811, 8515, 8344, 8584, 1, 11, 0, 0, 15, 0, 0, 1145, 2042, 1827, 3776, 2494},
}
},
{
"MYBL1_ELF1_CAP-SELEX_TATGAC40NTCA_AX_NMCCGGAACCGTTR_1_3b0",
14,
{
{154, 187, 29, 33, 0, 15, 370, 370, 10, 3, 0, 0, 0, 290},
{87, 183, 370, 370, 15, 20, 0, 7, 370, 370, 3, 0, 0, 33},
{73, 33, 131, 11, 370, 370, 0, 4, 4, 6, 370, 0, 0, 80},
{55, 84, 4, 0, 14, 0, 18, 7, 0, 0, 0, 370, 370, 25},
}
},
{
"MYBL1_EOMES_CAP-SELEX_TACAAG40NTCC_AX_NNSYGNCNAACNNNNNNCACRCNN_1_3",
24,
{
{2453, 1587, 913, 168, 244, 2021, 729, 1509, 6389, 6389, 109, 397, 803, 1635, 1647, 1533, 735, 1816, 6389, 21, 4034, 447, 662, 1282},
{1706, 2865, 2841, 3433, 45, 1506, 6389, 2840, 1, 88, 6389, 1824, 563, 2009, 2856, 1843, 1661, 6389, 945, 6389, 246, 6389, 3811, 2245},
{1250, 1090, 3548, 71, 6389, 1340, 1420, 357, 16, 71, 28, 2928, 4041, 345, 325, 789, 349, 1872, 2379, 20, 2355, 710, 978, 686},
{979, 847, 946, 2956, 83, 1522, 1544, 1683, 18, 0, 18, 1239, 982, 2400, 1560, 2223, 3645, 880, 1088, 106, 80, 242, 937, 2177},
}
},
{
"MYBL1_EOMES_CAP-SELEX_TACAAG40NTCC_AX_RSGTGNNNAACGK_1_3",
13,
{
{6954, 2252, 551, 323, 229, 2572, 1303, 2711, 10805, 10805, 75, 577, 1434},
{1909, 4166, 1272, 3207, 203, 2426, 3910, 3162, 229, 698, 10805, 3487, 783},
{3851, 6638, 10805, 604, 10805, 2609, 3572, 1683, 225, 414, 0, 10805, 7659},
{1891, 2585, 741, 10805, 268, 3198, 2020, 3249, 190, 179, 0, 2608, 3146},
}
},
{
"MYBL1_FIGLA_CAP-SELEX_TCAGCC40NTTC_AX_NCASSTGNNNNNNNCSGTTR_1_3",
20,
{
{1034, 46, 3374, 39, 35, 10, 30, 237, 386, 1044, 1065, 671, 784, 1461, 843, 422, 7, 61, 219, 2156},
{1458, 3374, 39, 1390, 1867, 22, 0, 429, 747, 774, 848, 879, 522, 467, 3374, 2154, 104, 235, 234, 157},
{515, 57, 64, 1983, 1506, 48, 3374, 1660, 1292, 1038, 844, 916, 1318, 916, 267, 1219, 3374, 170, 82, 1218},
{367, 13, 31, 37, 54, 3374, 29, 1048, 949, 517, 617, 907, 749, 529, 638, 115, 84, 3374, 3374, 497},
}
},
{
"MYBL1_FIGLA_CAP-SELEX_TCAGCC40NTTC_AX_NCASSTGNNNNNNNNCSGTTR_1_3",
21,
{
{1760, 31, 4452, 57, 0, 52, 10, 246, 876, 968, 876, 884, 832, 1369, 2212, 899, 608, 4, 37, 242, 2709},
{1703, 4452, 24, 2080, 2277, 21, 19, 502, 1074, 1140, 1235, 901, 1289, 525, 166, 4452, 2676, 14, 80, 174, 283},
{636, 32, 63, 2372, 2175, 16, 4452, 2682, 925, 1895, 1254, 1492, 1066, 1890, 1184, 353, 1776, 4452, 220, 195, 1743},
{352, 6, 11, 7, 39, 4452, 29, 1021, 1576, 449, 1087, 1175, 1264, 668, 891, 1231, 163, 395, 4452, 4452, 698},
}
},
{
"MYBL1_FIGLA_CAP-SELEX_TCAGCC40NTTC_AX_NCASSTGNNNNNNNNNCSGTTR_1_3",
22,
{
{688, 79, 2617, 16, 15, 58, 10, 284, 431, 885, 272, 807, 663, 471, 839, 1331, 725, 413, 133, 141, 329, 1641},
{1170, 2617, 47, 839, 1447, 0, 22, 301, 898, 611, 919, 620, 450, 619, 181, 120, 2617, 1728, 33, 215, 1194, 185},
{675, 43, 37, 1778, 1171, 25, 2617, 1402, 582, 813, 786, 680, 778, 660, 1025, 704, 275, 889, 2617, 126, 335, 976},
{84, 77, 80, 17, 47, 2617, 44, 630, 706, 309, 640, 510, 726, 867, 573, 463, 384, 160, 423, 2617, 2617, 412},
}
},
{
"MYBL1_FIGLA_CAP-SELEX_TCAGCC40NTTC_AX_NCASSTGNNNNNNYAACSGYN_1_3",
21,
{
{1359, 234, 4179, 16, 13, 53, 6, 157, 1115, 1078, 1041, 1538, 841, 373, 4179, 4179, 81, 249, 248, 771, 984},
{2311, 4179, 30, 2211, 2545, 65, 0, 847, 614, 1351, 1592, 1302, 1033, 1466, 61, 241, 4179, 2240, 276, 2069, 2108},
{400, 18, 27, 1968, 1635, 32, 4179, 1684, 698, 1203, 930, 519, 1754, 289, 279, 178, 62, 1939, 4179, 236, 367},
{109, 51, 23, 11, 72, 4179, 80, 1492, 1753, 548, 616, 820, 551, 2714, 236, 125, 80, 703, 471, 2111, 721},
}
},
{
"MYBL1_FIGLA_CAP-SELEX_TCAGCC40NTTC_AX_NCASSTGNNNNNYAACSGYN_1_3",
20,
{
{777, 25, 1997, 9, 4, 49, 19, 145, 503, 606, 369, 431, 464, 1997, 1997, 135, 224, 277, 399, 328},
{726, 1997, 12, 844, 1057, 32, 0, 470, 371, 545, 437, 635, 813, 130, 143, 1997, 714, 176, 627, 708},
{296, 35, 77, 1154, 940, 19, 1997, 965, 642, 541, 619, 657, 305, 662, 163, 78, 1283, 1997, 140, 289},
{198, 4, 47, 25, 49, 1997, 64, 418, 481, 305, 572, 274, 1184, 290, 178, 93, 275, 383, 1370, 672},
}
},
{
"MYBL1_HOXA13_CAP-SELEX_TTTCAA40NTGA_AT_CTCRTAAAWNNNNRMCGTTR_2_2",
20,
{
{44, 44, 47, 208, 8, 791, 799, 796, 486, 288, 310, 170, 72, 425, 337, 84, 4, 10, 10, 359},
{774, 162, 796, 14, 8, 4, 0, 41, 52, 187, 154, 121, 167, 78, 445, 726, 3, 28, 2, 17},
{91, 25, 4, 592, 9, 6, 0, 17, 21, 125, 175, 251, 349, 246, 14, 72, 800, 92, 77, 437},
{25, 722, 76, 10, 797, 191, 26, 2, 308, 200, 161, 258, 212, 118, 57, 0, 3, 792, 800, 31},
}
},
{
"MYBL1_HT-SELEX_TTGCGT20NTA_AF_ACNGTTAAACNG_1_4",
12,
{
{1280, 204, 284, 27, 21, 59, 1280, 1280, 1280, 265, 21, 339},
{68, 1280, 761, 0, 0, 79, 310, 81, 55, 1280, 422, 296},
{618, 8, 239, 1280, 0, 0, 188, 80, 79, 56, 449, 1280},
{267, 73, 0, 78, 1280, 1280, 243, 77, 130, 103, 388, 229},
}
},
{
"MYBL1_HT-SELEX_TTGCGT20NTA_AF_NCCGTTAACGGN_1_4",
12,
{
{1591, 347, 258, 49, 9, 10, 2209, 2209, 14, 164, 493, 332},
{25, 2209, 2209, 7, 26, 8, 0, 18, 2209, 1733, 362, 765},
{391, 122, 266, 2209, 0, 0, 12, 24, 1, 2209, 2209, 40},
{201, 112, 0, 4, 2209, 2209, 14, 0, 12, 945, 888, 1072},
}
},
{
"MYBL1_HT-SELEX_TTGCGT20NTA_AF_NNAACCGTTNN_1_4",
11,
{
{4233, 4508, 12414, 12414, 262, 510, 0, 21, 491, 7812, 6297},
{2322, 2958, 1015, 375, 12414, 12414, 0, 706, 3268, 618, 2301},
{2119, 1078, 5248, 2502, 47, 0, 12414, 42, 240, 1756, 1556},
{3740, 3870, 2376, 788, 131, 191, 0, 12414, 12414, 2228, 2260},
}
},
{
"MYBL1_HT-SELEX_TTGCGT20NTA_AF_NNCNGTTNNNACNGTTN_1_4",
17,
{
{150, 526, 160, 372, 50, 48, 56, 865, 524, 751, 1491, 75, 122, 13, 8, 115, 689},
{32, 87, 1491, 651, 34, 24, 79, 16, 144, 0, 86, 1491, 695, 14, 115, 161, 49},
{1063, 564, 110, 443, 1491, 63, 29, 285, 278, 313, 551, 0, 643, 1491, 62, 77, 482},
{247, 314, 144, 25, 223, 1491, 1491, 325, 546, 449, 440, 52, 32, 6, 1491, 1491, 271},
}
},
{
"MYBL1_MAX_CAP-SELEX_TCCTTG40NGGT_AX_NCACGTGNNYAACSGNN_1_2",
17,
{
{166, 36, 730, 0, 53, 10, 0, 160, 68, 79, 730, 730, 86, 83, 118, 126, 111},
{233, 730, 14, 730, 15, 43, 16, 241, 315, 362, 31, 63, 730, 282, 135, 256, 335},
{223, 3, 32, 7, 730, 7, 730, 157, 116, 26, 69, 29, 28, 448, 730, 41, 84},
{108, 12, 14, 44, 3, 730, 27, 172, 232, 368, 66, 33, 10, 154, 217, 307, 200},
}
},
{
"MYBL1_MAX_CAP-SELEX_TCCTTG40NGGT_AX_YAACGGNNNNNNNNNNCACGTG_1_2",
22,
{
{87, 504, 504, 24, 45, 144, 132, 146, 151, 98, 134, 105, 125, 94, 158, 102, 2, 504, 2, 16, 8, 3},
{203, 3, 21, 504, 404, 93, 155, 147, 101, 164, 136, 125, 117, 87, 104, 114, 504, 8, 504, 2, 12, 3},
{54, 26, 18, 15, 504, 504, 39, 53, 165, 93, 135, 108, 168, 234, 123, 201, 0, 29, 8, 504, 6, 504},
{300, 14, 16, 0, 192, 248, 178, 157, 87, 148, 99, 166, 94, 89, 119, 87, 3, 13, 40, 3, 504, 20},
}
},
{
"MYBL1_MAX_CAP-SELEX_TCCTTG40NGGT_AX_YAACGGNNNNNNNNNNNCACGTG_1_2",
23,
{
{62, 385, 385, 11, 52, 145, 69, 123, 68, 110, 99, 77, 89, 111, 108, 104, 54, 1, 385, 1, 30, 2, 0},
{161, 0, 12, 385, 281, 26, 105, 144, 93, 79, 105, 87, 137, 74, 65, 74, 132, 385, 2, 385, 7, 9, 6},
{15, 25, 24, 16, 385, 385, 16, 24, 159, 77, 98, 133, 91, 127, 161, 119, 139, 5, 24, 4, 385, 0, 385},
{224, 11, 22, 8, 127, 127, 195, 94, 65, 118, 83, 88, 68, 73, 51, 88, 60, 6, 0, 19, 3, 385, 18},
}
},
{
"MYBL1_ONECUT2_CAP-SELEX_TCTACC40NTAG_AX_NAACGGNNATYGANN_1_3",
15,
{
{59, 636, 636, 37, 21, 94, 100, 88, 636, 42, 21, 35, 636, 51, 27},
{274, 0, 19, 636, 95, 74, 117, 53, 62, 63, 451, 86, 22, 136, 289},
{84, 0, 15, 0, 636, 636, 38, 23, 26, 107, 34, 636, 33, 59, 117},
{219, 36, 0, 26, 30, 151, 380, 472, 0, 636, 185, 78, 48, 389, 203},
}
},
{
"MYBL1_TBX21_CAP-SELEX_TTTCTG40NTAG_AX_AGGTGTGNCSGTTR_2_2",
14,
{
{4064, 470, 57, 47, 65, 212, 91, 4426, 719, 859, 41, 66, 79, 1851},
{175, 331, 64, 263, 9, 306, 74, 22, 4408, 2329, 26, 81, 20, 144},
{1447, 4455, 4767, 143, 4776, 196, 4712, 302, 172, 2000, 4794, 245, 129, 2332},
{400, 320, 113, 4724, 54, 4569, 221, 39, 125, 121, 5, 4692, 4746, 1345},
}
},
{
"MYBL2_HT-SELEX_TGAGTG20NGA_AC_ACCGTTARRACCGTTA_2_3",
16,
{
{1746, 135, 223, 36, 6, 6, 2069, 1194, 1664, 2039, 145, 157, 85, 3, 12, 2036},
{64, 1750, 1713, 9, 10, 7, 20, 451, 8, 78, 1843, 1837, 3, 27, 29, 86},
{907, 52, 354, 3302, 127, 5, 330, 945, 639, 281, 56, 224, 3232, 226, 3, 338},
{291, 4, 26, 3, 2627, 2622, 92, 179, 34, 184, 34, 85, 1, 2605, 2629, 187},
}
},
{
"MYF6_HT-SELEX_TCCCGC40NACA_KR_CGTCANNTGTYN_1_4",
12,
{
{872, 249, 1830, 8, 4226, 51, 111, 17, 2, 1962, 120, 1033},
{4226, 61, 698, 4226, 9, 913, 2181, 36, 0, 807, 1754, 1068},
{721, 4226, 230, 23, 20, 2804, 1541, 0, 4226, 1368, 380, 1607},
{2226, 7, 4226, 14, 0, 458, 393, 4226, 0, 4226, 2472, 519},
}
},
{
"MYOG_FLI1_TGCTTC40NGTCA_YYIII_NCCGGAAACANNTGTTN_1_3",
17,
{
{745, 318, 361, 24, 20, 1130, 1130, 1130, 2, 1130, 269, 156, 54, 4, 54, 75, 213},
{59, 1130, 1130, 7, 2, 12, 28, 15, 1130, 6, 236, 541, 37, 2, 474, 534, 318},
{164, 312, 71, 1130, 1130, 9, 21, 256, 0, 66, 416, 118, 18, 1130, 120, 317, 261},
{162, 116, 9, 17, 18, 39, 83, 9, 20, 28, 210, 315, 1130, 4, 1130, 1130, 337},
}
},
{
"MYOG_TBX21_TAGTAG40NGTT_YYI_NAGGTGTGNNCAGCTGNYN_1_3",
19,
{
{96, 320, 17, 0, 1, 0, 34, 20, 308, 282, 3, 320, 124, 112, 12, 7, 57, 23, 98},
{35, 9, 17, 2, 26, 0, 117, 40, 1, 13, 320, 4, 36, 320, 13, 1, 38, 153, 23},
{112, 102, 320, 320, 1, 320, 11, 320, 11, 20, 1, 21, 320, 359, 20, 320, 78, 69, 156},
{77, 30, 6, 7, 320, 0, 320, 47, 1, 6, 2, 18, 25, 383, 320, 1, 149, 167, 43},
}
},
{
"MYOG_TEAD4_TGCTTC40NGTCA_YJII_RACAGCTGTYNNNRCATTCC_2_3",
20,
{
{605, 920, 3, 1005, 726, 67, 14, 0, 136, 33, 372, 275, 300, 512, 338, 1002, 48, 332, 79, 73},
{151, 109, 1005, 3, 88, 935, 12, 1, 166, 269, 163, 272, 333, 30, 923, 32, 13, 30, 981, 932},
{351, 151, 2, 20, 702, 85, 3, 1005, 51, 64, 148, 115, 100, 481, 115, 36, 32, 125, 118, 35},
{18, 39, 6, 18, 69, 353, 1002, 4, 878, 729, 321, 342, 272, 32, 48, 18, 1005, 944, 51, 357},
}
},
{
"NEUROG1_FLI1_TCGAAT40NTCGT_YYIII_NCGGAWRTNNNNNCATATG_1_3",
19,
{
{167, 347, 11, 21, 739, 545, 338, 116, 184, 222, 203, 234, 261, 24, 739, 11, 739, 22, 8},
{341, 739, 21, 28, 20, 24, 82, 359, 103, 168, 170, 113, 211, 739, 2, 24, 94, 94, 24},
{171, 67, 739, 739, 16, 4, 401, 181, 294, 226, 156, 313, 218, 8, 44, 90, 41, 10, 739},
{60, 38, 11, 28, 29, 194, 29, 739, 158, 124, 210, 79, 50, 12, 30, 739, 20, 739, 26},
}
},
{
"NEUROG1_FOXD2_TCGCAC40NCCT_YWI_NRYAAAYANNNNCATAWGN_1_3",
19,
{
{104, 107, 64, 311, 311, 311, 13, 311, 70, 33, 108, 180, 11, 311, 11, 311, 106, 47, 41},
{74, 28, 97, 37, 16, 4, 174, 10, 31, 34, 18, 30, 311, 29, 77, 9, 15, 143, 103},
{39, 204, 7, 12, 2, 15, 4, 79, 15, 18, 132, 74, 63, 83, 13, 2, 45, 311, 80},
{94, 10, 214, 43, 22, 23, 137, 20, 196, 227, 53, 27, 29, 259, 311, 61, 205, 53, 87},
}
},
{
"NEUROG1_HT-SELEX_TTGCCA40NGTG_KAE_RNCATATGNY_1_2",
10,
{
{1658, 1898, 0, 3518, 4, 3518, 0, 0, 23, 68},
{118, 876, 3518, 0, 114, 0, 86, 0, 655, 1844},
{1860, 729, 8, 63, 0, 80, 0, 3518, 907, 187},
{33, 14, 0, 0, 3518, 0, 3518, 0, 1933, 1673},
}
},
{
"NEUROG1_TCF3_TCGCAC40NCCT_YIII_NMCATCTGYYN_1_3",
11,
{
{1275, 1034, 60, 3104, 71, 1503, 0, 0, 54, 218, 1077},
{678, 2070, 3104, 0, 1976, 3104, 86, 0, 1279, 1803, 751},
{912, 394, 25, 85, 752, 259, 20, 3104, 578, 422, 854},
{239, 32, 0, 71, 3104, 28, 3104, 0, 1826, 1301, 422},
}
},
{
"NEUROG1_TEAD4_TCGAAT40NTCGT_YJII_NNCATATGNNNNNNRMATTCCWN_1_3",
23,
{
{470, 603, 35, 1106, 16, 1106, 6, 5, 27, 95, 354, 299, 262, 166, 612, 308, 1106, 13, 445, 31, 22, 598, 315},
{129, 208, 1106, 2, 46, 71, 40, 9, 246, 355, 381, 244, 281, 483, 42, 798, 4, 4, 0, 1106, 1106, 67, 242},
{454, 253, 4, 38, 109, 38, 0, 1106, 257, 175, 200, 261, 250, 89, 494, 77, 41, 4, 104, 36, 15, 143, 211},
{53, 42, 0, 18, 1106, 16, 1106, 7, 576, 481, 171, 303, 313, 368, 28, 7, 4, 1106, 1106, 28, 301, 509, 337},
}
},
{
"NEUROG2_FOXD2_TAGGAG40NAGT_YWI_NCATATGNNNNNNGTAAACAN_2_3",
21,
{
{210, 32, 457, 48, 447, 59, 44, 2, 57, 40, 79, 394, 185, 437, 146, 463, 465, 465, 1, 457, 250},
{130, 465, 47, 32, 65, 54, 63, 234, 204, 198, 22, 10, 79, 82, 187, 18, 15, 0, 467, 6, 53},
{110, 43, 39, 100, 60, 31, 462, 127, 54, 3, 8, 54, 59, 287, 8, 0, 4, 14, 4, 9, 59},
{18, 104, 71, 456, 67, 443, 34, 105, 152, 226, 358, 9, 145, 26, 433, 48, 6, 12, 70, 17, 105},
}
},
{
"NEUROG2_ONECUT1_TAGGAG40NAGT_YJII_ATCGATNNNNNCATATG_1_3",
17,
{
{1151, 5, 0, 738, 1151, 47, 485, 442, 145, 413, 386, 75, 1151, 15, 1151, 64, 71},
{4, 1, 1151, 14, 3, 8, 124, 182, 195, 81, 421, 1151, 21, 54, 119, 22, 94},
{132, 4, 26, 1151, 2, 18, 81, 208, 330, 395, 297, 65, 15, 341, 25, 19, 1151},
{29, 1151, 176, 12, 5, 1151, 461, 320, 482, 262, 48, 73, 72, 1151, 80, 1151, 119},
}
},
{
"NFAT5_HOXC10_TCATTC40NAGGC_YAEIII_NGGAAANTTTTTAN_1_3",
14,
{
{24, 0, 24, 159, 159, 159, 44, 48, 12, 34, 73, 171, 159, 36},
{46, 0, 0, 0, 0, 2, 12, 11, 2, 21, 64, 120, 86, 30},
{12, 159, 159, 14, 0, 28, 59, 41, 0, 13, 55, 84, 70, 21},
{77, 0, 23, 4, 0, 52, 45, 159, 159, 159, 159, 159, 101, 71},
}
},
{
"NFAT5_HT-SELEX_TGAGCG40NTTG_KS_NYGGAAANNTACN_1_4",
13,
{
{274, 122, 0, 0, 714, 714, 714, 225, 114, 50, 714, 1, 180},
{68, 197, 0, 4, 65, 39, 109, 128, 94, 142, 33, 714, 187},
{328, 95, 714, 714, 68, 21, 162, 253, 301, 2, 16, 82, 211},
{44, 517, 0, 5, 37, 6, 241, 108, 204, 714, 0, 0, 136},
}
},
{
"NFATC1_HOXB5_TGACGC40NCAC_YVIII_NTAATGYGGAAAN_2_3",
13,
{
{47, 42, 384, 394, 20, 65, 32, 2, 9, 388, 396, 378, 203},
{91, 20, 0, 4, 36, 1, 70, 49, 67, 27, 42, 44, 84},
{73, 43, 73, 41, 37, 335, 55, 396, 402, 67, 37, 39, 40},
{188, 345, 8, 16, 392, 54, 321, 18, 54, 98, 29, 58, 71},
}
},
{
"NFATC1_HT-SELEX_TTCAAG40NGCC_KS_NTTTCCATGGAAAN_1_2",
14,
{
{403, 180, 3, 1, 0, 16, 3076, 3, 0, 0, 3076, 3076, 3076, 1305},
{389, 26, 0, 3, 3076, 3076, 0, 209, 12, 0, 10, 0, 485, 871},
{863, 533, 0, 1, 10, 4, 251, 0, 3076, 3076, 0, 0, 46, 393},
{1421, 3076, 3076, 3076, 0, 4, 0, 3076, 5, 0, 0, 3, 139, 507},
}
},
{
"NFATC1_HT-SELEX_TTCAAG40NGCC_KS_NTTTCCRNNNNYGGAAAN_1_2",
18,
{
{2015, 868, 0, 6, 1, 10, 7864, 1093, 2281, 4544, 7359, 590, 0, 0, 11978, 11978, 11978, 4454},
{2011, 123, 18, 14, 11978, 11978, 125, 3324, 2950, 2362, 726, 4360, 0, 17, 19, 9, 2579, 3456},
{3307, 2466, 13, 0, 7, 1, 4114, 631, 2280, 2775, 2790, 111, 11978, 11978, 11, 15, 184, 1966},
{4646, 11978, 11978, 11978, 1, 0, 555, 6932, 4468, 2298, 1103, 7618, 5, 2, 5, 7, 926, 2102},
}
},
{
"NFATC1_HT-SELEX_TTCGTA20NTGC_AE_NATGGAAANWWWWTTTYCMN_2_4",
20,
{
{2812, 5214, 91, 9, 52, 4611, 4610, 4664, 2426, 2106, 2092, 3345, 1591, 393, 42, 0, 0, 0, 2330, 1835},
{1026, 241, 1487, 0, 2, 3, 0, 281, 1713, 369, 850, 1048, 908, 364, 8, 3, 3137, 5385, 3088, 331},
{1078, 2519, 96, 6407, 7612, 21, 10, 1, 1258, 108, 903, 411, 719, 1135, 135, 0, 10, 4, 585, 1151},
{761, 251, 4914, 12, 0, 1, 6, 224, 472, 2871, 2529, 1480, 2910, 4206, 4619, 4623, 2692, 75, 32, 2236},
}
},
{
"NFATC1_HT-SELEX_TTCGTA20NTGC_AE_TTTCCAYNRTGGAAA_2_4",
15,
{
{577, 9, 3, 0, 61, 8746, 755, 5052, 6660, 300, 200, 63, 10372, 10067, 9133},
{77, 24, 1412, 14826, 14670, 167, 5883, 699, 421, 2376, 377, 39, 10, 11, 541},
{795, 0, 0, 4, 1310, 3839, 585, 1538, 5336, 263, 17064, 17150, 911, 9, 45},
{12535, 13590, 13786, 20, 230, 107, 7416, 4597, 617, 12044, 85, 3, 14, 0, 586},
}
},
{
"NFATC1_MSX2_TAGGTC40NACCA_YSIIII_NYGGAAANNNNYAATTAN_2_3",
18,
{
{278, 156, 7, 58, 571, 603, 546, 239, 236, 189, 120, 118, 530, 559, 30, 118, 536, 165},
{84, 226, 62, 75, 72, 62, 167, 115, 103, 104, 155, 297, 137, 155, 44, 212, 121, 115},
{137, 55, 614, 597, 109, 38, 86, 126, 68, 132, 218, 78, 135, 104, 86, 93, 231, 173},
{115, 350, 41, 150, 128, 50, 273, 133, 207, 190, 122, 290, 106, 146, 600, 538, 141, 160},
}
},
{
"NFATC1_ONECUT1_TGACGC40NCAC_YJII_NATCGATNNNYGGAAAN_1_3",
17,
{
{124, 305, 34, 3, 2, 305, 4, 6, 47, 56, 11, 2, 3, 305, 305, 305, 213},
{134, 1, 2, 305, 2, 1, 55, 219, 41, 55, 71, 7, 5, 10, 12, 52, 18},
{21, 10, 7, 5, 305, 4, 9, 6, 213, 106, 7, 305, 305, 15, 4, 26, 20},
{27, 24, 305, 75, 1, 9, 305, 73, 4, 88, 234, 4, 2, 8, 8, 56, 54},
}
},
{
"NFATC1_POU2F2_TAGGTC40NACCA_YAAIIII_NYGGAAANTATGCAAAN_2_3",
17,
{
{291, 152, 97, 161, 704, 716, 675, 447, 70, 735, 15, 11, 38, 649, 707, 693, 103},
{92, 264, 99, 226, 82, 68, 102, 92, 30, 7, 48, 4, 634, 31, 68, 48, 36},
{167, 55, 718, 696, 113, 103, 59, 60, 26, 1, 25, 698, 74, 29, 61, 89, 97},
{187, 437, 144, 212, 148, 115, 162, 138, 695, 17, 732, 192, 243, 332, 149, 64, 502},
}
},
{
"NFATC3_HT-SELEX_TAGATG40NTAT_KT_NAYGGAAAMN_1_3",
10,
{
{6797, 18064, 528, 0, 0, 18064, 18064, 18064, 10906, 6531},
{3722, 1796, 6150, 0, 0, 0, 0, 3524, 7158, 2193},
{3907, 8885, 61, 18064, 18064, 21, 0, 439, 4913, 2099},
{3637, 4276, 11914, 0, 0, 0, 0, 1758, 4865, 7242},
}
},
{
"NFATC3_HT-SELEX_TAGATG40NTAT_KT_NYGGAAANNNNNNNTTTCCRN_1_3",
21,
{
{982, 242, 3, 6, 2117, 2117, 2117, 705, 737, 523, 513, 598, 732, 434, 367, 16, 9, 6, 3, 1255, 305},
{185, 807, 3, 12, 18, 11, 407, 589, 369, 450, 491, 478, 309, 398, 130, 34, 93, 2117, 2117, 78, 634},
{614, 71, 2117, 2117, 77, 45, 167, 427, 285, 505, 565, 515, 308, 601, 377, 12, 27, 13, 1, 862, 184},
{336, 1310, 9, 18, 19, 18, 392, 395, 727, 639, 549, 526, 767, 683, 2117, 2117, 2117, 9, 0, 229, 994},
}
},
{
"NFATC4_NKX2-6_TGGCCT40NATTT_YQII_NGGAAANNCACTTN_1_3",
14,
{
{22, 5, 50, 178, 178, 178, 129, 74, 37, 178, 56, 32, 34, 90},
{67, 13, 6, 18, 8, 36, 13, 18, 178, 12, 178, 8, 67, 27},
{10, 178, 178, 8, 13, 13, 19, 30, 18, 23, 12, 35, 15, 45},
{79, 15, 19, 12, 11, 34, 16, 57, 87, 47, 32, 178, 178, 16},
}
},
{
"NFATC4_ONECUT1_TCCGTC40NGTT_YJII_NRYGGAAANNNATCGATYKN_2_3",
20,
{
{612, 1015, 229, 131, 96, 1910, 1904, 1673, 531, 445, 476, 1905, 122, 200, 180, 1967, 280, 193, 546, 388},
{378, 268, 721, 699, 137, 223, 153, 883, 466, 269, 189, 195, 182, 1736, 98, 64, 368, 867, 428, 421},
{603, 843, 238, 1951, 1961, 367, 324, 461, 781, 522, 301, 182, 158, 349, 1985, 204, 191, 201, 994, 604},
{400, 476, 1229, 102, 165, 196, 612, 439, 215, 757, 1026, 292, 1951, 940, 147, 205, 1839, 1066, 767, 579},
}
},
{
"NFATC4_OTP_TGGCCT40NATTT_YPIII_NYGGAAANNYAATTAN_1_3",
16,
{
{377, 79, 10, 12, 768, 768, 768, 430, 171, 150, 768, 768, 13, 85, 768, 236},
{57, 252, 20, 38, 27, 18, 100, 123, 82, 317, 415, 78, 46, 128, 33, 148},
{205, 27, 768, 768, 28, 23, 48, 102, 85, 60, 307, 92, 9, 53, 27, 244},
{128, 515, 28, 31, 51, 25, 97, 113, 429, 451, 155, 41, 768, 768, 155, 141},
}
},
{
"NFIA_HT-SELEX_TACGTC20NTGC_AA_TTGGCANNNTGCCAR_2_3",
15,
{
{470, 0, 4, 5, 650, 19181, 6352, 6807, 6465, 4112, 11, 10, 8, 24858, 13049},
{1267, 16, 0, 1, 27932, 1725, 10039, 6909, 4267, 3042, 8, 27483, 27680, 158, 59},
{128, 180, 29751, 29676, 2, 2732, 4852, 7148, 10806, 2058, 29809, 5, 2, 10, 11224},
{30043, 31058, 5, 5, 12, 3817, 6378, 6727, 6373, 21894, 837, 9, 4, 5, 244},
}
},
{
"NFKB1_HT-SELEX_TCTCAA20NGA_AA_NGGGGAWTCCCCN_2_3",
13,
{
{8441, 9, 0, 4, 229, 12004, 7003, 22, 17, 497, 4, 6, 1231},
{2013, 0, 3, 0, 3, 62, 18, 1311, 9574, 9536, 9591, 9642, 1293},
{990, 19047, 19177, 19167, 19458, 821, 32, 116, 4, 1, 1, 2, 3348},
{818, 5, 2, 318, 27, 27, 6744, 14372, 130, 3, 2, 8, 9386},
}
},
{
"NHLH1_EVX2_TGCGCG40NTAG_YZIIII_NMNCAKSTGNNNNNNTAATTAN_1_3",
22,
{
{71, 93, 23, 16, 232, 15, 37, 30, 17, 42, 35, 68, 27, 63, 43, 5, 232, 232, 3, 4, 232, 7},
{45, 138, 61, 232, 14, 26, 152, 10, 7, 107, 20, 75, 121, 35, 105, 7, 11, 0, 3, 20, 6, 120},
{61, 14, 87, 7, 18, 143, 80, 4, 232, 42, 87, 56, 15, 96, 60, 3, 18, 8, 1, 85, 37, 77},
{54, 22, 61, 18, 15, 88, 8, 232, 7, 42, 90, 33, 68, 38, 23, 232, 2, 3, 232, 232, 9, 28},
}
},
{
"NHLH1_EVX2_TGCGCG40NTAG_YZIIII_NMNCAKSTGNNNNNTAATTAN_1_3",
21,
{
{86, 159, 57, 25, 345, 13, 56, 50, 31, 56, 63, 60, 61, 37, 11, 345, 345, 0, 7, 345, 32},
{115, 187, 81, 345, 21, 52, 236, 27, 14, 129, 64, 126, 109, 125, 4, 11, 8, 11, 36, 10, 144},
{81, 58, 126, 10, 27, 243, 109, 10, 345, 54, 124, 43, 80, 102, 0, 36, 3, 19, 118, 131, 126},
{64, 39, 81, 19, 43, 103, 18, 345, 17, 106, 95, 115, 96, 81, 345, 3, 0, 345, 345, 15, 42},
}
},
{
"NHLH1_HOXD8_TGAGAA40NGCG_YZIII_NCASCTGNNNNNNNNYAATTRN_1_3",
22,
{
{6, 5, 30, 4, 14, 5, 6, 10, 7, 12, 8, 7, 10, 14, 7, 3, 30, 30, 7, 7, 19, 8},
{5, 30, 6, 11, 30, 4, 2, 9, 2, 8, 14, 7, 13, 4, 6, 9, 11, 2, 6, 1, 1, 8},
{8, 9, 6, 19, 8, 2, 30, 4, 9, 6, 4, 6, 4, 6, 8, 4, 11, 4, 0, 9, 11, 6},
{12, 6, 0, 5, 9, 30, 3, 8, 12, 4, 4, 9, 3, 7, 8, 21, 6, 1, 30, 30, 4, 8},
}
},
{
"NHLH1_HT-SELEX_TCTCCA40NGGA_KV_NKGNMKCAGCTGCGYCMN_2_4",
18,
{
{479, 555, 487, 525, 1088, 256, 1, 2716, 7, 147, 10, 6, 36, 59, 144, 455, 678, 491},
{346, 294, 174, 790, 1575, 360, 2723, 4, 327, 2559, 25, 0, 2632, 78, 1091, 2427, 1835, 1418},
{1181, 1758, 2389, 790, 129, 1995, 0, 37, 2535, 347, 15, 2719, 39, 2645, 223, 233, 178, 261},
{717, 647, 328, 619, 54, 566, 21, 0, 226, 11, 2720, 0, 220, 185, 1545, 309, 458, 553},
}
},
{
"NHLH1_TEAD4_TGCGCG40NTAG_YJII_NMNCAGCTGNNNNNNRCATWCCWN_2_3",
24,
{
{721, 1723, 493, 30, 4524, 75, 604, 102, 31, 1051, 229, 1173, 609, 377, 978, 2243, 717, 4557, 23, 1124, 197, 54, 1903, 1103},
{1945, 2600, 1509, 4581, 170, 1220, 4098, 109, 22, 1868, 757, 1841, 2912, 2522, 2288, 81, 4335, 22, 13, 33, 4397, 4345, 224, 1496},
{989, 390, 1366, 10, 79, 3771, 846, 26, 4577, 925, 2249, 765, 246, 508, 356, 2308, 217, 64, 9, 205, 215, 22, 886, 1038},
{930, 209, 1217, 15, 178, 949, 49, 4573, 24, 741, 1350, 806, 818, 1177, 964, 52, 21, 7, 4571, 3390, 203, 690, 2109, 948},
}
},
{
"NKX2-3_Methyl-HT-SELEX_TGGTTT40NTTA_KV_NTCGTTGAN_1_3",
9,
{
{166, 337, 31, 116, 72, 0, 382, 569, 70},
{167, 13, 569, 32, 0, 17, 146, 121, 217},
{176, 419, 219, 569, 19, 0, 569, 0, 230},
{60, 569, 71, 0, 569, 569, 0, 290, 52},
}
},
{
"NKX2-3_TEAD4_TTCTCC40NTCTC_YJII_CACTTAACATTCC_2_3",
13,
{
{59, 458, 177, 30, 30, 453, 468, 181, 478, 39, 214, 78, 89},
{420, 56, 442, 24, 101, 124, 40, 446, 56, 54, 37, 460, 440},
{18, 80, 23, 84, 4, 153, 103, 63, 73, 16, 108, 97, 41},
{252, 87, 34, 486, 473, 77, 58, 27, 40, 484, 448, 93, 213},
}
},
{
"NKX2-3_TGIF2LX_TACGTA40NATC_YVII_NCCACTTGACAN_1_3",
12,
{
{81, 186, 49, 304, 55, 25, 13, 64, 304, 35, 304, 36},
{109, 304, 304, 83, 304, 50, 20, 36, 9, 304, 60, 120},
{55, 148, 28, 30, 28, 26, 0, 304, 8, 37, 96, 89},
{59, 93, 82, 91, 37, 304, 304, 17, 114, 19, 52, 59},
}
},
{
"NKX2-4_TBX4_TCCAGC40NGGC_YWII_AGGTGTNAAGTG_1_3",
12,
{
{115, 35, 15, 11, 6, 20, 13, 115, 115, 31, 39, 60},
{23, 44, 12, 21, 14, 16, 30, 5, 11, 22, 16, 26},
{57, 115, 115, 14, 115, 11, 47, 27, 54, 115, 27, 115},
{32, 24, 12, 115, 14, 115, 25, 5, 22, 31, 115, 23},
}
},
{
"NKX2-8_HT-SELEX_TGTTGC20NGTG_AE_NCACTTNAN_1_4",
9,
{
{1942, 70, 8562, 14, 0, 23, 1738, 8562, 3194},
{3529, 8562, 595, 8562, 91, 3197, 2267, 908, 1964},
{2843, 0, 0, 0, 0, 0, 4286, 696, 2593},
{249, 2155, 516, 110, 8562, 8562, 271, 2158, 811},
}
},
{
"NKX2-8_Methyl-HT-SELEX_TAACGT40NGAT_KW_NATGTCGTTAYTGN_2_3",
14,
{
{176, 1592, 120, 147, 6, 5, 5, 0, 0, 1614, 23, 79, 83, 270},
{249, 18, 94, 15, 1, 1766, 8, 2, 9, 18, 829, 239, 50, 1299},
{1221, 302, 0, 1740, 0, 32, 1777, 0, 0, 179, 34, 59, 1727, 83},
{131, 71, 1762, 0, 1772, 0, 0, 1779, 1777, 16, 948, 1615, 51, 126},
}
},
{
"NKX3-1_HT-SELEX_TTTGAG40NATT_KV_NCCACTTAAN_1_3",
10,
{
{3467, 2166, 76, 10365, 95, 0, 0, 10365, 10365, 1465},
{2821, 10365, 10365, 53, 10365, 0, 1109, 1261, 5971, 4964},
{2329, 3421, 0, 10, 0, 0, 0, 631, 5572, 2370},
{1747, 992, 922, 262, 5, 10365, 10365, 1298, 4053, 1566},
}
},
{
"NR1I2_HT-SELEX_TACTGG40NGGA_KR_AGTTCRNNNRGTTCA_1_4b2",
15,
{
{260, 0, 0, 2, 4, 186, 57, 37, 44, 170, 0, 0, 23, 5, 260},
{10, 9, 1, 17, 260, 5, 68, 68, 67, 6, 4, 0, 38, 260, 19},
{128, 260, 124, 134, 10, 74, 42, 71, 126, 90, 260, 117, 109, 5, 132},
{2, 0, 260, 260, 46, 0, 93, 84, 23, 3, 6, 260, 260, 51, 12},
}
},
{
"NR1I3_HT-SELEX_TGGCCA40NTTC_KAF_NTGAACTWW_1_3",
9,
{
{23587, 162, 6626, 48424, 48424, 0, 0, 14101, 11057},
{4558, 11168, 100, 2613, 2972, 48424, 1870, 15443, 8163},
{13053, 0, 48424, 342, 0, 0, 0, 3267, 4479},
{7226, 48424, 0, 791, 0, 0, 48424, 34323, 37367},
}
},
{
"NR1I3_HT-SELEX_TTTAGC40NGAC_KL_AGTTCANNNNAGTTCA_1_3b1",
16,
{
{248, 5, 8, 74, 12, 248, 46, 57, 70, 70, 248, 0, 12, 61, 26, 248},
{16, 17, 0, 55, 248, 12, 75, 63, 46, 41, 23, 7, 1, 42, 248, 30},
{92, 248, 127, 158, 34, 174, 57, 91, 61, 64, 99, 248, 92, 101, 24, 183},
{11, 5, 248, 248, 94, 30, 70, 36, 70, 72, 2, 4, 248, 248, 81, 30},
}
},
{
"NR1I3_Methyl-HT-SELEX_TGGGCT40NGTT_KAF_NYGAACTWW_1_3",
9,
{
{6810, 0, 616, 17891, 17891, 0, 0, 5993, 3874},
{2673, 11103, 0, 22, 117, 17891, 396, 5464, 2898},
{4552, 0, 17891, 0, 0, 0, 0, 938, 1258},
{3855, 6788, 0, 0, 0, 0, 17891, 11898, 14017},
}
},
{
"NR2C1_FOXD2_TTACCG40NATC_YWI_NTGACCYNNNNNNRYAAACAN_1_3",
21,
{
{513, 44, 327, 2040, 165, 267, 70, 42, 447, 303, 697, 1531, 972, 1187, 124, 2040, 2040, 2040, 11, 2040, 761},
{245, 189, 131, 118, 2040, 2040, 1139, 1206, 356, 696, 32, 4, 403, 33, 785, 159, 148, 3, 2040, 69, 433},
{545, 13, 2040, 27, 7, 17, 30, 153, 968, 114, 0, 473, 213, 852, 1, 0, 0, 28, 2, 159, 256},
{737, 2040, 34, 39, 14, 73, 900, 639, 268, 927, 1311, 33, 451, 15, 1255, 144, 21, 24, 172, 146, 589},
}
},
{
"NR2C1_HT-SELEX_TATTCA40NAGT_KT_NRGGTCRYGACCYN_1_4",
14,
{
{107, 220, 21, 46, 70, 26, 252, 0, 39, 389, 141, 96, 30, 61},
{100, 35, 32, 36, 32, 389, 0, 156, 49, 131, 389, 389, 188, 126},
{129, 170, 389, 389, 46, 64, 138, 0, 389, 29, 17, 46, 27, 88},
{53, 26, 130, 140, 389, 94, 9, 233, 24, 41, 17, 0, 201, 115},
}
},
{
"NR2C1_HT-SELEX_TATTCA40NAGT_KT_NRRGGTCAN_1_4",
9,
{
{2552, 4035, 4866, 0, 0, 0, 0, 9622, 2298},
{2848, 1225, 227, 0, 0, 0, 9622, 0, 2786},
{1997, 5587, 4756, 9622, 9622, 271, 321, 1716, 2039},
{2225, 1316, 55, 297, 0, 9622, 0, 0, 2499},
}
},
{
"NR2C2_HT-SELEX_40NATTAATTATTA_KAI_NRGGTCAN_1_3b0",
8,
{
{6236, 10232, 0, 0, 0, 0, 18628, 5065},
{3111, 719, 236, 0, 0, 18628, 0, 4757},
{6420, 8395, 18628, 18628, 1588, 1643, 6639, 3684},
{2861, 0, 1341, 4790, 18628, 4406, 0, 5122},
}
},
{
"NR2C2_HT-SELEX_TCGACT20NCAT_Z_RRGGTCAAAGGTCA_2_3",
14,
{
{3910, 5089, 169, 170, 57, 96, 9723, 9037, 9604, 52, 54, 11, 188, 9604},
{2113, 194, 43, 53, 222, 10935, 6, 198, 4, 1, 8, 142, 10995, 148},
{5352, 4956, 11449, 10535, 734, 834, 405, 1376, 1365, 11817, 10851, 811, 700, 1810},
{1410, 62, 463, 2299, 9359, 2011, 10, 1038, 7, 96, 2556, 8999, 2137, 105},
}
},
{
"NR2E1_HT-SELEX_TAACAA20NACA_W_AAAAGTCAA_1_4",
9,
{
{1118, 1118, 1118, 1118, 40, 0, 11, 1118, 1118},
{244, 89, 1, 0, 0, 58, 1118, 0, 131},
{191, 448, 101, 74, 1118, 0, 12, 0, 117},
{401, 369, 19, 5, 8, 1118, 112, 0, 247},
}
},
{
"NR2E1_HT-SELEX_TAACAA20NACA_W_RAGTCAANAAGTCA_1_4",
14,
{
{125, 155, 55, 0, 4, 155, 155, 53, 155, 155, 23, 5, 0, 155},
{22, 20, 9, 30, 155, 0, 25, 9, 0, 8, 4, 36, 155, 0},
{31, 38, 155, 15, 10, 9, 25, 31, 6, 21, 155, 0, 9, 17},
{13, 21, 8, 155, 17, 0, 38, 63, 26, 5, 0, 155, 29, 0},
}
},
{
"NR2F1_HT-SELEX_TCTAAG40NTTA_KO_NRGGTCRNTGACCYN_1_2",
15,
{
{1042, 1685, 114, 128, 102, 61, 1793, 568, 113, 296, 2913, 192, 115, 51, 276},
{328, 99, 94, 51, 222, 2913, 148, 805, 123, 153, 246, 2913, 2913, 1108, 1108},
{1215, 1228, 2913, 2913, 482, 300, 1120, 823, 159, 2913, 141, 17, 70, 50, 400},
{328, 65, 244, 236, 2913, 372, 80, 717, 2913, 27, 35, 77, 42, 1806, 1129},
}
},
{
"NR2F1_HT-SELEX_TCTGAC30NAGG_AI_RRGGTCANNNGGTCAN_1_4",
16,
{
{3577, 4397, 100, 61, 88, 49, 8327, 5738, 4579, 6760, 28, 50, 15, 46, 8327, 3077},
{1012, 56, 90, 27, 90, 8327, 64, 790, 241, 33, 55, 37, 114, 8327, 39, 2051},
{4750, 3930, 8327, 8327, 238, 165, 479, 587, 2431, 1508, 8327, 8327, 195, 144, 573, 1332},
{734, 100, 146, 206, 8327, 472, 73, 1212, 1076, 26, 48, 164, 8327, 499, 64, 1867},
}
},
{
"NR4A1_HOXA2_TGAACA40NAAT_YJI_NAAAGGTTAATKRN_1_3",
14,
{
{183, 984, 984, 984, 29, 8, 20, 3, 984, 984, 85, 37, 658, 165},
{152, 26, 0, 6, 19, 7, 131, 568, 5, 32, 71, 100, 56, 338},
{267, 159, 32, 30, 984, 984, 227, 3, 41, 28, 139, 370, 326, 351},
{381, 168, 136, 17, 135, 23, 984, 984, 11, 65, 984, 614, 179, 129},
}
},
{
"NR4A1_HT-SELEX_TAGGCC40NTAT_KQ_NAAAGGTCAN_1_4",
10,
{
{2876, 18991, 18991, 18991, 0, 0, 0, 0, 18991, 5233},
{3284, 0, 0, 0, 0, 0, 0, 18991, 0, 6658},
{4042, 0, 0, 0, 18991, 18991, 0, 0, 728, 2503},
{8789, 502, 0, 0, 824, 0, 18991, 0, 8, 4597},
}
},
{
"NR4A2_HT-SELEX_TCATTG20NTTA_W_AGGTCANNNNNTGACCT_2_4",
17,
{
{4986, 18, 60, 38, 6, 4761, 2540, 1840, 1453, 1118, 1661, 35, 502, 4450, 74, 1055, 4},
{5, 6, 5, 180, 5549, 6, 1534, 1280, 1958, 1398, 780, 325, 50, 374, 5349, 4540, 15},
{21, 7056, 7657, 487, 41, 334, 572, 1670, 1284, 1798, 2189, 12, 6657, 150, 0, 3, 0},
{0, 1018, 74, 6924, 339, 12, 1128, 1445, 1521, 2221, 1859, 6662, 4, 0, 81, 21, 7236},
}
},
{
"NR4A2_HT-SELEX_TCATTG20NTTA_W_TGACCTTTAAAGGTCA_2_4",
16,
{
{4, 38, 622, 12, 137, 0, 7, 0, 620, 645, 655, 8, 11, 39, 0, 592},
{50, 5, 32, 743, 670, 4, 4, 29, 0, 0, 0, 2, 0, 29, 707, 4},
{10, 997, 35, 0, 0, 5, 0, 0, 33, 0, 2, 914, 980, 42, 10, 109},
{1030, 1, 0, 5, 2, 940, 952, 922, 3, 10, 0, 179, 6, 957, 50, 3},
}
},
{
"NR5A2_HT-SELEX_TGCTCA40NCTG_KR_NCAAGGTCRNGACCTTGN_2_3",
18,
{
{64, 56, 1059, 1051, 29, 24, 108, 18, 654, 24, 57, 924, 6, 32, 37, 28, 31, 645},
{201, 925, 21, 20, 51, 8, 253, 1031, 0, 300, 29, 71, 1061, 1050, 43, 75, 260, 61},
{100, 255, 45, 15, 1050, 1064, 47, 11, 414, 12, 1043, 252, 20, 52, 34, 47, 894, 282},
{703, 22, 13, 27, 32, 5, 912, 67, 0, 732, 32, 106, 35, 27, 1051, 1050, 91, 79},
}
},
{
"NR5A2_HT-SELEX_TGCTCA40NCTG_KR_YGACCTTGNNNCAAGGTCR_2_3",
19,
{
{141, 778, 4547, 7, 24, 37, 52, 284, 2532, 1204, 586, 456, 5234, 5365, 7, 7, 868, 28, 3944},
{1466, 53, 186, 5426, 5414, 121, 559, 1452, 690, 1569, 1681, 4685, 21, 43, 0, 6, 1473, 5089, 40},
{61, 5122, 1483, 1, 4, 33, 17, 4772, 1599, 1528, 717, 1552, 568, 110, 5421, 5419, 184, 43, 1429},
{3909, 26, 822, 4, 9, 5373, 5284, 395, 605, 1125, 2442, 319, 63, 33, 25, 5, 4555, 842, 157},
}
},
{
"NR6A1_HT-SELEX_TTGATG40NATC_KT_NTCAAGKTCAAGKTCAN_1_3",
17,
{
{171, 255, 124, 896, 896, 13, 19, 1, 7, 896, 896, 21, 29, 91, 39, 896, 282},
{197, 473, 896, 4, 91, 9, 12, 74, 896, 0, 96, 15, 11, 185, 896, 20, 177},
{313, 348, 342, 44, 72, 896, 443, 26, 29, 2, 35, 896, 524, 355, 109, 359, 207},
{216, 896, 132, 11, 51, 62, 453, 896, 40, 14, 65, 62, 373, 896, 254, 41, 230},
}
},
{
"NRF1_HT-SELEX_TAGCGA20NCG_AC_YGCGCATGCGCN_1_2",
12,
{
{41, 987, 35, 59, 1, 2831, 21, 0, 5, 3, 8, 1301},
{1024, 6, 2831, 5, 2831, 43, 121, 4, 2831, 40, 2831, 497},
{26, 2831, 9, 2831, 0, 64, 46, 2831, 4, 2831, 12, 446},
{1807, 0, 2, 4, 1, 20, 2831, 2, 48, 64, 657, 587},
}
},
{
"NRL_FLI1_TTTCTT40NTTTA_YYIII_NRMCGGAWRNNNGTCAGCAN_2_3",
20,
{
{989, 2279, 1135, 1620, 61, 47, 3679, 2017, 2155, 77, 881, 587, 697, 104, 485, 3594, 193, 142, 3231, 1411},
{601, 211, 2316, 2912, 75, 118, 59, 426, 51, 388, 1888, 2328, 167, 131, 3566, 185, 137, 3651, 204, 920},
{1274, 1294, 561, 98, 3679, 3676, 170, 86, 1152, 314, 746, 577, 3470, 178, 184, 284, 3515, 327, 691, 586},
{823, 340, 203, 100, 30, 252, 29, 1486, 682, 2907, 172, 194, 131, 3665, 173, 217, 505, 215, 318, 769},
}
},
{
"NRL_NFATC1_TTCTAA40NAAT_YADI_WWWNYGCTGAYGGAAHN_2_3",
17,
{
{414, 366, 296, 154, 88, 74, 194, 105, 133, 813, 7, 2, 9, 815, 814, 520, 312},
{107, 77, 118, 237, 285, 85, 761, 122, 52, 21, 548, 3, 14, 29, 7, 179, 157},
{309, 183, 169, 196, 45, 806, 60, 77, 774, 49, 23, 828, 826, 34, 62, 60, 219},
{290, 384, 441, 240, 488, 32, 116, 788, 126, 37, 272, 0, 3, 26, 13, 116, 139},
}
},
{
"OLIG2_EVX2_TGGCCG40NCTTT_YZIIII_NTAATTANNNNNCATATGN_1_3",
19,
{
{217, 48, 1911, 1911, 9, 29, 1911, 596, 232, 632, 1134, 625, 315, 1911, 34, 1911, 97, 9, 19},
{615, 442, 1151, 42, 10, 254, 2, 210, 636, 187, 186, 905, 1911, 10, 38, 81, 196, 21, 482},
{904, 19, 167, 20, 11, 27, 37, 773, 416, 530, 341, 341, 35, 152, 57, 63, 2, 1911, 695},
{175, 1911, 45, 12, 1911, 1911, 57, 332, 627, 562, 249, 40, 25, 151, 1911, 43, 1911, 358, 715},
}
},
{
"OLIG2_FOXA1_TGGCCG40NCTTT_YWII_NRYAAAYANNNNNCATATGN_1_3",
20,
{
{61, 34, 0, 129, 129, 129, 2, 129, 81, 73, 44, 97, 63, 23, 129, 6, 129, 12, 0, 5},
{12, 0, 40, 26, 15, 4, 80, 11, 18, 12, 23, 20, 36, 129, 1, 5, 9, 15, 2, 15},
{15, 95, 4, 16, 8, 8, 4, 22, 16, 23, 36, 10, 22, 5, 20, 9, 2, 2, 129, 50},
{41, 14, 90, 6, 28, 12, 49, 17, 15, 21, 26, 2, 8, 0, 4, 129, 0, 129, 33, 59},
}
},
{
"OLIG2_HOXB5_TCTAAA40NCGC_YVIII_NCATATGNNNNNNYMATTAN_1_3",
20,
{
{864, 109, 1777, 3, 1777, 69, 1, 65, 96, 624, 637, 625, 190, 100, 973, 1777, 9, 42, 1777, 772},
{628, 1777, 3, 8, 61, 320, 6, 320, 86, 298, 379, 505, 524, 936, 805, 34, 17, 72, 26, 199},
{282, 6, 93, 22, 19, 2, 1777, 856, 57, 32, 170, 364, 919, 289, 247, 90, 0, 51, 40, 557},
{3, 3, 51, 1777, 4, 1777, 292, 536, 1538, 824, 591, 283, 144, 841, 43, 4, 1777, 1777, 161, 248},
}
},
{
"OLIG2_IRF8_TGGCCG40NCTTT_YQIIII_NYGAAANYGAAACYNNNNNCATATGN_2_3",
26,
{
{113, 23, 26, 760, 754, 730, 150, 2, 30, 778, 778, 772, 110, 29, 129, 226, 194, 532, 232, 35, 739, 0, 705, 33, 0, 15},
{140, 644, 3, 56, 26, 6, 143, 307, 3, 3, 0, 14, 724, 101, 293, 105, 143, 23, 450, 773, 29, 9, 176, 36, 3, 287},
{50, 66, 778, 32, 11, 0, 439, 0, 778, 5, 0, 5, 86, 0, 208, 397, 131, 5, 84, 2, 51, 15, 3, 2, 746, 221},
{475, 117, 17, 32, 80, 89, 45, 471, 0, 2, 159, 38, 38, 653, 147, 50, 310, 218, 12, 5, 53, 778, 2, 776, 81, 254},
}
},
{
"OLIG2_RUNX2_TGGCCG40NCTTT_YII_NWACCGCNNNNCATATGN_1_3",
18,
{
{13, 20, 30, 0, 0, 8, 17, 14, 13, 20, 17, 2, 30, 2, 30, 0, 0, 0},
{4, 6, 4, 30, 30, 5, 30, 2, 4, 4, 10, 30, 0, 1, 5, 4, 1, 11},
{3, 0, 13, 7, 2, 30, 10, 4, 5, 1, 1, 0, 10, 2, 1, 2, 30, 10},
{10, 10, 5, 9, 6, 4, 23, 10, 8, 4, 2, 2, 2, 30, 4, 30, 4, 10},
}
},
{
"OLIG2_TEAD4_TGGCCG40NCTTT_YJII_NCATATGNNNNNNCATTCCN_1_3",
20,
{
{286, 165, 668, 5, 668, 44, 0, 19, 89, 165, 144, 164, 365, 369, 668, 5, 322, 42, 50, 266},
{231, 668, 7, 11, 58, 100, 9, 167, 152, 178, 198, 204, 24, 668, 9, 17, 7, 668, 668, 32},
{127, 0, 88, 62, 11, 11, 668, 296, 61, 106, 108, 86, 252, 52, 17, 2, 88, 64, 20, 145},
{24, 4, 26, 668, 4, 668, 164, 186, 366, 218, 217, 213, 26, 11, 5, 668, 668, 20, 167, 225},
}
},
{
"OLIG3_ONECUT1_TCTACC40NTAG_YJII_NATCGATNNNNNNCATATGN_2_3",
20,
{
{1590, 3164, 7, 24, 423, 3236, 130, 2260, 1637, 2348, 2048, 2649, 103, 819, 3149, 267, 3222, 181, 102, 90},
{168, 4, 99, 3213, 18, 12, 66, 568, 151, 244, 763, 214, 1662, 2616, 138, 371, 419, 415, 221, 1596},
{1118, 130, 0, 0, 3058, 26, 9, 100, 571, 437, 248, 216, 1296, 508, 452, 266, 302, 167, 3208, 1262},
{369, 42, 3243, 148, 12, 0, 3178, 316, 886, 215, 186, 165, 184, 420, 283, 3179, 283, 3190, 409, 296},
}
},
{
"ONECUT1_HT-SELEX_TAGCTC20NTCT_Y_NNAAAATCRATAWN_1_3",
14,
{
{3403, 4130, 7908, 7908, 7908, 7908, 12, 18, 3718, 7908, 7, 7908, 5211, 2667},
{1375, 713, 824, 468, 24, 10, 10, 7908, 13, 7, 4, 187, 1858, 1532},
{1936, 1874, 1288, 275, 392, 24, 7, 9, 4190, 2, 0, 358, 819, 901},
{1194, 1191, 1872, 2265, 27, 15, 7908, 3, 2, 26, 7908, 811, 2697, 2808},
}
},
{
"ONECUT2_FOXD2_TGGCCG40NGCT_YWI_NATCGATNNNRYAAACAN_1_3",
18,
{
{102, 194, 9, 8, 68, 194, 16, 53, 119, 83, 96, 43, 194, 194, 194, 18, 194, 58},
{11, 22, 10, 194, 9, 11, 21, 15, 13, 44, 13, 73, 53, 26, 13, 194, 43, 53},
{63, 71, 6, 11, 194, 25, 2, 6, 53, 31, 98, 7, 16, 21, 40, 20, 49, 30},
{19, 21, 194, 28, 9, 21, 194, 120, 9, 36, 21, 121, 37, 33, 22, 50, 58, 53},
}
},
{
"ONECUT2_IRF7_TCGTTC40NATA_YAEIIII_NRAATCGAAANYN_1_3",
13,
{
{172, 618, 889, 889, 264, 29, 9, 889, 889, 889, 251, 164, 300},
{277, 126, 37, 26, 193, 889, 0, 14, 49, 98, 227, 292, 150},
{225, 271, 191, 48, 187, 41, 889, 18, 20, 51, 293, 112, 304},
{216, 99, 130, 48, 889, 7, 0, 14, 245, 120, 117, 597, 135},
}
},
{
"ONECUT2_TGIF2LX_TGGCCG40NGCT_YVII_NATYGATGACAN_1_3",
12,
{
{196, 545, 45, 29, 228, 545, 15, 162, 545, 92, 545, 95},
{36, 38, 46, 484, 49, 53, 45, 290, 70, 545, 77, 135},
{255, 114, 57, 27, 545, 59, 1, 545, 70, 91, 240, 195},
{58, 48, 545, 61, 51, 69, 545, 211, 361, 99, 102, 121},
}
},
{
"ONECUT2_TGIF2LX_TGGCCG40NGCT_YVII_NATYGATTGACAN_1_3",
13,
{
{97, 464, 52, 17, 61, 464, 30, 49, 61, 464, 61, 464, 66},
{104, 29, 28, 321, 22, 12, 55, 125, 42, 57, 464, 63, 111},
{120, 48, 19, 10, 464, 17, 21, 27, 464, 98, 51, 191, 169},
{142, 47, 464, 143, 70, 26, 464, 464, 47, 180, 97, 101, 118},
}
},
{
"ONECUT2_TGIF2LX_TGGCCG40NGCT_YVII_NMTGTCAATAAN_1_3",
12,
{
{82, 165, 106, 52, 15, 0, 348, 348, 58, 348, 348, 103},
{87, 183, 199, 3, 22, 348, 7, 64, 61, 235, 309, 90},
{90, 86, 76, 348, 0, 0, 90, 36, 50, 109, 173, 60},
{89, 108, 348, 14, 348, 4, 0, 64, 348, 122, 292, 95},
}
},
{
"OSR1_HT-SELEX_TGGAGA40NCCA_KS_NGCTACYGTN_1_3",
10,
{
{1028, 448, 0, 4, 4890, 10, 0, 62, 407, 1102},
{1302, 235, 4890, 99, 83, 4890, 2103, 4, 612, 545},
{717, 4890, 0, 0, 38, 0, 5, 4890, 504, 1512},
{1843, 17, 18, 4890, 444, 0, 2787, 24, 4890, 1731},
}
},
{
"OTX1_ELF1_TTTATT40NGCTG_YADIIII_NAMSMGGAAGKATTAN_1_3",
16,
{
{17, 51, 22, 5, 17, 0, 3, 51, 51, 4, 2, 51, 5, 13, 51, 9},
{10, 4, 28, 36, 33, 5, 0, 4, 0, 0, 1, 7, 3, 8, 5, 9},
{10, 15, 10, 15, 1, 51, 51, 1, 0, 51, 30, 13, 3, 5, 13, 17},
{14, 10, 22, 4, 1, 0, 2, 3, 2, 0, 21, 6, 51, 51, 1, 16},
}
},
{
"OTX1_FOXD2_TTGCGA40NGTA_YWI_NTAATCCNNNNNRYAAACAN_1_3",
20,
{
{157, 54, 510, 510, 31, 48, 54, 82, 77, 182, 413, 237, 269, 31, 510, 510, 510, 3, 510, 181},
{147, 22, 6, 7, 24, 510, 510, 229, 111, 16, 15, 114, 40, 186, 77, 29, 2, 510, 13, 132},
{68, 8, 30, 5, 114, 45, 47, 115, 14, 1, 63, 61, 241, 2, 2, 2, 11, 4, 38, 54},
{138, 510, 44, 4, 510, 50, 138, 83, 309, 312, 19, 98, 14, 324, 35, 12, 10, 26, 71, 144},
}
},
{
"OTX1_HT-SELEX_TGATAA20NGA_Y_NNTAATCCGATTANN_1_3",
15,
{
{245, 418, 68, 1522, 1522, 64, 28, 30, 7, 1522, 6, 87, 1522, 534, 396},
{418, 366, 58, 7, 1, 43, 1522, 1522, 12, 731, 22, 71, 23, 327, 523},
{517, 268, 8, 34, 4, 347, 112, 0, 1522, 42, 2, 8, 60, 257, 322},
{343, 471, 1522, 26, 0, 1522, 0, 33, 237, 61, 1522, 1522, 130, 404, 280},
}
},
{
"OTX1_ONECUT1_TTGCGA40NGTA_YJII_ATCGATNNGGATTA_1_3",
14,
{
{202, 8, 5, 94, 202, 25, 65, 65, 98, 99, 202, 31, 66, 202},
{11, 11, 202, 14, 5, 10, 48, 53, 94, 92, 72, 26, 74, 28},
{51, 12, 17, 202, 14, 11, 56, 39, 202, 202, 80, 23, 39, 90},
{12, 202, 37, 10, 8, 202, 33, 44, 46, 96, 38, 202, 202, 80},
}
},
{
"OTX1_SOX11_TTTATT40NGCTG_YUIII_NACAAWGGATTAN_1_3",
13,
{
{925, 2225, 180, 2225, 2225, 1402, 474, 159, 2225, 159, 394, 2225, 800},
{517, 71, 2225, 61, 79, 251, 39, 263, 434, 191, 251, 89, 381},
{403, 139, 175, 93, 109, 140, 2225, 2225, 148, 122, 189, 168, 389},
{380, 179, 402, 194, 74, 822, 77, 140, 128, 2225, 2225, 286, 655},
}
},
{
"OTX1_TEAD4_TTTATT40NGCTG_YJII_TAATCNNCATTCC_1_3",
13,
{
{111, 388, 388, 111, 91, 53, 128, 178, 388, 34, 225, 59, 64},
{71, 48, 92, 88, 388, 188, 23, 388, 20, 17, 23, 388, 388},
{27, 86, 47, 151, 80, 38, 218, 53, 31, 11, 62, 60, 29},
{388, 168, 132, 388, 243, 108, 19, 23, 24, 388, 388, 52, 157},
}
},
{
"OVOL1_HT-SELEX_TGCTGG40NGCC_KX_NRWACCGTTATNYN_1_3",
14,
{
{6192, 9556, 8031, 15006, 0, 0, 1, 0, 0, 15006, 951, 3355, 1613, 2923},
{2530, 505, 793, 389, 15006, 15006, 0, 0, 0, 9, 5767, 3695, 6591, 3936},
{3015, 5450, 3334, 0, 0, 0, 15006, 4, 0, 0, 2465, 3415, 522, 4872},
{3269, 4724, 6974, 2100, 0, 0, 4, 15006, 15006, 0, 15006, 4541, 8415, 3275},
}
},
{
"PAX1_ELK3_TATAGC40NGAC_YAFI_NRCCGGAASYACGCWYSANYKN_2_3",
22,
{
{374, 831, 155, 114, 9, 3, 1259, 1234, 86, 32, 1174, 56, 67, 29, 641, 35, 63, 1212, 203, 155, 179, 482},
{374, 174, 1193, 1253, 13, 10, 13, 8, 574, 377, 48, 1136, 19, 1186, 95, 349, 396, 54, 412, 282, 47, 428},
{301, 384, 159, 12, 1262, 1275, 19, 44, 676, 32, 203, 38, 1243, 317, 143, 10, 844, 270, 336, 92, 803, 339},
{225, 209, 126, 2, 2, 10, 9, 212, 111, 866, 82, 247, 9, 6, 552, 923, 63, 17, 324, 920, 409, 25},
}
},
{
"PAX1_FOXD2_TATAGC40NGAC_YWI_NTGTTTRYNNNGTCACGSNYNRNYKN_2_3",
26,
{
{2717, 1570, 835, 159, 294, 746, 5101, 82, 1860, 6, 7739, 17, 913, 460, 8806, 293, 551, 62, 2819, 396, 455, 6250, 2115, 1005, 1971, 3441},
{858, 889, 56, 555, 20, 6, 24, 3779, 496, 1549, 21, 5, 456, 8174, 947, 8275, 27, 6444, 1079, 2860, 3092, 251, 1935, 1770, 399, 3249},
{2157, 412, 8898, 11, 496, 1079, 4068, 158, 1153, 10, 235, 9187, 75, 298, 693, 88, 8919, 2686, 670, 147, 4510, 2792, 2411, 673, 6048, 2266},
{3511, 7810, 36, 9047, 9067, 8962, 1422, 5381, 5736, 7679, 1248, 180, 8888, 4254, 956, 2335, 39, 209, 4677, 6247, 1187, 212, 2783, 7121, 2485, 288},
}
},
{
"PAX1_HOXA2_TATAGC40NGAC_YJI_NYMATTAGTCACGSN_1_3",
15,
{
{160, 89, 386, 695, 8, 23, 695, 100, 131, 166, 695, 68, 103, 23, 174},
{164, 273, 309, 32, 11, 108, 65, 44, 76, 695, 31, 695, 31, 401, 128},
{238, 94, 96, 93, 18, 29, 60, 695, 68, 65, 65, 15, 695, 294, 78},
{133, 422, 66, 35, 695, 695, 98, 44, 695, 329, 58, 301, 19, 46, 315},
}
},
{
"PAX1_ISX_TATAGC40NGAC_YUIIII_NYAATTRGTCAYGSNYNRN_1_3",
19,
{
{36, 39, 176, 176, 8, 33, 91, 24, 57, 34, 176, 8, 24, 6, 55, 25, 22, 131, 28},
{47, 83, 82, 18, 26, 56, 52, 18, 39, 176, 13, 126, 13, 101, 28, 68, 52, 26, 38},
{49, 16, 57, 20, 16, 25, 85, 176, 27, 20, 18, 5, 176, 76, 22, 13, 74, 46, 42},
{44, 93, 71, 16, 176, 176, 34, 18, 176, 71, 9, 50, 6, 9, 71, 109, 28, 21, 68},
}
},
{
"PAX1_MSX2_TCCTGC40NTCG_YSIIII_NYAATTACAYGSNYMATTRN_2_3",
20,
{
{277, 241, 1366, 1469, 10, 214, 1387, 290, 1388, 68, 175, 92, 331, 111, 703, 1442, 168, 99, 926, 533},
{537, 924, 374, 174, 72, 316, 65, 1379, 162, 1029, 90, 1045, 549, 637, 767, 67, 231, 242, 29, 584},
{447, 166, 328, 60, 16, 212, 124, 171, 271, 46, 1459, 450, 228, 21, 288, 363, 220, 91, 523, 348},
{261, 531, 235, 65, 1507, 1377, 695, 582, 138, 475, 52, 54, 413, 860, 124, 38, 1444, 1442, 448, 56},
}
},
{
"PAX1_TBX21_TATAGC40NGAC_YYI_NTNACACCTTCACGCWYSRNYN_2_3",
22,
{
{665, 247, 934, 2592, 5, 2807, 37, 121, 37, 416, 263, 2802, 95, 232, 42, 1065, 259, 206, 1947, 770, 358, 649},
{465, 882, 1214, 236, 2892, 37, 2887, 2781, 42, 216, 2686, 295, 2739, 63, 2691, 581, 1003, 1452, 180, 850, 744, 57},
{649, 89, 528, 739, 0, 401, 74, 216, 322, 110, 31, 184, 31, 2829, 881, 407, 57, 1334, 876, 612, 285, 1377},
{1119, 2565, 221, 412, 26, 48, 5, 321, 2834, 2765, 1156, 153, 697, 42, 53, 1568, 1810, 326, 74, 665, 2021, 813},
}
},
{
"PAX1_TBX6_TATAGC40NGAC_YAAII_NAGGTGTYRNNGCGTGACN_2_3",
19,
{
{684, 2365, 227, 0, 10, 66, 337, 35, 1279, 1134, 1339, 11, 12, 391, 65, 924, 2202, 750, 358},
{333, 70, 68, 13, 635, 1, 333, 761, 234, 52, 207, 1034, 2442, 24, 74, 141, 102, 2181, 530},
{751, 279, 2402, 2467, 10, 2466, 227, 100, 1104, 1068, 231, 2169, 13, 2312, 131, 2308, 380, 113, 1295},
{701, 252, 41, 39, 2290, 12, 2308, 1674, 53, 215, 692, 42, 323, 13, 2432, 181, 618, 188, 287},
}
},
{
"PAX1_VSX2_TATAGC40NGAC_YLIIII_NGCTAATTNCACGSNYNRNNK_2_3",
21,
{
{1206, 272, 69, 56, 3282, 3250, 0, 218, 1663, 545, 3095, 79, 517, 83, 1398, 194, 125, 2131, 775, 318, 358},
{34, 257, 3212, 423, 118, 69, 44, 100, 15, 2849, 327, 2725, 78, 2125, 479, 1069, 900, 190, 882, 909, 47},
{1580, 3256, 159, 25, 23, 24, 13, 602, 35, 39, 451, 74, 3007, 1177, 210, 66, 1743, 1171, 623, 426, 1931},
{489, 97, 123, 3232, 48, 46, 3304, 2967, 1596, 900, 281, 962, 121, 63, 1221, 2206, 540, 167, 1029, 1655, 1336},
}
},
{
"PAX2_GATA4_TTGCTG40NCTA_YII_NGATAGTYACGSNYNRNYRN_1_3",
20,
{
{85, 10, 216, 9, 216, 9, 39, 22, 216, 10, 32, 10, 73, 27, 14, 138, 62, 20, 88, 86},
{59, 12, 18, 18, 77, 4, 19, 146, 87, 216, 6, 153, 14, 83, 75, 12, 51, 72, 11, 70},
{7, 216, 19, 5, 37, 216, 9, 11, 27, 4, 216, 63, 26, 9, 89, 78, 50, 22, 128, 56},
{66, 2, 23, 216, 65, 15, 216, 71, 53, 67, 0, 5, 103, 134, 38, 9, 54, 145, 36, 6},
}
},
{
"PAX2_HOXA2_TTGCTG40NCTA_YJI_NYMATTAGTCAYGSNYNRNYN_1_3",
21,
{
{98, 86, 220, 365, 3, 9, 365, 14, 79, 113, 365, 26, 53, 21, 118, 50, 32, 219, 75, 35, 129},
{77, 149, 145, 39, 12, 63, 49, 10, 36, 365, 7, 267, 13, 223, 39, 123, 153, 17, 81, 105, 19},
{129, 63, 80, 73, 9, 6, 20, 365, 32, 55, 40, 5, 365, 142, 54, 17, 129, 146, 76, 58, 152},
{61, 216, 61, 26, 365, 365, 53, 19, 365, 201, 52, 98, 10, 19, 155, 242, 50, 9, 133, 260, 64},
}
},
{
"PAX2_RUNX2_TAAACT40NTGA_YII_NGTTCCGCTCCANTGNNYN_1_3",
19,
{
{9, 1, 54, 3, 71, 7, 10, 1, 77, 3, 3, 135, 11, 9, 53, 45, 42, 11, 58},
{81, 16, 33, 40, 135, 135, 3, 135, 17, 135, 135, 0, 60, 60, 6, 50, 22, 109, 31},
{19, 135, 1, 14, 30, 1, 135, 41, 31, 1, 32, 75, 27, 7, 135, 34, 52, 28, 8},
{26, 50, 135, 135, 27, 21, 0, 1, 135, 176, 23, 0, 36, 135, 4, 6, 20, 25, 38},
}
},
{
"PAX2_TBX4_TTGCTG40NCTA_YWII_NACACCTNCACGCN_1_3",
14,
{
{254, 620, 8, 620, 11, 29, 27, 71, 112, 620, 79, 301, 97, 205},
{226, 120, 620, 29, 620, 620, 41, 94, 620, 97, 620, 157, 620, 119},
{114, 121, 6, 51, 24, 31, 84, 29, 36, 156, 42, 620, 168, 51},
{27, 191, 23, 9, 4, 66, 620, 426, 191, 102, 193, 78, 129, 245},
}
},
{
"PAX2_TEAD4_TAAACT40NTGA_YJII_RCATTCYNCACGCNYN_1_3",
16,
{
{102, 85, 223, 0, 127, 7, 12, 50, 59, 223, 27, 69, 28, 70, 22, 54},
{14, 223, 6, 1, 1, 223, 136, 35, 223, 65, 223, 34, 223, 29, 118, 52},
{121, 25, 24, 0, 38, 23, 63, 38, 56, 144, 25, 223, 23, 61, 10, 55},
{7, 3, 0, 223, 223, 49, 87, 99, 112, 52, 121, 30, 120, 63, 105, 62},
}
},
{
"PAX2_VSX2_TTGCTG40NCTA_YLIIII_NGCYAATTACACGCWYNRNYRN_2_3",
22,
{
{504, 125, 58, 36, 881, 885, 0, 13, 852, 247, 871, 67, 47, 29, 644, 148, 36, 724, 35, 108, 125, 217},
{123, 220, 868, 134, 23, 43, 19, 62, 8, 882, 75, 888, 9, 861, 41, 275, 147, 41, 442, 509, 31, 542},
{220, 822, 102, 32, 33, 19, 4, 180, 11, 16, 110, 8, 888, 203, 65, 2, 602, 145, 146, 75, 766, 123},
{49, 67, 93, 760, 54, 3, 896, 895, 402, 193, 85, 208, 5, 21, 246, 619, 111, 7, 274, 325, 33, 14},
}
},
{
"PAX3_HT-SELEX_TCAAAT40NCTG_KN_NSGTCACGSNNATTAN_1_2",
16,
{
{203, 112, 1, 181, 9, 1344, 13, 161, 3, 197, 512, 1344, 50, 83, 1344, 390},
{515, 880, 2, 79, 1344, 2, 1344, 1, 836, 414, 228, 152, 43, 138, 66, 326},
{216, 464, 1344, 6, 23, 19, 2, 1344, 508, 127, 138, 353, 24, 52, 108, 363},
{411, 167, 126, 1344, 263, 2, 201, 0, 6, 606, 467, 86, 1344, 1344, 215, 266},
}
},
{
"PAX3_HT-SELEX_TCAAAT40NCTG_KN_NYRATTMGTCACGSTN_1_2",
16,
{
{153, 156, 465, 925, 22, 31, 480, 4, 78, 29, 925, 4, 108, 0, 295, 211},
{277, 601, 142, 62, 36, 102, 445, 2, 46, 925, 4, 925, 15, 434, 409, 223},
{278, 209, 459, 78, 14, 29, 151, 925, 10, 5, 24, 0, 925, 491, 139, 198},
{217, 324, 37, 111, 925, 925, 59, 12, 925, 230, 22, 179, 5, 7, 925, 293},
}
},
{
"PAX3_HT-SELEX_TTAGGG20NGGA_AL_GTCACGCNNMATTAN_1_3",
15,
{
{2, 69, 0, 2533, 0, 394, 4, 86, 640, 1688, 2533, 4, 41, 2533, 851},
{0, 12, 2533, 6, 2533, 13, 2533, 861, 267, 845, 34, 13, 68, 28, 364},
{2533, 0, 22, 6, 5, 2533, 4904, 10, 344, 516, 228, 5, 6, 42, 728},
{15, 2533, 252, 0, 253, 0, 16, 1576, 1282, 355, 460, 2533, 2533, 262, 590},
}
},
{
"PAX4_HT-SELEX_TCGGCT40NTAA_KP_NAATTANNNNNNNNTAATTN_1_4",
20,
{
{38, 130, 130, 6, 0, 130, 22, 27, 41, 30, 33, 21, 32, 19, 0, 130, 130, 7, 0, 45},
{33, 7, 0, 0, 16, 8, 36, 29, 33, 38, 36, 36, 37, 55, 18, 0, 3, 0, 24, 19},
{23, 17, 3, 6, 7, 3, 51, 44, 37, 29, 24, 39, 45, 24, 3, 0, 5, 0, 18, 34},
{36, 5, 0, 130, 130, 0, 21, 31, 19, 33, 37, 34, 15, 32, 130, 0, 12, 130, 130, 31},
}
},
{
"PAX4_HT-SELEX_TCGGCT40NTAA_KP_NATTTCACGCWTSANYGNNYN_1_4",
21,
{
{12, 61, 8, 11, 23, 17, 61, 0, 7, 0, 32, 2, 7, 61, 23, 8, 17, 14, 18, 4, 24},
{21, 9, 16, 13, 0, 61, 0, 61, 1, 61, 10, 16, 32, 3, 12, 30, 10, 26, 10, 41, 17},
{19, 16, 10, 5, 0, 0, 0, 0, 61, 14, 6, 2, 29, 26, 16, 0, 61, 9, 21, 6, 13},
{9, 6, 61, 61, 61, 25, 0, 12, 0, 2, 29, 61, 7, 6, 10, 31, 5, 12, 12, 20, 6},
}
},
{
"PAX4_HT-SELEX_TCGGCT40NTAA_KP_NTYACGCWTSANYGNNYN_1_4",
18,
{
{220, 186, 129, 1064, 0, 36, 0, 583, 54, 35, 1064, 352, 99, 249, 261, 408, 66, 398},
{262, 130, 666, 259, 1064, 7, 1064, 127, 382, 475, 7, 324, 461, 38, 651, 167, 684, 279},
{140, 175, 14, 17, 0, 1064, 189, 114, 16, 589, 390, 245, 23, 1064, 109, 378, 45, 174},
{442, 1064, 398, 4, 104, 1, 9, 481, 1064, 31, 6, 143, 603, 300, 43, 111, 380, 213},
}
},
{
"PAX4_HT-SELEX_TCGGCT40NTAA_KP_NYACGCTAATTAN_1_4",
13,
{
{41, 40, 192, 10, 32, 8, 17, 192, 192, 8, 3, 192, 67},
{12, 112, 16, 192, 0, 192, 24, 66, 0, 0, 23, 6, 22},
{15, 24, 43, 12, 192, 70, 45, 12, 0, 3, 15, 54, 83},
{124, 80, 21, 21, 0, 31, 192, 6, 0, 192, 192, 52, 20},
}
},
{
"PAX5_HT-SELEX_TACAGG20NGAC_Y_NGTCACGCWTSRNTGNNY_2_3",
18,
{
{400, 61, 469, 103, 3249, 45, 242, 13, 1580, 82, 22, 2228, 678, 122, 1106, 1050, 786, 96},
{1223, 39, 320, 3005, 256, 3206, 21, 3036, 300, 848, 1432, 21, 849, 646, 39, 1521, 511, 1589},
{962, 2973, 76, 21, 171, 16, 2971, 1258, 249, 5, 1803, 1025, 901, 110, 2849, 760, 813, 210},
{544, 433, 2815, 1045, 120, 741, 5, 18, 1273, 2637, 109, 7, 683, 2553, 207, 27, 895, 1337},
}
},
{
"PAX5_TEAD4_TATATT40NTGC_YJII_KYCACGCNNNNNNNNNNNNNNGGAATKY_2_3",
28,
{
{53, 222, 178, 1421, 51, 65, 11, 397, 18, 27, 907, 255, 187, 399, 292, 331, 60, 374, 175, 187, 508, 140, 143, 1180, 1465, 52, 28, 38},
{83, 263, 1274, 122, 1395, 8, 1351, 95, 471, 547, 42, 353, 318, 18, 604, 368, 590, 458, 558, 456, 259, 113, 161, 363, 48, 152, 115, 863},
{1173, 165, 62, 90, 6, 1455, 501, 116, 2, 656, 513, 531, 132, 995, 475, 400, 202, 280, 410, 605, 137, 1457, 1421, 99, 46, 44, 1043, 83},
{280, 1093, 592, 77, 249, 13, 17, 864, 982, 242, 10, 334, 835, 61, 102, 375, 620, 360, 329, 224, 568, 63, 270, 704, 58, 1448, 404, 581},
}
},
{
"PAX7_HT-SELEX_TAGGGC20NGGT_AE_TAATYRATTA_1_3",
10,
{
{679, 3708, 3708, 6, 10, 1135, 3708, 12, 21, 3708},
{68, 18, 3, 21, 2934, 27, 0, 0, 25, 72},
{98, 16, 0, 3, 24, 2573, 10, 0, 9, 47},
{3708, 6, 0, 3708, 774, 0, 10, 3708, 3708, 249},
}
},
{
"PAX7_TBX4_TATGGA40NAGA_YWII_NAGGTGNNATAATYRN_1_3",
16,
{
{116, 407, 138, 31, 16, 21, 98, 27, 407, 83, 407, 407, 61, 32, 169, 123},
{48, 50, 154, 29, 70, 11, 82, 99, 45, 56, 25, 5, 27, 163, 94, 115},
{158, 79, 407, 407, 20, 407, 44, 200, 56, 39, 35, 6, 25, 63, 239, 104},
{86, 97, 123, 38, 407, 18, 183, 81, 56, 407, 30, 21, 407, 244, 80, 64},
}
},
{
"PBX1_EN2_TGGTAC40NTCT_YRIII_ACATCTNAATTA_1_3",
12,
{
{581, 13, 581, 350, 86, 81, 32, 581, 581, 5, 49, 581},
{24, 581, 68, 51, 581, 27, 302, 99, 13, 11, 350, 38},
{142, 37, 403, 305, 113, 27, 7, 20, 10, 5, 7, 101},
{56, 166, 23, 581, 51, 581, 240, 59, 14, 581, 581, 69},
}
},
{
"PBX1_EN2_TGGTAC40NTCT_YRIII_TAATTAANNCATCA_1_3",
14,
{
{27, 221, 221, 10, 26, 221, 221, 34, 83, 39, 221, 7, 58, 221},
{70, 4, 0, 4, 12, 2, 42, 69, 59, 221, 28, 33, 221, 80},
{12, 69, 10, 7, 38, 168, 37, 96, 27, 47, 111, 10, 17, 47},
{221, 24, 0, 221, 221, 15, 44, 22, 52, 65, 37, 221, 66, 58},
}
},
{
"PBX1_HOXC10_TCCAGA40NGCTC_YAEIII_NRYMRTCATAAATCAN_1_3",
16,
{
{581, 1221, 1139, 1088, 805, 282, 845, 1743, 0, 1743, 1743, 1743, 0, 98, 1743, 650},
{318, 562, 814, 655, 241, 745, 1743, 3, 1, 62, 4, 29, 3, 1743, 25, 229},
{171, 522, 1011, 1125, 939, 94, 68, 2458, 0, 11, 0, 0, 7, 4, 78, 120},
{673, 593, 930, 650, 91, 1743, 77, 23, 1743, 96, 34, 28, 1743, 119, 417, 744},
}
},
{
"PBX1_HT-SELEX_TAAGTC40NCGT_KR_KTGATTGAYR_1_3",
10,
{
{99, 0, 22, 328, 25, 11, 0, 328, 13, 164},
{74, 0, 0, 9, 26, 7, 26, 0, 165, 29},
{130, 38, 328, 51, 76, 109, 328, 62, 31, 164},
{198, 328, 27, 50, 328, 328, 0, 0, 163, 39},
}
},
{
"PBX1_MEIS3_TGGTAC40NTCT_YRIIII_CTGTCAATCAN_1_3",
11,
{
{243, 109, 180, 92, 17, 437, 437, 44, 40, 437, 147},
{437, 361, 57, 307, 437, 286, 296, 58, 437, 144, 158},
{244, 58, 437, 33, 0, 117, 174, 39, 29, 88, 56},
{209, 437, 58, 437, 14, 103, 124, 437, 48, 154, 76},
}
},
{
"PBX1_TEAD4_TCCAGA40NGCTC_YJII_GGWATKCMATCAA_1_3",
13,
{
{146, 47, 372, 494, 3, 1, 21, 263, 494, 178, 60, 494, 494},
{25, 62, 59, 2, 5, 38, 494, 231, 26, 20, 494, 39, 202},
{494, 494, 6, 6, 0, 186, 16, 79, 118, 86, 115, 20, 129},
{28, 60, 122, 2, 494, 308, 182, 88, 52, 494, 44, 100, 221},
}
},
{
"PBX4_HOXA10_CAP-SELEX_TGACAA40NACT_AS_CCATAAATCA_1_2",
10,
{
{258, 255, 517, 31, 517, 517, 517, 32, 31, 517},
{517, 517, 24, 0, 170, 26, 19, 8, 517, 84},
{135, 121, 111, 0, 0, 0, 4, 8, 0, 57},
{245, 140, 0, 517, 49, 66, 0, 517, 27, 94},
}
},
{
"PBX4_HOXA10_CAP-SELEX_TGACAA40NACT_AS_YNNRTAAATCAATCA_2_2",
15,
{
{161, 91, 70, 265, 41, 405, 413, 418, 10, 29, 374, 367, 53, 45, 372},
{212, 163, 207, 22, 22, 64, 83, 29, 0, 419, 108, 175, 57, 400, 84},
{146, 23, 76, 143, 8, 31, 0, 17, 0, 0, 20, 47, 24, 49, 114},
{128, 145, 69, 8, 390, 42, 33, 1, 418, 0, 58, 71, 385, 38, 53},
}
},
{
"PITX1_BACH2_TCACGC40NACT_YACIIII_NTAATCCNNNNNNNTGASTCAN_1_3",
22,
{
{81, 55, 431, 431, 47, 44, 28, 28, 96, 166, 231, 63, 80, 252, 3, 1, 431, 15, 8, 16, 431, 18},
{144, 44, 21, 20, 16, 431, 431, 205, 114, 73, 52, 155, 217, 49, 1, 1, 32, 259, 5, 431, 0, 185},
{93, 14, 94, 22, 96, 99, 50, 106, 46, 56, 46, 132, 96, 121, 0, 431, 1, 172, 45, 3, 2, 41},
{114, 431, 59, 12, 431, 27, 92, 92, 175, 136, 102, 81, 38, 9, 431, 26, 2, 12, 431, 2, 2, 188},
}
},
{
"PITX1_EOMES_CAP-SELEX_TCAGCA40NCTC_AAB_GGATTANNARGTGTKN_1_3",
16,
{
{31, 2, 172, 0, 26, 172, 54, 15, 172, 49, 0, 0, 9, 66, 20, 104},
{5, 2, 47, 1, 15, 3, 11, 94, 67, 39, 31, 16, 14, 46, 22, 1},
{172, 172, 0, 0, 0, 16, 95, 34, 127, 123, 172, 0, 172, 91, 120, 50},
{9, 32, 27, 172, 172, 0, 12, 30, 51, 31, 0, 172, 4, 172, 52, 17},
}
},
{
"PITX1_EOMES_CAP-SELEX_TCAGCA40NCTC_AAB_RGGTGTKANNNNGGATTA_1_3",
18,
{
{92, 53, 10, 14, 16, 28, 28, 208, 69, 66, 18, 54, 20, 0, 208, 4, 8, 208},
{39, 45, 0, 11, 2, 40, 42, 20, 51, 35, 43, 51, 0, 19, 28, 3, 0, 2},
{115, 208, 208, 7, 208, 30, 92, 37, 38, 56, 73, 65, 208, 208, 1, 8, 8, 21},
{7, 54, 2, 208, 8, 208, 115, 31, 50, 52, 74, 37, 10, 14, 51, 208, 208, 9},
}
},
{
"PITX1_FIGLA_CAP-SELEX_TGTGAT40NGCA_AAB_TAATCCNNNNCASSTG_1_3",
16,
{
{415, 1485, 1485, 107, 159, 144, 187, 256, 450, 601, 18, 1485, 8, 5, 50, 0},
{82, 66, 0, 37, 1485, 1485, 555, 387, 278, 429, 1485, 4, 791, 1012, 55, 20},
{0, 285, 45, 537, 117, 125, 397, 194, 136, 142, 0, 3, 694, 472, 0, 1485},
{1485, 125, 19, 1485, 94, 401, 346, 648, 621, 313, 27, 33, 4, 3, 1485, 16},
}
},
{
"PITX1_FOXD2_TCGCGA40NGTT_YWI_NTAATCCNNNNRYAAACAN_1_3",
19,
{
{1158, 547, 6185, 6185, 351, 69, 112, 1064, 1799, 5267, 3438, 3730, 605, 6185, 6185, 6185, 9, 6185, 2278},
{2023, 138, 92, 26, 106, 6185, 6185, 1647, 156, 57, 1171, 243, 2512, 1104, 271, 8, 6185, 198, 1870},
{1282, 91, 578, 24, 1310, 679, 498, 261, 14, 750, 480, 2454, 16, 9, 25, 239, 4, 450, 645},
{1721, 6185, 210, 24, 6185, 517, 455, 3212, 4216, 110, 1096, 27, 3672, 353, 71, 62, 237, 723, 1392},
}
},
{
"PITX1_HES7_CAP-SELEX_TAGTGC40NATG_AAB_NCACGTGNNGGATTA_1_3b1",
15,
{
{87, 6, 152, 4, 9, 3, 0, 22, 35, 17, 10, 152, 14, 12, 152},
{19, 152, 2, 152, 4, 19, 11, 18, 43, 10, 0, 0, 3, 3, 0},
{49, 0, 37, 0, 152, 36, 152, 68, 62, 152, 152, 0, 0, 7, 0},
{0, 0, 70, 6, 0, 152, 9, 45, 13, 37, 5, 15, 152, 152, 4},
}
},
{
"PITX1_HES7_CAP-SELEX_TAGTGC40NATG_AAB_NCRCGTGNNNGGATTA_1_3b1",
16,
{
{78, 24, 142, 14, 45, 36, 0, 16, 67, 0, 34, 0, 207, 0, 23, 207},
{0, 207, 11, 207, 0, 75, 17, 35, 35, 35, 12, 21, 0, 0, 13, 1},
{87, 3, 64, 44, 207, 32, 207, 106, 74, 90, 207, 207, 22, 24, 0, 0},
{42, 15, 7, 74, 0, 207, 15, 50, 32, 82, 10, 0, 11, 207, 207, 15},
}
},
{
"PITX1_HES7_CAP-SELEX_TAGTGC40NATG_AAB_NNCRCGTGNNNNGGATTA_1_3b1",
18,
{
{94, 19, 68, 168, 20, 13, 19, 0, 14, 30, 116, 22, 82, 64, 303, 9, 0, 303},
{56, 60, 303, 4, 303, 13, 38, 25, 98, 54, 0, 102, 0, 0, 1, 0, 14, 7},
{135, 185, 61, 134, 20, 303, 54, 303, 90, 102, 118, 125, 303, 303, 14, 0, 31, 10},
{18, 39, 4, 37, 27, 4, 303, 7, 101, 116, 74, 54, 6, 40, 8, 303, 303, 44},
}
},
{
"PITX1_TBX21_CAP-SELEX_TGTAGC40NCCT_AAB_AGGTGNGAARGGATTA_2_3",
16,
{
{341, 60, 0, 6, 4, 69, 31, 388, 371, 178, 55, 20, 396, 7, 24, 407},
{4, 15, 0, 73, 0, 127, 38, 0, 13, 27, 2, 0, 0, 0, 4, 0},
{90, 342, 399, 35, 406, 13, 342, 50, 84, 212, 383, 401, 23, 17, 0, 8},
{13, 68, 0, 400, 8, 196, 69, 3, 39, 14, 6, 1, 6, 396, 398, 12},
}
},
{
"PITX3_TBX21_TCATCT40NATT_YYI_NTAATCCNNNNNNCACACCTN_2_3",
21,
{
{30, 37, 237, 259, 111, 56, 59, 25, 74, 86, 56, 46, 12, 105, 237, 4, 248, 8, 19, 35, 45},
{72, 76, 91, 46, 96, 245, 235, 151, 91, 73, 67, 50, 26, 228, 38, 258, 39, 258, 243, 74, 117},
{60, 30, 184, 13, 59, 32, 58, 40, 29, 22, 50, 33, 5, 44, 40, 0, 30, 4, 24, 34, 34},
{97, 239, 77, 14, 242, 51, 77, 43, 65, 78, 86, 130, 215, 27, 25, 11, 11, 20, 39, 222, 62},
}
},
{
"POU1F1_FLI1_TCGAGC40NAAT_YYIII_NMGGAARTGCATTAN_1_3",
15,
{
{9, 11, 1, 0, 58, 58, 30, 7, 32, 28, 58, 16, 52, 58, 17},
{37, 47, 0, 0, 1, 1, 2, 40, 14, 58, 23, 21, 32, 18, 12},
{10, 3, 58, 58, 0, 1, 28, 6, 58, 23, 35, 16, 22, 21, 12},
{1, 0, 0, 0, 0, 10, 0, 58, 37, 14, 24, 58, 58, 45, 17},
}
},
{
"POU1F1_HT-SELEX_TTCAAG40NGCC_KP_NTATGCWAATKAGN_1_3",
14,
{
{1899, 725, 6019, 30, 18, 125, 3592, 6019, 6019, 84, 466, 6019, 1476, 944},
{614, 521, 8, 35, 10, 6019, 0, 7, 10, 39, 680, 385, 1527, 1842},
{1492, 253, 45, 21, 6019, 577, 4, 139, 5, 39, 3029, 360, 6019, 1966},
{2014, 6019, 0, 6019, 108, 1496, 2427, 39, 0, 6019, 2990, 439, 963, 1268},
}
},
{
"POU1F1_TBX21_TGGCAG40NCCT_YYI_NAGGTGTKAATTAN_1_3",
14,
{
{918, 2555, 531, 44, 25, 29, 304, 171, 2555, 2555, 933, 1034, 2555, 604},
{346, 107, 610, 42, 198, 7, 725, 341, 16, 353, 638, 510, 591, 342},
{604, 466, 2555, 2555, 18, 2555, 89, 832, 254, 114, 655, 1269, 752, 643},
{687, 296, 871, 71, 2555, 8, 2555, 1724, 42, 295, 2555, 2555, 1222, 966},
}
},
{
"POU2F1_DLX2_CAP-SELEX_TCCGCA40NCGC_AX_TGMATATKCANNNNNTAATKR_1_2",
21,
{
{379, 134, 755, 877, 1, 877, 13, 0, 109, 877, 16, 295, 0, 713, 0, 4, 877, 877, 39, 157, 83},
{108, 18, 122, 6, 0, 0, 4, 7, 877, 40, 67, 476, 669, 97, 583, 163, 100, 11, 33, 14, 1},
{346, 877, 0, 30, 0, 0, 73, 335, 26, 264, 86, 66, 40, 67, 203, 0, 0, 136, 74, 16, 794},
{877, 275, 0, 37, 877, 0, 877, 542, 306, 374, 708, 40, 169, 0, 91, 877, 29, 0, 877, 861, 19},
}
},
{
"POU2F1_DLX2_CAP-SELEX_TCCGCA40NCGC_AX_TGMATATKCANNNNTAATKR_1_2",
20,
{
{76, 226, 1172, 1774, 15, 1774, 3, 10, 0, 1774, 511, 854, 568, 344, 45, 1774, 1774, 16, 15, 590},
{653, 7, 602, 135, 3, 7, 0, 8, 1774, 740, 618, 125, 593, 263, 352, 3, 0, 58, 247, 33},
{770, 1774, 48, 70, 0, 0, 39, 1084, 59, 373, 196, 136, 239, 455, 51, 28, 95, 135, 271, 1185},
{1774, 95, 20, 181, 1774, 8, 1774, 690, 39, 143, 450, 659, 374, 712, 1774, 37, 65, 1774, 1504, 27},
}
},
{
"POU2F1_DLX2_CAP-SELEX_TCCGCA40NCGC_AX_WTWTGCATANNTAATTA_1_2",
17,
{
{655, 147, 325, 38, 9, 44, 1028, 454, 1028, 48, 96, 23, 1028, 1028, 58, 292, 1028},
{14, 54, 47, 83, 3, 1028, 8, 107, 57, 38, 418, 354, 23, 6, 0, 51, 7},
{15, 0, 0, 0, 1028, 56, 459, 30, 69, 372, 130, 8, 26, 0, 38, 383, 1034},
{373, 1028, 703, 1028, 59, 4, 2, 1028, 197, 570, 384, 1028, 0, 16, 1028, 1028, 49},
}
},
{
"POU2F1_EOMES_CAP-SELEX_TGTCGT40NGCG_AS_NTATKCAGYGTNA_1_2",
13,
{
{3738, 1958, 10980, 680, 928, 256, 10980, 728, 955, 793, 3289, 1511, 10980},
{1139, 2282, 0, 172, 198, 10980, 563, 1922, 4202, 244, 4740, 2523, 1775},
{2194, 545, 101, 1032, 5177, 462, 3524, 10980, 608, 10980, 1252, 3701, 4067},
{3909, 10980, 227, 10980, 5804, 1515, 1050, 3339, 6778, 194, 10980, 3246, 3202},
}
},
{
"POU2F1_EOMES_CAP-SELEX_TGTCGT40NGCG_AS_RGTGTNNNAATATKNN_1_2",
16,
{
{1384, 401, 217, 288, 1390, 913, 1487, 403, 3111, 3111, 0, 3111, 301, 187, 450, 866},
{610, 1150, 948, 10, 1138, 439, 285, 280, 1192, 55, 28, 0, 54, 114, 2035, 1149},
{1727, 3111, 234, 3111, 353, 684, 888, 2023, 297, 0, 16, 17, 52, 1162, 229, 472},
{985, 766, 3111, 264, 3111, 1075, 450, 405, 303, 495, 3111, 49, 3111, 1949, 397, 625},
}
},
{
"POU2F1_ETV1_CAP-SELEX_TGCGAA40NAGC_AS_NCCGGATATGCAN_1_2u",
13,
{
{1014, 266, 149, 15, 190, 1709, 349, 1709, 0, 81, 128, 1709, 533},
{227, 1709, 1709, 0, 144, 46, 12, 4, 0, 5, 1709, 107, 250},
{282, 277, 84, 1709, 1709, 25, 10, 25, 59, 1709, 73, 495, 262},
{186, 58, 0, 15, 38, 94, 1709, 1, 1709, 77, 276, 148, 663},
}
},
{
"POU2F1_FOXO6_CAP-SELEX_TAATGA40NGTA_AX_RMATATKCNNNNNNNNNNNNNNNNRWMAACA_1_2",
31,
{
{66, 417, 648, 4, 648, 20, 0, 16, 482, 252, 272, 351, 130, 211, 65, 114, 268, 353, 173, 234, 292, 251, 288, 136, 399, 340, 203, 648, 648, 25, 648},
{21, 231, 28, 2, 0, 5, 0, 648, 18, 109, 44, 51, 259, 101, 254, 248, 65, 155, 273, 195, 163, 113, 43, 126, 67, 79, 445, 10, 53, 648, 26},
{582, 0, 9, 19, 10, 4, 469, 35, 12, 67, 233, 71, 167, 58, 92, 194, 172, 49, 57, 129, 59, 156, 86, 213, 249, 60, 3, 40, 144, 11, 107},
{55, 14, 186, 648, 0, 648, 179, 59, 136, 219, 99, 176, 92, 278, 238, 92, 144, 92, 145, 90, 133, 127, 231, 173, 9, 308, 19, 34, 47, 223, 75},
}
},
{
"POU2F1_FOXO6_CAP-SELEX_TAATGA40NGTA_AX_RMATATKCNNNNNNNNNNNNNNNRWMAACA_1_2",
30,
{
{141, 593, 1050, 0, 1050, 4, 12, 68, 650, 322, 516, 309, 163, 183, 160, 347, 189, 180, 199, 192, 200, 372, 146, 603, 390, 480, 1050, 1050, 54, 1050},
{99, 457, 44, 29, 0, 2, 1, 1050, 83, 199, 285, 159, 529, 251, 199, 146, 328, 306, 67, 392, 130, 59, 497, 132, 141, 570, 141, 37, 1050, 24},
{908, 17, 120, 0, 2, 35, 405, 16, 248, 234, 49, 194, 101, 270, 291, 364, 224, 367, 357, 274, 376, 323, 234, 446, 52, 14, 0, 87, 66, 11},
{166, 134, 46, 1050, 2, 1050, 645, 20, 69, 294, 200, 388, 255, 346, 399, 193, 308, 197, 427, 192, 343, 295, 173, 14, 660, 49, 65, 36, 279, 69},
}
},
{
"POU2F1_FOXO6_CAP-SELEX_TAATGA40NGTA_AX_RMATATKCNNNNNNNNNNNNNRWMAACA_1_2",
28,
{
{123, 442, 673, 76, 673, 28, 32, 5, 472, 179, 198, 316, 230, 170, 217, 174, 304, 211, 244, 207, 215, 255, 194, 438, 673, 673, 30, 673},
{67, 232, 111, 60, 1, 17, 1, 673, 32, 188, 127, 101, 129, 90, 167, 180, 145, 145, 80, 241, 202, 114, 77, 236, 111, 24, 673, 5},
{550, 26, 32, 5, 8, 8, 339, 13, 109, 125, 246, 117, 103, 75, 87, 103, 117, 90, 234, 58, 143, 419, 49, 119, 14, 10, 7, 39},
{71, 38, 130, 673, 0, 673, 334, 62, 60, 182, 102, 139, 211, 339, 202, 216, 107, 228, 115, 168, 113, 27, 479, 105, 15, 18, 130, 91},
}
},
{
"POU2F1_GSC2_CAP-SELEX_TGCCAT40NACC_AS_NNGATTANNNATGCAWNNN_1_2",
19,
{
{2191, 2578, 2976, 7591, 165, 565, 7591, 2201, 2101, 606, 7591, 739, 962, 470, 7591, 4433, 3502, 2024, 2166},
{2161, 1278, 1729, 2201, 245, 797, 99, 1422, 1114, 1920, 47, 575, 161, 7591, 882, 1514, 996, 1427, 1764},
{1867, 2916, 7591, 407, 86, 250, 482, 1671, 2326, 370, 133, 567, 7591, 525, 1766, 1825, 1436, 1475, 1659},
{1372, 819, 2455, 800, 7591, 7591, 948, 2297, 2050, 4695, 322, 7591, 3982, 2017, 2434, 3158, 1657, 2665, 2002},
}
},
{
"POU2F1_HOXB13_CAP-SELEX_TACATT40NTAC_AX_NRMATATACCAATAAA_2_2",
16,
{
{811, 886, 1637, 2911, 43, 3060, 1384, 2806, 118, 1239, 2907, 2830, 51, 2748, 3017, 2720},
{525, 250, 1325, 51, 256, 27, 34, 38, 3058, 2707, 455, 22, 40, 27, 10, 378},
{335, 2126, 155, 264, 52, 60, 137, 573, 37, 119, 174, 619, 0, 307, 34, 230},
{1393, 99, 255, 343, 2996, 37, 2775, 1379, 63, 362, 512, 160, 3054, 733, 186, 284},
}
},
{
"POU2F1_HT-SELEX_TCTTTC20NGA_AC_NWTRMATATKYAWN_1_2",
14,
{
{816, 2511, 544, 1064, 1870, 3577, 305, 3577, 699, 168, 330, 3577, 1619, 1587},
{1312, 696, 218, 199, 1707, 196, 98, 39, 215, 93, 2984, 146, 335, 617},
{330, 191, 70, 2512, 35, 110, 21, 29, 117, 1656, 112, 121, 374, 677},
{1118, 1066, 3577, 323, 86, 512, 3577, 210, 3577, 1920, 592, 387, 1958, 696},
}
},
{
"POU2F1_SOX15_CAP-SELEX_TCGCCA40NCCT_AS_WTGMATAACAATR_1_2",
13,
{
{886, 357, 173, 942, 1830, 0, 1830, 1830, 38, 1830, 1830, 1053, 1154},
{228, 332, 24, 887, 87, 0, 239, 10, 1830, 29, 5, 149, 229},
{208, 282, 1830, 37, 38, 5, 581, 4, 282, 0, 4, 75, 676},
{944, 1830, 22, 89, 108, 1830, 214, 284, 353, 32, 26, 1830, 129},
}
},
{
"POU2F1_SOX2_CAP-SELEX_TGCTCG40NCTC_AS_ATTTGCATNACAATRN_2_2",
16,
{
{17253, 1863, 2105, 10171, 7627, 3732, 18372, 93, 8269, 18730, 605, 18854, 18768, 8073, 8445, 5045},
{2167, 683, 2838, 732, 1188, 17560, 526, 24, 2722, 218, 17836, 237, 538, 980, 2391, 4883},
{1468, 449, 440, 391, 17147, 295, 915, 21, 5416, 130, 1345, 114, 335, 506, 8412, 7114},
{4889, 18642, 17852, 16252, 417, 746, 373, 18885, 2502, 1360, 2764, 249, 183, 16423, 2994, 1867},
}
},
{
"POU2F1_TBX21_CAP-SELEX_TGTTCA40NCTG_AS_NGTGNNNNMATATKNNNACACC_2_2",
22,
{
{1993, 196, 85, 92, 741, 1451, 2578, 1214, 3541, 5018, 11, 5116, 42, 96, 1472, 999, 1902, 4425, 28, 4822, 1389, 1262},
{1343, 1367, 1494, 37, 1705, 808, 251, 634, 1575, 42, 2, 11, 80, 82, 2306, 1057, 1293, 108, 5104, 30, 4299, 4048},
{470, 4480, 237, 5091, 933, 1312, 1674, 2144, 21, 52, 118, 96, 0, 1542, 477, 514, 92, 611, 9, 1420, 941, 1801},
{1311, 1668, 4814, 252, 1737, 1546, 615, 1125, 353, 382, 5116, 71, 5041, 3575, 862, 2547, 1830, 1413, 44, 109, 67, 1679},
}
},
{
"POU2F2_FOXA1_TCCCAA40NGCGC_YWII_NTTTGCATANRYAAACAN_1_3",
18,
{
{594, 39, 126, 579, 358, 66, 858, 14, 858, 450, 290, 11, 858, 858, 858, 16, 858, 355},
{76, 47, 165, 42, 31, 858, 253, 3, 15, 40, 33, 407, 138, 163, 8, 858, 66, 254},
{70, 15, 43, 10, 858, 14, 141, 0, 78, 56, 568, 8, 16, 8, 26, 23, 43, 101},
{118, 858, 858, 858, 21, 6, 235, 858, 23, 312, 143, 452, 28, 41, 76, 756, 51, 148},
}
},
{
"POU2F2_FOXO1_TCCCAA40NGCGC_YIII_NWTGCATAAACAN_1_3",
13,
{
{241, 590, 365, 764, 695, 1100, 182, 1100, 1100, 1100, 205, 1100, 311},
{271, 206, 206, 131, 1100, 100, 63, 97, 250, 219, 1100, 143, 194},
{144, 122, 88, 1100, 52, 131, 17, 79, 86, 288, 138, 189, 188},
{444, 510, 1100, 124, 141, 109, 1100, 154, 276, 612, 636, 185, 409},
}
},
{
"POU2F2_HT-SELEX_TCAGCA40NCTC_KT_NCATTANNNTAATGN_1_4",
15,
{
{46, 193, 341, 5, 35, 341, 56, 22, 112, 134, 341, 341, 0, 75, 144},
{72, 341, 20, 0, 28, 0, 55, 147, 117, 11, 13, 54, 112, 191, 105},
{112, 170, 107, 54, 28, 31, 88, 166, 93, 10, 96, 25, 68, 341, 34},
{112, 78, 17, 341, 341, 108, 142, 6, 18, 341, 24, 25, 341, 154, 58},
}
},
{
"POU2F2_HT-SELEX_TCAGCA40NCTC_KT_NTAATNTATGCN_1_4",
12,
{
{182, 53, 876, 876, 127, 113, 371, 876, 47, 0, 0, 465},
{236, 98, 127, 27, 428, 46, 552, 7, 156, 0, 876, 41},
{274, 28, 176, 24, 113, 514, 93, 20, 20, 876, 86, 206},
{185, 876, 209, 0, 876, 204, 876, 0, 876, 69, 97, 165},
}
},
{
"POU2F2_HT-SELEX_TCAGCA40NCTC_KT_NTMATTATGCAN_1_3",
12,
{
{183, 606, 645, 1215, 389, 70, 1215, 176, 78, 10, 1215, 272},
{432, 462, 570, 207, 194, 249, 2, 489, 61, 1215, 327, 283},
{326, 624, 444, 201, 190, 100, 68, 342, 1215, 54, 489, 261},
{275, 1215, 206, 143, 1215, 1215, 32, 1215, 112, 303, 376, 399},
}
},
{
"POU2F2_Methyl-HT-SELEX_TCTTCG40NGAT_KT_NYATGCGCATAN_1_4",
12,
{
{289, 36, 719, 0, 106, 13, 37, 0, 719, 0, 719, 227},
{35, 143, 2, 0, 0, 719, 10, 719, 5, 0, 26, 182},
{178, 34, 0, 0, 719, 4, 719, 14, 0, 8, 27, 34},
{217, 576, 35, 719, 47, 15, 19, 0, 0, 719, 0, 277},
}
},
{
"POU2F2_RUNX2_TCCCAA40NGCGC_YII_NAACCGCAATTAN_1_3",
13,
{
{151, 427, 427, 29, 30, 169, 29, 427, 427, 156, 82, 427, 145},
{90, 31, 49, 427, 427, 123, 427, 51, 50, 31, 74, 24, 73},
{8, 149, 35, 30, 17, 427, 6, 33, 50, 96, 45, 37, 70},
{178, 125, 26, 47, 27, 44, 42, 19, 96, 427, 427, 149, 138},
}
},
{
"POU2F2_SOX11_TCCCAA40NGCGC_YUIII_NACAATGCAAATN_1_3",
13,
{
{2057, 4377, 445, 4377, 4377, 292, 127, 61, 4377, 4377, 4377, 232, 901},
{768, 16, 4377, 336, 0, 55, 5, 4377, 145, 539, 21, 110, 381},
{949, 173, 120, 157, 5, 24, 4377, 230, 43, 121, 86, 105, 1830},
{602, 622, 1088, 1229, 0, 4377, 362, 276, 489, 2431, 828, 4377, 1264},
}
},
{
"POU2F2_TBX21_TAACTC40NGTC_YYI_NAGGTGTGNNTATGCAWWN_1_3",
19,
{
{56, 208, 66, 1, 1, 1, 4, 17, 203, 141, 34, 208, 7, 4, 8, 208, 187, 190, 10},
{31, 17, 17, 1, 17, 0, 23, 53, 0, 39, 109, 4, 7, 0, 208, 7, 3, 42, 52},
{55, 40, 208, 208, 2, 208, 7, 208, 5, 0, 7, 5, 16, 208, 16, 31, 94, 48, 30},
{66, 13, 12, 3, 208, 1, 208, 83, 0, 29, 208, 99, 208, 118, 78, 57, 21, 18, 116},
}
},
{
"POU2F2_TEAD4_TCCCAA40NGCGC_YJII_TATGCAGGWATGY_1_3",
13,
{
{109, 196, 22, 19, 26, 196, 108, 46, 143, 196, 5, 5, 16},
{56, 11, 32, 23, 196, 46, 20, 50, 14, 0, 40, 29, 104},
{18, 20, 10, 196, 29, 46, 196, 196, 0, 5, 7, 196, 4},
{196, 12, 196, 81, 79, 72, 50, 32, 52, 15, 196, 93, 91},
}
},
{
"POU2F3_HT-SELEX_TGCATT40NCCT_KP_NTATGCWAATN_1_4",
11,
{
{24, 101, 201, 0, 0, 31, 46, 201, 201, 0, 24},
{38, 186, 0, 128, 0, 201, 0, 53, 5, 87, 76},
{89, 193, 17, 0, 201, 16, 0, 184, 24, 50, 93},
{50, 201, 0, 201, 0, 0, 154, 95, 21, 201, 8},
}
},
{
"POU2F3_SOX11_TCGCCT40NAGT_YUIII_NWATGYAAACAATRN_1_3",
15,
{
{45, 60, 176, 49, 41, 17, 176, 176, 176, 9, 176, 176, 129, 62, 34},
{32, 35, 17, 70, 27, 114, 21, 47, 4, 176, 6, 20, 34, 22, 49},
{32, 19, 20, 26, 176, 24, 40, 46, 10, 22, 17, 11, 25, 114, 66},
{67, 116, 24, 176, 51, 62, 62, 101, 9, 43, 4, 37, 176, 24, 27},
}
},
{
"POU2F3_TGIF2LX_TGTGGG40NAAC_YVII_NATGCAAATGACAN_2_3",
14,
{
{586, 2846, 447, 456, 553, 2599, 2666, 2862, 170, 334, 2589, 502, 2715, 478},
{948, 179, 740, 252, 2533, 318, 256, 194, 221, 556, 390, 2771, 622, 690},
{459, 213, 439, 2746, 584, 290, 725, 297, 75, 2828, 386, 872, 1122, 922},
{949, 351, 2678, 1033, 1832, 1833, 895, 331, 2895, 589, 1726, 609, 581, 853},
}
},
{
"POU2F3_TGIF2LX_TGTGGG40NAAC_YVII_TGACANATGCAAAWN_2_3",
15,
{
{282, 263, 1575, 183, 1513, 93, 1672, 106, 132, 198, 1491, 1549, 1650, 351, 318},
{222, 410, 136, 1658, 98, 380, 154, 216, 92, 1478, 343, 168, 148, 164, 360},
{170, 1630, 155, 190, 750, 246, 174, 76, 1617, 240, 176, 346, 200, 221, 509},
{1618, 205, 763, 268, 248, 982, 182, 1657, 463, 920, 998, 737, 236, 1288, 516},
}
},
{
"POU3F1_HT-SELEX_TATGCT40NACT_KP_NTAATKAKATGCRN_1_4b0",
14,
{
{28, 18, 99, 99, 7, 4, 99, 10, 99, 7, 19, 5, 54, 24},
{27, 12, 11, 1, 11, 19, 15, 30, 25, 13, 4, 99, 9, 25},
{22, 4, 13, 3, 9, 72, 44, 65, 26, 9, 99, 11, 45, 25},
{23, 99, 4, 4, 99, 27, 29, 35, 19, 99, 18, 17, 15, 26},
}
},
{
"POU3F1_HT-SELEX_TATGCT40NACT_KP_NTAATTWATGCNN_1_4b0",
13,
{
{59, 28, 229, 229, 45, 51, 95, 229, 22, 34, 29, 95, 61},
{65, 56, 45, 14, 16, 25, 21, 11, 64, 15, 229, 27, 58},
{57, 18, 42, 17, 40, 150, 27, 55, 56, 229, 41, 75, 50},
{48, 229, 33, 0, 229, 229, 134, 38, 229, 76, 45, 32, 60},
}
},
{
"POU3F2_HT-SELEX_TGGAGA40NCCA_KP_TAATTNNNNNNNNAATTA_1_4",
18,
{
{0, 127, 127, 10, 7, 79, 23, 18, 52, 34, 36, 34, 24, 127, 127, 14, 7, 127},
{4, 14, 0, 0, 9, 17, 22, 47, 38, 26, 33, 42, 9, 55, 8, 9, 17, 23},
{1, 25, 4, 8, 63, 15, 54, 36, 20, 31, 35, 20, 0, 0, 7, 6, 41, 0},
{127, 0, 10, 127, 127, 16, 29, 27, 17, 36, 23, 32, 97, 21, 13, 127, 127, 10},
}
},
{
"POU3F2_HT-SELEX_TGTTCA40NCTG_AI_NWTGMATAAWTNA_1_3",
13,
{
{199, 733, 257, 167, 386, 1202, 9, 1202, 1202, 639, 170, 315, 1202},
{336, 198, 195, 37, 816, 23, 7, 29, 158, 51, 142, 161, 157},
{111, 141, 85, 1202, 17, 35, 0, 54, 56, 31, 245, 82, 207},
{556, 469, 1202, 66, 74, 60, 1202, 254, 337, 563, 1202, 644, 279},
}
},
{
"POU3F2_MEIS3_TTGTCC40NTAG_YRIIII_NTGACANTAATKWN_1_3",
14,
{
{23, 22, 8, 102, 1, 102, 7, 34, 102, 102, 21, 11, 67, 23},
{23, 21, 1, 11, 102, 13, 39, 54, 50, 20, 34, 27, 26, 26},
{22, 21, 102, 15, 3, 46, 34, 45, 56, 21, 23, 63, 37, 34},
{34, 102, 2, 35, 7, 13, 22, 102, 39, 25, 102, 38, 34, 19},
}
},
{
"POU3F4_FLI1_TCCGTA40NGCC_YYIII_NTWTGCAWANCGGAAGT_1_3",
17,
{
{75, 7, 60, 41, 43, 4, 134, 31, 134, 47, 14, 0, 0, 134, 134, 72, 17},
{12, 8, 16, 13, 14, 134, 5, 19, 2, 66, 134, 0, 0, 0, 0, 4, 37},
{18, 7, 10, 9, 134, 1, 33, 13, 20, 21, 1, 134, 134, 1, 3, 134, 26},
{29, 134, 74, 134, 14, 14, 15, 103, 5, 0, 1, 0, 0, 1, 24, 2, 134},
}
},
{
"POU3F4_HT-SELEX_TCGGGC40NAAT_KP_NATTATGCATRN_1_4",
12,
{
{335, 921, 214, 158, 921, 35, 36, 25, 921, 1591, 282, 117},
{353, 53, 22, 55, 18, 81, 0, 921, 10, 345, 117, 430},
{154, 89, 71, 64, 32, 28, 921, 8, 343, 236, 639, 133},
{79, 191, 921, 921, 10, 921, 123, 210, 49, 921, 95, 241},
}
},
{
"POU4F1_FOXD2_TAACGC40NGTG_YWI_NATGCAYWANRYAAACAN_1_3",
18,
{
{59, 268, 27, 44, 38, 268, 37, 112, 268, 120, 134, 27, 268, 268, 268, 6, 268, 102},
{45, 21, 26, 40, 268, 43, 102, 1, 9, 45, 12, 79, 39, 19, 5, 268, 22, 64},
{31, 23, 28, 268, 25, 136, 18, 1, 39, 35, 134, 4, 0, 5, 13, 2, 27, 34},
{134, 41, 268, 145, 58, 32, 166, 155, 10, 68, 10, 189, 18, 34, 9, 31, 40, 68},
}
},
{
"POU4F1_HT-SELEX_TACAAA20NAAC_Y_ATGMATAATTAATG_2_3",
14,
{
{2418, 153, 1032, 1720, 2950, 91, 2811, 2915, 465, 390, 2825, 3181, 276, 1054},
{1035, 236, 376, 1661, 47, 15, 102, 124, 106, 72, 668, 36, 359, 652},
{1085, 125, 3857, 29, 25, 15, 145, 144, 129, 262, 696, 54, 220, 3454},
{949, 3553, 750, 76, 139, 3511, 1316, 638, 3201, 3218, 1116, 15, 3102, 1576},
}
},
{
"POU4F1_ONECUT2_TCGAAC40NGAT_YXIII_NTRAATAATCGAT_1_3",
13,
{
{432, 153, 778, 1889, 1889, 378, 1889, 1889, 36, 101, 636, 1889, 117},
{450, 321, 475, 586, 161, 64, 44, 20, 25, 1889, 82, 3, 65},
{522, 236, 1111, 145, 108, 51, 64, 15, 12, 139, 1889, 10, 49},
{485, 1889, 617, 149, 364, 1889, 987, 105, 1889, 224, 81, 0, 1889},
}
},
{
"POU4F1_SOX11_TCGAAC40NGAT_YUIII_NTNAWTAAACAATRN_1_3",
15,
{
{372, 288, 244, 1029, 711, 135, 1029, 1029, 1029, 28, 1029, 1029, 340, 395, 258},
{204, 275, 328, 497, 117, 163, 135, 237, 45, 1029, 91, 22, 145, 99, 288},
{202, 206, 273, 134, 74, 146, 358, 181, 80, 95, 56, 26, 46, 634, 350},
{251, 1029, 184, 206, 318, 1029, 505, 129, 149, 96, 33, 40, 1029, 113, 133},
}
},
{
"POU4F1_TEAD4_TCGAAC40NGAT_YJII_NTATGCATWCCN_1_3",
12,
{
{724, 1235, 2562, 403, 417, 461, 2562, 181, 1337, 659, 447, 1021},
{686, 2736, 843, 874, 60, 2562, 39, 120, 78, 2562, 2562, 283},
{301, 895, 608, 364, 2562, 196, 190, 99, 859, 614, 277, 527},
{851, 2562, 1207, 2562, 274, 54, 13, 2562, 1225, 400, 981, 732},
}
},
{
"POU4F1_TGIF2LX_TAACGC40NGTG_YVII_NTGTCAATWATGNAN_1_3",
15,
{
{185, 106, 162, 13, 84, 937, 937, 105, 379, 937, 32, 386, 155, 937, 221},
{333, 360, 97, 12, 937, 27, 36, 13, 46, 14, 30, 184, 458, 33, 176},
{274, 60, 937, 12, 112, 15, 20, 20, 33, 20, 24, 937, 106, 25, 197},
{144, 937, 66, 937, 114, 44, 115, 937, 558, 90, 937, 693, 217, 13, 343},
}
},
{
"POU4F2_TGIF2LX_TCTTGC40NTTC_YVII_TGTCATNAATAANNNAN_2_3",
17,
{
{393, 258, 611, 154, 1443, 129, 327, 1275, 1334, 239, 1235, 1338, 371, 248, 344, 1386, 284},
{690, 376, 241, 1440, 74, 146, 332, 667, 325, 129, 275, 216, 190, 154, 557, 176, 275},
{272, 1423, 172, 145, 240, 96, 402, 147, 132, 103, 362, 162, 320, 314, 283, 222, 280},
{1352, 214, 1354, 176, 101, 1436, 418, 270, 464, 1426, 1021, 406, 597, 762, 295, 158, 639},
}
},
{
"POU4F3_CREM_TAAGTT40NGAT_YLIII_GACGTCNNNNNNNNNNNNTATGCA_1_3",
24,
{
{4, 52, 0, 7, 7, 3, 35, 4, 18, 13, 22, 9, 35, 18, 4, 26, 22, 8, 28, 52, 0, 21, 18, 52},
{12, 9, 52, 8, 0, 52, 0, 18, 9, 21, 21, 17, 0, 4, 8, 4, 0, 13, 27, 1, 17, 4, 52, 0},
{52, 21, 12, 52, 11, 21, 4, 0, 13, 9, 0, 0, 9, 13, 31, 4, 4, 4, 2, 4, 9, 52, 0, 0},
{41, 12, 13, 0, 52, 2, 13, 30, 13, 9, 9, 27, 9, 18, 9, 18, 27, 27, 52, 13, 52, 13, 4, 9},
}
},
{
"POU4F3_TBX21_TAAGTT40NGAT_YYI_NAGGTGTNAATTATTNAN_1_3",
18,
{
{560, 1574, 374, 32, 19, 46, 51, 88, 1574, 1574, 491, 1305, 1574, 472, 231, 384, 1574, 282},
{218, 176, 463, 111, 157, 14, 102, 250, 69, 417, 88, 236, 23, 46, 74, 458, 83, 504},
{435, 611, 1574, 1574, 5, 1574, 23, 819, 42, 56, 83, 245, 88, 278, 750, 273, 116, 380},
{361, 375, 555, 116, 1574, 19, 1574, 417, 51, 583, 1574, 1574, 319, 1574, 1574, 458, 87, 407},
}
},
{
"POU5F1_Methyl-HT-SELEX_TCGCAC40NCCT_KAE_NYTAATTATGCGNRN_1_2",
15,
{
{2817, 383, 377, 6474, 6474, 619, 20, 6474, 154, 4, 2, 753, 1136, 3748, 2232},
{1023, 1603, 100, 54, 43, 69, 5, 0, 36, 3, 6474, 11, 2569, 530, 987},
{2025, 239, 37, 76, 200, 232, 6, 8, 159, 6474, 4, 6474, 769, 2726, 1612},
{609, 4872, 6474, 205, 120, 6474, 6474, 8, 6474, 758, 18, 288, 2000, 375, 1645},
}
},
{
"POU6F1_HT-SELEX_TCGATT40NTTG_KAE_NATTATNNNNNNNATAATN_1_4",
19,
{
{66, 308, 0, 24, 308, 1, 24, 37, 68, 77, 83, 56, 20, 308, 0, 308, 308, 1, 42},
{153, 0, 0, 10, 7, 22, 60, 148, 72, 80, 86, 48, 206, 32, 2, 14, 0, 13, 50},
{39, 5, 0, 17, 0, 32, 196, 69, 82, 79, 58, 152, 45, 31, 2, 21, 14, 4, 149},
{49, 0, 308, 308, 0, 308, 28, 54, 86, 72, 81, 51, 36, 23, 308, 28, 11, 308, 67},
}
},
{
"POU6F1_HT-SELEX_TCGATT40NTTG_KAE_NTAATKAGSN_1_4",
10,
{
{2756, 164, 6413, 6413, 0, 67, 6413, 314, 1972, 1577},
{416, 273, 179, 0, 0, 206, 96, 851, 3065, 1238},
{1930, 10, 255, 0, 298, 5799, 0, 6413, 3348, 1534},
{1312, 6413, 0, 0, 6413, 615, 411, 1855, 1462, 2064},
}
},
{
"POU6F1_HT-SELEX_TCGATT40NTTG_KAE_TATGCNNNGCATA_1_4",
13,
{
{20, 175, 0, 16, 10, 59, 61, 44, 41, 22, 175, 4, 175},
{13, 1, 8, 5, 175, 30, 39, 44, 17, 175, 11, 0, 38},
{13, 7, 4, 175, 10, 41, 24, 44, 175, 16, 10, 2, 29},
{175, 5, 175, 5, 41, 45, 52, 43, 24, 11, 12, 175, 32},
}
},
{
"PRDM1_FOXD2_TGCGAG40NTTC_YWI_NWANRYAAACAAKNGAAAGT_2_3",
20,
{
{120, 219, 596, 370, 408, 150, 591, 654, 659, 8, 659, 652, 33, 40, 33, 655, 650, 660, 15, 4},
{189, 20, 31, 104, 30, 227, 60, 6, 7, 655, 1, 7, 4, 127, 11, 43, 7, 5, 13, 92},
{39, 5, 97, 148, 251, 7, 5, 1, 9, 1, 0, 18, 464, 168, 652, 20, 32, 2, 659, 37},
{314, 428, 10, 40, 3, 412, 143, 9, 2, 24, 6, 34, 184, 326, 8, 5, 5, 9, 8, 594},
}
},
{
"PRDM1_HT-SELEX_TATATA40NGCT_KS_NRGNGAAAGTGN_1_4",
12,
{
{1209, 2472, 548, 346, 113, 3677, 3677, 3677, 12, 60, 916, 966},
{654, 286, 242, 556, 9, 133, 79, 105, 11, 388, 404, 679},
{860, 1205, 3677, 1548, 3677, 55, 577, 113, 3677, 567, 3677, 983},
{954, 418, 482, 1226, 0, 64, 118, 21, 79, 3677, 694, 1048},
}
},
{
"PRDM1_HT-SELEX_TTGAGG20NGAT_AE_NRAAAGTGAAAGTGN_2_2",
15,
{
{807, 879, 2061, 2120, 2148, 45, 43, 61, 2161, 2094, 2202, 15, 9, 560, 740},
{394, 50, 133, 32, 18, 32, 324, 1, 15, 9, 13, 10, 108, 268, 540},
{407, 1552, 75, 111, 29, 2890, 365, 2912, 9, 187, 18, 2953, 99, 1481, 648},
{693, 54, 143, 66, 6, 56, 1789, 1, 4, 2, 8, 11, 1937, 759, 451},
}
},
{
"PRDM4_HT-SELEX_TAGCAG20NCG_AC_TTTCAAGGCYCCC_3_4",
13,
{
{17, 7, 22, 21, 56364, 56701, 1, 1314, 534, 388, 2409, 12, 8},
{35, 34, 32, 56624, 67, 83, 59, 161, 55292, 47362, 54100, 56775, 56694},
{9, 0, 0, 0, 51, 14, 56716, 50810, 268, 543, 71, 0, 0},
{56739, 56762, 56751, 162, 377, 21, 49, 4638, 864, 8610, 252, 10, 92},
}
},
{
"PRDM4_Methyl-HT-SELEX_TAAATC40NGTT_KT_YRRCRGTTTCRAGKSYNCCC_2_4",
20,
{
{1478, 19913, 14950, 277, 20252, 5, 0, 0, 0, 1, 26364, 50192, 11, 3594, 7001, 4944, 7962, 6743, 0, 1695},
{28168, 51, 11, 49779, 6, 0, 8, 55, 6, 49816, 1367, 0, 143, 1034, 32038, 16201, 23383, 42355, 49922, 49737},
{4449, 29978, 35043, 51, 25752, 50292, 0, 424, 0, 9, 21633, 0, 49885, 35479, 12037, 2678, 8731, 3052, 5, 1242},
{19475, 902, 482, 539, 8267, 0, 50294, 49848, 50311, 778, 2491, 102, 351, 11959, 6147, 31794, 10220, 975, 421, 582},
}
},
{
"PROX1_HOXA2_TCATAA40NAGC_YJI_NTAATTAAAGAN_1_3",
12,
{
{414, 790, 1900, 1900, 38, 165, 1900, 1900, 1900, 176, 1900, 503},
{511, 1522, 1317, 448, 60, 239, 78, 792, 961, 218, 618, 567},
{635, 586, 551, 193, 27, 76, 242, 648, 457, 1900, 1123, 297},
{340, 1900, 340, 168, 1900, 1900, 1128, 291, 457, 247, 1017, 533},
}
},
{
"PROX1_HOXB2_TCATAA40NAGC_YUI_NYMATTWAAGNNNNCTTN_1_3",
18,
{
{48, 122, 272, 361, 21, 33, 191, 361, 361, 22, 237, 103, 82, 78, 98, 35, 91, 141},
{88, 145, 89, 99, 37, 53, 25, 36, 72, 3, 13, 127, 59, 122, 361, 28, 99, 98},
{146, 63, 67, 57, 12, 29, 31, 75, 18, 361, 57, 37, 110, 22, 30, 100, 52, 60},
{79, 216, 26, 79, 361, 361, 170, 19, 15, 40, 54, 94, 110, 139, 40, 361, 361, 62},
}
},
{
"PROX1_HT-SELEX_TGCAGA20NGA_AF_NAAGACGYCTTN_1_4",
12,
{
{174, 3367, 3367, 63, 3367, 31, 15, 11, 3, 4, 17, 2133},
{1503, 17, 229, 0, 21, 3367, 2, 1692, 3367, 3, 171, 553},
{543, 94, 48, 3367, 84, 0, 3367, 8, 12, 128, 39, 607},
{1147, 46, 420, 1, 2, 36, 299, 1675, 18, 3367, 3367, 74},
}
},
{
"PROX2_MAFK_TAACCT40NCGG_YPIIII_NGTAAGGCGTCATCN_2_3",
15,
{
{938, 724, 641, 3772, 3755, 13, 520, 28, 123, 34, 60, 3237, 511, 738, 719},
{1295, 677, 266, 12, 104, 8, 413, 3742, 0, 43, 3753, 1046, 270, 3204, 577},
{637, 3364, 670, 110, 3, 3772, 3300, 26, 3744, 83, 3, 313, 1153, 851, 1565},
{919, 949, 3531, 0, 6, 29, 846, 146, 16, 3733, 61, 1200, 3290, 881, 929},
}
},
{
"PRRX1_NFKB2_TACATC40NCAAG_YADI_NTAATTANNNNNNNNNNNTTYCCCN_1_3",
25,
{
{13, 33, 91, 91, 28, 20, 91, 32, 25, 6, 21, 19, 41, 11, 8, 8, 21, 22, 34, 9, 6, 9, 10, 20, 30},
{25, 40, 20, 26, 10, 17, 22, 16, 24, 30, 24, 40, 16, 2, 5, 5, 2, 25, 28, 16, 72, 91, 91, 91, 19},
{25, 47, 46, 14, 10, 53, 26, 21, 21, 16, 25, 22, 25, 70, 70, 46, 40, 10, 8, 2, 7, 13, 17, 25, 10},
{27, 91, 33, 10, 91, 91, 44, 22, 21, 38, 21, 10, 8, 8, 8, 32, 29, 33, 91, 91, 19, 14, 5, 24, 32},
}
},
{
"PRRX2_HT-SELEX_TTGCTT40NCCA_KR_NTCGTTAN_1_2",
8,
{
{328, 790, 0, 962, 73, 314, 1038, 340},
{294, 422, 1038, 0, 147, 246, 154, 269},
{203, 1468, 50, 1038, 0, 279, 183, 238},
{213, 1038, 0, 0, 1038, 1038, 0, 192},
}
},
{
"PTF1A_NKX6-1_TCTGCC40NCAC_YVIII_NCASCTGNNNTMATTAN_1_3",
17,
{
{6, 1, 24, 0, 10, 5, 11, 17, 2, 7, 1, 15, 24, 0, 3, 24, 12},
{5, 24, 0, 5, 24, 2, 0, 0, 15, 7, 7, 9, 1, 2, 2, 0, 4},
{0, 0, 1, 19, 6, 9, 24, 6, 7, 8, 0, 4, 0, 3, 3, 1, 6},
{14, 3, 1, 4, 2, 24, 2, 1, 1, 2, 24, 1, 2, 24, 24, 0, 2},
}
},
{
"RARA_HT-SELEX_TAAAAT20NTA_Q_ARRGGTCANNNRRGGTCA_2_3",
18,
{
{469, 460, 543, 0, 0, 4, 8, 656, 138, 64, 153, 301, 384, 1, 0, 9, 7, 719},
{69, 15, 5, 2, 3, 5, 962, 1, 62, 102, 78, 92, 14, 1, 2, 2, 934, 5},
{142, 173, 107, 635, 628, 18, 4, 17, 24, 153, 27, 302, 270, 612, 557, 9, 14, 24},
{90, 23, 1, 0, 44, 496, 16, 2, 334, 280, 310, 17, 1, 0, 91, 497, 8, 2},
}
},
{
"RARA_HT-SELEX_TAAAAT20NTA_Q_RAGGTCAAAAGGTCAAKN_2_3",
18,
{
{250, 507, 0, 1, 0, 2, 528, 526, 526, 522, 0, 0, 3, 0, 540, 539, 2, 0},
{1, 1, 0, 0, 5, 707, 0, 0, 0, 5, 0, 0, 0, 705, 0, 36, 0, 115},
{513, 35, 745, 746, 1, 26, 4, 28, 3, 4, 759, 754, 0, 0, 1, 30, 228, 226},
{4, 0, 0, 19, 559, 0, 0, 162, 37, 0, 1, 101, 546, 2, 0, 181, 328, 212},
}
},
{
"RARA_HT-SELEX_TAAAAT20NTA_Q_RGGTCANNNARRGGTCA_2_3",
17,
{
{1089, 0, 0, 6, 10, 1391, 301, 213, 147, 972, 1015, 1126, 2, 1, 8, 4, 1486},
{24, 0, 2, 11, 1980, 16, 397, 432, 677, 118, 17, 16, 0, 7, 11, 1923, 3},
{313, 1488, 1451, 17, 9, 11, 84, 584, 157, 198, 348, 269, 1455, 1440, 13, 26, 25},
{0, 2, 71, 1143, 21, 2, 581, 223, 502, 228, 7, 1, 4, 35, 1131, 22, 10},
}
},
{
"RARA_HT-SELEX_TGAACC40NCCA_KS_NRRGGTCANN_1_4",
10,
{
{3602, 5194, 7313, 0, 0, 0, 0, 9820, 2524, 1666},
{2135, 665, 306, 0, 0, 0, 9820, 0, 3575, 2143},
{1809, 4626, 2507, 9820, 9820, 69, 0, 0, 1773, 4938},
{2274, 755, 0, 0, 25, 9820, 0, 0, 1948, 1073},
}
},
{
"RFX1_HT-SELEX_TTTAGG40NTCT_KS_NGTTRCCATGGYAACN_1_3",
16,
{
{1703, 131, 0, 4180, 6278, 9, 0, 16951, 95, 3448, 6214, 1383, 16951, 16951, 0, 3390},
{7837, 0, 49, 1805, 337, 16951, 16951, 3, 235, 3, 457, 10698, 14, 8, 16951, 3986},
{4045, 16951, 10, 0, 10673, 413, 0, 242, 16, 16951, 16951, 310, 1795, 47, 1, 7840},
{3366, 0, 16951, 16951, 1456, 6246, 3444, 68, 16951, 0, 0, 6253, 4260, 2, 115, 1735},
}
},
{
"RFX3_BHLHA15_CAP-SELEX_TTCTTT40NCAG_AY_NRGYAACNNNCATATGKN_1_3",
18,
{
{48, 178, 23, 45, 364, 364, 5, 65, 172, 103, 0, 364, 0, 364, 0, 0, 0, 47},
{21, 2, 15, 296, 12, 4, 364, 69, 48, 157, 364, 5, 17, 7, 21, 0, 37, 68},
{40, 186, 364, 23, 67, 12, 16, 208, 83, 93, 0, 30, 32, 0, 7, 364, 242, 47},
{255, 14, 4, 68, 140, 0, 25, 22, 62, 11, 5, 17, 364, 10, 364, 28, 122, 203},
}
},
{
"RFX3_FIGLA_CAP-SELEX_TCGGCA40NAGC_AY_GTTGCYNNNNNNNNNNNNCASSTG_1_3",
24,
{
{91, 31, 151, 487, 61, 52, 919, 287, 187, 203, 309, 743, 782, 201, 359, 257, 456, 426, 29, 1570, 3, 4, 45, 48},
{29, 126, 244, 182, 1570, 1030, 193, 198, 88, 306, 556, 154, 343, 805, 338, 524, 519, 730, 1570, 24, 555, 929, 0, 0},
{1570, 47, 113, 1570, 203, 72, 250, 294, 1214, 994, 366, 464, 174, 257, 699, 473, 256, 320, 0, 13, 1015, 641, 33, 1570},
{40, 1570, 1570, 181, 375, 540, 208, 791, 81, 66, 338, 210, 271, 307, 174, 316, 339, 94, 15, 68, 2, 0, 1570, 28},
}
},
{
"RFX3_FIGLA_CAP-SELEX_TCGGCA40NAGC_AY_TRGYAACNNNNCASSTGNN_1_3",
19,
{
{929, 675, 412, 109, 1944, 1944, 9, 363, 275, 709, 957, 20, 1944, 4, 41, 40, 13, 155, 718},
{292, 61, 130, 1413, 21, 35, 1944, 454, 602, 538, 532, 1944, 0, 765, 847, 24, 18, 275, 403},
{213, 1269, 1944, 134, 457, 72, 42, 905, 605, 416, 333, 0, 23, 1178, 1096, 23, 1944, 825, 450},
{1944, 15, 64, 530, 371, 26, 115, 221, 461, 280, 122, 5, 130, 0, 0, 1944, 28, 688, 372},
}
},
{
"RFX3_HES7_CAP-SELEX_TGCCGG40NCAG_AY_NRGCAACNNNCRCGYGNN_1_3b1",
18,
{
{35, 680, 325, 239, 1630, 1630, 31, 189, 279, 484, 54, 1245, 20, 188, 34, 51, 152, 183},
{122, 88, 124, 1630, 32, 40, 1630, 561, 440, 275, 1630, 0, 1630, 65, 556, 49, 963, 532},
{26, 950, 1630, 38, 134, 49, 21, 765, 644, 817, 47, 385, 9, 1630, 34, 1630, 213, 713},
{1447, 17, 34, 260, 26, 61, 50, 115, 267, 53, 17, 64, 106, 19, 1074, 57, 301, 201},
}
},
{
"RFX3_HT-SELEX_TCCACC40NTTA_KS_NGTTGCCWAGCAACN_1_2",
15,
{
{108, 0, 2, 17, 127, 0, 27, 143, 2758, 1, 2, 2758, 2758, 0, 437},
{1597, 0, 4, 90, 2, 2758, 2758, 10, 18, 0, 2758, 0, 1, 2758, 948},
{717, 2758, 2, 4, 2758, 0, 120, 9, 144, 2758, 4, 78, 16, 4, 1230},
{336, 0, 2758, 2758, 24, 3, 1557, 2615, 7, 0, 42, 11, 3, 6, 143},
}
},
{
"RFX3_SREBF2_CAP-SELEX_TAAAGG40NGAC_AY_NNRGYAACNTCACGTGAY_1_3",
18,
{
{1174, 243, 595, 53, 32, 1887, 1887, 94, 1007, 75, 25, 1887, 2, 13, 27, 0, 1887, 5},
{504, 277, 24, 157, 1066, 2, 19, 1887, 138, 6, 1887, 8, 1887, 133, 190, 35, 60, 1071},
{65, 57, 1293, 1887, 149, 134, 395, 106, 671, 123, 5, 394, 154, 1887, 28, 1887, 114, 169},
{144, 1311, 77, 0, 822, 123, 20, 204, 71, 1887, 2, 6, 12, 0, 1887, 3, 223, 816},
}
},
{
"RFX3_SRF_CAP-SELEX_TTACGG40NCGC_AY_NRGYAACNNNNNCCTWWWNNGGN_1_3",
23,
{
{210, 675, 325, 301, 1462, 1462, 4, 280, 535, 342, 293, 467, 87, 88, 1288, 575, 1060, 353, 887, 496, 267, 55, 364},
{239, 148, 36, 1156, 71, 44, 1462, 452, 362, 382, 178, 356, 1462, 1462, 345, 216, 169, 184, 70, 317, 0, 134, 284},
{174, 787, 1462, 41, 276, 69, 16, 549, 168, 198, 387, 339, 143, 16, 817, 28, 198, 152, 143, 158, 1462, 1462, 291},
{839, 11, 0, 306, 304, 41, 154, 181, 397, 539, 604, 300, 14, 154, 1462, 887, 402, 1109, 362, 491, 24, 146, 523},
}
},
{
"RFX5_CREM_TCCCTT40NCAT_YLIII_NTGACGTCANNNGTTGCYRN_1_3",
20,
{
{3, 2, 2, 10, 0, 2, 0, 3, 10, 0, 2, 2, 3, 2, 2, 3, 2, 0, 5, 3},
{2, 2, 0, 3, 10, 0, 0, 10, 0, 5, 5, 5, 5, 2, 3, 7, 10, 5, 0, 5},
{3, 0, 10, 2, 0, 10, 0, 0, 2, 2, 2, 0, 10, 0, 2, 10, 0, 0, 5, 0},
{2, 10, 2, 10, 3, 0, 10, 2, 0, 3, 2, 3, 2, 10, 10, 5, 5, 5, 3, 2},
}
},
{
"RFX5_HOXA2_TCCCTT40NCAT_YJI_NGTTGCTAATTRN_1_3",
13,
{
{100, 342, 212, 186, 326, 92, 22, 697, 697, 48, 89, 388, 125},
{264, 140, 172, 180, 84, 697, 61, 51, 47, 155, 215, 30, 229},
{172, 697, 161, 127, 697, 134, 6, 85, 53, 670, 542, 309, 163},
{162, 156, 697, 697, 86, 210, 697, 32, 41, 697, 697, 46, 180},
}
},
{
"RFX5_HT-SELEX_TTGATG40NATC_KO_NGTTGCYRNNNGTTGCYRN_2_3",
19,
{
{3481, 1230, 513, 7167, 12638, 1469, 341, 30070, 7332, 3174, 808, 1633, 128, 3548, 10023, 558, 577, 27360, 6811},
{16005, 449, 745, 6045, 796, 34530, 11952, 958, 7223, 5227, 22239, 0, 138, 3129, 530, 35109, 14712, 1990, 6739},
{11476, 38921, 809, 667, 34346, 2859, 2552, 7957, 10261, 29684, 9613, 38866, 135, 114, 34865, 1338, 3133, 10157, 11755},
{8463, 316, 38905, 37033, 4589, 9496, 26600, 3409, 14609, 1340, 6765, 67, 39325, 38346, 3534, 8863, 23420, 3675, 14119},
}
},
{
"RFX5_HT-SELEX_TTGATG40NATC_KO_NYRRCAACSGTTGCYAN_2_3",
17,
{
{2427, 834, 3246, 1684, 556, 6238, 6619, 126, 646, 120, 370, 754, 2511, 594, 187, 6085, 1419},
{1555, 2656, 687, 1230, 6106, 335, 573, 6632, 3282, 960, 221, 563, 224, 6409, 3138, 645, 1140},
{1221, 647, 3242, 4803, 331, 1128, 446, 1107, 3105, 6690, 264, 112, 5982, 1523, 367, 367, 1279},
{1554, 3680, 463, 648, 2155, 1164, 526, 277, 632, 52, 6717, 6510, 346, 230, 3500, 1097, 2918},
}
},
{
"RFX5_OTP_TTGCAT40NTGG_YPIII_NGTTGCYNNNNNYAATTAN_1_3",
19,
{
{22, 46, 44, 37, 130, 70, 22, 189, 92, 43, 74, 51, 30, 325, 325, 11, 14, 325, 98},
{92, 26, 31, 35, 31, 325, 113, 22, 53, 69, 82, 89, 114, 72, 21, 68, 18, 9, 52},
{129, 325, 27, 34, 325, 37, 27, 79, 78, 136, 87, 88, 14, 58, 36, 7, 17, 54, 135},
{82, 21, 325, 325, 50, 107, 212, 35, 102, 77, 82, 97, 212, 56, 15, 325, 325, 39, 40},
}
},
{
"RFX5_TBX6_TCCCTT40NCAT_YAAII_NGTTGYYRNNNNGGTGTNRN_1_3",
20,
{
{93, 44, 11, 121, 321, 47, 23, 839, 258, 80, 172, 540, 527, 15, 24, 12, 295, 87, 803, 338},
{506, 15, 39, 243, 29, 825, 430, 45, 147, 138, 233, 93, 439, 27, 159, 0, 443, 339, 82, 217},
{312, 1240, 67, 42, 1240, 100, 116, 402, 467, 920, 380, 300, 1240, 1240, 13, 1240, 294, 414, 437, 376},
{329, 27, 1240, 1240, 81, 416, 811, 151, 368, 102, 456, 308, 198, 36, 1240, 3, 1240, 400, 139, 310},
}
},
{
"RFX5_TCF3_TCCCTT40NCAT_YIII_NGTTGCYAGGTGN_1_3",
13,
{
{163, 196, 204, 208, 556, 141, 12, 1808, 154, 100, 99, 294, 138},
{641, 87, 125, 317, 93, 1808, 1413, 15, 367, 116, 358, 119, 433},
{553, 1808, 243, 265, 1808, 386, 19, 205, 1808, 1808, 375, 1808, 379},
{452, 106, 1808, 1808, 331, 452, 396, 58, 570, 44, 1808, 106, 859},
}
},
{
"RFX7_HT-SELEX_TGAGTT40NCGG_KT_NGTTGCYAN_1_3",
9,
{
{0, 0, 0, 0, 95, 2, 0, 279, 37},
{164, 2, 24, 27, 0, 279, 115, 22, 106},
{63, 279, 0, 0, 279, 35, 13, 104, 27},
{58, 0, 279, 279, 38, 19, 164, 27, 109},
}
},
{
"RHOXF1_HT-SELEX_TTAGAA20NTA_AE_NTRAKCCN_1_4",
8,
{
{1463, 1705, 3332, 6380, 0, 155, 0, 1643},
{1699, 252, 0, 0, 0, 6380, 6380, 3128},
{856, 300, 3048, 0, 1813, 0, 44, 784},
{2362, 6380, 806, 60, 4567, 76, 970, 825},
}
},
{
"RORB_HT-SELEX_TTCGGG40NGAG_KS_AANTAGGTCAGTAGGTCA_2_4",
18,
{
{5587, 4905, 734, 241, 5366, 1, 13, 21, 36, 6004, 745, 68, 5682, 7, 13, 221, 9, 5903},
{463, 89, 1118, 562, 91, 3, 3, 234, 5294, 0, 1428, 151, 77, 3, 6, 300, 5967, 1},
{310, 377, 2926, 1249, 3331, 5993, 5999, 900, 16, 7, 5552, 226, 2572, 5988, 6000, 491, 56, 578},
{918, 3844, 1225, 5539, 12, 95, 22, 5666, 3031, 31, 369, 5948, 10, 176, 16, 5842, 202, 31},
}
},
{
"RUNX2_HT-SELEX_TACCTA40NTCC_AI_NAACCGCAAACCRCAN_2_4",
16,
{
{603, 1170, 1386, 20, 17, 459, 20, 1396, 1344, 1384, 103, 77, 488, 105, 1297, 726},
{281, 180, 113, 1538, 1537, 41, 1546, 11, 72, 90, 1565, 1550, 114, 1518, 168, 212},
{184, 625, 235, 64, 51, 2242, 16, 57, 365, 166, 122, 73, 1592, 118, 374, 586},
{774, 262, 52, 28, 26, 55, 39, 179, 44, 64, 33, 92, 75, 156, 173, 295},
}
},
{
"RUNX2_HT-SELEX_TACCTA40NTCC_AI_WAACCRCAAWAACCRCAN_2_4",
18,
{
{509, 860, 984, 3, 0, 358, 0, 960, 811, 734, 931, 977, 12, 28, 449, 38, 991, 519},
{231, 197, 60, 1085, 1085, 5, 1100, 67, 165, 84, 93, 84, 1100, 1105, 31, 1098, 95, 107},
{159, 609, 120, 10, 9, 1094, 10, 203, 457, 150, 207, 140, 15, 36, 946, 25, 202, 395},
{743, 190, 15, 3, 2, 46, 12, 107, 487, 420, 241, 15, 24, 11, 66, 73, 114, 271},
}
},
{
"RUNX2_HT-SELEX_TACCTA40NTCC_AI_WAACCRCAN_1_4",
9,
{
{3872, 6621, 6621, 0, 0, 1914, 0, 6621, 4202},
{1092, 556, 325, 6621, 6621, 36, 6621, 476, 677},
{326, 1215, 0, 0, 0, 4707, 0, 458, 1134},
{2748, 582, 0, 0, 0, 120, 0, 191, 607},
}
},
{
"RUNX3_FOXD2_TCATGT40NCTG_YWI_NWAACCGCAAARTAAACAN_2_3",
19,
{
{195, 454, 771, 856, 31, 40, 34, 14, 856, 849, 708, 470, 216, 845, 825, 856, 0, 817, 338},
{334, 60, 18, 7, 843, 854, 13, 843, 3, 11, 103, 7, 279, 104, 13, 2, 849, 17, 254},
{138, 11, 187, 31, 26, 4, 853, 3, 2, 29, 196, 387, 15, 2, 3, 10, 2, 26, 41},
{190, 391, 47, 15, 22, 24, 10, 47, 42, 0, 47, 0, 661, 109, 55, 5, 26, 61, 225},
}
},
{
"RUNX3_TBX6_TCATGT40NCTG_YAAII_NACCGCAAAAAGGTGTNAN_2_3",
19,
{
{223, 436, 5, 9, 266, 2, 434, 436, 425, 413, 388, 225, 14, 23, 30, 261, 92, 423, 156},
{39, 39, 450, 450, 25, 450, 44, 50, 64, 59, 169, 259, 61, 282, 0, 232, 122, 71, 96},
{103, 46, 4, 0, 423, 2, 85, 163, 109, 55, 99, 402, 443, 44, 439, 115, 133, 97, 106},
{85, 11, 0, 0, 18, 0, 23, 70, 113, 115, 239, 117, 32, 402, 2, 383, 103, 62, 92},
}
},
{
"Rhox11_HT-SELEX_TGGCCC20NCG_P_NGCTGTWAN_1_4",
9,
{
{238, 456, 396, 11, 115, 0, 654, 1385, 614},
{521, 192, 1385, 0, 0, 0, 0, 536, 338},
{125, 1385, 440, 0, 1385, 0, 0, 305, 43},
{501, 135, 73, 1385, 53, 1385, 730, 566, 390},
}
},
{
"SCRT1_HT-SELEX_TCTTAG20NATG_Y_NNGCAACAGGTGGNN_2_4",
15,
{
{472, 452, 30, 7, 1046, 1071, 1, 1075, 190, 0, 0, 154, 139, 187, 269},
{167, 203, 40, 1447, 35, 0, 1501, 0, 3, 0, 3, 42, 217, 302, 317},
{574, 89, 1400, 3, 0, 0, 0, 0, 1461, 1629, 2, 1302, 1034, 298, 118},
{111, 410, 519, 20, 24, 0, 0, 0, 5, 2, 1136, 255, 502, 467, 524},
}
},
{
"SCRT2_FLI1_TCTTTA40NTAGC_YYIII_NSCGGAAGYGCAACAGGTN_2_3",
19,
{
{363, 135, 202, 8, 9, 748, 661, 481, 64, 96, 15, 702, 732, 4, 735, 268, 44, 31, 127},
{70, 524, 722, 0, 34, 24, 64, 23, 214, 32, 721, 70, 2, 750, 30, 55, 37, 112, 128},
{207, 193, 31, 750, 749, 7, 27, 625, 45, 695, 31, 15, 27, 3, 4, 682, 716, 51, 300},
{111, 47, 7, 12, 28, 39, 287, 13, 518, 151, 85, 106, 37, 0, 23, 78, 53, 674, 196},
}
},
{
"SCRT2_TEAD4_TCTTTA40NTAGC_YJII_NKCAACAGGTGCATTCCN_2_3",
18,
{
{287, 66, 7, 987, 1025, 4, 1023, 162, 7, 1, 200, 196, 1000, 22, 183, 194, 82, 187},
{147, 110, 1009, 63, 2, 1023, 5, 71, 9, 76, 7, 922, 44, 9, 18, 984, 948, 101},
{80, 675, 4, 25, 2, 11, 1, 874, 1006, 5, 963, 295, 39, 24, 135, 95, 18, 132},
{511, 296, 46, 30, 9, 4, 8, 52, 54, 967, 26, 22, 23, 1021, 898, 119, 226, 606},
}
},
{
"SHOX_MEF2D_TGGTCG40NTCGG_YAEII_CCAATTATGG_1_3",
10,
{
{299, 76, 968, 968, 133, 56, 968, 718, 671, 265},
{968, 968, 167, 94, 0, 20, 10, 276, 204, 295},
{186, 74, 62, 17, 4, 3, 29, 512, 968, 968},
{474, 849, 241, 181, 968, 968, 111, 968, 127, 381},
}
},
{
"SIX1_HT-SELEX_TGGGCT40NGTT_KQ_NSRTATCRYN_1_4",
10,
{
{1097, 660, 785, 0, 4061, 0, 528, 2596, 1207, 925},
{1617, 3340, 559, 0, 0, 0, 4061, 431, 1807, 1024},
{962, 722, 3276, 978, 0, 28, 262, 1465, 988, 920},
{385, 747, 0, 4061, 0, 4061, 272, 517, 2254, 1192},
}
},
{
"SIX4_FLI1_TCCGAG40NAGCG_YYIII_NMGGAAGTATCN_1_3",
12,
{
{305, 310, 7, 7, 1686, 1686, 749, 29, 1686, 321, 737, 695},
{983, 1376, 12, 14, 35, 71, 46, 210, 367, 327, 1686, 243},
{259, 33, 1686, 1686, 14, 36, 1686, 199, 684, 336, 350, 507},
{139, 15, 15, 26, 33, 280, 0, 1686, 252, 1686, 711, 242},
}
},
{
"SMAD3_HT-SELEX_TGGGTA20NGA_AC_YGTCTAGACA_1_3",
10,
{
{554, 20, 103, 9, 0, 3491, 0, 3491, 20, 3491},
{1829, 16, 29, 3491, 46, 30, 10, 199, 3491, 434},
{87, 3491, 83, 11, 31, 22, 3491, 5, 10, 316},
{1662, 18, 3491, 6, 3491, 0, 3, 56, 20, 758},
}
},
{
"SOX10_HT-SELEX_TCCTCA40NAAC_KS_AACAATNNNNNATTGTT_1_4",
17,
{
{508, 508, 0, 508, 508, 11, 145, 64, 98, 68, 5, 508, 0, 1, 0, 2, 67},
{99, 0, 508, 0, 0, 0, 0, 121, 159, 258, 371, 0, 0, 0, 0, 0, 4},
{5, 0, 0, 0, 0, 0, 361, 258, 163, 117, 1, 0, 0, 0, 508, 0, 91},
{72, 3, 1, 0, 0, 508, 2, 64, 89, 65, 132, 12, 508, 508, 0, 508, 508},
}
},
{
"SOX10_HT-SELEX_TGATTT20NTTA_AF_AACAATRTKCAGWGTT_1_4",
16,
{
{282, 282, 0, 282, 282, 0, 92, 0, 0, 0, 282, 0, 0, 0, 0, 0},
{0, 0, 282, 0, 3, 0, 0, 0, 15, 282, 0, 0, 0, 0, 0, 0},
{0, 0, 0, 0, 0, 0, 190, 0, 132, 0, 0, 282, 0, 282, 0, 3},
{0, 0, 0, 0, 0, 282, 0, 282, 150, 0, 0, 0, 282, 0, 282, 282},
}
},
{
"SOX10_HT-SELEX_TGATTT20NTTA_AF_TGAATRTKCAGTCA_1_4",
14,
{
{0, 0, 701, 701, 0, 167, 0, 12, 0, 701, 0, 0, 0, 701},
{0, 3, 0, 0, 0, 0, 0, 15, 701, 0, 0, 0, 701, 5},
{0, 701, 0, 0, 0, 533, 0, 258, 0, 0, 701, 0, 0, 0},
{701, 0, 0, 0, 701, 6, 701, 442, 0, 0, 7, 701, 0, 0},
}
},
{
"SOX10_HT-SELEX_TTGCCA40NGTG_KAF_AACAATNNNNNNATTGTT_1_3",
18,
{
{2665, 2665, 0, 2665, 2665, 491, 763, 665, 791, 526, 273, 154, 2665, 2, 1, 46, 110, 885},
{863, 0, 2665, 2, 58, 86, 235, 592, 715, 611, 1140, 1486, 125, 112, 3, 38, 2, 961},
{1055, 2, 13, 0, 100, 109, 1516, 1131, 606, 730, 585, 232, 78, 39, 0, 2665, 0, 908},
{906, 99, 44, 0, 4, 2665, 151, 276, 553, 799, 667, 794, 495, 2665, 2665, 0, 2665, 2665},
}
},
{
"SOX11_TBX4_TGCCAG40NATA_YWII_NACAAWRNNNAGGTGTNRN_2_3",
19,
{
{174, 363, 82, 369, 363, 245, 113, 101, 144, 154, 372, 65, 6, 0, 0, 71, 23, 248, 103},
{66, 106, 364, 86, 128, 69, 45, 66, 72, 43, 11, 59, 13, 29, 1, 51, 115, 12, 114},
{103, 133, 113, 117, 97, 72, 263, 178, 105, 129, 46, 351, 384, 4, 387, 35, 136, 122, 86},
{43, 121, 100, 109, 110, 127, 66, 41, 65, 61, 33, 17, 12, 372, 0, 340, 113, 44, 84},
}
},
{
"SOX12_HT-SELEX_TTACTA40NAGG_KO_ACCGAACAATN_1_2",
11,
{
{854, 153, 48, 47, 854, 854, 0, 854, 854, 129, 198},
{267, 854, 854, 26, 26, 2, 854, 0, 91, 211, 210},
{109, 58, 34, 854, 2, 4, 0, 0, 44, 57, 305},
{138, 78, 56, 48, 1, 0, 3, 0, 20, 854, 141},
}
},
{
"SOX14_HT-SELEX_TACCTA30NTCC_AH_ACAATANCATTG_1_4",
12,
{
{2057, 0, 2057, 2057, 0, 2057, 940, 14, 2057, 0, 0, 5},
{21, 2057, 5, 726, 7, 14, 642, 2057, 0, 6, 0, 2},
{21, 11, 0, 0, 0, 76, 265, 4, 1, 0, 1, 2057},
{174, 0, 33, 4, 2057, 495, 210, 2, 1, 2057, 2057, 0},
}
},
{
"SOX14_HT-SELEX_TGTGAT40NGCA_KO_NGAACAATGN_1_3",
10,
{
{201, 602, 991, 991, 5, 991, 991, 0, 361, 203},
{396, 879, 1039, 114, 991, 24, 30, 0, 56, 225},
{215, 991, 739, 111, 73, 0, 26, 9, 991, 319},
{180, 929, 650, 315, 78, 23, 137, 991, 236, 244},
}
},
{
"SOX18_HT-SELEX_TCACGC40NACT_KP_NACAATGN_1_4",
8,
{
{153, 589, 0, 589, 589, 0, 188, 116},
{216, 33, 589, 139, 104, 374, 0, 287},
{168, 140, 0, 216, 67, 0, 589, 190},
{52, 94, 0, 27, 14, 589, 0, 0},
}
},
{
"SOX18_HT-SELEX_TGTGTC20NTGG_AE_AACAATNNCATTGTT_1_4",
15,
{
{2532, 2532, 0, 2532, 2532, 0, 596, 418, 85, 2532, 8, 8, 0, 8, 20},
{13, 0, 2532, 7, 71, 0, 59, 367, 2532, 0, 0, 0, 0, 0, 32},
{46, 24, 0, 0, 21, 0, 525, 861, 16, 0, 284, 8, 2532, 6, 32},
{0, 5, 0, 0, 0, 2532, 1352, 886, 67, 8, 2532, 2532, 0, 2532, 2532},
}
},
{
"SOX18_HT-SELEX_TGTGTC20NTGG_AE_ATCAATNNCATTGAT_1_4",
15,
{
{298, 8, 0, 298, 298, 0, 96, 51, 0, 298, 0, 0, 0, 298, 13},
{14, 0, 298, 0, 0, 0, 7, 36, 298, 0, 0, 0, 0, 0, 0},
{31, 0, 0, 0, 0, 0, 15, 132, 0, 0, 44, 0, 298, 6, 8},
{6, 298, 0, 0, 0, 298, 180, 78, 15, 0, 298, 298, 0, 5, 298},
}
},
{
"SOX4_HT-SELEX_TTGTTA40NGGT_KO_GAACAAAGRN_1_2",
10,
{
{3190, 5582, 5582, 0, 5582, 5582, 5582, 1018, 2093, 1775},
{1771, 951, 0, 5582, 1, 6, 120, 64, 1422, 1438},
{5582, 2047, 0, 37, 6, 11, 50, 5582, 3489, 1889},
{2286, 431, 9, 33, 0, 0, 2719, 83, 174, 480},
}
},
{
"SOX6_TBX21_CAP-SELEX_TTCATC40NCTT_AS_RGGTGTNNNNNNNNNYATTGT_1_2",
21,
{
{454, 228, 0, 14, 0, 134, 29, 351, 144, 149, 164, 198, 190, 108, 82, 138, 705, 112, 6, 44, 6},
{32, 157, 57, 141, 6, 164, 167, 57, 206, 134, 134, 115, 93, 126, 249, 389, 25, 23, 7, 20, 10},
{251, 705, 705, 15, 705, 110, 236, 223, 157, 175, 164, 170, 204, 192, 230, 113, 74, 34, 26, 705, 26},
{168, 186, 46, 705, 3, 705, 274, 75, 198, 248, 244, 222, 219, 279, 143, 317, 302, 705, 705, 2, 705},
}
},
{
"SOX6_TBX21_CAP-SELEX_TTCATC40NCTT_AS_RRGTGTNNNNNNNNACAATRN_1_2",
21,
{
{544, 284, 8, 8, 28, 274, 98, 431, 231, 234, 214, 254, 252, 353, 849, 12, 849, 849, 216, 355, 153},
{108, 219, 131, 205, 4, 330, 163, 116, 184, 189, 150, 178, 140, 123, 2, 849, 6, 32, 69, 122, 193},
{305, 565, 849, 22, 849, 188, 269, 213, 208, 200, 236, 198, 241, 229, 28, 89, 5, 37, 66, 494, 342},
{233, 150, 164, 849, 20, 849, 319, 89, 227, 226, 250, 218, 217, 144, 30, 162, 24, 89, 849, 192, 162},
}
},
{
"SOX7_HT-SELEX_TGAGGC20NGGA_AF_AACAATNNNNAKTGTT_1_3",
16,
{
{282, 282, 1, 282, 282, 0, 103, 74, 48, 55, 282, 1, 2, 1, 1, 2},
{1, 1, 282, 0, 0, 1, 5, 11, 51, 164, 0, 0, 0, 0, 1, 2},
{1, 0, 0, 0, 12, 0, 129, 44, 79, 5, 0, 105, 0, 282, 1, 2},
{0, 0, 0, 0, 1, 282, 45, 153, 104, 58, 1, 177, 282, 0, 282, 282},
}
},
{
"SOX8_HT-SELEX_TCGTCA40NCTA_KO_AGAACAATGN_1_2",
10,
{
{1827, 740, 1827, 1827, 3, 1827, 1827, 273, 1356, 300},
{1124, 414, 151, 0, 1827, 0, 43, 36, 208, 421},
{854, 1827, 263, 0, 35, 0, 0, 20, 1827, 912},
{724, 571, 222, 45, 70, 16, 36, 1827, 287, 193},
}
},
{
"SOX9_HT-SELEX_TGGGGT20NGGT_W_ATCAATRTKCAGWGAT_1_3",
16,
{
{174, 0, 0, 174, 174, 0, 55, 0, 5, 0, 174, 0, 0, 0, 174, 2},
{0, 0, 174, 0, 0, 0, 2, 0, 20, 174, 2, 0, 0, 4, 0, 2},
{0, 0, 0, 0, 0, 0, 119, 0, 100, 0, 0, 174, 0, 174, 0, 0},
{0, 174, 0, 0, 0, 174, 1, 174, 74, 2, 0, 2, 174, 0, 0, 174},
}
},
{
"SOX9_HT-SELEX_TGGGGT20NGGT_W_ATGAATRTKCAGWCAT_1_3",
16,
{
{554, 0, 0, 554, 554, 0, 166, 4, 53, 2, 554, 0, 0, 0, 554, 5},
{0, 0, 4, 0, 0, 0, 7, 0, 31, 554, 0, 0, 0, 554, 0, 0},
{2, 0, 554, 0, 0, 0, 388, 0, 329, 0, 2, 554, 0, 0, 0, 0},
{0, 554, 0, 0, 0, 554, 20, 554, 225, 0, 2, 2, 554, 0, 0, 554},
}
},
{
"SOX9_TBX21_TGCCCG40NCTG_YYI_NAGGTGTKGYATTGTTN_2_3",
17,
{
{1717, 4689, 482, 30, 38, 38, 176, 83, 242, 353, 4692, 41, 32, 122, 368, 680, 758},
{461, 96, 297, 44, 101, 48, 284, 1756, 621, 3313, 70, 42, 68, 143, 75, 811, 1640},
{2090, 1230, 4722, 5121, 39, 5103, 540, 2530, 4772, 249, 89, 37, 44, 5106, 51, 1153, 806},
{896, 280, 413, 42, 5103, 55, 4907, 2283, 666, 1717, 2113, 5153, 5139, 53, 5045, 4388, 1960},
}
},
{
"SOX9_TBX6_TGCCCG40NCTG_YAAII_NRACAATAGGTGTNRN_1_3",
16,
{
{822, 2057, 2593, 16, 2593, 2593, 22, 2593, 170, 14, 2, 25, 405, 230, 2135, 966},
{298, 231, 1, 2593, 2, 19, 63, 12, 1130, 12, 17, 1, 963, 440, 11, 175},
{1182, 536, 41, 33, 17, 127, 15, 842, 2593, 2593, 0, 2593, 77, 1084, 458, 948},
{291, 197, 40, 63, 3, 9, 2593, 102, 152, 2, 2593, 0, 2593, 840, 365, 504},
}
},
{
"SP2_HT-SELEX_TACGAA40NAGA_KV_NYWAGYCCCGCCCMCYN_2_3",
17,
{
{256, 53, 613, 753, 54, 34, 14, 16, 4, 82, 0, 5, 23, 402, 22, 109, 150},
{308, 171, 76, 84, 127, 456, 774, 786, 788, 52, 795, 793, 774, 390, 679, 221, 203},
{123, 57, 0, 33, 791, 8, 1, 13, 22, 780, 0, 26, 0, 22, 1, 0, 88},
{106, 608, 180, 67, 43, 327, 0, 8, 12, 45, 18, 7, 27, 17, 101, 503, 352},
}
},
{
"SPDEF_HT-SELEX_TAGAGA40NCGC_KW_NAMCCGGATGTN_1_3",
12,
{
{2808, 10505, 5377, 708, 2520, 0, 0, 10505, 1768, 5065, 404, 3363},
{2437, 940, 5128, 10505, 10505, 0, 0, 9, 1008, 2157, 5609, 1858},
{3108, 1707, 2185, 1122, 45, 10505, 10505, 0, 37, 10505, 395, 2969},
{2152, 4337, 726, 13, 0, 0, 0, 3, 10505, 374, 10505, 2315},
}
},
{
"SPDEF_HT-SELEX_TCATTG20NCG_AD_GTGGTCCCGGATYAT_2_3",
15,
{
{112, 148, 73, 16, 28, 15, 1, 0, 0, 0, 1271, 16, 11, 1216, 183},
{55, 21, 19, 11, 28, 1583, 1604, 1602, 0, 0, 8, 16, 648, 50, 164},
{664, 350, 673, 702, 11, 19, 8, 0, 703, 703, 0, 4, 1, 4, 125},
{154, 747, 180, 12, 945, 5, 1, 0, 0, 1, 5, 937, 553, 186, 770},
}
},
{
"SPDEF_HT-SELEX_TCATTG20NCG_AD_NCAGNAAGAMGTAWMM_3_3",
16,
{
{493, 129, 2189, 69, 828, 2329, 2329, 587, 2001, 1259, 0, 5, 2331, 1605, 888, 1430},
{334, 2103, 183, 36, 241, 8, 14, 37, 9, 1016, 84, 0, 0, 0, 1103, 875},
{1423, 183, 86, 2278, 532, 0, 33, 1838, 333, 15, 2334, 224, 17, 0, 4, 15},
{83, 62, 40, 44, 731, 2, 0, 12, 29, 60, 0, 2232, 102, 723, 409, 53},
}
},
{
"SPI1_HT-SELEX_TCCCCT20NCG_AD_AAAAAGCGGAAGTN_2_3",
14,
{
{3946, 4976, 5053, 5044, 4868, 49, 1793, 29, 0, 5105, 5122, 0, 21, 2535},
{555, 26, 2, 0, 4, 246, 4068, 1, 1, 2, 1, 184, 69, 288},
{1142, 377, 8, 0, 15, 5255, 727, 5300, 5330, 0, 1, 5246, 12, 733},
{476, 82, 30, 99, 524, 2, 1, 2, 0, 1, 5, 1, 4962, 1439},
}
},
{
"SPIB_HOXC10_TGGCTA40NTGCG_YAEIII_NWWWRHGGAAGTMRTAAAN_1_3",
19,
{
{70, 109, 114, 85, 18, 51, 1, 0, 137, 137, 0, 3, 51, 54, 5, 137, 137, 137, 41},
{19, 33, 0, 5, 9, 84, 0, 1, 0, 0, 6, 10, 86, 7, 13, 7, 8, 3, 38},
{39, 4, 5, 8, 119, 35, 137, 137, 0, 0, 137, 0, 0, 83, 3, 9, 9, 8, 38},
{10, 28, 23, 52, 7, 2, 1, 1, 0, 3, 0, 137, 30, 3, 137, 21, 5, 17, 20},
}
},
{
"SPIB_HOXC10_TGGCTA40NTGCG_YAEIII_YMATAAANNNACTTCCBCWWWN_2_3",
22,
{
{24, 101, 181, 52, 205, 205, 213, 97, 57, 69, 196, 4, 7, 0, 1, 1, 2, 15, 106, 63, 89, 51},
{88, 116, 36, 33, 29, 41, 36, 61, 94, 45, 31, 200, 0, 0, 220, 214, 58, 203, 25, 4, 20, 46},
{11, 24, 131, 24, 29, 24, 19, 20, 13, 34, 88, 41, 1, 0, 0, 1, 88, 43, 1, 7, 11, 39},
{129, 22, 84, 217, 70, 31, 34, 42, 57, 73, 17, 11, 219, 220, 3, 19, 75, 49, 107, 154, 122, 85},
}
},
{
"SPIB_TBX21_TTAGTG40NACC_YYI_NRGGTGTNANRNGGAAG_1_3",
17,
{
{106, 269, 41, 7, 7, 3, 47, 32, 353, 162, 87, 87, 19, 16, 353, 353, 28},
{34, 15, 32, 5, 24, 2, 68, 27, 3, 19, 52, 111, 20, 13, 17, 19, 58},
{143, 85, 353, 353, 12, 353, 63, 227, 42, 58, 266, 115, 353, 353, 41, 59, 353},
{70, 30, 35, 6, 353, 2, 353, 67, 11, 115, 29, 41, 16, 24, 26, 47, 28},
}
},
{
"SPIB_TBX4_TTAGTG40NACC_YWII_NAGGTGTNNNNNNNNGGAAGTN_1_3",
22,
{
{44, 248, 30, 1, 7, 2, 51, 9, 43, 45, 117, 144, 119, 40, 73, 8, 5, 248, 248, 7, 22, 71},
{19, 15, 51, 4, 37, 1, 36, 72, 26, 51, 20, 6, 6, 24, 81, 4, 3, 4, 5, 17, 23, 18},
{139, 102, 248, 248, 11, 248, 72, 101, 140, 110, 74, 39, 36, 168, 86, 248, 248, 16, 27, 248, 33, 106},
{45, 45, 19, 3, 248, 3, 248, 66, 39, 42, 36, 60, 87, 15, 7, 2, 6, 4, 11, 5, 248, 52},
}
},
{
"SREBF1_HT-SELEX_TCTCCT40NCCT_KT_NTCACGCCAY_1_4",
10,
{
{215, 266, 19, 518, 34, 191, 56, 99, 518, 18},
{110, 239, 518, 25, 518, 213, 518, 518, 30, 332},
{175, 128, 44, 90, 74, 518, 44, 359, 80, 20},
{19, 518, 58, 0, 68, 14, 134, 72, 4, 186},
}
},
{
"SREBF2_FLI1_TTCAGT40NTTTC_YYIII_NTCACGCCACCGGAWRYN_2_3",
18,
{
{184, 110, 72, 401, 29, 137, 52, 127, 444, 14, 68, 6, 4, 444, 317, 246, 54, 97},
{58, 107, 435, 76, 410, 79, 435, 399, 6, 442, 440, 11, 5, 1, 40, 57, 150, 150},
{193, 79, 72, 107, 73, 384, 60, 233, 38, 20, 6, 446, 446, 1, 0, 176, 41, 129},
{11, 402, 71, 69, 102, 67, 165, 44, 21, 14, 11, 22, 24, 17, 122, 56, 274, 70},
}
},
{
"SRF_HT-SELEX_TGAACG20NGA_Y_MCCATATAWGGN_1_4",
12,
{
{600, 2, 0, 717, 49, 717, 30, 717, 227, 4, 0, 169},
{117, 717, 717, 5, 0, 3, 3, 1, 6, 1, 2, 292},
{86, 0, 0, 22, 0, 2, 1, 0, 3, 717, 717, 53},
{121, 0, 5, 114, 717, 11, 717, 87, 490, 0, 1, 203},
}
},
{
"SRF_NKX6-1_TTCGAG40NCATT_YVIII_NCYWWWWWWGGNNATAATTRN_1_3",
21,
{
{78, 22, 1, 91, 68, 136, 43, 124, 70, 40, 14, 35, 30, 178, 38, 178, 178, 33, 60, 99, 43},
{22, 178, 147, 31, 12, 11, 54, 1, 27, 3, 12, 34, 75, 60, 48, 81, 16, 23, 73, 16, 61},
{45, 17, 1, 32, 5, 22, 19, 12, 15, 178, 178, 57, 52, 92, 11, 61, 19, 25, 173, 78, 28},
{33, 11, 31, 86, 110, 41, 135, 54, 107, 3, 22, 52, 20, 84, 178, 62, 18, 178, 178, 20, 46},
}
},
{
"SRF_TBX21_TAGGAC40NACA_YYI_CCWWWWWAGGTGTGAN_1_3",
16,
{
{64, 38, 172, 121, 209, 124, 195, 276, 4, 0, 12, 6, 32, 22, 276, 115},
{276, 276, 49, 19, 25, 55, 6, 7, 1, 1, 28, 3, 107, 86, 23, 47},
{49, 17, 83, 16, 94, 31, 24, 59, 276, 276, 6, 276, 21, 276, 103, 42},
{35, 92, 104, 154, 67, 152, 81, 55, 2, 1, 276, 2, 276, 133, 39, 73},
}
},
{
"SRF_TEAD4_TTCGAG40NCATT_YJII_CATTCCNNNCCWWWWWWGG_1_3",
19,
{
{20, 44, 13, 31, 22, 18, 16, 8, 13, 1, 2, 24, 12, 34, 15, 29, 15, 8, 5},
{44, 12, 8, 19, 44, 44, 4, 7, 8, 44, 44, 6, 3, 2, 6, 1, 9, 2, 1},
{15, 16, 4, 18, 12, 15, 6, 4, 8, 3, 1, 5, 0, 4, 3, 2, 5, 44, 44},
{7, 8, 44, 44, 12, 16, 18, 24, 15, 5, 11, 20, 33, 11, 29, 15, 29, 2, 6},
}
},
{
"Sox1_HT-SELEX_TGTCTA20NTCG_AC_TGAATNNNNATTCA_1_4",
14,
{
{0, 0, 417, 417, 0, 190, 129, 112, 85, 417, 0, 0, 0, 417},
{8, 0, 0, 9, 27, 5, 55, 115, 182, 0, 0, 0, 417, 11},
{11, 417, 0, 0, 0, 122, 140, 43, 0, 14, 14, 12, 0, 0},
{417, 0, 0, 0, 417, 100, 93, 146, 158, 0, 417, 417, 0, 0},
}
},
{
"Sox3_HT-SELEX_TGGGGT20NCG_Q_NATGAATKNYATTCATN_1_4",
17,
{
{1057, 5752, 13, 12, 5752, 5752, 1, 0, 1153, 1, 5752, 6, 7, 4, 5752, 592, 2317},
{427, 82, 2, 1, 1, 2, 2, 2, 1382, 2865, 1, 6, 6, 5752, 4, 45, 303},
{2420, 253, 1, 5752, 4, 3, 1, 4032, 2155, 8, 2, 1365, 4, 2, 4, 247, 2402},
{1848, 289, 5752, 0, 2, 2, 5752, 1720, 1062, 2887, 1, 5752, 5752, 2, 4, 5752, 729},
}
},
{
"TBX15_HT-SELEX_TACGTC40NTGC_AI_AGGTGTGAANTTCACACCT_2_4",
19,
{
{3013, 49, 0, 14, 1, 210, 49, 3033, 2868, 2412, 139, 1, 146, 2951, 1, 2996, 7, 4, 99},
{1, 112, 7, 117, 0, 142, 217, 0, 62, 5, 15, 0, 2496, 18, 2593, 6, 2524, 2523, 158},
{150, 4299, 4230, 58, 4633, 18, 4195, 6, 5, 464, 185, 5, 141, 92, 2, 4, 0, 0, 8},
{158, 158, 6, 3788, 0, 3887, 628, 0, 453, 378, 3896, 3919, 110, 5, 0, 0, 0, 20, 3900},
}
},
{
"TBX19_HT-SELEX_TACTAT40NATC_AI_NNTCRCACNTANGTGYGANN_2_3",
20,
{
{10247, 7363, 343, 13892, 23300, 76, 31154, 2675, 7973, 5455, 29962, 5373, 8127, 82, 278, 2765, 2535, 31606, 19937, 16038},
{5394, 4213, 1043, 24809, 456, 31489, 50, 29630, 15621, 4319, 1692, 7005, 1730, 2983, 20, 12022, 6135, 111, 4953, 5961},
{7955, 7813, 221, 9198, 12031, 96, 1899, 1507, 7432, 2831, 4295, 19801, 43953, 265, 48757, 694, 39866, 858, 4529, 5924},
{15259, 21130, 44289, 2402, 1889, 228, 27, 5303, 4383, 40120, 4116, 8983, 3921, 43499, 128, 26200, 13125, 235, 5442, 8228},
}
},
{
"TBX1_HT-SELEX_TACGGA40NGGC_AI_AGGTGTGAAAAAAGGTGTGA_3_4",
20,
{
{6790, 1576, 9, 9, 7, 58, 26, 7584, 7308, 7158, 6258, 6787, 7379, 1978, 8, 392, 5, 353, 54, 7565},
{23, 1003, 4, 113, 11, 414, 252, 7, 30, 349, 671, 1566, 3, 914, 12, 416, 0, 299, 173, 26},
{978, 6165, 7564, 64, 7557, 37, 5703, 5, 933, 937, 830, 1036, 302, 6353, 7526, 31, 7581, 18, 7545, 32},
{1855, 925, 26, 7491, 15, 7446, 1968, 0, 433, 1116, 2520, 1724, 239, 1298, 49, 7267, 0, 7570, 1622, 7},
}
},
{
"TBX1_HT-SELEX_TACGGA40NGGC_AI_YTCACACCTNNAGGTGTGAR_2_4",
20,
{
{730, 9, 329, 8622, 2, 8518, 8, 1720, 182, 3223, 2692, 7009, 542, 6, 16, 0, 243, 6, 8730, 5372},
{472, 7, 7981, 2, 8154, 10, 8298, 7767, 484, 4316, 2274, 1799, 2525, 82, 136, 0, 128, 135, 42, 97},
{767, 56, 573, 178, 20, 349, 22, 108, 296, 1047, 257, 794, 9882, 13640, 150, 13953, 93, 13381, 24, 4683},
{11227, 12141, 4, 216, 3, 22, 5, 636, 11588, 126, 4777, 83, 210, 1, 11750, 1, 11623, 688, 14, 1455},
}
},
{
"TBX20_HT-SELEX_TACTCA40NCTC_AI_AGGTGTGAAGGTGTGA_2_3",
16,
{
{17764, 2430, 18, 26, 19, 841, 972, 18652, 16680, 4616, 31, 90, 35, 569, 412, 18786},
{380, 929, 128, 783, 39, 898, 3081, 20, 413, 7530, 1802, 5837, 23, 1339, 3296, 61},
{2350, 17313, 18570, 98, 18661, 101, 16647, 194, 4666, 15598, 17689, 194, 18879, 85, 16860, 199},
{1111, 887, 80, 17478, 19, 17185, 4961, 93, 2720, 1481, 4072, 16249, 21, 16919, 4227, 54},
}
},
{
"TBX21_HT-SELEX_TACTGC40NGTC_AI_TNACACCTNNNAGGTGTNA_2_3",
19,
{
{362, 2735, 9452, 67, 9853, 184, 1312, 1384, 2851, 3262, 4483, 9483, 2379, 109, 54, 27, 1357, 438, 9769},
{1470, 5472, 149, 9112, 38, 9077, 8039, 2243, 3053, 2535, 1080, 349, 1932, 443, 1373, 11, 2732, 1038, 78},
{237, 1554, 2124, 52, 1111, 201, 1698, 614, 1789, 2994, 4004, 1716, 12765, 14960, 183, 15077, 225, 10048, 1022},
{13899, 354, 700, 16, 27, 94, 1926, 13172, 3915, 2961, 2546, 875, 1691, 253, 13971, 16, 12798, 2490, 199},
}
},
{
"TBX21_RUNX2_TTTAAG40NAGC_YII_NACCGCANNNAGGTGYNAN_2_3",
19,
{
{40, 343, 39, 29, 117, 39, 342, 42, 271, 283, 339, 39, 3, 2, 1, 9, 226, 343, 82},
{18, 73, 342, 345, 104, 341, 66, 260, 26, 12, 15, 66, 14, 37, 19, 240, 34, 4, 29},
{41, 124, 43, 33, 313, 35, 54, 36, 39, 23, 38, 318, 347, 0, 349, 18, 59, 16, 13},
{251, 35, 35, 31, 103, 28, 40, 11, 13, 30, 14, 53, 4, 345, 6, 104, 30, 42, 226},
}
},
{
"TBX2_HT-SELEX_TACCCA40NTGT_KT_NAGGTGTGAN_1_3",
10,
{
{183, 770, 222, 0, 10, 6, 83, 40, 770, 119},
{182, 354, 463, 38, 325, 0, 295, 575, 406, 198},
{273, 367, 770, 770, 31, 770, 89, 770, 1017, 261},
{132, 472, 225, 1, 770, 0, 770, 353, 454, 192},
}
},
{
"TBX3_HT-SELEX_TAAGCC40NAGT_AR_AGGTGTNR_1_4",
8,
{
{6053, 933, 0, 0, 0, 1084, 313, 3264},
{563, 1810, 0, 730, 0, 887, 1968, 518},
{2032, 6053, 6053, 0, 6053, 757, 2016, 2788},
{1148, 722, 0, 6053, 0, 6053, 1755, 658},
}
},
{
"TBX3_ONECUT1_TCACGA40NTTA_YJII_NAGGTGTKANNNNNATCGATN_2_3",
21,
{
{1020, 1698, 314, 98, 15, 18, 119, 82, 1742, 921, 649, 282, 344, 451, 1713, 89, 125, 139, 1803, 152, 161},
{123, 136, 267, 23, 355, 8, 271, 459, 67, 185, 348, 302, 114, 258, 49, 61, 1633, 119, 61, 209, 543},
{408, 420, 1605, 1769, 74, 1801, 40, 1251, 154, 190, 544, 481, 722, 426, 187, 53, 118, 1783, 119, 73, 308},
{259, 276, 148, 43, 1746, 19, 1665, 432, 106, 513, 269, 745, 630, 675, 84, 1784, 719, 114, 109, 1774, 797},
}
},
{
"TBX4_IRF8_TGCAGG40NTCG_YQIIII_NCGAAACNNNNNNYNACACCYN_1_3",
22,
{
{269, 38, 21, 993, 993, 993, 95, 50, 234, 699, 413, 532, 38, 136, 475, 993, 39, 993, 43, 113, 181, 206},
{338, 993, 2, 17, 2, 7, 993, 694, 69, 160, 232, 249, 730, 382, 324, 340, 993, 26, 993, 993, 321, 249},
{136, 25, 993, 4, 7, 3, 279, 19, 603, 92, 153, 83, 180, 115, 122, 248, 7, 153, 35, 250, 122, 193},
{250, 243, 12, 4, 91, 23, 13, 229, 87, 41, 195, 129, 45, 611, 71, 259, 40, 6, 12, 267, 672, 345},
}
},
{
"TBX4_TEAD4_TGCAGG40NTCG_YJII_NGGAATGYNNNNAGGTGTK_2_3",
19,
{
{276, 160, 12, 731, 805, 1, 10, 36, 198, 155, 190, 251, 680, 171, 39, 201, 480, 213, 142},
{144, 12, 28, 134, 1, 30, 43, 444, 124, 164, 129, 110, 180, 183, 75, 429, 15, 228, 233},
{86, 781, 797, 7, 0, 8, 767, 23, 350, 332, 325, 276, 377, 747, 785, 99, 755, 256, 408},
{300, 13, 15, 298, 8, 800, 231, 358, 135, 156, 162, 169, 240, 218, 92, 767, 32, 690, 332},
}
},
{
"TCF12_HT-SELEX_TTTGAG40NATT_KS_NCACSTGN_1_3",
8,
{
{2081, 0, 6991, 0, 329, 0, 0, 825},
{1784, 6991, 0, 6991, 4585, 0, 0, 3605},
{2341, 0, 0, 535, 2406, 0, 6991, 989},
{785, 0, 0, 1320, 0, 6991, 162, 1573},
}
},
{
"TCF12_TBX21_TGGTCC40NTTC_YYI_NCACCTGNNNNNNNNNNNTCACACCTN_1_3",
27,
{
{402, 11, 773, 10, 30, 17, 120, 56, 147, 222, 168, 149, 166, 172, 158, 199, 152, 126, 55, 247, 773, 2, 773, 7, 50, 35, 79},
{172, 773, 12, 773, 773, 57, 182, 403, 307, 314, 320, 343, 315, 318, 276, 269, 275, 173, 291, 773, 101, 773, 7, 773, 773, 166, 185},
{150, 6, 12, 21, 73, 2, 773, 102, 148, 117, 135, 144, 150, 125, 178, 135, 148, 121, 40, 227, 233, 1, 31, 9, 38, 15, 355},
{49, 11, 9, 32, 14, 773, 141, 211, 171, 119, 149, 137, 141, 158, 160, 169, 198, 352, 773, 45, 83, 2, 3, 1, 31, 773, 154},
}
},
{
"TCF15_TBX21_TCTCTG40NGAA_YYI_NCATATGNNAGGTGTGAN_1_3",
18,
{
{597, 63, 1238, 6, 1238, 8, 0, 137, 86, 1238, 183, 3, 84, 0, 65, 238, 1238, 820},
{441, 1238, 13, 869, 226, 59, 1, 90, 229, 7, 437, 74, 28, 0, 528, 929, 4, 124},
{149, 2, 49, 988, 1015, 12, 1238, 213, 484, 183, 1238, 1238, 3, 1238, 13, 1238, 1011, 75},
{50, 5, 10, 1238, 9, 1238, 16, 798, 438, 46, 350, 23, 1238, 0, 1238, 697, 6, 219},
}
},
{
"TCF4_TEAD4_TTTCAC40NGTG_YJII_NCAGGTGNNNNNNGGWATGN_1_3",
20,
{
{32, 11, 187, 5, 45, 4, 8, 13, 37, 33, 49, 58, 45, 41, 12, 116, 187, 28, 27, 12},
{51, 187, 5, 41, 37, 8, 4, 57, 42, 39, 25, 35, 31, 34, 55, 42, 41, 54, 45, 80},
{77, 6, 5, 187, 187, 0, 187, 60, 73, 62, 54, 64, 52, 187, 187, 34, 90, 79, 187, 23},
{27, 4, 3, 12, 4, 187, 5, 57, 35, 52, 59, 30, 59, 32, 59, 71, 29, 187, 62, 72},
}
},
{
"TCF7_FOXD2_TCGGGT40NAAG_YWI_ATCAAANNNNNRTAAACAN_2_3",
19,
{
{207, 174, 62, 217, 218, 214, 46, 27, 118, 181, 118, 135, 81, 219, 221, 221, 11, 211, 81},
{43, 53, 209, 39, 66, 68, 18, 148, 10, 9, 31, 24, 128, 21, 22, 6, 221, 9, 79},
{26, 46, 58, 25, 21, 32, 150, 35, 9, 27, 29, 85, 9, 4, 6, 15, 3, 13, 27},
{65, 205, 35, 51, 73, 48, 10, 14, 86, 6, 45, 12, 183, 59, 10, 5, 25, 31, 36},
}
},
{
"TCF7_PAX2_TGAAGA40NACAG_YZII_GTCACGCNYSNNYGATCAAA_2_3",
20,
{
{28, 173, 70, 562, 22, 69, 13, 259, 48, 14, 364, 184, 119, 82, 562, 74, 9, 568, 513, 552},
{95, 210, 543, 20, 538, 12, 545, 69, 142, 282, 13, 217, 219, 3, 45, 64, 575, 45, 235, 72},
{522, 29, 23, 59, 4, 562, 243, 73, 11, 286, 198, 97, 31, 558, 41, 111, 13, 25, 69, 198},
{119, 488, 222, 40, 182, 5, 14, 174, 409, 42, 1, 77, 313, 14, 3, 564, 53, 35, 106, 112},
}
},
{
"TCFL5_HT-SELEX_40NTTTAATTTATT_KAL_NCACGYGCAN_1_3b0",
10,
{
{2810, 0, 72543, 0, 1566, 1765, 3520, 1593, 72543, 10588},
{10582, 72543, 0, 72543, 0, 57092, 657, 72543, 44394, 47538},
{22297, 0, 29710, 0, 72543, 0, 72543, 4594, 19096, 5747},
{36854, 0, 9359, 1643, 0, 15451, 0, 635, 25921, 8670},
}
},
{
"TEAD1_HT-SELEX_TCTTAG20NATG_W_RCATTCCNNRCATWCCN_2_4",
17,
{
{166, 88, 253, 0, 55, 6, 11, 99, 55, 156, 101, 253, 0, 78, 11, 23, 116},
{5, 287, 0, 0, 7, 324, 286, 12, 78, 17, 280, 0, 0, 6, 307, 283, 25},
{120, 6, 0, 0, 0, 21, 6, 53, 85, 135, 18, 2, 8, 25, 31, 2, 47},
{14, 2, 0, 282, 262, 19, 81, 106, 78, 5, 4, 1, 277, 187, 23, 71, 92},
}
},
{
"TEAD3_HT-SELEX_TATAAG40NAAG_AI_RMATWCCA_1_3",
8,
{
{12530, 2524, 21444, 0, 4566, 0, 0, 21444},
{66, 18920, 0, 0, 23, 21444, 21444, 1039},
{8913, 441, 0, 0, 969, 0, 0, 8654},
{1109, 0, 0, 21444, 16878, 0, 4, 13663},
}
},
{
"TEAD4_ALX4_CAP-SELEX_TGGCAA40NACT_AY_GGAATGNNNNNYTAATTA_1_3",
18,
{
{30, 3, 155, 155, 0, 12, 24, 12, 110, 100, 48, 5, 35, 155, 155, 0, 23, 155},
{9, 23, 11, 0, 3, 17, 41, 38, 7, 33, 48, 88, 32, 31, 3, 4, 33, 15},
{155, 155, 3, 1, 14, 155, 20, 29, 11, 13, 26, 5, 10, 8, 0, 7, 5, 40},
{11, 6, 43, 4, 155, 13, 71, 76, 27, 8, 33, 67, 155, 9, 0, 155, 155, 33},
}
},
{
"TEAD4_ALX4_CAP-SELEX_TGGCAA40NACT_AY_RCATWCYNNNNTAATYRNATTA_1_3",
22,
{
{45, 27, 126, 0, 57, 44, 5, 16, 20, 14, 38, 28, 126, 126, 3, 1, 59, 59, 126, 0, 11, 126},
{0, 126, 4, 3, 0, 126, 114, 19, 39, 53, 42, 0, 0, 0, 5, 71, 25, 20, 0, 3, 33, 0},
{82, 14, 8, 3, 39, 46, 6, 36, 14, 33, 9, 2, 2, 6, 2, 9, 68, 43, 23, 0, 0, 0},
{23, 2, 0, 126, 69, 13, 12, 56, 54, 27, 37, 126, 16, 0, 126, 55, 40, 4, 8, 126, 126, 0},
}
},
{
"TEAD4_CEBPB_CAP-SELEX_TGACTC40NTCA_AY_NTTRCGYAANNNNNNGGAATGY_1_3",
22,
{
{659, 2, 0, 232, 19, 34, 7, 1111, 1111, 6, 436, 258, 240, 216, 348, 183, 46, 1111, 1111, 0, 10, 69},
{67, 1, 0, 3, 1111, 3, 730, 22, 0, 410, 292, 361, 396, 175, 302, 27, 103, 253, 0, 46, 59, 610},
{378, 0, 68, 879, 26, 1111, 2, 16, 3, 69, 291, 288, 220, 338, 136, 1111, 1111, 0, 0, 9, 1111, 75},
{7, 1111, 1111, 21, 24, 3, 381, 0, 0, 627, 93, 204, 255, 383, 326, 15, 24, 409, 23, 1111, 256, 502},
}
},
{
"TEAD4_CEBPD_CAP-SELEX_TGAGGC40NGGA_AY_NTTRCGYAANNNNNNNNRGWATGY_1_3",
24,
{
{954, 5, 4, 599, 13, 47, 110, 1640, 1640, 14, 676, 382, 399, 485, 491, 641, 429, 339, 261, 1226, 1640, 6, 47, 48},
{159, 0, 5, 2, 1640, 3, 1267, 59, 0, 556, 509, 574, 413, 473, 377, 374, 538, 27, 408, 153, 10, 128, 162, 896},
{502, 3, 7, 1041, 0, 1640, 0, 0, 0, 205, 234, 378, 370, 305, 303, 321, 239, 1301, 1640, 11, 30, 4, 1640, 80},
{26, 1640, 1640, 85, 6, 1, 373, 0, 1, 864, 221, 306, 458, 377, 469, 304, 435, 39, 179, 414, 30, 1640, 404, 744},
}
},
{
"TEAD4_CEBPD_CAP-SELEX_TGAGGC40NGGA_AY_NTTRCGYAANNNNNNNRGWATGY_1_3",
23,
{
{1090, 2, 0, 645, 9, 65, 83, 2225, 2225, 20, 892, 712, 451, 400, 467, 665, 620, 408, 1549, 2225, 12, 29, 159},
{217, 15, 3, 3, 2225, 12, 1795, 157, 11, 798, 571, 571, 917, 445, 418, 385, 134, 393, 361, 38, 134, 124, 1101},
{873, 10, 147, 1580, 0, 2225, 4, 0, 11, 305, 254, 535, 484, 604, 447, 455, 1605, 2225, 12, 16, 35, 2225, 130},
{45, 2225, 2225, 171, 84, 26, 430, 3, 0, 1101, 508, 406, 372, 776, 893, 720, 72, 323, 675, 51, 2225, 770, 1124},
}
},
{
"TEAD4_CLOCK_CAP-SELEX_TCTTGA40NGTG_AY_NCACGTGNNNNNNCATWCC_1_3",
19,
{
{109, 18, 198, 28, 75, 1, 28, 21, 46, 64, 35, 90, 101, 72, 198, 0, 84, 42, 22},
{23, 198, 3, 198, 7, 32, 7, 67, 50, 80, 79, 43, 33, 198, 0, 12, 1, 198, 198},
{59, 8, 5, 28, 198, 24, 198, 21, 51, 9, 42, 27, 65, 17, 6, 0, 31, 26, 0},
{7, 18, 0, 48, 6, 198, 56, 90, 52, 46, 42, 39, 0, 21, 0, 198, 114, 0, 105},
}
},
{
"TEAD4_DLX2_CAP-SELEX_TGTGCT40NCGG_AY_RCATTCYNNNCAATTA_1_2",
16,
{
{328, 304, 598, 16, 513, 67, 113, 211, 181, 136, 101, 598, 598, 11, 8, 598},
{53, 598, 8, 1, 9, 598, 384, 126, 117, 123, 598, 153, 68, 6, 70, 28},
{271, 92, 70, 10, 150, 127, 51, 135, 159, 202, 73, 117, 18, 8, 1, 19},
{73, 4, 0, 598, 598, 167, 214, 127, 142, 137, 459, 123, 30, 598, 598, 74},
}
},
{
"TEAD4_DLX2_CAP-SELEX_TGTGCT40NCGG_AY_RCATTCYNNNNCAATTA_1_2",
17,
{
{121, 64, 230, 14, 136, 22, 20, 79, 56, 81, 60, 51, 230, 230, 5, 14, 230},
{12, 230, 1, 4, 6, 230, 154, 46, 60, 50, 52, 230, 16, 9, 7, 0, 1},
{109, 24, 20, 2, 35, 24, 4, 48, 56, 39, 74, 15, 16, 0, 0, 6, 19},
{25, 9, 1, 230, 230, 35, 76, 57, 57, 59, 43, 484, 8, 23, 230, 230, 20},
}
},
{
"TEAD4_DLX3_CAP-SELEX_TCGAGA40NGAT_AY_RCATTCNNNNNTAATKR_1_3",
17,
{
{1633, 722, 3632, 63, 2764, 87, 120, 879, 854, 885, 879, 580, 3632, 3632, 323, 751, 1721},
{149, 3632, 17, 14, 84, 3632, 2468, 669, 1012, 972, 964, 510, 92, 32, 454, 920, 397},
{1999, 299, 431, 12, 1208, 626, 68, 823, 847, 1073, 1085, 57, 852, 17, 583, 1277, 1911},
{178, 9, 3, 3632, 3632, 243, 976, 1261, 919, 702, 704, 3632, 104, 7, 3632, 2354, 714},
}
},
{
"TEAD4_ELK1_CAP-SELEX_TGACGA40NGCA_AY_RCCGGANRNNCGGWATKN_1_3",
18,
{
{1055, 187, 7, 1, 0, 1212, 416, 448, 0, 3, 8, 2, 0, 426, 1212, 14, 7, 363},
{33, 1212, 1212, 3, 0, 2, 368, 8, 8, 1076, 1212, 4, 15, 12, 3, 0, 20, 423},
{158, 150, 0, 1212, 1212, 2, 0, 764, 123, 134, 18, 1212, 1212, 14, 0, 27, 989, 21},
{55, 73, 5, 1, 0, 0, 430, 83, 1083, 0, 37, 0, 111, 786, 49, 1212, 223, 405},
}
},
{
"TEAD4_ELK3_CAP-SELEX_TGGGCG40NCGT_AY_NCCGGAANNNNNNNMATWCC_1_3b1",
20,
{
{646, 119, 46, 27, 21, 775, 775, 92, 37, 235, 284, 261, 196, 271, 225, 775, 3, 362, 169, 107},
{10, 775, 775, 13, 8, 4, 23, 21, 106, 63, 163, 170, 282, 25, 550, 27, 6, 0, 775, 775},
{87, 106, 12, 775, 775, 0, 0, 651, 8, 263, 190, 123, 133, 468, 31, 22, 0, 74, 61, 51},
{32, 40, 30, 33, 0, 9, 64, 11, 624, 214, 139, 221, 164, 10, 1, 21, 775, 414, 37, 553},
}
},
{
"TEAD4_EOMES_CAP-SELEX_TGTCGT40NGCG_AY_NGYGNNAMATWCYNNTMRCRCN_1_3",
22,
{
{121, 118, 43, 43, 132, 129, 619, 172, 619, 21, 225, 185, 29, 104, 198, 149, 194, 405, 7, 350, 114, 121},
{117, 199, 233, 0, 218, 175, 14, 448, 51, 0, 0, 619, 391, 152, 103, 164, 425, 28, 619, 0, 619, 179},
{229, 619, 1, 619, 61, 158, 84, 0, 8, 13, 106, 89, 0, 135, 100, 21, 167, 214, 25, 269, 95, 150},
{152, 93, 386, 0, 208, 158, 19, 6, 31, 619, 394, 83, 228, 228, 218, 619, 151, 47, 57, 41, 72, 169},
}
},
{
"TEAD4_EOMES_CAP-SELEX_TGTCGT40NGCG_AY_RGAATGYGTGA_1_3",
11,
{
{286, 98, 832, 832, 0, 12, 4, 114, 295, 199, 832},
{0, 246, 132, 6, 49, 51, 350, 45, 326, 390, 112},
{546, 832, 0, 0, 155, 832, 0, 832, 146, 832, 104},
{161, 19, 282, 37, 832, 51, 483, 63, 832, 508, 171},
}
},
{
"TEAD4_ESRRB_CAP-SELEX_TCGATC40NTAT_AY_RCATTCYNNNNCAAGGTCAN_2_2",
20,
{
{177, 111, 373, 3, 237, 80, 40, 104, 90, 96, 105, 82, 373, 377, 8, 4, 55, 8, 357, 124},
{40, 351, 7, 2, 10, 317, 199, 66, 74, 83, 46, 331, 0, 2, 5, 0, 11, 354, 0, 92},
{192, 59, 52, 0, 84, 77, 13, 75, 107, 99, 115, 104, 44, 20, 363, 377, 36, 22, 92, 43},
{29, 0, 0, 381, 341, 91, 166, 134, 109, 102, 114, 92, 2, 4, 58, 0, 361, 46, 4, 121},
}
},
{
"TEAD4_ESRRB_CAP-SELEX_TCGATC40NTAT_AY_RCATWCNNNNNNAGGTCA_1_2",
18,
{
{81, 62, 181, 1, 76, 47, 23, 41, 36, 40, 38, 147, 181, 7, 9, 25, 8, 181},
{14, 181, 0, 6, 0, 181, 122, 29, 57, 44, 92, 5, 0, 13, 0, 0, 181, 3},
{100, 28, 14, 0, 28, 39, 8, 49, 49, 31, 30, 16, 5, 181, 181, 7, 0, 31},
{10, 0, 0, 181, 105, 75, 29, 61, 39, 66, 22, 13, 7, 42, 0, 181, 29, 0},
}
},
{
"TEAD4_ETV1_CAP-SELEX_TGCGAA40NAGC_AY_RSCGGAAATRCM_1_2",
12,
{
{164, 30, 36, 17, 0, 224, 224, 224, 0, 122, 74, 63},
{40, 183, 224, 0, 1, 0, 44, 8, 11, 7, 224, 161},
{60, 41, 3, 224, 224, 7, 2, 73, 1, 102, 76, 27},
{39, 19, 0, 34, 22, 11, 18, 26, 224, 43, 55, 41},
}
},
{
"TEAD4_ETV7_CAP-SELEX_TGCAGA40NGAC_AY_RGAATGCGGAARYNNNTCCN_2_3",
20,
{
{174, 46, 410, 449, 1, 7, 19, 21, 0, 425, 415, 113, 74, 203, 10, 54, 0, 19, 19, 57},
{26, 75, 48, 14, 35, 13, 438, 2, 2, 31, 24, 26, 140, 73, 237, 6, 0, 444, 431, 77},
{263, 417, 2, 3, 11, 438, 10, 448, 447, 0, 5, 333, 26, 124, 10, 108, 4, 14, 11, 217},
{17, 18, 81, 23, 433, 14, 2, 0, 16, 39, 58, 16, 263, 49, 195, 282, 450, 34, 26, 100},
}
},
{
"TEAD4_FOXI1_CAP-SELEX_TACATC40NATA_AX_GGWATGYGTMAACA_1_3b1",
14,
{
{26, 0, 81, 134, 3, 4, 11, 32, 43, 67, 134, 134, 7, 134},
{7, 24, 0, 0, 0, 1, 74, 19, 29, 67, 64, 10, 134, 18},
{134, 134, 0, 4, 0, 134, 2, 134, 29, 0, 1, 19, 0, 42},
{5, 5, 53, 3, 134, 18, 60, 11, 134, 0, 33, 18, 35, 21},
}
},
{
"TEAD4_FOXI1_CAP-SELEX_TACATC40NATA_AX_RCATWCCNNNNNNNNNNNNNNRTMAACA_1_3b1",
28,
{
{106, 20, 185, 0, 12, 0, 5, 69, 29, 61, 17, 52, 58, 27, 33, 9, 55, 59, 56, 66, 29, 58, 94, 112, 185, 185, 11, 185},
{7, 185, 7, 0, 4, 185, 185, 4, 70, 39, 77, 69, 50, 74, 29, 114, 54, 45, 28, 58, 100, 38, 53, 73, 63, 11, 185, 12},
{79, 3, 11, 0, 1, 24, 0, 78, 24, 41, 25, 6, 36, 28, 92, 37, 43, 35, 36, 31, 9, 127, 18, 4, 8, 51, 3, 20},
{4, 0, 4, 185, 173, 0, 41, 34, 63, 45, 67, 58, 41, 55, 31, 26, 33, 46, 64, 30, 47, 2, 185, 0, 14, 9, 35, 6},
}
},
{
"TEAD4_FOXI1_CAP-SELEX_TACATC40NATA_AX_RCATWCCNNNNNNNNNNNNNRTMAACA_1_3b1",
27,
{
{59, 3, 249, 0, 74, 0, 13, 118, 59, 70, 81, 63, 71, 66, 59, 18, 62, 107, 92, 35, 93, 25, 169, 249, 249, 0, 249},
{0, 249, 11, 17, 4, 249, 249, 27, 72, 54, 91, 99, 92, 56, 69, 106, 84, 63, 88, 126, 12, 52, 80, 74, 27, 249, 9},
{190, 6, 4, 3, 15, 36, 0, 67, 54, 93, 55, 41, 42, 34, 82, 42, 33, 46, 32, 15, 156, 13, 13, 6, 31, 0, 23},
{21, 0, 0, 249, 175, 0, 32, 37, 64, 32, 23, 47, 44, 92, 40, 83, 70, 34, 37, 73, 0, 249, 0, 9, 37, 43, 1},
}
},
{
"TEAD4_FOXI1_CAP-SELEX_TACATC40NATA_AX_RCATWCCNNNNNNNNNNNNRTMAACA_1_3b1",
26,
{
{101, 33, 151, 0, 26, 0, 5, 92, 31, 52, 54, 50, 47, 56, 39, 32, 70, 57, 47, 46, 49, 100, 151, 151, 10, 151},
{5, 151, 0, 6, 0, 151, 151, 11, 44, 75, 26, 69, 46, 35, 43, 34, 30, 42, 53, 24, 46, 50, 90, 14, 151, 4},
{49, 0, 0, 3, 3, 0, 7, 12, 38, 10, 56, 18, 30, 26, 40, 48, 42, 41, 25, 105, 42, 0, 0, 5, 4, 0},
{11, 0, 4, 151, 125, 4, 28, 35, 38, 14, 14, 14, 28, 33, 29, 36, 8, 11, 26, 9, 151, 0, 0, 1, 26, 0},
}
},
{
"TEAD4_FOXI1_CAP-SELEX_TACATC40NATA_AX_RCATWCCNNNNNNNNNNNRTMAACA_1_3b1",
25,
{
{29, 9, 46, 2, 7, 0, 0, 26, 3, 20, 9, 4, 4, 13, 12, 32, 4, 1, 8, 78, 23, 46, 46, 8, 46},
{0, 46, 0, 3, 12, 46, 46, 4, 23, 18, 22, 18, 14, 0, 22, 5, 8, 32, 7, 49, 23, 40, 18, 46, 1},
{17, 0, 15, 0, 0, 1, 3, 9, 10, 8, 4, 5, 18, 26, 6, 4, 24, 0, 38, 23, 0, 5, 4, 0, 6},
{0, 0, 12, 46, 39, 11, 11, 7, 11, 0, 11, 18, 11, 8, 5, 5, 10, 13, 0, 46, 9, 10, 10, 0, 4},
}
},
{
"TEAD4_GATA3_CAP-SELEX_TGGGTA40NTGT_AY_NGATAASNNNRGWATGY_1_3",
17,
{
{156, 5, 267, 0, 267, 267, 20, 97, 96, 107, 45, 55, 220, 267, 2, 0, 43},
{19, 43, 0, 4, 2, 24, 112, 34, 42, 46, 0, 16, 37, 14, 17, 0, 112},
{0, 267, 15, 8, 8, 0, 156, 125, 85, 31, 223, 267, 5, 14, 6, 267, 27},
{96, 9, 0, 267, 45, 59, 0, 11, 44, 83, 17, 23, 48, 7, 267, 41, 155},
}
},
{
"TEAD4_HES7_CAP-SELEX_TAGTGC40NATG_AX_GGWATGYNNNNCRCGYGY_1_2",
18,
{
{171, 51, 339, 602, 7, 4, 41, 133, 131, 97, 152, 117, 358, 31, 117, 30, 52, 54},
{26, 84, 81, 13, 28, 42, 288, 88, 112, 114, 109, 602, 20, 602, 12, 213, 20, 285},
{602, 602, 15, 42, 20, 602, 79, 269, 177, 280, 264, 181, 244, 23, 602, 31, 602, 207},
{50, 99, 263, 14, 602, 154, 314, 112, 182, 112, 77, 74, 43, 90, 24, 389, 36, 318},
}
},
{
"TEAD4_HES7_CAP-SELEX_TAGTGC40NATG_AX_RCATTCCNNCRCGYGYN_1_2",
17,
{
{293, 216, 603, 20, 494, 33, 36, 245, 202, 40, 393, 1, 63, 40, 12, 104, 98},
{32, 603, 12, 11, 17, 603, 603, 86, 172, 603, 69, 603, 9, 193, 18, 337, 241},
{309, 61, 54, 0, 80, 63, 16, 163, 209, 0, 210, 1, 603, 10, 603, 135, 165},
{18, 11, 10, 603, 603, 14, 96, 109, 20, 1, 91, 62, 4, 410, 46, 265, 99},
}
},
{
"TEAD4_HES7_CAP-SELEX_TAGTGC40NATG_AX_RCATTCCNNNNNCRCGYGYN_1_2",
20,
{
{220, 174, 433, 12, 351, 39, 43, 160, 98, 111, 99, 144, 14, 308, 3, 46, 34, 20, 109, 65},
{32, 433, 9, 6, 24, 433, 433, 75, 139, 142, 120, 130, 433, 26, 433, 14, 184, 10, 266, 133},
{213, 60, 65, 0, 92, 11, 18, 93, 99, 99, 132, 110, 6, 125, 6, 433, 13, 433, 115, 140},
{11, 15, 6, 433, 433, 27, 118, 106, 98, 81, 82, 50, 9, 69, 35, 4, 250, 51, 168, 96},
}
},
{
"TEAD4_HOXA13_CAP-SELEX_TTTCAA40NTGA_AX_RCATWCCNNNNNNNNYNNTAAA_1_2",
22,
{
{218, 96, 383, 0, 152, 30, 26, 160, 95, 121, 112, 132, 99, 51, 35, 41, 116, 176, 66, 383, 383, 383},
{39, 383, 3, 9, 1, 383, 383, 51, 133, 81, 114, 134, 129, 121, 258, 191, 173, 11, 22, 20, 29, 85},
{165, 16, 41, 0, 57, 44, 19, 98, 73, 102, 84, 38, 67, 130, 74, 1, 15, 153, 4, 14, 15, 9},
{12, 0, 0, 383, 231, 16, 98, 74, 82, 79, 73, 79, 88, 81, 16, 192, 80, 43, 383, 117, 37, 51},
}
},
{
"TEAD4_HOXA13_CAP-SELEX_TTTCAA40NTGA_AX_RCATWCCNNNNNNTTTAYNNN_1_2",
21,
{
{112, 42, 263, 2, 101, 19, 19, 93, 72, 74, 58, 83, 129, 25, 22, 43, 263, 19, 71, 163, 22},
{28, 263, 1, 4, 11, 263, 263, 32, 88, 55, 85, 61, 24, 19, 14, 31, 0, 160, 10, 12, 63},
{151, 23, 38, 3, 33, 52, 15, 73, 53, 70, 70, 50, 54, 42, 22, 12, 18, 10, 133, 64, 147},
{9, 0, 4, 263, 162, 38, 92, 66, 50, 64, 50, 70, 55, 263, 263, 263, 23, 103, 49, 24, 31},
}
},
{
"TEAD4_HOXA2_CAP-SELEX_TCTGCG40NCGG_AY_RCATTCNNNNNNCATTA_1_3",
17,
{
{2695, 946, 5328, 30, 3935, 104, 503, 1678, 1716, 1345, 938, 810, 3597, 5328, 43, 186, 5328},
{276, 5328, 0, 21, 31, 5328, 3447, 990, 1048, 1151, 1860, 1289, 5328, 88, 17, 745, 61},
{2633, 272, 263, 10, 703, 417, 95, 1557, 930, 1407, 1588, 567, 1210, 976, 5, 0, 79},
{204, 0, 0, 5328, 5328, 485, 1283, 1103, 1634, 1425, 942, 2662, 352, 46, 5328, 5328, 465},
}
},
{
"TEAD4_HOXB13_CAP-SELEX_TCTATG40NTAG_AY_CTCGTAAAATGYN_1_3",
13,
{
{162, 55, 68, 95, 9, 334, 334, 334, 334, 19, 9, 10, 72},
{334, 90, 334, 4, 0, 8, 0, 4, 19, 53, 25, 233, 71},
{146, 33, 16, 334, 1, 58, 0, 0, 0, 14, 334, 14, 154},
{2, 334, 220, 0, 334, 85, 46, 25, 0, 334, 37, 101, 38},
}
},
{
"TEAD4_HOXB13_CAP-SELEX_TCTATG40NTAG_AY_CYAATAAAATGYN_1_3",
13,
{
{134, 0, 379, 379, 0, 379, 379, 379, 379, 8, 2, 29, 123},
{379, 197, 180, 4, 0, 0, 7, 16, 0, 59, 0, 318, 42},
{415, 0, 42, 116, 1, 61, 7, 0, 10, 5, 379, 27, 174},
{70, 182, 103, 12, 379, 44, 16, 0, 0, 379, 0, 62, 40},
}
},
{
"TEAD4_HOXB13_CAP-SELEX_TCTATG40NTAG_AY_RRAATGCARTAAA_1_3",
13,
{
{110, 38, 231, 231, 14, 0, 0, 231, 175, 14, 231, 231, 231},
{5, 17, 25, 2, 4, 5, 231, 58, 32, 12, 28, 19, 16},
{122, 194, 12, 0, 2, 231, 0, 24, 56, 3, 29, 16, 14},
{2, 23, 26, 3, 231, 0, 43, 58, 0, 231, 56, 4, 50},
}
},
{
"TEAD4_MAX_CAP-SELEX_TGCCTG40NTCC_AY_RCATTCCNNNNNNCACGTG_1_3",
19,
{
{745, 432, 1340, 45, 727, 85, 121, 470, 370, 408, 441, 508, 328, 0, 1340, 0, 44, 14, 0},
{58, 1340, 0, 28, 36, 1340, 1340, 163, 342, 336, 248, 219, 413, 1340, 11, 1340, 0, 6, 0},
{595, 128, 127, 5, 292, 161, 74, 353, 218, 262, 360, 422, 381, 3, 37, 9, 1340, 8, 1340},
{48, 0, 22, 1340, 1340, 96, 372, 354, 410, 333, 291, 191, 217, 5, 13, 33, 0, 1340, 6},
}
},
{
"TEAD4_MAX_CAP-SELEX_TGCCTG40NTCC_AY_RCATTCCNNNNNNNCACGTG_1_3",
20,
{
{801, 610, 1410, 50, 855, 175, 169, 501, 311, 473, 371, 374, 604, 369, 33, 1410, 0, 46, 9, 10},
{131, 1410, 35, 26, 38, 1410, 1410, 249, 470, 300, 437, 286, 277, 553, 1410, 0, 1410, 1, 47, 9},
{609, 131, 173, 0, 253, 121, 55, 295, 279, 257, 240, 401, 316, 378, 3, 0, 1, 1410, 10, 1410},
{124, 11, 11, 1410, 1410, 155, 334, 365, 351, 381, 362, 349, 213, 110, 2, 0, 196, 12, 1410, 8},
}
},
{
"TEAD4_MAX_CAP-SELEX_TGCCTG40NTCC_AY_RGAATGYNNACGTG_1_3",
14,
{
{297, 147, 1389, 1389, 6, 73, 166, 366, 0, 1389, 20, 74, 3, 20},
{35, 371, 221, 31, 158, 22, 699, 252, 1377, 19, 1389, 41, 44, 29},
{1093, 1389, 88, 11, 12, 1389, 142, 765, 8, 0, 7, 1389, 6, 1389},
{83, 44, 971, 73, 1389, 321, 690, 7, 8, 7, 40, 16, 1389, 13},
}
},
{
"TEAD4_ONECUT2_CAP-SELEX_TACTAC40NGCC_AX_RCATTCCNNATCGAYN_1_3",
16,
{
{1684, 305, 3118, 23, 1475, 18, 49, 823, 335, 3118, 512, 38, 14, 3118, 168, 278},
{53, 3118, 51, 39, 16, 3118, 3118, 474, 1482, 10, 72, 3118, 16, 13, 1426, 1359},
{1434, 5, 212, 62, 211, 42, 28, 1203, 317, 7, 12, 24, 3118, 0, 89, 327},
{57, 9, 0, 3118, 3118, 75, 495, 618, 984, 217, 3118, 1106, 0, 14, 1692, 1155},
}
},
{
"TEAD4_PITX1_CAP-SELEX_TCTTTC40NTTG_AY_RCATWCNNNNGGATTA_1_3",
16,
{
{161, 59, 330, 8, 182, 69, 43, 86, 137, 152, 63, 34, 330, 17, 13, 330},
{19, 330, 0, 0, 10, 330, 121, 25, 44, 29, 44, 31, 80, 4, 39, 25},
{169, 34, 4, 2, 42, 13, 28, 64, 95, 69, 330, 330, 0, 10, 18, 0},
{23, 0, 0, 330, 148, 75, 138, 155, 54, 79, 19, 29, 48, 330, 330, 26},
}
},
{
"TEAD4_PITX1_CAP-SELEX_TCTTTC40NTTG_AY_RCATWCNNNNNGGATTA_1_3",
17,
{
{64, 25, 197, 11, 56, 37, 23, 66, 42, 87, 26, 28, 10, 197, 1, 28, 197},
{31, 197, 18, 17, 0, 197, 125, 46, 42, 43, 58, 40, 42, 20, 12, 31, 15},
{133, 28, 15, 0, 45, 25, 14, 53, 45, 46, 72, 197, 197, 5, 1, 8, 30},
{4, 2, 4, 197, 141, 31, 35, 32, 68, 21, 40, 18, 48, 0, 197, 197, 17},
}
},
{
"TEAD4_PITX1_CAP-SELEX_TCTTTC40NTTG_AY_RCATWCYNNNNNTAATCC_1_3",
18,
{
{103, 44, 231, 0, 82, 24, 18, 90, 60, 58, 61, 12, 7, 231, 231, 16, 34, 7},
{13, 231, 5, 19, 0, 231, 159, 28, 56, 65, 70, 111, 0, 6, 9, 19, 231, 231},
{129, 0, 16, 0, 29, 37, 1, 15, 68, 51, 82, 29, 12, 30, 15, 43, 0, 19},
{15, 5, 2, 231, 150, 16, 72, 98, 48, 58, 19, 79, 231, 17, 1, 231, 25, 92},
}
},
{
"TEAD4_PITX1_CAP-SELEX_TCTTTC40NTTG_AY_RCATWCYNNNNTAATCC_1_3",
17,
{
{183, 58, 344, 0, 177, 25, 5, 86, 101, 93, 43, 54, 344, 344, 0, 21, 32},
{49, 344, 0, 1, 10, 344, 261, 52, 124, 102, 152, 11, 4, 10, 0, 344, 344},
{162, 26, 16, 1, 67, 96, 10, 83, 68, 93, 49, 0, 22, 0, 108, 73, 21},
{26, 11, 16, 344, 167, 32, 83, 124, 52, 57, 101, 344, 45, 4, 344, 0, 41},
}
},
{
"TEAD4_RFX5_CAP-SELEX_TCGGTT40NTGT_AY_RCATTCNNNNNNNNNNNNNNNNGCAACN_1_2",
28,
{
{210, 64, 390, 0, 248, 8, 3, 138, 153, 140, 95, 80, 67, 58, 76, 93, 122, 103, 111, 113, 76, 99, 70, 43, 390, 390, 11, 99},
{9, 390, 1, 0, 4, 390, 284, 67, 62, 74, 85, 83, 131, 145, 145, 106, 93, 53, 72, 65, 126, 77, 30, 390, 9, 10, 390, 100},
{180, 17, 4, 0, 11, 5, 5, 70, 65, 58, 100, 117, 107, 106, 83, 78, 75, 65, 51, 82, 73, 150, 390, 7, 27, 2, 10, 158},
{10, 0, 2, 390, 390, 13, 98, 114, 110, 117, 110, 109, 85, 81, 86, 113, 99, 169, 155, 129, 115, 64, 15, 151, 13, 1, 0, 33},
}
},
{
"TEAD4_RFX5_CAP-SELEX_TCGGTT40NTGT_AY_RCATTCNNNNNNNNNNNNNNNNNGCAACN_1_2",
29,
{
{158, 64, 372, 0, 279, 17, 7, 141, 131, 150, 103, 89, 70, 73, 57, 80, 90, 102, 119, 81, 94, 86, 118, 127, 31, 372, 372, 0, 77},
{6, 372, 0, 5, 6, 372, 291, 47, 75, 52, 111, 81, 110, 118, 138, 116, 95, 58, 56, 72, 86, 91, 80, 16, 372, 5, 5, 372, 117},
{214, 9, 11, 3, 43, 1, 1, 86, 72, 85, 80, 97, 120, 131, 93, 76, 88, 70, 56, 77, 58, 74, 121, 372, 15, 9, 14, 12, 150},
{12, 0, 0, 372, 372, 17, 73, 98, 93, 84, 78, 105, 72, 50, 84, 100, 99, 142, 141, 142, 134, 121, 53, 48, 143, 30, 5, 11, 28},
}
},
{
"TEAD4_SOX15_CAP-SELEX_TCGCCA40NCCT_AY_NACAATRNNNNGAATGY_1_3",
17,
{
{69, 201, 0, 201, 201, 118, 106, 65, 98, 95, 53, 38, 201, 201, 0, 11, 2},
{32, 9, 201, 30, 7, 30, 0, 17, 44, 46, 10, 65, 9, 0, 1, 0, 91},
{52, 16, 0, 6, 39, 19, 94, 88, 29, 13, 128, 201, 2, 4, 18, 201, 18},
{47, 9, 14, 26, 29, 201, 0, 30, 30, 47, 9, 29, 90, 13, 201, 23, 110},
}
},
{
"TEAD4_SOX15_CAP-SELEX_TCGCCA40NCCT_AY_NACAATRNNNNNGAATGY_1_3",
18,
{
{98, 237, 0, 237, 237, 88, 88, 40, 103, 94, 88, 49, 0, 237, 237, 4, 12, 41},
{22, 28, 237, 17, 10, 7, 19, 75, 44, 47, 61, 5, 31, 61, 7, 5, 30, 118},
{80, 4, 22, 39, 0, 37, 148, 103, 61, 61, 21, 131, 237, 14, 0, 9, 237, 9},
{36, 64, 15, 0, 2, 237, 49, 19, 29, 34, 67, 52, 31, 51, 27, 237, 70, 119},
}
},
{
"TEAD4_SOX6_CAP-SELEX_TGAGAT40NAGA_AY_NNACAATNNNNNNGAATGY_1_3",
19,
{
{261, 527, 895, 16, 895, 895, 95, 282, 144, 350, 405, 284, 178, 52, 895, 895, 0, 0, 34},
{77, 119, 24, 895, 0, 29, 62, 70, 147, 154, 159, 187, 0, 110, 134, 18, 55, 0, 421},
{457, 236, 38, 77, 29, 58, 42, 482, 521, 189, 192, 133, 656, 895, 9, 10, 0, 895, 0},
{101, 13, 16, 67, 22, 14, 895, 60, 83, 202, 139, 290, 65, 16, 462, 39, 895, 19, 474},
}
},
{
"TEAD4_TBX21_CAP-SELEX_TGTTCA40NCTG_AY_ANGTGTGAATWCY_1_3",
13,
{
{932, 258, 21, 0, 15, 95, 218, 932, 932, 70, 362, 131, 111},
{142, 174, 174, 192, 7, 211, 133, 185, 0, 23, 15, 932, 655},
{238, 293, 932, 0, 932, 40, 932, 0, 21, 38, 72, 223, 45},
{307, 206, 118, 932, 0, 932, 24, 0, 1, 932, 570, 242, 276},
}
},
{
"TEAD4_TBX21_CAP-SELEX_TGTTCA40NCTG_AY_ARGTGTKRNNNNNRGWATGY_1_3",
20,
{
{430, 50, 35, 4, 10, 82, 79, 315, 118, 53, 155, 123, 94, 154, 88, 285, 430, 0, 1, 26},
{36, 63, 43, 79, 9, 83, 64, 17, 164, 161, 29, 112, 77, 13, 76, 35, 7, 7, 17, 203},
{109, 380, 430, 8, 430, 2, 186, 116, 60, 111, 108, 110, 78, 276, 430, 7, 0, 4, 430, 24},
{124, 60, 13, 430, 2, 430, 244, 5, 89, 105, 139, 85, 182, 18, 52, 146, 0, 430, 65, 228},
}
},
{
"TEAD4_TCF3_CAP-SELEX_TCGTTA40NTTT_AY_NCAGGTGNGWATGYN_1_3",
15,
{
{355, 101, 1344, 0, 75, 0, 18, 532, 109, 697, 1344, 1, 45, 129, 405},
{213, 1344, 0, 187, 724, 13, 9, 429, 159, 183, 41, 202, 163, 624, 265},
{605, 0, 0, 1344, 1344, 11, 1344, 238, 1344, 60, 79, 46, 1344, 171, 477},
{172, 49, 7, 70, 31, 1344, 27, 144, 100, 646, 30, 1344, 651, 720, 196},
}
},
{
"TEF_HT-SELEX_TAAGCT40NTGC_KN_NRTTAYGTAAYN_1_4",
12,
{
{2750, 5610, 0, 0, 15782, 0, 0, 0, 15782, 15782, 535, 3834},
{4671, 2351, 0, 0, 22, 13125, 0, 3583, 0, 0, 9633, 4366},
{4679, 10172, 6, 0, 3270, 0, 15782, 41, 0, 0, 2563, 4767},
{3683, 639, 15782, 15782, 0, 2657, 0, 15782, 0, 0, 6149, 2815},
}
},
{
"TFAP2A_HT-SELEX_TTGCAC20NTA_AF_NGCCNNNNGGCN_1_3",
12,
{
{678, 838, 15, 0, 10, 197, 1324, 1697, 191, 5, 101, 1922},
{1183, 1906, 4006, 4006, 2812, 1653, 1439, 407, 34, 788, 4006, 434},
{173, 4006, 229, 10, 221, 831, 1054, 1873, 4006, 4006, 468, 979},
{1971, 147, 0, 33, 963, 1324, 189, 28, 0, 10, 226, 671},
}
},
{
"TFAP2A_HT-SELEX_TTGCAC20NTA_AF_NSCCNNNNNGGSN_0_3",
13,
{
{1084, 0, 0, 0, 283, 304, 497, 1263, 1083, 0, 0, 0, 1628},
{580, 1458, 2975, 2966, 2194, 1602, 1277, 889, 433, 0, 0, 2425, 575},
{636, 2986, 0, 0, 427, 537, 1155, 1441, 2760, 5785, 5755, 1066, 924},
{1719, 0, 0, 0, 457, 1243, 1019, 417, 320, 0, 0, 0, 818},
}
},
{
"TFAP2B_FOXD2_TTTATT40NATC_YWI_NRYAAACANNGCCNNNGGSN_1_3",
20,
{
{148, 211, 66, 420, 420, 420, 26, 420, 126, 83, 54, 6, 12, 20, 57, 191, 169, 16, 19, 88},
{104, 43, 179, 122, 89, 27, 420, 22, 63, 101, 205, 420, 420, 156, 156, 94, 29, 6, 266, 123},
{65, 209, 17, 46, 24, 41, 18, 35, 54, 24, 420, 18, 4, 74, 141, 104, 420, 420, 154, 113},
{102, 31, 241, 93, 68, 22, 95, 100, 177, 212, 32, 3, 79, 170, 66, 31, 15, 17, 36, 97},
}
},
{
"TFAP2B_HT-SELEX_TGAGTT40NCGG_KP_NGCCNNNGGCN_1_2",
11,
{
{572, 165, 0, 147, 481, 757, 1592, 646, 0, 0, 1559},
{1494, 2720, 4124, 4124, 1345, 1277, 980, 210, 41, 4124, 583},
{555, 4124, 0, 122, 890, 1345, 1188, 4124, 4124, 2646, 1328},
{1504, 145, 0, 707, 1409, 745, 365, 103, 0, 100, 654},
}
},
{
"TFAP2C_DLX3_CAP-SELEX_TTGCAT40NTGG_AY_NSCCNNNRGGCANNNNNNTAATKR_1_3",
24,
{
{241, 173, 50, 4, 61, 238, 330, 550, 3, 78, 9, 1116, 264, 270, 199, 275, 195, 267, 85, 1116, 1116, 109, 150, 576},
{341, 407, 1116, 1116, 503, 313, 315, 26, 10, 296, 1116, 335, 299, 252, 239, 240, 284, 310, 203, 100, 0, 53, 203, 120},
{219, 709, 474, 3, 156, 292, 382, 566, 1116, 1116, 193, 601, 147, 354, 422, 366, 408, 303, 74, 143, 40, 130, 412, 539},
{315, 93, 7, 138, 395, 273, 89, 29, 0, 31, 280, 477, 406, 239, 255, 234, 229, 236, 1116, 85, 76, 1116, 704, 87},
}
},
{
"TFAP2C_DLX3_CAP-SELEX_TTGCAT40NTGG_AY_NSCCNNNRGGCANNNNNTAATKR_1_3",
23,
{
{408, 186, 22, 8, 111, 257, 914, 530, 18, 99, 135, 1872, 307, 355, 445, 423, 490, 264, 1872, 1872, 141, 266, 817},
{433, 671, 1872, 1872, 517, 546, 308, 72, 3, 727, 1872, 362, 715, 346, 619, 358, 378, 529, 266, 6, 206, 310, 94},
{639, 1201, 225, 17, 392, 644, 573, 1342, 1872, 1872, 617, 762, 322, 747, 471, 566, 639, 82, 303, 37, 227, 761, 1055},
{392, 129, 13, 533, 852, 425, 77, 5, 14, 207, 472, 397, 528, 424, 336, 524, 364, 1872, 96, 82, 1872, 1111, 105},
}
},
{
"TFAP2C_DLX3_CAP-SELEX_TTGCAT40NTGG_AY_NSCCNNNRGGCANNNNYMATTA_1_3",
22,
{
{260, 103, 0, 5, 18, 90, 451, 416, 14, 55, 0, 1022, 246, 253, 216, 249, 134, 692, 1022, 44, 44, 1022},
{316, 440, 1022, 1022, 341, 296, 286, 60, 41, 510, 1022, 204, 268, 220, 351, 265, 489, 329, 91, 44, 36, 24},
{252, 582, 70, 16, 194, 333, 231, 605, 1022, 1022, 203, 377, 88, 376, 222, 378, 13, 160, 107, 5, 112, 257},
{194, 66, 11, 228, 468, 303, 54, 8, 7, 55, 187, 192, 419, 173, 232, 129, 532, 113, 22, 1022, 1022, 106},
}
},
{
"TFAP2C_DRGX_CAP-SELEX_TGATCA40NAGG_AY_SCCNNNGGCNNYAATTA_1_3",
17,
{
{108, 0, 0, 63, 141, 917, 0, 9, 0, 556, 745, 140, 1494, 1494, 58, 57, 1494},
{772, 1494, 1494, 508, 576, 148, 0, 6, 1494, 243, 166, 780, 273, 320, 171, 192, 0},
{722, 0, 0, 221, 682, 429, 1494, 1494, 795, 460, 372, 147, 469, 84, 89, 13, 151},
{64, 11, 123, 702, 94, 0, 2, 20, 37, 235, 211, 714, 138, 42, 1494, 1494, 272},
}
},
{
"TFAP2C_E2F8_CAP-SELEX_TGCGCG40NTAG_AY_NNTCCCGCNNNCCNNNGGC_1_3",
19,
{
{340, 258, 213, 202, 59, 0, 61, 103, 97, 684, 144, 24, 46, 139, 281, 1080, 386, 25, 68},
{397, 530, 410, 2162, 2162, 2162, 120, 2162, 660, 764, 802, 2162, 2162, 1176, 842, 616, 61, 134, 2162},
{378, 92, 158, 134, 204, 28, 2162, 88, 615, 198, 1188, 22, 5, 327, 808, 422, 2162, 2162, 991},
{1047, 1283, 2162, 0, 39, 5, 234, 120, 790, 516, 28, 23, 238, 521, 231, 45, 31, 0, 84},
}
},
{
"TFAP2C_ELK1_CAP-SELEX_TTCGCT40NCTT_AY_NGCCTNNGGSNNCGGAAGYN_1_3",
20,
{
{3302, 890, 0, 39, 3315, 2678, 6878, 2097, 0, 639, 3693, 6642, 874, 5, 9, 17679, 17679, 2801, 1500, 3708},
{4487, 6236, 17679, 17679, 7010, 5960, 1950, 4, 0, 8977, 1792, 3064, 17679, 22, 54, 0, 327, 1060, 5812, 1503},
{3570, 17679, 42, 178, 13653, 5783, 8160, 17679, 17679, 8702, 9536, 7434, 241, 17679, 17679, 0, 55, 17679, 3662, 9405},
{6320, 608, 0, 2593, 17679, 3258, 691, 0, 24, 897, 2658, 539, 108, 14, 48, 112, 1515, 139, 11867, 3064},
}
},
{
"TFAP2C_ETV7_CAP-SELEX_TTGGTG40NTAC_AY_SCCNNNGGSNNNGGAAGNNNTTCCNN_1_2",
26,
{
{33, 0, 3, 24, 70, 130, 106, 0, 51, 60, 175, 63, 40, 0, 380, 380, 136, 40, 129, 19, 100, 53, 5, 10, 56, 67},
{154, 380, 380, 133, 133, 64, 11, 16, 180, 117, 62, 145, 0, 0, 5, 61, 119, 121, 95, 189, 6, 1, 380, 380, 77, 124},
{226, 5, 17, 98, 109, 141, 380, 380, 200, 109, 101, 88, 380, 380, 1, 3, 380, 64, 100, 71, 118, 19, 7, 3, 152, 116},
{22, 7, 148, 124, 68, 45, 0, 1, 34, 94, 41, 84, 1, 0, 32, 68, 21, 155, 55, 101, 380, 380, 2, 39, 95, 73},
}
},
{
"TFAP2C_HES7_CAP-SELEX_TGTGAA40NTAC_AY_NNCRCGYGNNNNNNNSCCNNNGGS_1_3",
24,
{
{3748, 6483, 1035, 17070, 241, 2194, 935, 965, 2429, 3135, 5419, 4485, 7245, 4906, 4059, 1537, 187, 653, 1584, 4200, 10134, 6386, 489, 1139},
{5877, 5247, 23249, 854, 23249, 644, 7457, 1740, 10824, 12091, 6478, 8160, 4795, 5122, 7517, 8986, 23249, 23249, 7125, 7596, 4496, 994, 3174, 13958},
{9753, 9829, 701, 6179, 135, 23249, 831, 23249, 3782, 4415, 6627, 4662, 6047, 4689, 6617, 14263, 1442, 2033, 4647, 7909, 7387, 23249, 23249, 9291},
{3871, 1691, 605, 1168, 2348, 462, 15792, 1865, 6214, 3608, 4725, 5941, 5162, 8532, 5056, 805, 638, 7308, 9893, 3544, 1232, 257, 305, 1562},
}
},
{
"TFAP2C_HES7_CAP-SELEX_TGTGAA40NTAC_AY_NNCRCGYGNNNNNNSCCNNNGGS_1_3",
23,
{
{4433, 7198, 1097, 18760, 327, 2202, 1113, 1079, 3793, 4997, 4842, 8044, 4956, 5703, 2760, 440, 168, 1592, 3924, 10525, 8731, 630, 1163},
{6529, 4924, 25343, 878, 25343, 331, 8494, 2385, 10524, 11054, 8394, 5580, 5708, 6340, 8633, 25343, 25343, 7839, 8724, 5598, 1651, 430, 14746},
{10891, 11082, 591, 6583, 209, 25343, 858, 25343, 4766, 4078, 5419, 5193, 4828, 7375, 16711, 2964, 382, 4835, 8452, 7399, 25343, 25343, 10597},
{3491, 2139, 497, 1338, 2783, 263, 16850, 1998, 6260, 5214, 6689, 6527, 9851, 5925, 1199, 193, 5308, 11077, 4243, 1821, 583, 89, 1588},
}
},
{
"TFAP2C_HOXB13_CAP-SELEX_TGCGAC40NGGT_AY_SCCNNNNGGCATNGTWAA_1_3",
18,
{
{166, 19, 16, 98, 203, 422, 327, 0, 122, 84, 1106, 0, 108, 299, 31, 796, 1106, 1106},
{441, 1106, 1106, 244, 392, 163, 0, 21, 198, 1106, 55, 201, 724, 20, 4, 54, 36, 214},
{665, 14, 12, 333, 423, 326, 786, 1106, 1106, 98, 434, 0, 40, 1106, 38, 61, 1, 177},
{29, 6, 314, 431, 87, 195, 0, 0, 128, 181, 17, 1106, 234, 79, 1106, 310, 28, 188},
}
},
{
"TFAP2C_MAX_CAP-SELEX_TTAGTC40NTCC_AY_TNSCCNNNGGSNNNCACGTGN_1_2",
21,
{
{3186, 1605, 399, 11, 62, 354, 930, 2319, 1208, 57, 200, 1265, 2820, 1251, 167, 5970, 24, 410, 124, 31, 774},
{3709, 1186, 2310, 5970, 5970, 1812, 2039, 1258, 26, 319, 4008, 1236, 722, 1388, 5970, 40, 5970, 38, 284, 49, 1900},
{3121, 2030, 3660, 51, 188, 1331, 2107, 2036, 5970, 5970, 1962, 2198, 1723, 1498, 39, 185, 73, 5970, 73, 5970, 1946},
{5970, 1150, 397, 70, 1905, 2473, 895, 357, 17, 37, 446, 1271, 706, 1834, 54, 107, 393, 24, 5970, 108, 1350},
}
},
{
"TFAP2C_MAX_CAP-SELEX_TTAGTC40NTCC_AY_TNSCCNNNGGSNNNNCACGTGN_1_3",
22,
{
{7926, 4405, 761, 116, 56, 482, 1563, 7643, 3993, 96, 413, 3394, 5875, 5976, 6621, 194, 16381, 39, 369, 37, 129, 2860},
{8385, 3643, 6343, 16381, 16381, 5972, 6293, 3025, 703, 53, 10092, 5811, 2811, 2379, 2490, 16381, 143, 16381, 32, 423, 132, 5450},
{6258, 5411, 10038, 1530, 11, 2670, 5869, 5156, 16381, 16381, 6289, 4433, 4469, 2689, 5472, 68, 259, 62, 16381, 295, 16381, 4990},
{16381, 2921, 579, 143, 2236, 7257, 2656, 556, 158, 77, 606, 2744, 3226, 5336, 1798, 108, 34, 377, 4, 16381, 53, 3082},
}
},
{
"TFAP2C_MAX_CAP-SELEX_TTAGTC40NTCC_AY_TNSCCNNNGGSNNNNNNNNNNNNNCACGTGN_1_3",
31,
{
{5901, 3340, 538, 0, 58, 390, 2359, 6562, 3673, 178, 259, 2948, 6211, 3589, 4042, 2858, 3112, 3116, 2977, 2905, 3079, 3986, 4902, 2410, 128, 13804, 21, 335, 73, 6, 1668},
{7469, 3200, 5471, 13804, 13804, 3958, 4716, 2477, 388, 624, 9219, 3534, 2378, 3337, 3004, 3641, 3681, 3758, 3570, 3899, 3819, 2622, 2605, 4179, 13804, 86, 13804, 105, 222, 26, 4928},
{6108, 4741, 8333, 595, 571, 2153, 4561, 4183, 13804, 13804, 4584, 4412, 2687, 2276, 3972, 3520, 3922, 4070, 4394, 4099, 4023, 4239, 4197, 4838, 33, 16, 60, 13804, 186, 13804, 4509},
{13804, 2522, 788, 31, 3201, 7302, 2167, 581, 25, 20, 578, 2909, 2527, 4601, 2785, 3784, 3088, 2860, 2863, 2901, 2882, 2956, 2099, 2377, 12, 8, 462, 36, 13804, 112, 2698},
}
},
{
"TFAP2C_MAX_CAP-SELEX_TTAGTC40NTCC_AY_TNSCCNNNGGSNNNNNNNNNNNNNNCACGTGN_1_3",
31,
{
{6491, 2653, 328, 65, 19, 406, 1970, 5407, 2407, 85, 481, 2436, 5584, 2667, 3472, 2746, 2431, 2385, 2639, 3114, 2446, 2652, 3346, 4014, 2621, 94, 12025, 0, 260, 6, 214},
{6257, 2747, 4679, 12025, 12025, 4240, 4269, 2600, 336, 316, 7365, 3380, 2146, 3419, 2319, 3441, 3386, 3483, 3165, 3438, 3712, 3324, 2370, 2003, 3457, 12025, 89, 12025, 36, 135, 0},
{4061, 4310, 7346, 628, 438, 2186, 3754, 3702, 12025, 12025, 4660, 3880, 2337, 1976, 3640, 2740, 3721, 4280, 3940, 3193, 3299, 3325, 3313, 4329, 3951, 52, 85, 77, 12025, 150, 12025},
{12025, 2315, 522, 61, 1854, 5192, 2032, 316, 102, 48, 453, 2328, 1957, 3962, 2593, 3098, 2487, 1878, 2281, 2279, 2569, 2725, 2995, 1678, 1996, 0, 97, 164, 69, 12025, 80},
}
},
{
"TFAP2C_ONECUT1_TCTTTA40NGGA_YJII_NATCGATNNNGCCCNNNGGSN_1_3",
21,
{
{51, 154, 21, 9, 51, 154, 21, 54, 56, 28, 59, 1, 2, 0, 4, 34, 72, 25, 0, 12, 50},
{15, 29, 28, 154, 37, 16, 20, 40, 23, 28, 68, 154, 154, 154, 39, 59, 18, 16, 25, 96, 38},
{50, 38, 27, 17, 154, 16, 1, 7, 28, 13, 154, 56, 22, 19, 20, 49, 59, 154, 154, 59, 50},
{39, 45, 154, 57, 13, 29, 154, 53, 48, 84, 11, 12, 0, 82, 91, 12, 6, 8, 1, 7, 17},
}
},
{
"TFAP2C_ONECUT2_CAP-SELEX_TCCAGG40NTAG_AY_NATCGATNNNNNGCCTNNGGSNN_1_3",
23,
{
{352, 672, 0, 0, 178, 672, 9, 388, 129, 118, 126, 194, 142, 2, 0, 103, 110, 288, 285, 18, 18, 118, 156},
{25, 20, 0, 672, 0, 26, 26, 66, 246, 161, 95, 182, 397, 672, 672, 235, 213, 119, 28, 0, 439, 192, 92},
{272, 57, 35, 27, 672, 44, 18, 113, 126, 159, 179, 128, 672, 10, 0, 345, 273, 229, 672, 672, 233, 213, 222},
{23, 7, 672, 21, 28, 65, 672, 105, 171, 233, 273, 168, 93, 6, 69, 672, 76, 37, 13, 0, 57, 149, 202},
}
},
{
"TFAP2C_ONECUT2_CAP-SELEX_TCCAGG40NTAG_AY_NATCGATNNNNNNNGCCTNNGGSNN_1_3",
25,
{
{436, 1071, 28, 14, 333, 1071, 120, 284, 262, 237, 239, 239, 194, 217, 170, 0, 0, 86, 225, 535, 369, 0, 17, 256, 397},
{99, 43, 2, 1071, 24, 30, 96, 334, 273, 248, 285, 189, 161, 242, 478, 1071, 1071, 619, 243, 141, 29, 0, 695, 186, 195},
{444, 435, 28, 14, 1071, 34, 28, 294, 250, 365, 278, 265, 243, 309, 1071, 0, 18, 387, 379, 331, 1071, 1071, 376, 347, 321},
{92, 138, 1071, 62, 28, 92, 1071, 159, 286, 222, 270, 377, 474, 304, 58, 5, 108, 1071, 224, 64, 35, 0, 56, 282, 158},
}
},
{
"TFAP2C_ONECUT2_CAP-SELEX_TCCAGG40NTAG_AY_NATCGATNNNNNNNNGCCTNNGGSNN_1_3",
26,
{
{292, 1315, 55, 34, 90, 1315, 33, 186, 237, 315, 411, 231, 371, 273, 302, 191, 8, 8, 114, 310, 732, 392, 13, 31, 314, 481},
{221, 0, 9, 1315, 18, 0, 613, 583, 298, 301, 179, 389, 214, 196, 400, 821, 1315, 1315, 655, 334, 206, 34, 0, 802, 286, 292},
{183, 115, 0, 8, 1315, 0, 0, 177, 556, 405, 320, 267, 467, 238, 204, 1315, 13, 17, 494, 477, 333, 1315, 1315, 513, 401, 232},
{619, 88, 1315, 372, 32, 56, 1315, 368, 224, 294, 406, 428, 263, 608, 408, 95, 0, 181, 1315, 194, 44, 15, 0, 79, 314, 311},
}
},
{
"TFAP2C_ONECUT2_CAP-SELEX_TCCAGG40NTAG_AY_NATYGATNNNNNNNNNGCCTNNGGSNN_1_3",
27,
{
{121, 782, 16, 0, 91, 782, 63, 58, 134, 150, 171, 171, 92, 267, 149, 165, 34, 0, 0, 82, 112, 382, 93, 0, 6, 85, 239},
{179, 56, 34, 498, 0, 14, 221, 490, 155, 212, 212, 256, 250, 182, 191, 220, 494, 782, 782, 495, 378, 150, 11, 0, 488, 233, 206},
{163, 0, 0, 18, 782, 13, 10, 35, 334, 197, 120, 184, 206, 237, 96, 110, 782, 8, 0, 396, 240, 198, 782, 782, 294, 251, 205},
{319, 82, 782, 284, 10, 32, 782, 199, 158, 223, 278, 171, 234, 97, 345, 288, 101, 0, 144, 782, 52, 52, 0, 7, 82, 213, 133},
}
},
{
"TFAP2C_TBX21_TCTTTA40NGGA_YYI_NTGCCCNNNGGGTGTKAN_1_3",
18,
{
{75, 92, 24, 16, 8, 3, 2, 16, 134, 47, 1, 0, 2, 9, 26, 9, 225, 74},
{17, 67, 5, 225, 225, 225, 46, 77, 28, 0, 1, 15, 50, 0, 27, 11, 15, 73},
{84, 17, 225, 122, 6, 57, 35, 95, 62, 225, 225, 225, 10, 225, 7, 160, 95, 46},
{49, 225, 10, 6, 17, 29, 143, 37, 1, 0, 0, 0, 225, 4, 225, 66, 31, 33},
}
},
{
"TFAP4_DLX3_CAP-SELEX_TGGGTG40NGGA_AW_NCAGSTGNNNNNNGTAATKR_1_3",
20,
{
{248, 21, 1220, 0, 102, 11, 24, 403, 342, 256, 275, 329, 180, 381, 17, 1220, 1220, 52, 49, 481},
{286, 1220, 30, 237, 855, 33, 0, 130, 346, 204, 289, 246, 434, 386, 519, 184, 188, 15, 198, 79},
{340, 23, 0, 1220, 365, 17, 1220, 379, 361, 511, 426, 462, 327, 1220, 180, 369, 46, 153, 482, 738},
{346, 7, 52, 128, 0, 1220, 0, 308, 171, 249, 230, 182, 279, 419, 1220, 53, 68, 1220, 738, 210},
}
},
{
"TFAP4_DLX3_CAP-SELEX_TGGGTG40NGGA_AW_NCAGSTGNNNNNNNGTAATKR_1_3",
21,
{
{145, 0, 933, 0, 66, 0, 25, 74, 244, 135, 44, 145, 431, 59, 462, 112, 933, 933, 70, 84, 325},
{267, 933, 44, 99, 597, 36, 0, 215, 129, 234, 222, 217, 124, 336, 482, 220, 98, 18, 37, 138, 85},
{168, 12, 3, 933, 337, 16, 933, 341, 322, 316, 490, 337, 251, 456, 933, 152, 337, 33, 166, 256, 608},
{354, 0, 32, 114, 16, 933, 0, 304, 238, 248, 179, 234, 127, 82, 366, 933, 89, 26, 933, 677, 121},
}
},
{
"TFAP4_FLI1_TCTGAA40NAACT_YYIII_NCGGAWRYCAGCTGN_1_3",
15,
{
{138, 219, 31, 26, 778, 575, 370, 115, 161, 778, 95, 327, 169, 52, 175},
{437, 778, 39, 51, 31, 28, 27, 200, 778, 310, 321, 778, 142, 34, 154},
{164, 60, 778, 778, 24, 21, 408, 45, 100, 160, 778, 307, 90, 778, 178},
{40, 52, 20, 45, 59, 203, 16, 578, 60, 64, 285, 159, 778, 125, 271},
}
},
{
"TFAP4_IRF7_TCTGAA40NAACT_YAEIIII_NCAGCTGNNCGAAAN_2_3",
15,
{
{5033, 554, 31982, 127, 1247, 421, 506, 25285, 15618, 3387, 5925, 31339, 32337, 31764, 12537},
{15598, 32365, 452, 1680, 31915, 102, 22, 712, 4218, 29141, 3180, 4847, 2684, 2244, 8607},
{1692, 0, 775, 31582, 921, 67, 32778, 3648, 3333, 3883, 30778, 2465, 2879, 2181, 9029},
{10587, 43, 177, 1314, 136, 32812, 116, 3264, 9741, 5991, 4044, 2469, 2678, 3719, 2736},
}
},
{
"TFAP4_MAX_CAP-SELEX_TCCTTG40NGGT_AW_NCAGCTGNNNNNNNCACGTGN_1_3",
21,
{
{3441, 190, 12662, 209, 1632, 91, 0, 4219, 1490, 3783, 3446, 3151, 3926, 2271, 207, 12662, 160, 1095, 121, 61, 1541},
{2173, 12662, 196, 3059, 12662, 183, 141, 2252, 3513, 3241, 2190, 2689, 3302, 2706, 12662, 88, 12662, 462, 941, 6, 5357},
{3313, 78, 411, 12662, 2462, 324, 12662, 2988, 3355, 2534, 4176, 3968, 2929, 5185, 0, 417, 437, 12662, 209, 12662, 3406},
{3735, 111, 655, 1125, 40, 12662, 213, 3203, 4304, 3103, 2849, 2855, 2505, 2500, 49, 38, 487, 3, 12662, 438, 2358},
}
},
{
"TFAP4_TBX21_TACTGT40NCGC_YYI_NAGGTGTCAGCTGN_1_3",
14,
{
{148, 438, 53, 19, 13, 24, 71, 1, 438, 28, 68, 28, 13, 90},
{49, 39, 63, 31, 47, 6, 45, 438, 0, 53, 438, 20, 12, 35},
{162, 216, 438, 438, 21, 438, 26, 42, 15, 438, 182, 21, 438, 190},
{79, 80, 68, 25, 438, 5, 438, 24, 3, 54, 16, 438, 13, 124},
}
},
{
"TFCP2L1_HT-SELEX_TGCAGC40NATT_KT_NCCGGNNNNNNCCGGN_2_4",
16,
{
{3155, 0, 903, 3658, 0, 1373, 1098, 960, 1991, 2842, 3523, 0, 962, 3429, 0, 1334},
{119, 5525, 5110, 168, 1235, 1347, 1409, 2205, 853, 728, 9, 5599, 5022, 304, 1263, 1460},
{1346, 1364, 177, 4927, 5683, 6, 767, 922, 2347, 1265, 1342, 1382, 256, 5110, 5507, 14},
{1339, 0, 3233, 788, 0, 3233, 2686, 1872, 769, 1125, 1087, 0, 3388, 893, 0, 3152},
}
},
{
"TFE3_GABPA_TGCAGT40NAAG_YYIIII_NCACGTGACCGGAWRN_1_3",
16,
{
{27, 5, 122, 2, 22, 12, 5, 122, 7, 19, 0, 3, 122, 88, 40, 10},
{22, 122, 18, 122, 9, 14, 3, 9, 122, 122, 2, 1, 5, 8, 8, 33},
{38, 3, 44, 9, 122, 4, 122, 5, 5, 6, 122, 122, 3, 2, 81, 21},
{35, 0, 31, 28, 3, 122, 2, 1, 4, 2, 0, 2, 2, 34, 1, 59},
}
},
{
"TGIF2_GCM1_TGGGTC40NAAG_YACII_NRTRCKGGYTGTCAN_1_3",
15,
{
{26, 90, 30, 40, 74, 22, 37, 19, 21, 37, 23, 51, 16, 123, 36},
{36, 30, 65, 14, 123, 15, 30, 17, 74, 32, 9, 38, 123, 18, 21},
{29, 33, 16, 83, 62, 86, 123, 123, 24, 31, 123, 23, 51, 39, 28},
{32, 10, 123, 12, 37, 37, 18, 23, 49, 123, 7, 123, 11, 18, 38},
}
},
{
"TGIF2_HT-SELEX_TCCTCG40NCAG_KZ_NTGACAGN_1_2",
8,
{
{4162, 606, 0, 12548, 0, 12548, 3376, 1652},
{58, 470, 0, 0, 12548, 224, 4762, 4161},
{4385, 129, 12548, 0, 0, 1785, 12548, 3634},
{3944, 12548, 0, 94, 0, 844, 5306, 3101},
}
},
{
"TGIF2_MYBL2_TGGGTC40NAAG_YABI_TGACANCCGTT_1_3",
11,
{
{138, 94, 563, 78, 563, 136, 273, 142, 33, 56, 67},
{171, 134, 130, 563, 22, 38, 563, 563, 13, 78, 154},
{143, 563, 130, 83, 168, 311, 168, 129, 563, 84, 45},
{563, 147, 358, 98, 27, 77, 97, 188, 16, 563, 563},
}
},
{
"TGIF2_SOX11_TGGACT40NAAT_YUIII_NACAATGACAN_1_3",
11,
{
{1113, 3143, 297, 3143, 3143, 523, 318, 3143, 194, 3143, 646},
{737, 207, 3143, 119, 372, 120, 113, 394, 3143, 324, 658},
{1019, 261, 383, 179, 344, 61, 3143, 365, 176, 734, 1086},
{274, 314, 527, 176, 440, 3143, 240, 1486, 178, 357, 754},
}
},
{
"TGIF2_TBX21_TGGGTC40NAAG_YYI_NAGGTGTGACAN_1_3",
12,
{
{797, 2527, 934, 356, 238, 204, 158, 92, 2527, 1415, 2527, 592},
{591, 405, 1372, 261, 453, 111, 198, 1358, 45, 2527, 423, 358},
{681, 827, 2527, 2527, 261, 2527, 33, 2527, 179, 275, 834, 701},
{458, 547, 851, 245, 2527, 368, 2527, 314, 353, 600, 634, 877},
}
},
{
"THHEX_TCGAG40NCATT_YT_NCAATTNNNNNNNNNNAATTGN_1_3",
22,
{
{9, 11, 48, 48, 10, 8, 26, 18, 20, 3, 15, 13, 14, 14, 10, 10, 48, 48, 5, 11, 12, 17},
{10, 48, 10, 3, 9, 13, 12, 12, 6, 13, 13, 14, 7, 9, 13, 13, 11, 4, 5, 6, 10, 15},
{21, 8, 14, 5, 6, 9, 5, 7, 12, 19, 4, 15, 12, 17, 11, 12, 17, 6, 9, 12, 48, 4},
{8, 10, 8, 6, 48, 48, 6, 12, 11, 13, 16, 6, 16, 8, 14, 13, 25, 8, 48, 48, 0, 12},
}
},
{
"THRA_HT-SELEX_TCGGCC40NCGT_AI_NTGACCTNATNAGGTCAN_2_4",
18,
{
{5202, 60, 452, 13347, 39, 27, 6, 226, 13247, 95, 8052, 14208, 11, 0, 4315, 77, 13960, 3432},
{1118, 760, 544, 225, 13166, 13134, 1989, 5334, 219, 2345, 1021, 31, 26, 0, 176, 13245, 207, 5742},
{8177, 51, 22136, 259, 9, 0, 148, 2914, 3454, 321, 8054, 1420, 22560, 22155, 252, 851, 916, 1817},
{3480, 16918, 171, 3005, 15, 0, 16460, 7987, 32, 15939, 234, 0, 10, 147, 15114, 376, 26, 4582},
}
},
{
"THRB_HT-SELEX_TGGCAA30NACT_AI_NTGACCTNNNNNAGGTCAN_2_4",
19,
{
{2851, 67, 789, 11092, 27, 20, 11, 373, 10870, 3755, 65, 9166, 13115, 11, 8, 1988, 137, 13448, 3456},
{1430, 496, 350, 164, 16303, 16272, 2316, 4706, 46, 3028, 2761, 1570, 25, 6, 3, 265, 15699, 30, 6692},
{7901, 74, 18826, 343, 35, 43, 66, 3316, 3121, 4289, 295, 3897, 921, 19527, 19500, 303, 717, 617, 1831},
{5028, 16605, 79, 3105, 6, 9, 15096, 8722, 129, 5195, 13531, 198, 9, 102, 259, 15278, 385, 22, 3985},
}
},
{
"THRB_HT-SELEX_TGGCAA30NACT_AI_NTGACCTYANNTRAGGTCAN_2_4",
20,
{
{3018, 36, 346, 9290, 44, 16, 6, 591, 9341, 2322, 5130, 104, 5780, 10148, 5, 3, 4543, 469, 10394, 2053},
{1172, 549, 312, 164, 12375, 12237, 1359, 4176, 143, 3851, 1582, 2390, 1614, 14, 72, 72, 310, 11163, 27, 5442},
{4126, 36, 14949, 222, 31, 117, 58, 1662, 2373, 2471, 1143, 129, 5244, 1074, 14323, 14455, 269, 804, 440, 2326},
{4040, 12272, 81, 1691, 4, 15, 12099, 7269, 11, 3602, 3439, 11950, 222, 5, 17, 56, 10351, 401, 108, 2221},
}
},
{
"THRB_HT-SELEX_TTCGTT40NGCC_KZ_NYGACCTNNNNYGACCTYN_1_4",
19,
{
{119, 0, 28, 389, 0, 0, 13, 11, 263, 42, 102, 0, 0, 389, 0, 7, 0, 0, 323},
{31, 8, 89, 19, 389, 389, 75, 134, 28, 221, 86, 0, 0, 11, 389, 389, 9, 175, 8},
{157, 0, 389, 17, 4, 59, 38, 93, 89, 71, 205, 6, 389, 0, 0, 3, 0, 73, 74},
{82, 381, 45, 71, 17, 20, 389, 151, 9, 54, 0, 393, 3, 86, 2, 4, 389, 214, 0},
}
},
{
"THRB_Methyl-HT-SELEX_TTACGT40NGGA_KZ_NYGACCTNNNNYGACCTYN_1_4",
19,
{
{240, 0, 54, 645, 5, 8, 1, 0, 475, 34, 207, 0, 0, 645, 0, 3, 0, 0, 465},
{24, 30, 33, 0, 645, 645, 0, 369, 0, 458, 20, 111, 0, 0, 645, 645, 0, 380, 0},
{263, 4, 645, 0, 19, 32, 9, 60, 168, 43, 406, 0, 645, 0, 4, 3, 0, 37, 201},
{118, 615, 0, 238, 16, 17, 645, 236, 5, 111, 11, 533, 16, 254, 0, 5, 645, 264, 0},
}
},
{
"TLX3_HT-SELEX_TGAACT40NAAG_KX_NAATTGNNNNNNNNNNCAATTN_1_4b0",
22,
{
{38, 213, 213, 16, 22, 5, 32, 36, 35, 51, 66, 64, 63, 51, 71, 56, 1, 213, 213, 4, 6, 62},
{38, 5, 0, 5, 12, 4, 68, 51, 65, 41, 25, 58, 59, 60, 55, 58, 213, 28, 1, 7, 7, 75},
{74, 7, 0, 2, 26, 213, 56, 60, 59, 54, 61, 34, 36, 64, 51, 71, 4, 17, 5, 1, 5, 34},
{62, 5, 3, 213, 213, 2, 57, 66, 54, 66, 61, 58, 55, 37, 36, 27, 4, 15, 13, 213, 213, 42},
}
},
{
"TLX3_HT-SELEX_TTAGCA40NGGT_KV_NAATTGNNNNNNNNNNNNNCAATTN_1_4b0",
25,
{
{12, 82, 82, 6, 11, 5, 12, 18, 17, 16, 20, 27, 21, 24, 26, 24, 23, 27, 12, 7, 82, 82, 7, 4, 37},
{16, 5, 2, 4, 0, 1, 30, 24, 23, 26, 19, 17, 16, 17, 20, 16, 15, 23, 22, 82, 16, 4, 1, 8, 17},
{16, 8, 5, 1, 26, 82, 21, 18, 25, 14, 21, 20, 18, 16, 15, 22, 26, 19, 33, 2, 4, 3, 4, 5, 17},
{38, 3, 3, 82, 82, 0, 18, 23, 16, 25, 21, 18, 27, 25, 22, 21, 18, 14, 15, 7, 13, 9, 82, 82, 11},
}
},
{
"TP63_HT-SELEX_TTCCTT20NGA_R_RACATGTYNNRACATGTC_2_3",
18,
{
{1586, 2261, 0, 2246, 692, 0, 14, 97, 649, 112, 993, 2192, 0, 2151, 75, 0, 49, 701},
{26, 1, 2533, 0, 33, 0, 85, 1025, 478, 681, 1, 0, 2788, 0, 617, 0, 202, 2099},
{997, 185, 0, 76, 0, 4021, 0, 26, 2070, 1656, 2132, 48, 0, 1, 8, 3532, 1, 198},
{115, 21, 0, 4, 2353, 0, 3025, 1961, 13, 829, 47, 45, 0, 192, 2823, 0, 3126, 606},
}
},
{
"Tcf7_HT-SELEX_TATATC20NCG_AC_NAAGATCAAAGG_2_4",
12,
{
{552, 791, 906, 5, 912, 0, 21, 919, 921, 915, 32, 159},
{68, 31, 4, 277, 2, 5, 1018, 0, 6, 0, 0, 146},
{117, 144, 27, 744, 4, 18, 28, 5, 10, 0, 846, 600},
{97, 111, 31, 6, 42, 874, 21, 6, 3, 4, 0, 89},
}
},
{
"Tp53_HT-SELEX_TCGGGG20NGGT_AK_ACAWGTCNNNNRACAWGT_2_4",
18,
{
{4990, 1, 4890, 2665, 21, 352, 926, 1697, 2606, 1928, 1837, 2747, 5312, 7, 5436, 2517, 28, 377},
{29, 8241, 1, 6, 0, 1545, 5259, 2476, 528, 419, 898, 97, 20, 7913, 12, 8, 187, 679},
{814, 1, 17, 1205, 8142, 78, 1866, 862, 2344, 2189, 2361, 3685, 1777, 7, 21, 950, 8776, 90},
{339, 6, 12, 3371, 60, 7929, 966, 2122, 1301, 2578, 2009, 509, 537, 74, 65, 3598, 8, 7725},
}
},
{
"Tp53_HT-SELEX_TCGGGG20NGGT_AK_ACAWGTCNNNRRCAWGT_2_4",
17,
{
{7761, 0, 7918, 4585, 33, 129, 514, 2714, 4192, 3467, 2888, 7486, 23, 8666, 2682, 28, 371},
{7, 13200, 48, 60, 24, 1542, 11025, 2143, 1871, 1228, 85, 25, 12857, 23, 157, 125, 972},
{804, 0, 62, 438, 12932, 28, 772, 2095, 2988, 2932, 8363, 1394, 0, 71, 1283, 13534, 70},
{213, 8, 4, 5255, 216, 11821, 1435, 4388, 1653, 3586, 1190, 132, 5, 41, 7505, 110, 11850},
}
},
{
"USF2_ETV4_TATGAC40NGACC_YSIII_NCACGTGNNCGGAWRYN_1_3",
17,
{
{308, 118, 1507, 38, 210, 68, 19, 767, 298, 588, 165, 120, 1507, 841, 512, 305, 410},
{334, 1507, 43, 1507, 94, 84, 17, 216, 784, 1507, 130, 159, 202, 349, 326, 666, 304},
{357, 35, 171, 110, 1507, 75, 1507, 306, 221, 335, 1507, 1507, 183, 144, 996, 450, 479},
{508, 35, 80, 375, 29, 1507, 86, 219, 206, 161, 132, 159, 274, 666, 164, 841, 315},
}
},
{
"VAX1_GCM1_TGGCCA40NTTC_YACII_NTAATKATRCGGGYN_1_3",
15,
{
{104, 170, 518, 518, 122, 83, 518, 26, 226, 260, 161, 6, 12, 135, 169},
{145, 108, 96, 33, 90, 99, 23, 48, 60, 518, 46, 12, 6, 239, 93},
{136, 74, 174, 66, 168, 284, 143, 45, 292, 298, 518, 518, 518, 96, 147},
{133, 518, 151, 88, 518, 234, 17, 518, 4, 245, 215, 19, 22, 279, 109},
}
},
{
"VENTX_HT-SELEX_TATTTG40NCCA_KW_CGATTATCG_1_4",
9,
{
{452, 1330, 4530, 16, 0, 4530, 2991, 98, 671},
{4530, 1240, 225, 0, 406, 0, 648, 4530, 300},
{30, 4530, 96, 12, 444, 40, 3126, 434, 4530},
{604, 269, 271, 4530, 4530, 0, 4530, 532, 706},
}
},
{
"VENTX_HT-SELEX_TGAAGT30NGAA_AI_NMCRATTAR_1_4",
9,
{
{17344, 9981, 562, 7795, 23923, 0, 0, 23923, 8820},
{983, 13942, 23923, 5650, 203, 0, 0, 0, 706},
{1934, 6941, 0, 16128, 0, 0, 0, 0, 15103},
{3662, 5912, 3964, 626, 74, 23923, 23923, 0, 2189},
}
},
{
"VENTX_HT-SELEX_TGAAGT30NGAA_AI_SSYTAATCGRWAANCGATTAR_2_4",
21,
{
{3428, 2522, 970, 98, 15866, 15709, 17, 169, 856, 6029, 11155, 15722, 15186, 10147, 118, 1522, 15894, 16, 12, 15750, 3488},
{12885, 9522, 11154, 16, 43, 102, 45, 14712, 946, 1402, 40, 47, 302, 3924, 20982, 1376, 114, 8, 30, 13, 385},
{4459, 9847, 724, 36, 112, 105, 81, 10899, 20864, 12994, 204, 55, 50, 2610, 69, 20214, 12, 27, 12, 23, 15175},
{2298, 1106, 7494, 17516, 16, 17, 17439, 3380, 393, 452, 4331, 1927, 1736, 306, 62, 26, 41, 17498, 18111, 117, 192},
}
},
{
"VSX1_SIX6_TTGAGC40NGTC_YVI_NTAATTAGCNNTATCAN_1_3",
17,
{
{502, 202, 2062, 2062, 1, 12, 2062, 29, 14, 293, 925, 63, 2062, 8, 101, 2062, 462},
{530, 26, 4, 0, 3, 0, 0, 28, 2062, 1036, 402, 49, 158, 18, 2062, 258, 792},
{564, 8, 62, 9, 14, 2, 117, 2062, 137, 121, 581, 294, 27, 5, 43, 740, 294},
{466, 2062, 12, 0, 2062, 2062, 7, 3, 39, 613, 155, 2062, 10, 2062, 480, 312, 515},
}
},
{
"VSX2_SOX11_TCGCCG40NTGC_YUIII_NTAATTRNNNNACAAWRN_1_3",
18,
{
{344, 282, 1352, 1352, 73, 383, 660, 339, 369, 618, 542, 1352, 24, 1352, 1352, 696, 450, 328},
{381, 256, 46, 10, 72, 198, 90, 306, 309, 158, 253, 22, 1352, 16, 74, 114, 47, 315},
{337, 81, 92, 22, 141, 540, 691, 547, 302, 364, 376, 35, 115, 20, 29, 37, 901, 623},
{290, 1352, 79, 18, 1352, 1352, 51, 159, 372, 211, 181, 33, 138, 20, 42, 656, 76, 86},
}
},
{
"XBP1_ETV5_TCCAGG40NTAG_YKII_NCGGAARNNNTGACGTN_1_3",
17,
{
{11, 14, 10, 25, 69, 69, 27, 8, 15, 26, 5, 5, 69, 1, 4, 11, 7},
{23, 69, 19, 16, 26, 9, 10, 13, 6, 16, 8, 2, 3, 69, 2, 22, 7},
{29, 30, 69, 69, 30, 17, 42, 12, 32, 26, 11, 69, 6, 3, 69, 11, 48},
{6, 19, 8, 33, 43, 36, 9, 36, 16, 1, 69, 12, 5, 5, 1, 69, 7},
}
},
{
"XBP1_HOXB5_TTGAAG40NCTC_YVIII_NACGTGTCATTAN_1_3",
13,
{
{53, 380, 12, 30, 27, 113, 19, 159, 380, 69, 100, 380, 122},
{71, 17, 380, 12, 141, 21, 23, 380, 138, 95, 82, 117, 71},
{110, 56, 26, 380, 18, 380, 127, 52, 139, 44, 35, 111, 103},
{146, 33, 54, 4, 380, 9, 380, 87, 86, 380, 380, 147, 84},
}
},
{
"XPA_HT-SELEX_TCACGC40NACT_KX_NCACCTCACAN_1_4",
11,
{
{176, 119, 800, 5, 40, 135, 3, 800, 0, 800, 102},
{345, 800, 205, 800, 800, 66, 800, 116, 800, 330, 436},
{186, 146, 93, 0, 43, 166, 0, 79, 0, 174, 81},
{93, 131, 46, 0, 16, 800, 45, 75, 0, 91, 181},
}
},
{
"YBX1_HT-SELEX_TTGCTC40NGAA_KR_YGTWCCAYC_1_4",
9,
{
{1864, 1264, 538, 6435, 2594, 0, 10617, 55, 0},
{4963, 446, 2910, 1736, 10617, 10617, 21, 3520, 10617},
{751, 10617, 194, 235, 0, 0, 2, 0, 0},
{5654, 1186, 10617, 4182, 611, 1784, 498, 7098, 0},
}
},
{
"YY1_HT-SELEX_TTGGGC40NGGC_KX_NGCCATNTTTGNCNNNNYGTGCN_2_4",
23,
{
{105, 166, 109, 0, 607, 0, 62, 6, 0, 33, 172, 244, 16, 242, 265, 219, 167, 140, 83, 7, 7, 23, 17},
{295, 23, 563, 606, 5, 1, 272, 0, 0, 2, 29, 29, 526, 82, 71, 65, 82, 342, 6, 10, 9, 566, 88},
{118, 508, 22, 0, 1, 0, 69, 55, 1, 380, 564, 262, 137, 126, 78, 47, 108, 63, 597, 7, 604, 57, 201},
{87, 141, 12, 0, 1, 606, 203, 587, 607, 515, 68, 71, 155, 155, 192, 275, 250, 211, 19, 603, 1, 70, 300},
}
},
{
"YY1_Methyl-HT-SELEX_TGTACG40NCGG_KX_NGCSGCCATYTTGN_2_4",
14,
{
{4517, 5327, 5332, 4274, 2084, 1217, 4, 29726, 0, 2256, 249, 16, 2335, 7417},
{2738, 1897, 26069, 9392, 277, 29431, 29742, 49, 1, 9443, 62, 47, 923, 2833},
{19044, 22507, 2475, 18678, 28787, 85, 0, 0, 0, 2165, 231, 59, 27432, 9780},
{3445, 10097, 3676, 1446, 2967, 114, 5, 3, 29736, 19020, 29653, 29749, 7255, 9714},
}
},
{
"YY2_HT-SELEX_TCTTTC20NTTG_Y_NNCCGCCATNW_1_4",
11,
{
{137, 198, 53, 9, 20, 12, 0, 559, 9, 70, 338},
{90, 71, 559, 559, 36, 559, 559, 7, 0, 84, 32},
{239, 90, 41, 21, 559, 1, 0, 9, 0, 68, 114},
{93, 200, 181, 14, 17, 0, 5, 23, 559, 338, 221},
}
},
{
"ZBED1_HT-SELEX_TAATAG20NCG_W_NTATCGCGAYATR_2_3",
13,
{
{1153, 441, 3841, 6, 0, 127, 4, 4, 5326, 6, 5276, 118, 3123},
{2613, 22, 15, 8, 5373, 3, 5357, 4, 9, 4330, 11, 273, 270},
{591, 56, 2065, 0, 6, 5979, 0, 6013, 12, 0, 10, 635, 1876},
{711, 5321, 8, 5510, 18, 2, 110, 0, 0, 865, 144, 5055, 608},
}
},
{
"ZBTB12_HT-SELEX_TACTGG40NGGA_KV_NGCTGNNCCGCGYN_1_4",
14,
{
{5352, 134, 0, 0, 9, 3994, 5023, 10, 5, 0, 1, 603, 291, 2482},
{356, 3, 8389, 0, 0, 44, 8, 8389, 8389, 2, 8389, 1776, 4425, 2556},
{1667, 8389, 0, 50, 8389, 3177, 3331, 2, 0, 8389, 0, 8389, 419, 1777},
{1013, 46, 0, 8389, 6, 1174, 27, 9, 6, 0, 1, 98, 3964, 1575},
}
},
{
"ZBTB12_HT-SELEX_TACTGG40NGGA_KV_NGGCCTGCCGTCNT_1_4",
14,
{
{743, 0, 1, 0, 15, 1, 0, 61, 26, 1, 6, 117, 63, 509},
{848, 1, 4, 3448, 3448, 0, 0, 3448, 3448, 0, 30, 3448, 861, 226},
{1513, 3448, 3448, 0, 1, 1, 3448, 231, 92, 3448, 35, 86, 1602, 250},
{344, 0, 0, 3, 0, 3448, 0, 137, 91, 2, 3448, 241, 922, 3448},
}
},
{
"ZBTB14_HT-SELEX_TGACTG40NATG_KAE_NTGCRCGTGCACGYGN_1_4",
16,
{
{4906, 352, 206, 4, 176, 3, 2, 2, 3, 1, 10512, 0, 4, 1556, 408, 6178},
{228, 1257, 311, 10512, 2, 10512, 1, 44, 4, 10512, 100, 10512, 1, 3562, 369, 584},
{4558, 199, 10512, 4, 10336, 1, 10512, 23, 10512, 1, 7, 1, 10512, 11, 10512, 1724},
{819, 10512, 468, 16, 21, 2, 1, 10512, 130, 2, 8, 408, 1, 6950, 513, 2026},
}
},
{
"ZBTB18_HT-SELEX_TGCAGC40NATT_KR_NWTCCAGATGTKN_1_2",
13,
{
{11844, 11807, 3658, 7207, 0, 26951, 0, 26951, 11, 0, 105, 796, 3572},
{4049, 4314, 3011, 26951, 26951, 6, 458, 3421, 14, 4, 1918, 718, 9900},
{6495, 7334, 9733, 3848, 10, 2, 26951, 784, 402, 26951, 70, 13196, 7426},
{4562, 15144, 26951, 16, 2, 325, 0, 740, 26951, 0, 26951, 13755, 6052},
}
},
{
"ZBTB20_FLI1_TTCTAC40NCGA_YYIII_NSCGGAAGCTATASRYYN_2_3",
18,
{
{457, 54, 47, 21, 11, 848, 662, 289, 61, 38, 846, 20, 871, 33, 259, 120, 94, 276},
{20, 603, 861, 5, 7, 15, 15, 265, 851, 91, 34, 32, 30, 574, 31, 158, 192, 199},
{320, 257, 14, 872, 872, 4, 6, 740, 42, 97, 73, 34, 38, 265, 609, 41, 144, 97},
{75, 10, 10, 3, 15, 29, 374, 29, 91, 834, 38, 869, 16, 200, 82, 694, 651, 301},
}
},
{
"ZBTB20_HT-SELEX_TTCGCC40NGAC_KR_NYAAYGTATRKN_1_2",
12,
{
{2812, 2394, 14209, 14209, 11, 1364, 0, 14209, 1441, 8538, 275, 4188},
{2204, 5894, 643, 374, 6312, 3410, 1232, 0, 1190, 116, 3546, 3975},
{4024, 2666, 6212, 573, 588, 14209, 0, 249, 31, 5670, 8996, 3868},
{5168, 8315, 1836, 895, 7896, 290, 14209, 50, 14209, 302, 5212, 2177},
}
},
{
"ZBTB22_HT-SELEX_TGCCTC40NCAA_KP_NKCACTANNNTAGTGMN_1_3",
17,
{
{1550, 236, 9, 6435, 5, 2873, 6435, 47, 2484, 3193, 49, 6435, 5, 6, 13, 4077, 2782},
{1525, 22, 6435, 43, 6435, 1599, 16, 2622, 848, 548, 25, 480, 0, 0, 0, 2358, 464},
{495, 2330, 3, 17, 0, 514, 9, 516, 835, 2666, 13, 1634, 6435, 65, 6435, 16, 1539},
{2864, 4105, 0, 3, 20, 6435, 24, 3251, 2268, 28, 6435, 2748, 10, 6435, 0, 207, 1650},
}
},
{
"ZBTB26_HT-SELEX_TGAAGG40NGAT_KAE_NMTCYAGAAAAN_1_3",
12,
{
{1735, 3379, 64, 0, 6, 5296, 87, 5296, 5296, 5296, 5296, 1753},
{660, 1918, 0, 5296, 2407, 63, 0, 1, 232, 1611, 1023, 988},
{1664, 817, 81, 0, 155, 268, 5296, 0, 371, 1121, 1870, 1481},
{1238, 1385, 5296, 0, 2890, 95, 0, 0, 1034, 1766, 911, 1074},
}
},
{
"ZBTB2_HT-SELEX_TTAAAT40NAAT_KT_NTTTMCGGTWAN_1_4",
12,
{
{1412, 1088, 713, 924, 701, 0, 0, 6, 0, 3847, 5096, 1289},
{721, 1264, 1085, 1382, 4395, 5096, 472, 5, 5, 62, 1466, 2431},
{1535, 1096, 359, 223, 14, 11, 5096, 5096, 0, 226, 986, 514},
{1428, 5096, 5096, 5096, 54, 0, 0, 346, 5096, 1249, 993, 861},
}
},
{
"ZBTB32_HT-SELEX_TACTAA40NATT_KT_NRTACAGTNNNACTGTAYN_2_4",
19,
{
{882, 356, 5, 3560, 0, 3556, 0, 0, 2390, 1559, 370, 3558, 4, 0, 3, 1, 3555, 168, 1856},
{764, 3, 1, 5, 3560, 3, 3, 4, 109, 213, 726, 3, 3561, 4, 0, 2, 1, 3064, 72},
{65, 3057, 3, 0, 1, 4, 3562, 0, 723, 215, 104, 5, 2, 4, 3562, 4, 2, 2, 748},
{1849, 156, 3563, 0, 0, 8, 6, 3558, 339, 1574, 2362, 1, 4, 3559, 0, 3560, 0, 335, 885},
}
},
{
"ZBTB33_Methyl-HT-SELEX_TTGCGA40NGTA_KR_NRCGCNNWTTTAACATAAYN_1_4",
20,
{
{13189, 11391, 3, 8, 271, 8913, 16241, 10599, 59, 0, 680, 24751, 24751, 2, 24751, 0, 24751, 24751, 2423, 11381},
{4362, 1, 24751, 2, 24751, 9776, 4909, 846, 189, 40, 107, 29, 2156, 24751, 0, 3, 1, 1, 12260, 4998},
{6361, 13360, 0, 24751, 2743, 4, 302, 267, 0, 0, 2449, 323, 3, 0, 1545, 0, 9, 3, 1037, 5970},
{839, 1, 3, 3, 85, 6058, 3299, 14152, 24751, 24751, 24751, 1092, 3, 1, 7, 24751, 1, 94, 12491, 2402},
}
},
{
"ZBTB33_TEAD4_TCCGCT40NGGAC_YJII_NWGGWATGYNAARWATKYN_1_3",
19,
{
{616, 826, 1114, 229, 1810, 2255, 2, 44, 140, 1076, 2255, 2255, 725, 1387, 2255, 4, 42, 214, 560},
{670, 533, 68, 231, 172, 4, 146, 484, 1495, 378, 149, 178, 450, 504, 18, 131, 256, 1031, 393},
{416, 368, 2255, 2255, 16, 9, 7, 2255, 140, 517, 578, 3037, 1529, 35, 20, 39, 1566, 648, 989},
{552, 1428, 156, 276, 445, 17, 2255, 2327, 760, 284, 137, 261, 607, 867, 60, 2255, 688, 1224, 312},
}
},
{
"ZBTB37_HT-SELEX_TCGCGT40NCGG_KR_NTGCCGNNTTRGCCGWN_2_3",
17,
{
{2829, 990, 348, 6, 523, 291, 2302, 3265, 209, 276, 4988, 173, 36, 153, 231, 6400, 1301},
{1621, 699, 228, 8212, 7756, 34, 1542, 2452, 203, 275, 8, 56, 8184, 8161, 17, 145, 2914},
{1771, 1544, 8139, 116, 0, 8198, 350, 2496, 1162, 318, 3227, 8228, 66, 32, 8211, 627, 727},
{2004, 6726, 442, 0, 18, 15, 4033, 14, 7911, 8032, 53, 3, 20, 39, 20, 1391, 3284},
}
},
{
"ZBTB37_Methyl-HT-SELEX_TATGTC40NGGA_KR_NYACCGCRNNYACCGYR_2_3",
17,
{
{709, 725, 3602, 107, 58, 1215, 770, 1323, 1190, 642, 632, 3636, 120, 78, 1139, 371, 1324},
{700, 2289, 393, 3877, 3726, 153, 3372, 537, 1257, 716, 2545, 150, 3892, 3840, 114, 2937, 804},
{690, 168, 1698, 161, 1667, 3637, 877, 2514, 509, 359, 188, 1119, 89, 369, 3596, 475, 2357},
{1809, 1358, 165, 141, 35, 32, 942, 265, 951, 2189, 1163, 69, 91, 101, 82, 811, 318},
}
},
{
"ZBTB43_HT-SELEX_TACGGT40NTAC_KR_NGTGCCNNNNNNNYAGCACN_1_3",
20,
{
{2085, 116, 5, 0, 0, 8, 2502, 1078, 2292, 1642, 1613, 1322, 1284, 469, 5059, 12, 0, 5059, 66, 774},
{1001, 40, 10, 0, 5059, 5059, 1121, 1570, 937, 1095, 1085, 931, 976, 3296, 169, 3, 5059, 8, 5059, 851},
{810, 5059, 0, 5059, 10, 1, 306, 249, 771, 966, 818, 1628, 1818, 154, 10, 5059, 28, 37, 53, 931},
{1164, 105, 5059, 0, 29, 0, 1130, 2162, 1059, 1357, 1543, 1178, 981, 1764, 181, 4, 1153, 0, 129, 2504},
}
},
{
"ZBTB49_HT-SELEX_TCTAAT20NGA_AC_TTTCGCNTGGCNNGTCA_2_4",
17,
{
{0, 0, 402, 4, 41, 0, 9, 37, 55, 1116, 289, 1270, 0, 6, 0, 0, 2320},
{131, 0, 1179, 2523, 20, 3283, 1100, 14, 2, 205, 3489, 907, 916, 0, 113, 3066, 3},
{0, 0, 486, 14, 3253, 0, 286, 173, 3620, 3547, 172, 627, 883, 3347, 5, 0, 219},
{2367, 3038, 2525, 941, 48, 1, 837, 2641, 16, 310, 218, 8, 364, 0, 2716, 0, 410},
}
},
{
"ZBTB7A_FLI1_TCTGGC40NTAG_YYIII_NGACCCNCTTCCGNYN_1_3",
16,
{
{114, 112, 397, 38, 33, 54, 92, 12, 136, 5, 2, 0, 9, 12, 66, 76},
{186, 171, 226, 397, 397, 397, 212, 397, 6, 7, 397, 397, 37, 116, 196, 157},
{67, 397, 54, 35, 34, 28, 23, 17, 20, 2, 0, 2, 397, 213, 20, 82},
{31, 139, 80, 32, 21, 32, 70, 153, 397, 397, 2, 1, 131, 57, 201, 83},
}
},
{
"ZBTB7A_HT-SELEX_TGAATA20NGA_W_NGCGACCACCNN_1_4",
12,
{
{30, 47, 0, 21, 177, 0, 3, 177, 0, 42, 29, 84},
{35, 39, 177, 0, 43, 177, 177, 12, 177, 177, 28, 37},
{69, 177, 17, 177, 1, 0, 6, 0, 0, 9, 88, 35},
{43, 28, 0, 0, 8, 2, 5, 6, 0, 12, 32, 19},
}
},
{
"ZFP1_HT-SELEX_TGAACT40NAAG_KT_NTTTTATACCCAGCN_2_3",
15,
{
{1335, 716, 2909, 630, 800, 7262, 1, 7251, 312, 37, 142, 6741, 1801, 840, 1611},
{3056, 497, 1121, 2421, 2049, 180, 460, 325, 7232, 7358, 6851, 230, 632, 6986, 2072},
{1438, 280, 1404, 471, 1416, 302, 77, 128, 253, 54, 530, 344, 6785, 208, 585},
{1555, 7034, 6315, 6731, 6668, 72, 7277, 324, 310, 92, 2088, 2494, 738, 647, 3115},
}
},
{
"ZFP41_HT-SELEX_TCAGAA40NAGG_KV_NGCTAACTCTCCRCR_2_2",
15,
{
{1991, 164, 1180, 319, 10383, 10923, 0, 13, 0, 0, 0, 222, 3534, 622, 4933},
{3137, 13, 9715, 1030, 1253, 2, 10924, 183, 10923, 11, 10922, 10922, 884, 8929, 2620},
{2698, 10825, 367, 547, 61, 0, 0, 0, 3, 6, 3, 3, 6976, 584, 3738},
{3099, 0, 939, 10277, 404, 1, 3, 10800, 0, 10914, 5, 2, 269, 3264, 2131},
}
},
{
"ZIC1_HT-SELEX_TTTATT40NATC_KW_NMCCMCCYGCTGYGN_2_4",
15,
{
{1114, 15279, 938, 1297, 4131, 0, 666, 0, 3094, 0, 1849, 0, 2609, 0, 6162},
{6332, 6040, 23223, 23241, 17997, 24115, 23677, 15859, 0, 22407, 3538, 0, 11019, 397, 12018},
{10307, 7717, 0, 337, 312, 0, 0, 0, 22650, 0, 1660, 24012, 418, 22516, 587},
{6360, 0, 397, 383, 2883, 0, 0, 8258, 0, 4667, 20277, 0, 11906, 2381, 5346},
}
},
{
"ZIC1_Methyl-HT-SELEX_TAAATA40NTAT_KW_NRCCMCCYGCTGTGN_2_4",
15,
{
{1058, 17636, 1214, 3022, 5899, 0, 2026, 0, 3788, 0, 97, 0, 2535, 0, 10123},
{6155, 2944, 27117, 25816, 20866, 28295, 26941, 6300, 0, 27515, 2246, 0, 0, 0, 12282},
{12534, 9192, 0, 10, 0, 0, 4, 0, 26205, 0, 4875, 28316, 0, 25806, 887},
{8540, 0, 105, 512, 2539, 0, 0, 22011, 0, 1788, 23730, 0, 26429, 4372, 4996},
}
},
{
"ZNF12_HT-SELEX_TTCGGC40NAGC_KT_GGKSMTRYTTGTTWYAGCANN_2_3",
21,
{
{861, 28, 700, 544, 1806, 7, 2457, 6, 138, 2, 45, 1, 1, 4686, 312, 4540, 58, 93, 4834, 253, 1993},
{910, 0, 91, 1625, 3468, 44, 468, 3266, 78, 1394, 61, 0, 706, 9, 1899, 2019, 22, 5598, 397, 1342, 1347},
{5135, 5600, 3642, 3844, 323, 10, 2821, 768, 43, 0, 5610, 0, 0, 453, 5, 39, 5385, 30, 1480, 922, 1219},
{317, 46, 1803, 120, 677, 5610, 379, 2190, 5530, 5402, 20, 5616, 5562, 817, 3714, 974, 705, 17, 868, 3099, 1057},
}
},
{
"ZNF140_HT-SELEX_TGAGGT40NTCC_KS_NRCAATTCCGCTCN_1_3",
14,
{
{1718, 1438, 1, 4226, 4226, 0, 0, 9, 24, 58, 45, 11, 2, 1801},
{487, 62, 4226, 2, 2, 0, 0, 4226, 4226, 1, 4226, 229, 4226, 1149},
{558, 2788, 0, 8, 132, 0, 2, 1, 2, 4226, 2, 74, 2, 708},
{1463, 6, 5, 117, 1, 4226, 4226, 1, 181, 0, 2, 4226, 52, 568},
}
},
{
"ZNF143_HT-SELEX_TGCAAG20NCG_V_TWCCCAYAATGCATTG_3_4",
16,
{
{87, 949, 21, 2, 0, 1609, 0, 1295, 1572, 6, 59, 0, 1503, 345, 102, 382},
{509, 0, 1590, 1609, 1609, 0, 917, 143, 0, 0, 36, 1609, 153, 1067, 1138, 21},
{153, 13, 1, 0, 0, 4, 61, 310, 67, 1, 1553, 0, 3, 15, 13, 1518},
{1285, 652, 1, 0, 0, 3, 686, 0, 1, 1609, 9, 0, 27, 1080, 1199, 120},
}
},
{
"ZNF174_HT-SELEX_TACCGA40NATA_KS_NGNCRATCACTYGNCN_2_3",
16,
{
{162, 69, 142, 5, 297, 652, 0, 3, 795, 105, 15, 1, 0, 109, 29, 342},
{120, 35, 294, 797, 79, 3, 12, 801, 0, 718, 48, 385, 0, 433, 767, 193},
{267, 682, 225, 7, 484, 403, 2, 0, 7, 0, 115, 46, 792, 197, 0, 110},
{251, 116, 139, 5, 4, 0, 801, 8, 7, 164, 728, 410, 13, 62, 24, 156},
}
},
{
"ZNF177_HT-SELEX_TCACAT40NATG_KT_NTYGRTCKNNNNNNNNAGTCATN_1_3",
23,
{
{1279, 213, 2203, 1368, 7445, 13, 4, 103, 7190, 6782, 3241, 1466, 932, 4089, 4691, 4259, 13709, 318, 77, 6, 13709, 3, 2392},
{5258, 807, 8580, 30, 8, 7, 13709, 251, 3205, 370, 4247, 1296, 1293, 4972, 3217, 5742, 169, 1490, 997, 13709, 6, 74, 677},
{3654, 357, 2005, 13709, 6264, 16, 5, 9615, 1642, 5476, 4307, 7650, 7755, 2228, 3903, 2498, 2399, 13709, 23, 171, 16, 25, 5064},
{3518, 13709, 5129, 235, 2, 13709, 157, 4094, 1672, 1080, 1913, 3297, 3729, 2419, 1899, 1210, 99, 165, 13709, 3, 225, 13709, 5576},
}
},
{
"ZNF232_HT-SELEX_TATCAT20NACG_W_RTGTTAAAYGTAGATTAAG_2_4",
19,
{
{81, 25, 0, 4, 29, 146, 145, 149, 11, 8, 2, 142, 10, 158, 0, 2, 158, 159, 30},
{27, 23, 0, 9, 34, 2, 6, 4, 63, 0, 2, 0, 0, 0, 36, 15, 6, 0, 55},
{78, 31, 193, 0, 0, 0, 0, 0, 11, 191, 0, 67, 185, 0, 0, 28, 5, 0, 165},
{22, 149, 0, 186, 162, 0, 10, 2, 93, 0, 176, 22, 0, 0, 168, 175, 12, 0, 2},
}
},
{
"ZNF238_FLI1_TGTGAA40NTAC_YYIII_NRSCGGAAGCACATSTGN_2_3",
18,
{
{202, 447, 87, 165, 1, 1, 745, 624, 262, 115, 736, 24, 737, 23, 6, 24, 7, 1},
{208, 45, 525, 692, 0, 1, 0, 17, 22, 703, 7, 738, 22, 40, 708, 71, 16, 91},
{208, 249, 188, 21, 745, 745, 0, 2, 582, 40, 88, 91, 19, 120, 38, 43, 743, 415},
{127, 80, 38, 0, 0, 0, 5, 287, 1, 39, 17, 20, 17, 713, 13, 733, 31, 238},
}
},
{
"ZNF23_HT-SELEX_TGCTTT40NAGA_KT_NKGKCGCGGNCATGGKNGN_2_3",
19,
{
{67, 35, 41, 93, 9, 11, 7, 2, 7, 71, 41, 480, 0, 0, 7, 56, 62, 9, 167},
{92, 45, 49, 7, 472, 3, 435, 0, 1, 342, 469, 0, 22, 0, 0, 7, 122, 8, 129},
{162, 300, 412, 158, 46, 479, 98, 478, 482, 66, 69, 30, 31, 472, 478, 338, 50, 472, 30},
{158, 145, 21, 261, 21, 5, 61, 0, 4, 2, 0, 5, 472, 18, 3, 95, 245, 4, 154},
}
},
{
"ZNF250_HT-SELEX_TGGGTT40NCGT_KN_NTAGGCCYAN_1_3b0",
10,
{
{114, 105, 557, 31, 0, 0, 73, 0, 557, 61},
{225, 348, 99, 186, 34, 557, 557, 265, 30, 310},
{135, 84, 83, 557, 557, 0, 119, 22, 93, 72},
{83, 557, 114, 72, 7, 25, 116, 292, 45, 114},
}
},
{
"ZNF263_HT-SELEX_TTAGTA40NCTC_KS_NGTGCTCCCN_1_4",
10,
{
{454, 76, 0, 76, 63, 38, 0, 7, 203, 224},
{561, 129, 47, 614, 1525, 43, 1525, 1525, 1525, 498},
{395, 1525, 0, 1525, 0, 0, 0, 5, 53, 320},
{115, 18, 1525, 38, 15, 1525, 51, 0, 119, 483},
}
},
{
"ZNF274_HT-SELEX_TGCAGT40NAAG_KV_NRTRTGAGTTCTCRYN_2_3",
16,
{
{7978, 10812, 1041, 16867, 139, 11, 30115, 1770, 71, 114, 15, 0, 5, 8629, 4050, 7599},
{7294, 4819, 9979, 23, 300, 5, 19, 2889, 20, 13338, 31181, 0, 29919, 907, 15335, 5479},
{8315, 17492, 2362, 13540, 4331, 31185, 1445, 29909, 104, 0, 6, 0, 0, 20538, 6974, 8877},
{7598, 3308, 26041, 2655, 29357, 0, 1242, 164, 31153, 27470, 8, 31180, 2991, 5406, 12410, 9231},
}
},
{
"ZNF276_HT-SELEX_TGCTCA40NCTG_KT_NTTAAGGNNGTANNNWCSNCCTTAN_2_4",
25,
{
{1855, 2505, 6363, 11001, 10631, 900, 2875, 2625, 4012, 37, 1545, 9760, 1356, 5379, 218, 5045, 388, 888, 7023, 596, 109, 39, 1409, 8957, 4545},
{2978, 419, 572, 173, 666, 69, 915, 1178, 2661, 67, 803, 4134, 955, 2686, 2248, 358, 11002, 7666, 995, 10381, 10645, 1665, 303, 1271, 2404},
{4177, 950, 758, 291, 1263, 10707, 10440, 2162, 2384, 11003, 348, 1946, 2343, 789, 5914, 305, 81, 2811, 1042, 432, 77, 767, 254, 1394, 1481},
{1997, 10392, 8920, 477, 135, 78, 426, 5043, 1950, 54, 10270, 67, 6354, 2153, 2628, 5795, 29, 1736, 1948, 2855, 907, 10733, 10755, 6635, 2578},
}
},
{
"ZNF281_HT-SELEX_TAAAGT40NAGC_KR_GCCCCTCCCCCM_2_4",
12,
{
{326, 49, 97, 3, 155, 45, 0, 36, 79, 96, 116, 1452},
{428, 2098, 2104, 2129, 2036, 0, 2130, 2116, 2110, 2092, 2118, 495},
{1773, 19, 28, 0, 11, 0, 2, 0, 29, 151, 0, 36},
{367, 109, 10, 34, 35, 2137, 2, 0, 94, 215, 54, 167},
}
},
{
"ZNF282_HT-SELEX_TACCCT40NTTA_KR_NTTCCCMYNACACN_1_3",
14,
{
{215, 332, 96, 11, 12, 10, 596, 32, 429, 859, 0, 859, 41, 87},
{189, 253, 123, 859, 859, 859, 264, 557, 131, 143, 859, 482, 859, 101},
{168, 136, 73, 8, 0, 4, 8, 39, 183, 8, 0, 18, 42, 401},
{286, 859, 859, 6, 0, 37, 110, 303, 117, 2, 19, 58, 18, 270},
}
},
{
"ZNF282_HT-SELEX_TGCCTG20NGA_AC_CTTTCCCMYAACACKNN_2_4",
17,
{
{21, 39, 16, 3, 0, 0, 0, 140, 12, 256, 277, 2, 242, 1, 14, 157, 44},
{196, 21, 0, 2, 209, 208, 205, 99, 132, 3, 0, 210, 44, 210, 0, 40, 98},
{50, 7, 8, 3, 2, 0, 3, 0, 2, 37, 0, 4, 2, 2, 297, 60, 97},
{45, 378, 387, 380, 0, 1, 2, 21, 126, 61, 2, 3, 7, 2, 129, 43, 51},
}
},
{
"ZNF296_HT-SELEX_TTAAGT40NCCT_KS_NASTGGWCASN_1_4",
11,
{
{133, 1151, 163, 45, 0, 0, 764, 20, 1151, 113, 106},
{313, 267, 368, 96, 10, 3, 79, 1151, 37, 580, 226},
{328, 704, 783, 0, 1151, 1151, 0, 27, 144, 571, 212},
{377, 237, 63, 1151, 0, 12, 387, 19, 36, 479, 607},
}
},
{
"ZNF306_HT-SELEX_TAGGGC20NGGT_AD_TGGKCTARCCTCGA_2_4",
14,
{
{105, 4, 65, 2, 145, 0, 1344, 381, 2, 1, 1, 8, 116, 1325},
{151, 5, 2, 2, 1283, 7, 0, 0, 1320, 1329, 5, 1284, 28, 29},
{135, 1029, 1043, 513, 28, 6, 0, 756, 3, 0, 8, 56, 967, 355},
{818, 0, 1, 516, 3, 1031, 0, 6, 0, 8, 1007, 90, 40, 34},
}
},
{
"ZNF32_HT-SELEX_TAGGTC40NACG_KAE_NYGTAACNYGAYACN_2_4",
15,
{
{1925, 659, 102, 1301, 5744, 5960, 227, 1616, 182, 1057, 5981, 170, 5461, 203, 454},
{1311, 2449, 71, 841, 641, 48, 5068, 2416, 2528, 129, 17, 2529, 1332, 5423, 3167},
{1728, 1230, 5969, 244, 140, 55, 416, 1022, 412, 5417, 66, 383, 327, 738, 1503},
{1028, 2991, 72, 5227, 679, 61, 2320, 938, 3296, 519, 48, 3345, 134, 1212, 868},
}
},
{
"ZNF343_HT-SELEX_TGGCGT40NCCT_KT_NYGCTTCACCNCGGYMN_2_4",
17,
{
{10105, 4185, 4153, 0, 19, 0, 0, 33687, 596, 3426, 18171, 878, 1177, 2191, 1464, 30490, 12611},
{24859, 37120, 151, 48708, 27, 34, 48704, 21143, 46517, 40351, 3888, 47833, 394, 1946, 34074, 16736, 14914},
{10803, 1986, 47061, 0, 0, 4, 0, 860, 2241, 9030, 15622, 237, 48313, 46961, 1258, 2040, 14645},
{2940, 9478, 489, 8, 48711, 48706, 0, 3644, 2021, 6764, 11027, 4238, 354, 1520, 13952, 3551, 6537},
}
},
{
"ZNF345_HT-SELEX_TGTGGT40NGGC_KT_TTGCAACNNNNNCAACYGKACN_2_3",
22,
{
{117, 627, 95, 184, 3314, 3367, 0, 1682, 247, 925, 1005, 1595, 33, 3115, 3348, 0, 171, 6, 204, 2965, 154, 640},
{508, 394, 1, 3327, 3, 3, 3370, 876, 1236, 551, 687, 166, 3322, 198, 18, 3370, 2118, 24, 315, 372, 3169, 1258},
{145, 36, 3346, 35, 104, 20, 1, 579, 457, 1508, 1085, 1322, 134, 83, 29, 1, 513, 3370, 1058, 619, 37, 665},
{3017, 2988, 0, 0, 23, 0, 0, 232, 1430, 385, 592, 286, 166, 302, 13, 0, 1005, 21, 2009, 415, 514, 807},
}
},
{
"ZNF384_HT-SELEX_TAAATT40NCTG_KT_TTTTTNNNNNNNNNNNNAAAAA_1_4",
22,
{
{19, 0, 0, 22, 104, 70, 120, 95, 106, 121, 141, 105, 115, 122, 97, 137, 128, 460, 460, 460, 460, 460},
{88, 44, 51, 32, 176, 156, 137, 131, 104, 127, 106, 113, 94, 118, 113, 70, 83, 165, 58, 39, 54, 99},
{104, 26, 16, 21, 199, 82, 101, 132, 115, 85, 106, 162, 118, 132, 138, 135, 171, 220, 42, 32, 55, 98},
{460, 460, 460, 460, 460, 153, 103, 103, 136, 127, 107, 80, 133, 88, 112, 119, 78, 68, 29, 0, 0, 22},
}
},
{
"ZNF385D_HT-SELEX_TAAAGT40NAGC_KT_NCGTCGCGACGN_1_3",
12,
{
{137, 116, 15, 20, 0, 8, 13, 47, 397, 18, 233, 56},
{150, 397, 0, 7, 397, 13, 397, 18, 0, 397, 50, 43},
{44, 69, 397, 4, 13, 397, 1, 397, 15, 4, 397, 163},
{66, 239, 7, 397, 37, 6, 3, 3, 3, 9, 81, 136},
}
},
{
"ZNF396_HT-SELEX_TTAAAT40NAAT_KW_NTGTMCGAAAN_1_4",
11,
{
{5190, 18, 0, 140, 8579, 10, 39, 18976, 18976, 18976, 868},
{6319, 386, 34, 61, 10397, 18976, 17, 83, 14, 10, 6161},
{7400, 15, 18976, 0, 3, 30, 18976, 919, 4, 0, 7977},
{67, 18976, 1, 18976, 33, 0, 170, 1959, 681, 598, 3970},
}
},
{
"ZNF410_HT-SELEX_TGCACT20NGA_AC_NNCATCCCATAATANTC_3_3",
17,
{
{661, 1715, 1, 3985, 50, 69, 12, 0, 3985, 0, 3987, 3983, 4, 3930, 1069, 172, 798},
{700, 1872, 3641, 2, 33, 3949, 3986, 3986, 5, 9, 8, 2, 6, 17, 1285, 818, 2628},
{950, 399, 0, 1, 124, 1, 0, 1, 1, 0, 0, 3, 0, 43, 619, 788, 93},
{1677, 2, 370, 4, 3827, 4, 0, 0, 2, 3987, 0, 1, 3984, 24, 1015, 2274, 520},
}
},
{
"ZNF435_HT-SELEX_TATTTA20NTTG_W_AGTGTTAACAGARCACCT_3_4",
18,
{
{40, 15, 0, 0, 0, 0, 50, 60, 0, 52, 1, 59, 47, 0, 59, 0, 0, 1},
{9, 4, 3, 0, 0, 0, 0, 0, 59, 1, 0, 0, 0, 59, 3, 59, 52, 14},
{8, 40, 0, 59, 0, 0, 11, 0, 0, 0, 56, 0, 12, 0, 0, 0, 2, 4},
{8, 10, 59, 0, 59, 59, 3, 4, 0, 16, 0, 0, 0, 0, 0, 1, 5, 40},
}
},
{
"ZNF444_HT-SELEX_TCCTGC40NTCG_KAE_NCRTCCCCCTCCCCCN_2_3",
16,
{
{1572, 860, 1930, 1528, 18, 23, 15, 2, 59, 36, 6, 18, 8, 25, 15, 2219},
{3131, 6682, 576, 1176, 8507, 8520, 8523, 8521, 8501, 67, 8525, 8524, 8522, 8260, 8530, 3764},
{2104, 1062, 6411, 113, 20, 8, 0, 14, 4, 12, 0, 3, 8, 14, 3, 618},
{1721, 1297, 237, 7052, 23, 10, 26, 30, 13, 8495, 30, 15, 17, 407, 26, 1927},
}
},
{
"ZNF449_HT-SELEX_TGCGAG40NTTC_KT_NTCGCGNGCMARCAN_1_4",
15,
{
{542, 370, 10, 462, 5, 48, 1052, 6, 4, 522, 1601, 564, 1, 1601, 230},
{233, 210, 1601, 0, 1601, 0, 203, 8, 1601, 1079, 82, 128, 1601, 370, 203},
{629, 190, 0, 1601, 0, 1601, 86, 1601, 9, 11, 29, 1037, 0, 59, 663},
{196, 1601, 20, 4, 0, 0, 260, 166, 3, 14, 110, 67, 2, 203, 505},
}
},
{
"ZNF449_HT-SELEX_TGCGAG40NTTC_KT_RCGCCCAACC_1_4",
10,
{
{354, 6, 0, 64, 9, 0, 779, 779, 0, 81},
{101, 779, 24, 779, 779, 779, 25, 47, 779, 779},
{425, 12, 779, 91, 171, 19, 2, 0, 2, 72},
{61, 56, 0, 46, 0, 0, 41, 0, 0, 16},
}
},
{
"ZNF454_HT-SELEX_TAGTTC40NATC_KN_NRGCGCCNGGCGCYN_1_3",
15,
{
{855, 1413, 154, 0, 0, 11, 33, 1544, 0, 12, 0, 0, 0, 0, 2102},
{175, 0, 14, 3472, 0, 3472, 3472, 169, 32, 9, 3472, 2, 3472, 2121, 389},
{306, 2059, 3472, 2, 3472, 6, 16, 178, 3472, 3472, 0, 3472, 0, 0, 137},
{2137, 0, 3, 0, 4, 1, 0, 1582, 45, 21, 0, 3, 188, 1352, 844},
}
},
{
"ZNF454_HT-SELEX_TAGTTC40NATC_KN_TRGCGCCGGCGCYN_1_3",
14,
{
{2588, 6904, 2437, 43, 0, 0, 0, 25, 8, 16, 9, 0, 458, 5510},
{979, 71, 7, 18217, 11, 18217, 18217, 3, 6, 18217, 16, 18217, 12355, 4166},
{1535, 11313, 18217, 13, 18217, 1, 6, 18217, 18217, 1, 18217, 86, 207, 3176},
{18217, 124, 0, 6, 0, 0, 8, 0, 0, 0, 85, 2460, 5863, 5366},
}
},
{
"ZNF460_HT-SELEX_40NTTTATTTATAA_KAK_NAACGCCCCCCGN_1_3b0",
13,
{
{1131, 10105, 10105, 10, 8, 0, 8, 2, 55, 0, 3, 2379, 4008},
{6750, 769, 2628, 10105, 214, 10105, 10105, 10105, 10105, 10105, 10105, 722, 2902},
{1389, 1997, 139, 17, 10105, 0, 0, 0, 0, 0, 0, 10105, 1543},
{835, 444, 110, 26, 473, 1, 4, 3, 8, 4, 4, 250, 1651},
}
},
{
"ZNF501_HT-SELEX_TGTTTA40NACG_KAE_NSSCGACGCGAACMN_2_4b0",
15,
{
{150, 118, 109, 37, 117, 717, 17, 69, 22, 16, 710, 686, 122, 486, 152},
{308, 206, 121, 688, 170, 60, 729, 50, 732, 52, 97, 197, 697, 170, 341},
{161, 435, 559, 112, 686, 7, 10, 726, 8, 735, 22, 47, 58, 123, 103},
{121, 123, 65, 66, 49, 51, 40, 17, 36, 26, 126, 62, 37, 104, 145},
}
},
{
"ZNF524_HT-SELEX_TCTATG40NTAG_AI_ACCCTTGAACCC_2_5",
12,
{
{2350, 83, 109, 26, 45, 87, 160, 2203, 2371, 2, 18, 32},
{155, 2027, 2051, 2039, 48, 2356, 25, 303, 6, 2075, 2074, 2065},
{111, 58, 65, 78, 17, 102, 2764, 473, 5, 3, 6, 25},
{132, 61, 82, 41, 2731, 1241, 27, 243, 6, 11, 7, 25},
}
},
{
"ZNF524_HT-SELEX_TCTATG40NTAG_AI_CTCGRACCCGTGCN_2_5",
14,
{
{101, 10, 13, 38, 639, 963, 0, 1, 0, 148, 273, 388, 483, 220},
{774, 19, 823, 5, 93, 3, 865, 866, 863, 139, 269, 145, 725, 448},
{174, 4, 16, 1044, 300, 2, 0, 0, 0, 946, 330, 895, 259, 130},
{124, 1050, 132, 3, 113, 8, 0, 0, 5, 888, 894, 145, 391, 103},
}
},
{
"ZNF580_HT-SELEX_TGGCCA40NTTC_KAE_MCTACCCYNNNMCTACCCY_2_4",
19,
{
{450, 111, 134, 1508, 34, 36, 342, 255, 440, 278, 451, 594, 140, 135, 1504, 41, 40, 381, 348},
{951, 1451, 146, 84, 1525, 1517, 1234, 519, 541, 644, 427, 811, 1467, 138, 60, 1513, 1517, 1293, 457},
{401, 80, 19, 20, 12, 27, 296, 79, 160, 224, 314, 355, 73, 18, 37, 3, 26, 339, 83},
{135, 195, 1493, 54, 24, 31, 397, 921, 380, 374, 329, 110, 156, 1497, 53, 18, 7, 387, 960},
}
},
{
"ZNF580_HT-SELEX_TGGCCA40NTTC_KAE_NRTTATGTTAAAWWNYTACCNYN_2_4",
23,
{
{419, 1789, 3, 1, 3888, 0, 0, 0, 22, 3559, 3888, 3862, 469, 1872, 2284, 273, 87, 3888, 0, 0, 1102, 449, 1161},
{1302, 237, 0, 0, 0, 58, 1, 0, 3, 261, 0, 0, 20, 45, 180, 720, 0, 0, 3835, 3888, 1158, 870, 647},
{536, 1822, 0, 0, 0, 0, 3889, 125, 2, 31, 2, 23, 45, 230, 981, 59, 0, 2, 0, 0, 491, 234, 956},
{1632, 176, 3888, 3888, 1, 3848, 0, 3789, 3878, 236, 0, 11, 3364, 1824, 443, 2988, 3820, 1, 98, 0, 1138, 2572, 1124},
}
},
{
"ZNF580_HT-SELEX_TTCAGG40NTGC_KP_CCTACCCTNNCCTACCCY_2_4",
18,
{
{30, 17, 0, 121, 10, 6, 12, 26, 18, 43, 39, 5, 4, 121, 6, 6, 16, 17},
{106, 112, 35, 24, 121, 121, 113, 44, 61, 18, 99, 119, 21, 28, 120, 120, 110, 48},
{43, 1, 3, 0, 1, 4, 4, 3, 10, 30, 27, 4, 4, 6, 0, 2, 8, 4},
{7, 0, 121, 14, 1, 2, 6, 101, 34, 29, 6, 6, 123, 7, 2, 1, 18, 67},
}
},
{
"ZNF660_HT-SELEX_TGCACG40NTTG_KV_NYTGATNNCCCAYCCTRN_2_2",
18,
{
{7679, 4664, 0, 39, 15300, 3, 3695, 5761, 183, 31, 73, 15003, 3496, 2073, 28, 877, 9803, 2529},
{3303, 4794, 24, 0, 578, 24, 1248, 4151, 13769, 15611, 15697, 1322, 8693, 13506, 14847, 783, 1930, 6563},
{3528, 742, 0, 15692, 28, 0, 4840, 4132, 524, 36, 11, 1483, 1883, 1062, 7, 774, 4496, 1751},
{1193, 8773, 15700, 0, 146, 15685, 5920, 1659, 4801, 131, 12, 870, 5655, 3197, 2723, 15179, 1962, 4861},
}
},
{
"ZNF684_HT-SELEX_TACCGG40NAGT_KAF_NYACAGTCCWCCCCTTKN_2_3",
18,
{
{524, 82, 1238, 9, 1184, 60, 9, 13, 40, 1012, 3, 44, 7, 0, 249, 56, 216, 606},
{168, 403, 24, 1253, 11, 216, 14, 1236, 1221, 9, 1226, 1253, 1229, 1263, 129, 59, 168, 201},
{362, 314, 68, 9, 110, 1135, 59, 25, 2, 57, 63, 10, 7, 0, 18, 14, 514, 326},
{206, 721, 19, 19, 131, 74, 1259, 10, 67, 220, 61, 6, 92, 3, 1107, 1224, 619, 127},
}
},
{
"ZNF704_HT-SELEX_TATTTC40NGCA_KV_NRCCGGCCGGYN_1_2",
12,
{
{7992, 17868, 107, 87, 68, 236, 6, 130, 41, 71, 1231, 16009},
{17554, 1643, 46953, 46953, 92, 1350, 46953, 46953, 75, 869, 28988, 5356},
{5462, 29085, 828, 67, 46953, 46953, 1345, 104, 46953, 46953, 1629, 17446},
{15945, 1204, 52, 38, 160, 24, 253, 55, 145, 84, 17965, 8142},
}
},
{
"ZNF713_HT-SELEX_TACGGT40NTAC_KP_NAGAAAAAAGACWRGAAAN_2_3",
19,
{
{1028, 3106, 531, 4370, 4366, 4140, 4370, 4370, 4262, 1, 4368, 14, 2186, 1862, 71, 4369, 4329, 3695, 1036},
{925, 1245, 0, 0, 82, 0, 1, 1, 2, 0, 61, 4366, 4, 35, 0, 2, 11, 218, 1043},
{775, 589, 4150, 0, 1, 497, 0, 0, 0, 4370, 0, 3, 6, 2259, 4331, 2, 37, 600, 1813},
{1641, 190, 2, 0, 0, 0, 0, 0, 183, 2, 0, 12, 2181, 530, 2, 5, 47, 372, 477},
}
},
{
"ZNF713_HT-SELEX_TACGGT40NTAC_KP_NMGACGACTGCCACGAAAN_2_3",
19,
{
{5127, 8236, 899, 21158, 2183, 4237, 21160, 1110, 15, 0, 16, 34, 21154, 87, 127, 21156, 21103, 18256, 5007},
{4349, 10560, 6, 40, 18617, 12, 42, 18070, 321, 11, 21169, 21064, 38, 21051, 17, 17, 20, 482, 6409},
{4409, 643, 20667, 10, 996, 20248, 11, 4214, 77, 21168, 19, 13, 15, 276, 21071, 12, 103, 2233, 8015},
{7290, 2793, 6, 0, 4504, 8, 0, 262, 20913, 15, 11, 111, 207, 17, 8, 4, 32, 1508, 1745},
}
},
{
"ZNF713_HT-SELEX_TAGGAT20NAGT_AD_TAGAYRAYTGMCANGAA_3_4",
17,
{
{4934, 17170, 677, 17638, 18101, 10775, 17640, 18855, 6444, 13, 60, 34, 17625, 56, 69, 17637, 17632},
{153, 251, 38, 19, 5748, 77, 58, 6213, 48, 31, 17577, 17493, 14, 17553, 58, 0, 7},
{71, 19, 17550, 0, 867, 6849, 9, 50, 14, 17590, 6, 12, 11, 27, 17635, 6, 4},
{12576, 299, 6, 5, 469, 21, 25, 10, 17543, 18, 2, 149, 1, 1, 24, 7, 6},
}
},
{
"ZNF740_HT-SELEX_TGGTCT20NCTT_Y_NCCCCCCCAC_1_4",
10,
{
{589, 196, 146, 21, 20, 8, 53, 108, 2151, 433},
{995, 2151, 2151, 2151, 2151, 2151, 2151, 2151, 587, 2151},
{382, 27, 7, 8, 12, 21, 38, 23, 114, 184},
{185, 145, 49, 34, 33, 30, 23, 104, 310, 708},
}
},
{
"ZNF75A_HT-SELEX_CCATA14N_V_GCTTTTCCCACA_2_4",
12,
{
{13, 17, 2, 0, 2, 0, 0, 5, 0, 113, 3, 101},
{15, 109, 12, 3, 1, 1, 126, 125, 121, 0, 120, 9},
{145, 42, 3, 2, 3, 5, 0, 0, 0, 7, 0, 10},
{52, 7, 127, 125, 123, 125, 0, 4, 3, 2, 0, 6},
}
},
{
"ZNF771_HT-SELEX_TCTGCA40NATA_KT_NRCGCTAACCATTRN_2_3",
15,
{
{14577, 17714, 471, 4170, 827, 221, 49792, 50933, 2, 6, 51629, 278, 106, 17882, 10430},
{8098, 348, 51560, 1669, 51450, 647, 223, 2142, 51958, 51942, 223, 16523, 1730, 6670, 14457},
{13847, 31482, 543, 47381, 26, 29, 4244, 215, 65, 0, 698, 217, 26, 25757, 11789},
{15452, 5221, 622, 3607, 66, 51549, 50, 69, 58, 33, 28, 43966, 51364, 9686, 15298},
}
},
{
"ZNF784_HT-SELEX_TACCAA40NTTA_KV_STACYTACCKY_1_2",
11,
{
{1757, 1762, 6529, 26, 71, 206, 6529, 39, 135, 680, 1852},
{2113, 2212, 6, 6529, 4347, 229, 35, 6529, 6529, 559, 3503},
{4416, 2273, 0, 0, 77, 96, 42, 10, 555, 4783, 1428},
{554, 6529, 0, 69, 2182, 6529, 22, 124, 154, 1746, 3026},
}
},
{
"ZNF787_HT-SELEX_TCTGCC40NCAC_KV_RATGCMNNNNNNNTGCCTCR_1_4",
20,
{
{631, 1801, 1, 163, 12, 1530, 227, 350, 483, 546, 441, 369, 355, 286, 196, 4, 11, 7, 4, 762},
{46, 45, 7, 15, 1801, 272, 973, 555, 376, 386, 567, 683, 480, 83, 16, 1801, 1801, 11, 1801, 359},
{1170, 15, 19, 1801, 2, 31, 329, 449, 394, 398, 383, 475, 672, 260, 1801, 0, 2, 4, 8, 1039},
{110, 27, 1801, 63, 10, 57, 272, 447, 547, 471, 410, 274, 294, 1801, 72, 0, 6, 1801, 160, 262},
}
},
{
"ZNF787_HT-SELEX_TCTGCC40NCAC_KV_TGCCTCMGTTTMCCY_2_4",
15,
{
{103, 100, 130, 3, 0, 0, 488, 164, 8, 21, 23, 338, 22, 72, 82},
{87, 70, 548, 575, 7, 589, 70, 0, 57, 24, 21, 246, 571, 535, 357},
{89, 515, 13, 8, 3, 7, 74, 575, 5, 100, 94, 37, 42, 59, 116},
{492, 76, 0, 0, 585, 0, 36, 25, 585, 555, 563, 13, 35, 24, 190},
}
},
{
"ZNF821_HT-SELEX_TGAGTT40NCGG_KX_NRGACRGACRGACRN_1_4",
15,
{
{2688, 2270, 270, 9906, 308, 8554, 1461, 9906, 269, 5589, 941, 9906, 203, 7094, 2038},
{3771, 1665, 375, 170, 9906, 863, 463, 24, 9906, 1673, 515, 280, 9906, 618, 2389},
{1056, 7636, 9906, 110, 46, 1352, 9906, 54, 118, 4317, 9906, 45, 48, 2812, 2528},
{2391, 745, 684, 120, 394, 730, 717, 0, 1117, 1627, 1708, 31, 669, 1175, 2951},
}
},
{
"ZSCAN16_HT-SELEX_TCCACC40NTTA_KR_NANTGTTAACAGAGCCTCN_2_4",
19,
{
{26957, 43086, 7390, 33, 4, 3, 2, 47911, 50207, 7, 49888, 18, 50284, 9, 4, 1168, 3, 1, 13238},
{9213, 370, 4647, 1139, 0, 4, 17, 0, 6, 50286, 29, 2, 3, 2, 50281, 50287, 1173, 50228, 4109},
{10456, 4733, 30730, 26, 50282, 0, 0, 2806, 2, 0, 7, 50276, 8, 50287, 4, 0, 3, 77, 8013},
{3664, 2389, 7524, 49240, 7, 50287, 50276, 22, 141, 4, 493, 1, 1, 1, 5, 3, 50279, 4, 24930},
}
},
{
"ZSCAN1_HT-SELEX_TGCTCC40NCCG_KP_NYRCACACNCTGMAAMN_2_2",
17,
{
{18167, 11773, 17333, 5, 56655, 0, 56650, 264, 23337, 588, 2292, 1669, 39723, 46245, 56567, 38909, 20202},
{16254, 18326, 56, 56649, 0, 56660, 25, 55246, 18479, 56404, 637, 4509, 11581, 24548, 190, 10915, 13228},
{13578, 4732, 39311, 15, 21, 0, 38, 120, 14194, 121, 3584, 52300, 6753, 150, 210, 9726, 6326},
{8673, 30914, 0, 34, 0, 0, 4, 2829, 662, 291, 55173, 7052, 10043, 688, 109, 6962, 16916},
}
},
{
"ZSCAN23_HT-SELEX_TACTAC40NGCC_KR_NYCATGTGCTAATTACAMN_2_3",
19,
{
{223, 91, 49, 1118, 7, 34, 0, 0, 33, 0, 1118, 1102, 0, 14, 1085, 1, 919, 683, 614},
{330, 323, 983, 39, 0, 27, 1, 0, 1100, 0, 14, 0, 78, 5, 20, 1114, 88, 246, 158},
{311, 101, 54, 50, 127, 1062, 1, 1119, 0, 0, 0, 16, 0, 3, 28, 0, 178, 176, 174},
{254, 670, 95, 29, 1100, 0, 1118, 1, 0, 1119, 2, 0, 1057, 1119, 0, 11, 27, 117, 173},
}
},
{
"ZSCAN29_HT-SELEX_40NATTAAATTTAT_KAK_MMGYGTAGMCGKCTACACNN_2_3b0",
20,
{
{32, 25, 18, 1, 64, 4, 145, 52, 96, 0, 1, 1, 2, 0, 149, 5, 136, 11, 47, 37},
{108, 109, 9, 101, 4, 0, 0, 8, 54, 150, 0, 1, 146, 16, 4, 138, 1, 140, 32, 24},
{17, 8, 143, 2, 131, 3, 12, 137, 1, 2, 149, 41, 10, 0, 1, 5, 95, 8, 44, 69},
{19, 23, 6, 49, 6, 151, 0, 3, 0, 3, 0, 110, 30, 145, 0, 50, 3, 14, 28, 19},
}
},
{
"ZSCAN31_HT-SELEX_TGGAGA40NCCA_KV_GCATAACKGCCCTGCKKCN_2_4",
19,
{
{1041, 51, 6693, 3, 6722, 7143, 38, 42, 11, 9, 51, 28, 37, 22, 28, 1811, 1651, 640, 1676},
{108, 6741, 1563, 1, 2, 6, 6451, 11, 80, 7141, 7066, 7073, 438, 0, 7114, 173, 1112, 6344, 2963},
{6160, 152, 12, 0, 1, 70, 3, 960, 7077, 9, 14, 122, 26, 7143, 3, 4197, 3084, 457, 1232},
{1529, 1353, 4, 7148, 1660, 0, 3376, 6181, 90, 22, 291, 69, 6989, 10, 120, 2569, 3109, 990, 1278},
}
},
{
"ZSCAN5A_HT-SELEX_TCGCCC40NCAT_KR_NYGTCCCYCCCCAAANMN_2_2",
18,
{
{3916, 4000, 2792, 2334, 1670, 747, 998, 2380, 6699, 2289, 4463, 347, 15384, 16091, 15058, 3536, 4688, 2073},
{5661, 6708, 1345, 1038, 15082, 15901, 15475, 9397, 13734, 15544, 13989, 15897, 502, 15, 348, 1395, 10739, 6934},
{3580, 2703, 14535, 1979, 3772, 119, 421, 1850, 4003, 251, 4541, 17, 2638, 2, 3963, 4818, 697, 2479},
{2953, 8498, 4787, 15143, 190, 12, 1180, 5852, 2720, 482, 3043, 430, 255, 37, 122, 6361, 2897, 4624},
}
},
{
"ZSCAN9_HT-SELEX_TAAATT40NCTG_KR_NRGGATAAGATAAGAANCMN_2_3",
20,
{
{4895, 6979, 1871, 0, 11523, 298, 11521, 11520, 0, 11521, 1, 11517, 11523, 0, 11291, 11451, 859, 1285, 8117, 1645},
{1268, 809, 577, 2, 0, 126, 13, 3, 0, 0, 0, 0, 0, 3, 648, 2, 2405, 10443, 2230, 4570},
{3706, 3761, 8112, 11521, 2, 12, 3, 3, 11523, 2, 0, 8, 2, 11523, 2, 64, 2686, 307, 1496, 2231},
{1654, 505, 2688, 0, 0, 11446, 296, 2, 0, 0, 11523, 0, 2, 12, 0, 116, 5573, 1293, 1523, 3076},
}
},
{
"Zfp652_HT-SELEX_TACGAG20NCG_Z_NNAAAGGGTTAAW_2_4",
13,
{
{1567, 83, 4357, 5158, 4538, 4, 180, 8, 10, 5, 5325, 5260, 1868},
{995, 1130, 270, 47, 67, 7, 0, 0, 6, 0, 0, 11, 1049},
{998, 1721, 504, 68, 635, 4657, 4571, 4667, 4, 3, 0, 0, 231},
{1316, 1397, 458, 60, 137, 85, 6, 0, 4440, 4428, 1, 3, 1966},
}
},
{
"gntR_TEAD4_TACAGA40NCGGA_YJII_TGTTAHGGWATGY_1_3",
13,
{
{180, 47, 125, 95, 1217, 351, 331, 206, 768, 1217, 3, 32, 118},
{192, 95, 85, 55, 86, 542, 30, 100, 84, 6, 52, 100, 508},
{134, 1217, 119, 79, 209, 27, 1217, 1217, 3, 1, 6, 1217, 52},
{1217, 161, 1217, 1217, 77, 323, 105, 121, 449, 36, 1217, 660, 709},
}
},
/* ===== Added: Sahu et al. Nat Genet 2022, Supplementary Table 3 (MOESM4)
   S3B de novo TSS motifs (GP5d TSS-aligned STARR-seq): TSS_Initiator, TSS_TCAGT_Ini, TSS_Ini2, TSS_tatabox
   S3C BANP (Grand et al. Nature 2021); renamed BANP_Sahu2022 ===== */
{
"TSS_Initiator",
8,
{
{249, 595, 77, 1564, 228, 1490, 274, 339},
{344, 767, 1564, 107, 468, 622, 464, 344},
{544, 990, 653, 589, 1122, 1020, 434, 338},
{428, 1564, 1391, 34, 442, 1564, 393, 543},
}
},
{
"TSS_TCAGT_Ini",
8,
{
{184, 437, 61, 1122, 228, 1048, 214, 249},
{229, 474, 1122, 43, 468, 314, 295, 249},
{384, 688, 371, 322, 1122, 687, 284, 254},
{324, 1122, 1026, 37, 442, 1122, 329, 369},
}
},
{
"TSS_Ini2",
8,
{
{3392, 2298, 2908, 10245, 3411, 3589, 2594, 3170},
{3123, 2929, 10816, 1538, 2118, 2813, 2427, 2357},
{4643, 4781, 4841, 11588, 3190, 4980, 3112, 2558},
{3554, 4509, 11588, 649, 2869, 3020, 3455, 3504},
}
},
{
"TSS_tatabox",
8,
{
{10938, 15022, 24027, 3531, 24027, 24027, 24027, 22350},
{20214, 19709, 5788, 4749, 1455, 4570, 12590, 8270},
{23645, 14789, 4583, 5546, 6852, 5535, 18568, 24006},
{10956, 24027, 8974, 24027, 6432, 21324, 14359, 9609},
}
},
{
"BANP_Sahu2022",
10,
{
{97, 187, 147, 0, 31, 0, 2, 560, 8, 560},
{192, 374, 127, 560, 0, 560, 0, 107, 60, 101},
{71, 44, 92, 0, 560, 0, 560, 198, 361, 148},
{560, 10, 560, 0, 0, 47, 5, 119, 199, 80},
}
},
/* ===== Added: JASPAR CORE (pyjaspar database), classical TFs absent from the SELEX collection; name = matrixID_JASPARname ===== */
{
"MA2503.1_Banp",
10,
{
{26, 83, 23, 0, 19, 12, 5, 709, 9, 668},
{99, 707, 72, 826, 5, 800, 5, 32, 37, 43},
{43, 37, 32, 5, 800, 5, 826, 72, 707, 99},
{668, 9, 709, 5, 12, 19, 0, 23, 83, 26},
}
},
{
"MA1116.2_RBPJ",
6,
{
{2, 35, 9, 7, 2369, 2382},
{12, 25, 20, 8, 0, 15},
{2, 2341, 2313, 2309, 4, 1},
{2386, 1, 60, 78, 29, 4},
}
},
{
"MA0137.4_STAT1",
9,
{
{0, 0, 361, 109, 1739, 163, 29, 3620, 3624},
{52, 6, 3262, 2009, 0, 0, 7, 0, 5},
{0, 110, 6, 0, 1637, 3466, 3426, 9, 0},
{3577, 3513, 0, 1511, 253, 0, 167, 0, 0},
}
},
{
"MA0144.3_STAT3",
9,
{
{708, 250, 1006, 840, 3692, 1574, 2532, 21620, 21620},
{0, 346, 19585, 7780, 0, 0, 0, 0, 0},
{0, 5850, 0, 0, 11456, 20046, 18686, 0, 0},
{20912, 15174, 1029, 13000, 6472, 0, 402, 0, 0},
}
},
{
"MA1624.2_Stat5a",
9,
{
{314, 151, 66, 71, 3191, 3351, 19, 4337, 4274},
{372, 89, 4381, 4046, 588, 80, 22, 41, 66},
{207, 144, 26, 28, 137, 980, 4441, 49, 101},
{3621, 4130, 41, 369, 598, 103, 32, 87, 73},
}
},
{
"MA0520.2_Stat6",
10,
{
{0, 13, 122, 70, 664, 328, 1153, 26, 1852, 1849},
{0, 0, 1680, 1204, 21, 534, 3, 0, 0, 0},
{0, 0, 0, 0, 219, 898, 416, 1796, 0, 3},
{1852, 1839, 50, 578, 948, 92, 280, 30, 0, 0},
}
},
{
"MA0517.2_STAT1_STAT2",
13,
{
{430, 3, 0, 3, 3, 0, 255, 107, 4, 10, 4, 15, 28},
{7, 148, 2, 2, 13, 581, 75, 111, 13, 2, 170, 489, 365},
{151, 467, 0, 0, 4, 0, 191, 161, 10, 0, 4, 9, 36},
{32, 2, 618, 615, 600, 39, 99, 241, 593, 608, 442, 107, 191},
}
},
{
"MA0107.1_RELA",
10,
{
{0, 0, 0, 11, 10, 2, 0, 0, 0, 0},
{4, 0, 0, 0, 3, 0, 0, 2, 18, 18},
{11, 17, 18, 7, 4, 0, 0, 0, 0, 0},
{3, 1, 0, 0, 1, 16, 18, 16, 0, 0},
}
},
{
"MA0101.1_REL",
10,
{
{0, 0, 1, 5, 6, 5, 1, 2, 0, 1},
{5, 1, 0, 1, 5, 1, 0, 0, 15, 16},
{8, 15, 15, 9, 3, 1, 0, 0, 0, 0},
{4, 1, 1, 2, 3, 10, 16, 15, 2, 0},
}
},
{
"MA0060.4_NFYA",
8,
{
{23, 31, 4683, 4584, 37, 166, 4088, 611},
{4657, 4713, 29, 94, 132, 4215, 213, 1131},
{34, 28, 17, 124, 11, 319, 489, 2713},
{111, 53, 96, 23, 4645, 125, 35, 370},
}
},
{
"MA0108.3_TBP",
7,
{
{16, 352, 3, 354, 268, 360, 222},
{46, 0, 10, 0, 0, 3, 2},
{18, 2, 2, 5, 0, 20, 44},
{309, 35, 374, 30, 121, 6, 121},
}
},
{
"MA0113.4_NR3C1",
15,
{
{8885, 40, 8932, 18207, 0, 18421, 2470, 7736, 11413, 81, 0, 8, 8832, 33, 234},
{107, 7, 599, 8, 24481, 18, 9569, 3656, 964, 565, 11, 9, 3149, 24380, 14665},
{12768, 27337, 2854, 9, 14, 698, 1583, 5589, 7861, 50, 27160, 50, 648, 5, 188},
{225, 38, 10448, 10, 0, 71, 10711, 5972, 1822, 23751, 5, 24434, 10375, 58, 9821},
}
},
{
"MA1106.2_HIF1A",
6,
{
{976, 0, 1, 2, 84, 88},
{0, 979, 0, 33, 41, 837},
{2, 0, 979, 11, 844, 20},
{2, 1, 0, 934, 11, 35},
}
},
{
"MA0150.3_Nfe2l2",
11,
{
{488, 0, 0, 726, 20, 84, 65, 577, 10, 4, 623},
{28, 0, 0, 0, 533, 20, 549, 3, 11, 699, 26},
{205, 0, 711, 0, 118, 16, 46, 90, 698, 19, 31},
{5, 726, 15, 0, 55, 606, 66, 56, 7, 4, 46},
}
},
{
"MA0147.4_MYC",
8,
{
{438, 44, 4600, 54, 169, 59, 23, 419},
{3746, 4840, 59, 4525, 157, 162, 56, 2801},
{472, 31, 170, 70, 4578, 63, 4817, 1198},
{286, 27, 113, 293, 38, 4658, 46, 524},
}
},
{
"MA1573.2_Thap11",
14,
{
{588, 20, 5, 627, 4, 609, 414, 70, 18, 5, 8, 9, 475, 74},
{38, 603, 39, 17, 639, 13, 46, 209, 20, 631, 642, 622, 16, 68},
{20, 18, 6, 10, 9, 29, 56, 165, 19, 2, 5, 10, 147, 421},
{14, 19, 610, 6, 8, 9, 144, 216, 603, 22, 5, 19, 22, 97},
}
},
{
"MA0106.3_TP53",
18,
{
{7544, 10514, 45, 11931, 1710, 8, 244, 1228, 1145, 3851, 3584, 7104, 0, 12925, 1825, 327, 879, 1472},
{1037, 116, 19689, 204, 374, 2, 12014, 17286, 11875, 1474, 756, 26, 19350, 250, 118, 33, 3338, 9183},
{6563, 2433, 13, 653, 137, 20393, 109, 417, 2151, 9954, 17846, 8821, 4, 157, 89, 20549, 116, 825},
{2268, 735, 837, 739, 18893, 0, 7106, 2642, 3774, 2118, 1546, 190, 1, 1155, 17864, 68, 17859, 9120},
}
},
{
"MA0079.5_SP1",
9,
{
{1.05485, 1.05485, 1.05485, 1.05485, 266.878, 1.05485, 1.05485, 254.219, 161.392},
{1.05485, 1.05485, 1.05485, 1.05485, 731.013, 1.05485, 85.443, 51.6878, 1.05485},
{950.422, 996.835, 996.835, 996.835, 1.05485, 996.835, 912.447, 659.283, 836.498},
{47.4684, 1.05485, 1.05485, 1.05485, 1.05485, 1.05485, 1.05485, 34.8101, 1.05485},
}
},
{
"MA0039.5_KLF4",
8,
{
{2465, 2105, 7021, 1173, 45602, 852, 1617, 1202},
{49209, 47865, 45405, 52875, 161, 52366, 51112, 51045},
{1583, 1214, 1422, 793, 6598, 1470, 1870, 1005},
{2560, 4633, 1969, 976, 3456, 1129, 1218, 2565},
}
},
{
"MA0090.4_TEAD1",
9,
{
{58030, 6096, 68106, 535, 4976, 1348, 702, 57190, 9124},
{1248, 61276, 646, 700, 622, 66953, 67635, 1729, 6215},
{9179, 1923, 946, 646, 1210, 765, 374, 2051, 47856},
{1941, 1103, 700, 68517, 63590, 1332, 1687, 9428, 7203},
}
},
/* ===== Added: this study (RPRE HAP1 52426 STARR-seq TSS reads) and literature consensus sequences =====
   PSE_HAP1_52426_multinomial: de novo PSE (SNAPc) element, TSS -61..-45, multinomial counts (Jolma et al. Cell 2013 method)
   TCT_consensus_YYCTTTYY: TCT promoter Inr, YYC(+1)TTTYY (Parry et al. Genes Dev 2010); IUPAC -> counts 100 / 50+50
   SpliceDonor_consensus_MAGGTRAGT: 5' splice site MAG|GTRAGT (Mount 1982); IUPAC -> counts 100 / 50+50 */
{
"PSE_HAP1_52426_multinomial",
17,
{
{267, 285, 1159, 204, 154, 423, 37, 1110, 1107, 88, 75, 307, 607, 1099, 1131, 398, 603},
{333, 488, 118, 1171, 1192, 293, 276, 241, 126, 482, 508, 118, 70, 95, 245, 151, 131},
{241, 201, 514, 130, 12, 460, 160, 349, 318, 1106, 203, 479, 174, 358, 194, 272, 1110},
{1112, 248, 39, 199, 119, 47, 1160, 352, 359, 475, 1130, 319, 580, 478, 330, 402, 154},
}
},
{
"TCT_consensus_YYCTTTYY",
8,
{
{0, 0, 0, 0, 0, 0, 0, 0},
{50, 50, 100, 0, 0, 0, 50, 50},
{0, 0, 0, 0, 0, 0, 0, 0},
{50, 50, 0, 100, 100, 100, 50, 50},
}
},
{
"SpliceDonor_consensus_MAGGTRAGT",
9,
{
{50, 100, 0, 0, 0, 50, 100, 0, 0},
{50, 0, 0, 0, 0, 0, 0, 0, 0},
{0, 0, 100, 100, 0, 50, 0, 100, 0},
{0, 0, 0, 0, 100, 0, 0, 0, 100},
}
}
};

const int INLINED_MOTIFS_COUNT = 1260;

#define INLINED_MOTIFS_COUNT \
(sizeof(INLINED_MOTIFS)/sizeof(INLINED_MOTIFS[0]))



