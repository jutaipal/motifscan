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

const InlinedMotif INLINED_MOTIFS[1987] =
{
{
"VAX1_monomeric_HT-SELEX_ID-2845",
8,
{
{1032, 130, 7253, 7253, 0, 0, 7253, 1569},
{2071, 2677, 2278, 0, 0, 0, 0, 1960},
{2375, 0, 0, 0, 0, 1565, 0, 2931},
{1776, 4576, 90, 0, 7253, 7253, 0, 793},
}
},
{
"ETV4_monomeric_HT-SELEX_ID-0105",
10,
{
{1835, 336, 187, 0, 0, 1835, 1835, 793, 197, 745},
{239, 1835, 1835, 9, 0, 0, 60, 221, 656, 265},
{624, 338, 13, 1835, 1835, 7, 14, 1835, 282, 483},
{533, 76, 4, 0, 17, 5, 824, 61, 1835, 343},
}
},
{
"JDP2_EVX1_spacing_CAP-SELEX_ID-2682",
17,
{
{0, 0, 4, 0, 1, 0, 3, 0, 2, 1, 1, 1, 1, 1, 1, 0, 0},
{0, 0, 0, 4, 0, 4, 0, 2, 1, 0, 0, 0, 0, 1, 1, 0, 2},
{0, 4, 0, 1, 2, 0, 0, 0, 0, 0, 1, 1, 0, 1, 2, 2, 1},
{4, 0, 0, 1, 4, 0, 0, 1, 0, 2, 0, 1, 1, 0, 0, 0, 1},
}
},
{
"VAX1_TBX4_composite_CAP-SELEX_ID-2518",
14,
{
{271, 1004, 224, 61, 28, 48, 209, 96, 985, 1004, 193, 249, 1004, 243},
{145, 84, 193, 51, 156, 24, 258, 215, 20, 105, 86, 189, 217, 276},
{310, 204, 1004, 1004, 53, 1004, 88, 191, 105, 93, 205, 542, 714, 228},
{278, 189, 187, 50, 1004, 18, 1004, 1004, 55, 65, 1004, 1004, 387, 257},
}
},
{
"MNX1_monomeric_Methyl-HT-SELEX_ID-2780",
8,
{
{874, 801, 379, 4002, 159, 562, 2595, 993},
{639, 204, 2595, 0, 435, 368, 0, 297},
{946, 769, 0, 2595, 0, 21, 0, 724},
{137, 2595, 255, 0, 2595, 2595, 46, 581},
}
},
{
"PITX1_FLI1_spacing_CAP-SELEX_ID-2737",
17,
{
{58, 53, 260, 260, 28, 37, 26, 49, 35, 49, 114, 6, 105, 4, 3, 1, 0},
{76, 24, 10, 6, 8, 260, 260, 81, 85, 90, 36, 158, 4, 2, 260, 260, 7},
{67, 8, 38, 3, 136, 40, 28, 68, 55, 54, 92, 21, 13, 1, 0, 0, 260},
{58, 260, 10, 4, 260, 32, 74, 62, 85, 67, 19, 75, 260, 260, 0, 0, 60},
}
},
{
"TBX21_dimeric_HT-SELEX_ID-0276",
17,
{
{362, 2735, 9452, 67, 9853, 184, 1312, 1384, 2851, 3262, 4483, 9483, 2379, 109, 54, 27, 1357},
{1470, 5472, 149, 9112, 38, 9077, 8039, 2243, 3053, 2535, 1080, 349, 1932, 443, 1373, 11, 2732},
{237, 1554, 2124, 52, 1111, 201, 1698, 614, 1789, 2994, 4004, 1716, 12765, 14960, 183, 15077, 225},
{13899, 354, 700, 16, 27, 94, 1926, 13172, 3915, 2961, 2546, 875, 1691, 253, 13971, 16, 12798},
}
},
{
"SHOX_TBX4_composite_CAP-SELEX_ID-2410",
15,
{
{97, 132, 528, 528, 108, 194, 528, 179, 23, 21, 33, 176, 58, 352, 207},
{94, 154, 69, 43, 74, 99, 10, 92, 40, 71, 15, 130, 96, 21, 89},
{132, 92, 176, 86, 160, 302, 156, 528, 528, 24, 528, 83, 159, 176, 105},
{206, 528, 137, 23, 528, 528, 43, 46, 38, 528, 39, 528, 216, 78, 127},
}
},
{
"TEAD4_DLX2_spacing_CAP-SELEX_ID-1261",
17,
{
{544, 439, 981, 60, 771, 170, 142, 249, 226, 235, 237, 103, 981, 981, 69, 218, 482},
{110, 981, 0, 10, 29, 981, 585, 230, 263, 256, 250, 248, 36, 19, 35, 267, 56},
{437, 215, 196, 20, 367, 369, 95, 227, 229, 250, 260, 17, 215, 15, 147, 400, 499},
{173, 25, 1, 981, 981, 306, 396, 275, 263, 239, 234, 981, 38, 0, 981, 981, 129},
}
},
{
"HOXA1_monomeric_HT-SELEX_ID-0527",
10,
{
{1778, 837, 53, 5755, 5755, 0, 44, 5755, 1897, 1272},
{1117, 1746, 1972, 672, 172, 0, 972, 0, 1359, 2051},
{1853, 1792, 0, 1292, 0, 0, 888, 33, 1762, 1458},
{1006, 1381, 3783, 64, 77, 5755, 5755, 139, 736, 973},
}
},
{
"LMX1B_monomeric_HT-SELEX_ID-0581",
8,
{
{41, 0, 717, 717, 0, 88, 717, 299},
{288, 319, 177, 89, 8, 53, 0, 211},
{174, 34, 4, 0, 0, 0, 51, 75},
{214, 397, 0, 70, 717, 717, 46, 131},
}
},
{
"TEAD4_HES7_spacing_CAP-SELEX_ID-1267",
17,
{
{161, 79, 317, 518, 8, 25, 40, 149, 92, 129, 144, 76, 189, 89, 294, 7, 68},
{72, 122, 65, 3, 60, 43, 281, 110, 122, 125, 116, 131, 73, 518, 18, 518, 1},
{518, 518, 23, 40, 9, 518, 42, 169, 170, 145, 130, 255, 198, 34, 224, 23, 518},
{78, 76, 201, 19, 518, 150, 237, 90, 134, 119, 128, 55, 57, 44, 26, 146, 3},
}
},
{
"FEV_TBX4_composite_CAP-SELEX_ID-1776",
17,
{
{996, 2964, 597, 345, 108, 67, 3386, 2321, 1114, 14, 1464, 3038, 30, 3224, 56, 238, 444},
{1005, 405, 3020, 3278, 73, 63, 27, 109, 327, 102, 1129, 179, 3386, 30, 3379, 3079, 617},
{649, 874, 320, 34, 3391, 3371, 39, 27, 2110, 10, 715, 526, 29, 387, 106, 397, 130},
{742, 268, 217, 88, 48, 28, 27, 1028, 23, 3379, 85, 281, 33, 32, 53, 445, 2923},
}
},
{
"HOXA11_monomeric_Methyl-HT-SELEX_ID-2946",
11,
{
{779, 809, 8, 0, 264, 0, 3206, 3206, 3206, 3206, 743},
{777, 116, 10, 3206, 0, 0, 11, 1, 65, 738, 1075},
{1127, 2398, 0, 0, 3206, 0, 31, 3, 0, 387, 367},
{524, 6, 3206, 34, 0, 3206, 575, 48, 65, 983, 1022},
}
},
{
"TGIF2_dimeric_HT-SELEX_ID-3483",
12,
{
{235, 65, 1707, 36, 1707, 124, 258, 44, 143, 399, 33, 1707},
{218, 104, 84, 1707, 30, 357, 921, 186, 58, 273, 1707, 147},
{140, 1707, 103, 48, 187, 923, 382, 16, 1707, 78, 136, 328},
{1707, 105, 409, 117, 13, 303, 146, 1707, 78, 1707, 103, 332},
}
},
{
"FOXD2_monomeric_HT-SELEX_ID-0410",
7,
{
{605, 261, 1866, 1866, 1866, 0, 1866},
{53, 384, 281, 59, 0, 1361, 0},
{1261, 0, 0, 20, 0, 28, 223},
{30, 1866, 120, 32, 35, 505, 176},
}
},
{
"ETV2_monomeric_HT-SELEX_ID-3298",
11,
{
{1290, 3588, 559, 542, 0, 9, 5053, 5053, 3316, 561, 1301},
{1123, 297, 5053, 5053, 0, 0, 9, 223, 192, 1938, 817},
{1601, 1466, 1140, 133, 5053, 5053, 0, 9, 5053, 430, 1993},
{1040, 578, 77, 6, 0, 111, 0, 1912, 29, 5053, 942},
}
},
{
"JDP2_dimeric_HT-SELEX_ID-3226",
12,
{
{2696, 7120, 0, 1, 13459, 0, 0, 0, 3339, 13459, 376, 2453},
{3686, 1548, 0, 82, 0, 11200, 0, 25, 13459, 17, 6135, 4625},
{4825, 6339, 0, 13459, 14, 0, 13459, 0, 111, 0, 1604, 3835},
{2251, 373, 13459, 3170, 0, 2258, 0, 13459, 0, 0, 7323, 2546},
}
},
{
"HOXB2_ELF1_spacing_CAP-SELEX_ID-1223",
17,
{
{692, 577, 727, 1756, 3484, 0, 343, 3484, 942, 501, 1339, 1425, 824, 810, 1106, 18, 22},
{804, 768, 1541, 1728, 255, 0, 1229, 75, 723, 970, 471, 315, 810, 1235, 2203, 0, 0},
{1218, 1618, 774, 713, 892, 0, 76, 146, 1363, 1336, 934, 821, 902, 1260, 160, 3484, 3484},
{770, 522, 1943, 272, 132, 3484, 3484, 349, 455, 677, 740, 923, 948, 180, 15, 18, 17},
}
},
{
"RXRB_dimeric_HT-SELEX_ID-3528",
15,
{
{2223, 3391, 117, 50, 11, 115, 6751, 6751, 6751, 27, 10, 8, 95, 6751, 1932},
{628, 83, 32, 7, 49, 6751, 4, 24, 13, 7, 2, 39, 6751, 27, 1933},
{3351, 3360, 6751, 6751, 260, 645, 110, 485, 730, 6751, 6751, 221, 407, 970, 1013},
{549, 17, 105, 1298, 6751, 1112, 2, 338, 2, 38, 1088, 6751, 924, 36, 1872},
}
},
{
"BHLHA15_ONECUT1_spacing_CAP-SELEX_ID-2578",
17,
{
{31, 323, 20, 323, 21, 7, 27, 56, 71, 87, 63, 78, 323, 14, 13, 44, 323},
{323, 11, 32, 78, 45, 20, 57, 69, 71, 103, 79, 28, 13, 10, 323, 30, 13},
{18, 118, 59, 25, 9, 323, 147, 47, 85, 56, 67, 84, 24, 11, 19, 323, 15},
{14, 20, 323, 18, 323, 38, 92, 151, 96, 77, 114, 132, 17, 323, 79, 13, 13},
}
},
{
"OTX2_monomeric_HT-SELEX_ID-3003",
8,
{
{2421, 0, 8490, 8490, 0, 107, 274, 1681},
{2827, 0, 0, 0, 0, 8490, 8490, 2852},
{1427, 0, 148, 0, 743, 188, 353, 2356},
{1815, 8490, 71, 0, 8490, 119, 908, 1601},
}
},
{
"MNX1_TBX21_composite_CAP-SELEX_ID-2176",
15,
{
{220, 193, 957, 957, 138, 93, 957, 143, 13, 9, 32, 100, 48, 957, 484},
{255, 129, 139, 66, 186, 32, 11, 116, 39, 62, 14, 356, 107, 25, 120},
{219, 77, 212, 73, 122, 379, 88, 957, 957, 10, 957, 54, 513, 168, 125},
{263, 957, 126, 75, 957, 578, 19, 133, 43, 957, 15, 957, 289, 51, 228},
}
},
{
"HOXD9_TBX4_spacing_CAP-SELEX_ID-2679",
17,
{
{49, 181, 25, 1, 4, 1, 22, 22, 185, 46, 67, 31, 35, 59, 173, 45, 35},
{25, 9, 20, 3, 13, 0, 23, 37, 6, 38, 55, 9, 14, 16, 14, 65, 37},
{77, 45, 184, 190, 8, 190, 6, 125, 41, 52, 81, 46, 25, 40, 32, 63, 104},
{38, 23, 4, 7, 190, 1, 174, 60, 12, 53, 146, 183, 184, 167, 41, 173, 72},
}
},
{
"Atoh1_dimeric_HT-SELEX_ID-0309",
10,
{
{655, 523, 42, 1027, 17, 1027, 22, 2, 34, 128},
{108, 334, 1027, 20, 10, 74, 4, 1, 234, 494},
{372, 149, 8, 34, 136, 0, 5, 1027, 376, 126},
{59, 21, 0, 0, 1027, 0, 1027, 31, 384, 533},
}
},
{
"HOXB13_monomeric_Methyl-HT-SELEX_ID-2968",
11,
{
{2647, 643, 0, 0, 0, 8, 19160, 19160, 19160, 19160, 5044},
{5074, 19160, 0, 19160, 19, 0, 0, 0, 0, 2072, 5925},
{8231, 1047, 0, 7, 19160, 34, 0, 0, 0, 836, 2265},
{3208, 0, 19160, 0, 0, 19160, 454, 0, 0, 3815, 5926},
}
},
{
"RORB_dimeric_Methyl-HT-SELEX_ID-3530",
17,
{
{814, 2807, 1714, 391, 174, 2128, 7, 47, 177, 0, 1497, 18, 121, 2768, 18, 204, 4},
{411, 190, 90, 969, 430, 19, 9, 35, 294, 2978, 9, 636, 0, 346, 3017, 2961, 885},
{676, 215, 100, 1092, 728, 904, 3006, 3009, 547, 9, 1530, 14, 2986, 274, 33, 2, 14},
{1128, 419, 1281, 576, 2643, 14, 133, 46, 2677, 115, 2, 2814, 5, 180, 52, 6, 2137},
}
},
{
"NEUROG2_ONECUT1_spacing_CAP-SELEX_ID-2707",
17,
{
{1151, 5, 0, 738, 1151, 47, 485, 442, 145, 413, 386, 75, 1151, 15, 1151, 64, 71},
{4, 1, 1151, 14, 3, 8, 124, 182, 195, 81, 421, 1151, 21, 54, 119, 22, 94},
{132, 4, 26, 1151, 2, 18, 81, 208, 330, 395, 297, 65, 15, 341, 25, 19, 1151},
{29, 1151, 176, 12, 5, 1151, 461, 320, 482, 262, 48, 73, 72, 1151, 80, 1151, 119},
}
},
{
"HOXB2_ESRRB_spacing_CAP-SELEX_ID-1227",
17,
{
{33, 296, 296, 8, 1, 141, 62, 69, 95, 71, 28, 30, 6, 296, 296, 8, 0},
{13, 45, 10, 42, 49, 21, 105, 78, 66, 65, 81, 35, 249, 0, 2, 3, 1},
{6, 42, 0, 7, 127, 111, 68, 103, 66, 62, 75, 65, 38, 3, 0, 296, 296},
{296, 0, 0, 296, 169, 23, 61, 45, 68, 98, 112, 165, 2, 0, 0, 0, 3},
}
},
{
"GCM2_monomeric_Methyl-HT-SELEX_ID-3401",
9,
{
{18434, 0, 7940, 4143, 3164, 0, 0, 1384, 9055},
{993, 0, 0, 11382, 0, 0, 0, 11926, 3133},
{2874, 0, 21307, 1948, 16148, 21307, 21307, 0, 5812},
{0, 21307, 0, 3835, 5159, 0, 0, 21307, 3307},
}
},
{
"FIGLA_BACH2_composite_CAP-SELEX_ID-1778",
17,
{
{153, 13, 596, 15, 48, 14, 22, 110, 109, 419, 3, 6, 596, 32, 11, 32, 596},
{211, 596, 14, 596, 596, 16, 11, 141, 275, 74, 3, 0, 84, 349, 3, 596, 3},
{136, 14, 13, 317, 578, 29, 596, 170, 131, 178, 3, 596, 2, 248, 84, 0, 8},
{96, 14, 8, 36, 14, 596, 17, 175, 81, 13, 596, 24, 11, 14, 596, 2, 3},
}
},
{
"HOXC10_GABPA_composite_CAP-SELEX_ID-1973",
15,
{
{23, 31, 2, 5, 78, 78, 17, 6, 38, 38, 5, 78, 78, 78, 27},
{29, 78, 8, 3, 6, 3, 5, 16, 39, 11, 11, 16, 7, 24, 16},
{22, 9, 78, 78, 4, 8, 60, 3, 22, 40, 10, 18, 11, 12, 21},
{4, 6, 1, 3, 8, 16, 0, 61, 15, 6, 78, 59, 21, 22, 13},
}
},
{
"HOXC10_monomeric_HT-SELEX_ID-2936",
11,
{
{188, 188, 0, 1000, 1000, 0, 1000, 1000, 1000, 1000, 169},
{239, 152, 589, 879, 42, 0, 2, 0, 37, 349, 438},
{403, 1000, 0, 53, 65, 0, 2, 0, 6, 186, 175},
{170, 92, 412, 68, 17, 1000, 291, 0, 0, 237, 218},
}
},
{
"TBX21_OTP_composite_CAP-SELEX_ID-2433",
13,
{
{57, 263, 69, 11, 16, 8, 96, 34, 263, 263, 33, 45, 113},
{40, 38, 73, 22, 43, 10, 175, 19, 2, 16, 18, 51, 38},
{90, 107, 263, 263, 17, 263, 20, 52, 36, 29, 54, 92, 150},
{77, 107, 64, 30, 263, 10, 263, 263, 4, 5, 263, 263, 54},
}
},
{
"HOXB9_monomeric_HT-SELEX_ID-2908",
10,
{
{622, 0, 0, 644, 0, 1842, 1842, 1842, 1842, 417},
{280, 43, 1842, 6, 0, 12, 0, 42, 295, 458},
{1842, 0, 0, 1842, 1, 3, 0, 0, 201, 261},
{2, 1842, 0, 0, 1842, 462, 0, 17, 486, 706},
}
},
{
"KLF16_monomeric_Methyl-HT-SELEX_ID-3816",
10,
{
{654, 1071, 90, 2442, 0, 551, 0, 34, 85, 553},
{265, 2442, 2442, 318, 2442, 68, 2442, 2442, 2442, 1405},
{1292, 370, 64, 68, 0, 1891, 0, 30, 2, 78},
{231, 580, 98, 271, 0, 80, 0, 45, 518, 406},
}
},
{
"VSX2_monomeric_HT-SELEX_ID-0654",
8,
{
{427, 1080, 13809, 13809, 118, 626, 13809, 2891},
{9554, 2725, 397, 124, 186, 567, 321, 3243},
{445, 363, 343, 123, 92, 447, 2109, 4288},
{4255, 13809, 402, 63, 13809, 13809, 1014, 3387},
}
},
{
"HOXA7_monomeric_HT-SELEX_ID-1398",
8,
{
{1459, 1082, 4447, 8075, 2, 994, 8075, 3164},
{2291, 4990, 3628, 199, 0, 439, 478, 2086},
{3316, 310, 525, 622, 0, 0, 252, 1624},
{1009, 3085, 815, 306, 8075, 8075, 806, 1201},
}
},
{
"MLX_ONECUT1_spacing_CAP-SELEX_ID-2698",
17,
{
{791, 28, 3086, 3, 46, 27, 28, 544, 1089, 646, 541, 583, 827, 3086, 73, 55, 281},
{555, 3086, 23, 3086, 8, 29, 9, 1146, 660, 1497, 1203, 1042, 481, 47, 61, 3086, 58},
{1026, 11, 93, 13, 3086, 80, 3086, 500, 530, 344, 848, 580, 1066, 121, 12, 113, 3086},
{714, 3, 3, 46, 1, 3086, 13, 896, 807, 599, 494, 880, 712, 118, 3086, 957, 24},
}
},
{
"TEAD4_GATA3_spacing_CAP-SELEX_ID-1378",
17,
{
{156, 5, 267, 0, 267, 267, 20, 97, 96, 107, 45, 55, 220, 267, 2, 0, 43},
{19, 43, 0, 4, 2, 24, 112, 34, 42, 46, 0, 16, 37, 14, 17, 0, 112},
{0, 267, 15, 8, 8, 0, 156, 125, 85, 31, 223, 267, 5, 14, 6, 267, 27},
{96, 9, 0, 267, 45, 59, 0, 11, 44, 83, 17, 23, 48, 7, 267, 41, 155},
}
},
{
"BHLHB5_TBX6_spacing_CAP-SELEX_ID-2583",
17,
{
{535, 156, 2009, 2, 2009, 50, 1, 14, 214, 554, 836, 713, 5, 54, 23, 551, 134},
{609, 2009, 6, 11, 40, 296, 5, 446, 480, 301, 304, 862, 84, 534, 1, 659, 531},
{814, 6, 432, 48, 37, 9, 2009, 1038, 214, 656, 538, 2009, 2009, 56, 2009, 425, 579},
{51, 7, 130, 2009, 5, 2009, 111, 510, 1100, 498, 331, 439, 28, 2009, 0, 2009, 764},
}
},
{
"TEF_dimeric_HT-SELEX_ID-0395",
12,
{
{541, 1971, 90, 107, 3601, 17, 1324, 0, 3601, 3601, 0, 1383},
{1053, 372, 18, 0, 0, 3601, 0, 133, 76, 0, 2120, 1141},
{853, 1630, 5, 31, 108, 0, 2277, 43, 11, 19, 269, 554},
{1154, 8, 3601, 3601, 0, 446, 0, 3601, 161, 10, 1481, 522},
}
},
{
"CREB3L1_FLI1_composite_CAP-SELEX_ID-1542",
13,
{
{57, 100, 2, 0, 242, 242, 134, 6, 50, 242, 56, 64, 39},
{85, 242, 1, 2, 3, 43, 22, 42, 53, 33, 242, 35, 56},
{80, 32, 242, 242, 3, 5, 242, 28, 242, 107, 98, 242, 48},
{19, 10, 2, 5, 3, 98, 3, 242, 64, 48, 94, 42, 100},
}
},
{
"RFX1_dimeric_HT-SELEX_ID-3658",
16,
{
{1703, 131, 0, 4180, 6278, 9, 0, 16951, 95, 3448, 6214, 1383, 16951, 16951, 0, 3390},
{7837, 0, 49, 1805, 337, 16951, 16951, 3, 235, 3, 457, 10698, 14, 8, 16951, 3986},
{4045, 16951, 10, 0, 10673, 413, 0, 242, 16, 16951, 16951, 310, 1795, 47, 1, 7840},
{3366, 0, 16951, 16951, 1456, 6246, 3444, 68, 16951, 0, 0, 6253, 4260, 2, 115, 1735},
}
},
{
"ETV2_FOXD2_composite_CAP-SELEX_ID-1729",
17,
{
{249, 523, 52, 153, 3, 13, 523, 160, 15, 3, 21, 63, 292, 2, 85, 33, 346},
{73, 34, 523, 523, 0, 8, 3, 2, 2, 7, 2, 4, 0, 193, 88, 88, 10},
{106, 111, 83, 31, 523, 523, 2, 0, 523, 2, 16, 43, 231, 3, 78, 18, 16},
{95, 124, 10, 2, 0, 11, 4, 362, 2, 523, 523, 523, 52, 329, 271, 523, 176},
}
},
{
"FOXO6_ELF2_composite_CAP-SELEX_ID-1851",
14,
{
{95, 459, 116, 576, 576, 570, 577, 27, 7, 0, 557, 567, 213, 228},
{287, 86, 57, 0, 0, 47, 11, 569, 577, 0, 40, 36, 86, 205},
{133, 53, 506, 60, 0, 17, 0, 21, 37, 577, 24, 0, 44, 36},
{63, 98, 26, 0, 0, 0, 0, 0, 0, 0, 0, 0, 313, 109},
}
},
{
"ETV2_RFX5_spacing_CAP-SELEX_ID-1324",
17,
{
{101, 440, 0, 222, 17, 0, 0, 47, 37, 101, 257, 159, 242, 112, 185, 751, 751},
{240, 41, 443, 0, 34, 751, 751, 4, 124, 188, 153, 248, 84, 69, 751, 52, 120},
{227, 228, 16, 26, 27, 11, 0, 751, 627, 33, 101, 125, 400, 751, 47, 115, 66},
{183, 42, 293, 751, 751, 0, 0, 54, 132, 430, 240, 219, 25, 70, 313, 78, 80},
}
},
{
"PAX2_HOXB2_composite_CAP-SELEX_ID-2283",
16,
{
{240, 145, 487, 147, 1898, 86, 262, 80, 357, 60, 746, 1898, 93, 38, 1898, 833},
{1039, 117, 443, 1898, 41, 1414, 30, 1156, 574, 551, 1152, 10, 185, 102, 35, 354},
{389, 1898, 121, 138, 113, 45, 1898, 742, 419, 4, 256, 226, 145, 52, 497, 656},
{230, 505, 1898, 584, 108, 485, 1, 75, 549, 1347, 49, 0, 1898, 1898, 132, 56},
}
},
{
"KLF13_monomeric_HT-SELEX_ID-3813",
13,
{
{6497, 12717, 6069, 836, 25998, 0, 9583, 0, 17, 19, 11767, 3087, 5558},
{7958, 1533, 25998, 25998, 6947, 25998, 26, 25998, 25998, 25998, 14232, 19636, 9800},
{6301, 13282, 1990, 67, 475, 0, 25998, 0, 10, 23, 127, 1347, 4029},
{5243, 1109, 2109, 350, 118, 41, 845, 15, 0, 3485, 2976, 6363, 6612},
}
},
{
"TBX1_monomeric_HT-SELEX_ID-0267",
8,
{
{11931, 1560, 0, 28, 0, 142, 141, 11931},
{113, 711, 0, 214, 5, 613, 720, 33},
{1007, 11931, 11931, 141, 11931, 109, 11931, 18},
{564, 669, 0, 11931, 0, 11931, 1039, 0},
}
},
{
"HOXB9_monomeric_HT-SELEX_ID-2909",
10,
{
{233, 17, 1131, 1131, 0, 1131, 1131, 1131, 1131, 228},
{59, 671, 701, 21, 0, 0, 0, 26, 237, 357},
{1131, 2, 69, 93, 0, 32, 0, 7, 134, 159},
{70, 460, 88, 29, 1131, 497, 30, 0, 228, 388},
}
},
{
"MSX1_monomeric_Methyl-HT-SELEX_ID-2776",
8,
{
{793, 538, 158, 1515, 130, 740, 2309, 618},
{782, 34, 2309, 0, 174, 322, 34, 631},
{621, 708, 0, 2309, 14, 67, 319, 417},
{112, 2309, 365, 0, 2309, 2309, 33, 642},
}
},
{
"ETV2_HES7_spacing_CAP-SELEX_ID-1181",
17,
{
{887, 1098, 112, 5079, 11, 30, 296, 58, 170, 950, 1005, 2099, 738, 840, 6, 2, 5079},
{648, 1141, 5079, 179, 5079, 0, 2922, 0, 2102, 2130, 918, 391, 2971, 5079, 12, 80, 7},
{2763, 2306, 10, 2178, 45, 5079, 183, 5079, 1584, 1139, 1830, 1805, 1202, 115, 5079, 5079, 16},
{781, 533, 41, 411, 17, 19, 5079, 64, 1223, 860, 1327, 784, 169, 36, 29, 13, 56},
}
},
{
"TBX2_dimeric_HT-SELEX_ID-0280",
17,
{
{453, 7, 7, 1, 262, 114, 1507, 919, 1141, 832, 433, 98, 436, 1445, 0, 1497, 0},
{416, 17, 410, 1, 375, 372, 40, 229, 174, 212, 347, 323, 931, 31, 2146, 7, 2038},
{2403, 2964, 16, 2971, 114, 1455, 253, 463, 307, 276, 528, 69, 732, 268, 0, 144, 50},
{246, 35, 2211, 4, 2043, 572, 44, 357, 450, 978, 884, 2201, 77, 262, 4, 4, 12},
}
},
{
"CLOCK_TBX3_spacing_CAP-SELEX_ID-1141",
17,
{
{381, 43, 28, 62, 153, 272, 629, 435, 346, 343, 242, 65, 1448, 0, 150, 26, 0},
{1051, 121, 351, 33, 189, 447, 117, 134, 439, 428, 359, 1448, 0, 1448, 0, 6, 28},
{1448, 1448, 65, 1448, 77, 1448, 457, 391, 245, 542, 680, 4, 68, 3, 1448, 10, 1448},
{124, 35, 1448, 29, 1448, 656, 245, 487, 418, 135, 167, 0, 28, 82, 4, 1448, 112},
}
},
{
"TEAD4_SOX6_spacing_CAP-SELEX_ID-1283",
17,
{
{261, 527, 895, 16, 895, 895, 95, 282, 144, 350, 405, 284, 178, 52, 895, 895, 0},
{77, 119, 24, 895, 0, 29, 62, 70, 147, 154, 159, 187, 0, 110, 134, 18, 55},
{457, 236, 38, 77, 29, 58, 42, 482, 521, 189, 192, 133, 656, 895, 9, 10, 0},
{101, 13, 16, 67, 22, 14, 895, 60, 83, 202, 139, 290, 65, 16, 462, 39, 895},
}
},
{
"CEBPD_dimeric_HT-SELEX_ID-0359",
10,
{
{3674, 0, 1, 3395, 88, 814, 832, 7063, 7063, 54},
{1257, 0, 1, 5, 7063, 84, 7063, 139, 0, 3001},
{1910, 2, 753, 3668, 34, 7063, 3, 0, 0, 220},
{222, 7063, 7063, 702, 613, 74, 724, 5, 0, 4062},
}
},
{
"GCM2_DLX2_spacing_CAP-SELEX_ID-1213",
17,
{
{548, 99, 279, 277, 88, 5, 1, 160, 206, 321, 221, 225, 163, 795, 795, 72, 92},
{98, 71, 43, 795, 28, 0, 4, 298, 171, 96, 161, 144, 233, 64, 16, 27, 150},
{247, 15, 516, 380, 795, 795, 795, 50, 183, 183, 212, 155, 24, 90, 0, 86, 162},
{40, 795, 0, 187, 135, 1, 0, 286, 235, 195, 201, 270, 795, 57, 11, 795, 795},
}
},
{
"MNX1_GABPA_composite_CAP-SELEX_ID-2174",
15,
{
{281, 147, 61, 5, 10, 505, 421, 141, 4, 505, 505, 40, 58, 505, 118},
{51, 505, 505, 3, 12, 21, 22, 38, 156, 206, 102, 67, 138, 30, 112},
{102, 116, 14, 505, 505, 7, 10, 364, 6, 252, 95, 45, 46, 72, 159},
{71, 35, 22, 4, 29, 40, 85, 9, 349, 86, 43, 505, 505, 83, 117},
}
},
{
"PHOX2A_dimeric_HT-SELEX_ID-0621",
11,
{
{2164, 11434, 11434, 1362, 639, 1262, 11434, 11434, 0, 1135, 11434},
{1240, 225, 0, 4424, 5304, 4580, 717, 199, 10, 778, 229},
{497, 1539, 34, 629, 2300, 806, 1896, 309, 2, 81, 816},
{11434, 1001, 5, 11434, 6130, 6855, 437, 132, 11434, 11434, 1657},
}
},
{
"GLI2_FLI1_composite_CAP-SELEX_ID-1881",
17,
{
{11, 10, 33, 7, 5, 37, 5, 6, 9, 30, 5, 27, 3, 12, 3, 3, 2},
{13, 21, 20, 36, 37, 13, 37, 37, 35, 15, 7, 3, 33, 3, 3, 37, 37},
{9, 35, 14, 3, 3, 2, 3, 4, 11, 22, 5, 4, 1, 4, 4, 1, 0},
{4, 7, 4, 1, 5, 13, 3, 5, 12, 16, 21, 3, 16, 37, 37, 0, 1},
}
},
{
"TFE3_dimeric_HT-SELEX_ID-0349",
10,
{
{6146, 2392, 0, 14460, 0, 2835, 2182, 0, 8697, 1528},
{3182, 3848, 14460, 1250, 14460, 630, 1267, 43, 3186, 7477},
{3859, 2691, 8, 923, 160, 14460, 551, 14460, 1501, 1461},
{1273, 5529, 0, 1700, 1504, 0, 14460, 130, 1076, 3994},
}
},
{
"NRL_dimeric_HT-SELEX_ID-0394",
11,
{
{2251, 2541, 1996, 1398, 780, 50, 944, 449, 390, 5786, 272},
{772, 608, 891, 1378, 1720, 23, 5786, 272, 99, 321, 3305},
{1228, 875, 595, 1236, 316, 5786, 0, 83, 5786, 148, 915},
{1535, 1763, 2304, 1775, 5786, 0, 165, 5786, 1327, 406, 1294},
}
},
{
"ELF2_monomeric_HT-SELEX_ID-3323",
12,
{
{9934, 20352, 6114, 544, 592, 0, 21, 20352, 20352, 3123, 946, 8041},
{2913, 1981, 20352, 20352, 20352, 0, 2, 5, 6, 383, 2943, 2743},
{3382, 428, 980, 1806, 5, 20352, 20352, 6, 0, 20352, 177, 7278},
{4123, 3941, 2372, 17, 7, 0, 8, 0, 89, 0, 20352, 2291},
}
},
{
"IRF8_dimeric_HT-SELEX_ID-0153",
14,
{
{3515, 1243, 337, 9288, 9288, 9288, 556, 155, 147, 9288, 9288, 9288, 354, 945},
{2220, 9288, 27, 54, 4, 5, 9288, 9288, 4, 58, 2, 6, 9288, 3786},
{1114, 411, 9288, 32, 11, 1, 1442, 7, 9288, 12, 32, 11, 1756, 95},
{2438, 2536, 19, 20, 269, 32, 436, 3639, 0, 2, 599, 109, 153, 5501},
}
},
{
"HOXC10_TGIF2LX_composite_CAP-SELEX_ID-1984",
16,
{
{212, 122, 238, 484, 13, 872, 872, 872, 324, 217, 28, 29, 73, 13, 872, 225},
{195, 319, 634, 43, 28, 108, 25, 25, 186, 500, 142, 15, 23, 872, 37, 257},
{404, 42, 41, 388, 11, 47, 16, 17, 161, 134, 10, 872, 18, 20, 77, 177},
{61, 554, 70, 18, 872, 379, 56, 40, 202, 21, 730, 21, 872, 19, 41, 214},
}
},
{
"CEBPD_dimeric_HT-SELEX_ID-3245",
12,
{
{1572, 4218, 59, 0, 524, 100, 2024, 826, 8781, 8781, 753, 2096},
{2380, 1241, 0, 0, 10, 8781, 0, 4772, 2737, 11, 4344, 2529},
{2517, 4563, 43, 257, 8781, 0, 8781, 0, 0, 0, 1622, 2570},
{2312, 495, 8781, 8781, 1022, 1621, 155, 4009, 0, 0, 4437, 1586},
}
},
{
"HOXB13_SOX11_composite_CAP-SELEX_ID-1954",
12,
{
{337, 1156, 1156, 0, 1156, 1156, 34, 1156, 1156, 1156, 1156, 252},
{231, 716, 328, 1156, 92, 33, 121, 172, 434, 714, 1033, 358},
{355, 616, 318, 21, 25, 44, 0, 614, 529, 333, 658, 230},
{233, 315, 194, 89, 47, 15, 1156, 395, 360, 386, 624, 316},
}
},
{
"POU3F2_monomeric_HT-SELEX_ID-3619",
13,
{
{3078, 1404, 10750, 41, 39, 240, 5513, 10750, 10750, 24, 606, 10750, 1604},
{806, 1038, 10, 103, 5, 10750, 0, 29, 0, 32, 1388, 1837, 1712},
{2612, 452, 58, 25, 10750, 1075, 0, 137, 12, 85, 5577, 2100, 6439},
{4255, 10750, 0, 10750, 0, 2472, 5237, 84, 0, 10750, 5174, 2128, 995},
}
},
{
"SNAI2_monomeric_HT-SELEX_ID-3875",
10,
{
{16544, 26028, 0, 39655, 778, 0, 0, 165, 1582, 39655},
{4262, 183, 39655, 23, 0, 5, 0, 15, 39655, 4643},
{13877, 13627, 0, 0, 39655, 39655, 15, 39655, 4672, 15953},
{4971, 2187, 0, 12, 40, 0, 39655, 36, 12238, 4839},
}
},
{
"TEAD4_CEBPD_spacing_CAP-SELEX_ID-1040",
17,
{
{572, 387, 1022, 1570, 60, 46, 205, 274, 798, 0, 0, 598, 18, 73, 85, 1570, 1570},
{150, 521, 181, 60, 305, 240, 684, 217, 283, 1, 15, 0, 1570, 4, 903, 118, 0},
{998, 1570, 95, 66, 102, 1570, 178, 739, 470, 11, 120, 973, 36, 1570, 2, 5, 0},
{107, 424, 549, 64, 1570, 547, 887, 339, 19, 1570, 1570, 119, 111, 4, 667, 19, 12},
}
},
{
"RARB_dimeric_Methyl-HT-SELEX_ID-3539",
14,
{
{1304, 2195, 76, 32, 156, 13, 1433, 13, 74, 3034, 634, 96, 66, 347},
{348, 304, 103, 48, 212, 3034, 1, 687, 53, 205, 3034, 3034, 700, 866},
{1039, 839, 3034, 3034, 393, 64, 1601, 4, 3034, 138, 23, 34, 258, 328},
{343, 104, 171, 799, 3034, 64, 15, 3034, 9, 166, 12, 49, 2334, 1493},
}
},
{
"JDP2_TBX4_composite_CAP-SELEX_ID-2087",
15,
{
{345, 1039, 182, 95, 9, 2, 1039, 43, 7, 6, 17, 275, 77, 646, 182},
{148, 192, 213, 28, 17, 0, 10, 1039, 3, 139, 2, 79, 623, 202, 337},
{335, 415, 1039, 1039, 9, 1039, 28, 373, 1039, 11, 1039, 310, 276, 392, 248},
{210, 409, 83, 5, 1039, 5, 85, 58, 4, 1039, 3, 1039, 415, 180, 272},
}
},
{
"DLX2_TBX4_composite_CAP-SELEX_ID-1583",
16,
{
{388, 1379, 334, 12, 3, 14, 259, 29, 1379, 107, 1379, 1379, 165, 148, 688, 247},
{155, 70, 333, 63, 121, 3, 439, 360, 38, 99, 47, 20, 80, 208, 81, 580},
{460, 252, 1379, 1379, 15, 1379, 126, 727, 194, 62, 65, 28, 130, 183, 691, 360},
{376, 197, 166, 26, 1379, 3, 1379, 263, 113, 1379, 146, 76, 1379, 1379, 96, 191},
}
},
{
"FEV_HOXA2_composite_CAP-SELEX_ID-1774",
16,
{
{1496, 3671, 700, 595, 41, 105, 4929, 4769, 1191, 97, 4418, 4821, 516, 848, 4738, 1604},
{1181, 332, 4585, 4847, 13, 46, 85, 115, 410, 884, 1630, 835, 654, 742, 372, 654},
{968, 1038, 633, 22, 5041, 5031, 49, 175, 4530, 115, 1145, 516, 684, 476, 766, 1745},
{1396, 965, 243, 16, 20, 132, 420, 843, 207, 4687, 719, 536, 4965, 4730, 1010, 1038},
}
},
{
"ETV2_FOXI1_composite_CAP-SELEX_ID-0881",
15,
{
{265, 450, 446, 1322, 1747, 1747, 38, 1359, 14, 33, 1747, 1747, 469, 247, 488},
{586, 232, 453, 426, 323, 55, 1747, 388, 30, 0, 35, 84, 20, 742, 204},
{470, 1298, 527, 175, 391, 183, 84, 14, 1747, 1747, 0, 18, 1278, 163, 710},
{426, 114, 1747, 150, 259, 37, 33, 0, 19, 105, 14, 755, 3, 1005, 344},
}
},
{
"ERF_FOXI1_composite_CAP-SELEX_ID-0865",
13,
{
{1214, 368, 204, 17, 28, 2278, 1581, 91, 77, 365, 300, 1305, 133},
{334, 1592, 2278, 34, 0, 57, 46, 36, 170, 170, 156, 477, 939},
{1064, 686, 45, 2278, 2278, 31, 42, 2278, 28, 783, 909, 322, 562},
{415, 236, 39, 30, 28, 0, 2278, 26, 2278, 2278, 1369, 973, 643},
}
},
{
"ATOH1_EVX2_spacing_CAP-SELEX_ID-2560",
17,
{
{89, 28, 398, 398, 3, 18, 398, 77, 60, 106, 187, 148, 34, 398, 26, 243, 61},
{147, 132, 276, 10, 5, 69, 9, 70, 141, 93, 45, 98, 398, 15, 28, 154, 38},
{126, 11, 85, 18, 7, 44, 25, 163, 129, 109, 120, 101, 17, 35, 167, 41, 14},
{37, 398, 28, 13, 398, 398, 18, 87, 67, 90, 46, 50, 11, 46, 231, 14, 398},
}
},
{
"BARHL1_FOXD2_composite_CAP-SELEX_ID-1465",
17,
{
{53, 62, 208, 147, 3, 8, 237, 42, 21, 64, 173, 96, 112, 37, 237, 237, 237},
{89, 237, 36, 74, 6, 51, 31, 80, 103, 18, 5, 45, 19, 95, 57, 32, 7},
{53, 21, 237, 26, 3, 3, 24, 96, 22, 2, 52, 44, 125, 7, 3, 8, 23},
{43, 83, 34, 237, 237, 237, 53, 19, 91, 153, 7, 53, 13, 142, 37, 18, 6},
}
},
{
"HOXA10_PAX5_composite_CAP-SELEX_ID-1924",
17,
{
{621, 476, 325, 844, 236, 2170, 200, 472, 212, 609, 232, 479, 2256, 323, 690, 2252, 2202},
{598, 1547, 179, 808, 1388, 498, 2196, 86, 1457, 524, 1067, 1781, 107, 479, 328, 102, 749},
{462, 746, 2171, 221, 107, 285, 31, 2257, 823, 600, 42, 626, 662, 370, 224, 847, 537},
{665, 614, 749, 2011, 911, 255, 788, 10, 116, 613, 1227, 225, 34, 2247, 2126, 253, 64},
}
},
{
"TBX21_monomeric_HT-SELEX_ID-0278",
10,
{
{2322, 4395, 612, 2, 6, 1, 185, 80, 4395, 4395},
{263, 30, 239, 17, 180, 0, 331, 126, 0, 441},
{937, 359, 4395, 4395, 16, 4395, 34, 4395, 38, 317},
{872, 146, 398, 33, 4395, 2, 4395, 364, 0, 1287},
}
},
{
"ELF1_monomeric_HT-SELEX_ID-3316",
12,
{
{1168, 3003, 760, 980, 104, 0, 0, 3003, 3003, 522, 250, 880},
{387, 220, 2064, 1470, 3003, 7, 4, 0, 15, 73, 686, 390},
{811, 733, 1281, 3003, 5, 3003, 3003, 0, 13, 3003, 178, 1300},
{638, 869, 3003, 22, 7, 1, 3, 10, 90, 12, 3003, 433},
}
},
{
"ESRRA_monomeric_HT-SELEX_ID-3563",
11,
{
{808, 1222, 304, 5362, 5362, 0, 0, 242, 5, 5362, 1387},
{1189, 1725, 5362, 0, 46, 6, 24, 60, 5362, 0, 1640},
{2252, 1872, 2086, 53, 23, 5362, 5362, 560, 316, 946, 668},
{1113, 3636, 131, 0, 20, 67, 0, 5362, 252, 0, 1668},
}
},
{
"ELK1_monomeric_HT-SELEX_ID-0088",
10,
{
{6600, 892, 357, 0, 0, 6600, 6600, 1280, 514, 2118},
{878, 6600, 6600, 8, 0, 13, 105, 592, 1609, 1014},
{1952, 788, 17, 6600, 6600, 0, 5, 6600, 442, 2023},
{1632, 274, 0, 0, 20, 37, 869, 110, 6600, 1445},
}
},
{
"TBX5_monomeric_HT-SELEX_ID-0284",
8,
{
{1804, 235, 0, 45, 27, 162, 126, 1804},
{89, 190, 0, 131, 0, 225, 616, 76},
{409, 1804, 1804, 166, 1804, 201, 1804, 343},
{207, 133, 28, 1804, 0, 1804, 915, 283},
}
},
{
"GSC2_monomeric_HT-SELEX_ID-0506",
10,
{
{461, 356, 116, 2016, 2016, 0, 255, 182, 205, 509},
{686, 839, 0, 87, 11, 41, 2016, 2016, 668, 814},
{442, 190, 0, 56, 0, 145, 179, 422, 698, 168},
{427, 630, 2016, 201, 132, 2016, 204, 439, 444, 525},
}
},
{
"SIX2_monomeric_HT-SELEX_ID-3085",
10,
{
{1047, 579, 1031, 134, 3972, 445, 223, 2319, 715, 695},
{1661, 3972, 636, 477, 170, 396, 3972, 440, 1814, 1230},
{824, 1709, 3972, 409, 707, 277, 266, 1654, 795, 1160},
{440, 890, 120, 3972, 55, 3972, 483, 212, 2159, 887},
}
},
{
"THRB_dimeric_HT-SELEX_ID-0729",
17,
{
{2864, 56, 323, 11124, 34, 11, 13, 311, 11474, 27, 6477, 11157, 11, 6, 3521, 396, 12245},
{2112, 758, 232, 136, 14883, 14905, 3718, 4050, 241, 1699, 2720, 24, 5, 5, 546, 13653, 8},
{6564, 36, 18361, 227, 69, 62, 78, 5335, 1713, 312, 4749, 2276, 17427, 17594, 444, 1342, 474},
{3974, 14698, 84, 2729, 12, 9, 13332, 6260, 17, 14244, 383, 7, 5, 24, 12956, 381, 27},
}
},
{
"JUNB_dimeric_HT-SELEX_ID-3214",
12,
{
{50, 305, 1, 0, 305, 0, 0, 1, 17, 305, 0, 40},
{46, 7, 1, 0, 1, 305, 1, 3, 305, 2, 114, 187},
{162, 15, 4, 305, 1, 0, 305, 1, 3, 1, 10, 43},
{47, 6, 305, 13, 0, 2, 0, 305, 1, 1, 191, 35},
}
},
{
"PAX1_TBX6_composite_CAP-SELEX_ID-2271",
17,
{
{684, 2365, 227, 0, 10, 66, 337, 35, 1279, 1134, 1339, 11, 12, 391, 65, 924, 2202},
{333, 70, 68, 13, 635, 1, 333, 761, 234, 52, 207, 1034, 2442, 24, 74, 141, 102},
{751, 279, 2402, 2467, 10, 2466, 227, 100, 1104, 1068, 231, 2169, 13, 2312, 131, 2308, 380},
{701, 252, 41, 39, 2290, 12, 2308, 1674, 53, 215, 692, 42, 323, 13, 2432, 181, 618},
}
},
{
"TEAD4_HES7_spacing_CAP-SELEX_ID-1268",
17,
{
{293, 216, 603, 20, 494, 33, 36, 245, 202, 40, 393, 1, 63, 40, 12, 104, 98},
{32, 603, 12, 11, 17, 603, 603, 86, 172, 603, 69, 603, 9, 193, 18, 337, 241},
{309, 61, 54, 0, 80, 63, 16, 163, 209, 0, 210, 1, 603, 10, 603, 135, 165},
{18, 11, 10, 603, 603, 14, 96, 109, 20, 1, 91, 62, 4, 410, 46, 265, 99},
}
},
{
"NR2F6_dimeric_HT-SELEX_ID-3510",
15,
{
{2807, 4443, 207, 203, 66, 7, 4222, 1609, 128, 616, 7617, 212, 686, 173, 1044},
{940, 259, 91, 0, 256, 7617, 196, 2212, 1121, 588, 631, 7617, 7617, 3180, 2683},
{2947, 3174, 7617, 7617, 953, 758, 3396, 2274, 387, 7617, 263, 57, 85, 285, 1118},
{923, 98, 733, 500, 7617, 520, 71, 1521, 7617, 11, 30, 81, 192, 4437, 2773},
}
},
{
"ATF6B_FLI1_composite_CAP-SELEX_ID-1453",
16,
{
{2421, 5010, 2400, 2932, 55, 41, 8881, 5970, 4203, 157, 683, 8739, 408, 867, 1184, 2583},
{2204, 1250, 6664, 7780, 46, 28, 83, 515, 241, 694, 580, 606, 8682, 460, 1714, 2475},
{2302, 2846, 2638, 349, 8906, 8916, 80, 78, 4658, 161, 8528, 797, 615, 8798, 610, 2856},
{2011, 1983, 808, 87, 55, 76, 129, 2755, 76, 8847, 1226, 460, 1027, 398, 8214, 1024},
}
},
{
"FOXB1_TBX21_composite_CAP-SELEX_ID-1815",
17,
{
{1000, 2563, 639, 141, 82, 200, 419, 80, 1510, 251, 221, 142, 2523, 499, 1632, 299, 1413},
{369, 198, 659, 253, 296, 115, 235, 68, 1, 160, 31, 85, 34, 2556, 305, 1074, 119},
{732, 602, 2406, 2677, 77, 2713, 158, 89, 1241, 54, 954, 936, 980, 129, 215, 217, 287},
{653, 438, 656, 313, 2687, 194, 2620, 2737, 18, 2663, 2535, 2458, 167, 906, 995, 1572, 1233},
}
},
{
"OLIG2_dimeric_HT-SELEX_ID-0340",
10,
{
{1609, 680, 74, 1609, 0, 1609, 21, 10, 4, 146},
{90, 929, 1609, 2, 0, 22, 159, 3, 396, 689},
{283, 142, 4, 53, 0, 18, 0, 1609, 866, 57},
{108, 16, 0, 22, 1609, 4, 1609, 117, 744, 1609},
}
},
{
"MAFA_dimeric_HT-SELEX_ID-3273",
15,
{
{2273, 673, 304, 970, 973, 668, 7498, 602, 1281, 1204, 8128, 473, 26, 6132, 2465},
{1563, 1857, 206, 7939, 986, 475, 1615, 3985, 240, 7985, 453, 104, 8371, 223, 2126},
{2152, 316, 8343, 185, 451, 8028, 317, 4024, 1781, 422, 889, 7957, 221, 1956, 1532},
{2475, 6277, 119, 540, 8138, 1291, 1231, 657, 7524, 715, 1123, 973, 258, 802, 2340},
}
},
{
"DLX5_ELF1_composite_CAP-SELEX_ID-1596",
13,
{
{13, 34, 10, 0, 90, 90, 22, 1, 90, 90, 7, 11, 90},
{40, 56, 2, 0, 5, 9, 6, 28, 23, 17, 13, 14, 0},
{31, 0, 90, 90, 8, 5, 68, 5, 10, 15, 13, 10, 18},
{7, 0, 0, 0, 5, 5, 3, 62, 19, 25, 90, 90, 7},
}
},
{
"TFAP2C_dimeric_HT-SELEX_ID-0299",
11,
{
{2750, 159, 0, 3, 148, 1124, 5725, 1038, 0, 127, 3008},
{2292, 836, 7757, 7757, 1751, 2896, 837, 85, 108, 7064, 509},
{566, 6921, 148, 33, 1117, 2871, 1139, 7757, 7757, 694, 1870},
{2150, 71, 0, 595, 4740, 867, 56, 17, 0, 97, 2370},
}
},
{
"FIGLA_FOXD3_composite_CAP-SELEX_ID-1788",
16,
{
{55, 21, 211, 45, 5, 3, 60, 75, 122, 49, 211, 211, 211, 7, 211, 55},
{58, 211, 1, 211, 211, 2, 2, 33, 35, 91, 67, 55, 20, 172, 34, 48},
{56, 1, 9, 191, 68, 0, 211, 36, 89, 3, 7, 7, 35, 7, 48, 48},
{42, 10, 9, 27, 21, 211, 6, 66, 15, 119, 48, 25, 25, 38, 46, 61},
}
},
{
"MNT_dimeric_HT-SELEX_ID-0330",
10,
{
{279, 187, 27, 681, 0, 15, 0, 0, 150, 159},
{128, 228, 681, 0, 681, 0, 0, 0, 281, 229},
{145, 203, 0, 0, 7, 681, 15, 681, 131, 75},
{129, 63, 5, 21, 16, 0, 681, 25, 120, 219},
}
},
{
"HOXA2_ONECUT1_spacing_CAP-SELEX_ID-2662",
15,
{
{2561, 182, 205, 608, 2561, 151, 616, 911, 701, 611, 2561, 2561, 288, 500, 2561},
{41, 69, 2561, 61, 67, 114, 489, 340, 514, 1476, 1779, 273, 249, 1149, 254},
{98, 33, 87, 2561, 77, 40, 125, 595, 669, 388, 892, 200, 236, 949, 859},
{151, 2561, 1348, 128, 137, 2561, 1331, 715, 677, 2561, 487, 226, 2561, 2561, 505},
}
},
{
"HOXD10_TBX4_composite_CAP-SELEX_ID-2022",
15,
{
{188, 641, 174, 110, 65, 39, 52, 192, 470, 87, 641, 641, 641, 411, 138},
{100, 88, 198, 63, 118, 6, 148, 449, 11, 69, 41, 19, 150, 147, 207},
{209, 256, 641, 641, 106, 641, 25, 166, 171, 108, 66, 19, 60, 75, 140},
{144, 128, 144, 29, 641, 1, 641, 82, 5, 641, 273, 104, 169, 231, 156},
}
},
{
"ELF4_NKX6-1_composite_CAP-SELEX_ID-1668",
16,
{
{94, 115, 350, 379, 201, 168, 371, 93, 105, 2, 18, 402, 389, 129, 48, 139},
{76, 196, 171, 116, 81, 85, 97, 380, 384, 24, 21, 22, 39, 42, 101, 68},
{120, 127, 171, 114, 113, 158, 116, 142, 30, 405, 405, 13, 15, 272, 42, 139},
{117, 359, 153, 92, 374, 361, 160, 50, 14, 24, 34, 69, 107, 33, 293, 61},
}
},
{
"CDX1_TGIF2LX_composite_CAP-SELEX_ID-1512",
12,
{
{94, 89, 56, 66, 41, 348, 27, 348, 348, 348, 348, 86},
{127, 121, 17, 72, 348, 7, 47, 76, 66, 103, 322, 111},
{87, 73, 348, 7, 5, 82, 44, 44, 69, 58, 252, 82},
{40, 348, 0, 348, 3, 20, 348, 131, 155, 123, 396, 69},
}
},
{
"LMX1A_TGIF2LX_composite_CAP-SELEX_ID-2111",
12,
{
{384, 714, 336, 232, 450, 61, 1791, 1791, 605, 709, 1791, 764},
{414, 1076, 513, 105, 210, 1791, 42, 419, 289, 630, 228, 288},
{626, 608, 105, 1791, 124, 27, 36, 292, 303, 351, 400, 382},
{366, 447, 1791, 199, 1791, 583, 76, 433, 1791, 1791, 467, 357},
}
},
{
"Meis3_dimeric_HT-SELEX_ID-0170",
12,
{
{614, 50, 14038, 74, 14405, 1309, 356, 50, 254, 1288, 53, 13506},
{390, 1187, 79, 15352, 29, 94, 4998, 168, 123, 568, 15029, 345},
{81, 16547, 426, 469, 159, 15042, 6583, 92, 16158, 182, 1451, 853},
{14126, 29, 902, 269, 27, 2491, 208, 14623, 466, 13589, 231, 649},
}
},
{
"ZIC1_monomeric_HT-SELEX_ID-0040",
14,
{
{1113, 22722, 836, 1264, 2606, 0, 185, 22, 2156, 23, 1215, 73, 3121, 35},
{3934, 2660, 28949, 29217, 25527, 29399, 29532, 18412, 45, 27426, 1757, 24, 7693, 520},
{25702, 7408, 58, 204, 327, 4, 10, 0, 31995, 439, 5531, 34649, 1690, 34431},
{8960, 23, 125, 281, 927, 7, 14, 10313, 14, 6735, 27084, 1, 16190, 2725},
}
},
{
"GATA3_monomeric_HT-SELEX_ID-3822",
12,
{
{657, 9, 1347, 6, 1347, 1347, 143, 433, 1347, 47, 35, 433},
{376, 8, 1, 0, 7, 2, 1347, 76, 23, 44, 1347, 41},
{2, 1347, 3, 6, 2, 42, 534, 1347, 28, 43, 33, 182},
{313, 10, 8, 1347, 82, 0, 139, 0, 33, 1347, 37, 914},
}
},
{
"PAX8_monomeric_HT-SELEX_ID-3599",
17,
{
{1290, 674, 41, 888, 40, 7788, 17, 156, 9, 3902, 137, 15, 7788, 1487, 392, 3092, 2273},
{2872, 5749, 18, 1164, 7788, 17, 7788, 10, 7788, 979, 3301, 3253, 43, 2791, 2906, 54, 3758},
{1493, 2039, 7788, 20, 31, 148, 4, 7788, 2490, 489, 2, 4534, 3680, 2034, 266, 7788, 1701},
{2132, 786, 461, 7788, 1642, 95, 1283, 0, 2, 3886, 7788, 35, 16, 1475, 4882, 552, 56},
}
},
{
"HOXB13_monomeric_HT-SELEX_ID-0529",
10,
{
{277, 116, 2781, 2781, 0, 2781, 2781, 2781, 2781, 988},
{2781, 2781, 1000, 22, 7, 22, 0, 77, 550, 1014},
{518, 14, 12, 38, 0, 26, 0, 1, 168, 192},
{161, 691, 521, 104, 2781, 304, 17, 18, 345, 587},
}
},
{
"RUNX2_monomeric_HT-SELEX_ID-0247",
9,
{
{3872, 6621, 6621, 0, 0, 1914, 0, 6621, 4202},
{1092, 556, 325, 6621, 6621, 36, 6621, 476, 677},
{326, 1215, 0, 0, 0, 4707, 0, 458, 1134},
{2748, 582, 0, 0, 0, 120, 0, 191, 607},
}
},
{
"NKX2-3_monomeric_HT-SELEX_ID-0601",
10,
{
{3572, 2025, 38, 9278, 8, 0, 0, 4241, 9278, 3170},
{2182, 9278, 9278, 98, 9278, 0, 939, 1451, 917, 2754},
{1989, 4499, 0, 16, 0, 18, 0, 5037, 1831, 2788},
{1535, 140, 132, 250, 0, 9278, 9278, 343, 2437, 566},
}
},
{
"HMX1_monomeric_HT-SELEX_ID-2828",
9,
{
{686, 0, 4000, 1804, 0, 0, 4000, 4000, 567},
{1357, 4000, 0, 2196, 0, 511, 0, 1628, 2108},
{1433, 0, 944, 0, 38, 0, 1402, 1803, 881},
{525, 0, 0, 91, 4000, 4000, 683, 1073, 445},
}
},
{
"MEIS1_monomeric_HT-SELEX_ID-0162",
7,
{
{23727, 8690, 0, 77159, 0, 77159, 17224},
{18797, 5575, 1249, 2903, 77159, 0, 14864},
{9714, 3174, 77159, 672, 0, 9263, 29965},
{24921, 77159, 0, 0, 1155, 3861, 15106},
}
},
{
"Dlx2_monomeric_HT-SELEX_ID-0486",
8,
{
{3170, 543, 13749, 13749, 0, 260, 13749, 3710},
{3565, 7409, 684, 289, 0, 393, 46, 3277},
{4739, 135, 488, 15, 0, 565, 55, 3065},
{2275, 6340, 524, 179, 13749, 13749, 579, 3697},
}
},
{
"OTX1_TBX4_composite_CAP-SELEX_ID-2244",
16,
{
{301, 974, 104, 1, 6, 6, 61, 6, 974, 32, 974, 974, 43, 74, 164, 103},
{123, 27, 75, 14, 83, 0, 125, 248, 16, 6, 5, 0, 4, 974, 974, 274},
{366, 128, 974, 974, 6, 974, 44, 447, 44, 5, 22, 4, 191, 119, 158, 274},
{184, 42, 47, 4, 974, 0, 974, 273, 66, 974, 35, 0, 974, 133, 258, 324},
}
},
{
"GCM1_ERG_composite_CAP-SELEX_ID-1873",
15,
{
{79, 287, 20, 93, 42, 19, 15, 14, 13, 0, 1, 364, 282, 182, 17},
{74, 49, 28, 49, 364, 24, 8, 23, 364, 0, 0, 5, 5, 29, 85},
{127, 77, 41, 364, 60, 364, 364, 364, 5, 364, 364, 1, 1, 364, 65},
{83, 21, 364, 8, 74, 12, 8, 5, 5, 0, 0, 1, 82, 10, 197},
}
},
{
"OLIG2_EVX2_spacing_CAP-SELEX_ID-2721",
17,
{
{500, 124, 3591, 3591, 0, 64, 3591, 645, 871, 2189, 1321, 992, 3591, 34, 3591, 227, 32},
{1261, 380, 627, 34, 31, 257, 64, 1090, 918, 347, 1368, 3591, 28, 74, 268, 466, 27},
{1139, 32, 290, 11, 54, 1056, 966, 1328, 726, 750, 593, 30, 594, 197, 128, 27, 3591},
{690, 3591, 59, 16, 3591, 3591, 99, 528, 1076, 304, 309, 33, 231, 3591, 35, 3591, 862},
}
},
{
"CREB3L1_dimeric_HT-SELEX_ID-0364",
12,
{
{368, 231, 566, 174, 2700, 1, 2, 5, 297, 228, 340, 2367},
{786, 131, 3233, 3292, 0, 3361, 4, 14, 202, 84, 3358, 531},
{516, 3953, 42, 158, 13, 1, 4275, 6, 3788, 3786, 143, 785},
{3474, 295, 107, 255, 8, 7, 1, 4119, 312, 755, 343, 428},
}
},
{
"HSF1_trimeric_Methyl-HT-SELEX_ID-3432",
15,
{
{10570, 46, 23419, 23419, 3063, 7635, 4220, 2678, 99, 204, 13768, 75, 23419, 23419, 5447},
{1269, 194, 701, 541, 10034, 2988, 790, 165, 23419, 9690, 423, 322, 2850, 2251, 7152},
{10050, 23419, 190, 467, 3080, 10747, 628, 2725, 175, 540, 9651, 23419, 289, 2305, 5319},
{1531, 138, 1239, 2885, 7242, 2050, 23419, 23419, 10, 13730, 308, 208, 2880, 6614, 5502},
}
},
{
"HOXC10_TBX21_composite_CAP-SELEX_ID-1981",
16,
{
{398, 462, 219, 1498, 2062, 187, 123, 1967, 205, 17, 14, 18, 210, 139, 1967, 1108},
{295, 148, 66, 109, 64, 883, 34, 12, 298, 76, 120, 10, 772, 536, 84, 259},
{734, 618, 148, 273, 131, 167, 1476, 484, 1860, 2057, 31, 2072, 155, 1752, 468, 308},
{646, 1888, 2040, 1721, 59, 1156, 579, 68, 447, 44, 2055, 12, 1804, 892, 101, 399},
}
},
{
"ELK3_ISX_spacing_CAP-SELEX_ID-2622",
17,
{
{26, 26, 4, 10, 189, 189, 95, 19, 60, 52, 24, 18, 189, 189, 2, 19, 189},
{98, 189, 0, 3, 6, 7, 62, 46, 28, 51, 73, 108, 63, 43, 3, 28, 11},
{47, 7, 189, 189, 3, 6, 189, 20, 74, 57, 53, 16, 35, 17, 1, 17, 43},
{18, 6, 0, 5, 11, 59, 21, 104, 27, 29, 39, 81, 42, 18, 189, 189, 37},
}
},
{
"MYOD1_dimeric_HT-SELEX_ID-3166",
12,
{
{583, 3999, 3999, 0, 3999, 454, 502, 25, 0, 1080, 66, 1174},
{1239, 677, 783, 3999, 0, 631, 2409, 108, 0, 867, 2031, 870},
{1296, 605, 801, 0, 42, 2439, 688, 12, 3999, 911, 222, 1464},
{881, 152, 121, 0, 21, 475, 399, 3999, 0, 3999, 1968, 491},
}
},
{
"TFAP2B_dimeric_HT-SELEX_ID-0295",
12,
{
{716, 672, 23, 1, 11, 209, 1297, 1274, 83, 37, 92, 1842},
{763, 1006, 3179, 3179, 2054, 1199, 815, 213, 17, 417, 3179, 189},
{180, 3179, 261, 0, 152, 679, 888, 1693, 3179, 3179, 484, 670},
{1520, 102, 23, 34, 963, 1092, 179, 0, 0, 12, 239, 479},
}
},
{
"PRRX1_ONECUT1_spacing_CAP-SELEX_ID-2743",
17,
{
{169, 151, 639, 639, 133, 210, 290, 216, 249, 325, 639, 38, 11, 179, 639, 39, 216},
{115, 182, 91, 44, 126, 484, 121, 156, 112, 31, 18, 26, 639, 14, 19, 46, 181},
{158, 99, 290, 57, 143, 323, 349, 153, 109, 133, 49, 19, 9, 639, 13, 18, 38},
{197, 639, 229, 117, 639, 639, 118, 114, 169, 150, 54, 639, 123, 26, 33, 639, 204},
}
},
{
"HOXB13_ONECUT1_composite_CAP-SELEX_ID-1953",
16,
{
{75, 56, 106, 229, 32, 382, 382, 382, 130, 382, 32, 13, 25, 382, 23, 20},
{118, 145, 145, 43, 100, 90, 32, 187, 76, 30, 17, 279, 6, 13, 89, 219},
{114, 68, 52, 153, 43, 74, 24, 92, 28, 13, 10, 9, 382, 10, 7, 38},
{74, 113, 80, 43, 382, 223, 150, 299, 253, 11, 382, 103, 32, 9, 294, 163},
}
},
{
"MESP1_dimeric_HT-SELEX_ID-0327",
10,
{
{115, 135, 0, 287, 0, 8, 0, 0, 1, 64},
{73, 55, 287, 37, 287, 287, 36, 31, 105, 53},
{14, 91, 0, 0, 31, 15, 0, 287, 73, 93},
{84, 6, 0, 0, 14, 22, 287, 16, 108, 77},
}
},
{
"FIGLA_FLI1_composite_CAP-SELEX_ID-1786",
14,
{
{97, 210, 5, 7, 479, 479, 224, 13, 479, 57, 137, 35, 56, 77},
{178, 479, 7, 8, 20, 58, 73, 479, 70, 252, 332, 77, 30, 115},
{150, 115, 479, 479, 19, 31, 255, 17, 130, 479, 479, 58, 479, 153},
{53, 46, 12, 23, 19, 218, 24, 112, 47, 87, 101, 479, 117, 134},
}
},
{
"ETV5_EVX1_composite_CAP-SELEX_ID-1088",
11,
{
{1789, 756, 917, 0, 0, 2424, 3250, 3250, 35, 422, 1692},
{434, 1642, 3250, 118, 49, 29, 14, 145, 566, 521, 419},
{1461, 1608, 389, 3250, 3250, 0, 178, 938, 349, 2012, 1558},
{733, 362, 82, 10, 21, 827, 301, 0, 3250, 1238, 530},
}
},
{
"LBX2_dimeric_HT-SELEX_ID-0570",
13,
{
{9, 11, 8, 69, 100, 28, 1, 4, 8, 9, 0, 0, 8},
{26, 16, 20, 4, 8, 40, 18, 20, 1, 0, 2, 3, 0},
{11, 25, 17, 128, 11, 21, 12, 10, 4, 3, 3, 4, 1},
{3, 125, 10, 15, 5, 30, 4, 58, 1, 1, 11, 15, 0},
}
},
{
"DLX4_TEAD4_composite_CAP-SELEX_ID-1595",
13,
{
{121, 681, 696, 100, 53, 696, 700, 197, 741, 47, 372, 117, 124},
{455, 130, 207, 115, 95, 154, 131, 710, 43, 56, 70, 715, 696},
{69, 112, 96, 46, 55, 260, 388, 114, 140, 47, 179, 143, 72},
{605, 199, 137, 743, 737, 210, 158, 42, 61, 739, 692, 103, 272},
}
},
{
"ELF2_TBX6_spacing_CAP-SELEX_ID-2618",
17,
{
{42, 38, 56, 195, 25, 195, 35, 59, 32, 47, 71, 115, 46, 38, 78, 3, 9},
{56, 67, 53, 59, 195, 33, 195, 195, 35, 59, 38, 19, 64, 97, 195, 6, 13},
{49, 27, 59, 61, 27, 38, 32, 95, 25, 42, 45, 27, 30, 59, 16, 195, 195},
{48, 128, 27, 68, 23, 18, 40, 60, 103, 47, 42, 34, 55, 2, 6, 10, 13},
}
},
{
"DLX1_TGIF2LX_composite_CAP-SELEX_ID-1579",
11,
{
{296, 177, 200, 537, 11, 1281, 1281, 213, 221, 1281, 295},
{539, 612, 74, 164, 1281, 65, 270, 235, 446, 195, 276},
{337, 149, 1281, 155, 0, 41, 278, 278, 245, 358, 357},
{109, 1281, 23, 1281, 193, 43, 352, 1281, 1281, 266, 354},
}
},
{
"PAX7_monomeric_Methyl-HT-SELEX_ID-3583",
16,
{
{1743, 1248, 0, 500, 0, 11647, 0, 0, 0, 1511, 4521, 9815, 128, 130, 11647, 3577},
{3618, 6619, 2, 0, 11647, 0, 11647, 6, 8278, 3101, 1322, 109, 73, 253, 69, 1867},
{1643, 5027, 11647, 0, 25, 312, 6, 11647, 3369, 400, 601, 1832, 100, 80, 131, 3534},
{4643, 1782, 273, 11647, 1367, 0, 215, 4, 0, 6635, 5203, 145, 11647, 11647, 675, 2669},
}
},
{
"POU1F1_monomeric_Methyl-HT-SELEX_ID-3648",
14,
{
{4259, 434, 13856, 13856, 0, 586, 13856, 125, 13856, 0, 217, 11, 7012, 3256},
{2163, 140, 17, 3, 316, 918, 0, 1348, 20, 0, 0, 13856, 53, 3791},
{3000, 0, 0, 2, 19, 13856, 115, 7706, 2, 39, 13856, 80, 13856, 1675},
{4433, 13856, 0, 0, 13856, 4089, 115, 6150, 9, 13856, 2057, 17, 197, 5135},
}
},
{
"POU3F4_monomeric_Methyl-HT-SELEX_ID-3626",
12,
{
{634, 140, 1785, 0, 1, 8, 0, 0, 1785, 40, 1785, 731},
{59, 182, 0, 0, 11, 1785, 4, 1785, 0, 4, 112, 382},
{402, 106, 0, 0, 1785, 0, 1785, 1, 0, 17, 124, 41},
{690, 1785, 7, 1785, 0, 0, 0, 8, 0, 1785, 344, 630},
}
},
{
"EGR4_monomeric_HT-SELEX_ID-3784",
13,
{
{2178, 4798, 76, 622, 0, 0, 13, 10356, 16, 344, 14, 10356, 3082},
{4683, 5558, 10356, 39, 10356, 10356, 10356, 2016, 10356, 65, 10356, 1166, 4044},
{923, 180, 16, 10356, 0, 12, 7, 26, 2, 10356, 28, 1991, 1007},
{2571, 353, 104, 326, 4, 7, 446, 18, 4, 122, 179, 719, 2223},
}
},
{
"POU4F3_monomeric_HT-SELEX_ID-3644",
13,
{
{488, 0, 170, 831, 831, 0, 397, 831, 0, 0, 117, 831, 147},
{126, 0, 158, 377, 47, 4, 22, 9, 40, 0, 831, 0, 135},
{175, 0, 199, 36, 1, 0, 82, 0, 0, 831, 22, 56, 80},
{43, 831, 304, 100, 156, 831, 434, 0, 831, 152, 120, 1, 470},
}
},
{
"HOXC13_monomeric_HT-SELEX_ID-2964",
11,
{
{361, 169, 0, 1430, 1430, 0, 1430, 1430, 1430, 1430, 97},
{450, 1430, 1430, 554, 0, 0, 12, 0, 0, 517, 831},
{439, 698, 0, 5, 0, 0, 0, 0, 0, 79, 195},
{181, 155, 215, 150, 0, 1430, 0, 0, 0, 204, 307},
}
},
{
"NKX3-2_monomeric_HT-SELEX_ID-2816",
10,
{
{2904, 1692, 0, 7275, 149, 0, 0, 7275, 7275, 1241},
{1876, 7275, 7275, 52, 7275, 4, 266, 573, 2629, 3479},
{1553, 2490, 0, 0, 0, 9, 0, 358, 2943, 1391},
{943, 489, 394, 291, 30, 7275, 7275, 477, 2472, 1165},
}
},
{
"HOXC11_monomeric_Methyl-HT-SELEX_ID-2943",
11,
{
{565, 926, 135, 119, 519, 0, 2738, 2738, 2738, 2738, 577},
{727, 287, 255, 2738, 1, 84, 84, 0, 211, 1256, 839},
{978, 1812, 21, 5, 2738, 0, 80, 32, 66, 956, 589},
{467, 24, 2738, 151, 10, 2738, 1127, 167, 158, 1490, 733},
}
},
{
"CUX1_monomeric_HT-SELEX_ID-3351",
10,
{
{4091, 5259, 19987, 478, 16, 1584, 19987, 251, 4398, 7652},
{4160, 6490, 65, 1607, 12541, 0, 30, 507, 10382, 3716},
{5934, 5703, 699, 373, 162, 19987, 1259, 0, 1764, 5697},
{5803, 13497, 98, 19987, 7446, 145, 57, 19987, 9605, 2922},
}
},
{
"ETV5_monomeric_HT-SELEX_ID-0106",
10,
{
{4327, 1001, 407, 0, 0, 4327, 2526, 1346, 364, 1227},
{845, 4327, 4327, 0, 0, 23, 185, 680, 1556, 851},
{2062, 1506, 60, 4327, 4327, 20, 92, 4327, 545, 1312},
{1486, 856, 11, 16, 44, 82, 1800, 193, 2770, 936},
}
},
{
"EN2_monomeric_HT-SELEX_ID-0495",
10,
{
{189, 95, 0, 663, 663, 0, 0, 663, 231, 130},
{173, 243, 334, 10, 0, 3, 90, 0, 154, 259},
{97, 137, 0, 60, 0, 0, 19, 11, 142, 139},
{204, 189, 329, 18, 0, 663, 663, 62, 136, 136},
}
},
{
"GCM1_monomeric_HT-SELEX_ID-3400",
9,
{
{874, 38, 350, 258, 8, 112, 53, 351, 433},
{107, 64, 22, 1606, 0, 156, 15, 602, 240},
{732, 290, 1606, 487, 1606, 1606, 1606, 503, 754},
{0, 1606, 0, 258, 287, 151, 58, 1606, 178},
}
},
{
"TBX3_monomeric_HT-SELEX_ID-1411",
8,
{
{6053, 933, 0, 0, 0, 1084, 313, 3264},
{563, 1810, 0, 730, 0, 887, 1968, 518},
{2032, 6053, 6053, 0, 6053, 757, 2016, 2788},
{1148, 722, 0, 6053, 0, 6053, 1755, 658},
}
},
{
"NFATC1_dimeric_HT-SELEX_ID-3672",
14,
{
{403, 180, 3, 1, 0, 16, 3076, 3, 0, 0, 3076, 3076, 3076, 1305},
{389, 26, 0, 3, 3076, 3076, 0, 209, 12, 0, 10, 0, 485, 871},
{863, 533, 0, 1, 10, 4, 251, 0, 3076, 3076, 0, 0, 46, 393},
{1421, 3076, 3076, 3076, 0, 4, 0, 3076, 5, 0, 0, 3, 139, 507},
}
},
{
"ERG_dimeric_HT-SELEX_ID-3288",
16,
{
{523, 1681, 229, 175, 2, 1, 1681, 825, 1681, 0, 6, 1, 2, 58, 384, 333},
{350, 170, 1681, 1681, 4, 2, 0, 124, 0, 1, 1681, 1681, 11, 195, 504, 488},
{460, 514, 221, 13, 1681, 1681, 1, 0, 118, 1, 0, 4, 1681, 1681, 146, 339},
{348, 358, 57, 0, 1, 3, 0, 1681, 805, 1681, 0, 2, 203, 203, 1681, 521},
}
},
{
"ETV2_PAX5_composite_CAP-SELEX_ID-0893",
17,
{
{3284, 253, 414, 5, 48, 4279, 3431, 305, 81, 4122, 311, 141, 174, 1717, 45, 145, 2988},
{552, 4048, 3919, 0, 0, 0, 29, 3158, 1763, 1218, 3876, 167, 4082, 602, 1064, 2009, 157},
{931, 429, 56, 4290, 4282, 0, 40, 227, 28, 220, 106, 4232, 1038, 99, 234, 1744, 946},
{715, 113, 4, 0, 24, 192, 786, 596, 3511, 90, 492, 107, 327, 1868, 2943, 388, 195},
}
},
{
"NFATC1_dimeric_HT-SELEX_ID-0186",
17,
{
{2812, 5214, 91, 9, 52, 4611, 4610, 4664, 2426, 2106, 2092, 3345, 1591, 393, 42, 0, 0},
{1026, 241, 1487, 0, 2, 3, 0, 281, 1713, 369, 850, 1048, 908, 364, 8, 3, 3137},
{1078, 2519, 96, 6407, 7612, 21, 10, 1, 1258, 108, 903, 411, 719, 1135, 135, 0, 10},
{761, 251, 4914, 12, 0, 1, 6, 224, 472, 2871, 2529, 1480, 2910, 4206, 4619, 4623, 2692},
}
},
{
"BARHL2_TCF4_spacing_CAP-SELEX_ID-2573",
17,
{
{170, 102, 834, 834, 834, 36, 142, 231, 170, 225, 289, 7, 834, 6, 7, 7, 6},
{348, 36, 11, 12, 39, 834, 30, 157, 98, 238, 201, 834, 0, 834, 834, 2, 1},
{114, 20, 34, 7, 136, 33, 834, 240, 123, 80, 316, 1, 4, 174, 109, 5, 834},
{201, 834, 25, 7, 317, 324, 78, 205, 443, 291, 28, 2, 3, 67, 3, 834, 6},
}
},
{
"E2F3_ONECUT2_composite_CAP-SELEX_ID-1155",
17,
{
{670, 556, 238, 59, 25, 18, 4, 136, 709, 742, 563, 245, 1903, 232, 31, 26, 1903},
{248, 149, 822, 17, 1903, 59, 1903, 937, 496, 164, 132, 141, 0, 17, 1903, 0, 15},
{315, 591, 1081, 1903, 37, 1903, 122, 966, 160, 267, 126, 96, 0, 0, 121, 1903, 11},
{670, 608, 275, 0, 33, 0, 10, 177, 539, 730, 1082, 1421, 109, 1903, 595, 2, 0},
}
},
{
"ELF4_TEAD3_composite_CAP-SELEX_ID-1672",
15,
{
{1074, 892, 103, 3746, 3746, 12, 22, 277, 20, 3, 3746, 3746, 1190, 949, 1162},
{648, 89, 220, 227, 21, 232, 120, 3746, 0, 10, 177, 267, 584, 1225, 470},
{328, 3746, 3746, 48, 18, 39, 3746, 67, 3746, 3746, 16, 124, 3746, 1393, 1375},
{1696, 199, 128, 754, 55, 3746, 28, 45, 10, 3, 380, 659, 412, 3746, 740},
}
},
{
"NFATC3_dimeric_Methyl-HT-SELEX_ID-3679",
17,
{
{3403, 129, 2, 11, 6105, 6105, 6105, 2371, 2320, 1404, 1397, 1704, 2230, 917, 564, 19, 16},
{355, 3622, 7, 30, 25, 15, 656, 1842, 857, 1524, 1660, 1492, 725, 1020, 111, 12, 28},
{1732, 34, 6105, 6105, 32, 8, 104, 1011, 694, 1495, 1598, 1498, 870, 1827, 659, 21, 24},
{615, 2483, 14, 24, 38, 5, 545, 881, 2234, 1682, 1450, 1411, 2280, 2341, 6105, 6105, 6105},
}
},
{
"SREBF2_dimeric_HT-SELEX_ID-0342",
10,
{
{2898, 385, 7, 3957, 3, 21, 44, 3, 3957, 20},
{284, 130, 3957, 2, 3957, 341, 240, 13, 8, 2114},
{1059, 16, 16, 75, 82, 3957, 0, 3957, 39, 104},
{13, 3957, 1, 12, 11, 0, 3957, 8, 122, 1843},
}
},
{
"TFAP4_ETV1_composite_CAP-SELEX_ID-1070",
16,
{
{1408, 310, 498, 34, 41, 2925, 2925, 706, 20, 2925, 80, 722, 127, 17, 541, 521},
{281, 1541, 2925, 22, 51, 59, 82, 359, 2925, 63, 572, 1443, 316, 23, 371, 637},
{1517, 1384, 183, 2925, 2925, 124, 145, 1821, 16, 323, 2925, 1482, 188, 2925, 1315, 960},
{436, 176, 101, 32, 64, 71, 1346, 39, 117, 99, 491, 107, 2925, 88, 698, 808},
}
},
{
"ETV2_DLX3_composite_CAP-SELEX_ID-1173",
17,
{
{411, 2071, 2071, 92, 488, 765, 455, 953, 1226, 513, 300, 7, 0, 2071, 2071, 763, 182},
{346, 122, 28, 215, 608, 333, 615, 233, 125, 809, 2071, 5, 7, 15, 54, 59, 785},
{144, 309, 38, 636, 1505, 1307, 786, 306, 213, 382, 32, 2071, 2071, 22, 0, 1309, 224},
{2071, 121, 40, 2071, 2071, 322, 216, 579, 507, 367, 0, 8, 27, 25, 750, 21, 1286},
}
},
{
"TFAP2C_dimeric_HT-SELEX_ID-0300",
13,
{
{532, 0, 0, 0, 17, 89, 365, 1013, 380, 0, 0, 0, 1282},
{350, 659, 2496, 2408, 2073, 1001, 913, 362, 110, 0, 0, 2128, 174},
{215, 2379, 0, 0, 95, 404, 924, 984, 2359, 3082, 3137, 519, 343},
{1466, 0, 0, 0, 330, 1217, 425, 73, 20, 0, 0, 0, 435},
}
},
{
"MAFA_dimeric_HT-SELEX_ID-3274",
16,
{
{688, 227, 86, 301, 303, 311, 2442, 65, 16, 89, 583, 2445, 97, 0, 1947, 729},
{462, 495, 105, 2331, 307, 311, 145, 1756, 214, 158, 2265, 86, 51, 2486, 95, 652},
{616, 100, 2466, 115, 149, 2173, 200, 113, 2399, 94, 206, 140, 2370, 89, 457, 486},
{734, 1872, 50, 185, 2397, 786, 134, 692, 100, 2461, 227, 202, 309, 46, 182, 632},
}
},
{
"PAX1_OTP_composite_CAP-SELEX_ID-2267",
17,
{
{80, 76, 515, 529, 16, 36, 516, 20, 107, 24, 519, 19, 19, 3, 192, 43, 9},
{187, 288, 161, 28, 104, 118, 253, 8, 40, 374, 95, 529, 5, 387, 68, 144, 289},
{149, 63, 133, 76, 44, 31, 164, 552, 15, 23, 29, 4, 553, 169, 43, 1, 262},
{140, 237, 70, 69, 547, 556, 58, 17, 532, 167, 28, 112, 0, 4, 324, 380, 54},
}
},
{
"ETV2_TBX21_composite_CAP-SELEX_ID-0896",
13,
{
{691, 2473, 6273, 173, 6273, 694, 2491, 6, 0, 6273, 6273, 2106, 756},
{1434, 3801, 372, 6273, 34, 6273, 3783, 6, 3, 0, 683, 536, 2211},
{632, 1546, 3067, 255, 3049, 784, 56, 6273, 6273, 25, 417, 4168, 1205},
{6273, 329, 797, 586, 87, 77, 0, 0, 30, 82, 4137, 173, 2101},
}
},
{
"DRGX_dimeric_HT-SELEX_ID-0483",
13,
{
{1976, 1363, 7658, 7658, 310, 297, 1654, 7658, 7658, 2, 824, 7658, 2359},
{2347, 625, 80, 11, 1587, 4049, 1828, 1097, 231, 11, 687, 101, 1817},
{1377, 95, 485, 16, 134, 703, 1142, 569, 102, 5, 65, 337, 1768},
{1959, 7658, 504, 8, 6072, 3610, 3034, 444, 136, 7658, 7658, 785, 1713},
}
},
{
"NHLH1_TEAD4_spacing_CAP-SELEX_ID-2719",
17,
{
{721, 1723, 493, 30, 4524, 75, 604, 102, 31, 1051, 229, 1173, 609, 377, 978, 2243, 717},
{1945, 2600, 1509, 4581, 170, 1220, 4098, 109, 22, 1868, 757, 1841, 2912, 2522, 2288, 81, 4335},
{989, 390, 1366, 10, 79, 3771, 846, 26, 4577, 925, 2249, 765, 246, 508, 356, 2308, 217},
{930, 209, 1217, 15, 178, 949, 49, 4573, 24, 741, 1350, 806, 818, 1177, 964, 52, 21},
}
},
{
"TFCP2_tetrameric_HT-SELEX_ID-3337",
17,
{
{3814, 2927, 0, 503, 1651, 37, 1094, 1292, 739, 1529, 3695, 2803, 0, 403, 1548, 17, 1294},
{542, 54, 4152, 3853, 141, 424, 709, 1172, 1450, 589, 459, 84, 4115, 3886, 163, 396, 512},
{1023, 571, 341, 160, 3913, 4067, 82, 391, 586, 1176, 1278, 789, 371, 92, 3796, 4096, 86},
{1124, 1172, 0, 1580, 380, 0, 2976, 3755, 1391, 872, 1244, 1246, 27, 1758, 448, 0, 2779},
}
},
{
"PAX7_TEAD4_composite_CAP-SELEX_ID-2320",
16,
{
{89, 136, 88, 16, 345, 345, 0, 7, 37, 68, 345, 345, 58, 27, 147, 82},
{84, 67, 15, 26, 51, 8, 24, 24, 110, 32, 3, 7, 22, 118, 39, 81},
{85, 51, 345, 345, 9, 0, 2, 345, 41, 35, 46, 12, 28, 61, 198, 124},
{87, 209, 20, 16, 207, 9, 345, 122, 345, 345, 9, 12, 345, 227, 79, 58},
}
},
{
"HEY1_dimeric_HT-SELEX_ID-0321",
10,
{
{437, 1373, 1, 3338, 0, 0, 0, 32, 333, 475},
{761, 656, 3338, 30, 3338, 18, 474, 19, 1762, 2172},
{1788, 1199, 3, 123, 0, 3338, 10, 3338, 380, 373},
{352, 110, 15, 21, 0, 0, 3338, 22, 863, 318},
}
},
{
"TEAD4_CLOCK_spacing_CAP-SELEX_ID-2751",
17,
{
{131, 49, 365, 5, 90, 14, 18, 24, 87, 102, 85, 75, 45, 174, 102, 365, 10},
{108, 365, 8, 365, 14, 108, 12, 148, 140, 99, 98, 138, 191, 10, 365, 10, 12},
{108, 12, 70, 4, 365, 6, 365, 90, 71, 64, 85, 80, 41, 172, 15, 34, 7},
{18, 7, 10, 66, 4, 365, 48, 104, 68, 101, 97, 72, 88, 9, 9, 4, 365},
}
},
{
"FLI1_FOXI1_composite_CAP-SELEX_ID-0915",
14,
{
{466, 735, 140, 400, 192, 1383, 50, 4, 64, 2118, 1417, 681, 172, 393},
{235, 70, 384, 133, 23, 735, 2118, 25, 27, 141, 43, 138, 375, 383},
{262, 2118, 187, 646, 764, 161, 34, 2118, 2118, 151, 60, 1436, 246, 816},
{2118, 128, 2118, 2118, 1354, 63, 19, 38, 173, 322, 700, 258, 1325, 525},
}
},
{
"CEBPE_FOSB_composite_CAP-SELEX_ID-1519",
12,
{
{5230, 16398, 90, 36, 12602, 751, 19192, 2137, 12335, 29550, 1987, 6105},
{6121, 4928, 82, 94, 95, 29550, 1292, 1498, 29550, 156, 10109, 9172},
{8223, 13153, 49, 855, 29550, 292, 29550, 313, 635, 434, 4173, 6700},
{9977, 2025, 29550, 29550, 6736, 2272, 972, 29550, 954, 241, 19441, 7574},
}
},
{
"TEAD4_ETV1_composite_CAP-SELEX_ID-1050",
12,
{
{164, 30, 36, 17, 0, 224, 224, 224, 0, 122, 74, 63},
{40, 183, 224, 0, 1, 0, 44, 8, 11, 7, 224, 161},
{60, 41, 3, 224, 224, 7, 2, 73, 1, 102, 76, 27},
{39, 19, 0, 34, 22, 11, 18, 26, 224, 43, 55, 41},
}
},
{
"TFAP2C_ONECUT2_spacing_CAP-SELEX_ID-1297",
17,
{
{121, 782, 16, 0, 91, 782, 63, 58, 134, 150, 171, 171, 92, 267, 149, 165, 34},
{179, 56, 34, 498, 0, 14, 221, 490, 155, 212, 212, 256, 250, 182, 191, 220, 494},
{163, 0, 0, 18, 782, 13, 10, 35, 334, 197, 120, 184, 206, 237, 96, 110, 782},
{319, 82, 782, 284, 10, 32, 782, 199, 158, 223, 278, 171, 234, 97, 345, 288, 101},
}
},
{
"MAF_FOXD3_composite_CAP-SELEX_ID-2139",
15,
{
{115, 49, 43, 48, 54, 203, 272, 117, 13, 272, 272, 272, 1, 272, 100},
{33, 106, 34, 272, 24, 18, 78, 57, 81, 84, 43, 18, 246, 20, 44},
{53, 9, 272, 17, 2, 272, 17, 155, 6, 17, 9, 137, 4, 58, 43},
{70, 165, 9, 37, 272, 30, 91, 21, 191, 56, 29, 49, 26, 43, 84},
}
},
{
"HOXA6_TBX4_composite_CAP-SELEX_ID-1945",
14,
{
{82, 257, 81, 9, 4, 1, 75, 15, 257, 257, 62, 66, 136, 33},
{33, 26, 92, 16, 44, 2, 56, 48, 9, 32, 41, 53, 9, 66},
{73, 54, 257, 257, 2, 257, 23, 59, 32, 39, 77, 203, 121, 101},
{69, 50, 46, 9, 257, 4, 257, 257, 35, 46, 257, 257, 20, 56},
}
},
{
"IRF8_FOXD3_composite_CAP-SELEX_ID-2076",
17,
{
{35, 10, 8, 144, 144, 144, 22, 36, 63, 38, 66, 70, 43, 86, 19, 29, 32},
{30, 92, 7, 25, 4, 3, 89, 43, 14, 41, 22, 18, 29, 18, 11, 10, 11},
{46, 9, 144, 6, 0, 9, 56, 18, 41, 30, 19, 27, 14, 144, 12, 39, 34},
{34, 52, 5, 23, 22, 16, 7, 47, 26, 35, 37, 28, 144, 15, 144, 144, 144},
}
},
{
"Rarg_dimeric_HT-SELEX_ID-0722",
16,
{
{12548, 7220, 3, 0, 20, 3, 8844, 9169, 8864, 9211, 1, 0, 6, 0, 9147, 11044},
{1655, 147, 0, 3, 35, 12653, 2, 49, 13, 4, 1, 2, 40, 11730, 4, 4836},
{11289, 3074, 12765, 11969, 64, 38, 15, 114, 618, 394, 13267, 9298, 51, 67, 82, 2470},
{1309, 5, 0, 1826, 10030, 79, 0, 257, 353, 0, 3, 2628, 9774, 105, 1, 5566},
}
},
{
"PAX9_monomeric_HT-SELEX_ID-0204",
17,
{
{154, 0, 67, 0, 3241, 0, 0, 0, 1840, 1, 3, 3083, 622, 6, 142, 1249, 2184},
{2410, 0, 13, 3775, 71, 3860, 0, 3695, 83, 68, 1412, 0, 1423, 207, 8, 2390, 1334},
{1176, 3811, 6, 0, 2, 0, 3945, 727, 13, 0, 3552, 468, 962, 0, 3608, 471, 644},
{244, 10, 3107, 171, 1, 267, 0, 0, 1141, 3188, 3, 0, 444, 3132, 251, 0, 852},
}
},
{
"ZNF76_monomeric_Methyl-HT-SELEX_ID-3740",
17,
{
{4034, 1547, 1612, 7471, 0, 1, 0, 11485, 89, 11198, 11421, 6, 106, 2, 10842, 1848, 348},
{2897, 3729, 840, 148, 11488, 11488, 11486, 6, 5819, 408, 49, 18, 589, 11484, 805, 4299, 3896},
{1711, 718, 543, 32, 2, 1, 1, 14, 1229, 323, 116, 23, 11283, 1, 14, 444, 68},
{2846, 6856, 9172, 3976, 2, 2, 2, 3, 5182, 2, 8, 11468, 258, 1, 1054, 4898, 7374},
}
},
{
"ZNF771_monomeric_HT-SELEX_ID-3737",
15,
{
{14577, 17714, 471, 4170, 827, 221, 49792, 50933, 2, 6, 51629, 278, 106, 17882, 10430},
{8098, 348, 51560, 1669, 51450, 647, 223, 2142, 51958, 51942, 223, 16523, 1730, 6670, 14457},
{13847, 31482, 543, 47381, 26, 29, 4244, 215, 65, 0, 698, 217, 26, 25757, 11789},
{15452, 5221, 622, 3607, 66, 51549, 50, 69, 58, 33, 28, 43966, 51364, 9686, 15298},
}
},
{
"ZNF740_monomeric_Methyl-HT-SELEX_ID-3855",
13,
{
{214, 142, 646, 43, 55, 5, 6, 6, 3, 0, 71, 1377, 129},
{665, 752, 382, 1377, 1377, 1377, 1377, 1377, 1377, 1377, 1377, 292, 1377},
{231, 69, 1377, 29, 0, 0, 0, 1, 0, 0, 162, 231, 32},
{267, 624, 238, 23, 8, 3, 0, 0, 3, 0, 12, 148, 294},
}
},
{
"POU4F2_monomeric_HT-SELEX_ID-0223",
16,
{
{648, 157, 265, 769, 1450, 12, 1389, 1297, 135, 199, 1405, 1487, 65, 178, 1429, 675},
{283, 167, 55, 926, 9, 2, 23, 81, 77, 21, 92, 3, 58, 176, 282, 514},
{388, 95, 1868, 8, 6, 1, 32, 57, 42, 28, 193, 4, 92, 1131, 270, 1518},
{304, 1514, 176, 14, 33, 1546, 389, 507, 1474, 1458, 163, 5, 1503, 599, 234, 336},
}
},
{
"ONECUT1_monomeric_HT-SELEX_ID-0069",
14,
{
{3403, 4130, 7908, 7908, 7908, 7908, 12, 18, 3718, 7908, 7, 7908, 5211, 2667},
{1375, 713, 824, 468, 24, 10, 10, 7908, 13, 7, 4, 187, 1858, 1532},
{1936, 1874, 1288, 275, 392, 24, 7, 9, 4190, 2, 0, 358, 819, 901},
{1194, 1191, 1872, 2265, 27, 15, 7908, 3, 2, 26, 7908, 811, 2697, 2808},
}
},
{
"ZBTB7B_monomeric_HT-SELEX_ID-0038",
12,
{
{533, 144, 394, 1852, 5, 0, 1852, 5, 0, 803, 1852, 996},
{159, 1852, 19, 238, 1852, 1852, 820, 1852, 1852, 474, 295, 309},
{795, 224, 1852, 0, 1, 2, 2, 0, 0, 1852, 221, 245},
{365, 54, 78, 3, 0, 0, 3, 1, 7, 305, 365, 302},
}
},
{
"POU3F4_monomeric_HT-SELEX_ID-0220",
9,
{
{941, 11117, 59, 53, 136, 6447, 11117, 11117, 705},
{349, 23, 59, 19, 11117, 10, 332, 47, 247},
{136, 68, 24, 11117, 602, 56, 315, 88, 292},
{11117, 26, 11117, 245, 2565, 4670, 885, 168, 11117},
}
},
{
"POU2F1_monomeric_HT-SELEX_ID-0207",
12,
{
{5076, 5351, 756, 10582, 153, 186, 300, 6932, 10582, 10582, 1422, 1976},
{1938, 1046, 1347, 12, 501, 82, 10582, 33, 108, 37, 457, 1840},
{1494, 2142, 474, 29, 213, 10582, 1351, 46, 879, 51, 755, 2504},
{2075, 5231, 10582, 43, 10582, 1326, 3375, 3651, 787, 158, 10582, 4262},
}
},
{
"LHX6_monomeric_Methyl-HT-SELEX_ID-3052",
8,
{
{1400, 33, 21, 1704, 0, 234, 8754, 2886},
{7354, 0, 8754, 0, 269, 0, 0, 616},
{967, 387, 0, 8754, 21, 53, 0, 3855},
{392, 8754, 74, 0, 8754, 8754, 0, 1397},
}
},
{
"TCF7L1_monomeric_HT-SELEX_ID-3411",
9,
{
{1074, 25, 1074, 0, 37, 1074, 1074, 1074, 59},
{118, 509, 0, 5, 1074, 0, 0, 47, 208},
{274, 565, 0, 4, 118, 22, 6, 42, 866},
{222, 19, 140, 1074, 0, 21, 67, 100, 15},
}
},
{
"PAX6_monomeric_Methyl-HT-SELEX_ID-3600",
17,
{
{1518, 1024, 7802, 121, 660, 103, 3799, 486, 160, 7802, 2057, 349, 2479, 2846, 3653, 428, 3076},
{719, 4262, 1630, 7802, 72, 7802, 992, 2046, 3083, 347, 2482, 3751, 173, 3532, 1327, 5456, 1495},
{1717, 244, 1962, 63, 7802, 1676, 848, 54, 4719, 2476, 1883, 290, 7802, 1225, 1428, 632, 1633},
{3848, 3540, 772, 2097, 1, 107, 2163, 7802, 184, 134, 1379, 4050, 1171, 199, 1394, 2346, 1597},
}
},
{
"ELF5_monomeric_HT-SELEX_ID-0087",
11,
{
{2416, 1221, 987, 1458, 3, 5, 2699, 2646, 890, 477, 959},
{252, 2298, 2453, 2528, 0, 0, 11, 61, 155, 716, 371},
{301, 955, 1266, 309, 3307, 3315, 1, 0, 2857, 312, 762},
{793, 866, 97, 56, 20, 25, 4, 245, 84, 2470, 663},
}
},
{
"PDX1_monomeric_HT-SELEX_ID-2892",
8,
{
{651, 178, 7807, 7807, 0, 0, 7807, 586},
{5345, 1366, 1896, 0, 0, 401, 0, 4330},
{1245, 0, 0, 0, 0, 5030, 4302, 1630},
{2463, 7807, 0, 0, 7807, 7807, 33, 1261},
}
},
{
"TBX15_monomeric_HT-SELEX_ID-3712",
10,
{
{408, 1146, 117, 0, 29, 0, 46, 110, 1146, 517},
{149, 129, 322, 4, 188, 0, 180, 445, 75, 154},
{387, 514, 1146, 1146, 13, 1146, 41, 1146, 253, 291},
{202, 299, 176, 81, 1146, 0, 1146, 453, 194, 184},
}
},
{
"HOXA4_monomeric_Methyl-HT-SELEX_ID-2871",
8,
{
{1865, 261, 82, 3701, 131, 539, 3493, 1185},
{323, 471, 3493, 40, 160, 212, 71, 501},
{1627, 140, 0, 3493, 0, 180, 214, 1089},
{26, 3493, 166, 0, 3493, 3493, 243, 717},
}
},
{
"LMX1A_monomeric_HT-SELEX_ID-0579",
8,
{
{798, 587, 6116, 6116, 173, 962, 6116, 3348},
{1417, 1352, 375, 43, 63, 389, 123, 841},
{1208, 103, 434, 33, 37, 476, 878, 1353},
{2693, 6116, 401, 120, 6116, 6116, 394, 575},
}
},
{
"SOX10_ssDNA-binding_HT-SELEX_ID-0759",
15,
{
{4390, 0, 5, 4390, 4390, 0, 0, 595, 3, 4390, 0, 0, 0, 4390, 2},
{13, 3, 3, 5, 0, 0, 3, 295, 4390, 0, 0, 0, 4390, 0, 0},
{5, 0, 4390, 3, 8, 0, 31, 4390, 0, 3, 4390, 0, 0, 3, 19},
{10, 4390, 3, 0, 0, 4390, 4390, 1990, 24, 0, 10, 4390, 3, 0, 4390},
}
},
{
"RARB_dimeric_HT-SELEX_ID-0820",
16,
{
{19, 18, 17, 0, 0, 0, 0, 19, 18, 17, 19, 0, 0, 0, 0, 21},
{0, 2, 0, 0, 0, 0, 22, 0, 0, 0, 0, 0, 0, 0, 23, 0},
{1, 0, 4, 25, 26, 0, 0, 0, 0, 9, 0, 26, 26, 0, 0, 0},
{2, 0, 0, 0, 1, 23, 0, 0, 2, 1, 0, 0, 4, 23, 0, 0},
}
},
{
"RFX2_dimeric_HT-SELEX_ID-0235",
15,
{
{7, 1, 0, 0, 1, 0, 1, 204, 86, 0, 0, 204, 205, 10, 24},
{146, 0, 0, 0, 9, 244, 7, 0, 3, 0, 240, 0, 0, 245, 89},
{70, 242, 0, 0, 241, 0, 0, 0, 137, 243, 16, 5, 4, 3, 126},
{19, 7, 203, 202, 0, 0, 195, 0, 5, 0, 1, 0, 0, 0, 5},
}
},
{
"ERG_TBX21_composite_CAP-SELEX_ID-1710",
17,
{
{198, 840, 110, 110, 6, 20, 858, 788, 513, 13, 400, 842, 0, 859, 6, 30, 11},
{601, 10, 835, 855, 1, 7, 11, 21, 65, 9, 739, 25, 859, 1, 859, 841, 224},
{52, 79, 201, 3, 859, 859, 12, 11, 756, 0, 107, 255, 0, 21, 1, 44, 13},
{7, 34, 51, 1, 2, 1, 24, 256, 261, 854, 52, 21, 0, 0, 0, 87, 705},
}
},
{
"RXRG_dimeric_HT-SELEX_ID-0714",
14,
{
{1333, 1826, 5, 0, 1, 2, 2992, 0, 15, 3091, 91, 3, 2, 18},
{172, 3, 16, 23, 3, 2075, 1, 184, 0, 2, 1554, 1608, 1238, 1304},
{2068, 1751, 4503, 4463, 15, 1, 371, 0, 5085, 0, 1, 1, 1, 147},
{42, 0, 28, 144, 2595, 16, 0, 2646, 0, 0, 0, 0, 903, 685},
}
},
{
"SOX2_ssDNA-binding_HT-SELEX_ID-0775",
15,
{
{7055, 237, 109, 14489, 14489, 1, 1126, 1927, 435, 14489, 7, 4, 0, 14489, 2465},
{2944, 40, 3, 3, 65, 4, 2, 1664, 4433, 8, 10, 5, 14489, 24, 2393},
{3078, 67, 14489, 2, 11, 0, 11454, 4756, 45, 4, 3146, 0, 0, 26, 4052},
{1412, 14489, 0, 4, 1, 14489, 1907, 6141, 9576, 2, 14489, 14489, 7, 48, 5579},
}
},
{
"FOXO6_unknown_HT-SELEX_ID-0437",
14,
{
{150, 158, 22, 2, 0, 4, 6, 807, 0, 808, 52, 172, 708, 96},
{123, 57, 32, 947, 975, 975, 985, 1, 980, 4, 932, 52, 225, 877},
{185, 52, 36, 3, 4, 4, 3, 0, 1, 9, 14, 1076, 74, 131},
{1069, 1262, 1353, 13, 6, 0, 17, 2, 1, 0, 17, 56, 130, 81},
}
},
{
"ERG_dimeric_HT-SELEX_ID-0097",
14,
{
{1090, 204, 148, 0, 0, 1090, 719, 1090, 0, 5, 1, 1, 63, 377},
{127, 1090, 1090, 0, 1, 0, 42, 0, 2, 1090, 1090, 5, 131, 376},
{240, 107, 3, 1090, 1090, 1, 0, 106, 0, 5, 1, 1090, 1090, 126},
{189, 17, 0, 0, 0, 0, 372, 4, 1090, 2, 1, 108, 188, 1090},
}
},
{
"GCM2_TBX21_composite_CAP-SELEX_ID-0964",
17,
{
{3703, 0, 104, 1748, 120, 0, 40, 158, 105, 3536, 642, 447, 424, 487, 721, 754, 3537},
{87, 59, 0, 3908, 398, 90, 0, 2794, 837, 0, 273, 232, 252, 153, 1147, 157, 100},
{5, 107, 3195, 572, 3908, 3908, 3908, 132, 148, 224, 3908, 3908, 800, 3908, 243, 2856, 154},
{113, 3754, 611, 446, 93, 274, 220, 825, 2818, 151, 485, 180, 3908, 65, 3908, 141, 116},
}
},
{
"HSF1_trimeric_HT-SELEX_ID-0141",
13,
{
{64, 11, 9, 4, 1455, 0, 1455, 1455, 70, 490, 25, 6, 3},
{18, 4, 1455, 361, 424, 0, 8, 4, 713, 190, 5, 2, 1455},
{25, 17, 9, 238, 384, 1455, 2, 4, 159, 592, 0, 4, 3},
{1455, 1455, 5, 1455, 3, 0, 7, 27, 515, 183, 1455, 1455, 4},
}
},
{
"AR_dimeric_HT-SELEX_ID-0657",
17,
{
{1094, 939, 8, 1197, 2167, 4, 1997, 199, 561, 755, 33, 0, 22, 1195, 7, 32, 430},
{167, 17, 0, 291, 5, 2189, 20, 1228, 611, 250, 277, 4, 4, 112, 2166, 1542, 1092},
{1555, 2221, 3837, 184, 3, 5, 273, 328, 991, 1673, 8, 3618, 0, 230, 0, 2, 343},
{286, 19, 6, 1027, 3, 2, 11, 712, 509, 207, 2529, 1, 2768, 1094, 8, 829, 913},
}
},
{
"TCF12_FOXA1_composite_CAP-SELEX_ID-2447",
16,
{
{476, 20, 1402, 52, 26, 10, 250, 426, 312, 21, 1402, 1402, 1402, 6, 1402, 520},
{221, 1402, 4, 1402, 1402, 0, 5, 74, 47, 589, 247, 177, 44, 857, 34, 282},
{548, 5, 6, 1181, 64, 0, 1402, 54, 1090, 12, 22, 41, 26, 8, 59, 282},
{157, 18, 12, 154, 20, 1402, 14, 848, 153, 813, 67, 91, 41, 545, 42, 319},
}
},
{
"ATF4_CEBPB_composite_CAP-SELEX_ID-0824",
13,
{
{26435, 20470, 115596, 0, 0, 115596, 0, 0, 0, 115596, 115596, 0, 49096},
{22378, 27371, 14307, 0, 0, 0, 63088, 0, 115596, 82, 66, 47969, 29182},
{46068, 43860, 43333, 179, 115596, 0, 210, 115596, 84, 115, 0, 0, 22191},
{20714, 23895, 0, 115596, 0, 0, 52507, 0, 0, 0, 63, 67626, 15127},
}
},
{
"FLI1_MAX_composite_CAP-SELEX_ID-0916",
15,
{
{277, 79, 141, 8, 8, 386, 386, 246, 0, 386, 0, 53, 17, 2, 66},
{109, 290, 386, 1, 3, 9, 5, 73, 386, 0, 386, 1, 42, 5, 90},
{109, 96, 49, 386, 386, 9, 3, 55, 11, 27, 21, 386, 0, 386, 150},
{98, 27, 16, 0, 16, 5, 70, 12, 7, 19, 42, 2, 386, 7, 81},
}
},
{
"TCF7L1_ssDNA-binding_HT-SELEX_ID-3410",
15,
{
{3480, 458, 4602, 1201, 0, 7, 1980, 0, 1576, 38, 81, 556, 536, 569, 2313},
{201, 4577, 353, 44, 4601, 536, 3, 5, 359, 4603, 0, 4270, 268, 174, 358},
{719, 176, 298, 55, 0, 4591, 2500, 4602, 2680, 483, 4605, 591, 867, 4596, 359},
{774, 644, 121, 4213, 65, 3, 195, 4, 212, 24, 40, 179, 4003, 482, 2112},
}
},
{
"MAFF_TBX21_composite_CAP-SELEX_ID-2140",
17,
{
{536, 114, 34, 295, 87, 98, 1911, 22, 36, 8, 26, 276, 17, 1911, 1172, 1024, 654},
{272, 323, 31, 1911, 41, 8, 18, 1129, 113, 234, 5, 132, 647, 225, 560, 349, 195},
{362, 40, 1911, 49, 36, 1911, 6, 782, 1911, 9, 1911, 796, 648, 183, 390, 360, 132},
{741, 1911, 20, 122, 1911, 274, 3, 179, 136, 1911, 8, 1911, 599, 78, 739, 887, 930},
}
},
{
"RARG_dimeric_HT-SELEX_ID-0705",
17,
{
{251, 345, 10, 3, 19, 25, 472, 210, 29, 187, 162, 304, 11, 6, 16, 39, 488},
{60, 15, 9, 3, 12, 580, 3, 112, 165, 55, 74, 29, 65, 6, 22, 616, 20},
{176, 88, 371, 342, 34, 18, 34, 25, 137, 68, 178, 109, 343, 321, 24, 67, 28},
{19, 0, 4, 52, 392, 26, 3, 108, 110, 120, 18, 6, 11, 72, 371, 31, 6},
}
},
{
"CREB1_SOX11_composite_CAP-SELEX_ID-1540",
15,
{
{2370, 756, 95, 5437, 19, 287, 119, 1725, 5437, 12, 5437, 5437, 3957, 2671, 981},
{990, 607, 89, 13, 5437, 7, 117, 3712, 1, 5437, 231, 383, 1193, 547, 1309},
{1533, 242, 4009, 198, 25, 5437, 34, 15, 64, 213, 294, 311, 408, 2766, 2477},
{543, 5437, 1428, 137, 198, 1, 5437, 25, 49, 1096, 293, 390, 5437, 708, 671},
}
},
{
"HOXB2_TCF3_spacing_CAP-SELEX_ID-1233",
17,
{
{819, 0, 2652, 1, 49, 5, 12, 560, 1051, 813, 514, 479, 863, 2652, 0, 97, 2652},
{834, 2652, 18, 2652, 2652, 17, 14, 1238, 831, 893, 1012, 1136, 1789, 394, 68, 1067, 82},
{886, 0, 7, 649, 799, 0, 2652, 324, 326, 376, 650, 333, 438, 490, 36, 146, 131},
{113, 0, 0, 73, 22, 2652, 20, 530, 445, 571, 477, 704, 191, 95, 2652, 2652, 305},
}
},
{
"TEAD4_ELF1_composite_CAP-SELEX_ID-1042",
14,
{
{1891, 507, 3829, 4093, 47, 63, 247, 24, 63, 4122, 4014, 935, 664, 1592},
{448, 1057, 408, 36, 553, 238, 4060, 51, 33, 66, 149, 426, 947, 568},
{3241, 3688, 95, 36, 75, 4082, 56, 4148, 4136, 38, 52, 3793, 483, 1378},
{795, 565, 909, 170, 3980, 45, 36, 36, 41, 163, 458, 126, 3599, 610},
}
},
{
"HSF1_trimeric_HT-SELEX_ID-3435",
15,
{
{3051, 0, 9508, 9508, 1199, 2737, 1104, 434, 3, 55, 5394, 102, 9508, 9508, 1765},
{2615, 0, 126, 149, 3850, 1260, 135, 23, 9508, 1541, 2216, 232, 945, 1080, 3161},
{3587, 9508, 2, 100, 1513, 4795, 248, 735, 9, 2695, 1835, 9508, 115, 953, 2645},
{255, 0, 216, 826, 2947, 716, 9508, 9508, 0, 5217, 63, 161, 664, 2071, 1937},
}
},
{
"MEIS1_DLX3_spacing_CAP-SELEX_ID-1236",
14,
{
{483, 17, 7449, 0, 7449, 897, 787, 1423, 1409, 7449, 7449, 380, 2107, 3003},
{664, 19, 33, 7449, 64, 1546, 3366, 2219, 612, 182, 5, 171, 1522, 607},
{418, 7449, 226, 22, 691, 4013, 4083, 544, 129, 544, 54, 1534, 1607, 7449},
{7449, 0, 464, 0, 104, 993, 781, 3264, 7449, 0, 125, 7449, 7449, 840},
}
},
{
"PTF1A_NKX6-1_composite_CAP-SELEX_ID-2396",
17,
{
{6, 1, 24, 0, 10, 5, 11, 17, 2, 7, 1, 15, 24, 0, 3, 24, 12},
{5, 24, 0, 5, 24, 2, 0, 0, 15, 7, 7, 9, 1, 2, 2, 0, 4},
{0, 0, 1, 19, 6, 9, 24, 6, 7, 8, 0, 4, 0, 3, 3, 1, 6},
{14, 3, 1, 4, 2, 24, 2, 1, 1, 2, 24, 1, 2, 24, 24, 0, 2},
}
},
{
"MAFA_dimeric_HT-SELEX_ID-3272",
13,
{
{11640, 19587, 15673, 13708, 7052, 764, 0, 868, 0, 20, 28013, 216, 7415},
{4374, 1597, 623, 2260, 6054, 4723, 0, 28013, 34, 0, 0, 28013, 2506},
{6486, 5267, 984, 1386, 7587, 104, 28013, 0, 0, 28013, 0, 1138, 10398},
{5512, 8426, 12340, 14305, 7320, 28013, 0, 47, 28013, 912, 0, 3313, 7695},
}
},
{
"MEIS1_HOXA13_spacing_CAP-SELEX_ID-1007",
15,
{
{192, 137, 538, 588, 0, 1094, 1094, 1094, 482, 135, 23, 3, 149, 0, 1094},
{648, 371, 314, 37, 9, 436, 118, 195, 204, 713, 109, 36, 59, 1094, 10},
{446, 96, 33, 506, 16, 62, 147, 185, 269, 200, 0, 1094, 14, 45, 82},
{174, 723, 209, 67, 1094, 183, 0, 153, 139, 46, 1094, 0, 1094, 0, 121},
}
},
{
"FOXO1_ELF1_composite_CAP-SELEX_ID-0924",
14,
{
{102, 74, 159, 248, 248, 0, 248, 9, 4, 248, 248, 87, 65, 77},
{37, 36, 89, 26, 4, 248, 15, 9, 11, 22, 0, 32, 88, 45},
{145, 41, 2, 7, 21, 0, 7, 248, 248, 4, 8, 248, 39, 62},
{10, 174, 24, 12, 4, 42, 0, 6, 3, 3, 71, 6, 248, 64},
}
},
{
"TFAP2C_ETV7_spacing_CAP-SELEX_ID-1138",
17,
{
{33, 0, 3, 24, 70, 130, 106, 0, 51, 60, 175, 63, 40, 0, 380, 380, 136},
{154, 380, 380, 133, 133, 64, 11, 16, 180, 117, 62, 145, 0, 0, 5, 61, 119},
{226, 5, 17, 98, 109, 141, 380, 380, 200, 109, 101, 88, 380, 380, 1, 3, 380},
{22, 7, 148, 124, 68, 45, 0, 1, 34, 94, 41, 84, 1, 0, 32, 68, 21},
}
},
{
"TFAP4_dimeric_HT-SELEX_ID-3178",
10,
{
{2853, 1282, 0, 2853, 0, 100, 0, 0, 1627, 350},
{837, 404, 2853, 6, 92, 2853, 7, 0, 192, 1210},
{1256, 192, 3, 6, 2853, 120, 0, 2853, 431, 881},
{314, 1571, 0, 1, 98, 0, 2853, 0, 1226, 2853},
}
},
{
"HOXA10_TBX4_composite_CAP-SELEX_ID-1929",
16,
{
{251, 172, 65, 631, 1317, 50, 27, 1317, 180, 38, 48, 83, 219, 67, 670, 254},
{92, 53, 17, 50, 22, 440, 4, 10, 411, 107, 81, 60, 189, 347, 90, 282},
{317, 185, 33, 121, 69, 63, 905, 387, 1317, 1317, 110, 1317, 171, 491, 647, 450},
{658, 1317, 1317, 1317, 21, 877, 412, 48, 477, 80, 1317, 55, 738, 412, 199, 330},
}
},
{
"EMX2_dimeric_HT-SELEX_ID-0490",
14,
{
{551, 2420, 3159, 55, 286, 3159, 1458, 448, 668, 3159, 3159, 366, 564, 2231},
{865, 739, 192, 127, 247, 69, 578, 1901, 169, 71, 45, 152, 217, 218},
{289, 313, 122, 71, 210, 121, 1701, 830, 205, 247, 147, 237, 1153, 928},
{2294, 368, 196, 3159, 3159, 374, 258, 1258, 3159, 151, 36, 3159, 2006, 391},
}
},
{
"TFCP2_dimeric_HT-SELEX_ID-0062",
10,
{
{339, 575, 575, 1, 5, 129, 1, 189, 46, 96},
{61, 6, 2, 575, 575, 3, 9, 35, 60, 196},
{129, 24, 8, 2, 1, 575, 575, 0, 20, 31},
{47, 32, 102, 0, 119, 7, 1, 575, 575, 252},
}
},
{
"VENTX_TBX4_composite_CAP-SELEX_ID-2537",
15,
{
{245, 213, 1612, 1612, 114, 92, 1612, 526, 13, 23, 32, 887, 96, 998, 379},
{622, 83, 73, 24, 374, 106, 13, 255, 114, 171, 5, 737, 462, 189, 380},
{207, 88, 323, 78, 191, 776, 295, 1612, 1612, 22, 1612, 355, 529, 614, 414},
{537, 1612, 147, 45, 1612, 836, 46, 304, 14, 1612, 10, 1612, 525, 210, 440},
}
},
{
"E2F3_HES7_composite_CAP-SELEX_ID-1153",
17,
{
{209, 282, 224, 96, 29, 15, 17, 1, 82, 254, 250, 170, 143, 167, 11, 765, 3},
{157, 87, 74, 217, 117, 765, 14, 765, 461, 221, 145, 228, 155, 186, 765, 38, 765},
{160, 141, 200, 376, 765, 14, 765, 75, 305, 100, 85, 167, 345, 349, 2, 575, 9},
{239, 255, 268, 77, 15, 19, 19, 29, 129, 191, 285, 200, 123, 63, 14, 109, 9},
}
},
{
"CREB1_ETV1_composite_CAP-SELEX_ID-1532",
17,
{
{548, 269, 371, 83, 83, 1394, 883, 535, 13, 144, 1394, 95, 201, 295, 510, 529, 293},
{197, 598, 1023, 79, 102, 86, 160, 112, 71, 81, 87, 1394, 77, 542, 368, 213, 338},
{382, 361, 118, 1394, 1394, 82, 100, 859, 36, 1394, 102, 103, 1394, 177, 297, 332, 329},
{267, 165, 82, 81, 121, 167, 511, 30, 1394, 277, 111, 190, 72, 1394, 219, 320, 434},
}
},
{
"FOXO1_ELK1_composite_CAP-SELEX_ID-0927",
13,
{
{70, 149, 55, 82, 123, 138, 0, 11, 12, 462, 347, 68, 41},
{44, 20, 86, 203, 2, 462, 462, 29, 9, 38, 18, 46, 82},
{105, 462, 151, 94, 462, 78, 0, 462, 462, 26, 15, 330, 91},
{462, 132, 462, 462, 155, 128, 20, 13, 53, 37, 83, 18, 249},
}
},
{
"HOXA10_TEAD4_spacing_CAP-SELEX_ID-2660",
17,
{
{425, 242, 502, 829, 74, 1433, 1433, 1433, 266, 678, 349, 172, 254, 241, 649, 487, 1433},
{336, 546, 931, 134, 107, 36, 179, 39, 199, 144, 588, 606, 232, 476, 75, 821, 10},
{534, 104, 76, 604, 93, 85, 31, 18, 58, 157, 249, 189, 268, 377, 632, 107, 87},
{138, 887, 134, 139, 1433, 321, 26, 51, 911, 453, 247, 466, 678, 339, 77, 19, 16},
}
},
{
"MAFF_HOXB5_spacing_CAP-SELEX_ID-2686",
15,
{
{16, 67, 195, 195, 66, 56, 195, 39, 20, 5, 36, 5, 26, 195, 18},
{92, 144, 95, 26, 9, 12, 29, 18, 30, 5, 195, 20, 11, 37, 97},
{57, 33, 65, 13, 24, 35, 11, 63, 6, 195, 6, 4, 195, 8, 23},
{30, 195, 36, 52, 195, 195, 57, 75, 195, 6, 7, 195, 40, 10, 56},
}
},
{
"NEUROG1_TCF3_composite_CAP-SELEX_ID-2207",
11,
{
{1275, 1034, 60, 3104, 71, 1503, 0, 0, 54, 218, 1077},
{678, 2070, 3104, 0, 1976, 3104, 86, 0, 1279, 1803, 751},
{912, 394, 25, 85, 752, 259, 20, 3104, 578, 422, 854},
{239, 32, 0, 71, 3104, 28, 3104, 0, 1826, 1301, 422},
}
},
{
"ASCL2_dimeric_HT-SELEX_ID-3162",
10,
{
{839, 699, 0, 2504, 46, 270, 55, 0, 148, 355},
{538, 382, 2504, 137, 516, 2504, 0, 0, 1731, 887},
{761, 1804, 0, 0, 2504, 516, 38, 2504, 346, 481},
{366, 98, 1, 83, 276, 5, 2504, 0, 773, 781},
}
},
{
"HOXC10_TBX4_composite_CAP-SELEX_ID-1983",
13,
{
{286, 28, 563, 43, 181, 23, 142, 317, 1, 563, 563, 563, 201},
{99, 563, 69, 563, 563, 185, 421, 39, 36, 55, 23, 147, 184},
{74, 39, 58, 76, 203, 5, 1, 246, 11, 35, 10, 28, 65},
{104, 57, 41, 29, 53, 563, 23, 28, 563, 335, 43, 109, 113},
}
},
{
"HOXB2_EOMES_composite_CAP-SELEX_ID-0969",
12,
{
{693, 385, 61, 16, 17, 515, 327, 1161, 1161, 43, 191, 276},
{156, 429, 170, 415, 0, 636, 50, 1, 12, 178, 143, 227},
{469, 1161, 1161, 10, 1161, 222, 126, 361, 6, 130, 696, 441},
{408, 384, 110, 1161, 0, 1161, 1161, 52, 0, 1161, 465, 217},
}
},
{
"HOXB2_NHLH1_spacing_CAP-SELEX_ID-1345",
17,
{
{63, 79, 132, 225, 15, 54, 225, 53, 19, 67, 40, 30, 78, 20, 4, 225, 0},
{28, 97, 93, 21, 19, 118, 37, 33, 111, 20, 16, 21, 118, 22, 225, 13, 34},
{65, 82, 38, 122, 26, 22, 9, 62, 28, 106, 93, 103, 31, 122, 0, 0, 225},
{69, 128, 38, 40, 225, 225, 99, 76, 68, 33, 77, 71, 0, 60, 2, 14, 13},
}
},
{
"RFX3_FIGLA_spacing_CAP-SELEX_ID-1365",
17,
{
{91, 31, 151, 487, 61, 52, 919, 287, 187, 203, 309, 743, 782, 201, 359, 257, 456},
{29, 126, 244, 182, 1570, 1030, 193, 198, 88, 306, 556, 154, 343, 805, 338, 524, 519},
{1570, 47, 113, 1570, 203, 72, 250, 294, 1214, 994, 366, 464, 174, 257, 699, 473, 256},
{40, 1570, 1570, 181, 375, 540, 208, 791, 81, 66, 338, 210, 271, 307, 174, 316, 339},
}
},
{
"LMX1B_TBX20_composite_CAP-SELEX_ID-2117",
14,
{
{99, 310, 192, 52, 39, 57, 81, 32, 310, 310, 7, 48, 225, 89},
{60, 124, 259, 103, 197, 17, 154, 40, 2, 6, 8, 28, 24, 67},
{73, 183, 310, 310, 28, 310, 47, 13, 21, 6, 12, 78, 84, 116},
{77, 215, 188, 99, 310, 27, 310, 310, 11, 9, 310, 310, 72, 38},
}
},
{
"VAX2_TGIF2LX_composite_CAP-SELEX_ID-2533",
10,
{
{1104, 963, 489, 578, 816, 4619, 695, 894, 4619, 1258},
{1596, 1982, 604, 272, 4619, 91, 808, 1030, 672, 895},
{1447, 1321, 4619, 67, 181, 197, 556, 662, 998, 1742},
{472, 4619, 110, 4619, 123, 90, 4619, 4619, 1213, 724},
}
},
{
"IRX1_dimeric_HT-SELEX_ID-3077",
17,
{
{55, 204, 28, 204, 51, 96, 60, 54, 71, 58, 57, 65, 65, 127, 24, 30, 54},
{22, 42, 204, 23, 78, 78, 44, 40, 32, 51, 50, 33, 204, 24, 88, 21, 58},
{46, 60, 31, 79, 24, 204, 36, 53, 32, 28, 38, 58, 78, 76, 19, 204, 38},
{81, 52, 37, 30, 125, 64, 64, 57, 68, 66, 60, 47, 97, 49, 204, 23, 204},
}
},
{
"Lhx8_dimeric_HT-SELEX_ID-0585",
12,
{
{387, 3840, 7071, 112, 120, 892, 67, 7071, 7071, 24, 68, 7071},
{191, 34, 18, 71, 55, 70, 7071, 96, 98, 59, 3698, 93},
{71, 3231, 47, 109, 114, 7071, 45, 57, 39, 24, 42, 132},
{7071, 50, 16, 7071, 7071, 36, 618, 61, 57, 7071, 3373, 295},
}
},
{
"ZIC3_monomeric_Methyl-HT-SELEX_ID-3845",
15,
{
{258, 16210, 242, 1675, 2304, 0, 780, 0, 1300, 0, 0, 0, 34, 0, 7759},
{4606, 950, 22444, 21176, 20381, 22770, 22433, 4594, 0, 22467, 0, 0, 0, 0, 11978},
{10868, 5118, 0, 12, 0, 0, 0, 0, 20607, 179, 2900, 22843, 0, 21902, 180},
{7048, 0, 0, 166, 1234, 3, 0, 18212, 0, 946, 19452, 3, 21374, 0, 2864},
}
},
{
"SPI1_monomeric_HT-SELEX_ID-0123",
14,
{
{3946, 4976, 5053, 5044, 4868, 49, 1793, 29, 0, 5105, 5122, 0, 21, 2535},
{555, 26, 2, 0, 4, 246, 4068, 1, 1, 2, 1, 184, 69, 288},
{1142, 377, 8, 0, 15, 5255, 727, 5300, 5330, 0, 1, 5246, 12, 733},
{476, 82, 30, 99, 524, 2, 1, 2, 0, 1, 5, 1, 4962, 1439},
}
},
{
"POU3F2_monomeric_Methyl-HT-SELEX_ID-3616",
13,
{
{789, 0, 2978, 2978, 0, 0, 159, 2978, 0, 0, 165, 829, 356},
{615, 0, 0, 0, 0, 0, 0, 0, 8, 0, 2978, 0, 1205},
{605, 0, 0, 0, 0, 88, 0, 15, 20, 2978, 0, 2978, 184},
{970, 2978, 0, 1, 2978, 2978, 2819, 0, 2978, 37, 0, 176, 1233},
}
},
{
"SP4_monomeric_HT-SELEX_ID-0031",
17,
{
{621, 2173, 2600, 939, 260, 2, 3004, 2, 10, 2, 3, 0, 1840, 113, 1140, 582, 967},
{1405, 156, 146, 6, 4443, 4492, 991, 4662, 14, 4681, 4732, 4667, 2430, 4276, 897, 1206, 1180},
{823, 65, 1639, 4774, 0, 5, 3, 0, 5444, 4, 2, 3, 9, 21, 234, 363, 556},
{1622, 1809, 199, 16, 4, 135, 0, 0, 55, 0, 0, 72, 67, 1067, 3043, 2078, 1509},
}
},
{
"ZSCAN1_monomeric_Methyl-HT-SELEX_ID-3755",
17,
{
{7492, 3956, 6493, 0, 30720, 25, 30703, 178, 12854, 270, 816, 468, 19772, 22917, 30625, 19418, 8839},
{9765, 11586, 71, 30708, 0, 30707, 46, 29946, 17569, 30617, 238, 2307, 7887, 21871, 219, 7220, 8106},
{8552, 1999, 24205, 12, 12, 0, 10, 154, 562, 16, 310, 28749, 4594, 291, 3719, 6078, 3665},
{4913, 16792, 4, 59, 2, 12, 0, 1734, 518, 77, 30474, 2853, 6668, 521, 119, 4518, 10112},
}
},
{
"GLI2_monomeric_HT-SELEX_ID-3834",
15,
{
{5234, 88, 14096, 0, 0, 15762, 0, 3319, 167, 16175, 1207, 3354, 7613, 4438, 503},
{4901, 215, 2886, 16427, 16442, 675, 16444, 15079, 16216, 7, 15453, 4113, 1810, 9203, 1257},
{4702, 15957, 1758, 0, 0, 97, 0, 0, 13, 539, 694, 13225, 3253, 1368, 15481},
{1607, 728, 0, 8, 1, 302, 0, 0, 152, 24, 841, 1146, 7647, 5871, 777},
}
},
{
"LEF1_monomeric_HT-SELEX_ID-0135",
15,
{
{601, 655, 697, 5, 699, 9, 14, 711, 709, 712, 33, 197, 309, 367, 366},
{139, 26, 7, 242, 0, 3, 935, 0, 0, 0, 24, 184, 164, 63, 95},
{215, 207, 34, 1053, 4, 0, 49, 0, 4, 13, 1068, 851, 559, 88, 77},
{138, 63, 14, 3, 15, 898, 5, 4, 0, 4, 0, 124, 121, 372, 422},
}
},
{
"POU1F1_monomeric_HT-SELEX_ID-3650",
14,
{
{2537, 814, 10012, 10012, 9, 731, 10012, 163, 10012, 0, 672, 13, 5403, 2163},
{1919, 342, 51, 6, 267, 1228, 24, 1361, 34, 8, 6, 10012, 489, 2606},
{2677, 43, 162, 13, 15, 10012, 588, 5936, 52, 3, 10012, 87, 4609, 1907},
{2879, 10012, 8, 2, 10012, 3187, 428, 4075, 42, 10012, 1769, 203, 665, 3336},
}
},
{
"ZNF238_monomeric_HT-SELEX_ID-0044",
13,
{
{286, 403, 41, 128, 6, 752, 1, 752, 0, 0, 0, 4, 93},
{184, 43, 72, 752, 752, 0, 11, 36, 0, 0, 11, 1, 194},
{141, 77, 200, 60, 3, 0, 752, 6, 1, 752, 0, 313, 235},
{141, 229, 752, 4, 0, 0, 0, 3, 752, 1, 752, 438, 229},
}
},
{
"POU3F2_monomeric_HT-SELEX_ID-3620",
13,
{
{707, 83, 2627, 2627, 138, 254, 662, 2627, 0, 0, 88, 1611, 555},
{711, 85, 82, 0, 1, 0, 48, 24, 102, 4, 2627, 108, 612},
{575, 0, 24, 25, 97, 849, 18, 56, 18, 2627, 0, 1017, 505},
{633, 2627, 0, 3, 2627, 2627, 1965, 0, 2627, 486, 148, 251, 954},
}
},
{
"KLF12_monomeric_Methyl-HT-SELEX_ID-3801",
11,
{
{2190, 5017, 367, 35, 15621, 0, 2941, 8, 27, 13, 9586},
{2687, 125, 15621, 15621, 1363, 15621, 45, 15621, 15621, 15621, 3388},
{5651, 10605, 35, 99, 214, 0, 15621, 0, 0, 7, 2487},
{5093, 74, 111, 27, 44, 5, 3, 7, 0, 1099, 6036},
}
},
{
"POU4F3_monomeric_HT-SELEX_ID-3647",
13,
{
{853, 7, 442, 579, 853, 0, 453, 853, 4, 188, 94, 853, 166},
{193, 7, 212, 853, 7, 12, 14, 0, 0, 10, 853, 6, 186},
{178, 12, 853, 9, 21, 4, 37, 1, 0, 853, 135, 0, 159},
{174, 853, 81, 245, 7, 853, 400, 21, 853, 584, 400, 1, 853},
}
},
{
"EGR4_monomeric_HT-SELEX_ID-0008",
16,
{
{1167, 1143, 2745, 101, 556, 11, 120, 0, 4500, 44, 233, 10, 4608, 1721, 1483, 1191},
{1459, 1664, 1924, 4466, 475, 4447, 4448, 4403, 1055, 4402, 1793, 4354, 839, 1399, 819, 1118},
{1004, 527, 151, 150, 7053, 63, 107, 110, 348, 114, 6862, 183, 829, 409, 655, 935},
{1953, 2131, 158, 319, 707, 88, 76, 131, 363, 245, 253, 219, 483, 1778, 2762, 2422},
}
},
{
"GCM1_monomeric_HT-SELEX_ID-0133",
11,
{
{2522, 21439, 161, 4371, 1002, 594, 0, 0, 146, 21439, 789},
{8553, 1811, 154, 274, 21439, 255, 4, 18, 4992, 2905, 13412},
{5154, 4010, 96, 21439, 572, 21439, 21439, 21439, 147, 7971, 4829},
{5210, 261, 21439, 15, 880, 3815, 35, 10, 21439, 2014, 2409},
}
},
{
"NR4A1_monomeric_HT-SELEX_ID-3521",
10,
{
{2875, 14050, 14050, 14050, 7, 0, 30, 49, 14050, 3956},
{3024, 69, 2, 0, 19, 0, 267, 14050, 0, 3846},
{3465, 1441, 94, 27, 14050, 14050, 1568, 100, 1520, 2490},
{4687, 1961, 837, 25, 2519, 0, 14050, 1219, 54, 3759},
}
},
{
"ZNF740_monomeric_HT-SELEX_ID-0050",
10,
{
{589, 196, 146, 21, 20, 8, 53, 108, 2151, 433},
{995, 2151, 2151, 2151, 2151, 2151, 2151, 2151, 587, 2151},
{382, 27, 7, 8, 12, 21, 38, 23, 114, 184},
{185, 145, 49, 34, 33, 30, 23, 104, 310, 708},
}
},
{
"GATA5_monomeric_HT-SELEX_ID-3829",
10,
{
{2498, 8021, 0, 15369, 0, 15369, 15369, 212, 7190, 5019},
{6615, 2328, 0, 0, 0, 0, 0, 7594, 3215, 4579},
{3535, 52, 15369, 0, 0, 0, 200, 7774, 8179, 3144},
{2722, 7348, 0, 0, 15369, 331, 204, 586, 668, 2626},
}
},
{
"HOXD12_monomeric_HT-SELEX_ID-0547",
9,
{
{156, 9, 1031, 1031, 133, 1031, 1031, 1031, 1031},
{311, 394, 224, 55, 9, 7, 0, 51, 111},
{1031, 1, 257, 18, 0, 3, 0, 17, 109},
{117, 1031, 15, 5, 1031, 177, 8, 26, 114},
}
},
{
"LHX2_monomeric_HT-SELEX_ID-0572",
10,
{
{16039, 3769, 633, 48415, 48415, 0, 259, 48415, 19244, 7653},
{10579, 48415, 15833, 6090, 0, 0, 1120, 23, 6815, 16953},
{15546, 6413, 67, 288, 63, 0, 2834, 8137, 15319, 11964},
{6251, 8481, 48415, 621, 0, 48415, 48415, 520, 7038, 11845},
}
},
{
"TEAD1_monomeric_HT-SELEX_ID-0287",
10,
{
{218, 734, 212, 1132, 0, 265, 29, 0, 621, 280},
{454, 100, 920, 63, 10, 33, 1132, 1132, 109, 346},
{147, 398, 21, 0, 4, 0, 2, 1, 206, 138},
{314, 51, 18, 32, 1132, 867, 24, 291, 511, 367},
}
},
{
"POU3F4_monomeric_HT-SELEX_ID-3631",
12,
{
{23, 37, 69, 4, 3, 0, 38, 6, 69, 15, 69, 29},
{0, 31, 0, 0, 9, 69, 9, 69, 8, 16, 35, 4},
{27, 19, 5, 1, 69, 3, 69, 10, 27, 0, 14, 12},
{25, 69, 4, 69, 11, 29, 0, 12, 0, 69, 0, 23},
}
},
{
"HMX1_monomeric_HT-SELEX_ID-0515",
11,
{
{813, 316, 62, 1307, 965, 0, 125, 1307, 1307, 465, 474},
{128, 370, 1307, 22, 342, 33, 89, 0, 131, 316, 243},
{219, 408, 0, 256, 12, 0, 0, 76, 198, 216, 274},
{148, 214, 74, 1, 33, 1307, 1307, 198, 280, 310, 315},
}
},
{
"BARHL2_monomeric_HT-SELEX_ID-2791",
8,
{
{606, 0, 3291, 3291, 1093, 353, 430, 578},
{1284, 0, 0, 0, 0, 938, 0, 1485},
{695, 0, 0, 0, 585, 456, 3291, 716},
{706, 3291, 0, 0, 3291, 3291, 0, 511},
}
},
{
"BARHL2_monomeric_HT-SELEX_ID-0462",
10,
{
{3318, 3328, 643, 12855, 12855, 12855, 443, 1570, 3606, 2171},
{3450, 4078, 0, 0, 0, 116, 12855, 0, 2190, 2997},
{4374, 1756, 0, 0, 0, 1086, 127, 12855, 4877, 1276},
{1713, 3693, 12855, 1969, 0, 4032, 7756, 1335, 2182, 6411},
}
},
{
"BARHL2_monomeric_HT-SELEX_ID-0463",
10,
{
{2559, 2649, 214, 14534, 14534, 6206, 2542, 2886, 2964, 2399},
{3919, 5106, 0, 0, 0, 267, 3836, 0, 4632, 3972},
{5159, 2284, 0, 0, 0, 2725, 2844, 14534, 3920, 2225},
{2898, 4495, 14534, 0, 0, 14534, 14534, 359, 3018, 5937},
}
},
{
"KLF16_monomeric_HT-SELEX_ID-3817",
10,
{
{1565, 1849, 605, 4887, 0, 1436, 110, 314, 467, 1348},
{1101, 4887, 4887, 2405, 4887, 797, 4887, 4887, 4887, 2589},
{1752, 972, 254, 806, 0, 3451, 96, 175, 200, 184},
{469, 852, 528, 626, 114, 384, 172, 127, 659, 766},
}
},
{
"FOXK1_monomeric_HT-SELEX_ID-3396",
11,
{
{1013, 2027, 1045, 1320, 354, 2992, 2992, 2992, 0, 2992, 1267},
{503, 388, 1042, 175, 380, 1252, 566, 78, 2129, 52, 541},
{560, 793, 929, 2992, 104, 92, 43, 174, 0, 160, 440},
{915, 965, 1950, 0, 2992, 91, 314, 145, 862, 126, 744},
}
},
{
"SOX10_ssDNA-binding_HT-SELEX_ID-0756",
15,
{
{6399, 6399, 5, 6399, 6399, 0, 3, 218, 2, 6399, 2, 3, 3, 0, 5},
{10, 2, 6399, 0, 3, 3, 0, 474, 5339, 0, 0, 5, 0, 0, 27},
{3, 89, 3, 0, 0, 0, 1085, 3710, 2, 0, 6399, 2, 6399, 0, 0},
{3, 0, 0, 0, 0, 6399, 5311, 1996, 1056, 0, 6, 6399, 0, 6399, 6399},
}
},
{
"SOX8_ssDNA-binding_HT-SELEX_ID-0786",
17,
{
{2665, 8336, 8336, 17, 8336, 8336, 2, 6, 810, 11, 8336, 1, 6, 2, 2, 25, 1515},
{772, 6, 5, 8336, 13, 8, 2, 3, 878, 7417, 7, 0, 5, 1, 0, 69, 3082},
{3843, 36, 289, 22, 15, 78, 2, 988, 4025, 18, 18, 8336, 29, 8336, 19, 23, 1141},
{1056, 5, 11, 5, 4, 5, 8336, 7348, 2622, 919, 3, 141, 8336, 2, 8336, 8336, 2598},
}
},
{
"FOXO3_dimeric_HT-SELEX_ID-0429",
14,
{
{116, 11, 680, 739, 751, 0, 759, 2, 3, 0, 0, 3, 736, 1},
{0, 5, 78, 1, 3, 801, 0, 0, 0, 0, 0, 1, 0, 768},
{1178, 4, 0, 0, 0, 0, 0, 0, 1238, 0, 0, 168, 2, 0},
{0, 1092, 2, 0, 0, 3, 6, 1079, 0, 1156, 1079, 988, 7, 64},
}
},
{
"KLF14_FLI1_composite_CAP-SELEX_ID-2090",
17,
{
{206, 262, 5, 4, 1799, 1569, 814, 53, 168, 386, 35, 1705, 37, 619, 10, 46, 17},
{1334, 1689, 15, 6, 6, 95, 133, 485, 56, 1544, 1798, 273, 1794, 68, 1800, 1799, 1669},
{178, 34, 1799, 1800, 3, 1, 939, 156, 1727, 58, 36, 90, 12, 1404, 3, 13, 31},
{82, 5, 8, 3, 6, 371, 6, 1282, 41, 234, 59, 28, 27, 348, 98, 14, 475},
}
},
{
"HNF4A_dimeric_HT-SELEX_ID-3514",
15,
{
{169, 279, 2, 0, 71, 7, 529, 529, 529, 0, 0, 14, 0, 483, 179},
{70, 2, 2, 2, 529, 529, 3, 3, 2, 1, 1, 529, 529, 2, 168},
{252, 249, 529, 22, 27, 5, 17, 3, 7, 529, 2, 12, 0, 45, 60},
{39, 5, 2, 529, 64, 1, 0, 3, 10, 2, 529, 62, 8, 8, 122},
}
},
{
"ETV2_TEF_composite_CAP-SELEX_ID-0897",
17,
{
{1387, 231, 233, 0, 5, 2426, 1588, 968, 0, 48, 1953, 14, 706, 0, 2426, 2426, 55},
{247, 1950, 2426, 8, 17, 13, 156, 126, 6, 28, 6, 2426, 33, 406, 249, 28, 1110},
{1038, 476, 131, 2426, 2426, 0, 12, 1324, 23, 162, 472, 16, 2426, 17, 18, 23, 347},
{543, 17, 52, 176, 0, 6, 837, 8, 2426, 2426, 0, 314, 12, 2020, 17, 23, 913},
}
},
{
"HNF4A_dimeric_HT-SELEX_ID-0673",
16,
{
{14045, 13892, 34, 3197, 869, 39, 36388, 36388, 36388, 40, 37, 494, 50, 30205, 12371, 8592},
{7433, 428, 38, 245, 1228, 36388, 26, 33, 42, 43, 62, 36388, 36388, 181, 9751, 9136},
{22343, 22496, 36388, 36388, 8136, 55, 556, 79, 540, 36388, 95, 305, 45, 6184, 4817, 7397},
{3351, 216, 45, 9533, 36388, 807, 16, 67, 34, 21, 36388, 4452, 525, 517, 9450, 11263},
}
},
{
"NFATC1_dimeric_Methyl-HT-SELEX_ID-3670",
14,
{
{805, 347, 0, 6, 2, 0, 2244, 18, 7, 3, 5038, 5038, 5038, 2331},
{727, 19, 1, 11, 5038, 5038, 0, 5038, 0, 6, 13, 2, 963, 1229},
{1141, 962, 1, 0, 4, 2, 5038, 0, 5038, 5038, 0, 5, 28, 699},
{2364, 5038, 5038, 5038, 3, 5, 18, 2143, 7, 5, 1, 3, 401, 780},
}
},
{
"NR5A2_dimeric_HT-SELEX_ID-3561",
17,
{
{64, 56, 1059, 1051, 29, 24, 108, 18, 654, 24, 57, 924, 6, 32, 37, 28, 31},
{201, 925, 21, 20, 51, 8, 253, 1031, 0, 300, 29, 71, 1061, 1050, 43, 75, 260},
{100, 255, 45, 15, 1050, 1064, 47, 11, 414, 12, 1043, 252, 20, 52, 34, 47, 894},
{703, 22, 13, 27, 32, 5, 912, 67, 0, 732, 32, 106, 35, 27, 1051, 1050, 91},
}
},
{
"ETV2_ETV7_composite_CAP-SELEX_ID-0878",
17,
{
{2751, 2693, 3033, 196, 5, 8480, 3244, 3, 6, 8480, 1032, 2294, 217, 9, 9, 644, 1868},
{2060, 4601, 5447, 8, 5, 133, 8480, 2, 9, 2, 3270, 72, 5, 8480, 8480, 1925, 4336},
{2120, 3879, 2078, 8480, 8480, 43, 0, 8480, 8480, 26, 12, 2613, 16, 16, 8, 5214, 4144},
{1550, 1773, 669, 2, 3, 11, 9, 1, 6, 12, 5210, 3502, 8480, 2, 252, 3267, 2705},
}
},
{
"CUX1_POU2F2_composite_CAP-SELEX_ID-1565",
17,
{
{958, 2859, 270, 264, 909, 2887, 509, 59, 2940, 31, 19, 51, 2656, 2848, 2935, 138, 299},
{395, 149, 216, 2615, 231, 123, 57, 72, 3, 31, 33, 2800, 12, 31, 16, 82, 253},
{850, 271, 240, 226, 2670, 88, 85, 65, 6, 33, 2916, 44, 22, 190, 37, 60, 663},
{737, 347, 2850, 1074, 147, 146, 2816, 2866, 6, 2922, 75, 295, 837, 159, 58, 2855, 1725},
}
},
{
"BHLHB2_TEAD4_composite_CAP-SELEX_ID-1497",
17,
{
{1756, 55, 11, 5828, 2, 0, 39, 12, 5161, 135, 2223, 2124, 3412, 5707, 1378, 5797, 579},
{1684, 16, 5835, 3, 5835, 0, 21, 2, 1167, 2948, 1446, 1071, 614, 339, 4295, 284, 88},
{2257, 1558, 0, 18, 2, 5837, 14, 5837, 31, 1739, 1293, 399, 586, 975, 422, 206, 262},
{141, 4963, 2, 16, 12, 0, 5796, 3, 117, 1014, 875, 2242, 1225, 293, 225, 195, 5810},
}
},
{
"HOXD4_TBX4_composite_CAP-SELEX_ID-2061",
17,
{
{159, 590, 107, 10, 15, 6, 77, 34, 482, 685, 3, 20, 652, 137, 5, 22, 13},
{89, 43, 88, 47, 65, 33, 71, 48, 0, 3, 53, 3, 2, 90, 33, 5, 9},
{300, 117, 621, 663, 53, 688, 9, 11, 197, 9, 35, 401, 99, 596, 679, 3, 684},
{140, 115, 84, 46, 665, 10, 677, 671, 34, 3, 675, 281, 22, 92, 23, 684, 4},
}
},
{
"ATF6_dimeric_HT-SELEX_ID-3189",
14,
{
{87, 148, 743, 0, 3, 1158, 0, 2, 0, 25, 7, 30, 1158, 240},
{234, 234, 192, 2, 3, 1, 1158, 0, 3, 0, 1, 1158, 56, 301},
{114, 1158, 415, 0, 1158, 11, 0, 1158, 0, 1158, 1158, 0, 274, 346},
{723, 277, 4, 1158, 4, 2, 1, 0, 1158, 15, 196, 12, 57, 271},
}
},
{
"GFI1_dimeric_HT-SELEX_ID-3723",
17,
{
{3668, 19146, 30168, 30150, 0, 15, 29255, 838, 7748, 2294, 292, 16713, 7439, 3329, 1755, 405, 29077},
{11575, 10155, 2, 0, 0, 30139, 0, 27769, 54, 266, 27891, 5221, 11926, 13031, 8364, 28701, 16},
{7376, 812, 0, 0, 0, 0, 0, 3888, 8349, 27514, 0, 4079, 3466, 6535, 8101, 1290, 286},
{7527, 565, 0, 1, 30161, 10, 1594, 0, 13996, 888, 3702, 4134, 7316, 7251, 11927, 594, 1459},
}
},
{
"T_dimeric_HT-SELEX_ID-0286",
16,
{
{52, 2241, 3816, 0, 4107, 218, 2277, 629, 4161, 1066, 665, 0, 12, 504, 373, 4171},
{156, 4778, 55, 5262, 0, 5104, 4418, 611, 121, 2004, 135, 190, 0, 2352, 1237, 12},
{22, 1321, 1415, 0, 141, 111, 1667, 214, 491, 5819, 7304, 13, 7628, 69, 7058, 111},
{6886, 254, 217, 2, 0, 400, 809, 6551, 417, 2921, 366, 6777, 0, 5975, 1657, 17},
}
},
{
"FOXB1_FLI1_composite_CAP-SELEX_ID-1807",
15,
{
{1697, 797, 52, 6068, 6068, 6068, 4, 6068, 10, 16, 6, 14, 177, 677, 967},
{594, 82, 2615, 1028, 660, 2, 6068, 0, 19, 6068, 6068, 19, 660, 1512, 2003},
{1205, 5271, 29, 32, 16, 16, 2, 4, 9, 11, 8, 6068, 6068, 333, 1544},
{2572, 148, 6068, 116, 101, 5, 803, 1057, 6068, 8, 6, 357, 1045, 4556, 1554},
}
},
{
"HOXD10_FLI1_composite_CAP-SELEX_ID-2010",
15,
{
{1305, 2921, 14, 43, 7660, 7660, 1277, 85, 2327, 3343, 48, 7660, 7660, 7660, 4020},
{5054, 7660, 8, 11, 13, 82, 64, 1000, 5333, 137, 87, 251, 82, 419, 1198},
{1200, 138, 7660, 7660, 6, 55, 6383, 19, 295, 4317, 278, 142, 57, 143, 1032},
{102, 56, 7, 60, 64, 395, 11, 6660, 498, 72, 7660, 3363, 208, 619, 1410},
}
},
{
"TCF12_FOXD2_composite_CAP-SELEX_ID-2448",
16,
{
{343, 9, 1130, 24, 0, 1, 371, 558, 1130, 1130, 171, 1130, 1130, 1, 1130, 270},
{383, 1130, 4, 1130, 1130, 0, 2, 434, 350, 262, 386, 31, 13, 1130, 82, 324},
{289, 3, 18, 430, 9, 0, 1130, 95, 157, 7, 0, 2, 27, 0, 78, 204},
{116, 3, 9, 40, 18, 1130, 2, 573, 9, 2, 1130, 1, 8, 92, 151, 331},
}
},
{
"ATF3_SOX11_composite_CAP-SELEX_ID-1439",
14,
{
{4346, 12002, 470, 12002, 12002, 11, 122, 12002, 28, 1867, 86, 3346, 12002, 254},
{3316, 392, 12002, 379, 159, 4, 41, 34, 12002, 117, 302, 8655, 27, 4272},
{3021, 532, 908, 722, 521, 1, 12002, 83, 73, 12002, 12, 51, 64, 1491},
{1319, 769, 1690, 613, 31, 12002, 966, 31, 1074, 43, 12002, 31, 58, 5985},
}
},
{
"SOX21_ssDNA-binding_HT-SELEX_ID-0772",
13,
{
{221, 0, 1329, 1329, 3, 142, 204, 29, 1329, 0, 0, 1, 1329},
{28, 1329, 1, 16, 0, 0, 155, 342, 6, 1, 0, 0, 17},
{93, 14, 5, 8, 0, 1058, 416, 16, 7, 638, 3, 1329, 66},
{1329, 17, 4, 1, 1329, 131, 554, 943, 0, 1329, 1329, 6, 400},
}
},
{
"MEF2D_dimeric_HT-SELEX_ID-0158",
12,
{
{2120, 28, 3, 5803, 2782, 5803, 5803, 5803, 0, 5803, 339, 3206},
{109, 5803, 22, 8, 0, 4, 0, 2, 0, 0, 17, 2598},
{1933, 0, 0, 2, 2, 0, 2, 1, 0, 4, 5803, 70},
{1642, 53, 5803, 6, 3021, 778, 217, 69, 5803, 0, 5, 585},
}
},
{
"NFIC_dimeric_HT-SELEX_ID-3493",
17,
{
{398, 167, 0, 0, 0, 100, 696, 389, 443, 476, 203, 0, 0, 3, 2118, 1086, 364},
{560, 616, 0, 0, 3, 2118, 268, 705, 580, 382, 340, 0, 2118, 2118, 0, 19, 695},
{761, 65, 5, 2118, 2118, 0, 694, 492, 678, 881, 97, 2118, 13, 0, 0, 1032, 647},
{399, 2118, 2118, 0, 0, 0, 461, 531, 417, 379, 2118, 0, 0, 0, 0, 154, 412},
}
},
{
"ERF_FIGLA_composite_CAP-SELEX_ID-0864",
16,
{
{8107, 1887, 4153, 13, 33, 12269, 12269, 5798, 46, 12269, 25, 292, 22, 31, 1748, 2810},
{1852, 9034, 12269, 29, 3, 44, 456, 2446, 12269, 44, 7225, 12269, 436, 31, 2654, 3307},
{4162, 3235, 297, 12269, 12269, 24, 62, 3829, 0, 50, 5044, 6088, 189, 12269, 4055, 2723},
{2329, 394, 62, 13, 58, 19, 5547, 196, 15, 9, 126, 83, 12269, 205, 3812, 3428},
}
},
{
"NHLH1_dimeric_HT-SELEX_ID-3157",
17,
{
{823, 732, 522, 794, 1308, 397, 8, 3884, 5, 79, 10, 5, 122, 0, 310, 484, 1107},
{492, 348, 181, 1030, 2509, 485, 3878, 8, 253, 3689, 13, 3, 3709, 64, 1404, 3481, 2464},
{1764, 2690, 3417, 1162, 79, 2703, 2, 5, 3717, 341, 0, 3883, 42, 3773, 319, 146, 194},
{804, 757, 354, 896, 23, 889, 0, 6, 228, 0, 3877, 0, 330, 232, 2330, 389, 516},
}
},
{
"IRF8_dimeric_Methyl-HT-SELEX_ID-3459",
15,
{
{8225, 3249, 534, 20705, 20705, 20705, 550, 411, 367, 20705, 20705, 20705, 551, 2155, 9742},
{3074, 10889, 48, 233, 14, 46, 14209, 7365, 9, 519, 53, 72, 16306, 6651, 2513},
{5403, 2101, 20705, 179, 190, 10, 6496, 141, 20705, 126, 695, 23, 4399, 528, 5745},
{4004, 9816, 58, 84, 705, 319, 274, 13340, 4, 107, 2049, 376, 401, 14054, 2706},
}
},
{
"GCM2_HOXA13_composite_CAP-SELEX_ID-0960",
15,
{
{5476, 215, 1924, 973, 157, 0, 0, 84, 6107, 7063, 279, 6742, 7045, 6817, 3604},
{695, 122, 92, 5940, 37, 0, 0, 782, 1975, 356, 366, 345, 297, 624, 1656},
{1108, 72, 5208, 798, 7104, 7191, 7186, 140, 190, 471, 584, 953, 356, 648, 989},
{191, 7121, 39, 653, 60, 0, 0, 6984, 837, 629, 7103, 1602, 835, 726, 936},
}
},
{
"THRB_dimeric_HT-SELEX_ID-3552",
16,
{
{806, 1010, 1247, 13, 41, 18, 35, 1196, 9, 202, 2289, 356, 25, 5, 288, 465},
{509, 333, 21, 27, 10, 80, 2289, 4, 119, 29, 128, 2289, 2289, 948, 1199, 454},
{457, 1280, 1043, 2289, 2289, 192, 50, 1093, 15, 2289, 21, 10, 12, 16, 366, 545},
{518, 260, 33, 56, 429, 2289, 242, 3, 2289, 6, 24, 10, 13, 1341, 1091, 826},
}
},
{
"E2F3_TBX21_composite_CAP-SELEX_ID-1157",
17,
{
{78, 82, 22, 3, 0, 33, 33, 197, 71, 29, 0, 2, 3, 0, 18, 30, 7},
{37, 82, 15, 67, 0, 108, 71, 0, 8, 52, 0, 204, 5, 204, 84, 39, 27},
{60, 204, 204, 0, 204, 21, 204, 8, 42, 204, 204, 2, 204, 16, 120, 11, 5},
{30, 71, 22, 204, 3, 204, 110, 0, 84, 42, 3, 0, 0, 0, 8, 125, 165},
}
},
{
"OTX2_dimeric_HT-SELEX_ID-0615",
15,
{
{779, 1059, 111, 3957, 3957, 70, 36, 118, 80, 2856, 38, 185, 3957, 1362, 995},
{624, 866, 26, 13, 0, 21, 3957, 3957, 182, 1101, 67, 58, 62, 440, 1013},
{1325, 540, 19, 67, 10, 374, 223, 84, 3957, 123, 34, 38, 124, 809, 974},
{1229, 1493, 3957, 70, 0, 3957, 22, 114, 1060, 148, 3957, 3957, 432, 1347, 975},
}
},
{
"DMBX1_GABPA_composite_CAP-SELEX_ID-1612",
15,
{
{17, 9, 100, 100, 3, 61, 1, 10, 0, 0, 0, 0, 4, 20, 22},
{30, 8, 7, 3, 2, 100, 100, 1, 0, 100, 100, 4, 28, 27, 23},
{13, 4, 15, 7, 8, 14, 1, 8, 0, 0, 0, 100, 100, 12, 21},
{39, 100, 4, 2, 100, 13, 8, 100, 100, 0, 0, 24, 25, 100, 33},
}
},
{
"PAX3_dimeric_HT-SELEX_ID-0197",
10,
{
{1994, 7945, 7945, 9, 12, 2684, 7945, 0, 58, 7945},
{243, 32, 24, 101, 5267, 48, 22, 14, 97, 233},
{394, 96, 12, 17, 62, 5261, 57, 14, 42, 197},
{7945, 31, 13, 7945, 2678, 7, 31, 7945, 7945, 1061},
}
},
{
"JDP2_dimeric_HT-SELEX_ID-0379",
9,
{
{1634, 5, 0, 1634, 14, 6, 22, 1634, 22},
{19, 6, 3, 1, 1200, 0, 1634, 0, 404},
{140, 1, 1634, 2, 434, 6, 3, 0, 5},
{8, 1634, 22, 25, 13, 1634, 9, 7, 1634},
}
},
{
"BATF3_dimeric_Methyl-HT-SELEX_ID-3232",
12,
{
{1194, 5549, 32, 44, 7832, 1, 62, 77, 1096, 7832, 231, 1840},
{863, 1063, 127, 28, 0, 5145, 23, 6, 7832, 0, 2353, 3642},
{4195, 2283, 0, 7832, 17, 33, 7832, 6, 21, 128, 1086, 1071},
{1580, 239, 7832, 624, 59, 2687, 5, 7832, 7, 1, 5479, 1279},
}
},
{
"MAF_TEAD4_composite_CAP-SELEX_ID-2157",
14,
{
{1218, 513, 882, 3432, 222, 12, 3432, 961, 3432, 174, 593, 217, 253, 1556},
{658, 249, 3432, 66, 55, 3432, 25, 2471, 35, 36, 77, 3432, 3432, 267},
{1297, 283, 30, 147, 3432, 19, 899, 171, 66, 10, 80, 188, 154, 453},
{259, 3432, 195, 132, 606, 14, 45, 57, 115, 3432, 3432, 226, 638, 1156},
}
},
{
"POU4F2_ONECUT2_composite_CAP-SELEX_ID-2371",
13,
{
{214, 54, 283, 621, 621, 68, 621, 621, 5, 37, 162, 621, 4},
{136, 54, 116, 90, 59, 20, 10, 0, 1, 621, 15, 1, 6},
{137, 58, 338, 34, 24, 9, 10, 1, 4, 14, 621, 0, 1},
{134, 621, 128, 30, 91, 621, 210, 9, 621, 96, 8, 3, 621},
}
},
{
"BARHL2_dimeric_HT-SELEX_ID-0464",
16,
{
{856, 17113, 17113, 7218, 1487, 2578, 3247, 1609, 3161, 3275, 636, 17113, 17113, 7903, 1199, 2777},
{285, 89, 98, 306, 6571, 338, 4540, 5399, 5216, 6140, 163, 91, 63, 208, 7341, 282},
{130, 335, 116, 1495, 1265, 17113, 5007, 1822, 6529, 1865, 83, 139, 30, 1296, 1098, 17113},
{17113, 891, 68, 9894, 10542, 1119, 4319, 8283, 2206, 5832, 17113, 1277, 51, 9210, 9771, 1213},
}
},
{
"MYBL1_dimeric_HT-SELEX_ID-0180",
17,
{
{150, 526, 160, 372, 50, 48, 56, 865, 524, 751, 1491, 75, 122, 13, 8, 115, 689},
{32, 87, 1491, 651, 34, 24, 79, 16, 144, 0, 86, 1491, 695, 14, 115, 161, 49},
{1063, 564, 110, 443, 1491, 63, 29, 285, 278, 313, 551, 0, 643, 1491, 62, 77, 482},
{247, 314, 144, 25, 223, 1491, 1491, 325, 546, 449, 440, 52, 32, 6, 1491, 1491, 271},
}
},
{
"MGA_DLX3_composite_CAP-SELEX_ID-1012",
12,
{
{33579, 2108, 34, 0, 25, 11472, 7318, 33579, 33579, 1477, 3446, 10568},
{215, 1645, 256, 4078, 16, 5013, 267, 0, 688, 1007, 2776, 733},
{10447, 33579, 33579, 389, 33579, 1027, 6009, 1234, 219, 4664, 8988, 23011},
{1653, 691, 42, 33579, 117, 16067, 33579, 195, 10, 33579, 24592, 4366},
}
},
{
"TFEC_dimeric_HT-SELEX_ID-3117",
11,
{
{3273, 1841, 0, 7952, 0, 69, 0, 0, 7952, 17, 1850},
{4679, 2887, 7952, 0, 7952, 0, 0, 4, 411, 6900, 2828},
{2355, 2302, 3, 145, 0, 7952, 0, 7952, 143, 58, 1708},
{2725, 922, 0, 374, 210, 0, 7952, 0, 47, 1052, 1566},
}
},
{
"TFAP4_FOXD2_composite_CAP-SELEX_ID-2471",
16,
{
{391, 91, 1340, 94, 31, 23, 226, 810, 1273, 1352, 838, 1379, 1375, 22, 1265, 493},
{532, 1363, 115, 279, 1371, 14, 4, 106, 265, 414, 434, 70, 33, 1345, 113, 325},
{217, 38, 89, 1250, 36, 5, 1357, 157, 204, 29, 26, 34, 91, 26, 142, 179},
{261, 78, 105, 74, 98, 1394, 1, 512, 187, 400, 1184, 46, 45, 222, 231, 404},
}
},
{
"MYOG_dimeric_HT-SELEX_ID-3169",
12,
{
{122, 73, 4896, 17, 1852, 77, 29, 8, 7, 95, 21, 388},
{1852, 0, 424, 1852, 35, 103, 1414, 18, 7, 277, 679, 467},
{156, 1852, 346, 0, 47, 1596, 105, 0, 1852, 145, 54, 838},
{671, 0, 1852, 22, 29, 76, 304, 1852, 24, 1852, 1173, 158},
}
},
{
"GCM1_PITX1_spacing_CAP-SELEX_ID-1336",
17,
{
{21, 4, 143, 0, 18, 143, 45, 20, 27, 11, 0, 65, 26, 28, 15, 25, 0},
{0, 7, 36, 0, 20, 0, 19, 26, 32, 38, 31, 8, 7, 0, 143, 4, 4},
{143, 143, 19, 17, 26, 11, 29, 74, 56, 82, 106, 40, 7, 143, 14, 143, 143},
{4, 8, 21, 143, 143, 10, 49, 22, 27, 11, 6, 30, 143, 6, 26, 15, 2},
}
},
{
"GCM2_ELK1_composite_CAP-SELEX_ID-0955",
15,
{
{578, 115, 413, 241, 214, 27, 71, 191, 25, 71, 1269, 1269, 323, 196, 476},
{142, 105, 164, 458, 32, 0, 6, 1269, 37, 0, 47, 48, 53, 203, 110},
{328, 66, 856, 229, 1269, 1269, 1269, 154, 1269, 1269, 44, 51, 946, 109, 484},
{220, 983, 0, 341, 61, 35, 4, 64, 56, 86, 32, 297, 20, 1269, 199},
}
},
{
"POU4F3_TGIF2LX_composite_CAP-SELEX_ID-2380",
15,
{
{312, 174, 435, 6, 186, 1712, 1712, 97, 675, 1712, 330, 121, 869, 1712, 299},
{624, 834, 156, 0, 1712, 49, 137, 17, 66, 7, 16, 9, 1712, 8, 251},
{394, 79, 1712, 3, 182, 11, 18, 12, 35, 16, 270, 798, 921, 37, 365},
{383, 1712, 209, 1712, 247, 98, 313, 1712, 1037, 77, 1712, 915, 964, 10, 798},
}
},
{
"FOXI1_ELK3_composite_CAP-SELEX_ID-1837",
14,
{
{612, 202, 159, 31, 59, 1024, 218, 104, 7, 151, 9, 1024, 8, 543},
{34, 822, 1024, 54, 46, 64, 5, 6, 33, 33, 16, 79, 727, 34},
{211, 148, 31, 1024, 1024, 23, 6, 1024, 0, 152, 285, 139, 114, 209},
{168, 148, 46, 75, 89, 127, 1024, 2, 1024, 1024, 1024, 94, 298, 237},
}
},
{
"USF2_FLI1_composite_CAP-SELEX_ID-2510",
17,
{
{191, 109, 750, 12, 228, 39, 24, 750, 100, 372, 10, 15, 750, 750, 360, 149, 191},
{169, 750, 69, 750, 120, 54, 10, 65, 750, 750, 10, 20, 27, 108, 132, 358, 167},
{213, 20, 167, 91, 750, 27, 750, 154, 145, 127, 750, 750, 20, 14, 389, 208, 260},
{176, 12, 130, 394, 29, 750, 22, 71, 96, 7, 10, 2, 24, 426, 42, 392, 132},
}
},
{
"TEAD4_PITX1_spacing_CAP-SELEX_ID-1279",
17,
{
{103, 44, 231, 0, 82, 24, 18, 90, 60, 58, 61, 12, 7, 231, 231, 16, 34},
{13, 231, 5, 19, 0, 231, 159, 28, 56, 65, 70, 111, 0, 6, 9, 19, 231},
{129, 0, 16, 0, 29, 37, 1, 15, 68, 51, 82, 29, 12, 30, 15, 43, 0},
{15, 5, 2, 231, 150, 16, 72, 98, 48, 58, 19, 79, 231, 17, 1, 231, 25},
}
},
{
"IRF8_TBX21_composite_CAP-SELEX_ID-2079",
16,
{
{2597, 6361, 1942, 193, 79, 295, 792, 326, 7036, 504, 703, 648, 230, 166, 2337, 1576},
{911, 611, 1319, 463, 700, 95, 1051, 1975, 57, 3535, 132, 301, 259, 7154, 363, 1908},
{1892, 1605, 5941, 7044, 51, 7237, 470, 2094, 718, 3542, 327, 122, 316, 147, 4670, 1678},
{1885, 1291, 1938, 621, 7093, 287, 6848, 6264, 149, 468, 7020, 7074, 7139, 645, 714, 2123},
}
},
{
"SKOR1_unknown_HT-SELEX_ID-3693",
14,
{
{341, 745, 390, 290, 92, 0, 0, 1135, 1135, 17, 0, 1135, 1135, 138},
{249, 47, 199, 578, 84, 0, 0, 0, 58, 57, 31, 0, 725, 366},
{256, 94, 304, 164, 588, 950, 12, 52, 25, 63, 24, 4, 22, 381},
{288, 390, 242, 103, 547, 185, 1135, 0, 0, 1135, 1135, 0, 142, 250},
}
},
{
"IRF8_GABPA_composite_CAP-SELEX_ID-2077",
16,
{
{163, 381, 150, 76, 15, 189, 381, 322, 155, 15, 19, 381, 381, 381, 53, 50},
{106, 40, 381, 381, 10, 39, 6, 5, 40, 381, 18, 36, 12, 18, 381, 162},
{49, 87, 73, 24, 381, 381, 20, 0, 163, 19, 381, 53, 9, 8, 132, 19},
{63, 44, 17, 18, 26, 29, 9, 54, 23, 347, 7, 40, 78, 25, 49, 150},
}
},
{
"HOXB2_RFX5_spacing_CAP-SELEX_ID-1230",
15,
{
{217, 1368, 1368, 30, 153, 907, 36, 381, 129, 664, 253, 94, 1368, 1368, 11},
{56, 57, 15, 346, 277, 188, 1060, 484, 338, 168, 41, 1368, 24, 15, 1368},
{40, 281, 60, 100, 519, 461, 175, 281, 73, 500, 1368, 22, 119, 50, 17},
{1368, 230, 10, 1368, 849, 147, 98, 222, 829, 37, 18, 444, 68, 39, 69},
}
},
{
"GATA3_ELF5_composite_CAP-SELEX_ID-1856",
13,
{
{846, 553, 1616, 107, 1616, 1616, 0, 14, 1616, 1616, 581, 400, 528},
{256, 337, 4, 352, 153, 177, 9, 23, 8, 13, 194, 424, 182},
{190, 1616, 33, 110, 467, 98, 1616, 1616, 22, 18, 1616, 259, 544},
{322, 308, 132, 1616, 10, 13, 3, 15, 22, 178, 29, 1616, 363},
}
},
{
"CREB3_dimeric_HT-SELEX_ID-3201",
12,
{
{582, 1128, 1644, 440, 3961, 0, 122, 22, 263, 3961, 189, 709},
{1281, 414, 3961, 3961, 0, 3961, 30, 81, 3961, 228, 2604, 1896},
{655, 3961, 98, 161, 137, 0, 3961, 10, 145, 347, 494, 715},
{1442, 1857, 191, 334, 2, 44, 5, 3961, 64, 79, 1357, 641},
}
},
{
"GCM2_PITX1_composite_CAP-SELEX_ID-0961",
14,
{
{1421, 192, 640, 558, 459, 21, 0, 304, 423, 52, 2099, 16, 153, 2099},
{412, 273, 195, 2099, 108, 11, 9, 576, 117, 63, 458, 74, 335, 50},
{678, 291, 1459, 574, 2099, 2099, 2099, 333, 1465, 2099, 190, 30, 97, 228},
{135, 2099, 69, 460, 539, 37, 9, 887, 94, 347, 205, 2099, 2099, 325},
}
},
{
"OLIG2_RUNX2_composite_CAP-SELEX_ID-2231",
17,
{
{13, 20, 30, 0, 0, 8, 17, 14, 13, 20, 17, 2, 30, 2, 30, 0, 0},
{4, 6, 4, 30, 30, 5, 30, 2, 4, 4, 10, 30, 0, 1, 5, 4, 1},
{3, 0, 13, 7, 2, 30, 10, 4, 5, 1, 1, 0, 10, 2, 1, 2, 30},
{10, 10, 5, 9, 6, 4, 23, 10, 8, 4, 2, 2, 2, 30, 4, 30, 4},
}
},
{
"RFX5_CREM_composite_CAP-SELEX_ID-2398",
17,
{
{3, 2, 2, 10, 0, 2, 0, 3, 10, 0, 2, 2, 3, 2, 2, 3, 2},
{2, 2, 0, 3, 10, 0, 0, 10, 0, 5, 5, 5, 5, 2, 3, 7, 10},
{3, 0, 10, 2, 0, 10, 0, 0, 2, 2, 2, 0, 10, 0, 2, 10, 0},
{2, 10, 2, 10, 3, 0, 10, 2, 0, 3, 2, 3, 2, 10, 10, 5, 5},
}
},
{
"FOXO1_HOXB13_composite_CAP-SELEX_ID-1111",
14,
{
{286, 99, 151, 294, 294, 1, 294, 13, 88, 126, 3, 294, 294, 294},
{198, 52, 143, 47, 26, 294, 41, 104, 207, 6, 14, 13, 4, 44},
{294, 48, 0, 0, 41, 10, 52, 6, 16, 168, 8, 17, 0, 11},
{32, 195, 22, 15, 17, 49, 6, 190, 30, 23, 294, 145, 28, 40},
}
},
{
"HOXC11_ETV1_composite_CAP-SELEX_ID-1985",
15,
{
{61, 59, 14, 26, 251, 174, 58, 14, 50, 66, 5, 251, 251, 251, 84},
{100, 192, 10, 23, 4, 16, 12, 35, 251, 15, 26, 37, 21, 40, 38},
{80, 4, 251, 251, 7, 25, 251, 10, 26, 251, 37, 15, 23, 30, 39},
{10, 9, 17, 32, 24, 77, 3, 251, 91, 4, 251, 110, 35, 46, 90},
}
},
{
"ETV1_TEAD4_composite_CAP-SELEX_ID-1728",
14,
{
{484, 1042, 1092, 2312, 334, 1380, 88, 40, 229, 59, 2312, 2312, 1266, 196},
{607, 188, 2312, 219, 225, 56, 2312, 2312, 45, 184, 37, 469, 94, 655},
{544, 1270, 538, 406, 254, 286, 152, 8, 2312, 2312, 82, 129, 1046, 305},
{677, 254, 268, 134, 2312, 932, 26, 14, 301, 212, 61, 620, 78, 2312},
}
},
{
"MEF2D_dimeric_HT-SELEX_ID-3467",
10,
{
{30, 0, 790, 679, 1170, 265, 510, 276, 448, 0},
{1170, 1170, 99, 11, 0, 0, 0, 132, 0, 0},
{0, 0, 74, 49, 3, 6, 57, 123, 722, 1170},
{0, 54, 381, 491, 342, 1170, 660, 894, 0, 43},
}
},
{
"BARHL2_ELK3_composite_CAP-SELEX_ID-1477",
14,
{
{124, 127, 55, 84, 579, 579, 241, 25, 182, 205, 11, 69, 579, 188},
{271, 579, 69, 44, 47, 22, 161, 579, 14, 77, 9, 34, 13, 116},
{136, 59, 579, 579, 24, 13, 144, 9, 579, 42, 9, 9, 38, 183},
{47, 52, 26, 127, 74, 55, 32, 160, 57, 579, 579, 579, 58, 91},
}
},
{
"MSC_dimeric_HT-SELEX_ID-3147",
12,
{
{778, 3422, 1554, 24, 5759, 0, 5759, 0, 0, 80, 371, 1690},
{2061, 549, 3176, 5759, 0, 298, 629, 874, 33, 760, 2276, 1109},
{1239, 2336, 872, 72, 755, 609, 481, 0, 5759, 3369, 465, 2244},
{1681, 635, 156, 0, 0, 5759, 0, 5759, 43, 1550, 3483, 716},
}
},
{
"ELF4_TBX4_composite_CAP-SELEX_ID-1671",
17,
{
{77, 7, 9, 217, 217, 33, 22, 34, 55, 160, 49, 17, 23, 9, 80, 20, 113},
{140, 5, 11, 14, 14, 21, 33, 23, 15, 15, 36, 10, 35, 5, 77, 55, 24},
{53, 217, 217, 15, 27, 217, 89, 101, 113, 57, 217, 217, 42, 217, 102, 98, 104},
{19, 7, 11, 19, 34, 6, 73, 59, 33, 36, 43, 16, 217, 12, 217, 43, 28},
}
},
{
"DMRTA1_dimeric_HT-SELEX_ID-3354",
12,
{
{1860, 1773, 1096, 383, 0, 1076, 771, 2671, 2, 2671, 1392, 588},
{434, 325, 644, 563, 5, 761, 89, 4, 2671, 0, 299, 650},
{582, 649, 409, 512, 2671, 1, 0, 15, 0, 39, 587, 585},
{811, 898, 2671, 2671, 0, 1595, 2671, 0, 0, 342, 2671, 2671},
}
},
{
"HOXD10_LMX1B_composite_CAP-SELEX_ID-2012",
12,
{
{1443, 1411, 77, 7024, 7024, 136, 3105, 7024, 7024, 7024, 7024, 1682},
{964, 1401, 4929, 3249, 82, 0, 29, 5, 293, 1510, 5210, 1812},
{3211, 7024, 33, 243, 248, 0, 72, 16, 73, 880, 3644, 1176},
{1405, 1021, 7024, 98, 12, 7024, 3919, 73, 282, 1862, 8215, 2354},
}
},
{
"BARHL2_TBX21_composite_CAP-SELEX_ID-1485",
14,
{
{238, 599, 146, 8, 7, 5, 126, 64, 599, 599, 599, 139, 131, 105},
{60, 37, 156, 23, 65, 0, 302, 112, 4, 34, 86, 599, 103, 119},
{154, 92, 599, 599, 1, 599, 34, 311, 23, 16, 133, 67, 599, 205},
{148, 82, 176, 22, 599, 5, 599, 599, 31, 35, 291, 455, 164, 170},
}
},
{
"NFAT5_HOXC10_composite_CAP-SELEX_ID-2211",
14,
{
{24, 0, 24, 159, 159, 159, 44, 48, 12, 34, 73, 171, 159, 36},
{46, 0, 0, 0, 0, 2, 12, 11, 2, 21, 64, 120, 86, 30},
{12, 159, 159, 14, 0, 28, 59, 41, 0, 13, 55, 84, 70, 21},
{77, 0, 23, 4, 0, 52, 45, 159, 159, 159, 159, 159, 101, 71},
}
},
{
"PBX1_EN2_composite_CAP-SELEX_ID-2321",
12,
{
{581, 13, 581, 350, 86, 81, 32, 581, 581, 5, 49, 581},
{24, 581, 68, 51, 581, 27, 302, 99, 13, 11, 350, 38},
{142, 37, 403, 305, 113, 27, 7, 20, 10, 5, 7, 101},
{56, 166, 23, 581, 51, 581, 240, 59, 14, 581, 581, 69},
}
},
{
"VAX2_TBX20_composite_CAP-SELEX_ID-2527",
17,
{
{170, 201, 30, 23, 25, 184, 128, 636, 636, 148, 71, 144, 28, 230, 84, 342, 139},
{97, 151, 154, 193, 11, 240, 56, 4, 2, 96, 104, 270, 15, 370, 148, 121, 121},
{231, 435, 636, 17, 636, 166, 52, 28, 32, 86, 636, 74, 636, 289, 182, 295, 186},
{138, 217, 89, 636, 3, 636, 636, 55, 11, 636, 225, 636, 6, 636, 223, 184, 191},
}
},
{
"DLX1_TBX4_composite_CAP-SELEX_ID-1575",
13,
{
{216, 903, 143, 67, 90, 61, 5, 903, 903, 32, 155, 903, 322},
{189, 109, 165, 100, 83, 22, 285, 552, 1, 16, 54, 29, 92},
{301, 406, 903, 903, 272, 903, 6, 1022, 1, 10, 42, 169, 208},
{198, 232, 142, 22, 903, 18, 903, 417, 75, 903, 903, 91, 281},
}
},
{
"POU2F1_GSC2_spacing_CAP-SELEX_ID-1031",
17,
{
{2191, 2578, 2976, 7591, 165, 565, 7591, 2201, 2101, 606, 7591, 739, 962, 470, 7591, 4433, 3502},
{2161, 1278, 1729, 2201, 245, 797, 99, 1422, 1114, 1920, 47, 575, 161, 7591, 882, 1514, 996},
{1867, 2916, 7591, 407, 86, 250, 482, 1671, 2326, 370, 133, 567, 7591, 525, 1766, 1825, 1436},
{1372, 819, 2455, 800, 7591, 7591, 948, 2297, 2050, 4695, 322, 7591, 3982, 2017, 2434, 3158, 1657},
}
},
{
"VAX2_TEAD4_composite_CAP-SELEX_ID-2531",
15,
{
{1479, 1001, 5323, 6066, 730, 636, 5958, 5977, 1841, 6419, 313, 2978, 714, 980, 2801},
{2144, 2551, 2869, 1052, 437, 1205, 686, 578, 6037, 157, 181, 278, 6303, 6026, 687},
{1549, 368, 769, 277, 202, 688, 1487, 2502, 664, 600, 194, 1065, 807, 418, 957},
{1318, 3717, 1564, 1008, 6373, 6036, 1398, 579, 192, 108, 6431, 5832, 597, 2040, 2045},
}
},
{
"GSX2_TBX20_composite_CAP-SELEX_ID-1907",
13,
{
{117, 65, 49, 41, 196, 89, 494, 494, 85, 85, 159, 40, 89},
{101, 107, 260, 14, 326, 29, 0, 5, 268, 42, 147, 19, 115},
{180, 494, 15, 494, 65, 21, 14, 7, 41, 494, 42, 494, 81},
{96, 112, 494, 16, 494, 494, 14, 10, 494, 284, 494, 16, 208},
}
},
{
"POU2F3_dimeric_HT-SELEX_ID-0212",
12,
{
{792, 309, 324, 776, 1183, 158, 1183, 385, 74, 104, 1183, 664},
{150, 84, 49, 407, 33, 32, 22, 79, 26, 870, 42, 92},
{71, 67, 859, 25, 57, 23, 33, 76, 670, 61, 65, 147},
{391, 1183, 84, 49, 173, 1183, 92, 1183, 513, 313, 185, 519},
}
},
{
"DRGX_TGIF2LX_composite_CAP-SELEX_ID-1618",
13,
{
{310, 533, 125, 94, 68, 0, 1566, 1566, 1566, 121, 303, 1566, 466},
{346, 1033, 465, 10, 68, 1566, 121, 886, 326, 143, 432, 94, 374},
{514, 372, 35, 1566, 28, 4, 123, 503, 372, 133, 210, 288, 407},
{396, 245, 1566, 5, 1566, 16, 246, 560, 600, 1566, 1566, 247, 320},
}
},
{
"FOXP1_dimeric_HT-SELEX_ID-3397",
17,
{
{1514, 177, 1628, 118, 237, 1, 3449, 19, 809, 3055, 610, 1317, 1723, 1528, 1510, 1486, 1743},
{1218, 131, 2, 253, 25, 0, 64, 3202, 2012, 207, 980, 1650, 1948, 1665, 1344, 1541, 1454},
{1477, 48, 5930, 16, 1155, 1791, 2480, 824, 1505, 2006, 214, 1921, 1507, 1587, 1457, 1205, 1656},
{1720, 5930, 0, 5930, 5930, 5930, 978, 1885, 1604, 663, 4126, 1041, 752, 1149, 1618, 1698, 1077},
}
},
{
"VAX2_IRF8_composite_CAP-SELEX_ID-2524",
14,
{
{483, 110, 193, 1996, 1996, 1996, 64, 56, 1996, 1996, 124, 481, 1819, 590},
{574, 1448, 116, 231, 227, 128, 1103, 628, 868, 734, 172, 523, 104, 510},
{426, 76, 1996, 95, 339, 196, 893, 11, 283, 137, 108, 266, 176, 567},
{513, 548, 169, 218, 294, 164, 62, 1368, 280, 387, 1996, 1996, 319, 329},
}
},
{
"EVX1_ELF1_composite_CAP-SELEX_ID-1759",
13,
{
{120, 10, 29, 323, 308, 70, 13, 277, 297, 52, 64, 305, 97},
{203, 31, 43, 34, 30, 39, 89, 75, 72, 30, 81, 38, 53},
{31, 315, 325, 10, 9, 310, 11, 106, 46, 59, 57, 53, 91},
{25, 36, 31, 17, 39, 5, 292, 55, 32, 314, 309, 55, 86},
}
},
{
"CEBPE_FOXD2_composite_CAP-SELEX_ID-1520",
13,
{
{1076, 236, 264, 1208, 260, 630, 670, 2670, 2670, 2670, 201, 2670, 746},
{501, 258, 56, 43, 1792, 76, 2331, 878, 198, 833, 2670, 872, 680},
{957, 119, 149, 1463, 118, 2670, 39, 9, 56, 1102, 173, 1073, 479},
{136, 2670, 2670, 165, 878, 63, 2670, 105, 146, 1972, 767, 1130, 767},
}
},
{
"PITX3_TBX21_spacing_CAP-SELEX_ID-2739",
17,
{
{30, 37, 237, 259, 111, 56, 59, 25, 74, 86, 56, 46, 12, 105, 237, 4, 248},
{72, 76, 91, 46, 96, 245, 235, 151, 91, 73, 67, 50, 26, 228, 38, 258, 39},
{60, 30, 184, 13, 59, 32, 58, 40, 29, 22, 50, 33, 5, 44, 40, 0, 30},
{97, 239, 77, 14, 242, 51, 77, 43, 65, 78, 86, 130, 215, 27, 25, 11, 11},
}
},
{
"ELK1_FOXO1_composite_CAP-SELEX_ID-1678",
14,
{
{44, 40, 11, 13, 212, 162, 60, 19, 212, 212, 212, 28, 212, 60},
{115, 212, 9, 7, 8, 14, 23, 58, 104, 98, 94, 146, 74, 43},
{41, 9, 212, 212, 8, 1, 212, 23, 112, 92, 113, 25, 106, 37},
{13, 1, 1, 49, 21, 50, 6, 212, 100, 101, 92, 66, 156, 73},
}
},
{
"SRF_TEAD4_spacing_CAP-SELEX_ID-2746",
17,
{
{20, 44, 13, 31, 22, 18, 16, 8, 13, 1, 2, 24, 12, 34, 15, 29, 15},
{44, 12, 8, 19, 44, 44, 4, 7, 8, 44, 44, 6, 3, 2, 6, 1, 9},
{15, 16, 4, 18, 12, 15, 6, 4, 8, 3, 1, 5, 0, 4, 3, 2, 5},
{7, 8, 44, 44, 12, 16, 18, 24, 15, 5, 11, 20, 33, 11, 29, 15, 29},
}
},
{
"EOMES_TEAD4_composite_CAP-SELEX_ID-1708",
14,
{
{447, 235, 50, 16, 41, 163, 102, 499, 205, 502, 69, 179, 92, 118},
{117, 243, 116, 149, 27, 271, 194, 10, 211, 46, 31, 55, 479, 476},
{217, 412, 491, 19, 504, 135, 459, 114, 81, 50, 40, 117, 134, 92},
{211, 322, 76, 360, 35, 420, 176, 19, 12, 42, 501, 475, 112, 240},
}
},
{
"BARHL2_ETV5_composite_CAP-SELEX_ID-1482",
11,
{
{21, 76, 76, 76, 4, 0, 5, 76, 76, 32, 22},
{19, 11, 2, 33, 76, 0, 16, 30, 24, 20, 62},
{19, 23, 5, 30, 3, 76, 76, 6, 13, 76, 45},
{76, 19, 3, 14, 7, 0, 7, 27, 46, 20, 76},
}
},
{
"BARHL2_ETV4_composite_CAP-SELEX_ID-1480",
14,
{
{27, 26, 7, 14, 130, 130, 33, 7, 130, 130, 16, 25, 130, 29},
{55, 130, 10, 11, 17, 22, 20, 71, 60, 83, 17, 28, 10, 25},
{33, 19, 130, 130, 12, 23, 69, 8, 85, 47, 27, 30, 26, 46},
{14, 10, 6, 10, 17, 42, 8, 59, 38, 87, 130, 130, 24, 30},
}
},
{
"POU3F2_MEF2C_composite_CAP-SELEX_ID-2359",
10,
{
{200, 158, 146, 335, 335, 23, 38, 335, 234, 109},
{335, 335, 83, 42, 15, 0, 27, 20, 107, 146},
{177, 80, 27, 55, 4, 14, 62, 67, 335, 335},
{113, 206, 335, 50, 30, 335, 335, 157, 167, 167},
}
},
{
"BHLHA15_TEAD4_spacing_CAP-SELEX_ID-2579",
17,
{
{156, 172, 484, 110, 462, 70, 105, 33, 99, 133, 132, 116, 105, 195, 116, 500, 92},
{204, 486, 70, 144, 219, 259, 78, 137, 123, 137, 140, 146, 157, 40, 306, 44, 58},
{117, 124, 180, 203, 154, 37, 497, 182, 97, 110, 105, 106, 112, 245, 53, 76, 45},
{37, 69, 77, 468, 75, 460, 138, 161, 195, 134, 137, 146, 140, 34, 39, 75, 502},
}
},
{
"Foxg1_dimeric_HT-SELEX_ID-0441",
17,
{
{2936, 0, 2975, 2966, 2851, 4, 2968, 2992, 2114, 182, 639, 0, 3065, 3124, 3131, 0, 3063},
{26, 91, 0, 0, 0, 4104, 0, 0, 1276, 161, 0, 6, 1673, 0, 6, 4194, 6},
{529, 7, 0, 7, 0, 0, 0, 0, 3783, 132, 3925, 0, 0, 0, 0, 0, 6},
{7, 4689, 0, 0, 7, 59, 0, 924, 92, 4627, 0, 4633, 0, 0, 0, 73, 0},
}
},
{
"Sox17_ssDNA-binding_HT-SELEX_ID-0806",
15,
{
{2302, 2302, 1, 2302, 2302, 0, 1008, 617, 97, 2302, 0, 8, 3, 5, 45},
{21, 2, 2302, 0, 113, 0, 33, 253, 2302, 0, 6, 0, 0, 11, 43},
{28, 14, 1, 1, 31, 0, 183, 730, 30, 1, 664, 23, 2302, 9, 39},
{40, 3, 8, 5, 3, 2302, 1078, 702, 164, 0, 2302, 2302, 1, 2302, 2302},
}
},
{
"ZSCAN16_monomeric_HT-SELEX_ID-3762",
17,
{
{26957, 43086, 7390, 33, 4, 3, 2, 47911, 50207, 7, 49888, 18, 50284, 9, 4, 1168, 3},
{9213, 370, 4647, 1139, 0, 4, 17, 0, 6, 50286, 29, 2, 3, 2, 50281, 50287, 1173},
{10456, 4733, 30730, 26, 50282, 0, 0, 2806, 2, 0, 7, 50276, 8, 50287, 4, 0, 3},
{3664, 2389, 7524, 49240, 7, 50287, 50276, 22, 141, 4, 493, 1, 1, 1, 5, 3, 50279},
}
},
{
"ZIC3_monomeric_Methyl-HT-SELEX_ID-3843",
16,
{
{745, 32, 2059, 21, 9, 21, 2, 6, 0, 38, 1, 12, 4, 83, 0, 1088},
{606, 344, 249, 2376, 2373, 2358, 2376, 2371, 506, 0, 2374, 50, 0, 23, 0, 1227},
{591, 1849, 340, 0, 3, 2, 0, 3, 1, 2376, 0, 84, 2374, 20, 2360, 10},
{434, 497, 1, 2, 1, 7, 0, 0, 2105, 0, 0, 2310, 4, 2335, 41, 109},
}
},
{
"ZNF444_monomeric_HT-SELEX_ID-3775",
16,
{
{1572, 860, 1930, 1528, 18, 23, 15, 2, 59, 36, 6, 18, 8, 25, 15, 2219},
{3131, 6682, 576, 1176, 8507, 8520, 8523, 8521, 8501, 67, 8525, 8524, 8522, 8260, 8530, 3764},
{2104, 1062, 6411, 113, 20, 8, 0, 14, 4, 12, 0, 3, 8, 14, 3, 618},
{1721, 1297, 237, 7052, 23, 10, 26, 30, 13, 8495, 30, 15, 17, 407, 26, 1927},
}
},
{
"FOXA3_monomeric_HT-SELEX_ID-3385",
16,
{
{1096, 6375, 171, 1102, 26391, 17988, 82, 0, 27709, 27776, 27772, 3, 27773, 27434, 23842, 4337},
{14667, 15617, 7938, 49, 33, 9, 49, 167, 183, 63, 0, 26339, 20, 368, 484, 10614},
{6824, 7791, 98, 0, 2450, 120, 27714, 0, 14, 14, 9, 0, 3, 423, 542, 8652},
{5190, 350, 19784, 27283, 13, 9737, 20, 27769, 0, 0, 0, 2457, 0, 1780, 6495, 4174},
}
},
{
"ZFP41_monomeric_Methyl-HT-SELEX_ID-3727",
15,
{
{943, 35, 409, 46, 7872, 8022, 1, 4, 4, 1, 4, 112, 4240, 536, 3088},
{3542, 14, 7616, 287, 243, 1, 8019, 29, 8021, 0, 8019, 8019, 785, 6907, 2483},
{1486, 8005, 50, 42, 11, 4, 0, 4, 1, 0, 4, 4, 3441, 324, 2574},
{2051, 0, 281, 7866, 81, 2, 5, 8003, 1, 8021, 4, 3, 197, 1747, 1822},
}
},
{
"ZNF684_monomeric_Methyl-HT-SELEX_ID-3909",
17,
{
{1692, 332, 3511, 40, 3514, 179, 10, 26, 76, 2801, 22, 155, 24, 1, 756, 124, 570},
{446, 1393, 50, 3635, 122, 361, 1, 3634, 3593, 9, 3593, 3607, 3483, 3656, 320, 212, 478},
{927, 653, 257, 68, 98, 3434, 59, 60, 13, 697, 131, 15, 19, 3, 131, 52, 1433},
{590, 1843, 45, 84, 279, 115, 3653, 20, 89, 449, 108, 36, 321, 8, 3168, 3559, 1864},
}
},
{
"ZSCAN29_monomeric_Methyl-HT-SELEX_ID-3772",
17,
{
{4051, 5248, 3392, 44, 8501, 62, 16304, 4380, 8331, 62, 154, 90, 192, 21, 16310, 229, 15052},
{11375, 9629, 1598, 7202, 341, 28, 2, 1553, 7989, 16339, 6, 77, 15445, 907, 72, 15132, 35},
{791, 1141, 14782, 7, 14225, 55, 492, 14865, 46, 2, 16300, 6112, 1110, 5, 18, 221, 4971},
{1624, 4477, 1442, 9135, 455, 16302, 8, 161, 73, 135, 20, 10194, 3255, 16187, 88, 4689, 38},
}
},
{
"ZFP42_monomeric_Methyl-HT-SELEX_ID-3725",
15,
{
{7316, 2688, 6542, 407, 15021, 30, 2493, 5, 36397, 0, 20028, 0, 0, 942, 6952},
{6649, 230, 33, 34425, 553, 0, 34652, 36402, 0, 36, 15378, 68, 64, 177, 6203},
{7616, 34135, 26333, 1025, 21182, 36387, 22, 8, 9, 0, 703, 65, 4, 30823, 13617},
{14819, 487, 4694, 1527, 38, 51, 2, 4, 0, 36392, 905, 36399, 36380, 7093, 9628},
}
},
{
"BCL6B_monomeric_HT-SELEX_ID-3924",
16,
{
{7526, 8189, 7167, 407, 6316, 1679, 0, 0, 79, 39752, 1564, 0, 39224, 39588, 9430, 8400},
{10275, 12027, 468, 39542, 570, 3342, 0, 39807, 2250, 36, 6, 53, 59, 43, 9065, 7976},
{11352, 8091, 36392, 73, 13, 1190, 9, 0, 22904, 23, 39020, 39584, 790, 61, 971, 10416},
{10697, 21306, 2316, 702, 37065, 37519, 39850, 182, 16019, 146, 115, 463, 425, 527, 30115, 13059},
}
},
{
"GLI2_monomeric_Methyl-HT-SELEX_ID-3833",
15,
{
{6418, 92, 13060, 14, 0, 13408, 5, 2838, 55, 13345, 1647, 4026, 5337, 5000, 195},
{1823, 172, 926, 13515, 13516, 149, 13515, 12078, 13358, 0, 12015, 3893, 1391, 1046, 1271},
{6152, 13416, 467, 1, 1, 35, 1, 3, 0, 251, 685, 9314, 2209, 933, 12960},
{1023, 304, 1, 6, 0, 108, 0, 0, 230, 27, 812, 1310, 7557, 8088, 456},
}
},
{
"ZNF343_monomeric_HT-SELEX_ID-3900",
17,
{
{10105, 4185, 4153, 0, 19, 0, 0, 33687, 596, 3426, 18171, 878, 1177, 2191, 1464, 30490, 12611},
{24859, 37120, 151, 48708, 27, 34, 48704, 21143, 46517, 40351, 3888, 47833, 394, 1946, 34074, 16736, 14914},
{10803, 1986, 47061, 0, 0, 4, 0, 860, 2241, 9030, 15622, 237, 48313, 46961, 1258, 2040, 14645},
{2940, 9478, 489, 8, 48711, 48706, 0, 3644, 2021, 6764, 11027, 4238, 354, 1520, 13952, 3551, 6537},
}
},
{
"ZNF23_monomeric_HT-SELEX_ID-3902",
17,
{
{67, 35, 41, 93, 9, 11, 7, 2, 7, 71, 41, 480, 0, 0, 7, 56, 62},
{92, 45, 49, 7, 472, 3, 435, 0, 1, 342, 469, 0, 22, 0, 0, 7, 122},
{162, 300, 412, 158, 46, 479, 98, 478, 482, 66, 69, 30, 31, 472, 478, 338, 50},
{158, 145, 21, 261, 21, 5, 61, 0, 4, 2, 0, 5, 472, 18, 3, 95, 245},
}
},
{
"ZNF597_monomeric_Methyl-HT-SELEX_ID-3907",
14,
{
{2682, 1867, 1570, 3168, 347, 538, 9, 23388, 7, 2102, 362, 29, 1452, 5324},
{1474, 328, 22856, 5581, 36, 23228, 23391, 10, 2, 7214, 87, 85, 569, 2513},
{21786, 20433, 631, 21604, 23100, 0, 0, 13, 3, 2252, 211, 37, 22196, 8740},
{1849, 4715, 1337, 565, 966, 0, 2, 0, 23395, 14235, 23340, 23390, 1363, 6816},
}
},
{
"SCRT2_monomeric_HT-SELEX_ID-0027",
13,
{
{524, 384, 7, 1, 1135, 1151, 13, 1157, 136, 0, 3, 108, 146},
{92, 216, 26, 1421, 15, 0, 1391, 5, 5, 15, 2, 60, 297},
{469, 30, 1217, 0, 3, 0, 2, 0, 1346, 1482, 0, 1081, 561},
{91, 526, 319, 0, 1, 0, 3, 0, 0, 0, 1185, 238, 271},
}
},
{
"ZNF597_monomeric_HT-SELEX_ID-3908",
14,
{
{6300, 5211, 8177, 1640, 152, 82, 0, 32763, 46, 2100, 136, 76, 2203, 8829},
{8204, 1704, 23630, 28394, 0, 32769, 32766, 28, 72, 10574, 40, 78, 796, 5083},
{12907, 24627, 4004, 6060, 32686, 0, 0, 12, 14, 1579, 53, 43, 31198, 9358},
{5359, 9049, 2998, 60, 168, 11, 14, 6, 32758, 21229, 32726, 32765, 2415, 9501},
}
},
{
"ZNF174_monomeric_Methyl-HT-SELEX_ID-3764",
16,
{
{2988, 2335, 1923, 138, 4042, 11892, 3, 2, 13841, 1382, 0, 310, 55, 2612, 1031, 4265},
{3500, 979, 6032, 13775, 1144, 16, 0, 13850, 5, 12558, 697, 8848, 0, 7312, 12894, 4630},
{3612, 10543, 3151, 0, 9222, 3881, 0, 6, 18, 26, 205, 610, 13713, 2755, 245, 2460},
{3744, 1738, 2738, 91, 75, 0, 13821, 63, 125, 2678, 13798, 4727, 148, 1165, 703, 2489},
}
},
{
"ZNF274_monomeric_HT-SELEX_ID-3777",
16,
{
{7978, 10812, 1041, 16867, 139, 11, 30115, 1770, 71, 114, 15, 0, 5, 8629, 4050, 7599},
{7294, 4819, 9979, 23, 300, 5, 19, 2889, 20, 13338, 31181, 0, 29919, 907, 15335, 5479},
{8315, 17492, 2362, 13540, 4331, 31185, 1445, 29909, 104, 0, 6, 0, 0, 20538, 6974, 8877},
{7598, 3308, 26041, 2655, 29357, 0, 1242, 164, 31153, 27470, 8, 31180, 2991, 5406, 12410, 9231},
}
},
{
"SCRT2_monomeric_Methyl-HT-SELEX_ID-3867",
11,
{
{43930, 0, 0, 79470, 121317, 0, 121317, 9420, 0, 0, 18762},
{17015, 0, 121317, 0, 0, 121317, 0, 0, 0, 0, 3384},
{16498, 121317, 0, 41846, 0, 0, 0, 121317, 121317, 0, 80835},
{43873, 19139, 0, 0, 0, 0, 0, 0, 0, 121317, 18335},
}
},
{
"SCRT2_monomeric_HT-SELEX_ID-3868",
11,
{
{23456, 776, 0, 78846, 78846, 4, 78846, 11555, 0, 0, 15165},
{21246, 1403, 78846, 338, 0, 78846, 0, 0, 0, 0, 6256},
{10847, 78846, 0, 0, 0, 8, 6, 78846, 78846, 0, 41988},
{23296, 20185, 392, 722, 0, 3, 0, 0, 0, 78846, 15437},
}
},
{
"ESRRB_monomeric_HT-SELEX_ID-0663",
11,
{
{108, 9, 1746, 1746, 3, 1, 6, 2, 1746, 702, 692},
{373, 1746, 1, 1, 2, 4, 11, 1746, 0, 256, 328},
{75, 255, 0, 3, 1746, 1746, 8, 1, 56, 42, 189},
{1746, 7, 4, 0, 1, 3, 1746, 15, 3, 1045, 537},
}
},
{
"PAX8_monomeric_Methyl-HT-SELEX_ID-3598",
17,
{
{780, 770, 18, 584, 82, 2531, 19, 69, 9, 1988, 47, 14, 4175, 874, 69, 947, 1817},
{1251, 2085, 14, 110, 4175, 4, 4175, 6, 4175, 428, 935, 1533, 8, 1275, 2313, 24, 1433},
{720, 2090, 4175, 29, 4, 1645, 6, 4175, 1445, 112, 11, 2642, 1118, 1152, 38, 4175, 908},
{1424, 816, 412, 4175, 751, 44, 637, 2, 2, 2187, 4175, 21, 8, 874, 1862, 105, 17},
}
},
{
"ZNF524_monomeric_Methyl-HT-SELEX_ID-3752",
12,
{
{229, 72, 32, 0, 0, 560, 800, 3, 6, 0, 289, 169},
{307, 693, 5, 800, 11, 132, 0, 800, 800, 800, 219, 280},
{124, 88, 25, 0, 800, 56, 0, 0, 21, 0, 511, 145},
{141, 107, 800, 8, 0, 52, 0, 0, 0, 0, 246, 207},
}
},
{
"SPDEF_monomeric_HT-SELEX_ID-0117",
11,
{
{498, 214, 2, 21, 0, 10, 498, 77, 158, 0, 236},
{10, 284, 498, 498, 5, 0, 0, 21, 40, 81, 25},
{10, 37, 22, 0, 498, 498, 1, 7, 498, 0, 89},
{92, 13, 0, 0, 0, 0, 1, 498, 39, 498, 148},
}
},
{
"HOXA10_monomeric_HT-SELEX_ID-2930",
11,
{
{1612, 507, 0, 8263, 8263, 120, 8263, 8263, 8263, 8263, 2457},
{812, 124, 3215, 3897, 0, 0, 0, 0, 7, 620, 2706},
{4996, 8263, 9, 120, 61, 0, 0, 0, 0, 391, 1207},
{842, 71, 5047, 109, 0, 8263, 1001, 0, 0, 439, 1893},
}
},
{
"ZNF32_monomeric_Methyl-HT-SELEX_ID-3729",
15,
{
{3601, 700, 161, 1416, 10348, 10745, 199, 2318, 169, 1227, 10783, 224, 10000, 301, 711},
{2603, 5876, 27, 869, 896, 55, 9215, 5180, 5715, 69, 43, 5016, 1647, 9717, 6839},
{2882, 1476, 10762, 150, 56, 46, 466, 1724, 393, 10032, 53, 407, 364, 988, 1895},
{1683, 4103, 10, 9684, 590, 83, 3356, 1547, 4859, 704, 105, 5627, 106, 2091, 1324},
}
},
{
"CUX2_monomeric_Methyl-HT-SELEX_ID-3352",
12,
{
{2724, 579, 12786, 25238, 49, 106, 724, 25238, 345, 988, 12522, 3050},
{13917, 11776, 407, 52, 138, 25238, 20, 54, 969, 12058, 373, 3594},
{5077, 508, 25238, 835, 41, 47, 25238, 491, 161, 139, 12716, 13150},
{3520, 25238, 1954, 116, 25238, 974, 106, 111, 25238, 13180, 773, 5444},
}
},
{
"ELF4_monomeric_HT-SELEX_ID-3319",
12,
{
{692, 2231, 1698, 656, 349, 0, 5, 2231, 2231, 119, 30, 728},
{456, 386, 2231, 2231, 2231, 0, 0, 7, 0, 0, 260, 339},
{493, 368, 558, 1855, 16, 2231, 2231, 0, 0, 2231, 36, 868},
{589, 808, 856, 0, 1, 6, 0, 0, 50, 0, 2231, 296},
}
},
{
"TBX1_monomeric_HT-SELEX_ID-3710",
12,
{
{794, 7089, 11841, 1283, 0, 9, 2, 262, 30, 11841, 8967, 5241},
{1782, 2123, 74, 1245, 115, 395, 2, 1049, 369, 0, 1704, 2257},
{4849, 5539, 4784, 11841, 11841, 29, 11841, 45, 11841, 0, 2874, 3615},
{4416, 4752, 2227, 953, 27, 11841, 0, 11841, 1573, 0, 698, 728},
}
},
{
"ETV4_monomeric_HT-SELEX_ID-3304",
11,
{
{6553, 20751, 1588, 948, 0, 0, 28011, 28011, 4550, 889, 9000},
{6451, 1329, 28011, 28011, 0, 0, 0, 230, 1238, 9741, 4216},
{9581, 7260, 4211, 30, 28011, 28011, 0, 0, 28011, 2341, 10524},
{5426, 3046, 218, 0, 0, 89, 0, 9571, 0, 28011, 4271},
}
},
{
"OVOL2_monomeric_HT-SELEX_ID-3881",
13,
{
{4025, 5375, 8885, 3, 0, 0, 0, 0, 12491, 1859, 3243, 2782, 2673},
{1033, 1849, 1602, 12491, 12491, 0, 1402, 0, 13, 5644, 2607, 5865, 3144},
{4556, 4568, 450, 24, 41, 12491, 0, 9, 151, 3448, 3395, 1793, 3872},
{2877, 7116, 3607, 0, 0, 0, 12491, 12491, 0, 6848, 3246, 6626, 2802},
}
},
{
"LHX9_monomeric_HT-SELEX_ID-3049",
8,
{
{43, 0, 5021, 5021, 0, 0, 5021, 2161},
{5021, 1282, 248, 0, 0, 0, 0, 735},
{1297, 0, 0, 0, 0, 0, 5, 2859},
{0, 3739, 0, 0, 5021, 5021, 0, 290},
}
},
{
"ZNF784_monomeric_HT-SELEX_ID-3745",
11,
{
{1757, 1762, 6529, 26, 71, 206, 6529, 39, 135, 680, 1852},
{2113, 2212, 6, 6529, 4347, 229, 35, 6529, 6529, 559, 3503},
{4416, 2273, 0, 0, 77, 96, 42, 10, 555, 4783, 1428},
{554, 6529, 0, 69, 2182, 6529, 22, 124, 154, 1746, 3026},
}
},
{
"DPF1_monomeric_HT-SELEX_ID-3858",
11,
{
{613, 3266, 0, 7766, 0, 7766, 279, 116, 187, 1798, 3458},
{812, 7766, 1909, 0, 0, 0, 740, 42, 3630, 367, 2205},
{2785, 1545, 0, 9, 0, 94, 7766, 7766, 3522, 7766, 1005},
{3557, 3, 7766, 56, 7766, 0, 908, 30, 7766, 941, 1098},
}
},
{
"SPDEF_monomeric_HT-SELEX_ID-3328",
12,
{
{2857, 10888, 5387, 380, 1685, 0, 0, 10888, 1975, 4731, 320, 3183},
{2404, 643, 5501, 10888, 10888, 0, 4, 10, 456, 2040, 5395, 1740},
{3025, 1290, 2618, 849, 3, 10888, 10888, 0, 2, 10888, 197, 3450},
{2602, 4402, 555, 45, 0, 0, 268, 1, 10888, 442, 10888, 2515},
}
},
{
"FOXB1_monomeric_HT-SELEX_ID-0401",
11,
{
{2393, 5343, 1983, 1159, 180, 4891, 6841, 6841, 28, 6841, 1704},
{272, 263, 218, 54, 240, 1950, 213, 47, 2252, 0, 573},
{190, 1498, 409, 6841, 113, 75, 0, 47, 104, 157, 556},
{4448, 561, 4858, 124, 6841, 73, 381, 216, 4589, 147, 4008},
}
},
{
"RUNX3_monomeric_HT-SELEX_ID-0249",
10,
{
{4564, 8723, 8723, 0, 0, 3780, 0, 8723, 8723, 4228},
{985, 764, 196, 8723, 8723, 54, 8723, 160, 1134, 1630},
{506, 2177, 284, 0, 2, 8723, 5, 603, 2627, 1373},
{2667, 818, 22, 0, 0, 160, 1, 207, 1285, 1491},
}
},
{
"RARA_monomeric_HT-SELEX_ID-3538",
10,
{
{3602, 5194, 7313, 0, 0, 0, 0, 9820, 2524, 1666},
{2135, 665, 306, 0, 0, 0, 9820, 0, 3575, 2143},
{1809, 4626, 2507, 9820, 9820, 69, 0, 0, 1773, 4938},
{2274, 755, 0, 0, 25, 9820, 0, 0, 1948, 1073},
}
},
{
"CUX2_monomeric_HT-SELEX_ID-0068",
10,
{
{8111, 45569, 45569, 479, 74, 13767, 45569, 396, 45569, 19809},
{4573, 5067, 250, 1841, 45569, 208, 69, 278, 11730, 9534},
{4247, 23534, 540, 485, 94, 31803, 163, 66, 7587, 5056},
{45569, 12191, 345, 45569, 736, 395, 191, 45569, 12097, 11171},
}
},
{
"TEAD3_monomeric_HT-SELEX_ID-0290",
8,
{
{12530, 2524, 21444, 0, 4566, 0, 0, 21444},
{66, 18920, 0, 0, 23, 21444, 21444, 1039},
{8913, 441, 0, 0, 969, 0, 0, 8654},
{1109, 0, 0, 21444, 16878, 0, 4, 13663},
}
},
{
"NFATC3_monomeric_Methyl-HT-SELEX_ID-3677",
10,
{
{9883, 27872, 0, 0, 0, 27872, 27872, 27872, 16187, 10355},
{5773, 1171, 16158, 0, 0, 0, 0, 3259, 11685, 3606},
{6287, 12389, 0, 27872, 27872, 0, 0, 0, 6126, 2498},
{5929, 4675, 11714, 0, 0, 0, 0, 846, 5394, 11413},
}
},
{
"NR2E1_monomeric_HT-SELEX_ID-0677",
9,
{
{1118, 1118, 1118, 1118, 40, 0, 11, 1118, 1118},
{244, 89, 1, 0, 0, 58, 1118, 0, 131},
{191, 448, 101, 74, 1118, 0, 12, 0, 117},
{401, 369, 19, 5, 8, 1118, 112, 0, 247},
}
},
{
"FOXJ3_monomeric_HT-SELEX_ID-3395",
10,
{
{2046, 506, 913, 144, 4207, 4207, 4207, 0, 4207, 2037},
{174, 2903, 204, 87, 2963, 308, 0, 4207, 2, 925},
{1124, 738, 4207, 0, 0, 0, 76, 6, 56, 234},
{864, 1305, 35, 4207, 6, 277, 30, 549, 43, 1012},
}
},
{
"SOX9_monomeric_HT-SELEX_ID-3417",
10,
{
{5769, 4232, 10237, 10237, 0, 10237, 10237, 490, 4958, 2173},
{4468, 1708, 705, 0, 10237, 0, 211, 374, 1402, 2170},
{1632, 10237, 965, 0, 4, 6, 108, 48, 5279, 4665},
{1866, 2560, 480, 97, 113, 0, 189, 10237, 1517, 1229},
}
},
{
"NR2F1_monomeric_HT-SELEX_ID-0681",
8,
{
{355, 546, 0, 2, 0, 0, 1196, 507},
{105, 0, 3, 0, 0, 1196, 0, 207},
{840, 649, 1196, 1196, 19, 4, 56, 249},
{121, 8, 11, 1, 1196, 29, 0, 232},
}
},
{
"MYBL2_monomeric_HT-SELEX_ID-0183",
11,
{
{6649, 5775, 17329, 17329, 841, 601, 1, 411, 175, 11455, 6970},
{2694, 3262, 248, 527, 17329, 17329, 9, 967, 1479, 663, 4272},
{2932, 2294, 7613, 4589, 517, 0, 17329, 197, 39, 2131, 2517},
{5054, 5997, 692, 2060, 167, 468, 0, 17329, 17329, 3080, 3569},
}
},
{
"POU3F3_monomeric_HT-SELEX_ID-0218",
12,
{
{680, 276, 184, 438, 1126, 19, 1126, 1126, 578, 135, 313, 1126},
{123, 128, 49, 688, 66, 5, 27, 95, 84, 61, 151, 143},
{70, 47, 1126, 4, 28, 5, 59, 39, 43, 156, 53, 182},
{446, 1126, 106, 31, 31, 1126, 216, 320, 548, 1126, 608, 268},
}
},
{
"OSR2_monomeric_HT-SELEX_ID-3719",
10,
{
{543, 261, 57, 0, 2408, 21, 34, 68, 558, 544},
{554, 285, 2408, 201, 197, 2408, 944, 54, 806, 221},
{350, 2408, 0, 0, 130, 31, 25, 2408, 1055, 748},
{961, 60, 52, 2408, 372, 3, 1464, 55, 2408, 896},
}
},
{
"ZBTB20_monomeric_HT-SELEX_ID-3922",
12,
{
{2812, 2394, 14209, 14209, 11, 1364, 0, 14209, 1441, 8538, 275, 4188},
{2204, 5894, 643, 374, 6312, 3410, 1232, 0, 1190, 116, 3546, 3975},
{4024, 2666, 6212, 573, 588, 14209, 0, 249, 31, 5670, 8996, 3868},
{5168, 8315, 1836, 895, 7896, 290, 14209, 50, 14209, 302, 5212, 2177},
}
},
{
"LBX2_monomeric_Methyl-HT-SELEX_ID-2837",
8,
{
{576, 261, 47, 2273, 0, 124, 3684, 1855},
{3684, 56, 3684, 38, 0, 0, 77, 261},
{437, 295, 4, 3684, 0, 0, 270, 723},
{141, 3684, 608, 0, 3684, 3684, 243, 844},
}
},
{
"HOXC10_monomeric_HT-SELEX_ID-0534",
10,
{
{1414, 1133, 1237, 2362, 74, 1526, 2362, 2362, 2362, 990},
{2362, 2362, 2362, 14, 18, 54, 0, 132, 551, 626},
{1762, 308, 89, 64, 0, 0, 3, 44, 237, 181},
{613, 1142, 507, 10, 2362, 835, 77, 61, 447, 566},
}
},
{
"NKX6-1_monomeric_HT-SELEX_ID-0607",
8,
{
{403, 0, 1407, 2212, 0, 58, 2212, 1450},
{695, 573, 805, 200, 0, 45, 27, 294},
{734, 0, 0, 12, 0, 0, 132, 142},
{381, 1640, 195, 40, 2212, 2212, 17, 327},
}
},
{
"HOXA9_monomeric_Methyl-HT-SELEX_ID-2919",
10,
{
{1248, 546, 209, 958, 0, 3396, 3396, 3396, 823, 694},
{570, 768, 3396, 0, 0, 78, 26, 1032, 911, 953},
{2148, 62, 0, 3396, 0, 28, 0, 179, 706, 987},
{1, 3396, 124, 0, 3396, 2263, 233, 1035, 955, 761},
}
},
{
"NKX2-8_monomeric_HT-SELEX_ID-0603",
9,
{
{1942, 70, 8562, 14, 0, 23, 1738, 8562, 3194},
{3529, 8562, 595, 8562, 91, 3197, 2267, 908, 1964},
{2843, 0, 0, 0, 0, 0, 4286, 696, 2593},
{249, 2155, 516, 110, 8562, 8562, 271, 2158, 811},
}
},
{
"NKX2-5_monomeric_Methyl-HT-SELEX_ID-2826",
9,
{
{88, 68, 11, 20, 19, 31, 185, 432, 82},
{200, 48, 432, 0, 7, 22, 107, 3, 114},
{144, 73, 87, 432, 16, 0, 432, 12, 209},
{0, 432, 0, 0, 432, 432, 28, 50, 27},
}
},
{
"RHOXF1_monomeric_HT-SELEX_ID-0638",
9,
{
{558, 73, 1060, 26, 695, 1651, 119, 0, 65},
{553, 193, 591, 58, 248, 4, 0, 1651, 1651},
{1651, 1651, 11, 43, 203, 0, 408, 68, 82},
{198, 239, 110, 1651, 504, 85, 1243, 72, 173},
}
},
{
"LHX4_monomeric_HT-SELEX_ID-3069",
8,
{
{129, 0, 1815, 1815, 0, 0, 1815, 384},
{404, 840, 206, 0, 0, 627, 0, 724},
{756, 0, 527, 0, 0, 39, 907, 668},
{526, 1815, 0, 0, 1815, 1815, 0, 38},
}
},
{
"RHOXF1_monomeric_HT-SELEX_ID-0637",
8,
{
{3224, 2837, 5543, 10916, 0, 0, 0, 3223},
{2644, 0, 0, 0, 0, 10916, 10916, 3453},
{1855, 478, 5373, 0, 3540, 0, 0, 2117},
{3193, 10916, 1367, 0, 7376, 0, 2275, 2123},
}
},
{
"NKX2-3_monomeric_Methyl-HT-SELEX_ID-2822",
9,
{
{159, 210, 1, 38, 53, 0, 387, 628, 78},
{119, 157, 628, 25, 8, 14, 118, 192, 142},
{351, 316, 94, 628, 23, 9, 628, 29, 338},
{0, 628, 16, 0, 628, 628, 34, 231, 70},
}
},
{
"HOXD11_monomeric_HT-SELEX_ID-0546",
10,
{
{34, 61, 9, 105, 105, 8, 105, 105, 105, 105},
{6, 40, 47, 80, 8, 7, 6, 1, 3, 22},
{44, 105, 8, 11, 15, 4, 4, 6, 5, 21},
{21, 23, 58, 6, 8, 105, 38, 3, 5, 16},
}
},
{
"CDX2_monomeric_HT-SELEX_ID-2972",
9,
{
{604, 0, 2853, 2853, 0, 2853, 2853, 2853, 584},
{588, 1861, 4386, 345, 0, 581, 440, 1490, 1016},
{1358, 0, 371, 768, 0, 209, 13, 615, 658},
{303, 992, 775, 157, 2853, 1311, 1030, 976, 595},
}
},
{
"ALX4_monomeric_Methyl-HT-SELEX_ID-2992",
8,
{
{482, 1277, 192, 1470, 128, 497, 1776, 696},
{575, 210, 1776, 0, 246, 140, 65, 389},
{302, 1289, 107, 1776, 75, 235, 126, 321},
{418, 1776, 0, 0, 1776, 1776, 0, 371},
}
},
{
"Hic1_monomeric_HT-SELEX_ID-0020",
9,
{
{6337, 62, 950, 50, 88, 9008, 6140, 1220, 1610},
{719, 422, 588, 11007, 11007, 1999, 1986, 11007, 4822},
{4670, 73, 11007, 121, 31, 3, 2267, 1629, 1884},
{666, 11007, 183, 0, 68, 317, 614, 1488, 2692},
}
},
{
"SOX9_ssDNA-binding_HT-SELEX_ID-0792",
16,
{
{242, 242, 0, 242, 242, 0, 68, 0, 3, 2, 242, 0, 0, 2, 0, 2},
{0, 0, 242, 0, 0, 0, 6, 0, 8, 242, 0, 0, 0, 0, 0, 2},
{0, 4, 0, 0, 0, 0, 174, 0, 193, 0, 0, 242, 0, 242, 0, 0},
{0, 0, 0, 0, 0, 242, 4, 242, 49, 0, 0, 2, 242, 0, 242, 242},
}
},
{
"SOX10_ssDNA-binding_HT-SELEX_ID-0758",
15,
{
{786, 0, 0, 786, 786, 0, 0, 112, 0, 786, 0, 0, 0, 786, 0},
{0, 0, 786, 0, 0, 0, 0, 149, 786, 0, 0, 0, 3, 0, 0},
{0, 0, 0, 0, 0, 0, 21, 786, 0, 0, 786, 0, 786, 0, 0},
{0, 786, 3, 0, 0, 786, 786, 558, 35, 0, 10, 786, 0, 0, 786},
}
},
{
"TBX15_dimeric_HT-SELEX_ID-0262",
17,
{
{3013, 49, 0, 14, 1, 210, 49, 3033, 2868, 2412, 139, 1, 146, 2951, 1, 2996, 7},
{1, 112, 7, 117, 0, 142, 217, 0, 62, 5, 15, 0, 2496, 18, 2593, 6, 2524},
{150, 4299, 4230, 58, 4633, 18, 4195, 6, 5, 464, 185, 5, 141, 92, 2, 4, 0},
{158, 158, 6, 3788, 0, 3887, 628, 0, 453, 378, 3896, 3919, 110, 5, 0, 0, 0},
}
},
{
"SOX15_ssDNA-binding_HT-SELEX_ID-0764",
15,
{
{379, 379, 0, 379, 379, 0, 379, 231, 0, 379, 0, 0, 0, 0, 2},
{45, 0, 379, 0, 65, 0, 0, 148, 379, 0, 0, 0, 0, 9, 0},
{3, 0, 3, 0, 0, 0, 12, 28, 0, 0, 0, 0, 379, 3, 0},
{0, 0, 0, 3, 0, 379, 6, 13, 0, 0, 379, 379, 0, 379, 379},
}
},
{
"FOXI1_dimeric_HT-SELEX_ID-0416",
17,
{
{1781, 45, 378, 0, 59, 7, 2838, 6, 915, 68, 549, 2911, 2912, 2833, 19, 2767, 2422},
{113, 4, 8, 25, 0, 0, 11, 2414, 2, 80, 13, 471, 31, 0, 2439, 115, 166},
{1043, 0, 5248, 0, 1201, 859, 0, 7, 3453, 4809, 11, 0, 0, 37, 3, 5, 99},
{161, 3310, 0, 3508, 2671, 3412, 11, 49, 0, 98, 3519, 0, 8, 81, 34, 40, 265},
}
},
{
"E2F2_dimeric_HT-SELEX_ID-0073",
17,
{
{121, 137, 144, 143, 140, 43, 0, 0, 0, 0, 0, 0, 142, 145, 143, 131, 49},
{23, 1, 0, 1, 2, 0, 5, 0, 115, 0, 115, 115, 2, 0, 1, 2, 23},
{18, 22, 0, 0, 9, 22, 229, 232, 0, 235, 0, 0, 0, 0, 0, 0, 0},
{17, 7, 13, 7, 16, 159, 6, 0, 1, 0, 0, 0, 1, 3, 9, 41, 79},
}
},
{
"SOX2_ssDNA-binding_HT-SELEX_ID-0777",
17,
{
{72, 430, 430, 0, 430, 430, 0, 430, 172, 0, 430, 0, 0, 2, 2, 6, 81},
{108, 20, 6, 430, 0, 131, 0, 0, 105, 430, 0, 0, 0, 0, 8, 7, 207},
{146, 8, 0, 0, 0, 0, 0, 90, 87, 0, 0, 0, 0, 430, 3, 9, 45},
{103, 5, 1, 0, 1, 2, 430, 83, 66, 0, 0, 430, 430, 2, 430, 430, 97},
}
},
{
"E2F7_dimeric_HT-SELEX_ID-3368",
14,
{
{24681, 1769, 0, 0, 0, 71, 52, 0, 31, 68, 73737, 74755, 70192, 51128},
{13378, 0, 0, 0, 73592, 72434, 73456, 225, 73519, 73825, 0, 0, 0, 0},
{10906, 1513, 0, 0, 0, 0, 68, 73333, 0, 0, 0, 0, 0, 0},
{24585, 65328, 73569, 74083, 0, 1, 0, 40, 0, 0, 0, 0, 4004, 25224},
}
},
{
"HOXD12_ETV4_composite_CAP-SELEX_ID-0997",
16,
{
{21687, 3054, 959, 30, 38, 29910, 29910, 1235, 31, 737, 2494, 8, 29910, 29910, 29910, 15982},
{5083, 22994, 29910, 23, 15, 33, 704, 49, 63, 29910, 38, 31, 156, 0, 519, 7875},
{8222, 6916, 45, 29910, 29910, 15, 15, 29910, 168, 7, 29910, 31, 0, 8, 30, 1847},
{5689, 290, 10, 15, 30, 15, 1358, 8, 29910, 8595, 65, 29910, 10617, 58, 692, 4206},
}
},
{
"HOXD12_ETV4_composite_CAP-SELEX_ID-0996",
16,
{
{4192, 641, 531, 29, 2, 7381, 7381, 74, 22, 7381, 7381, 0, 7381, 7381, 7381, 3385},
{1481, 6789, 7381, 0, 0, 8, 0, 59, 1244, 2494, 50, 23, 148, 0, 131, 2576},
{3189, 591, 0, 7381, 7381, 0, 24, 7381, 13, 869, 737, 0, 70, 0, 0, 721},
{290, 103, 19, 0, 8, 5, 295, 29, 7381, 171, 18, 7381, 1550, 0, 101, 699},
}
},
{
"THRB_dimeric_Methyl-HT-SELEX_ID-3553",
17,
{
{240, 0, 54, 645, 5, 8, 1, 0, 475, 34, 207, 0, 0, 645, 0, 3, 0},
{24, 30, 33, 0, 645, 645, 0, 369, 0, 458, 20, 111, 0, 0, 645, 645, 0},
{263, 4, 645, 0, 19, 32, 9, 60, 168, 43, 406, 0, 645, 0, 4, 3, 0},
{118, 615, 0, 238, 16, 17, 645, 236, 5, 111, 11, 533, 16, 254, 0, 5, 645},
}
},
{
"SOX2_ssDNA-binding_HT-SELEX_ID-0776",
17,
{
{105, 352, 7, 0, 352, 352, 0, 19, 49, 34, 352, 0, 0, 0, 352, 102, 114},
{62, 17, 2, 352, 0, 0, 0, 0, 55, 98, 0, 0, 0, 0, 0, 20, 20},
{131, 56, 7, 0, 0, 0, 0, 296, 115, 0, 0, 85, 0, 352, 5, 66, 150},
{54, 17, 352, 0, 0, 0, 352, 38, 132, 220, 0, 352, 352, 0, 23, 352, 67},
}
},
{
"TGIF1_dimeric_HT-SELEX_ID-0174",
12,
{
{39, 9, 8828, 1, 8861, 14, 452, 1, 11, 45, 36, 9034},
{19, 8, 3, 13304, 5, 20, 10562, 62, 13, 24, 13485, 17},
{1, 13499, 20, 5, 22, 12673, 2520, 8, 13261, 3, 13, 32},
{13221, 4, 0, 7, 4, 963, 12, 12775, 9, 12656, 17, 33},
}
},
{
"FOXA3_dimeric_HT-SELEX_ID-3386",
17,
{
{2977, 6191, 12364, 8178, 315, 31, 12458, 20101, 20096, 5, 20083, 325, 129, 136, 9076, 500, 7883},
{6962, 286, 605, 92, 68, 2675, 7637, 31, 22, 636, 3, 20, 21, 3, 61, 15699, 2429},
{2105, 37, 5895, 886, 19859, 36, 19, 0, 14, 11, 183, 7, 13, 3268, 11027, 123, 819},
{8059, 13618, 1240, 11077, 139, 17864, 50, 54, 92, 19995, 19, 20090, 20097, 16773, 29, 3946, 8973},
}
},
{
"HNF4A_dimeric_HT-SELEX_ID-3515",
15,
{
{212, 301, 3, 2, 100, 7, 651, 651, 651, 0, 3, 0, 2, 465, 174},
{70, 7, 2, 1, 651, 651, 0, 1, 0, 0, 0, 4, 651, 5, 217},
{325, 350, 651, 17, 41, 4, 7, 2, 5, 651, 651, 24, 7, 186, 101},
{43, 7, 7, 651, 104, 15, 0, 3, 0, 1, 64, 651, 35, 9, 159},
}
},
{
"CUX2_dimeric_HT-SELEX_ID-0067",
17,
{
{106234, 268, 570, 52303, 106234, 2136, 80908, 52646, 41090, 36025, 37175, 20073, 106234, 523, 1082, 2460, 106234},
{332, 854, 106234, 709, 364, 357, 6495, 20732, 19937, 20955, 9176, 6469, 335, 934, 106234, 208, 305},
{1663, 433, 463, 53931, 454, 314, 7430, 9376, 17728, 18244, 19614, 7694, 460, 382, 902, 103775, 756},
{1438, 106234, 295, 532, 714, 106234, 11401, 23480, 27479, 31010, 40270, 71999, 1497, 106234, 12404, 309, 358},
}
},
{
"ATF4_dimeric_HT-SELEX_ID-3258",
14,
{
{6617, 2111, 18249, 3, 1, 20080, 0, 3, 4, 0, 20083, 0, 4381, 1610},
{570, 2228, 5780, 5, 3, 2, 20004, 0, 9, 20084, 2, 521, 17378, 16709},
{16674, 17381, 491, 1, 20084, 9, 1, 20085, 12, 1, 3, 5709, 2315, 569},
{1594, 4379, 0, 20083, 8, 1, 80, 0, 20080, 1, 2, 18291, 2025, 6598},
}
},
{
"VSX1_SIX6_composite_CAP-SELEX_ID-2539",
17,
{
{502, 202, 2062, 2062, 1, 12, 2062, 29, 14, 293, 925, 63, 2062, 8, 101, 2062, 462},
{530, 26, 4, 0, 3, 0, 0, 28, 2062, 1036, 402, 49, 158, 18, 2062, 258, 792},
{564, 8, 62, 9, 14, 2, 117, 2062, 137, 121, 581, 294, 27, 5, 43, 740, 294},
{466, 2062, 12, 0, 2062, 2062, 7, 3, 39, 613, 155, 2062, 10, 2062, 480, 312, 515},
}
},
{
"HOXB2_PAX1_composite_CAP-SELEX_ID-0976",
17,
{
{531, 326, 8, 150, 11, 4076, 14, 0, 17, 1072, 39, 46, 4076, 119, 3, 1621, 1811},
{1590, 2358, 6, 41, 4076, 23, 4076, 0, 3306, 1152, 1948, 4076, 1, 604, 122, 9, 1438},
{808, 1182, 4076, 0, 11, 0, 6, 4076, 764, 180, 0, 411, 897, 250, 0, 1169, 824},
{1147, 210, 45, 4076, 117, 0, 303, 0, 0, 1671, 4076, 1, 0, 4076, 4076, 1277, 2},
}
},
{
"NFKB1_dimeric_HT-SELEX_ID-0189",
13,
{
{8441, 9, 0, 4, 229, 12004, 7003, 22, 17, 497, 4, 6, 1231},
{2013, 0, 3, 0, 3, 62, 18, 1311, 9574, 9536, 9591, 9642, 1293},
{990, 19047, 19177, 19167, 19458, 821, 32, 116, 4, 1, 1, 2, 3348},
{818, 5, 2, 318, 27, 27, 6744, 14372, 130, 3, 2, 8, 9386},
}
},
{
"MLX_GABPA_spacing_CAP-SELEX_ID-2696",
17,
{
{24, 7, 196, 0, 2, 3, 3, 196, 18, 18, 1, 1, 196, 196, 39, 19, 34},
{31, 196, 1, 187, 1, 1, 2, 50, 107, 196, 1, 3, 2, 6, 9, 63, 37},
{82, 2, 9, 1, 196, 5, 196, 175, 39, 2, 196, 196, 3, 2, 196, 43, 87},
{58, 2, 1, 8, 3, 196, 4, 42, 32, 1, 2, 1, 1, 47, 4, 196, 37},
}
},
{
"NR2F1_dimeric_HT-SELEX_ID-0680",
16,
{
{3577, 4397, 100, 61, 88, 49, 8327, 5738, 4579, 6760, 28, 50, 15, 46, 8327, 3077},
{1012, 56, 90, 27, 90, 8327, 64, 790, 241, 33, 55, 37, 114, 8327, 39, 2051},
{4750, 3930, 8327, 8327, 238, 165, 479, 587, 2431, 1508, 8327, 8327, 195, 144, 573, 1332},
{734, 100, 146, 206, 8327, 472, 73, 1212, 1076, 26, 48, 164, 8327, 499, 64, 1867},
}
},
{
"FOXJ2_ELF1_composite_CAP-SELEX_ID-0918",
15,
{
{3706, 1900, 7372, 1965, 7372, 7372, 7372, 7372, 0, 35, 30, 7372, 7372, 2539, 3376},
{2394, 5471, 1155, 297, 27, 4, 35, 0, 7372, 7372, 0, 70, 11, 1257, 2725},
{3666, 2195, 692, 7372, 14, 0, 15, 8, 25, 44, 7372, 11, 14, 643, 300},
{1209, 1133, 1204, 508, 183, 11, 15, 3, 2, 19, 0, 6, 125, 2933, 971},
}
},
{
"ELK3_IRF8_composite_CAP-SELEX_ID-1697",
17,
{
{120, 39, 14, 498, 511, 511, 30, 3, 76, 504, 493, 498, 18, 32, 29, 65, 514},
{125, 378, 15, 13, 0, 3, 342, 288, 0, 25, 4, 3, 487, 510, 21, 47, 15},
{95, 35, 510, 31, 9, 2, 156, 10, 512, 50, 2, 1, 43, 4, 459, 507, 35},
{175, 118, 8, 7, 29, 12, 34, 223, 2, 1, 88, 31, 12, 44, 101, 26, 21},
}
},
{
"IRF3_trimeric_HT-SELEX_ID-3451",
17,
{
{3607, 935, 8683, 205, 120, 702, 152, 4, 2442, 5586, 1379, 902, 20385, 20053, 20638, 209, 1032},
{1013, 18797, 3896, 1299, 5, 107, 392, 20814, 9842, 6036, 10551, 1, 3, 1, 1, 20349, 16238},
{6612, 769, 5934, 20249, 15, 0, 78, 3, 10741, 5915, 9468, 20225, 3160, 12, 7, 2056, 3706},
{9615, 2343, 2333, 795, 20843, 20563, 20735, 453, 511, 3310, 2546, 1, 69, 1785, 1248, 72, 3541},
}
},
{
"NFIB_dimeric_HT-SELEX_ID-0192",
15,
{
{1368, 9, 20, 25, 2397, 70826, 25255, 24910, 21147, 12953, 37, 23, 10, 85119, 39249},
{3203, 20, 7, 10, 86272, 6211, 31902, 24137, 12519, 8963, 20, 82448, 82515, 891, 236},
{172, 875, 107243, 106838, 19, 10194, 14272, 22417, 38533, 5553, 113186, 23, 12, 33, 46497},
{91533, 96590, 12, 13, 46, 13225, 19050, 20478, 23213, 77802, 4469, 21, 15, 25, 867},
}
},
{
"HSFY1_tetrameric_HT-SELEX_ID-3429",
17,
{
{4920, 3381, 103, 780, 6, 14708, 14708, 4184, 1008, 4025, 1613, 19, 558, 3, 14708, 14708, 2534},
{1160, 447, 127, 14708, 394, 0, 69, 5735, 6324, 737, 321, 21, 14708, 920, 114, 1984, 6056},
{6061, 1920, 122, 962, 14708, 8, 304, 740, 6337, 5765, 50, 7, 379, 14708, 160, 430, 1180},
{2567, 14708, 14708, 4, 553, 25, 1651, 4049, 1040, 4182, 14708, 14708, 5, 758, 105, 3437, 4939},
}
},
{
"ZBED1_dimeric_HT-SELEX_ID-0036",
13,
{
{1153, 441, 3841, 6, 0, 127, 4, 4, 5326, 6, 5276, 118, 3123},
{2613, 22, 15, 8, 5373, 3, 5357, 4, 9, 4330, 11, 273, 270},
{591, 56, 2065, 0, 6, 5979, 0, 6013, 12, 0, 10, 635, 1876},
{711, 5321, 8, 5510, 18, 2, 110, 0, 0, 865, 144, 5055, 608},
}
},
{
"HOXB2_PAX1_composite_CAP-SELEX_ID-0977",
17,
{
{191, 109, 248, 623, 1, 24, 634, 1, 15, 1, 745, 0, 0, 0, 408, 8, 0},
{135, 224, 384, 135, 40, 283, 271, 0, 1, 744, 5, 743, 0, 738, 36, 100, 346},
{286, 184, 177, 203, 23, 117, 147, 749, 4, 0, 1, 0, 747, 100, 22, 0, 401},
{135, 230, 113, 121, 744, 714, 58, 2, 740, 35, 3, 55, 0, 0, 303, 732, 0},
}
},
{
"PAX5_FLI1_composite_CAP-SELEX_ID-2305",
17,
{
{3475, 1536, 1297, 2, 1, 7134, 5049, 2144, 10, 7134, 171, 394, 42, 2717, 242, 177, 5047},
{998, 7134, 7134, 1, 2, 12, 100, 4989, 2723, 324, 7134, 10, 7134, 1221, 2353, 3578, 88},
{1841, 1596, 45, 7134, 7134, 4, 247, 1085, 2, 835, 43, 7134, 1954, 359, 8, 3555, 2086},
{820, 333, 32, 0, 0, 32, 2085, 880, 4411, 240, 1113, 1, 8, 2836, 4781, 454, 20},
}
},
{
"POU2F1_ETV4_composite_CAP-SELEX_ID-1029",
13,
{
{1264, 25, 50, 11, 403, 1326, 355, 1326, 0, 0, 7, 1326, 448},
{5, 1326, 1326, 23, 230, 75, 0, 0, 3, 0, 1326, 26, 150},
{14, 241, 8, 1326, 1326, 48, 14, 2, 4, 1326, 0, 228, 363},
{42, 27, 3, 0, 5, 91, 1326, 0, 1326, 10, 83, 17, 365},
}
},
{
"FOXK1_unknown_HT-SELEX_ID-0423",
10,
{
{49, 47, 6, 3046, 0, 3126, 0, 3248, 3306, 133},
{3958, 34, 67, 0, 4193, 0, 3344, 15, 0, 11},
{97, 5536, 5202, 3, 0, 2, 23, 23, 6, 219},
{53, 0, 178, 0, 0, 0, 33, 40, 35, 3772},
}
},
{
"FOXI1_ELK3_composite_CAP-SELEX_ID-1836",
17,
{
{376, 258, 150, 6, 27, 624, 624, 337, 26, 274, 32, 624, 624, 624, 9, 624, 206},
{31, 366, 624, 12, 22, 2, 0, 120, 285, 5, 68, 234, 37, 15, 624, 5, 58},
{92, 70, 3, 624, 624, 2, 1, 153, 7, 350, 14, 5, 4, 21, 1, 4, 145},
{125, 26, 20, 6, 75, 50, 54, 14, 339, 5, 624, 33, 44, 2, 157, 8, 215},
}
},
{
"ARGFX_dimeric_HT-SELEX_ID-3046",
13,
{
{2016, 190, 9270, 9284, 633, 141, 631, 9339, 9343, 3, 44, 9313, 5411},
{3284, 93, 89, 247, 562, 6892, 1023, 0, 0, 8, 17, 20, 918},
{1128, 82, 202, 715, 1303, 190, 558, 44, 1, 11, 2, 70, 6303},
{5023, 9278, 162, 73, 9051, 7919, 9144, 2, 4, 9341, 9335, 63, 1926},
}
},
{
"IRF7_dimeric_HT-SELEX_ID-0151",
14,
{
{373, 97, 36, 957, 957, 957, 279, 8, 30, 957, 957, 957, 1184, 160},
{323, 957, 67, 3, 0, 2, 156, 582, 3, 16, 3, 10, 957, 153},
{71, 50, 957, 1, 0, 1, 505, 2, 957, 4, 3, 7, 1235, 31},
{191, 46, 90, 0, 1, 1, 17, 375, 7, 5, 1, 41, 301, 804},
}
},
{
"ETV2_BHLHA15_spacing_CAP-SELEX_ID-0872",
15,
{
{75, 12, 17, 0, 0, 119, 96, 63, 6, 119, 5, 119, 11, 0, 2},
{12, 80, 119, 0, 2, 0, 2, 36, 119, 2, 5, 5, 13, 2, 7},
{45, 40, 3, 119, 119, 0, 0, 18, 2, 11, 4, 6, 7, 119, 76},
{20, 5, 2, 0, 0, 2, 22, 2, 7, 10, 119, 7, 119, 18, 43},
}
},
{
"ELF1_IRF8_composite_CAP-SELEX_ID-1643",
16,
{
{1207, 563, 574, 36, 789, 1615, 1615, 546, 9, 22, 1615, 1615, 1615, 53, 272, 791},
{149, 1615, 1615, 8, 9, 0, 8, 400, 756, 16, 46, 12, 11, 1615, 509, 208},
{163, 850, 97, 1615, 1615, 5, 1, 1615, 5, 1615, 27, 11, 15, 379, 47, 324},
{96, 114, 27, 5, 3, 123, 131, 288, 859, 12, 29, 147, 36, 64, 1105, 292},
}
},
{
"MIXL1_dimeric_Methyl-HT-SELEX_ID-3022",
11,
{
{0, 4932, 4932, 0, 42, 1236, 1016, 4527, 7, 0, 4932},
{0, 0, 3, 88, 2173, 0, 4932, 0, 0, 0, 0},
{0, 0, 33, 0, 171, 3492, 0, 4932, 0, 0, 0},
{4932, 0, 2, 4845, 2547, 1440, 0, 0, 4932, 4932, 0},
}
},
{
"HOXB2_ELK1_composite_CAP-SELEX_ID-0967",
14,
{
{737, 117, 54, 8, 0, 1338, 1338, 48, 11, 539, 814, 38, 88, 1338},
{94, 1019, 1338, 0, 0, 0, 0, 24, 159, 799, 43, 48, 352, 64},
{602, 319, 6, 1338, 1338, 0, 18, 1338, 22, 195, 524, 38, 47, 161},
{130, 45, 19, 6, 7, 4, 88, 3, 1338, 163, 80, 1338, 1338, 218},
}
},
{
"DMBX1_TEAD3_spacing_CAP-SELEX_ID-2608",
15,
{
{321, 450, 166, 1334, 1, 42, 1334, 1334, 301, 1334, 3, 467, 21, 39, 589},
{517, 240, 234, 143, 12, 100, 14, 46, 1334, 5, 1, 1, 1334, 1334, 98},
{325, 1334, 1334, 22, 8, 21, 17, 84, 39, 20, 3, 74, 46, 14, 279},
{171, 125, 133, 42, 1334, 1334, 58, 186, 4, 0, 1334, 1334, 21, 345, 368},
}
},
{
"PAX1_VSX2_composite_CAP-SELEX_ID-2272",
17,
{
{1206, 272, 69, 56, 3282, 3250, 0, 218, 1663, 545, 3095, 79, 517, 83, 1398, 194, 125},
{34, 257, 3212, 423, 118, 69, 44, 100, 15, 2849, 327, 2725, 78, 2125, 479, 1069, 900},
{1580, 3256, 159, 25, 23, 24, 13, 602, 35, 39, 451, 74, 3007, 1177, 210, 66, 1743},
{489, 97, 123, 3232, 48, 46, 3304, 2967, 1596, 900, 281, 962, 121, 63, 1221, 2206, 540},
}
},
{
"IRF6_dimeric_Methyl-HT-SELEX_ID-3444",
17,
{
{8218, 19, 0, 6859, 5, 4, 890, 2697, 3098, 3924, 4877, 4248, 2722, 812, 77, 12238, 5523},
{73, 213, 7, 39, 24, 12086, 65, 3504, 2144, 1659, 2100, 1497, 2989, 5270, 21, 18, 5},
{3893, 12099, 9, 0, 5, 14, 9656, 4119, 1512, 2336, 1761, 2132, 4884, 26, 12188, 4, 47},
{119, 6, 12236, 5375, 12227, 183, 1813, 1922, 5489, 4323, 3504, 4365, 1646, 6228, 2, 4, 6719},
}
},
{
"SOX8_ssDNA-binding_HT-SELEX_ID-3419",
16,
{
{1557, 0, 1557, 1557, 378, 448, 353, 395, 292, 138, 115, 1557, 1, 1, 97, 39},
{0, 1557, 0, 74, 66, 155, 370, 415, 451, 713, 845, 116, 107, 0, 14, 1},
{0, 14, 0, 98, 117, 843, 701, 449, 413, 363, 154, 65, 63, 0, 1557, 0},
{42, 98, 1, 0, 1557, 112, 132, 298, 401, 344, 443, 370, 1557, 1557, 0, 1557},
}
},
{
"TEAD4_ERG_composite_CAP-SELEX_ID-1049",
12,
{
{1649, 217, 110, 38, 0, 1956, 1956, 1956, 0, 853, 222, 337},
{129, 1836, 1956, 6, 1, 12, 33, 5, 69, 18, 1956, 1956},
{307, 120, 0, 1956, 1956, 7, 0, 129, 33, 1102, 307, 308},
{108, 25, 6, 7, 0, 0, 0, 8, 1956, 178, 56, 600},
}
},
{
"FOXC2_TCF3_composite_CAP-SELEX_ID-1828",
16,
{
{949, 44, 3195, 44, 26, 48, 167, 1379, 1667, 1580, 3195, 3195, 3195, 7, 3195, 1147},
{762, 3195, 44, 3195, 3195, 64, 10, 415, 359, 2095, 1356, 196, 30, 2033, 96, 714},
{1263, 11, 111, 1116, 225, 7, 3195, 392, 1528, 100, 71, 52, 149, 34, 136, 531},
{220, 40, 62, 127, 70, 3195, 33, 1009, 116, 3195, 115, 131, 45, 1162, 167, 803},
}
},
{
"PBX2_HOXC10_composite_CAP-SELEX_ID-2328",
16,
{
{463, 715, 381, 574, 505, 80, 409, 1031, 0, 1031, 1031, 1031, 4, 4, 1031, 286},
{242, 680, 580, 457, 114, 282, 1031, 1, 3, 23, 1, 9, 12, 1031, 7, 144},
{90, 316, 312, 861, 526, 72, 14, 1240, 0, 1, 0, 0, 1, 2, 28, 110},
{236, 118, 451, 142, 41, 1031, 53, 2, 1031, 26, 32, 6, 1031, 12, 76, 491},
}
},
{
"HNF1B_dimeric_HT-SELEX_ID-0520",
15,
{
{8805, 10423, 544, 4263, 23811, 23811, 1699, 5518, 23811, 1079, 57, 23811, 23811, 1756, 6236},
{4400, 667, 2027, 4321, 12, 1052, 767, 7147, 43, 248, 473, 418, 1026, 23811, 6753},
{5808, 13387, 1262, 771, 352, 255, 78, 7277, 428, 1198, 4, 1994, 1371, 762, 3737},
{4797, 912, 23811, 23811, 42, 505, 23811, 3869, 728, 23811, 23811, 2299, 183, 1187, 7084},
}
},
{
"HOXC10_ONECUT1_composite_CAP-SELEX_ID-1975",
16,
{
{250, 130, 496, 766, 292, 1298, 1298, 1298, 453, 1298, 68, 12, 29, 1298, 33, 39},
{214, 437, 802, 120, 6, 63, 10, 70, 102, 16, 40, 916, 17, 12, 185, 692},
{726, 67, 164, 533, 2, 34, 8, 42, 16, 23, 14, 26, 1298, 10, 14, 50},
{108, 861, 103, 19, 1298, 628, 141, 238, 845, 25, 1298, 382, 31, 11, 1113, 606},
}
},
{
"RFX5_dimeric_HT-SELEX_ID-3664",
17,
{
{3481, 1230, 513, 7167, 12638, 1469, 341, 30070, 7332, 3174, 808, 1633, 128, 3548, 10023, 558, 577},
{16005, 449, 745, 6045, 796, 34530, 11952, 958, 7223, 5227, 22239, 0, 138, 3129, 530, 35109, 14712},
{11476, 38921, 809, 667, 34346, 2859, 2552, 7957, 10261, 29684, 9613, 38866, 135, 114, 34865, 1338, 3133},
{8463, 316, 38905, 37033, 4589, 9496, 26600, 3409, 14609, 1340, 6765, 67, 39325, 38346, 3534, 8863, 23420},
}
},
{
"PAX5_HOXC10_composite_CAP-SELEX_ID-2309",
17,
{
{923, 722, 69, 733, 139, 4628, 68, 132, 101, 684, 80, 864, 4837, 323, 1464, 4799, 4715},
{1679, 3501, 159, 786, 3704, 250, 4213, 43, 2229, 2210, 2192, 3937, 20, 461, 216, 42, 541},
{832, 1132, 4734, 113, 41, 217, 33, 4821, 2554, 1324, 42, 333, 661, 436, 59, 661, 349},
{1431, 480, 641, 4453, 1134, 130, 1498, 8, 54, 645, 2599, 98, 5, 4751, 4013, 209, 31},
}
},
{
"CLOCK_NHLH1_spacing_CAP-SELEX_ID-1308",
17,
{
{226, 221, 61, 795, 41, 158, 72, 42, 182, 76, 140, 256, 291, 16, 795, 1, 20},
{336, 23, 795, 19, 245, 795, 14, 24, 335, 242, 366, 291, 261, 795, 0, 795, 12},
{50, 573, 0, 11, 795, 288, 7, 795, 36, 308, 139, 145, 244, 0, 28, 0, 795},
{183, 156, 12, 15, 153, 107, 795, 4, 242, 169, 149, 103, 0, 0, 2, 38, 6},
}
},
{
"CUX1_NHLH1_spacing_CAP-SELEX_ID-1144",
17,
{
{168, 73, 4, 709, 23, 77, 0, 0, 54, 12, 173, 191, 200, 349, 196, 303, 709},
{362, 39, 709, 10, 6, 709, 3, 25, 580, 158, 291, 378, 375, 135, 222, 25, 0},
{131, 549, 0, 6, 709, 32, 13, 709, 27, 287, 119, 21, 78, 83, 127, 99, 1},
{49, 48, 9, 5, 14, 0, 709, 6, 48, 252, 125, 119, 56, 142, 164, 281, 38},
}
},
{
"TFAP2C_DRGX_spacing_CAP-SELEX_ID-1066",
17,
{
{108, 0, 0, 63, 141, 917, 0, 9, 0, 556, 745, 140, 1494, 1494, 58, 57, 1494},
{772, 1494, 1494, 508, 576, 148, 0, 6, 1494, 243, 166, 780, 273, 320, 171, 192, 0},
{722, 0, 0, 221, 682, 429, 1494, 1494, 795, 460, 372, 147, 469, 84, 89, 13, 151},
{64, 11, 123, 702, 94, 0, 2, 20, 37, 235, 211, 714, 138, 42, 1494, 1494, 272},
}
},
{
"HOXB13_ELK1_composite_CAP-SELEX_ID-1117",
16,
{
{78, 28, 52, 8, 7, 147, 147, 13, 3, 36, 88, 22, 147, 147, 147, 69},
{7, 105, 94, 0, 0, 0, 5, 30, 82, 59, 0, 0, 6, 1, 8, 38},
{69, 42, 0, 147, 147, 0, 14, 134, 0, 16, 43, 3, 16, 8, 11, 11},
{20, 19, 3, 0, 0, 2, 19, 0, 147, 35, 18, 147, 42, 3, 6, 28},
}
},
{
"ELF2_HOXA2_composite_CAP-SELEX_ID-1651",
15,
{
{525, 610, 404, 21, 4, 1364, 1364, 138, 28, 1364, 1364, 55, 148, 1364, 449},
{393, 1364, 1364, 2, 5, 6, 16, 172, 267, 579, 154, 42, 265, 55, 288},
{221, 607, 76, 1364, 1364, 8, 6, 1364, 14, 201, 98, 48, 116, 109, 481},
{224, 81, 8, 1, 2, 27, 74, 11, 1364, 62, 58, 1364, 1364, 209, 146},
}
},
{
"PITX1_FIGLA_spacing_CAP-SELEX_ID-1245",
16,
{
{415, 1485, 1485, 107, 159, 144, 187, 256, 450, 601, 18, 1485, 8, 5, 50, 0},
{82, 66, 0, 37, 1485, 1485, 555, 387, 278, 429, 1485, 4, 791, 1012, 55, 20},
{0, 285, 45, 537, 117, 125, 397, 194, 136, 142, 0, 3, 694, 472, 0, 1485},
{1485, 125, 19, 1485, 94, 401, 346, 648, 621, 313, 27, 33, 4, 3, 1485, 16},
}
},
{
"SMAD3_dimeric_HT-SELEX_ID-0161",
10,
{
{554, 20, 103, 9, 0, 3491, 0, 3491, 20, 3491},
{1829, 16, 29, 3491, 46, 30, 10, 199, 3491, 434},
{87, 3491, 83, 11, 31, 22, 3491, 5, 10, 316},
{1662, 18, 3491, 6, 3491, 0, 3, 56, 20, 758},
}
},
{
"NFATC4_EVX2_spacing_CAP-SELEX_ID-2712",
16,
{
{933, 255, 156, 64, 1726, 1726, 1726, 1249, 438, 21, 1726, 1726, 3, 156, 1726, 341},
{143, 546, 88, 72, 80, 40, 107, 107, 245, 644, 474, 72, 5, 129, 3, 244},
{363, 49, 1726, 1726, 66, 51, 104, 165, 428, 22, 1038, 13, 2, 104, 6, 767},
{287, 1181, 138, 139, 96, 41, 206, 205, 615, 1082, 88, 12, 1726, 1726, 35, 375},
}
},
{
"CREB3L1_dimeric_HT-SELEX_ID-3194",
12,
{
{725, 149, 359, 52, 6564, 0, 103, 71, 981, 6564, 677, 1096},
{2731, 14, 6564, 6564, 65, 6564, 0, 196, 6564, 549, 4026, 3800},
{391, 6564, 95, 11, 38, 0, 6564, 13, 978, 1210, 1352, 969},
{6564, 118, 30, 6, 0, 19, 0, 6564, 478, 334, 2538, 700},
}
},
{
"TFE3_FLI1_composite_CAP-SELEX_ID-2482",
16,
{
{121, 325, 140, 127, 1, 2, 531, 531, 531, 5, 531, 2, 116, 120, 10, 194},
{171, 104, 390, 531, 4, 8, 3, 20, 137, 531, 46, 531, 34, 158, 20, 173},
{95, 206, 119, 18, 531, 531, 3, 3, 313, 5, 72, 21, 531, 46, 531, 90},
{144, 109, 29, 13, 1, 16, 6, 73, 35, 18, 78, 54, 10, 531, 42, 73},
}
},
{
"HOXB2_ETV1_composite_CAP-SELEX_ID-0971",
11,
{
{10456, 843, 906, 0, 0, 13703, 13619, 13771, 9, 1099, 11447},
{1061, 12610, 13448, 3, 0, 18, 0, 13, 957, 879, 941},
{4453, 2267, 99, 13825, 13827, 0, 50, 508, 29, 12092, 5038},
{1795, 159, 0, 2, 80, 501, 498, 0, 13340, 3847, 1279},
}
},
{
"NFE2_dimeric_HT-SELEX_ID-3207",
11,
{
{16207, 73427, 0, 0, 73427, 1494, 0, 0, 73427, 0, 5578},
{24851, 367, 0, 0, 623, 37019, 0, 73427, 0, 29624, 26772},
{26638, 29852, 0, 73427, 0, 36408, 592, 0, 0, 268, 25059},
{5730, 0, 73427, 0, 0, 1679, 73427, 0, 0, 73427, 16017},
}
},
{
"CEBPE_GABPA_composite_CAP-SELEX_ID-1522",
17,
{
{52, 38, 22, 1, 3, 88, 88, 46, 0, 1, 46, 11, 43, 14, 56, 88, 16},
{8, 88, 88, 0, 3, 2, 6, 5, 1, 5, 4, 88, 16, 42, 32, 9, 28},
{18, 31, 4, 88, 88, 0, 5, 88, 0, 11, 88, 10, 88, 11, 10, 2, 6},
{11, 14, 2, 0, 1, 4, 27, 2, 88, 88, 14, 30, 9, 46, 4, 2, 38},
}
},
{
"POU2F1_ETV1_composite_CAP-SELEX_ID-1028",
13,
{
{1014, 266, 149, 15, 190, 1709, 349, 1709, 0, 81, 128, 1709, 533},
{227, 1709, 1709, 0, 144, 46, 12, 4, 0, 5, 1709, 107, 250},
{282, 277, 84, 1709, 1709, 25, 10, 25, 59, 1709, 73, 495, 262},
{186, 58, 0, 15, 38, 94, 1709, 1, 1709, 77, 276, 148, 663},
}
},
{
"TEF_dimeric_HT-SELEX_ID-3256",
12,
{
{2750, 5610, 0, 0, 15782, 0, 0, 0, 15782, 15782, 535, 3834},
{4671, 2351, 0, 0, 22, 13125, 0, 3583, 0, 0, 9633, 4366},
{4679, 10172, 6, 0, 3270, 0, 15782, 41, 0, 0, 2563, 4767},
{3683, 639, 15782, 15782, 0, 2657, 0, 15782, 0, 0, 6149, 2815},
}
},
{
"GCM1_ELF1_composite_CAP-SELEX_ID-0933",
15,
{
{226, 313, 278, 6, 14, 1205, 1205, 803, 42, 313, 378, 127, 0, 22, 45},
{197, 302, 927, 0, 0, 53, 56, 49, 62, 39, 1205, 20, 11, 5, 295},
{387, 533, 46, 1205, 1205, 54, 100, 403, 72, 1205, 210, 757, 1205, 1205, 226},
{395, 57, 16, 20, 73, 87, 146, 0, 1205, 3, 156, 448, 73, 21, 639},
}
},
{
"NR1I2_dimeric_Methyl-HT-SELEX_ID-3495",
17,
{
{1405, 67, 542, 3756, 3756, 0, 12, 436, 1462, 1717, 0, 407, 3756, 3756, 6, 0, 404},
{610, 1899, 63, 1524, 1693, 3756, 1260, 1619, 882, 559, 1726, 43, 2222, 1960, 3756, 1140, 1691},
{1049, 18, 3756, 224, 0, 0, 7, 826, 848, 916, 22, 3756, 166, 2, 3, 1, 685},
{692, 1857, 49, 268, 0, 2, 2496, 875, 564, 564, 2030, 13, 285, 2, 14, 2616, 976},
}
},
{
"GCM2_FOXI1_composite_CAP-SELEX_ID-0958",
13,
{
{16133, 7712, 42268, 42268, 42268, 0, 42268, 15666, 3747, 0, 22, 7494, 13024},
{3665, 2941, 9422, 1183, 222, 663, 387, 12828, 1058, 80, 237, 14818, 8816},
{26135, 2554, 855, 1314, 401, 45, 2915, 6937, 42268, 42268, 42268, 3083, 10317},
{1247, 42268, 865, 828, 71, 42268, 3, 6836, 3046, 170, 275, 16872, 10110},
}
},
{
"SPIB_FOXD2_composite_CAP-SELEX_ID-2421",
17,
{
{93, 78, 75, 41, 63, 289, 188, 6, 10, 20, 27, 75, 3, 23, 5, 218, 89},
{29, 43, 75, 30, 24, 15, 3, 5, 4, 1, 4, 1, 109, 37, 27, 2, 8},
{73, 211, 113, 289, 289, 37, 5, 289, 2, 15, 54, 214, 14, 53, 12, 19, 162},
{95, 44, 25, 30, 56, 45, 101, 1, 289, 289, 289, 4, 289, 289, 289, 71, 31},
}
},
{
"TBX4_dimeric_HT-SELEX_ID-0283",
17,
{
{7083, 2230, 41, 30, 15, 1673, 542, 7293, 3270, 5725, 3782, 2627, 855, 2207, 7258, 17, 7642},
{435, 1609, 298, 1521, 7, 2025, 1557, 331, 1618, 493, 764, 1692, 2137, 3675, 366, 8099, 30},
{1498, 9621, 11051, 113, 11099, 388, 6194, 1668, 1772, 750, 656, 2275, 522, 2363, 1505, 20, 1094},
{967, 806, 103, 10976, 10, 10138, 2044, 491, 2439, 2644, 5371, 2775, 10221, 525, 1051, 18, 15},
}
},
{
"TFAP2C_E2F8_composite_CAP-SELEX_ID-1067",
17,
{
{340, 258, 213, 202, 59, 0, 61, 103, 97, 684, 144, 24, 46, 139, 281, 1080, 386},
{397, 530, 410, 2162, 2162, 2162, 120, 2162, 660, 764, 802, 2162, 2162, 1176, 842, 616, 61},
{378, 92, 158, 134, 204, 28, 2162, 88, 615, 198, 1188, 22, 5, 327, 808, 422, 2162},
{1047, 1283, 2162, 0, 39, 5, 234, 120, 790, 516, 28, 23, 238, 521, 231, 45, 31},
}
},
{
"FOXC1_dimeric_HT-SELEX_ID-0404",
14,
{
{5830, 5978, 4832, 9518, 14437, 14440, 0, 14082, 326, 200, 1808, 13352, 294, 7841},
{2784, 1208, 2830, 7470, 115, 99, 1791, 74, 110, 102, 44, 480, 14403, 2384},
{3525, 12734, 867, 54, 118, 142, 48, 1275, 154, 230, 11094, 1774, 1460, 2791},
{6645, 218, 15996, 3153, 103, 132, 20151, 11, 20638, 20680, 10283, 3719, 6878, 4932},
}
},
{
"TBX4_IRF8_composite_CAP-SELEX_ID-2444",
17,
{
{269, 38, 21, 993, 993, 993, 95, 50, 234, 699, 413, 532, 38, 136, 475, 993, 39},
{338, 993, 2, 17, 2, 7, 993, 694, 69, 160, 232, 249, 730, 382, 324, 340, 993},
{136, 25, 993, 4, 7, 3, 279, 19, 603, 92, 153, 83, 180, 115, 122, 248, 7},
{250, 243, 12, 4, 91, 23, 13, 229, 87, 41, 195, 129, 45, 611, 71, 259, 40},
}
},
{
"HOXA10_FLI1_spacing_CAP-SELEX_ID-2658",
17,
{
{1086, 573, 494, 4, 0, 1930, 1930, 1022, 117, 518, 583, 456, 287, 199, 1112, 1930, 358},
{124, 1930, 1930, 0, 0, 14, 55, 86, 746, 369, 427, 319, 222, 62, 116, 85, 883},
{477, 620, 22, 1930, 1930, 7, 9, 908, 192, 706, 560, 521, 292, 84, 145, 54, 131},
{244, 120, 3, 4, 7, 30, 529, 13, 1185, 337, 360, 634, 1930, 1930, 1930, 40, 1047},
}
},
{
"MLX_ETV4_composite_CAP-SELEX_ID-2170",
16,
{
{360, 167, 178, 40, 49, 889, 530, 390, 86, 47, 889, 11, 62, 26, 35, 245},
{105, 630, 889, 32, 64, 55, 110, 112, 145, 889, 13, 889, 14, 43, 22, 251},
{268, 259, 85, 889, 889, 63, 54, 499, 114, 32, 53, 25, 889, 18, 889, 186},
{156, 87, 64, 48, 66, 102, 359, 61, 544, 26, 14, 72, 20, 889, 43, 207},
}
},
{
"PAX3_dimeric_HT-SELEX_ID-3591",
12,
{
{643, 445, 2218, 2218, 4, 0, 48, 2218, 5, 46, 2218, 389},
{714, 190, 17, 16, 17, 1075, 47, 25, 12, 79, 651, 445},
{413, 565, 50, 7, 0, 18, 2218, 93, 19, 50, 322, 699},
{448, 2218, 4, 0, 2218, 1143, 0, 14, 2218, 2218, 690, 685},
}
},
{
"ALX4_TBX21_composite_CAP-SELEX_ID-0822",
17,
{
{8738, 4635, 14, 25, 3, 1810, 4278, 12428, 12428, 247, 3893, 7204, 5617, 4412, 4113, 2296, 625},
{21, 1322, 206, 1503, 0, 4089, 257, 6, 97, 1637, 1602, 292, 1860, 4210, 2288, 2717, 4285},
{3689, 12428, 12428, 106, 12428, 560, 5755, 94, 831, 432, 1424, 2997, 301, 843, 3946, 2684, 46},
{1488, 695, 879, 12428, 29, 5969, 12428, 45, 56, 12428, 5510, 1934, 4649, 2963, 2082, 4731, 7472},
}
},
{
"E2F1_dimeric_HT-SELEX_ID-0750",
12,
{
{469, 437, 165, 22, 0, 0, 2, 0, 0, 568, 579, 535},
{146, 80, 24, 57, 7, 725, 0, 705, 685, 143, 46, 47},
{123, 161, 168, 758, 790, 0, 813, 6, 41, 10, 27, 83},
{413, 491, 565, 2, 0, 0, 0, 0, 16, 117, 142, 139},
}
},
{
"NR2E1_dimeric_HT-SELEX_ID-0678",
14,
{
{125, 155, 55, 0, 4, 155, 155, 53, 155, 155, 23, 5, 0, 155},
{22, 20, 9, 30, 155, 0, 25, 9, 0, 8, 4, 36, 155, 0},
{31, 38, 155, 15, 10, 9, 25, 31, 6, 21, 155, 0, 9, 17},
{13, 21, 8, 155, 17, 0, 38, 63, 26, 5, 0, 155, 29, 0},
}
},
{
"ELK3_unknown_HT-SELEX_ID-3312",
12,
{
{22, 44, 0, 0, 10, 264, 264, 264, 0, 79, 35, 152},
{124, 52, 264, 0, 6, 3, 6, 0, 44, 55, 264, 53},
{92, 21, 0, 264, 76, 8, 5, 0, 23, 264, 28, 24},
{26, 264, 5, 0, 264, 6, 0, 0, 264, 29, 34, 35},
}
},
{
"NEUROG1_dimeric_HT-SELEX_ID-3138",
10,
{
{1658, 1898, 0, 3518, 4, 3518, 0, 0, 23, 68},
{118, 876, 3518, 0, 114, 0, 86, 0, 655, 1844},
{1860, 729, 8, 63, 0, 80, 0, 3518, 907, 187},
{33, 14, 0, 0, 3518, 0, 3518, 0, 1933, 1673},
}
},
{
"ATF3_TBX4_composite_CAP-SELEX_ID-1443",
15,
{
{345, 1373, 283, 100, 138, 145, 10, 4, 1373, 20, 256, 30, 443, 1373, 61},
{165, 245, 309, 123, 294, 44, 13, 13, 3, 1373, 27, 64, 929, 25, 443},
{547, 920, 1373, 1373, 361, 1373, 5, 1018, 248, 81, 1373, 17, 95, 96, 368},
{315, 405, 271, 92, 1373, 5, 1373, 355, 20, 553, 19, 1373, 25, 32, 500},
}
},
{
"CREB1_ELF1_composite_CAP-SELEX_ID-1529",
16,
{
{13, 32, 19, 0, 37, 37, 4, 6, 6, 16, 0, 0, 37, 3, 6, 0},
{14, 37, 0, 14, 0, 8, 8, 6, 28, 6, 0, 1, 0, 37, 0, 16},
{9, 6, 37, 37, 6, 13, 37, 10, 3, 16, 4, 37, 4, 0, 37, 4},
{1, 29, 3, 4, 15, 10, 5, 37, 0, 0, 37, 2, 0, 3, 0, 17},
}
},
{
"POU2F1_SOX15_composite_CAP-SELEX_ID-1033",
13,
{
{886, 357, 173, 942, 1830, 0, 1830, 1830, 38, 1830, 1830, 1053, 1154},
{228, 332, 24, 887, 87, 0, 239, 10, 1830, 29, 5, 149, 229},
{208, 282, 1830, 37, 38, 5, 581, 4, 282, 0, 4, 75, 676},
{944, 1830, 22, 89, 108, 1830, 214, 284, 353, 32, 26, 1830, 129},
}
},
{
"USF1_dimeric_HT-SELEX_ID-3120",
11,
{
{8792, 5982, 0, 23028, 0, 0, 0, 0, 23028, 967, 5825},
{14236, 9705, 23028, 0, 23028, 0, 0, 0, 6603, 19199, 7997},
{7428, 5571, 0, 0, 0, 23028, 0, 23028, 7043, 890, 5336},
{8612, 1770, 0, 0, 0, 0, 23028, 0, 3506, 3828, 3870},
}
},
{
"PAX1_MSX2_composite_CAP-SELEX_ID-2264",
16,
{
{113, 131, 280, 71, 1123, 40, 150, 48, 194, 66, 748, 1123, 25, 29, 1123, 438},
{543, 96, 171, 1123, 4, 878, 35, 780, 487, 618, 375, 18, 66, 51, 10, 337},
{238, 1123, 48, 30, 37, 19, 1123, 343, 170, 5, 67, 106, 45, 22, 362, 332},
{230, 564, 1123, 353, 34, 245, 10, 34, 273, 506, 41, 14, 1123, 1123, 385, 16},
}
},
{
"FOXC2_dimeric_HT-SELEX_ID-0407",
11,
{
{5819, 2704, 12889, 12889, 12889, 83, 12889, 12889, 12889, 1180, 12889},
{1413, 1991, 1385, 471, 47, 4849, 184, 218, 195, 12889, 590},
{7070, 207, 147, 258, 892, 24, 46, 120, 398, 609, 740},
{1727, 12889, 127, 272, 78, 8040, 38, 324, 888, 3364, 777},
}
},
{
"TCF21_dimeric_HT-SELEX_ID-3144",
12,
{
{7, 295, 295, 0, 295, 0, 20, 7, 0, 19, 27, 144},
{148, 64, 35, 295, 0, 4, 295, 18, 3, 104, 99, 39},
{85, 72, 58, 0, 0, 295, 16, 0, 295, 82, 36, 75},
{54, 3, 0, 0, 0, 17, 2, 295, 3, 191, 196, 37},
}
},
{
"NR1I2_dimeric_HT-SELEX_ID-1404",
14,
{
{122, 3, 4, 4, 8, 138, 38, 32, 27, 124, 0, 0, 16, 0},
{0, 0, 5, 16, 183, 0, 48, 63, 53, 4, 0, 0, 31, 183},
{61, 183, 58, 49, 0, 45, 28, 28, 92, 59, 183, 57, 47, 1},
{6, 0, 183, 183, 27, 0, 69, 60, 11, 9, 7, 183, 183, 19},
}
},
{
"GBX2_dimeric_HT-SELEX_ID-0504",
14,
{
{225, 4062, 4146, 415, 549, 1178, 1395, 390, 200, 4154, 4245, 142, 1244, 4309},
{584, 110, 90, 443, 263, 112, 1302, 2943, 4747, 456, 598, 355, 138, 23},
{37, 234, 261, 862, 645, 4797, 2737, 1604, 268, 402, 454, 121, 141, 307},
{5645, 1771, 101, 5871, 5723, 108, 350, 1239, 1462, 418, 304, 5780, 5484, 223},
}
},
{
"CREM_ELF2_composite_CAP-SELEX_ID-1558",
15,
{
{140, 310, 110, 89, 1084, 873, 355, 2, 42, 1084, 21, 100, 128, 633, 559},
{495, 1084, 87, 145, 166, 85, 45, 14, 35, 45, 1084, 18, 229, 451, 137},
{405, 156, 1084, 1084, 164, 31, 728, 6, 1084, 51, 38, 1084, 55, 158, 204},
{44, 140, 91, 125, 212, 211, 4, 1084, 109, 38, 74, 22, 1084, 108, 183},
}
},
{
"HOXD12_EOMES_composite_CAP-SELEX_ID-0993",
14,
{
{850, 2452, 5101, 225, 7120, 575, 2961, 28, 2000, 3419, 87, 4493, 7920, 7443},
{546, 5343, 922, 8054, 132, 7619, 6937, 1779, 7565, 517, 92, 295, 0, 1321},
{306, 1129, 2348, 71, 1542, 1359, 2224, 256, 822, 4150, 36, 78, 216, 463},
{7794, 711, 547, 150, 310, 9, 328, 7421, 323, 428, 8060, 3591, 385, 1657},
}
},
{
"MLX_ETV4_composite_CAP-SELEX_ID-2169",
15,
{
{400, 157, 146, 25, 48, 843, 534, 257, 11, 843, 31, 58, 34, 51, 242},
{85, 575, 843, 29, 44, 45, 60, 151, 843, 19, 843, 35, 67, 46, 235},
{213, 267, 73, 843, 843, 58, 45, 585, 26, 100, 50, 843, 44, 843, 194},
{145, 84, 61, 43, 70, 76, 309, 59, 66, 34, 56, 19, 843, 74, 173},
}
},
{
"POU2F1_FOXO6_spacing_CAP-SELEX_ID-1246",
17,
{
{66, 417, 648, 4, 648, 20, 0, 16, 482, 252, 272, 351, 130, 211, 65, 114, 268},
{21, 231, 28, 2, 0, 5, 0, 648, 18, 109, 44, 51, 259, 101, 254, 248, 65},
{582, 0, 9, 19, 10, 4, 469, 35, 12, 67, 233, 71, 167, 58, 92, 194, 172},
{55, 14, 186, 648, 0, 648, 179, 59, 136, 219, 99, 176, 92, 278, 238, 92, 144},
}
},
{
"ETV2_FOXO6_composite_CAP-SELEX_ID-0886",
13,
{
{2389, 595, 267, 1, 4, 3841, 1424, 133, 206, 628, 595, 1821, 158},
{327, 3841, 3841, 9, 1, 20, 51, 3, 572, 336, 194, 699, 1575},
{1453, 743, 60, 3841, 3841, 0, 14, 3841, 197, 785, 1826, 638, 818},
{731, 358, 0, 8, 96, 173, 3841, 106, 3841, 3841, 2016, 2020, 1290},
}
},
{
"MAF_dimeric_HT-SELEX_ID-3271",
14,
{
{1352, 284, 0, 466, 81, 121, 3960, 335, 1413, 1225, 1475, 1160, 132, 3115},
{657, 578, 4, 3960, 72, 5, 33, 3960, 284, 1176, 346, 71, 3960, 174},
{644, 47, 3960, 37, 11, 3960, 37, 593, 1133, 466, 603, 3960, 75, 845},
{1307, 3383, 14, 73, 3960, 436, 49, 984, 1131, 1094, 1537, 503, 430, 420},
}
},
{
"VSX2_SOX11_spacing_CAP-SELEX_ID-2757",
17,
{
{344, 282, 1352, 1352, 73, 383, 660, 339, 369, 618, 542, 1352, 24, 1352, 1352, 696, 450},
{381, 256, 46, 10, 72, 198, 90, 306, 309, 158, 253, 22, 1352, 16, 74, 114, 47},
{337, 81, 92, 22, 141, 540, 691, 547, 302, 364, 376, 35, 115, 20, 29, 37, 901},
{290, 1352, 79, 18, 1352, 1352, 51, 159, 372, 211, 181, 33, 138, 20, 42, 656, 76},
}
},
{
"MYF6_dimeric_Methyl-HT-SELEX_ID-3172",
12,
{
{1337, 325, 3067, 7, 5161, 49, 100, 36, 9, 2049, 73, 1312},
{5161, 6, 782, 5161, 0, 1247, 2852, 9, 7, 653, 2012, 1199},
{1096, 5161, 155, 14, 5, 3255, 1764, 0, 5161, 1418, 183, 2064},
{3608, 0, 5161, 0, 0, 610, 445, 5161, 7, 5161, 3149, 585},
}
},
{
"TFAP4_FOXD2_composite_CAP-SELEX_ID-2472",
16,
{
{730, 226, 2447, 217, 86, 61, 630, 1481, 1681, 856, 2437, 2533, 2532, 85, 2396, 895},
{935, 2533, 291, 540, 2539, 45, 17, 195, 221, 859, 472, 239, 96, 2523, 196, 656},
{363, 128, 271, 2319, 87, 14, 2466, 299, 866, 48, 92, 83, 201, 80, 281, 339},
{590, 174, 262, 168, 238, 2608, 17, 979, 309, 1621, 675, 215, 132, 331, 393, 727},
}
},
{
"GSX1_PAX2_composite_CAP-SELEX_ID-1897",
17,
{
{89, 276, 539, 22, 44, 544, 9, 97, 73, 562, 25, 75, 4, 178, 46, 36, 538},
{247, 279, 99, 49, 119, 202, 14, 57, 502, 85, 559, 4, 402, 72, 187, 284, 26},
{83, 64, 100, 32, 27, 76, 578, 48, 79, 50, 8, 564, 181, 67, 3, 280, 330},
{310, 99, 62, 574, 562, 58, 21, 522, 266, 63, 99, 2, 3, 268, 386, 85, 2},
}
},
{
"SHOX_TEAD4_composite_CAP-SELEX_ID-2411",
13,
{
{68, 446, 446, 22, 22, 446, 446, 184, 446, 4, 231, 15, 32},
{221, 122, 87, 30, 67, 59, 7, 446, 1, 0, 4, 446, 446},
{65, 122, 51, 15, 21, 35, 63, 23, 20, 0, 39, 31, 13},
{225, 96, 63, 446, 446, 73, 44, 5, 0, 446, 446, 22, 167},
}
},
{
"POU2F1_TBX21_composite_CAP-SELEX_ID-1037",
13,
{
{2935, 907, 5629, 216, 299, 103, 5629, 216, 246, 309, 1104, 1499, 5629},
{286, 964, 0, 0, 5, 5629, 135, 753, 1689, 0, 2588, 824, 422},
{655, 196, 0, 272, 2762, 59, 671, 5629, 46, 5629, 488, 1104, 1252},
{1753, 5629, 0, 5629, 2867, 682, 381, 446, 3940, 84, 5629, 2203, 1048},
}
},
{
"IRF2_dimeric_Methyl-HT-SELEX_ID-3442",
12,
{
{1344, 922, 8263, 8174, 8526, 1140, 407, 921, 7922, 8153, 8208, 620},
{4790, 381, 197, 39, 0, 2745, 4118, 0, 370, 45, 116, 4004},
{1312, 8157, 685, 162, 37, 5371, 736, 8244, 969, 245, 459, 4211},
{2926, 284, 131, 1186, 276, 349, 4030, 0, 223, 1081, 572, 583},
}
},
{
"TEAD4_SOX15_spacing_CAP-SELEX_ID-1380",
17,
{
{98, 237, 0, 237, 237, 88, 88, 40, 103, 94, 88, 49, 0, 237, 237, 4, 12},
{22, 28, 237, 17, 10, 7, 19, 75, 44, 47, 61, 5, 31, 61, 7, 5, 30},
{80, 4, 22, 39, 0, 37, 148, 103, 61, 61, 21, 131, 237, 14, 0, 9, 237},
{36, 64, 15, 0, 2, 237, 49, 19, 29, 34, 67, 52, 31, 51, 27, 237, 70},
}
},
{
"TEAD4_HOXA13_composite_CAP-SELEX_ID-1055",
14,
{
{157, 47, 342, 517, 6, 4, 21, 101, 102, 215, 6, 517, 517, 517},
{31, 55, 35, 6, 50, 26, 418, 139, 256, 8, 25, 9, 19, 65},
{517, 517, 11, 25, 16, 517, 20, 61, 42, 302, 19, 25, 17, 35},
{51, 79, 175, 27, 517, 174, 59, 217, 117, 61, 517, 197, 35, 55},
}
},
{
"DMRTC2_dimeric_HT-SELEX_ID-3358",
12,
{
{654, 643, 185, 48, 0, 459, 100, 873, 0, 873, 242, 142},
{102, 60, 78, 90, 12, 267, 80, 6, 873, 0, 165, 141},
{83, 107, 36, 134, 873, 1, 7, 0, 2, 40, 80, 153},
{219, 230, 873, 873, 0, 147, 873, 5, 0, 73, 873, 437},
}
},
{
"POU4F3_SOX11_composite_CAP-SELEX_ID-2378",
15,
{
{814, 172, 553, 1507, 1235, 127, 1507, 1507, 1507, 36, 1507, 1507, 334, 494, 468},
{201, 147, 350, 295, 80, 71, 101, 162, 45, 1507, 102, 21, 138, 121, 439},
{217, 165, 336, 85, 40, 109, 319, 170, 74, 127, 25, 13, 22, 1014, 465},
{276, 1507, 269, 151, 273, 1507, 709, 77, 106, 221, 25, 43, 1507, 148, 136},
}
},
{
"ELF2_HOXA2_composite_CAP-SELEX_ID-1652",
15,
{
{91, 107, 611, 611, 219, 81, 243, 240, 4, 10, 611, 611, 124, 58, 231},
{210, 134, 113, 31, 23, 124, 90, 611, 6, 21, 9, 30, 71, 213, 113},
{162, 57, 235, 49, 44, 99, 368, 69, 611, 611, 5, 8, 487, 57, 166},
{148, 611, 128, 49, 611, 611, 1, 4, 3, 8, 44, 119, 17, 611, 101},
}
},
{
"FOXD3_dimeric_HT-SELEX_ID-0411",
14,
{
{4276, 5016, 4647, 4315, 10402, 10566, 0, 8236, 250, 213, 712, 7971, 427, 4269},
{1863, 1975, 3071, 348, 113, 242, 4338, 147, 81, 193, 178, 275, 8748, 1586},
{2301, 6477, 237, 113, 251, 156, 124, 3381, 340, 269, 5114, 1895, 1220, 1790},
{3647, 282, 4828, 6285, 303, 508, 8807, 24, 12298, 12276, 7958, 1357, 4169, 4357},
}
},
{
"PBX4_HOXA10_composite_CAP-SELEX_ID-1024",
15,
{
{161, 91, 70, 265, 41, 405, 413, 418, 10, 29, 374, 367, 53, 45, 372},
{212, 163, 207, 22, 22, 64, 83, 29, 0, 419, 108, 175, 57, 400, 84},
{146, 23, 76, 143, 8, 31, 0, 17, 0, 0, 20, 47, 24, 49, 114},
{128, 145, 69, 8, 390, 42, 33, 1, 418, 0, 58, 71, 385, 38, 53},
}
},
{
"HOXB2_SOX15_spacing_CAP-SELEX_ID-1348",
16,
{
{154, 0, 154, 154, 34, 75, 65, 71, 47, 8, 23, 97, 154, 0, 25, 154},
{13, 154, 0, 8, 6, 0, 59, 38, 58, 49, 89, 57, 8, 1, 66, 27},
{15, 15, 2, 14, 6, 79, 95, 25, 15, 70, 29, 9, 14, 5, 22, 16},
{27, 18, 0, 36, 120, 25, 21, 20, 34, 27, 65, 0, 1, 154, 154, 9},
}
},
{
"FLI1_HOXA2_composite_CAP-SELEX_ID-1793",
16,
{
{233, 736, 210, 206, 62, 76, 861, 657, 178, 8, 805, 843, 59, 60, 849, 262},
{162, 135, 723, 808, 26, 54, 81, 25, 91, 183, 374, 76, 55, 148, 49, 120},
{314, 317, 257, 109, 863, 857, 31, 34, 827, 43, 127, 133, 70, 90, 47, 338},
{156, 342, 94, 62, 9, 59, 74, 203, 24, 810, 47, 57, 851, 813, 123, 145},
}
},
{
"HSFY2_tetrameric_HT-SELEX_ID-0144",
15,
{
{102, 58, 42, 1, 266, 266, 92, 70, 106, 124, 18, 43, 0, 266, 266},
{40, 7, 266, 25, 18, 17, 80, 106, 32, 32, 14, 266, 57, 25, 36},
{32, 15, 26, 266, 2, 11, 35, 62, 112, 26, 5, 14, 266, 8, 29},
{266, 266, 2, 50, 9, 83, 59, 27, 15, 266, 266, 1, 59, 18, 88},
}
},
{
"HOXD13_TBX4_composite_CAP-SELEX_ID-2042",
16,
{
{130, 95, 44, 420, 667, 31, 177, 667, 28, 22, 27, 44, 119, 62, 409, 125},
{75, 50, 21, 62, 42, 410, 32, 4, 60, 74, 55, 16, 99, 155, 68, 152},
{183, 91, 38, 64, 62, 11, 667, 118, 667, 667, 23, 667, 59, 207, 257, 157},
{279, 667, 667, 667, 35, 257, 203, 15, 99, 24, 667, 39, 389, 243, 101, 233},
}
},
{
"MAFK_dimeric_HT-SELEX_ID-0385",
12,
{
{10500, 12120, 12304, 10771, 7600, 1313, 0, 1603, 196, 98, 26145, 1446},
{4127, 1948, 1354, 1955, 4235, 5170, 0, 26145, 96, 0, 326, 12446},
{5421, 4101, 2156, 1925, 5688, 1, 26145, 101, 0, 26145, 0, 7630},
{6097, 7977, 10331, 11494, 8622, 26145, 0, 0, 26145, 2805, 354, 4623},
}
},
{
"ETV4_GCM1_composite_CAP-SELEX_ID-1740",
15,
{
{218, 770, 277, 644, 239, 162, 63, 18, 133, 48, 37, 1423, 916, 335, 173},
{283, 210, 270, 174, 600, 66, 13, 68, 1423, 25, 47, 121, 157, 152, 356},
{669, 653, 497, 1423, 363, 1423, 1423, 1423, 131, 1423, 1423, 230, 221, 1423, 422},
{252, 109, 1423, 37, 222, 134, 26, 5, 150, 36, 65, 162, 507, 93, 471},
}
},
{
"HOXC11_FLI1_composite_CAP-SELEX_ID-1988",
17,
{
{222, 537, 102, 442, 377, 70, 40, 15, 305, 463, 376, 404, 89, 122, 466, 31, 858},
{321, 182, 491, 145, 80, 944, 948, 9, 151, 71, 56, 355, 185, 935, 26, 27, 49},
{139, 374, 141, 206, 159, 63, 11, 929, 750, 59, 93, 488, 68, 49, 889, 36, 49},
{269, 138, 422, 849, 901, 3, 6, 98, 518, 466, 426, 36, 923, 123, 44, 951, 701},
}
},
{
"BARHL2_ELK3_composite_CAP-SELEX_ID-1478",
13,
{
{188, 136, 777, 777, 777, 18, 0, 4, 777, 777, 366, 143, 318},
{157, 101, 46, 27, 705, 777, 0, 15, 12, 73, 189, 320, 182},
{141, 165, 76, 42, 182, 11, 777, 777, 18, 9, 777, 139, 120},
{290, 777, 127, 76, 124, 6, 7, 10, 141, 204, 86, 777, 158},
}
},
{
"CREB3L4_dimeric_HT-SELEX_ID-3205",
12,
{
{229, 504, 0, 35, 1293, 0, 81, 16, 176, 1293, 116, 234},
{224, 221, 138, 265, 27, 1293, 3, 100, 1293, 35, 748, 582},
{570, 790, 48, 1293, 83, 6, 1293, 36, 227, 153, 282, 265},
{270, 75, 1293, 258, 39, 43, 0, 1293, 59, 40, 546, 212},
}
},
{
"POU2F1_dimeric_HT-SELEX_ID-0208",
14,
{
{816, 2511, 544, 1064, 1870, 3577, 305, 3577, 699, 168, 330, 3577, 1619, 1587},
{1312, 696, 218, 199, 1707, 196, 98, 39, 215, 93, 2984, 146, 335, 617},
{330, 191, 70, 2512, 35, 110, 21, 29, 117, 1656, 112, 121, 374, 677},
{1118, 1066, 3577, 323, 86, 512, 3577, 210, 3577, 1920, 592, 387, 1958, 696},
}
},
{
"JDP2_dimeric_HT-SELEX_ID-3230",
11,
{
{361, 1128, 0, 0, 1800, 85, 174, 0, 1800, 0, 399},
{583, 107, 0, 83, 718, 949, 7, 1800, 0, 638, 693},
{581, 671, 0, 1800, 39, 851, 695, 215, 0, 83, 457},
{275, 4, 1800, 0, 182, 112, 1800, 6, 0, 1162, 251},
}
},
{
"ELK1_TEAD4_composite_CAP-SELEX_ID-1689",
14,
{
{1201, 161, 170, 104, 60, 15, 73, 92, 627, 77, 140, 27, 46, 211},
{334, 434, 79, 59, 627, 627, 9, 378, 33, 7, 18, 627, 627, 44},
{426, 192, 53, 45, 38, 98, 627, 159, 26, 3, 96, 44, 11, 141},
{293, 161, 627, 627, 100, 66, 15, 0, 36, 627, 627, 71, 189, 231},
}
},
{
"PAX1_TBX4_composite_CAP-SELEX_ID-2269",
17,
{
{296, 778, 81, 861, 74, 46, 55, 107, 108, 892, 59, 131, 51, 361, 116, 46, 630},
{283, 166, 895, 114, 892, 852, 44, 113, 815, 114, 867, 108, 851, 172, 384, 320, 93},
{251, 229, 40, 215, 40, 87, 548, 31, 31, 64, 39, 876, 272, 104, 32, 352, 256},
{74, 221, 70, 81, 78, 141, 820, 653, 366, 54, 217, 36, 59, 478, 496, 186, 40},
}
},
{
"NR3C2_dimeric_Methyl-HT-SELEX_ID-3573",
15,
{
{4631, 1547, 3406, 15248, 0, 8288, 2007, 3685, 6012, 804, 198, 244, 5833, 1838, 2241},
{2696, 475, 2705, 53, 15248, 165, 4738, 3728, 2644, 7092, 26, 486, 3418, 15248, 5578},
{5693, 15248, 3329, 430, 79, 6960, 2759, 3984, 4687, 322, 15248, 0, 2637, 571, 2814},
{2228, 1824, 5808, 345, 235, 837, 5744, 3850, 1905, 8156, 0, 15248, 3360, 1459, 4615},
}
},
{
"GCM1_FOXO1_composite_CAP-SELEX_ID-1879",
15,
{
{148, 251, 252, 601, 678, 716, 0, 708, 252, 45, 0, 0, 33, 621, 57},
{184, 208, 120, 208, 247, 54, 57, 13, 320, 65, 38, 7, 295, 112, 239},
{199, 410, 94, 99, 164, 43, 17, 310, 108, 675, 721, 722, 9, 253, 136},
{191, 49, 431, 301, 125, 0, 716, 0, 41, 107, 25, 6, 654, 150, 290},
}
},
{
"GLI2_SOX11_composite_CAP-SELEX_ID-1883",
15,
{
{116, 249, 415, 200, 137, 541, 57, 54, 79, 572, 575, 20, 573, 333, 146},
{219, 211, 429, 496, 559, 183, 571, 571, 48, 82, 40, 585, 45, 233, 124},
{159, 294, 140, 124, 52, 50, 36, 5, 570, 15, 12, 6, 40, 85, 73},
{96, 124, 126, 88, 76, 72, 59, 20, 52, 25, 6, 4, 16, 69, 247},
}
},
{
"ELF1_FOXO1_composite_CAP-SELEX_ID-1639",
15,
{
{408, 751, 622, 1497, 1497, 1497, 18, 1497, 67, 38, 1497, 1245, 605, 431, 555},
{381, 327, 486, 566, 237, 231, 1245, 394, 45, 47, 31, 46, 158, 572, 197},
{326, 746, 239, 113, 93, 292, 36, 56, 1497, 1497, 12, 14, 892, 208, 406},
{381, 137, 875, 472, 313, 201, 252, 4, 47, 37, 74, 252, 64, 1497, 339},
}
},
{
"TFAP4_dimeric_HT-SELEX_ID-3181",
10,
{
{479, 217, 0, 479, 0, 479, 0, 0, 103, 60},
{130, 144, 479, 0, 220, 149, 0, 3, 14, 210},
{197, 0, 0, 14, 161, 287, 0, 479, 156, 110},
{39, 129, 0, 0, 479, 0, 479, 0, 206, 479},
}
},
{
"NPAS2_dimeric_Methyl-HT-SELEX_ID-3094",
10,
{
{2727, 5254, 15, 8059, 0, 1830, 0, 136, 232, 2600},
{382, 2805, 8059, 0, 2694, 0, 3553, 0, 2703, 2212},
{3550, 1579, 0, 444, 0, 8059, 0, 8059, 1711, 999},
{1400, 133, 0, 0, 5365, 0, 4506, 0, 5357, 2247},
}
},
{
"ETV4_FOXO1_composite_CAP-SELEX_ID-1739",
15,
{
{93, 60, 152, 43, 19, 70, 419, 12, 14, 48, 419, 240, 161, 64, 137},
{83, 44, 3, 45, 7, 19, 225, 419, 22, 65, 29, 36, 46, 156, 74},
{100, 44, 266, 18, 52, 89, 50, 6, 419, 419, 21, 15, 258, 56, 109},
{142, 419, 24, 419, 419, 419, 62, 15, 40, 99, 54, 179, 50, 262, 99},
}
},
{
"TFCP2L1_tetrameric_Methyl-HT-SELEX_ID-3342",
16,
{
{3385, 0, 1058, 4239, 0, 1558, 1194, 974, 2025, 3066, 3574, 0, 999, 3728, 9, 1605},
{31, 5734, 5068, 266, 968, 1119, 1128, 2156, 907, 620, 112, 5766, 5062, 446, 1213, 1034},
{1148, 1127, 415, 4974, 5795, 0, 528, 923, 2050, 1199, 975, 1111, 330, 4992, 5679, 8},
{1487, 0, 3922, 1178, 0, 3403, 3200, 1999, 1069, 1166, 1389, 0, 3767, 1171, 0, 3404},
}
},
{
"PBX1_dimeric_Methyl-HT-SELEX_ID-3091",
10,
{
{36, 31, 8, 176, 42, 0, 16, 176, 0, 0},
{0, 17, 20, 10, 18, 0, 2, 0, 86, 22},
{98, 52, 176, 39, 9, 43, 176, 0, 0, 126},
{78, 176, 0, 34, 176, 176, 0, 5, 90, 50},
}
},
{
"CEBPE_TBX4_composite_CAP-SELEX_ID-1524",
14,
{
{725, 2247, 592, 226, 5, 55, 717, 53, 618, 585, 2247, 2247, 372, 712},
{351, 362, 693, 151, 45, 25, 84, 1191, 31, 2247, 203, 103, 1108, 470},
{659, 691, 2247, 2247, 2, 2247, 308, 342, 2247, 44, 303, 97, 710, 561},
{513, 638, 395, 114, 2247, 163, 2247, 1057, 62, 824, 77, 245, 1139, 505},
}
},
{
"HOXB7_TBX21_composite_CAP-SELEX_ID-1967",
15,
{
{162, 254, 667, 667, 118, 84, 667, 136, 12, 10, 17, 123, 48, 667, 330},
{141, 170, 83, 43, 216, 17, 6, 171, 52, 46, 3, 278, 99, 44, 98},
{142, 129, 134, 88, 113, 316, 178, 667, 667, 8, 667, 62, 298, 153, 66},
{222, 667, 290, 63, 667, 350, 57, 200, 33, 667, 15, 667, 222, 91, 172},
}
},
{
"ELF4_TGIF2LX_composite_CAP-SELEX_ID-1675",
13,
{
{108, 191, 64, 295, 16, 436, 8, 22, 436, 436, 111, 77, 106},
{83, 85, 23, 25, 436, 146, 16, 34, 31, 42, 48, 95, 58},
{177, 119, 436, 46, 21, 34, 436, 436, 35, 44, 436, 93, 217},
{68, 436, 31, 141, 13, 6, 16, 16, 64, 67, 22, 341, 54},
}
},
{
"IRX2_dimeric_HT-SELEX_ID-0563",
12,
{
{3039, 7636, 15883, 652, 15883, 1435, 4765, 15883, 1503, 15883, 6986, 2507},
{3010, 697, 368, 15883, 309, 5994, 392, 600, 15883, 860, 4241, 3436},
{4859, 3158, 888, 365, 769, 462, 11118, 1067, 687, 1633, 1051, 7695},
{4975, 8247, 375, 472, 296, 9889, 2113, 1390, 1926, 2011, 8897, 2245},
}
},
{
"PBX1_dimeric_HT-SELEX_ID-3090",
10,
{
{99, 0, 22, 328, 25, 11, 0, 328, 13, 164},
{74, 0, 0, 9, 26, 7, 26, 0, 165, 29},
{130, 38, 328, 51, 76, 109, 328, 62, 31, 164},
{198, 328, 27, 50, 328, 328, 0, 0, 163, 39},
}
},
{
"BHLHA15_EN2_spacing_CAP-SELEX_ID-2576",
15,
{
{3, 39, 39, 0, 9, 39, 9, 12, 0, 17, 39, 28, 39, 10, 20},
{9, 8, 6, 2, 2, 0, 12, 3, 20, 39, 9, 31, 9, 16, 15},
{0, 0, 2, 3, 0, 9, 14, 12, 13, 9, 12, 4, 19, 3, 39},
{39, 9, 2, 39, 39, 0, 5, 13, 6, 0, 23, 39, 20, 39, 14},
}
},
{
"MEIS2_TBX20_composite_CAP-SELEX_ID-2161",
13,
{
{2264, 4742, 3256, 504, 297, 341, 3208, 376, 620, 7492, 2205, 7492, 1365},
{1354, 848, 2841, 1005, 2553, 79, 1345, 1920, 12, 23, 7492, 122, 759},
{2318, 2750, 7492, 7492, 308, 7492, 1719, 778, 7492, 497, 1105, 2903, 4202},
{1556, 1529, 2380, 1205, 7492, 49, 4284, 7492, 39, 497, 1650, 611, 1166},
}
},
{
"POU2F2_TEAD4_composite_CAP-SELEX_ID-2353",
13,
{
{109, 196, 22, 19, 26, 196, 108, 46, 143, 196, 5, 5, 16},
{56, 11, 32, 23, 196, 46, 20, 50, 14, 0, 40, 29, 104},
{18, 20, 10, 196, 29, 46, 196, 196, 0, 5, 7, 196, 4},
{196, 12, 196, 81, 79, 72, 50, 32, 52, 15, 196, 93, 91},
}
},
{
"GATA6_FOXD2_composite_CAP-SELEX_ID-1866",
12,
{
{545, 1442, 2658, 1097, 2658, 102, 2658, 2658, 2658, 67, 2658, 624},
{896, 351, 305, 609, 63, 300, 272, 156, 346, 2658, 395, 522},
{381, 195, 282, 2658, 520, 19, 6, 31, 1023, 147, 634, 477},
{835, 1215, 455, 191, 13, 2658, 80, 112, 312, 435, 603, 1035},
}
},
{
"HOXC10_IRF7_composite_CAP-SELEX_ID-1974",
13,
{
{252, 773, 131, 773, 773, 773, 337, 101, 73, 773, 773, 773, 240},
{237, 193, 292, 65, 11, 56, 135, 773, 23, 59, 31, 37, 197},
{140, 452, 250, 197, 37, 34, 101, 102, 773, 36, 39, 19, 205},
{144, 332, 773, 111, 57, 80, 201, 127, 34, 71, 51, 116, 132},
}
},
{
"HOXD3_TBX20_composite_CAP-SELEX_ID-2052",
13,
{
{1160, 1270, 545, 247, 260, 886, 167, 2733, 2733, 102, 270, 1727, 500},
{327, 892, 982, 1476, 203, 1807, 294, 63, 34, 101, 369, 70, 1016},
{553, 1462, 2733, 169, 2733, 516, 96, 247, 48, 291, 1473, 1006, 788},
{692, 910, 788, 2733, 78, 2733, 2733, 47, 74, 2733, 2733, 217, 429},
}
},
{
"HOXD3_CREM_composite_CAP-SELEX_ID-2049",
12,
{
{192, 179, 1145, 127, 161, 38, 548, 1145, 28, 152, 1145, 339},
{252, 310, 106, 1145, 210, 53, 1145, 4, 109, 366, 102, 279},
{153, 456, 314, 266, 1145, 32, 32, 87, 43, 102, 136, 359},
{547, 689, 103, 276, 13, 1145, 30, 16, 1145, 1145, 205, 168},
}
},
{
"DLX2_TGIF2LX_composite_CAP-SELEX_ID-1588",
13,
{
{225, 108, 1345, 1345, 79, 59, 1345, 214, 132, 970, 128, 1345, 369},
{340, 728, 494, 115, 43, 182, 101, 917, 197, 149, 1345, 191, 358},
{447, 46, 181, 93, 77, 121, 219, 70, 1345, 194, 234, 217, 219},
{333, 617, 267, 117, 1345, 1345, 26, 1345, 81, 1345, 133, 264, 400},
}
},
{
"TFAP2B_dimeric_HT-SELEX_ID-3331",
11,
{
{572, 165, 0, 147, 481, 757, 1592, 646, 0, 0, 1559},
{1494, 2720, 4124, 4124, 1345, 1277, 980, 210, 41, 4124, 583},
{555, 4124, 0, 122, 890, 1345, 1188, 4124, 4124, 2646, 1328},
{1504, 145, 0, 707, 1409, 745, 365, 103, 0, 100, 654},
}
},
{
"VENTX_TBX4_composite_CAP-SELEX_ID-2536",
14,
{
{47, 204, 56, 2, 0, 8, 50, 29, 204, 204, 66, 39, 107, 45},
{19, 19, 69, 18, 34, 1, 90, 51, 2, 40, 55, 93, 33, 57},
{76, 50, 204, 204, 0, 204, 5, 85, 74, 28, 82, 173, 96, 68},
{62, 25, 26, 8, 204, 1, 204, 204, 31, 60, 204, 204, 40, 34},
}
},
{
"ATF4_TBX21_composite_CAP-SELEX_ID-1449",
12,
{
{587, 147, 249, 1461, 199, 55, 62, 159, 547, 355, 1461, 638},
{393, 156, 144, 4, 1461, 8, 189, 53, 295, 490, 355, 278},
{368, 116, 1461, 83, 827, 1461, 39, 1461, 257, 1461, 355, 152},
{112, 1461, 275, 64, 553, 34, 1461, 104, 1461, 732, 380, 393},
}
},
{
"TFAP4_ONECUT1_spacing_CAP-SELEX_ID-2754",
17,
{
{114, 8, 4, 30, 114, 14, 31, 20, 21, 22, 32, 28, 11, 114, 9, 26, 17},
{5, 14, 114, 7, 10, 27, 32, 32, 35, 26, 27, 31, 114, 15, 35, 114, 17},
{24, 7, 13, 114, 10, 9, 23, 37, 28, 26, 33, 25, 5, 26, 114, 37, 11},
{22, 114, 25, 9, 10, 114, 28, 25, 30, 40, 22, 30, 5, 21, 36, 17, 114},
}
},
{
"FOXB1_OTP_spacing_CAP-SELEX_ID-2640",
17,
{
{41, 51, 168, 168, 61, 46, 102, 47, 37, 68, 105, 47, 19, 9, 168, 168, 168},
{57, 29, 17, 20, 26, 49, 19, 37, 31, 10, 17, 29, 5, 125, 78, 46, 10},
{33, 14, 47, 16, 46, 100, 66, 54, 24, 8, 36, 47, 137, 3, 10, 10, 20},
{37, 168, 27, 39, 168, 168, 17, 30, 76, 82, 10, 45, 7, 168, 10, 13, 17},
}
},
{
"MSX1_MEIS3_composite_CAP-SELEX_ID-2186",
12,
{
{887, 1108, 154, 2828, 51, 3317, 3317, 3317, 353, 853, 1395, 633},
{661, 813, 34, 96, 3317, 223, 548, 396, 339, 809, 314, 1092},
{791, 534, 3317, 300, 22, 205, 683, 529, 429, 1001, 1923, 852},
{979, 3317, 100, 489, 105, 932, 690, 323, 3317, 3317, 585, 740},
}
},
{
"ERF_EOMES_spacing_CAP-SELEX_ID-0861",
17,
{
{349, 135, 0, 37, 29, 148, 52, 372, 213, 247, 198, 175, 177, 203, 174, 209, 86},
{72, 156, 73, 184, 10, 174, 158, 50, 203, 169, 71, 186, 108, 57, 105, 125, 116},
{285, 499, 634, 54, 634, 115, 467, 196, 186, 164, 173, 104, 191, 194, 147, 68, 13},
{143, 92, 15, 634, 7, 634, 167, 16, 32, 54, 191, 169, 158, 181, 208, 232, 419},
}
},
{
"POU4F1_TEAD4_composite_CAP-SELEX_ID-2368",
12,
{
{724, 1235, 2562, 403, 417, 461, 2562, 181, 1337, 659, 447, 1021},
{686, 2736, 843, 874, 60, 2562, 39, 120, 78, 2562, 2562, 283},
{301, 895, 608, 364, 2562, 196, 190, 99, 859, 614, 277, 527},
{851, 2562, 1207, 2562, 274, 54, 13, 2562, 1225, 400, 981, 732},
}
},
{
"TGIF2_TBX21_composite_CAP-SELEX_ID-2498",
12,
{
{797, 2527, 934, 356, 238, 204, 158, 92, 2527, 1415, 2527, 592},
{591, 405, 1372, 261, 453, 111, 198, 1358, 45, 2527, 423, 358},
{681, 827, 2527, 2527, 261, 2527, 33, 2527, 179, 275, 834, 701},
{458, 547, 851, 245, 2527, 368, 2527, 314, 353, 600, 634, 877},
}
},
{
"BCL6B_monomeric_HT-SELEX_ID-0001",
17,
{
{0, 3, 0, 0, 0, 0, 0, 0, 280, 0, 0, 289, 290, 0, 0, 113, 183},
{19, 0, 367, 0, 0, 0, 384, 12, 0, 0, 0, 0, 0, 2, 16, 243, 146},
{0, 186, 0, 0, 0, 2, 0, 34, 0, 173, 171, 2, 0, 0, 0, 9, 7},
{207, 1, 2, 212, 213, 212, 0, 214, 0, 0, 0, 0, 0, 215, 211, 0, 0},
}
},
{
"ZNF713_monomeric_HT-SELEX_ID-0748",
17,
{
{4934, 17170, 677, 17638, 18101, 10775, 17640, 18855, 6444, 13, 60, 34, 17625, 56, 69, 17637, 17632},
{153, 251, 38, 19, 5748, 77, 58, 6213, 48, 31, 17577, 17493, 14, 17553, 58, 0, 7},
{71, 19, 17550, 0, 867, 6849, 9, 50, 14, 17590, 6, 12, 11, 27, 17635, 6, 4},
{12576, 299, 6, 5, 469, 21, 25, 10, 17543, 18, 2, 149, 1, 1, 24, 7, 6},
}
},
{
"ZBTB32_monomeric_HT-SELEX_ID-3914",
17,
{
{882, 356, 5, 3560, 0, 3556, 0, 0, 2390, 1559, 370, 3558, 4, 0, 3, 1, 3555},
{764, 3, 1, 5, 3560, 3, 3, 4, 109, 213, 726, 3, 3561, 4, 0, 2, 1},
{65, 3057, 3, 0, 1, 4, 3562, 0, 723, 215, 104, 5, 2, 4, 3562, 4, 2},
{1849, 156, 3563, 0, 0, 8, 6, 3558, 339, 1574, 2362, 1, 4, 3559, 0, 3560, 0},
}
},
{
"ZSCAN9_monomeric_HT-SELEX_ID-3760",
17,
{
{4895, 6979, 1871, 0, 11523, 298, 11521, 11520, 0, 11521, 1, 11517, 11523, 0, 11291, 11451, 859},
{1268, 809, 577, 2, 0, 126, 13, 3, 0, 0, 0, 0, 0, 3, 648, 2, 2405},
{3706, 3761, 8112, 11521, 2, 12, 3, 3, 11523, 2, 0, 8, 2, 11523, 2, 64, 2686},
{1654, 505, 2688, 0, 0, 11446, 296, 2, 0, 0, 11523, 0, 2, 12, 0, 116, 5573},
}
},
{
"ZNF713_monomeric_Methyl-HT-SELEX_ID-3893",
17,
{
{4377, 11376, 748, 18085, 82, 117, 18064, 324, 2, 7, 77, 36, 18082, 583, 3635, 18080, 17422},
{3169, 5082, 4, 25, 17998, 8, 36, 16844, 2516, 8, 18083, 18078, 37, 16905, 27, 42, 515},
{3132, 710, 17694, 11, 82, 18064, 16, 1645, 23, 18085, 8, 3, 6, 1787, 16141, 9, 871},
{7414, 2652, 4, 0, 97, 7, 0, 74, 16807, 17, 0, 17, 561, 517, 11, 0, 182},
}
},
{
"ZNF713_monomeric_HT-SELEX_ID-3894",
17,
{
{5127, 8236, 899, 21158, 2183, 4237, 21160, 1110, 15, 0, 16, 34, 21154, 87, 127, 21156, 21103},
{4349, 10560, 6, 40, 18617, 12, 42, 18070, 321, 11, 21169, 21064, 38, 21051, 17, 17, 20},
{4409, 643, 20667, 10, 996, 20248, 11, 4214, 77, 21168, 19, 13, 15, 276, 21071, 12, 103},
{7290, 2793, 6, 0, 4504, 8, 0, 262, 20913, 15, 11, 111, 207, 17, 8, 4, 32},
}
},
{
"ZNF713_monomeric_HT-SELEX_ID-3895",
17,
{
{1028, 3106, 531, 4370, 4366, 4140, 4370, 4370, 4262, 1, 4368, 14, 2186, 1862, 71, 4369, 4329},
{925, 1245, 0, 0, 82, 0, 1, 1, 2, 0, 61, 4366, 4, 35, 0, 2, 11},
{775, 589, 4150, 0, 1, 497, 0, 0, 0, 4370, 0, 3, 6, 2259, 4331, 2, 37},
{1641, 190, 2, 0, 0, 0, 0, 0, 183, 2, 0, 12, 2181, 530, 2, 5, 47},
}
},
{
"GLIS1_monomeric_HT-SELEX_ID-0012",
16,
{
{3236, 3, 6314, 0, 4, 0, 3, 0, 6, 6781, 0, 7, 5759, 2846, 7, 857},
{1842, 44, 0, 4807, 4769, 4796, 4817, 4702, 4505, 3, 4549, 0, 4, 1340, 5, 3054},
{100, 8617, 6, 2, 2, 11, 5, 0, 5, 160, 0, 10081, 32, 0, 9572, 1344},
{891, 1016, 8, 0, 3, 0, 2, 7, 2, 6, 0, 51, 2024, 2786, 24, 1029},
}
},
{
"ZIC3_monomeric_HT-SELEX_ID-3844",
16,
{
{7851, 196, 19586, 19, 16, 238, 0, 0, 0, 142, 0, 37, 5, 1524, 2, 11381},
{5569, 900, 748, 20444, 20448, 20308, 20451, 20449, 16202, 5, 20445, 39, 1, 4002, 18, 8399},
{4970, 17660, 919, 0, 0, 2, 0, 2, 1, 20340, 1, 97, 20442, 589, 20416, 61},
{2060, 3099, 5, 0, 2, 36, 0, 0, 6671, 1, 28, 20340, 1, 14901, 105, 1247},
}
},
{
"ZBTB14_monomeric_HT-SELEX_ID-3913",
16,
{
{4906, 352, 206, 4, 176, 3, 2, 2, 3, 1, 10512, 0, 4, 1556, 408, 6178},
{228, 1257, 311, 10512, 2, 10512, 1, 44, 4, 10512, 100, 10512, 1, 3562, 369, 584},
{4558, 199, 10512, 4, 10336, 1, 10512, 23, 10512, 1, 7, 1, 10512, 11, 10512, 1724},
{819, 10512, 468, 16, 21, 2, 1, 10512, 130, 2, 8, 408, 1, 6950, 513, 2026},
}
},
{
"PRDM4_monomeric_Methyl-HT-SELEX_ID-3861",
17,
{
{132, 2672, 1327, 38, 2226, 0, 0, 0, 0, 2, 3313, 7497, 1, 27, 162, 157, 246},
{4704, 18, 7, 7481, 5, 0, 3, 0, 5, 7484, 56, 0, 6, 0, 3906, 35, 1491},
{530, 4765, 6164, 4, 4985, 7500, 0, 51, 0, 0, 4176, 0, 7495, 7352, 5437, 345, 1589},
{2615, 111, 42, 54, 935, 0, 7499, 7468, 7495, 40, 48, 0, 0, 720, 128, 7442, 7083},
}
},
{
"ZNF580_monomeric_HT-SELEX_ID-3717",
17,
{
{419, 1789, 3, 1, 3888, 0, 0, 0, 22, 3559, 3888, 3862, 469, 1872, 2284, 273, 87},
{1302, 237, 0, 0, 0, 58, 1, 0, 3, 261, 0, 0, 20, 45, 180, 720, 0},
{536, 1822, 0, 0, 0, 0, 3889, 125, 2, 31, 2, 23, 45, 230, 981, 59, 0},
{1632, 176, 3888, 3888, 1, 3848, 0, 3789, 3878, 236, 0, 11, 3364, 1824, 443, 2988, 3820},
}
},
{
"ZNF410_monomeric_HT-SELEX_ID-0047",
17,
{
{661, 1715, 1, 3985, 50, 69, 12, 0, 3985, 0, 3987, 3983, 4, 3930, 1069, 172, 798},
{700, 1872, 3641, 2, 33, 3949, 3986, 3986, 5, 9, 8, 2, 6, 17, 1285, 818, 2628},
{950, 399, 0, 1, 124, 1, 0, 1, 1, 0, 0, 3, 0, 43, 619, 788, 93},
{1677, 2, 370, 4, 3827, 4, 0, 0, 2, 3987, 0, 1, 3984, 24, 1015, 2274, 520},
}
},
{
"PRDM4_monomeric_HT-SELEX_ID-0743",
13,
{
{17, 7, 22, 21, 56364, 56701, 1, 1314, 534, 388, 2409, 12, 8},
{35, 34, 32, 56624, 67, 83, 59, 161, 55292, 47362, 54100, 56775, 56694},
{9, 0, 0, 0, 51, 14, 56716, 50810, 268, 543, 71, 0, 0},
{56739, 56762, 56751, 162, 377, 21, 49, 4638, 864, 8610, 252, 10, 92},
}
},
{
"ZNF454_monomeric_HT-SELEX_ID-3889",
15,
{
{855, 1413, 154, 0, 0, 11, 33, 1544, 0, 12, 0, 0, 0, 0, 2102},
{175, 0, 14, 3472, 0, 3472, 3472, 169, 32, 9, 3472, 2, 3472, 2121, 389},
{306, 2059, 3472, 2, 3472, 6, 16, 178, 3472, 3472, 0, 3472, 0, 0, 137},
{2137, 0, 3, 0, 4, 1, 0, 1582, 45, 21, 0, 3, 188, 1352, 844},
}
},
{
"BCL6B_monomeric_Methyl-HT-SELEX_ID-3923",
16,
{
{1459, 100, 2, 4, 3198, 3013, 0, 0, 3, 3218, 50, 1, 3211, 3212, 807, 946},
{596, 2204, 0, 717, 53, 230, 0, 3215, 79, 0, 0, 3, 0, 2, 437, 678},
{1388, 398, 3219, 0, 5, 5, 0, 3, 259, 2, 3205, 3204, 7, 5, 34, 785},
{547, 865, 2, 3177, 152, 755, 3218, 13, 3089, 0, 0, 38, 6, 15, 2612, 1602},
}
},
{
"ZBTB49_monomeric_HT-SELEX_ID-0744",
17,
{
{0, 0, 402, 4, 41, 0, 9, 37, 55, 1116, 289, 1270, 0, 6, 0, 0, 2320},
{131, 0, 1179, 2523, 20, 3283, 1100, 14, 2, 205, 3489, 907, 916, 0, 113, 3066, 3},
{0, 0, 486, 14, 3253, 0, 286, 173, 3620, 3547, 172, 627, 883, 3347, 5, 0, 219},
{2367, 3038, 2525, 941, 48, 1, 837, 2641, 16, 310, 218, 8, 364, 0, 2716, 0, 410},
}
},
{
"ZNF232_monomeric_HT-SELEX_ID-0745",
17,
{
{81, 25, 0, 4, 29, 146, 145, 149, 11, 8, 2, 142, 10, 158, 0, 2, 158},
{27, 23, 0, 9, 34, 2, 6, 4, 63, 0, 2, 0, 0, 0, 36, 15, 6},
{78, 31, 193, 0, 0, 0, 0, 0, 11, 191, 0, 67, 185, 0, 0, 28, 5},
{22, 149, 0, 186, 162, 0, 10, 2, 93, 0, 176, 22, 0, 0, 168, 175, 12},
}
},
{
"ZNF143_monomeric_HT-SELEX_ID-0043",
16,
{
{87, 949, 21, 2, 0, 1609, 0, 1295, 1572, 6, 59, 0, 1503, 345, 102, 382},
{509, 0, 1590, 1609, 1609, 0, 917, 143, 0, 0, 36, 1609, 153, 1067, 1138, 21},
{153, 13, 1, 0, 0, 4, 61, 310, 67, 1, 1553, 0, 3, 15, 13, 1518},
{1285, 652, 1, 0, 0, 3, 686, 0, 1, 1609, 9, 0, 27, 1080, 1199, 120},
}
},
{
"ZNF140_monomeric_HT-SELEX_ID-3897",
14,
{
{1718, 1438, 1, 4226, 4226, 0, 0, 9, 24, 58, 45, 11, 2, 1801},
{487, 62, 4226, 2, 2, 0, 0, 4226, 4226, 1, 4226, 229, 4226, 1149},
{558, 2788, 0, 8, 132, 0, 2, 1, 2, 4226, 2, 74, 2, 708},
{1463, 6, 5, 117, 1, 4226, 4226, 1, 181, 0, 2, 4226, 52, 568},
}
},
{
"ZNF12_monomeric_Methyl-HT-SELEX_ID-3903",
17,
{
{2216, 230, 1410, 1236, 8377, 20, 6635, 36, 91, 3, 77, 1, 0, 16047, 330, 15002, 219},
{2059, 16, 79, 2834, 7481, 132, 45, 15333, 25, 15563, 75, 1, 1177, 9, 6329, 823, 41},
{14627, 16669, 11124, 13349, 3485, 27, 10049, 2711, 21, 0, 16700, 1, 0, 1815, 102, 321, 16258},
{1082, 73, 5184, 440, 602, 16651, 62, 738, 16700, 4250, 14, 16709, 16485, 859, 14620, 4761, 2386},
}
},
{
"ZNF454_monomeric_HT-SELEX_ID-3888",
14,
{
{2588, 6904, 2437, 43, 0, 0, 0, 25, 8, 16, 9, 0, 458, 5510},
{979, 71, 7, 18217, 11, 18217, 18217, 3, 6, 18217, 16, 18217, 12355, 4166},
{1535, 11313, 18217, 13, 18217, 1, 6, 18217, 18217, 1, 18217, 86, 207, 3176},
{18217, 124, 0, 6, 0, 0, 8, 0, 0, 0, 85, 2460, 5863, 5366},
}
},
{
"BCL6B_monomeric_HT-SELEX_ID-3925",
16,
{
{2029, 288, 1, 17, 4780, 4762, 4, 1, 0, 4904, 115, 1, 4876, 4902, 1117, 1453},
{1003, 2733, 1, 1579, 313, 329, 0, 4909, 27, 0, 1, 4, 2, 1, 1078, 1226},
{2415, 1295, 4909, 1, 16, 30, 0, 0, 4524, 1, 4856, 4906, 57, 6, 66, 1530},
{789, 1739, 0, 4691, 143, 981, 4911, 1, 1353, 13, 4, 11, 21, 24, 4105, 2427},
}
},
{
"ZBTB12_monomeric_HT-SELEX_ID-3917",
14,
{
{743, 0, 1, 0, 15, 1, 0, 61, 26, 1, 6, 117, 63, 509},
{848, 1, 4, 3448, 3448, 0, 0, 3448, 3448, 0, 30, 3448, 861, 226},
{1513, 3448, 3448, 0, 1, 1, 3448, 231, 92, 3448, 35, 86, 1602, 250},
{344, 0, 0, 3, 0, 3448, 0, 137, 91, 2, 3448, 241, 922, 3448},
}
},
{
"ZNF75A_monomeric_HT-SELEX_ID-3892",
14,
{
{129, 0, 49, 0, 0, 0, 0, 0, 3, 0, 355, 0, 355, 71},
{125, 2, 355, 7, 1, 2, 3, 355, 355, 355, 0, 355, 42, 191},
{45, 355, 59, 0, 1, 0, 2, 1, 0, 2, 0, 0, 67, 23},
{56, 12, 3, 355, 355, 355, 355, 0, 1, 0, 0, 0, 31, 70},
}
},
{
"ZSCAN4_monomeric_HT-SELEX_ID-0054",
15,
{
{257, 290, 0, 1292, 0, 1281, 3, 772, 7, 8, 3, 1118, 1225, 1269, 1000},
{383, 2, 1676, 0, 1665, 0, 1702, 374, 1684, 11, 50, 107, 279, 0, 200},
{112, 1737, 1, 0, 0, 2, 0, 320, 0, 75, 1873, 230, 0, 2, 365},
{1373, 0, 0, 2, 0, 2, 73, 8, 2, 1699, 218, 362, 6, 1, 229},
}
},
{
"GLIS3_monomeric_HT-SELEX_ID-0014",
14,
{
{8, 422, 0, 0, 2, 0, 4, 0, 886, 1, 226, 529, 218, 0},
{41, 2, 289, 280, 309, 288, 200, 211, 1, 204, 17, 2, 56, 16},
{674, 13, 1, 0, 0, 0, 0, 0, 67, 8, 648, 31, 4, 608},
{258, 0, 1, 0, 9, 1, 0, 20, 9, 17, 78, 87, 37, 4},
}
},
{
"ZNF282_monomeric_HT-SELEX_ID-0746",
17,
{
{21, 39, 16, 3, 0, 0, 0, 140, 12, 256, 277, 2, 242, 1, 14, 157, 44},
{196, 21, 0, 2, 209, 208, 205, 99, 132, 3, 0, 210, 44, 210, 0, 40, 98},
{50, 7, 8, 3, 2, 0, 3, 0, 2, 37, 0, 4, 2, 2, 297, 60, 97},
{45, 378, 387, 380, 0, 1, 2, 21, 126, 61, 2, 3, 7, 2, 129, 43, 51},
}
},
{
"PRDM4_monomeric_Methyl-HT-SELEX_ID-3860",
17,
{
{1478, 19913, 14950, 277, 20252, 5, 0, 0, 0, 1, 26364, 50192, 11, 3594, 7001, 4944, 7962},
{28168, 51, 11, 49779, 6, 0, 8, 55, 6, 49816, 1367, 0, 143, 1034, 32038, 16201, 23383},
{4449, 29978, 35043, 51, 25752, 50292, 0, 424, 0, 9, 21633, 0, 49885, 35479, 12037, 2678, 8731},
{19475, 902, 482, 539, 8267, 0, 50294, 49848, 50311, 778, 2491, 102, 351, 11959, 6147, 31794, 10220},
}
},
{
"MTF1_monomeric_HT-SELEX_ID-3887",
17,
{
{1391, 573, 34, 165, 0, 6, 10, 8363, 17, 8539, 6, 0, 2330, 1548, 1448, 1407, 1963},
{2828, 2082, 11, 113, 12, 8, 8585, 63, 8579, 74, 8588, 8, 353, 5465, 2679, 3339, 2038},
{2567, 620, 103, 146, 4, 8574, 0, 334, 1, 18, 5, 8579, 5287, 291, 2632, 1106, 2090},
{1799, 5811, 8515, 8344, 8584, 1, 11, 0, 0, 15, 0, 0, 1145, 2042, 1827, 3776, 2494},
}
},
{
"ZNF306_monomeric_HT-SELEX_ID-0046",
14,
{
{105, 4, 65, 2, 145, 0, 1344, 381, 2, 1, 1, 8, 116, 1325},
{151, 5, 2, 2, 1283, 7, 0, 0, 1320, 1329, 5, 1284, 28, 29},
{135, 1029, 1043, 513, 28, 6, 0, 756, 3, 0, 8, 56, 967, 355},
{818, 0, 1, 516, 3, 1031, 0, 6, 0, 8, 1007, 90, 40, 34},
}
},
{
"CTCF_monomeric_HT-SELEX_ID-0002",
17,
{
{5423, 2600, 0, 64, 641, 46, 5823, 87, 0, 37, 10566, 90, 183, 2, 406, 2660, 4213},
{546, 371, 8052, 0, 9591, 10107, 5201, 7091, 8872, 49, 290, 1616, 5157, 0, 114, 4936, 3590},
{1733, 11366, 0, 12480, 8, 0, 207, 0, 1, 23, 1625, 9828, 0, 8472, 7463, 143, 2456},
{4208, 632, 505, 86, 46, 0, 241, 3888, 0, 14151, 1355, 764, 7952, 121, 2221, 9766, 1302},
}
},
{
"MTF1_monomeric_HT-SELEX_ID-0742",
14,
{
{1, 3, 1, 2, 1, 53, 2, 52, 0, 1, 9, 0, 46, 2},
{0, 5, 1, 1, 71, 0, 69, 3, 67, 0, 2, 63, 10, 62},
{4, 10, 0, 66, 0, 1, 2, 1, 0, 70, 42, 0, 7, 1},
{50, 40, 53, 0, 0, 1, 0, 1, 0, 1, 10, 8, 2, 3},
}
},
{
"POU1F1_monomeric_Methyl-HT-SELEX_ID-3649",
13,
{
{582, 0, 2008, 2008, 0, 0, 132, 2008, 1, 0, 0, 336, 339},
{263, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2008, 0, 608},
{274, 0, 0, 0, 0, 0, 0, 0, 0, 2008, 4, 2008, 103},
{888, 2008, 74, 0, 2008, 2008, 2008, 0, 2008, 1221, 0, 0, 957},
}
},
{
"KLF13_monomeric_HT-SELEX_ID-0021",
17,
{
{1508, 733, 1891, 496, 75, 2384, 0, 24, 0, 4, 1, 509, 3, 156, 247, 735, 404},
{248, 46, 0, 923, 924, 0, 1353, 2, 1596, 1469, 1760, 1766, 638, 350, 235, 554, 176},
{915, 796, 4630, 58, 2, 11, 7, 3028, 0, 0, 0, 0, 3, 54, 270, 841, 483},
{590, 1766, 59, 102, 61, 0, 3, 9, 7, 0, 16, 10, 1403, 2040, 2968, 2247, 1672},
}
},
{
"ZBTB22_monomeric_HT-SELEX_ID-3920",
17,
{
{1550, 236, 9, 6435, 5, 2873, 6435, 47, 2484, 3193, 49, 6435, 5, 6, 13, 4077, 2782},
{1525, 22, 6435, 43, 6435, 1599, 16, 2622, 848, 548, 25, 480, 0, 0, 0, 2358, 464},
{495, 2330, 3, 17, 0, 514, 9, 516, 835, 2666, 13, 1634, 6435, 65, 6435, 16, 1539},
{2864, 4105, 0, 3, 20, 6435, 24, 3251, 2268, 28, 6435, 2748, 10, 6435, 0, 207, 1650},
}
},
{
"ZNF345_monomeric_Methyl-HT-SELEX_ID-3733",
17,
{
{254, 801, 91, 776, 9422, 9452, 2, 4046, 784, 2673, 2985, 4696, 64, 8654, 9410, 1, 1039},
{1056, 4430, 0, 9073, 18, 2, 9463, 2989, 4679, 2399, 2150, 640, 9103, 735, 32, 9463, 369},
{335, 49, 9425, 12, 78, 23, 1, 2021, 864, 3147, 1955, 3497, 385, 301, 190, 3, 146},
{8786, 4615, 5, 5, 11, 0, 2, 407, 3137, 1244, 2373, 631, 443, 793, 27, 4, 8913},
}
},
{
"ZBTB37_monomeric_HT-SELEX_ID-3931",
17,
{
{2829, 990, 348, 6, 523, 291, 2302, 3265, 209, 276, 4988, 173, 36, 153, 231, 6400, 1301},
{1621, 699, 228, 8212, 7756, 34, 1542, 2452, 203, 275, 8, 56, 8184, 8161, 17, 145, 2914},
{1771, 1544, 8139, 116, 0, 8198, 350, 2496, 1162, 318, 3227, 8228, 66, 32, 8211, 627, 727},
{2004, 6726, 442, 0, 18, 15, 4033, 14, 7911, 8032, 53, 3, 20, 39, 20, 1391, 3284},
}
},
{
"YY2_monomeric_HT-SELEX_ID-3886",
14,
{
{23211, 13728, 1550, 596, 116, 7, 0, 95014, 3, 1761, 494, 2, 18207, 41413},
{12709, 11673, 92715, 92513, 2, 94930, 95030, 0, 0, 14021, 7, 48, 1310, 7359},
{32850, 38124, 334, 2702, 94844, 69, 0, 6, 0, 2927, 0, 8, 76424, 20721},
{26266, 39138, 1120, 179, 200, 17, 0, 5, 95026, 87592, 95010, 95008, 13634, 25543},
}
},
{
"EGR1_monomeric_HT-SELEX_ID-0004",
14,
{
{461, 1166, 11, 39, 0, 0, 0, 1221, 0, 0, 0, 1308, 482, 510},
{391, 394, 1616, 0, 1630, 1645, 1642, 307, 1650, 0, 1654, 20, 458, 211},
{193, 3, 3, 2087, 0, 0, 0, 7, 0, 2156, 0, 160, 104, 181},
{648, 18, 6, 0, 0, 13, 34, 0, 1, 2, 13, 30, 596, 778},
}
},
{
"ZBTB12_monomeric_HT-SELEX_ID-3916",
14,
{
{5352, 134, 0, 0, 9, 3994, 5023, 10, 5, 0, 1, 603, 291, 2482},
{356, 3, 8389, 0, 0, 44, 8, 8389, 8389, 2, 8389, 1776, 4425, 2556},
{1667, 8389, 0, 50, 8389, 3177, 3331, 2, 0, 8389, 0, 8389, 419, 1777},
{1013, 46, 0, 8389, 6, 1174, 27, 9, 6, 0, 1, 98, 3964, 1575},
}
},
{
"ZSCAN1_monomeric_HT-SELEX_ID-3756",
17,
{
{18167, 11773, 17333, 5, 56655, 0, 56650, 264, 23337, 588, 2292, 1669, 39723, 46245, 56567, 38909, 20202},
{16254, 18326, 56, 56649, 0, 56660, 25, 55246, 18479, 56404, 637, 4509, 11581, 24548, 190, 10915, 13228},
{13578, 4732, 39311, 15, 21, 0, 38, 120, 14194, 121, 3584, 52300, 6753, 150, 210, 9726, 6326},
{8673, 30914, 0, 34, 0, 0, 4, 2829, 662, 291, 55173, 7052, 10043, 688, 109, 6962, 16916},
}
},
{
"ZNF12_monomeric_HT-SELEX_ID-3904",
17,
{
{861, 28, 700, 544, 1806, 7, 2457, 6, 138, 2, 45, 1, 1, 4686, 312, 4540, 58},
{910, 0, 91, 1625, 3468, 44, 468, 3266, 78, 1394, 61, 0, 706, 9, 1899, 2019, 22},
{5135, 5600, 3642, 3844, 323, 10, 2821, 768, 43, 0, 5610, 0, 0, 453, 5, 39, 5385},
{317, 46, 1803, 120, 677, 5610, 379, 2190, 5530, 5402, 20, 5616, 5562, 817, 3714, 974, 705},
}
},
{
"PAX3_monomeric_HT-SELEX_ID-1418",
13,
{
{5107, 9, 0, 574, 15, 747, 5107, 21, 185, 5107, 5107, 24, 265},
{155, 3298, 5107, 0, 13, 4, 4, 5107, 496, 11, 3, 30, 4073},
{650, 1809, 10, 5107, 16, 5107, 33, 0, 2205, 37, 9, 13, 860},
{903, 0, 202, 3, 5107, 41, 106, 6, 5107, 2, 0, 5107, 5107},
}
},
{
"PAX7_monomeric_HT-SELEX_ID-3586",
16,
{
{1223, 394, 0, 216, 0, 7305, 0, 128, 1, 1033, 2364, 5773, 46, 121, 7305, 1968},
{2280, 5042, 0, 5, 7305, 0, 7305, 2, 4741, 1944, 1001, 172, 19, 299, 70, 1677},
{1200, 2263, 7305, 0, 28, 0, 0, 7305, 2564, 508, 542, 1532, 71, 60, 145, 2101},
{2601, 468, 37, 7305, 690, 0, 430, 1, 0, 3821, 3400, 94, 7305, 7305, 595, 1560},
}
},
{
"ZNF345_monomeric_HT-SELEX_ID-3734",
17,
{
{117, 627, 95, 184, 3314, 3367, 0, 1682, 247, 925, 1005, 1595, 33, 3115, 3348, 0, 171},
{508, 394, 1, 3327, 3, 3, 3370, 876, 1236, 551, 687, 166, 3322, 198, 18, 3370, 2118},
{145, 36, 3346, 35, 104, 20, 1, 579, 457, 1508, 1085, 1322, 134, 83, 29, 1, 513},
{3017, 2988, 0, 0, 23, 0, 0, 232, 1430, 385, 592, 286, 166, 302, 13, 0, 1005},
}
},
{
"ZNF460_monomeric_HT-SELEX_ID-3911",
13,
{
{1131, 10105, 10105, 10, 8, 0, 8, 2, 55, 0, 3, 2379, 4008},
{6750, 769, 2628, 10105, 214, 10105, 10105, 10105, 10105, 10105, 10105, 722, 2902},
{1389, 1997, 139, 17, 10105, 0, 0, 0, 0, 0, 0, 10105, 1543},
{835, 444, 110, 26, 473, 1, 4, 3, 8, 4, 4, 250, 1651},
}
},
{
"ZIC5_monomeric_HT-SELEX_ID-3850",
16,
{
{6068, 555, 19266, 250, 147, 1311, 5, 67, 10, 2110, 2, 2536, 251, 5255, 52, 8073},
{6877, 3318, 2320, 21201, 21163, 20221, 21263, 21235, 17685, 21, 19607, 3844, 8, 9445, 1733, 11606},
{5212, 17329, 2765, 0, 58, 470, 0, 2, 0, 20412, 235, 3252, 21153, 1725, 19961, 792},
{3106, 5687, 0, 17, 57, 328, 1, 2, 3577, 23, 5843, 18007, 2, 10267, 2756, 5356},
}
},
{
"ZNF410_monomeric_HT-SELEX_ID-3721",
14,
{
{36595, 3904, 112511, 21417, 28001, 8, 2215, 112511, 65, 112511, 112511, 7, 112511, 27177},
{48404, 82848, 35, 18691, 112511, 112511, 112511, 290, 108, 132, 0, 24, 1103, 35830},
{23950, 483, 646, 20768, 914, 1, 75, 5690, 1189, 122, 1245, 0, 12653, 18823},
{3562, 29663, 1809, 51634, 1825, 4, 1435, 42, 112511, 0, 104, 112511, 4207, 30681},
}
},
{
"YY2_monomeric_Methyl-HT-SELEX_ID-3885",
14,
{
{2803, 1818, 339, 555, 117, 24, 8, 13151, 10, 203, 94, 1, 2209, 5756},
{1588, 890, 12719, 8266, 0, 13152, 13164, 15, 0, 1982, 14, 9, 149, 899},
{6325, 6928, 76, 4392, 12836, 0, 0, 12, 4, 310, 5, 3, 11029, 3312},
{2446, 4391, 230, 149, 386, 0, 0, 0, 13159, 12112, 13148, 13158, 1486, 3196},
}
},
{
"ELF3_monomeric_HT-SELEX_ID-3284",
13,
{
{54, 12, 9, 0, 58, 0, 0, 0, 302, 0, 7, 3, 84},
{97, 17, 2, 2, 3, 302, 1, 1, 0, 0, 0, 302, 75},
{112, 47, 302, 0, 302, 1, 302, 302, 1, 0, 302, 25, 120},
{40, 302, 8, 302, 0, 0, 0, 0, 0, 302, 1, 84, 23},
}
},
{
"PAX3_monomeric_HT-SELEX_ID-1413",
15,
{
{2, 69, 0, 2533, 0, 394, 4, 86, 640, 1688, 2533, 4, 41, 2533, 851},
{0, 12, 2533, 6, 2533, 13, 2533, 861, 267, 845, 34, 13, 68, 28, 364},
{2533, 0, 22, 6, 5, 2533, 4904, 10, 344, 516, 228, 5, 6, 42, 728},
{15, 2533, 252, 0, 253, 0, 16, 1576, 1282, 355, 460, 2533, 2533, 262, 590},
}
},
{
"SP2_monomeric_HT-SELEX_ID-3791",
17,
{
{256, 53, 613, 753, 54, 34, 14, 16, 4, 82, 0, 5, 23, 402, 22, 109, 150},
{308, 171, 76, 84, 127, 456, 774, 786, 788, 52, 795, 793, 774, 390, 679, 221, 203},
{123, 57, 0, 33, 791, 8, 1, 13, 22, 780, 0, 26, 0, 22, 1, 0, 88},
{106, 608, 180, 67, 43, 327, 0, 8, 12, 45, 18, 7, 27, 17, 101, 503, 352},
}
},
{
"PRDM4_monomeric_HT-SELEX_ID-3862",
17,
{
{1590, 9198, 8487, 313, 6987, 1, 4, 1, 164, 5, 15272, 16944, 134, 2154, 2737, 1737, 4164},
{9991, 195, 368, 16969, 3521, 1, 64, 428, 8, 16702, 1841, 451, 567, 1468, 15923, 10434, 14627},
{2408, 7868, 7954, 196, 3167, 17147, 6, 491, 11, 0, 1225, 97, 16771, 11154, 1843, 1554, 2704},
{6166, 554, 1144, 408, 3526, 110, 17171, 16693, 17093, 1158, 2246, 246, 585, 5073, 2648, 5825, 1862},
}
},
{
"GATA3_monomeric_Methyl-HT-SELEX_ID-3821",
12,
{
{3161, 4, 4721, 0, 4721, 4721, 641, 1121, 4721, 23, 36, 1587},
{63, 0, 1, 0, 14, 0, 4721, 195, 18, 25, 4721, 4},
{0, 4721, 5, 7, 0, 553, 1266, 4721, 12, 13, 22, 28},
{1560, 5, 4, 4721, 334, 148, 536, 0, 11, 4721, 40, 3134},
}
},
{
"POU5F1_monomeric_HT-SELEX_ID-3641",
16,
{
{2968, 6672, 3282, 208, 9770, 1, 3, 20, 8481, 9770, 9770, 42, 79, 9770, 4950, 758},
{2265, 1947, 374, 25, 0, 1, 3, 9770, 1, 2, 0, 0, 295, 793, 2607, 2337},
{2814, 3277, 931, 0, 0, 3, 9770, 332, 0, 1, 1, 0, 4478, 2216, 4820, 4395},
{1723, 3098, 6488, 9770, 0, 9770, 0, 5904, 9770, 1, 0, 9770, 5292, 2255, 709, 2280},
}
},
{
"POU5F1_monomeric_Methyl-HT-SELEX_ID-3639",
15,
{
{2817, 383, 377, 6474, 6474, 619, 20, 6474, 154, 4, 2, 753, 1136, 3748, 2232},
{1023, 1603, 100, 54, 43, 69, 5, 0, 36, 3, 6474, 11, 2569, 530, 987},
{2025, 239, 37, 76, 200, 232, 6, 8, 159, 6474, 4, 6474, 769, 2726, 1612},
{609, 4872, 6474, 205, 120, 6474, 6474, 8, 6474, 758, 18, 288, 2000, 375, 1645},
}
},
{
"ZNF660_monomeric_HT-SELEX_ID-3748",
17,
{
{7679, 4664, 0, 39, 15300, 3, 3695, 5761, 183, 31, 73, 15003, 3496, 2073, 28, 877, 9803},
{3303, 4794, 24, 0, 578, 24, 1248, 4151, 13769, 15611, 15697, 1322, 8693, 13506, 14847, 783, 1930},
{3528, 742, 0, 15692, 28, 0, 4840, 4132, 524, 36, 11, 1483, 1883, 1062, 7, 774, 4496},
{1193, 8773, 15700, 0, 146, 15685, 5920, 1659, 4801, 131, 12, 870, 5655, 3197, 2723, 15179, 1962},
}
},
{
"ELF3_monomeric_HT-SELEX_ID-3280",
13,
{
{347, 2037, 112, 2037, 2037, 7, 4, 6, 2037, 0, 41, 44, 581},
{679, 11, 63, 37, 307, 2037, 4, 4, 12, 14, 11, 1583, 446},
{822, 24, 8, 486, 403, 0, 2037, 2037, 0, 5, 2037, 217, 638},
{190, 93, 2037, 14, 0, 0, 0, 6, 0, 2037, 6, 454, 372},
}
},
{
"ZNF524_monomeric_HT-SELEX_ID-0048",
12,
{
{2350, 83, 109, 26, 45, 87, 160, 2203, 2371, 2, 18, 32},
{155, 2027, 2051, 2039, 48, 2356, 25, 303, 6, 2075, 2074, 2065},
{111, 58, 65, 78, 17, 102, 2764, 473, 5, 3, 6, 25},
{132, 61, 82, 41, 2731, 1241, 27, 243, 6, 11, 7, 25},
}
},
{
"SP2_monomeric_Methyl-HT-SELEX_ID-3790",
17,
{
{232, 65, 534, 791, 55, 10, 26, 10, 28, 78, 15, 16, 35, 290, 21, 140, 83},
{201, 125, 101, 131, 190, 208, 801, 802, 804, 85, 800, 805, 767, 511, 690, 112, 132},
{142, 26, 13, 30, 775, 18, 1, 12, 14, 790, 18, 5, 22, 16, 7, 35, 36},
{230, 659, 268, 98, 41, 599, 15, 22, 21, 87, 22, 0, 57, 26, 135, 592, 554},
}
},
{
"ZNF343_monomeric_Methyl-HT-SELEX_ID-3899",
17,
{
{1914, 657, 419, 0, 0, 16, 0, 8706, 117, 733, 2998, 857, 931, 1433, 726, 6188, 2395},
{3859, 6847, 7, 9286, 14, 16, 9283, 1085, 8879, 7379, 96, 8319, 432, 1467, 4925, 2699, 2255},
{2562, 190, 9114, 0, 7, 0, 0, 813, 251, 2719, 5664, 183, 9001, 8413, 362, 895, 3085},
{952, 2119, 5, 3, 9285, 9285, 6, 216, 1213, 3136, 528, 2750, 322, 1062, 4131, 1303, 1552},
}
},
{
"ZNF75A_monomeric_HT-SELEX_ID-0052",
12,
{
{13, 17, 2, 0, 2, 0, 0, 5, 0, 113, 3, 101},
{15, 109, 12, 3, 1, 1, 126, 125, 121, 0, 120, 9},
{145, 42, 3, 2, 3, 5, 0, 0, 0, 7, 0, 10},
{52, 7, 127, 125, 123, 125, 0, 4, 3, 2, 0, 6},
}
},
{
"ZNF281_monomeric_HT-SELEX_ID-3722",
12,
{
{326, 49, 97, 3, 155, 45, 0, 36, 79, 96, 116, 1452},
{428, 2098, 2104, 2129, 2036, 0, 2130, 2116, 2110, 2092, 2118, 495},
{1773, 19, 28, 0, 11, 0, 2, 0, 29, 151, 0, 36},
{367, 109, 10, 34, 35, 2137, 2, 0, 94, 215, 54, 167},
}
},
{
"ZNF449_monomeric_HT-SELEX_ID-3768",
15,
{
{542, 370, 10, 462, 5, 48, 1052, 6, 4, 522, 1601, 564, 1, 1601, 230},
{233, 210, 1601, 0, 1601, 0, 203, 8, 1601, 1079, 82, 128, 1601, 370, 203},
{629, 190, 0, 1601, 0, 1601, 86, 1601, 9, 11, 29, 1037, 0, 59, 663},
{196, 1601, 20, 4, 0, 0, 260, 166, 3, 14, 110, 67, 2, 203, 505},
}
},
{
"ZIC3_monomeric_HT-SELEX_ID-0041",
15,
{
{20, 163, 7, 7, 22, 0, 0, 0, 22, 4, 18, 3, 24, 3, 56},
{50, 32, 203, 204, 188, 209, 206, 142, 5, 178, 26, 0, 89, 2, 79},
{163, 43, 0, 3, 0, 0, 0, 0, 217, 6, 53, 225, 13, 214, 13},
{69, 0, 4, 7, 19, 0, 0, 61, 2, 29, 163, 3, 74, 23, 53},
}
},
{
"KLF3_monomeric_Methyl-HT-SELEX_ID-3796",
12,
{
{5169, 9424, 173, 4, 403, 161, 16054, 5398, 20, 3, 28, 6069},
{1466, 91, 16054, 16054, 92, 16054, 222, 634, 16054, 16054, 16054, 2555},
{8866, 6629, 6091, 14, 16054, 12, 8, 16054, 16, 12, 22, 3834},
{552, 29, 23, 18, 0, 67, 133, 67, 0, 1, 105, 3596},
}
},
{
"ELF3_monomeric_HT-SELEX_ID-3281",
13,
{
{245, 1714, 113, 403, 501, 0, 5, 0, 1714, 283, 0, 82, 443},
{781, 1, 7, 78, 4, 1714, 9, 1, 3, 14, 10, 1370, 430},
{554, 20, 36, 717, 1714, 0, 1714, 1714, 0, 0, 1714, 237, 564},
{135, 30, 1714, 997, 0, 0, 1, 3, 6, 1714, 0, 344, 277},
}
},
{
"GLIS2_monomeric_HT-SELEX_ID-0013",
14,
{
{74, 813, 3, 4, 7, 2, 56, 52, 412, 3, 459, 484, 407, 15},
{179, 94, 1072, 1074, 1074, 1087, 1061, 1056, 12, 1080, 36, 16, 265, 187},
{929, 130, 3, 0, 0, 0, 0, 1, 915, 28, 909, 234, 112, 1051},
{439, 1, 5, 1, 14, 0, 4, 99, 50, 69, 64, 228, 197, 63},
}
},
{
"ZNF75A_monomeric_HT-SELEX_ID-3891",
14,
{
{437, 133, 498, 57, 0, 109, 2, 0, 165, 1, 1331, 4, 998, 349},
{506, 147, 1331, 122, 1, 174, 1, 1331, 1331, 1331, 9, 1331, 333, 537},
{186, 1331, 426, 27, 0, 149, 0, 0, 7, 0, 7, 0, 253, 191},
{202, 259, 61, 1331, 1331, 1331, 1331, 19, 44, 0, 7, 0, 174, 254},
}
},
{
"ZBTB14_monomeric_HT-SELEX_ID-3912",
16,
{
{2589, 520, 474, 170, 687, 34, 132, 88, 132, 133, 5772, 20, 261, 1770, 987, 2262},
{637, 1610, 489, 6278, 77, 6305, 17, 779, 94, 6281, 1027, 5950, 35, 2745, 1423, 1450},
{2251, 749, 5607, 94, 5539, 38, 6309, 329, 6028, 69, 306, 3, 6289, 376, 4506, 1632},
{844, 4493, 890, 130, 353, 20, 5, 6067, 793, 29, 210, 875, 38, 2898, 1550, 976},
}
},
{
"ZNF704_monomeric_HT-SELEX_ID-3749",
12,
{
{7992, 17868, 107, 87, 68, 236, 6, 130, 41, 71, 1231, 16009},
{17554, 1643, 46953, 46953, 92, 1350, 46953, 46953, 75, 869, 28988, 5356},
{5462, 29085, 828, 67, 46953, 46953, 1345, 104, 46953, 46953, 1629, 17446},
{15945, 1204, 52, 38, 160, 24, 253, 55, 145, 84, 17965, 8142},
}
},
{
"KLF17_monomeric_HT-SELEX_ID-3819",
15,
{
{8969, 19057, 221, 144, 28922, 85, 7236, 4563, 19142, 827, 132, 221, 12266, 3892, 4465},
{14366, 9728, 30181, 30201, 197, 30107, 6958, 29153, 1076, 29551, 30200, 30199, 14825, 4873, 9629},
{3318, 2102, 122, 105, 84, 53, 24407, 104, 5176, 1410, 201, 80, 3845, 2368, 2851},
{3579, 2132, 114, 87, 2495, 423, 1243, 373, 8373, 220, 57, 233, 3318, 23588, 17959},
}
},
{
"ZNF580_monomeric_HT-SELEX_ID-3715",
17,
{
{30, 17, 0, 121, 10, 6, 12, 26, 18, 43, 39, 5, 4, 121, 6, 6, 16},
{106, 112, 35, 24, 121, 121, 113, 44, 61, 18, 99, 119, 21, 28, 120, 120, 110},
{43, 1, 3, 0, 1, 4, 4, 3, 10, 30, 27, 4, 4, 6, 0, 2, 8},
{7, 0, 121, 14, 1, 2, 6, 101, 34, 29, 6, 6, 123, 7, 2, 1, 18},
}
},
{
"ZNF771_monomeric_HT-SELEX_ID-3739",
15,
{
{1310, 1460, 110, 531, 192, 116, 4019, 4022, 3, 9, 4053, 116, 31, 1439, 848},
{662, 130, 4099, 368, 4093, 187, 76, 368, 4167, 4150, 83, 2445, 301, 445, 1093},
{1071, 2549, 102, 3778, 20, 20, 517, 81, 27, 1, 289, 130, 23, 2136, 936},
{1127, 438, 167, 485, 9, 4071, 55, 34, 18, 70, 13, 3498, 4093, 706, 1292},
}
},
{
"DUXA_monomeric_HT-SELEX_ID-3040",
11,
{
{63, 1563, 2676, 0, 0, 0, 2676, 2676, 10, 0, 2676},
{513, 0, 0, 1206, 1043, 1099, 0, 0, 1, 2676, 0},
{0, 1113, 0, 81, 651, 268, 29, 0, 11, 9, 0},
{2676, 0, 0, 1469, 1037, 2676, 0, 0, 2676, 0, 0},
}
},
{
"ZNF396_monomeric_HT-SELEX_ID-3771",
11,
{
{5190, 18, 0, 140, 8579, 10, 39, 18976, 18976, 18976, 868},
{6319, 386, 34, 61, 10397, 18976, 17, 83, 14, 10, 6161},
{7400, 15, 18976, 0, 3, 30, 18976, 919, 4, 0, 7977},
{67, 18976, 1, 18976, 33, 0, 170, 1959, 681, 598, 3970},
}
},
{
"KLF14_monomeric_HT-SELEX_ID-0022",
14,
{
{430, 1205, 526, 0, 1708, 2, 69, 0, 0, 0, 716, 32, 280, 649},
{215, 73, 1360, 1599, 136, 1596, 36, 1602, 1604, 1609, 961, 1463, 594, 741},
{966, 2280, 96, 10, 58, 0, 2939, 3, 3, 4, 1, 15, 89, 314},
{693, 71, 404, 248, 5, 2, 31, 0, 6, 65, 31, 559, 1041, 1670},
}
},
{
"ZNF787_monomeric_HT-SELEX_ID-3747",
15,
{
{103, 100, 130, 3, 0, 0, 488, 164, 8, 21, 23, 338, 22, 72, 82},
{87, 70, 548, 575, 7, 589, 70, 0, 57, 24, 21, 246, 571, 535, 357},
{89, 515, 13, 8, 3, 7, 74, 575, 5, 100, 94, 37, 42, 59, 116},
{492, 76, 0, 0, 585, 0, 36, 25, 585, 555, 563, 13, 35, 24, 190},
}
},
{
"ZNF821_monomeric_Methyl-HT-SELEX_ID-3750",
15,
{
{829, 567, 109, 2888, 106, 2137, 453, 2888, 36, 746, 112, 2888, 47, 1382, 527},
{760, 97, 100, 107, 2888, 2, 179, 27, 2888, 19, 51, 0, 2888, 50, 581},
{624, 2321, 2888, 433, 204, 751, 2888, 0, 0, 2143, 2888, 0, 5, 1506, 916},
{675, 261, 331, 81, 239, 229, 264, 0, 255, 136, 206, 0, 77, 172, 864},
}
},
{
"ONECUT1_monomeric_HT-SELEX_ID-3350",
12,
{
{2189, 1624, 13163, 0, 0, 15, 13163, 0, 0, 0, 1996, 3154},
{1755, 2456, 3, 6, 13163, 0, 0, 0, 13163, 1015, 3749, 3374},
{5746, 692, 0, 0, 0, 13163, 0, 0, 0, 13163, 4252, 3794},
{3473, 13163, 0, 13163, 0, 0, 0, 13163, 2954, 0, 3166, 2841},
}
},
{
"ONECUT2_monomeric_HT-SELEX_ID-3348",
12,
{
{1310, 165, 6549, 0, 0, 0, 6549, 0, 0, 0, 1463, 1172},
{648, 162, 0, 0, 6549, 0, 0, 0, 6549, 3316, 2498, 1572},
{2549, 77, 0, 0, 0, 6549, 0, 0, 0, 6549, 5086, 1516},
{2042, 6549, 0, 6549, 310, 0, 0, 6549, 1102, 639, 2101, 2288},
}
},
{
"ZNF784_monomeric_HT-SELEX_ID-0053",
10,
{
{35, 17, 450, 4, 1, 1, 450, 0, 0, 0},
{63, 100, 3, 450, 450, 14, 0, 450, 450, 16},
{450, 45, 1, 4, 1, 0, 2, 2, 0, 148},
{34, 450, 2, 0, 36, 450, 1, 0, 0, 450},
}
},
{
"KLF12_monomeric_Methyl-HT-SELEX_ID-3802",
12,
{
{174, 72, 34, 0, 83, 366, 0, 24, 0, 0, 0, 223},
{20, 5, 366, 366, 75, 25, 366, 5, 366, 366, 366, 66},
{141, 366, 107, 2, 366, 0, 0, 366, 0, 0, 1, 64},
{30, 10, 40, 0, 14, 2, 0, 3, 1, 2, 31, 143},
}
},
{
"EGR4_monomeric_Methyl-HT-SELEX_ID-3783",
13,
{
{1299, 2835, 45, 821, 0, 4, 0, 6981, 0, 1499, 86, 6981, 1686},
{2952, 4146, 6981, 27, 6981, 6981, 6981, 2470, 6981, 170, 6981, 1819, 3158},
{710, 80, 0, 6981, 3, 0, 15, 110, 1, 6981, 211, 2767, 610},
{2021, 216, 76, 543, 11, 1, 298, 24, 0, 683, 519, 626, 1527},
}
},
{
"GLIS2_monomeric_HT-SELEX_ID-3838",
14,
{
{2010, 8, 0, 91, 11, 439, 198, 1318, 0, 1140, 1807, 944, 13, 471},
{495, 2782, 2806, 2740, 2807, 2571, 2551, 4, 2774, 394, 73, 1453, 526, 1458},
{606, 2, 13, 0, 17, 0, 0, 1425, 0, 2355, 472, 273, 2526, 273},
{0, 0, 0, 121, 0, 34, 389, 146, 190, 30, 904, 1046, 157, 606},
}
},
{
"KLF15_monomeric_Methyl-HT-SELEX_ID-3794",
12,
{
{1982, 1748, 302, 6078, 0, 830, 0, 0, 0, 3192, 299, 1961},
{0, 8932, 8932, 2854, 8932, 0, 8932, 8932, 8932, 5740, 7052, 3042},
{6806, 0, 292, 0, 0, 8932, 0, 0, 0, 0, 84, 1138},
{196, 274, 641, 0, 0, 588, 0, 0, 602, 372, 1880, 2791},
}
},
{
"PAX7_monomeric_Methyl-HT-SELEX_ID-3582",
15,
{
{136, 756, 2076, 132, 170, 7124, 0, 61, 14, 2076, 4, 64, 0, 538, 566},
{1164, 306, 279, 180, 311, 2076, 0, 44, 2076, 6, 2076, 5, 1205, 623, 402},
{217, 977, 415, 134, 173, 1382, 2076, 0, 6, 135, 0, 2076, 871, 188, 359},
{559, 36, 365, 2076, 2076, 365, 23, 2076, 327, 9, 148, 6, 0, 2076, 748},
}
},
{
"EGR2_monomeric_HT-SELEX_ID-0005",
11,
{
{1157, 0, 295, 6, 24, 0, 2147, 0, 106, 4, 1731},
{679, 1551, 0, 1558, 1554, 1468, 110, 1573, 0, 1585, 157},
{94, 28, 3731, 25, 15, 38, 26, 2, 4034, 20, 542},
{142, 73, 222, 29, 13, 277, 2, 23, 171, 115, 430},
}
},
{
"OVOL1_monomeric_HT-SELEX_ID-3879",
14,
{
{6192, 9556, 8031, 15006, 0, 0, 1, 0, 0, 15006, 951, 3355, 1613, 2923},
{2530, 505, 793, 389, 15006, 15006, 0, 0, 0, 9, 5767, 3695, 6591, 3936},
{3015, 5450, 3334, 0, 0, 0, 15006, 4, 0, 0, 2465, 3415, 522, 4872},
{3269, 4724, 6974, 2100, 0, 0, 4, 15006, 15006, 0, 15006, 4541, 8415, 3275},
}
},
{
"ZNF580_monomeric_HT-SELEX_ID-3716",
17,
{
{450, 111, 134, 1508, 34, 36, 342, 255, 440, 278, 451, 594, 140, 135, 1504, 41, 40},
{951, 1451, 146, 84, 1525, 1517, 1234, 519, 541, 644, 427, 811, 1467, 138, 60, 1513, 1517},
{401, 80, 19, 20, 12, 27, 296, 79, 160, 224, 314, 355, 73, 18, 37, 3, 26},
{135, 195, 1493, 54, 24, 31, 397, 921, 380, 374, 329, 110, 156, 1497, 53, 18, 7},
}
},
{
"ELF3_monomeric_HT-SELEX_ID-3279",
17,
{
{2414, 372, 623, 585, 0, 8, 2554, 2565, 672, 26, 1392, 935, 713, 525, 625, 687, 717},
{42, 2367, 2110, 2366, 0, 0, 4, 0, 0, 185, 111, 628, 720, 637, 800, 710, 782},
{8, 440, 918, 8, 2557, 2559, 0, 0, 2300, 51, 798, 600, 522, 729, 638, 636, 659},
{289, 188, 0, 0, 8, 0, 0, 0, 0, 2298, 260, 397, 606, 670, 497, 527, 403},
}
},
{
"BCL6_monomeric_HT-SELEX_ID-3928",
16,
{
{308, 73, 19, 68, 828, 811, 5, 0, 22, 842, 80, 12, 842, 854, 290, 180},
{127, 471, 4, 476, 161, 183, 8, 869, 63, 31, 23, 18, 31, 5, 277, 176},
{304, 279, 871, 41, 45, 97, 12, 4, 800, 9, 858, 859, 95, 37, 65, 156},
{133, 293, 10, 802, 229, 265, 870, 47, 256, 49, 22, 46, 44, 81, 690, 361},
}
},
{
"ZNF821_monomeric_HT-SELEX_ID-3751",
15,
{
{2688, 2270, 270, 9906, 308, 8554, 1461, 9906, 269, 5589, 941, 9906, 203, 7094, 2038},
{3771, 1665, 375, 170, 9906, 863, 463, 24, 9906, 1673, 515, 280, 9906, 618, 2389},
{1056, 7636, 9906, 110, 46, 1352, 9906, 54, 118, 4317, 9906, 45, 48, 2812, 2528},
{2391, 745, 684, 120, 394, 730, 717, 0, 1117, 1627, 1708, 31, 669, 1175, 2951},
}
},
{
"PAX3_monomeric_Methyl-HT-SELEX_ID-3587",
16,
{
{362, 374, 1139, 2073, 33, 34, 1678, 5, 174, 90, 2073, 14, 143, 3, 590, 499},
{580, 1278, 238, 77, 34, 121, 396, 4, 56, 2073, 26, 2073, 4, 1004, 725, 457},
{529, 356, 934, 106, 32, 37, 442, 2073, 36, 25, 949, 7, 2073, 1070, 262, 404},
{603, 796, 92, 158, 2073, 2073, 235, 45, 2073, 587, 34, 311, 8, 11, 2073, 713},
}
},
{
"ZNF524_monomeric_HT-SELEX_ID-0049",
14,
{
{101, 10, 13, 38, 639, 963, 0, 1, 0, 148, 273, 388, 483, 220},
{774, 19, 823, 5, 93, 3, 865, 866, 863, 139, 269, 145, 725, 448},
{174, 4, 16, 1044, 300, 2, 0, 0, 0, 946, 330, 895, 259, 130},
{124, 1050, 132, 3, 113, 8, 0, 0, 5, 888, 894, 145, 391, 103},
}
},
{
"HOXD10_monomeric_Methyl-HT-SELEX_ID-2922",
10,
{
{3360, 20, 0, 872, 0, 16146, 16146, 16146, 16146, 3025},
{304, 53, 16146, 5, 0, 0, 0, 2, 3758, 6059},
{12787, 0, 0, 16146, 0, 2, 0, 0, 2009, 2526},
{0, 16146, 0, 0, 16146, 1830, 0, 23, 4568, 4536},
}
},
{
"NR4A2_monomeric_HT-SELEX_ID-0689",
11,
{
{1626, 775, 868, 7329, 7417, 7388, 41, 62, 67, 18, 7500},
{1873, 2797, 890, 9, 0, 13, 99, 113, 131, 8059, 19},
{1684, 1960, 835, 297, 19, 21, 7738, 8077, 480, 56, 394},
{6329, 5661, 6494, 165, 81, 2, 909, 91, 7361, 171, 43},
}
},
{
"GATA3_monomeric_HT-SELEX_ID-3823",
11,
{
{983, 24, 2075, 4, 2075, 2075, 0, 2075, 130, 158, 684},
{657, 29, 17, 31, 48, 62, 1108, 78, 100, 2075, 39},
{1, 2075, 30, 9, 29, 0, 2075, 69, 139, 126, 419},
{433, 16, 26, 2075, 57, 2, 0, 6, 2075, 22, 1391},
}
},
{
"ETV2_monomeric_HT-SELEX_ID-0103",
11,
{
{1184, 1184, 57, 116, 0, 0, 1184, 1184, 846, 18, 742},
{251, 10, 1184, 1184, 0, 0, 0, 1, 2, 440, 161},
{398, 23, 109, 3, 1184, 1184, 0, 0, 337, 66, 441},
{369, 5, 0, 0, 0, 0, 0, 143, 0, 1184, 231},
}
},
{
"YY1_monomeric_HT-SELEX_ID-3884",
17,
{
{105, 166, 109, 0, 607, 0, 62, 6, 0, 33, 172, 244, 16, 242, 265, 219, 167},
{295, 23, 563, 606, 5, 1, 272, 0, 0, 2, 29, 29, 526, 82, 71, 65, 82},
{118, 508, 22, 0, 1, 0, 69, 55, 1, 380, 564, 262, 137, 126, 78, 47, 108},
{87, 141, 12, 0, 1, 606, 203, 587, 607, 515, 68, 71, 155, 155, 192, 275, 250},
}
},
{
"BCL6_monomeric_Methyl-HT-SELEX_ID-3926",
16,
{
{548, 136, 24, 94, 1453, 1355, 10, 2, 136, 1504, 199, 45, 1452, 1456, 481, 346},
{225, 964, 8, 1430, 254, 313, 0, 1493, 280, 10, 0, 88, 75, 40, 537, 223},
{528, 259, 1501, 42, 110, 126, 0, 1, 434, 3, 1469, 1464, 145, 54, 153, 287},
{202, 457, 22, 1454, 1168, 663, 1505, 107, 1331, 4, 86, 150, 168, 194, 1175, 648},
}
},
{
"PAX3_monomeric_HT-SELEX_ID-3589",
16,
{
{153, 156, 465, 925, 22, 31, 480, 4, 78, 29, 925, 4, 108, 0, 295, 211},
{277, 601, 142, 62, 36, 102, 445, 2, 46, 925, 4, 925, 15, 434, 409, 223},
{278, 209, 459, 78, 14, 29, 151, 925, 10, 5, 24, 0, 925, 491, 139, 198},
{217, 324, 37, 111, 925, 925, 59, 12, 925, 230, 22, 179, 5, 7, 925, 293},
}
},
{
"GLIS1_monomeric_HT-SELEX_ID-3837",
15,
{
{101, 1032, 19, 11, 182, 1, 211, 5, 1100, 20, 423, 736, 477, 70, 309},
{393, 355, 1162, 1169, 1058, 1170, 1122, 1158, 38, 1155, 285, 130, 596, 352, 542},
{324, 189, 0, 4, 4, 6, 5, 5, 355, 37, 943, 261, 100, 992, 105},
{350, 14, 29, 0, 183, 6, 0, 29, 19, 20, 160, 364, 326, 131, 211},
}
},
{
"KLF3_monomeric_HT-SELEX_ID-3797",
11,
{
{7717, 24771, 1442, 298, 26757, 2261, 4245, 202, 83, 77, 17029},
{2655, 615, 43259, 43259, 707, 43259, 334, 43259, 43259, 43259, 10099},
{26568, 18489, 1954, 248, 16503, 21, 43259, 31, 29, 48, 1514},
{6319, 207, 705, 335, 419, 1409, 1212, 0, 0, 1218, 14617},
}
},
{
"ZNF177_monomeric_Methyl-HT-SELEX_ID-3905",
17,
{
{5066, 520, 10636, 3522, 42875, 8, 6, 297, 36202, 21236, 15845, 4388, 2316, 16969, 22690, 19286, 51414},
{21261, 3119, 8419, 42, 20, 14, 51414, 1922, 9988, 485, 14541, 5382, 3889, 18529, 13022, 23721, 30},
{15911, 3507, 6982, 51414, 8539, 15, 7, 9231, 3644, 27543, 15954, 28608, 30076, 7967, 11385, 5838, 4421},
{9176, 51414, 25376, 1973, 9, 51414, 346, 42183, 1580, 2150, 5074, 13035, 15133, 7950, 4317, 2569, 113},
}
},
{
"LBX2_monomeric_HT-SELEX_ID-2840",
10,
{
{2358, 0, 0, 10403, 10403, 0, 0, 10403, 5317, 156},
{4408, 10403, 4872, 0, 0, 0, 0, 0, 888, 6437},
{3087, 0, 0, 0, 0, 0, 0, 0, 3447, 2070},
{550, 0, 5531, 0, 0, 10403, 10403, 0, 750, 1741},
}
},
{
"ELF3_monomeric_HT-SELEX_ID-3282",
12,
{
{206, 1409, 375, 740, 3, 1, 7, 1409, 2143, 12, 55, 332},
{418, 0, 48, 20, 1409, 0, 0, 1, 10, 0, 1101, 362},
{293, 64, 90, 670, 0, 1409, 1409, 0, 8, 1409, 115, 522},
{491, 1061, 1409, 15, 0, 0, 11, 7, 1409, 0, 309, 193},
}
},
{
"LMX1B_monomeric_HT-SELEX_ID-3061",
11,
{
{1894, 2005, 1109, 0, 0, 4064, 4064, 0, 0, 4064, 2319},
{617, 680, 548, 599, 0, 0, 0, 0, 0, 12, 785},
{890, 756, 936, 190, 0, 0, 0, 0, 0, 0, 350},
{663, 2058, 2955, 3465, 4064, 0, 0, 4064, 4064, 0, 609},
}
},
{
"IRF6_monomeric_HT-SELEX_ID-3447",
9,
{
{2652, 67, 0, 48, 2652, 2314, 2652, 0, 98},
{164, 2652, 2652, 5, 0, 0, 0, 2652, 368},
{648, 62, 22, 2652, 0, 9, 17, 12, 7},
{89, 561, 19, 9, 26, 338, 2, 0, 2284},
}
},
{
"GLI2_monomeric_HT-SELEX_ID-0011",
12,
{
{348, 128, 16, 1437, 6, 0, 1437, 5, 709, 314, 671, 843},
{184, 1437, 10, 148, 1437, 1437, 21, 1437, 386, 1437, 117, 221},
{1437, 116, 1437, 29, 6, 8, 6, 9, 233, 92, 215, 1437},
{203, 83, 36, 15, 8, 4, 14, 5, 109, 137, 1437, 308},
}
},
{
"CENPB_monomeric_HT-SELEX_ID-0058",
15,
{
{685, 100, 2, 173, 12, 2209, 297, 1706, 1293, 2168, 3686, 284, 872, 5580, 5580},
{5580, 5580, 5580, 186, 5580, 629, 433, 1638, 1767, 822, 694, 5580, 85, 582, 286},
{3, 4, 1, 5580, 1423, 1147, 0, 1157, 1479, 760, 1893, 11, 5580, 61, 59},
{734, 144, 14, 210, 2557, 1595, 5580, 1079, 1041, 1830, 597, 100, 0, 1903, 201},
}
},
{
"FOXI1_monomeric_HT-SELEX_ID-3392",
12,
{
{66, 82, 7, 20, 0, 82, 82, 82, 0, 82, 82, 24},
{5, 4, 24, 0, 0, 9, 6, 0, 82, 4, 25, 12},
{0, 11, 10, 82, 0, 8, 0, 0, 0, 7, 7, 3},
{13, 15, 41, 1, 82, 0, 10, 0, 0, 7, 4, 43},
}
},
{
"ZNF449_monomeric_HT-SELEX_ID-3767",
10,
{
{354, 6, 0, 64, 9, 0, 779, 779, 0, 81},
{101, 779, 24, 779, 779, 779, 25, 47, 779, 779},
{425, 12, 779, 91, 171, 19, 2, 0, 2, 72},
{61, 56, 0, 46, 0, 0, 41, 0, 0, 16},
}
},
{
"ZFP1_monomeric_HT-SELEX_ID-3898",
15,
{
{1335, 716, 2909, 630, 800, 7262, 1, 7251, 312, 37, 142, 6741, 1801, 840, 1611},
{3056, 497, 1121, 2421, 2049, 180, 460, 325, 7232, 7358, 6851, 230, 632, 6986, 2072},
{1438, 280, 1404, 471, 1416, 302, 77, 128, 253, 54, 530, 344, 6785, 208, 585},
{1555, 7034, 6315, 6731, 6668, 72, 7277, 324, 310, 92, 2088, 2494, 738, 647, 3115},
}
},
{
"ZNF276_monomeric_HT-SELEX_ID-3742",
17,
{
{1855, 2505, 6363, 11001, 10631, 900, 2875, 2625, 4012, 37, 1545, 9760, 1356, 5379, 218, 5045, 388},
{2978, 419, 572, 173, 666, 69, 915, 1178, 2661, 67, 803, 4134, 955, 2686, 2248, 358, 11002},
{4177, 950, 758, 291, 1263, 10707, 10440, 2162, 2384, 11003, 348, 1946, 2343, 789, 5914, 305, 81},
{1997, 10392, 8920, 477, 135, 78, 426, 5043, 1950, 54, 10270, 67, 6354, 2153, 2628, 5795, 29},
}
},
{
"ZSCAN5A_monomeric_HT-SELEX_ID-3759",
17,
{
{3916, 4000, 2792, 2334, 1670, 747, 998, 2380, 6699, 2289, 4463, 347, 15384, 16091, 15058, 3536, 4688},
{5661, 6708, 1345, 1038, 15082, 15901, 15475, 9397, 13734, 15544, 13989, 15897, 502, 15, 348, 1395, 10739},
{3580, 2703, 14535, 1979, 3772, 119, 421, 1850, 4003, 251, 4541, 17, 2638, 2, 3963, 4818, 697},
{2953, 8498, 4787, 15143, 190, 12, 1180, 5852, 2720, 482, 3043, 430, 255, 37, 122, 6361, 2897},
}
},
{
"ELK3_monomeric_HT-SELEX_ID-3313",
10,
{
{24461, 721, 143, 0, 0, 24461, 24461, 3019, 644, 6617},
{1757, 24461, 24461, 0, 0, 108, 143, 1165, 5565, 3591},
{10354, 1282, 4, 24461, 24461, 7, 42, 24461, 1009, 9695},
{3376, 133, 7, 0, 524, 6, 2391, 158, 24461, 4558},
}
},
{
"ZNF282_monomeric_HT-SELEX_ID-3896",
14,
{
{215, 332, 96, 11, 12, 10, 596, 32, 429, 859, 0, 859, 41, 87},
{189, 253, 123, 859, 859, 859, 264, 557, 131, 143, 859, 482, 859, 101},
{168, 136, 73, 8, 0, 4, 8, 39, 183, 8, 0, 18, 42, 401},
{286, 859, 859, 6, 0, 37, 110, 303, 117, 2, 19, 58, 18, 270},
}
},
{
"ZIC4_monomeric_Methyl-HT-SELEX_ID-3847",
15,
{
{554, 7739, 1210, 2023, 4965, 48, 3655, 238, 5904, 65, 1144, 488, 2949, 15, 3859},
{3074, 2117, 12026, 11362, 6949, 12699, 11224, 6119, 0, 9301, 2466, 0, 1363, 1596, 5413},
{4658, 4508, 0, 467, 182, 11, 78, 0, 10473, 295, 2629, 12453, 424, 11275, 770},
{4438, 0, 605, 602, 2538, 0, 73, 6528, 0, 3197, 6485, 0, 11614, 3332, 2683},
}
},
{
"FOXO3_monomeric_HT-SELEX_ID-0430",
8,
{
{21, 0, 532, 532, 532, 15, 532, 317},
{0, 0, 16, 1, 10, 532, 11, 12},
{532, 13, 5, 0, 0, 0, 0, 36},
{0, 532, 1, 0, 0, 3, 0, 215},
}
},
{
"NR2F1_monomeric_HT-SELEX_ID-0819",
13,
{
{4802, 7266, 6333, 8496, 0, 0, 0, 0, 12059, 5116, 3229, 3276, 5681},
{11446, 1692, 387, 0, 30, 0, 0, 12059, 0, 3055, 2966, 2470, 2912},
{3276, 1153, 4869, 3791, 12059, 12059, 0, 0, 91, 1618, 4395, 3886, 36863},
{3980, 1948, 469, 0, 0, 0, 12059, 0, 0, 2270, 1469, 2427, 3466},
}
},
{
"SOX12_monomeric_HT-SELEX_ID-3422",
11,
{
{854, 153, 48, 47, 854, 854, 0, 854, 854, 129, 198},
{267, 854, 854, 26, 26, 2, 854, 0, 91, 211, 210},
{109, 58, 34, 854, 2, 4, 0, 0, 44, 57, 305},
{138, 78, 56, 48, 1, 0, 3, 0, 20, 854, 141},
}
},
{
"FOXD2_monomeric_HT-SELEX_ID-3374",
13,
{
{1404, 865, 2183, 5995, 2482, 2608, 148, 5995, 5995, 5995, 0, 5995, 2400},
{1834, 2406, 36, 92, 1208, 101, 1005, 658, 209, 0, 5995, 53, 1003},
{2314, 309, 3, 1294, 752, 5995, 0, 11, 17, 25, 0, 125, 515},
{442, 3589, 3812, 23, 1553, 6, 5995, 11, 11, 33, 2297, 209, 2076},
}
},
{
"TBX20_monomeric_HT-SELEX_ID-0272",
15,
{
{3346, 2812, 4086, 3995, 8149, 1248, 0, 24, 8, 258, 216, 8149, 5875, 3508, 1838},
{2447, 1749, 1898, 697, 69, 484, 35, 465, 0, 548, 1078, 9, 664, 3203, 1543},
{7268, 1814, 2103, 1807, 721, 8149, 8149, 104, 8149, 43, 8149, 21, 395, 2410, 4919},
{2357, 1774, 2165, 1650, 365, 635, 51, 8149, 25, 8149, 2149, 37, 1216, 1439, 4768},
}
},
{
"SPIC_monomeric_HT-SELEX_ID-0125",
14,
{
{144, 162, 186, 194, 171, 30, 88, 0, 13, 204, 192, 13, 45, 115},
{83, 31, 25, 9, 0, 75, 59, 8, 0, 7, 31, 0, 24, 36},
{68, 70, 13, 0, 0, 181, 48, 217, 232, 0, 13, 231, 17, 9},
{72, 40, 18, 4, 75, 13, 0, 3, 26, 16, 8, 0, 194, 19},
}
},
{
"GABPA_monomeric_HT-SELEX_ID-0116",
10,
{
{386, 13, 15, 0, 0, 386, 386, 74, 6, 156},
{96, 386, 386, 0, 2, 2, 1, 16, 65, 27},
{138, 17, 0, 386, 386, 0, 14, 386, 19, 132},
{30, 3, 1, 0, 4, 0, 92, 0, 386, 70},
}
},
{
"IRF5_monomeric_HT-SELEX_ID-0150",
11,
{
{819, 1844, 388, 59, 9, 1844, 1844, 1844, 38, 106, 982},
{439, 177, 1844, 1844, 11, 0, 0, 28, 1844, 973, 398},
{147, 158, 181, 1, 1844, 4, 7, 0, 93, 45, 266},
{440, 115, 351, 34, 0, 0, 219, 0, 13, 871, 198},
}
},
{
"POU4F1_monomeric_HT-SELEX_ID-0222",
14,
{
{2418, 153, 1032, 1720, 2950, 91, 2811, 2915, 465, 390, 2825, 3181, 276, 1054},
{1035, 236, 376, 1661, 47, 15, 102, 124, 106, 72, 668, 36, 359, 652},
{1085, 125, 3857, 29, 25, 15, 145, 144, 129, 262, 696, 54, 220, 3454},
{949, 3553, 750, 76, 139, 3511, 1316, 638, 3201, 3218, 1116, 15, 3102, 1576},
}
},
{
"ONECUT1_monomeric_HT-SELEX_ID-1421",
11,
{
{16728, 3242, 8538, 20, 109, 2051, 8538, 66, 8538, 5409, 2803},
{8538, 25, 32, 27, 8538, 56, 34, 47, 276, 1680, 1555},
{3439, 5296, 139, 12, 27, 6487, 88, 23, 283, 582, 712},
{7221, 22, 27, 8538, 109, 30, 96, 8538, 1508, 3129, 3469},
}
},
{
"HINFP1_monomeric_HT-SELEX_ID-0016",
12,
{
{23, 285, 276, 1, 0, 0, 0, 0, 0, 1, 85, 77},
{340, 131, 45, 388, 14, 0, 404, 413, 31, 395, 55, 84},
{106, 113, 217, 97, 484, 0, 13, 0, 472, 15, 188, 154},
{100, 53, 17, 7, 10, 470, 0, 3, 21, 12, 97, 107},
}
},
{
"PAX4_monomeric_HT-SELEX_ID-3607",
17,
{
{12, 61, 8, 11, 23, 17, 61, 0, 7, 0, 32, 2, 7, 61, 23, 8, 17},
{21, 9, 16, 13, 0, 61, 0, 61, 1, 61, 10, 16, 32, 3, 12, 30, 10},
{19, 16, 10, 5, 0, 0, 0, 0, 61, 14, 6, 2, 29, 26, 16, 0, 61},
{9, 6, 61, 61, 61, 25, 0, 12, 0, 2, 29, 61, 7, 6, 10, 31, 5},
}
},
{
"POU6F2_monomeric_HT-SELEX_ID-0230",
10,
{
{465, 149, 98, 3912, 5350, 2, 17, 5350, 1320, 2084},
{1752, 5350, 30, 1438, 26, 0, 12, 28, 1197, 1091},
{3597, 127, 78, 9, 0, 0, 6, 15, 2148, 736},
{203, 221, 5350, 0, 9, 5350, 5350, 17, 685, 1439},
}
},
{
"ZBTB7A_monomeric_HT-SELEX_ID-0037",
12,
{
{30, 47, 0, 21, 177, 0, 3, 177, 0, 42, 29, 84},
{35, 39, 177, 0, 43, 177, 177, 12, 177, 177, 28, 37},
{69, 177, 17, 177, 1, 0, 6, 0, 0, 9, 88, 35},
{43, 28, 0, 0, 8, 2, 5, 6, 0, 12, 32, 19},
}
},
{
"SOX14_monomeric_HT-SELEX_ID-3414",
10,
{
{265, 68, 44, 594, 594, 4, 594, 594, 0, 75},
{594, 594, 18, 8, 13, 594, 0, 17, 2, 67},
{214, 44, 594, 27, 0, 10, 0, 0, 16, 372},
{182, 99, 70, 37, 19, 17, 0, 5, 594, 80},
}
},
{
"PAX4_monomeric_HT-SELEX_ID-3604",
17,
{
{220, 186, 129, 1064, 0, 36, 0, 583, 54, 35, 1064, 352, 99, 249, 261, 408, 66},
{262, 130, 666, 259, 1064, 7, 1064, 127, 382, 475, 7, 324, 461, 38, 651, 167, 684},
{140, 175, 14, 17, 0, 1064, 189, 114, 16, 589, 390, 245, 23, 1064, 109, 378, 45},
{442, 1064, 398, 4, 104, 1, 9, 481, 1064, 31, 6, 143, 603, 300, 43, 111, 380},
}
},
{
"LBX2_monomeric_HT-SELEX_ID-2838",
12,
{
{228, 329, 3715, 4550, 15, 0, 5225, 5132, 0, 341, 4711, 945},
{5005, 2256, 1381, 374, 806, 50, 0, 67, 1252, 606, 422, 1282},
{372, 265, 187, 1824, 13, 0, 82, 922, 654, 458, 1263, 1921},
{149, 3722, 199, 0, 5145, 5244, 0, 13, 4986, 5021, 173, 1076},
}
},
{
"HOMEZ_monomeric_HT-SELEX_ID-0139",
12,
{
{914, 1492, 1492, 1492, 39, 23, 1492, 297, 177, 1009, 1492, 850},
{172, 28, 18, 71, 1492, 28, 0, 22, 105, 41, 357, 211},
{189, 73, 55, 4, 8, 1492, 9, 101, 168, 57, 197, 74},
{216, 226, 176, 190, 0, 63, 9, 1492, 1041, 384, 2166, 357},
}
},
{
"DUXA_monomeric_HT-SELEX_ID-0484",
13,
{
{224, 241, 655, 1014, 136, 12, 23, 1014, 1014, 0, 0, 1014, 364},
{313, 285, 5, 6, 394, 392, 344, 56, 7, 1, 1014, 29, 178},
{194, 111, 359, 11, 125, 193, 116, 47, 10, 5, 3, 52, 283},
{283, 1014, 12, 5, 620, 417, 1014, 22, 7, 1014, 108, 92, 189},
}
},
{
"ELF5_monomeric_HT-SELEX_ID-3286",
12,
{
{310, 1783, 692, 370, 491, 0, 0, 1783, 1783, 442, 152, 507},
{300, 105, 1091, 1783, 1783, 0, 5, 5, 11, 48, 604, 284},
{939, 123, 300, 460, 72, 1783, 1783, 0, 10, 1783, 152, 555},
{234, 317, 139, 15, 6, 0, 39, 16, 60, 14, 1783, 438},
}
},
{
"ONECUT2_monomeric_HT-SELEX_ID-1420",
14,
{
{547, 302, 435, 816, 1469, 0, 74, 288, 1469, 23, 1469, 959, 383, 324},
{280, 514, 1469, 0, 17, 23, 1469, 15, 15, 11, 58, 348, 335, 390},
{317, 322, 595, 1469, 101, 0, 4, 1181, 5, 0, 89, 142, 158, 308},
{326, 332, 234, 33, 48, 1469, 42, 3, 30, 1469, 181, 511, 594, 447},
}
},
{
"OSR1_monomeric_HT-SELEX_ID-3720",
10,
{
{1028, 448, 0, 4, 4890, 10, 0, 62, 407, 1102},
{1302, 235, 4890, 99, 83, 4890, 2103, 4, 612, 545},
{717, 4890, 0, 0, 38, 0, 5, 4890, 504, 1512},
{1843, 17, 18, 4890, 444, 0, 2787, 24, 4890, 1731},
}
},
{
"ZNF177_monomeric_HT-SELEX_ID-3906",
17,
{
{1279, 213, 2203, 1368, 7445, 13, 4, 103, 7190, 6782, 3241, 1466, 932, 4089, 4691, 4259, 13709},
{5258, 807, 8580, 30, 8, 7, 13709, 251, 3205, 370, 4247, 1296, 1293, 4972, 3217, 5742, 169},
{3654, 357, 2005, 13709, 6264, 16, 5, 9615, 1642, 5476, 4307, 7650, 7755, 2228, 3903, 2498, 2399},
{3518, 13709, 5129, 235, 2, 13709, 157, 4094, 1672, 1080, 1913, 3297, 3729, 2419, 1899, 1210, 99},
}
},
{
"ETV6_monomeric_HT-SELEX_ID-0108",
10,
{
{9414, 342, 1476, 7, 21, 6687, 6687, 768, 184, 2049},
{6562, 2394, 6379, 0, 0, 0, 13, 52, 834, 342},
{4684, 4292, 397, 6687, 6687, 7, 32, 6687, 233, 3205},
{2002, 441, 308, 13, 22, 0, 41, 0, 6687, 1091},
}
},
{
"GLI2_monomeric_HT-SELEX_ID-0010",
14,
{
{493, 8874, 366, 20, 8874, 27, 2879, 951, 8874, 3084, 2751, 3073, 2434, 1913},
{514, 2471, 8874, 8874, 1040, 8874, 5995, 8874, 201, 8874, 1627, 1286, 3219, 3195},
{8874, 1540, 16, 25, 642, 17, 41, 177, 1575, 2189, 3679, 2058, 1040, 8874},
{1138, 16, 79, 26, 1034, 2, 13, 1193, 267, 2103, 818, 2457, 2181, 2154},
}
},
{
"POU5F1_monomeric_HT-SELEX_ID-1406",
10,
{
{243, 1162, 16, 38, 14, 582, 62, 1162, 82, 917},
{115, 18, 64, 11, 1162, 19, 1162, 0, 20, 40},
{38, 16, 14, 1162, 13, 1162, 27, 60, 19, 135},
{918, 56, 1162, 57, 504, 28, 61, 6, 1162, 245},
}
},
{
"ZNF263_monomeric_HT-SELEX_ID-3766",
10,
{
{454, 76, 0, 76, 63, 38, 0, 7, 203, 224},
{561, 129, 47, 614, 1525, 43, 1525, 1525, 1525, 498},
{395, 1525, 0, 1525, 0, 0, 0, 5, 53, 320},
{115, 18, 1525, 38, 15, 1525, 51, 0, 119, 483},
}
},
{
"LMX1B_monomeric_Methyl-HT-SELEX_ID-3060",
8,
{
{92, 117, 82, 0, 0, 0, 966, 841},
{966, 0, 966, 0, 30, 11, 0, 24},
{17, 151, 25, 966, 0, 0, 4, 99},
{78, 966, 0, 0, 966, 966, 0, 125},
}
},
{
"ARGFX_monomeric_HT-SELEX_ID-3047",
10,
{
{3893, 2558, 270, 16589, 16589, 0, 0, 16589, 10340, 6983},
{1750, 16589, 1130, 46, 0, 0, 44, 499, 563, 4098},
{4467, 1748, 96, 0, 0, 0, 0, 1492, 6249, 2351},
{6479, 4423, 16589, 4, 0, 16589, 16589, 1048, 900, 3158},
}
},
{
"SPIB_monomeric_HT-SELEX_ID-3277",
12,
{
{1140, 1388, 942, 370, 551, 85, 7, 1933, 1933, 10, 63, 535},
{347, 169, 188, 438, 1292, 22, 13, 7, 9, 301, 189, 207},
{793, 246, 367, 1933, 641, 1933, 1933, 0, 0, 1933, 21, 775},
{780, 544, 991, 197, 49, 0, 27, 0, 0, 0, 1933, 415},
}
},
{
"SPIB_monomeric_HT-SELEX_ID-3278",
13,
{
{6722, 12315, 8461, 6596, 3645, 5254, 1163, 3, 12315, 12315, 1182, 1325, 3860},
{2412, 940, 120, 552, 2720, 7061, 0, 0, 0, 0, 3745, 3100, 1915},
{5592, 3026, 205, 1199, 12315, 3784, 12315, 12315, 0, 0, 12315, 919, 3769},
{3081, 5379, 3853, 5718, 536, 328, 6, 27, 21, 171, 81, 12315, 2771},
}
},
{
"ZBTB26_monomeric_HT-SELEX_ID-3754",
12,
{
{1735, 3379, 64, 0, 6, 5296, 87, 5296, 5296, 5296, 5296, 1753},
{660, 1918, 0, 5296, 2407, 63, 0, 1, 232, 1611, 1023, 988},
{1664, 817, 81, 0, 155, 268, 5296, 0, 371, 1121, 1870, 1481},
{1238, 1385, 5296, 0, 2890, 95, 0, 0, 1034, 1766, 911, 1074},
}
},
{
"ZNF501_monomeric_HT-SELEX_ID-3743",
15,
{
{150, 118, 109, 37, 117, 717, 17, 69, 22, 16, 710, 686, 122, 486, 152},
{308, 206, 121, 688, 170, 60, 729, 50, 732, 52, 97, 197, 697, 170, 341},
{161, 435, 559, 112, 686, 7, 10, 726, 8, 735, 22, 47, 58, 123, 103},
{121, 123, 65, 66, 49, 51, 40, 17, 36, 26, 126, 62, 37, 104, 145},
}
},
{
"ZBTB2_monomeric_HT-SELEX_ID-3933",
12,
{
{1412, 1088, 713, 924, 701, 0, 0, 6, 0, 3847, 5096, 1289},
{721, 1264, 1085, 1382, 4395, 5096, 472, 5, 5, 62, 1466, 2431},
{1535, 1096, 359, 223, 14, 11, 5096, 5096, 0, 226, 986, 514},
{1428, 5096, 5096, 5096, 54, 0, 0, 346, 5096, 1249, 993, 861},
}
},
{
"IRF6_monomeric_Methyl-HT-SELEX_ID-3446",
9,
{
{576, 64, 0, 46, 576, 144, 576, 1, 37},
{56, 576, 576, 23, 20, 31, 34, 576, 409},
{87, 77, 0, 576, 0, 0, 14, 8, 21},
{0, 48, 23, 0, 18, 432, 0, 0, 167},
}
},
{
"YY2_monomeric_HT-SELEX_ID-0034",
11,
{
{137, 198, 53, 9, 20, 12, 0, 559, 9, 70, 338},
{90, 71, 559, 559, 36, 559, 559, 7, 0, 84, 32},
{239, 90, 41, 21, 559, 1, 0, 9, 0, 68, 114},
{93, 200, 181, 14, 17, 0, 5, 23, 559, 338, 221},
}
},
{
"POU6F2_monomeric_HT-SELEX_ID-0228",
10,
{
{1848, 714, 239, 75, 1192, 3297, 0, 0, 3297, 1268},
{321, 1181, 3297, 64, 2105, 75, 4, 12, 27, 546},
{582, 2116, 219, 114, 50, 0, 0, 41, 22, 205},
{546, 266, 257, 3297, 81, 21, 3297, 3297, 53, 1278},
}
},
{
"ZBTB37_monomeric_Methyl-HT-SELEX_ID-3930",
17,
{
{709, 725, 3602, 107, 58, 1215, 770, 1323, 1190, 642, 632, 3636, 120, 78, 1139, 371, 1324},
{700, 2289, 393, 3877, 3726, 153, 3372, 537, 1257, 716, 2545, 150, 3892, 3840, 114, 2937, 804},
{690, 168, 1698, 161, 1667, 3637, 877, 2514, 509, 359, 188, 1119, 89, 369, 3596, 475, 2357},
{1809, 1358, 165, 141, 35, 32, 942, 265, 951, 2189, 1163, 69, 91, 101, 82, 811, 318},
}
},
{
"PAX4_monomeric_HT-SELEX_ID-3605",
13,
{
{41, 40, 192, 10, 32, 8, 17, 192, 192, 8, 3, 192, 67},
{12, 112, 16, 192, 0, 192, 24, 66, 0, 0, 23, 6, 22},
{15, 24, 43, 12, 192, 70, 45, 12, 0, 3, 15, 54, 83},
{124, 80, 21, 21, 0, 31, 192, 6, 0, 192, 192, 52, 20},
}
},
{
"FOXA1_monomeric_HT-SELEX_ID-3382",
12,
{
{120, 281, 380, 180, 0, 0, 826, 601, 826, 3, 826, 317},
{252, 44, 0, 0, 0, 45, 254, 225, 0, 416, 27, 171},
{181, 46, 446, 328, 826, 51, 46, 11, 51, 3, 6, 137},
{274, 545, 0, 826, 19, 826, 0, 1, 81, 410, 10, 201},
}
},
{
"FLI1_monomeric_HT-SELEX_ID-0112",
10,
{
{16353, 1755, 1875, 0, 0, 16353, 16353, 7736, 576, 3460},
{1599, 16353, 16353, 0, 17, 14, 643, 459, 5166, 4618},
{4546, 1746, 96, 16353, 16353, 1, 24, 8617, 1117, 5875},
{2612, 334, 2, 0, 20, 9, 5229, 160, 11187, 2400},
}
},
{
"NR1I3_monomeric_Methyl-HT-SELEX_ID-3497",
9,
{
{6810, 0, 616, 17891, 17891, 0, 0, 5993, 3874},
{2673, 11103, 0, 22, 117, 17891, 396, 5464, 2898},
{4552, 0, 17891, 0, 0, 0, 0, 938, 1258},
{3855, 6788, 0, 0, 0, 0, 17891, 11898, 14017},
}
},
{
"LHX9_monomeric_Methyl-HT-SELEX_ID-3048",
8,
{
{3481, 280, 0, 1018, 0, 0, 10608, 3178},
{7127, 104, 10608, 0, 0, 0, 50, 799},
{2607, 266, 0, 10608, 0, 0, 42, 3543},
{1383, 10608, 0, 0, 10608, 10608, 0, 3087},
}
},
{
"FOXB1_monomeric_HT-SELEX_ID-0402",
9,
{
{199, 26, 0, 667, 667, 667, 21, 667, 249},
{0, 17, 7, 89, 36, 9, 428, 4, 97},
{44, 667, 4, 19, 21, 21, 13, 0, 121},
{468, 2, 667, 5, 16, 4, 240, 19, 201},
}
},
{
"ETV7_monomeric_HT-SELEX_ID-1387",
11,
{
{2762, 1408, 2249, 1878, 0, 2, 6836, 6836, 3070, 390, 3564},
{569, 1227, 4187, 6836, 4, 4, 0, 58, 89, 665, 721},
{2081, 2823, 6836, 919, 6836, 6836, 0, 3, 6836, 962, 6836},
{1424, 1379, 800, 923, 0, 20, 35, 118, 0, 6836, 1162},
}
},
{
"FOXQ1_monomeric_HT-SELEX_ID-3373",
12,
{
{9, 121, 295, 103, 153, 12, 295, 295, 295, 1, 295, 139},
{100, 33, 10, 105, 13, 3, 16, 26, 7, 295, 20, 29},
{21, 15, 90, 24, 142, 0, 5, 2, 27, 7, 38, 63},
{165, 295, 26, 190, 0, 295, 11, 12, 21, 0, 170, 64},
}
},
{
"SOX4_monomeric_HT-SELEX_ID-3423",
10,
{
{3190, 5582, 5582, 0, 5582, 5582, 5582, 1018, 2093, 1775},
{1771, 951, 0, 5582, 1, 6, 120, 64, 1422, 1438},
{5582, 2047, 0, 37, 6, 11, 50, 5582, 3489, 1889},
{2286, 431, 9, 33, 0, 0, 2719, 83, 174, 480},
}
},
{
"VSX2_monomeric_HT-SELEX_ID-3027",
9,
{
{162, 157, 0, 4102, 4102, 0, 40, 4102, 223},
{634, 3755, 1535, 0, 0, 0, 1500, 300, 2185},
{3468, 767, 0, 0, 0, 0, 0, 759, 587},
{7, 348, 2567, 0, 0, 4102, 4102, 1301, 1108},
}
},
{
"SNAI1_monomeric_HT-SELEX_ID-3869",
10,
{
{5274, 6993, 446, 19982, 1766, 72, 38, 706, 1639, 10088},
{3187, 501, 19982, 297, 517, 5, 0, 0, 10938, 4592},
{6410, 12989, 275, 91, 19982, 19982, 42, 19982, 5306, 9894},
{5112, 3518, 340, 568, 306, 28, 19982, 311, 9044, 6356},
}
},
{
"VENTX_monomeric_HT-SELEX_ID-0650",
9,
{
{17344, 9981, 562, 7795, 23923, 0, 0, 23923, 8820},
{983, 13942, 23923, 5650, 203, 0, 0, 0, 706},
{1934, 6941, 0, 16128, 0, 0, 0, 0, 15103},
{3662, 5912, 3964, 626, 74, 23923, 23923, 0, 2189},
}
},
{
"FOXM1_monomeric_HT-SELEX_ID-2764",
12,
{
{34, 117, 17, 215, 215, 215, 0, 215, 215, 42, 74, 42},
{71, 15, 26, 32, 23, 0, 215, 0, 23, 113, 28, 113},
{57, 215, 0, 2, 0, 20, 0, 3, 49, 65, 141, 27},
{53, 0, 215, 0, 15, 16, 3, 1, 24, 102, 31, 34},
}
},
{
"MEIS2_monomeric_HT-SELEX_ID-0164",
8,
{
{408, 31, 0, 1351, 9, 1351, 83, 157},
{264, 3, 0, 3, 1351, 7, 98, 701},
{314, 40, 1351, 25, 0, 4, 1351, 650},
{1351, 1351, 0, 62, 5, 0, 67, 88},
}
},
{
"KLF17_monomeric_Methyl-HT-SELEX_ID-3818",
12,
{
{22619, 20423, 42819, 1883, 70971, 835, 32380, 517, 1736, 215, 21802, 27680},
{20935, 13033, 63746, 84301, 42637, 85086, 2304, 85214, 85130, 80473, 11680, 18907},
{14939, 76432, 4979, 756, 3503, 0, 49423, 0, 487, 64, 14109, 10828},
{26752, 10430, 11618, 4193, 3192, 1107, 17145, 75, 146, 15535, 56583, 27830},
}
},
{
"PRDM1_monomeric_HT-SELEX_ID-3859",
12,
{
{1209, 2472, 548, 346, 113, 3677, 3677, 3677, 12, 60, 916, 966},
{654, 286, 242, 556, 9, 133, 79, 105, 11, 388, 404, 679},
{860, 1205, 3677, 1548, 3677, 55, 577, 113, 3677, 567, 3677, 983},
{954, 418, 482, 1226, 0, 64, 118, 21, 79, 3677, 694, 1048},
}
},
{
"RARB_monomeric_HT-SELEX_ID-3540",
10,
{
{1516, 3602, 3602, 3602, 12, 0, 6, 8, 3602, 1223},
{715, 943, 261, 169, 28, 0, 0, 3602, 1, 1018},
{808, 790, 941, 618, 3602, 3602, 214, 106, 158, 511},
{563, 1242, 291, 8, 0, 497, 3602, 53, 0, 850},
}
},
{
"ERG_monomeric_HT-SELEX_ID-3287",
11,
{
{11461, 35936, 6603, 6248, 0, 0, 35936, 35936, 18469, 1973, 8328},
{8514, 3973, 35936, 35936, 0, 0, 0, 1294, 1327, 12713, 10241},
{9556, 14360, 6943, 388, 35936, 35936, 0, 1, 17467, 4962, 12775},
{6405, 6503, 1214, 0, 0, 0, 0, 13812, 374, 23223, 4591},
}
},
{
"POU6F1_monomeric_HT-SELEX_ID-3654",
10,
{
{2756, 164, 6413, 6413, 0, 67, 6413, 314, 1972, 1577},
{416, 273, 179, 0, 0, 206, 96, 851, 3065, 1238},
{1930, 10, 255, 0, 298, 5799, 0, 6413, 3348, 1534},
{1312, 6413, 0, 0, 6413, 615, 411, 1855, 1462, 2064},
}
},
{
"NR1I3_monomeric_HT-SELEX_ID-3498",
9,
{
{23587, 162, 6626, 48424, 48424, 0, 0, 14101, 11057},
{4558, 11168, 100, 2613, 2972, 48424, 1870, 15443, 8163},
{13053, 0, 48424, 342, 0, 0, 0, 3267, 4479},
{7226, 48424, 0, 791, 0, 0, 48424, 34323, 37367},
}
},
{
"ETV1_monomeric_HT-SELEX_ID-3302",
11,
{
{961, 3295, 354, 205, 0, 0, 3295, 2722, 880, 194, 1186},
{740, 277, 3295, 3295, 32, 17, 68, 77, 185, 1030, 399},
{1021, 1487, 292, 74, 3295, 2565, 60, 0, 3295, 222, 921},
{573, 896, 79, 0, 34, 730, 31, 573, 59, 3295, 788},
}
},
{
"LMX1B_monomeric_HT-SELEX_ID-3059",
11,
{
{5242, 6466, 4682, 1275, 116, 14268, 14268, 0, 683, 14268, 4707},
{3167, 4624, 3449, 4108, 2669, 184, 0, 0, 266, 0, 4184},
{3761, 4232, 4628, 2700, 0, 0, 0, 0, 0, 2066, 2046},
{2097, 7802, 9586, 10160, 14268, 0, 0, 14268, 14268, 697, 3331},
}
},
{
"HIC1_monomeric_HT-SELEX_ID-3932",
10,
{
{674, 1883, 0, 0, 0, 51, 4280, 2609, 514, 574},
{1669, 221, 0, 0, 4280, 4280, 3256, 1671, 4280, 1803},
{872, 2398, 0, 4280, 66, 0, 0, 598, 448, 987},
{1066, 6, 4280, 0, 0, 0, 63, 717, 555, 916},
}
},
{
"HOXB7_monomeric_HT-SELEX_ID-2852",
10,
{
{188, 0, 0, 828, 828, 0, 79, 828, 324, 132},
{144, 0, 359, 222, 29, 0, 3, 0, 165, 354},
{380, 828, 51, 0, 0, 31, 0, 151, 268, 250},
{116, 87, 828, 0, 0, 828, 828, 0, 71, 92},
}
},
{
"POU3F4_monomeric_HT-SELEX_ID-0221",
11,
{
{743, 856, 1809, 6427, 207, 5368, 5560, 3269, 700, 1382, 6427},
{1180, 124, 4618, 103, 74, 42, 501, 193, 794, 1118, 865},
{281, 6427, 30, 79, 30, 204, 84, 351, 916, 287, 1049},
{6427, 240, 193, 103, 6427, 1059, 867, 3158, 6427, 3640, 1674},
}
},
{
"NKX6-3_monomeric_HT-SELEX_ID-2836",
9,
{
{1400, 0, 153, 6906, 0, 0, 6906, 6906, 3050},
{2731, 4562, 6753, 0, 0, 467, 0, 789, 1370},
{2723, 0, 533, 0, 0, 0, 701, 379, 885},
{51, 6906, 626, 0, 6906, 6906, 0, 3753, 1601},
}
},
{
"POU1F1_monomeric_HT-SELEX_ID-0205",
17,
{
{1338, 1238, 1418, 4892, 153, 610, 2975, 5281, 57, 5140, 4613, 1199, 924, 4915, 5179, 1218, 900},
{2288, 1119, 3720, 523, 407, 275, 3245, 390, 78, 352, 955, 849, 1406, 1557, 628, 1726, 1176},
{1533, 1249, 1328, 774, 162, 7763, 146, 186, 65, 556, 650, 1058, 1036, 1102, 885, 1416, 2813},
{1403, 2634, 2451, 1230, 5898, 398, 215, 242, 5912, 867, 2364, 5358, 5412, 1345, 795, 5078, 1801},
}
},
{
"NR5A1_monomeric_HT-SELEX_ID-3557",
11,
{
{767, 906, 84, 4118, 4118, 0, 0, 951, 70, 4118, 849},
{991, 1690, 4118, 0, 128, 0, 0, 2021, 4118, 242, 1323},
{1268, 902, 716, 287, 137, 4118, 4118, 381, 218, 1684, 820},
{1093, 2428, 135, 4, 143, 86, 0, 4118, 651, 287, 1126},
}
},
{
"DPRX_monomeric_HT-SELEX_ID-3075",
10,
{
{4696, 936, 5801, 0, 8562, 8562, 0, 1014, 303, 1521},
{1411, 1011, 2761, 0, 1730, 0, 0, 8562, 8562, 2970},
{1509, 8562, 110, 0, 1121, 0, 198, 222, 754, 2269},
{945, 437, 370, 8562, 1071, 0, 8562, 350, 3231, 1802},
}
},
{
"FOXG1_monomeric_Methyl-HT-SELEX_ID-3387",
11,
{
{2582, 6256, 0, 912, 275, 6256, 6256, 6256, 0, 6256, 1592},
{1350, 603, 5482, 31, 3290, 3208, 1956, 172, 6256, 109, 2161},
{682, 2330, 226, 5344, 0, 81, 118, 276, 0, 1582, 656},
{1643, 494, 774, 0, 6256, 157, 246, 62, 754, 23, 1847},
}
},
{
"HOXD3_monomeric_Methyl-HT-SELEX_ID-2889",
8,
{
{948, 114, 0, 5688, 0, 133, 3583, 1218},
{541, 157, 3583, 0, 465, 48, 0, 279},
{2635, 235, 0, 3583, 39, 0, 23, 1748},
{4, 3583, 0, 0, 3583, 3583, 0, 337},
}
},
{
"POU2F2_monomeric_HT-SELEX_ID-3611",
12,
{
{182, 53, 876, 876, 127, 113, 371, 876, 47, 0, 0, 465},
{236, 98, 127, 27, 428, 46, 552, 7, 156, 0, 876, 41},
{274, 28, 176, 24, 113, 514, 93, 20, 20, 876, 86, 206},
{185, 876, 209, 0, 876, 204, 876, 0, 876, 69, 97, 165},
}
},
{
"SOX6_monomeric_HT-SELEX_ID-1410",
11,
{
{231, 752, 234, 120, 171, 803, 807, 0, 808, 781, 73},
{674, 156, 747, 765, 214, 76, 4, 811, 17, 68, 124},
{128, 144, 146, 168, 748, 21, 1, 0, 4, 115, 21},
{191, 102, 157, 242, 161, 37, 16, 3, 20, 58, 740},
}
},
{
"TEAD1_monomeric_HT-SELEX_ID-3713",
9,
{
{1335, 4397, 119, 10134, 0, 4690, 81, 0, 4234},
{4607, 337, 10134, 0, 0, 0, 10134, 10134, 499},
{1809, 5737, 0, 820, 0, 1595, 673, 46, 2958},
{2384, 356, 0, 0, 10134, 5444, 0, 825, 2443},
}
},
{
"SOX17_monomeric_HT-SELEX_ID-1409",
10,
{
{201, 81, 30, 40, 201, 201, 0, 201, 201, 0},
{52, 201, 201, 32, 25, 0, 201, 1, 10, 67},
{35, 40, 70, 201, 13, 0, 0, 0, 60, 0},
{8, 74, 43, 60, 25, 9, 0, 0, 8, 201},
}
},
{
"FOXC2_monomeric_HT-SELEX_ID-3378",
12,
{
{684, 1648, 3239, 957, 1533, 350, 3239, 3239, 3239, 0, 3239, 1460},
{837, 938, 1120, 1253, 18, 2348, 1499, 326, 0, 3239, 0, 849},
{815, 270, 1365, 466, 1706, 0, 9, 15, 145, 0, 27, 325},
{902, 1591, 512, 563, 0, 3239, 2, 63, 0, 268, 0, 605},
}
},
{
"DPRX_monomeric_HT-SELEX_ID-0482",
11,
{
{870, 1356, 335, 3781, 0, 3781, 3781, 49, 352, 270, 643},
{1110, 508, 338, 1057, 35, 384, 48, 8, 3781, 2611, 1189},
{1230, 2425, 3781, 229, 14, 393, 0, 272, 153, 351, 1134},
{571, 364, 348, 612, 3781, 0, 0, 3781, 140, 1171, 816},
}
},
{
"RARG_monomeric_HT-SELEX_ID-3546",
9,
{
{2035, 4147, 0, 0, 282, 0, 5899, 2524, 893},
{760, 903, 29, 0, 0, 5899, 0, 3565, 838},
{2305, 1751, 5899, 5899, 40, 0, 694, 1874, 3641},
{799, 130, 263, 0, 5899, 0, 0, 2333, 527},
}
},
{
"MYBL2_monomeric_HT-SELEX_ID-3491",
11,
{
{1712, 3338, 8853, 8853, 0, 0, 0, 1125, 664, 4743, 2799},
{1243, 633, 0, 0, 8853, 3788, 0, 1761, 5181, 938, 2209},
{2332, 1449, 2575, 754, 0, 5065, 8853, 0, 0, 4110, 1994},
{3566, 8853, 67, 904, 0, 0, 0, 8853, 8853, 1906, 1851},
}
},
{
"ZNF296_monomeric_HT-SELEX_ID-3735",
11,
{
{133, 1151, 163, 45, 0, 0, 764, 20, 1151, 113, 106},
{313, 267, 368, 96, 10, 3, 79, 1151, 37, 580, 226},
{328, 704, 783, 0, 1151, 1151, 0, 27, 144, 571, 212},
{377, 237, 63, 1151, 0, 12, 387, 19, 36, 479, 607},
}
},
{
"FOXP2_monomeric_HT-SELEX_ID-2767",
12,
{
{42, 93, 51, 45, 10, 135, 135, 135, 5, 135, 135, 41},
{52, 7, 135, 12, 21, 27, 14, 10, 135, 0, 47, 39},
{20, 42, 24, 135, 0, 0, 7, 0, 2, 0, 34, 19},
{21, 24, 82, 0, 135, 0, 5, 2, 24, 6, 44, 36},
}
},
{
"HMX2_monomeric_HT-SELEX_ID-2830",
10,
{
{7533, 4648, 450, 13838, 4430, 0, 573, 13838, 13838, 3171},
{1999, 13838, 13838, 0, 9409, 0, 1457, 8, 749, 5033},
{2210, 7623, 137, 1844, 147, 0, 0, 663, 1350, 2619},
{2097, 4814, 48, 5, 479, 13838, 13838, 1453, 2199, 3015},
}
},
{
"VENTX_monomeric_HT-SELEX_ID-2847",
9,
{
{452, 1330, 4530, 16, 0, 4530, 2991, 98, 671},
{4530, 1240, 225, 0, 406, 0, 648, 4530, 300},
{30, 4530, 96, 12, 444, 40, 3126, 434, 4530},
{604, 269, 271, 4530, 4530, 0, 4530, 532, 706},
}
},
{
"HMBOX1_monomeric_HT-SELEX_ID-3093",
9,
{
{3051, 259, 322, 7504, 0, 0, 1056, 7504, 1754},
{1852, 7504, 65, 752, 0, 14, 904, 36, 2772},
{2402, 1372, 21, 2828, 7504, 221, 268, 314, 2139},
{199, 1185, 7504, 0, 0, 7504, 7504, 170, 840},
}
},
{
"EOMES_monomeric_HT-SELEX_ID-3697",
10,
{
{1818, 5826, 689, 17, 13, 0, 364, 146, 5826, 2510},
{623, 323, 1018, 23, 431, 0, 943, 811, 146, 1017},
{2016, 1453, 5826, 5826, 7, 5826, 301, 5826, 565, 920},
{1370, 793, 788, 77, 5826, 0, 5826, 1604, 252, 1379},
}
},
{
"POU3F4_monomeric_HT-SELEX_ID-3630",
12,
{
{335, 921, 214, 158, 921, 35, 36, 25, 921, 1591, 282, 117},
{353, 53, 22, 55, 18, 81, 0, 921, 10, 345, 117, 430},
{154, 89, 71, 64, 32, 28, 921, 8, 343, 236, 639, 133},
{79, 191, 921, 921, 10, 921, 123, 210, 49, 921, 95, 241},
}
},
{
"GCM1_monomeric_Methyl-HT-SELEX_ID-3399",
9,
{
{6023, 0, 2456, 2242, 621, 0, 0, 885, 3088},
{842, 0, 0, 1673, 86, 0, 0, 3977, 1005},
{1535, 0, 5102, 2267, 7558, 7558, 7558, 0, 2660},
{0, 7558, 0, 1375, 3531, 0, 0, 7558, 804},
}
},
{
"ELF5_monomeric_HT-SELEX_ID-3285",
12,
{
{2579, 8210, 1364, 2057, 3985, 0, 0, 8210, 8210, 1698, 1575, 2520},
{1569, 997, 2694, 1964, 4225, 0, 0, 56, 459, 547, 2540, 939},
{2476, 3961, 2254, 3940, 1509, 8210, 8210, 0, 31, 8210, 2981, 3410},
{1585, 4092, 1898, 248, 15, 0, 23, 25, 1906, 0, 8210, 1342},
}
},
{
"EGR1_monomeric_HT-SELEX_ID-3780",
13,
{
{1507, 2701, 801, 3902, 97, 195, 438, 6097, 2, 1773, 593, 3594, 1561},
{2433, 3396, 6097, 1084, 6097, 6097, 6097, 3439, 6097, 1324, 6097, 2504, 2482},
{966, 1023, 507, 6097, 12, 113, 82, 434, 13, 6097, 408, 2151, 929},
{1192, 1031, 883, 1408, 61, 129, 1257, 281, 70, 940, 1034, 1563, 1126},
}
},
{
"YY2_monomeric_HT-SELEX_ID-0035",
11,
{
{412, 271, 167, 307, 64, 6, 1413, 0, 254, 346, 493},
{347, 1413, 1413, 80, 1413, 1413, 23, 74, 387, 211, 927},
{333, 129, 189, 1413, 50, 3, 21, 0, 299, 144, 226},
{321, 171, 124, 239, 14, 3, 0, 1413, 472, 712, 1413},
}
},
{
"HMBOX1_monomeric_HT-SELEX_ID-0514",
10,
{
{487, 122, 75, 1231, 2, 26, 237, 1231, 753, 202},
{449, 683, 25, 0, 51, 1, 50, 4, 478, 542},
{194, 186, 63, 367, 1231, 5, 8, 17, 130, 370},
{101, 547, 1231, 44, 5, 1231, 1231, 102, 140, 117},
}
},
{
"IRF2_monomeric_HT-SELEX_ID-1400",
12,
{
{7533, 16106, 16106, 5264, 4194, 2362, 16106, 16106, 16106, 3830, 3288, 7288},
{1618, 893, 437, 3547, 16106, 94, 269, 8, 165, 7442, 7300, 1574},
{4450, 2728, 776, 3261, 2214, 16106, 375, 180, 129, 8664, 1873, 8819},
{2505, 5229, 3007, 4034, 9286, 144, 240, 1216, 145, 631, 8807, 1590},
}
},
{
"POU2F3_monomeric_HT-SELEX_ID-3615",
11,
{
{24, 101, 201, 0, 0, 31, 46, 201, 201, 0, 24},
{38, 186, 0, 128, 0, 201, 0, 53, 5, 87, 76},
{89, 193, 17, 0, 201, 16, 0, 184, 24, 50, 93},
{50, 201, 0, 201, 0, 0, 154, 95, 21, 201, 8},
}
},
{
"RFX7_monomeric_HT-SELEX_ID-3666",
9,
{
{0, 0, 0, 0, 95, 2, 0, 279, 37},
{164, 2, 24, 27, 0, 279, 115, 22, 106},
{63, 279, 0, 0, 279, 35, 13, 104, 27},
{58, 0, 279, 279, 38, 19, 164, 27, 109},
}
},
{
"YY1_monomeric_HT-SELEX_ID-0033",
11,
{
{221, 385, 179, 265, 26, 3, 829, 10, 188, 378, 194},
{153, 829, 829, 33, 829, 829, 10, 14, 250, 70, 242},
{236, 305, 254, 829, 4, 0, 5, 4, 232, 199, 77},
{219, 214, 68, 143, 12, 6, 5, 829, 829, 182, 316},
}
},
{
"POU6F1_monomeric_HT-SELEX_ID-3655",
14,
{
{184, 139, 608, 608, 12, 66, 608, 15, 608, 31, 155, 89, 311, 144},
{126, 94, 16, 0, 40, 84, 89, 123, 129, 42, 82, 389, 164, 170},
{176, 62, 83, 0, 9, 608, 129, 366, 232, 39, 608, 145, 297, 147},
{123, 608, 22, 5, 608, 208, 115, 242, 81, 608, 80, 219, 185, 147},
}
},
{
"ZIC4_monomeric_HT-SELEX_ID-3848",
15,
{
{569, 4309, 1097, 1731, 2691, 147, 2321, 259, 4123, 272, 1210, 2168, 1144, 687, 1917},
{3117, 2723, 7284, 6842, 4610, 7772, 7125, 5215, 457, 4922, 2627, 298, 4455, 1483, 3555},
{1793, 3030, 221, 1345, 768, 74, 549, 7, 6504, 628, 1277, 6862, 354, 6871, 397},
{2333, 275, 956, 830, 1690, 19, 140, 2540, 433, 2694, 2698, 561, 3195, 1507, 1943},
}
},
{
"CDX2_monomeric_Methyl-HT-SELEX_ID-2971",
12,
{
{115, 342, 36, 0, 151, 0, 915, 915, 915, 88, 174, 136},
{390, 78, 284, 915, 0, 0, 54, 190, 542, 359, 246, 294},
{248, 573, 5, 8, 915, 0, 9, 11, 186, 185, 328, 252},
{162, 0, 915, 136, 0, 915, 175, 270, 426, 283, 168, 234},
}
},
{
"RHOXF1_monomeric_HT-SELEX_ID-3042",
8,
{
{3964, 2010, 0, 22507, 0, 1665, 22507, 8142},
{5214, 0, 0, 7221, 0, 22507, 321, 3922},
{9540, 22507, 22507, 0, 0, 41, 508, 5758},
{3789, 171, 86, 0, 22507, 8069, 6952, 4685},
}
},
{
"NR2E1_monomeric_HT-SELEX_ID-3499",
9,
{
{3243, 8643, 8643, 8643, 0, 0, 0, 8643, 3318},
{2136, 2957, 709, 1433, 0, 725, 8643, 0, 2102},
{1605, 7045, 1411, 2041, 8643, 245, 0, 1288, 1530},
{1658, 4521, 136, 662, 0, 8643, 0, 0, 1693},
}
},
{
"SOX3_monomeric_HT-SELEX_ID-3412",
10,
{
{65, 203, 497, 497, 180, 497, 497, 0, 273, 11},
{223, 495, 939, 49, 497, 9, 16, 6, 0, 95},
{207, 497, 599, 44, 0, 0, 4, 17, 497, 211},
{3, 544, 513, 105, 0, 0, 84, 497, 0, 180},
}
},
{
"FOXG1_monomeric_HT-SELEX_ID-3388",
11,
{
{173, 660, 55, 302, 0, 660, 660, 660, 3, 660, 121},
{225, 157, 526, 0, 380, 372, 409, 139, 660, 26, 310},
{143, 113, 38, 358, 0, 48, 0, 80, 0, 10, 46},
{119, 76, 134, 0, 280, 36, 126, 83, 24, 51, 183},
}
},
{
"FOXL2_monomeric_Methyl-HT-SELEX_ID-3389",
11,
{
{1158, 3023, 0, 511, 1456, 1225, 3023, 3023, 7, 3023, 726},
{945, 908, 2488, 59, 740, 1798, 713, 347, 3023, 49, 1152},
{317, 1461, 96, 2512, 297, 65, 89, 397, 24, 929, 234},
{604, 437, 535, 0, 3023, 26, 144, 230, 251, 65, 912},
}
},
{
"GATA2_monomeric_HT-SELEX_ID-3820",
9,
{
{2140, 2466, 0, 7207, 0, 7207, 7207, 83, 2083},
{1251, 4301, 0, 0, 0, 813, 2676, 3855, 1543},
{3109, 654, 7207, 0, 0, 96, 1607, 3351, 2857},
{707, 2905, 0, 0, 7207, 406, 2055, 1371, 724},
}
},
{
"HIC2_monomeric_HT-SELEX_ID-0015",
9,
{
{2606, 0, 494, 23, 435, 1466, 2493, 770, 760},
{394, 117, 354, 4891, 4891, 3425, 710, 2200, 1732},
{2285, 0, 4891, 14, 0, 0, 1290, 1237, 1001},
{367, 4891, 151, 0, 59, 0, 399, 684, 1398},
}
},
{
"POU3F1_monomeric_HT-SELEX_ID-3637",
14,
{
{28, 18, 99, 99, 7, 4, 99, 10, 99, 7, 19, 5, 54, 24},
{27, 12, 11, 1, 11, 19, 15, 30, 25, 13, 4, 99, 9, 25},
{22, 4, 13, 3, 9, 72, 44, 65, 26, 9, 99, 11, 45, 25},
{23, 99, 4, 4, 99, 27, 29, 35, 19, 99, 18, 17, 15, 26},
}
},
{
"FOXL2_monomeric_HT-SELEX_ID-3390",
11,
{
{605, 1290, 95, 291, 430, 890, 1290, 1290, 0, 1290, 463},
{254, 435, 859, 35, 498, 401, 281, 171, 1290, 19, 326},
{197, 1088, 286, 1000, 181, 52, 60, 156, 0, 114, 125},
{235, 399, 431, 0, 1290, 58, 65, 72, 12, 0, 376},
}
},
{
"HOXB6_monomeric_HT-SELEX_ID-2856",
8,
{
{1357, 0, 6192, 6192, 0, 403, 3128, 691},
{2468, 710, 647, 0, 436, 926, 0, 4868},
{2395, 0, 0, 0, 727, 4139, 3064, 996},
{3724, 6192, 564, 0, 6192, 6192, 0, 1324},
}
},
{
"FOXD3_monomeric_HT-SELEX_ID-3376",
12,
{
{235, 158, 339, 834, 167, 326, 0, 834, 834, 834, 0, 421},
{275, 418, 144, 111, 422, 82, 53, 142, 234, 44, 834, 64},
{237, 132, 60, 408, 78, 509, 0, 37, 35, 170, 9, 92},
{87, 417, 495, 95, 413, 0, 834, 24, 135, 80, 115, 257},
}
},
{
"HOXC8_monomeric_HT-SELEX_ID-2882",
8,
{
{1766, 0, 9273, 9273, 0, 961, 9273, 2265},
{1552, 4555, 2727, 20, 0, 99, 0, 3851},
{3724, 0, 19, 0, 211, 2656, 4325, 1469},
{2230, 9273, 983, 0, 9273, 9273, 0, 1687},
}
},
{
"FOXO4_monomeric_HT-SELEX_ID-3372",
10,
{
{293, 91, 100, 55, 769, 769, 769, 0, 769, 149},
{139, 601, 48, 223, 589, 411, 47, 769, 41, 254},
{253, 202, 769, 77, 29, 0, 156, 0, 50, 147},
{84, 168, 0, 769, 35, 10, 113, 72, 0, 220},
}
},
{
"HOXA4_monomeric_HT-SELEX_ID-1396",
8,
{
{284, 0, 130, 703, 0, 0, 703, 152},
{45, 483, 574, 0, 0, 126, 0, 266},
{419, 86, 12, 269, 76, 51, 404, 161},
{0, 703, 0, 0, 703, 703, 0, 124},
}
},
{
"VSX1_monomeric_Methyl-HT-SELEX_ID-3030",
8,
{
{1062, 819, 1376, 4913, 150, 491, 6286, 1864},
{3070, 431, 6286, 0, 699, 30, 0, 1237},
{1077, 1277, 527, 6286, 0, 17, 0, 1545},
{1076, 6286, 759, 0, 6286, 6286, 0, 1641},
}
},
{
"ZNF250_monomeric_HT-SELEX_ID-3890",
10,
{
{114, 105, 557, 31, 0, 0, 73, 0, 557, 61},
{225, 348, 99, 186, 34, 557, 557, 265, 30, 310},
{135, 84, 83, 557, 557, 0, 119, 22, 93, 72},
{83, 557, 114, 72, 7, 25, 116, 292, 45, 114},
}
},
{
"SOX14_monomeric_HT-SELEX_ID-3413",
10,
{
{201, 602, 991, 991, 5, 991, 991, 0, 361, 203},
{396, 879, 1039, 114, 991, 24, 30, 0, 56, 225},
{215, 991, 739, 111, 73, 0, 26, 9, 991, 319},
{180, 929, 650, 315, 78, 23, 137, 991, 236, 244},
}
},
{
"SOX18_monomeric_HT-SELEX_ID-3415",
8,
{
{153, 589, 0, 589, 589, 0, 188, 116},
{216, 33, 589, 139, 104, 374, 0, 287},
{168, 140, 0, 216, 67, 0, 589, 190},
{52, 94, 0, 27, 14, 589, 0, 0},
}
},
{
"VAX1_monomeric_HT-SELEX_ID-0648",
8,
{
{447, 679, 5253, 5253, 297, 508, 5253, 977},
{2775, 995, 863, 153, 86, 321, 87, 1911},
{455, 101, 189, 46, 213, 1951, 1332, 933},
{2479, 5253, 302, 133, 5253, 5253, 398, 1433},
}
},
{
"POU3F1_monomeric_HT-SELEX_ID-3636",
13,
{
{59, 28, 229, 229, 45, 51, 95, 229, 22, 34, 29, 95, 61},
{65, 56, 45, 14, 16, 25, 21, 11, 64, 15, 229, 27, 58},
{57, 18, 42, 17, 40, 150, 27, 55, 56, 229, 41, 75, 50},
{48, 229, 33, 0, 229, 229, 134, 38, 229, 76, 45, 32, 60},
}
},
{
"POU2F2_monomeric_HT-SELEX_ID-3610",
12,
{
{183, 606, 645, 1215, 389, 70, 1215, 176, 78, 10, 1215, 272},
{432, 462, 570, 207, 194, 249, 2, 489, 61, 1215, 327, 283},
{326, 624, 444, 201, 190, 100, 68, 342, 1215, 54, 489, 261},
{275, 1215, 206, 143, 1215, 1215, 32, 1215, 112, 303, 376, 399},
}
},
{
"CDX2_monomeric_HT-SELEX_ID-2973",
10,
{
{346, 759, 162, 287, 1519, 0, 1808, 1808, 1808, 405},
{471, 285, 657, 1808, 0, 0, 114, 164, 557, 535},
{510, 1049, 165, 336, 1808, 0, 123, 77, 280, 414},
{481, 69, 1808, 978, 0, 1808, 537, 519, 676, 454},
}
},
{
"VSX1_monomeric_HT-SELEX_ID-0653",
11,
{
{2215, 953, 853, 864, 6947, 6947, 94, 1028, 6947, 1844, 1291},
{1033, 1042, 5164, 6490, 1399, 305, 383, 1039, 476, 1224, 2810},
{2220, 4207, 1084, 531, 531, 382, 184, 1095, 4337, 2577, 1313},
{1479, 746, 1784, 6947, 922, 209, 6947, 6947, 1269, 1302, 1533},
}
},
{
"TBX2_monomeric_HT-SELEX_ID-3701",
10,
{
{183, 770, 222, 0, 10, 6, 83, 40, 770, 119},
{182, 354, 463, 38, 325, 0, 295, 575, 406, 198},
{273, 367, 770, 770, 31, 770, 89, 770, 1017, 261},
{132, 472, 225, 1, 770, 0, 770, 353, 454, 192},
}
},
{
"HOXA6_monomeric_HT-SELEX_ID-1397",
8,
{
{622, 519, 1784, 3235, 66, 642, 3235, 1313},
{1240, 1735, 1451, 104, 7, 388, 248, 664},
{1995, 215, 322, 463, 0, 88, 267, 623},
{548, 1499, 391, 261, 3235, 3235, 557, 635},
}
},
{
"ZNF384_monomeric_HT-SELEX_ID-3731",
17,
{
{19, 0, 0, 22, 104, 70, 120, 95, 106, 121, 141, 105, 115, 122, 97, 137, 128},
{88, 44, 51, 32, 176, 156, 137, 131, 104, 127, 106, 113, 94, 118, 113, 70, 83},
{104, 26, 16, 21, 199, 82, 101, 132, 115, 85, 106, 162, 118, 132, 138, 135, 171},
{460, 460, 460, 460, 460, 153, 103, 103, 136, 127, 107, 80, 133, 88, 112, 119, 78},
}
},
{
"NANOG_monomeric_HT-SELEX_ID-2814",
8,
{
{1933, 180, 3840, 3840, 0, 187, 1229, 435},
{2391, 1459, 0, 0, 1369, 1998, 967, 1358},
{3362, 750, 3819, 0, 1205, 2049, 3840, 1095},
{3840, 3840, 0, 0, 3840, 1791, 272, 951},
}
},
{
"NANOG_monomeric_Methyl-HT-SELEX_ID-2813",
7,
{
{6341, 2525, 9659, 9659, 0, 1212, 9659},
{4528, 3945, 234, 350, 9659, 693, 5125},
{3933, 1849, 2489, 960, 222, 9659, 2859},
{9659, 9659, 484, 705, 3658, 2092, 5653},
}
},
{
"Egr1_monomeric_HT-SELEX_ID-0741",
16,
{
{613, 612, 1190, 0, 157, 0, 3, 0, 982, 6, 14, 3, 1896, 839, 591, 497},
{615, 586, 706, 1896, 9, 1896, 1896, 1896, 914, 1896, 554, 1896, 122, 612, 375, 588},
{215, 70, 7, 1, 1896, 1, 2, 0, 3, 0, 847, 0, 77, 94, 81, 183},
{454, 628, 22, 5, 19, 0, 0, 0, 0, 3, 1896, 0, 31, 351, 849, 628},
}
},
{
"Zfp652_monomeric_HT-SELEX_ID-0055",
13,
{
{1567, 83, 4357, 5158, 4538, 4, 180, 8, 10, 5, 5325, 5260, 1868},
{995, 1130, 270, 47, 67, 7, 0, 0, 6, 0, 0, 11, 1049},
{998, 1721, 504, 68, 635, 4657, 4571, 4667, 4, 3, 0, 0, 231},
{1316, 1397, 458, 60, 137, 85, 6, 0, 4440, 4428, 1, 3, 1966},
}
},
{
"Esrra_monomeric_HT-SELEX_ID-0668",
11,
{
{110, 131, 33, 4775, 4775, 1, 0, 6, 0, 4775, 739},
{696, 339, 4775, 0, 0, 3, 2, 11, 4775, 6, 350},
{1482, 57, 404, 4, 4, 4775, 4775, 52, 211, 293, 55},
{4775, 4775, 4, 0, 0, 9, 3, 4775, 42, 2, 3630},
}
},
{
"Klf12_monomeric_HT-SELEX_ID-0024",
15,
{
{167, 553, 19, 5, 853, 9, 215, 0, 0, 0, 410, 238, 308, 238, 271},
{35, 11, 668, 670, 27, 675, 1, 687, 706, 715, 120, 219, 239, 186, 210},
{1158, 531, 8, 12, 2, 0, 1348, 0, 9, 0, 0, 99, 84, 117, 141},
{225, 0, 9, 3, 0, 4, 16, 4, 13, 13, 483, 403, 290, 429, 330},
}
},
{
"Hoxd13_monomeric_HT-SELEX_ID-0558",
11,
{
{681, 413, 106, 1702, 1488, 0, 3699, 3699, 3699, 3699, 1038},
{845, 3699, 574, 3699, 0, 2, 13, 5, 14, 957, 1298},
{1202, 858, 55, 70, 2211, 3, 28, 0, 41, 423, 374},
{971, 91, 3699, 753, 26, 3699, 959, 83, 102, 929, 989},
}
},
{
"Rhox11_monomeric_HT-SELEX_ID-0640",
9,
{
{238, 456, 396, 11, 115, 0, 654, 1385, 614},
{521, 192, 1385, 0, 0, 0, 0, 536, 338},
{125, 1385, 440, 0, 1385, 0, 0, 305, 43},
{501, 135, 73, 1385, 53, 1385, 730, 566, 390},
}
},
{
"SOX10_ssDNA-binding_HT-SELEX_ID-0757",
16,
{
{282, 282, 0, 282, 282, 0, 92, 0, 0, 0, 282, 0, 0, 0, 0, 0},
{0, 0, 282, 0, 3, 0, 0, 0, 15, 282, 0, 0, 0, 0, 0, 0},
{0, 0, 0, 0, 0, 0, 190, 0, 132, 0, 0, 282, 0, 282, 0, 3},
{0, 0, 0, 0, 0, 282, 0, 282, 150, 0, 0, 0, 282, 0, 282, 282},
}
},
{
"FOXG1_dimeric_HT-SELEX_ID-0413",
17,
{
{233, 3, 248, 248, 248, 0, 248, 249, 14, 129, 19, 2, 253, 253, 253, 0, 262},
{0, 9, 5, 0, 0, 186, 0, 0, 33, 2, 0, 0, 0, 0, 0, 196, 1},
{169, 0, 0, 0, 0, 0, 0, 2, 23, 112, 447, 0, 0, 0, 0, 0, 0},
{2, 308, 0, 0, 2, 4, 0, 0, 224, 151, 0, 311, 0, 0, 0, 0, 1},
}
},
{
"SOX9_ssDNA-binding_HT-SELEX_ID-0794",
16,
{
{554, 0, 0, 554, 554, 0, 166, 4, 53, 2, 554, 0, 0, 0, 554, 5},
{0, 0, 4, 0, 0, 0, 7, 0, 31, 554, 0, 0, 0, 554, 0, 0},
{2, 0, 554, 0, 0, 0, 388, 0, 329, 0, 2, 554, 0, 0, 0, 0},
{0, 554, 0, 0, 0, 554, 20, 554, 225, 0, 2, 2, 554, 0, 0, 554},
}
},
{
"SOX9_ssDNA-binding_HT-SELEX_ID-0793",
16,
{
{174, 0, 0, 174, 174, 0, 55, 0, 5, 0, 174, 0, 0, 0, 174, 2},
{0, 0, 174, 0, 0, 0, 2, 0, 20, 174, 2, 0, 0, 4, 0, 2},
{0, 0, 0, 0, 0, 0, 119, 0, 100, 0, 0, 174, 0, 174, 0, 0},
{0, 174, 0, 0, 0, 174, 1, 174, 74, 2, 0, 2, 174, 0, 0, 174},
}
},
{
"SOX8_ssDNA-binding_HT-SELEX_ID-0791",
17,
{
{121, 200, 0, 0, 200, 200, 0, 0, 6, 0, 200, 0, 0, 0, 200, 6, 6},
{64, 0, 0, 200, 0, 0, 0, 0, 0, 164, 0, 0, 0, 0, 0, 0, 0},
{0, 0, 0, 0, 0, 0, 0, 47, 169, 0, 0, 200, 0, 200, 0, 0, 71},
{15, 0, 200, 0, 0, 0, 200, 152, 25, 36, 0, 32, 200, 0, 0, 200, 123},
}
},
{
"SOX15_ssDNA-binding_HT-SELEX_ID-0766",
15,
{
{693, 0, 0, 693, 693, 0, 693, 693, 0, 693, 0, 0, 0, 693, 0},
{52, 0, 0, 0, 22, 0, 0, 95, 693, 0, 0, 0, 693, 0, 10},
{6, 0, 693, 0, 6, 0, 22, 51, 0, 0, 0, 0, 0, 0, 6},
{12, 693, 0, 0, 0, 693, 8, 96, 0, 0, 693, 693, 7, 2, 693},
}
},
{
"RARG_dimeric_HT-SELEX_ID-0703",
16,
{
{208, 2904, 0, 0, 13, 2, 3556, 3566, 3600, 3491, 1, 0, 0, 0, 3578, 140},
{97, 1, 0, 13, 3, 4625, 0, 0, 13, 4, 5, 0, 57, 4570, 30, 2792},
{2334, 391, 2287, 2272, 32, 37, 7, 72, 4, 137, 2188, 1883, 7, 4, 48, 514},
{81, 3, 2, 3, 2677, 79, 0, 185, 3, 0, 2, 374, 2634, 94, 8, 851},
}
},
{
"SOX9_ssDNA-binding_HT-SELEX_ID-0797",
17,
{
{2735, 6421, 0, 26, 6421, 6421, 2, 2, 738, 0, 6421, 2, 4, 2, 6421, 24, 1348},
{1285, 0, 6, 0, 1, 2, 4, 2, 362, 5181, 4, 0, 0, 6421, 0, 4, 1251},
{1411, 0, 0, 6421, 0, 15, 0, 1317, 3145, 2, 6, 6421, 0, 0, 4, 12, 1315},
{990, 4, 6421, 0, 0, 0, 6421, 5104, 2175, 1240, 0, 112, 6421, 4, 0, 6421, 2508},
}
},
{
"SOX8_ssDNA-binding_HT-SELEX_ID-0787",
17,
{
{536, 2279, 2, 0, 2279, 2279, 0, 1, 293, 6, 2279, 2, 3, 0, 2279, 35, 533},
{1214, 0, 0, 2279, 4, 0, 0, 0, 101, 1810, 0, 1, 0, 7, 0, 1, 827},
{76, 6, 5, 20, 6, 8, 1, 470, 1422, 4, 2, 2279, 4, 2279, 2, 21, 346},
{453, 2, 2279, 1, 2, 1, 2279, 1809, 462, 469, 1, 107, 2279, 1, 11, 2279, 573},
}
},
{
"SOX9_ssDNA-binding_HT-SELEX_ID-0796",
17,
{
{1238, 2570, 3, 0, 2570, 2570, 0, 0, 274, 0, 2570, 0, 0, 0, 2570, 22, 722},
{404, 2, 1, 2570, 0, 0, 0, 0, 225, 1823, 2, 0, 0, 0, 0, 2, 323},
{341, 0, 0, 0, 0, 2, 0, 799, 1032, 0, 4, 2570, 4, 2570, 0, 7, 420},
{587, 0, 2570, 0, 0, 0, 2570, 1771, 1039, 747, 0, 33, 2570, 0, 0, 2570, 1105},
}
},
{
"TBX21_dimeric_HT-SELEX_ID-0277",
16,
{
{404, 2, 0, 4, 33, 13, 3386, 1112, 3129, 20, 712, 3479, 8, 3519, 28, 184},
{25, 0, 74, 4, 101, 12, 16, 323, 286, 19, 3620, 0, 3857, 6, 3601, 3161},
{5030, 5648, 8, 5233, 3, 5133, 0, 76, 588, 2, 131, 24, 0, 0, 12, 44},
{160, 4, 4564, 0, 4258, 88, 9, 2679, 83, 4342, 46, 36, 2, 4, 0, 64},
}
},
{
"SOX15_ssDNA-binding_HT-SELEX_ID-0765",
15,
{
{88, 0, 0, 88, 88, 0, 88, 88, 0, 88, 0, 0, 0, 88, 5},
{28, 3, 88, 0, 3, 0, 0, 37, 88, 0, 0, 0, 0, 0, 8},
{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 88, 0, 0},
{3, 88, 0, 0, 0, 88, 5, 6, 0, 0, 88, 88, 0, 0, 88},
}
},
{
"SOX10_ssDNA-binding_HT-SELEX_ID-0760",
14,
{
{0, 0, 701, 701, 0, 167, 0, 12, 0, 701, 0, 0, 0, 701},
{0, 3, 0, 0, 0, 0, 0, 15, 701, 0, 0, 0, 701, 5},
{0, 701, 0, 0, 0, 533, 0, 258, 0, 0, 701, 0, 0, 0},
{701, 0, 0, 0, 701, 6, 701, 442, 0, 0, 7, 701, 0, 0},
}
},
{
"FOXP3_dimeric_HT-SELEX_ID-3398",
17,
{
{282, 2189, 633, 89, 0, 1, 0, 2351, 0, 5, 2353, 0, 2269, 2280, 1899, 178, 526},
{856, 0, 0, 2, 0, 0, 3, 0, 336, 1, 0, 2190, 0, 1, 1, 0, 641},
{732, 13, 2, 0, 0, 2343, 1, 0, 0, 2292, 0, 4, 329, 1, 0, 3, 823},
{475, 162, 1714, 2245, 2342, 0, 2341, 6, 2022, 7, 0, 360, 0, 17, 483, 2195, 354},
}
},
{
"E2F3_dimeric_HT-SELEX_ID-0077",
17,
{
{9083, 6970, 3583, 1913, 1201, 703, 32, 10, 5, 22, 5, 7, 16092, 15996, 16259, 15741, 2054},
{2961, 562, 37, 9, 53, 9, 599, 13, 17838, 13, 17302, 17328, 235, 26, 15, 32, 10159},
{2697, 6888, 40, 58, 29, 846, 26704, 27166, 4, 27719, 0, 419, 25, 44, 49, 26, 2570},
{4019, 6095, 18143, 20773, 20312, 20066, 9, 0, 22, 0, 3, 17, 245, 435, 295, 1249, 4716},
}
},
{
"SOX18_ssDNA-binding_HT-SELEX_ID-0769",
15,
{
{499, 8, 16, 499, 499, 0, 144, 42, 0, 499, 0, 0, 0, 499, 27},
{0, 0, 0, 0, 8, 0, 0, 290, 499, 0, 0, 0, 499, 0, 0},
{0, 0, 499, 0, 8, 0, 54, 66, 0, 0, 47, 0, 0, 8, 0},
{12, 499, 0, 0, 0, 499, 355, 209, 12, 0, 499, 499, 0, 0, 499},
}
},
{
"RXRG_dimeric_HT-SELEX_ID-0715",
14,
{
{124, 160, 0, 0, 0, 1, 710, 707, 705, 1, 1, 1, 0, 734},
{21, 0, 0, 0, 1, 1008, 1, 1, 1, 1, 0, 0, 983, 0},
{441, 442, 477, 471, 1, 1, 0, 2, 1, 486, 480, 1, 1, 5},
{1, 0, 1, 12, 620, 5, 1, 1, 1, 1, 9, 642, 8, 0},
}
},
{
"ETS1_dimeric_HT-SELEX_ID-0101",
17,
{
{201, 79, 262, 6, 1, 2152, 1089, 431, 10, 1324, 2, 365, 7, 2, 1, 25, 60},
{113, 1911, 1725, 0, 0, 0, 9, 2, 600, 576, 1788, 4, 1, 1852, 1847, 78, 550},
{2950, 42, 3, 3510, 3448, 12, 1, 2721, 310, 267, 3, 0, 0, 0, 2, 3383, 2429},
{83, 1, 0, 0, 0, 21, 1486, 20, 1966, 1, 133, 2377, 2811, 0, 2, 254, 510},
}
},
{
"SOX7_ssDNA-binding_HT-SELEX_ID-0782",
17,
{
{1665, 3256, 3256, 1, 3256, 3256, 1, 105, 767, 2, 3256, 0, 5, 1, 4, 19, 683},
{252, 0, 0, 3256, 0, 2, 2, 8, 205, 2082, 0, 1, 1, 0, 3, 34, 660},
{840, 4, 7, 0, 0, 37, 0, 1282, 1160, 5, 0, 1543, 11, 3256, 3, 11, 542},
{499, 2, 1, 0, 0, 1, 3256, 1974, 1124, 1175, 2, 1713, 3256, 1, 3256, 3256, 1372},
}
},
{
"SOX8_ssDNA-binding_HT-SELEX_ID-0788",
14,
{
{0, 4, 998, 998, 1, 319, 0, 83, 2, 998, 0, 1, 0, 998},
{0, 0, 1, 0, 0, 4, 0, 76, 998, 1, 0, 2, 998, 0},
{4, 998, 1, 2, 0, 679, 12, 635, 2, 1, 998, 2, 1, 1},
{998, 1, 1, 0, 998, 5, 998, 364, 0, 0, 8, 997, 5, 1},
}
},
{
"IRF9_dimeric_HT-SELEX_ID-0155",
15,
{
{3467, 2392, 49, 43, 3467, 3467, 3467, 43, 16, 2, 3467, 3467, 3467, 4, 99},
{52, 498, 3467, 3, 5, 0, 2, 3467, 3467, 0, 2, 1, 0, 3467, 1129},
{43, 204, 33, 3467, 1, 0, 0, 197, 0, 3467, 0, 0, 0, 239, 7},
{110, 1076, 118, 5, 0, 3, 1, 9, 831, 1, 0, 21, 3, 2, 2338},
}
},
{
"E2F2_dimeric_HT-SELEX_ID-0074",
17,
{
{66, 59, 23, 11, 14, 5, 1, 0, 0, 0, 0, 0, 135, 136, 133, 133, 41},
{31, 16, 0, 3, 2, 1, 2, 0, 106, 0, 105, 105, 4, 2, 1, 1, 25},
{40, 45, 0, 3, 2, 6, 227, 230, 0, 234, 0, 3, 2, 0, 0, 2, 7},
{10, 38, 166, 171, 165, 172, 0, 0, 0, 0, 0, 1, 2, 4, 8, 9, 75},
}
},
{
"SOX2_ssDNA-binding_HT-SELEX_ID-0778",
17,
{
{21, 85, 2, 0, 85, 85, 0, 85, 35, 0, 85, 0, 0, 0, 85, 1, 36},
{25, 15, 6, 85, 0, 21, 0, 0, 25, 85, 0, 0, 0, 0, 0, 6, 29},
{3, 2, 0, 2, 0, 0, 0, 1, 14, 0, 0, 0, 0, 85, 0, 4, 3},
{35, 5, 85, 0, 0, 0, 85, 15, 11, 4, 0, 85, 85, 0, 1, 85, 17},
}
},
{
"ESRRG_dimeric_HT-SELEX_ID-0665",
17,
{
{1701, 1897, 2, 10, 47, 1, 1902, 425, 571, 92, 1876, 1889, 5, 2, 154, 0, 1740},
{1, 0, 0, 0, 4, 2010, 3, 462, 898, 2105, 2, 8, 3, 0, 2, 2110, 0},
{165, 55, 2190, 2179, 209, 66, 132, 659, 106, 315, 3, 1, 2129, 2191, 67, 44, 261},
{46, 4, 82, 18, 1848, 200, 5, 406, 1139, 96, 15, 0, 38, 1, 1806, 208, 7},
}
},
{
"TEAD4_ELK1_composite_CAP-SELEX_ID-1043",
17,
{
{1055, 187, 7, 1, 0, 1212, 416, 448, 0, 3, 8, 2, 0, 426, 1212, 14, 7},
{33, 1212, 1212, 3, 0, 2, 368, 8, 8, 1076, 1212, 4, 15, 12, 3, 0, 20},
{158, 150, 0, 1212, 1212, 2, 0, 764, 123, 134, 18, 1212, 1212, 14, 0, 27, 989},
{55, 73, 5, 1, 0, 0, 430, 83, 1083, 0, 37, 0, 111, 786, 49, 1212, 223},
}
},
{
"RARG_dimeric_HT-SELEX_ID-0700",
17,
{
{1188, 3654, 3, 0, 4, 2, 6439, 6311, 6298, 6302, 5, 0, 24, 2, 6935, 1902, 5029},
{1759, 394, 1, 0, 22, 7680, 0, 78, 19, 19, 0, 0, 20, 7766, 1, 3299, 948},
{4748, 2344, 5096, 4813, 88, 109, 38, 55, 409, 315, 5139, 5009, 40, 76, 26, 1220, 1603},
{156, 12, 7, 481, 5660, 76, 1, 265, 665, 1, 1, 1370, 5635, 81, 5, 468, 1574},
}
},
{
"TBX1_dimeric_HT-SELEX_ID-0269",
17,
{
{730, 9, 329, 8622, 2, 8518, 8, 1720, 182, 3223, 2692, 7009, 542, 6, 16, 0, 243},
{472, 7, 7981, 2, 8154, 10, 8298, 7767, 484, 4316, 2274, 1799, 2525, 82, 136, 0, 128},
{767, 56, 573, 178, 20, 349, 22, 108, 296, 1047, 257, 794, 9882, 13640, 150, 13953, 93},
{11227, 12141, 4, 216, 3, 22, 5, 636, 11588, 126, 4777, 83, 210, 1, 11750, 1, 11623},
}
},
{
"SOX18_ssDNA-binding_HT-SELEX_ID-0768",
15,
{
{298, 8, 0, 298, 298, 0, 96, 51, 0, 298, 0, 0, 0, 298, 13},
{14, 0, 298, 0, 0, 0, 7, 36, 298, 0, 0, 0, 0, 0, 0},
{31, 0, 0, 0, 0, 0, 15, 132, 0, 0, 44, 0, 298, 6, 8},
{6, 298, 0, 0, 0, 298, 180, 78, 15, 0, 298, 298, 0, 5, 298},
}
},
{
"HINFP1_dimeric_HT-SELEX_ID-0017",
17,
{
{54, 0, 0, 0, 1875, 0, 0, 13, 179, 231, 21, 1389, 1069, 0, 0, 8, 0},
{2, 2068, 0, 0, 1, 1968, 293, 723, 804, 620, 1524, 28, 324, 1657, 0, 1, 1703},
{2995, 0, 2000, 2601, 0, 2, 2261, 321, 296, 1502, 109, 425, 595, 318, 2116, 5, 0},
{22, 0, 0, 8, 5, 0, 11, 1361, 1162, 23, 525, 75, 14, 0, 2, 2272, 0},
}
},
{
"HINFP1_dimeric_HT-SELEX_ID-0018",
17,
{
{133, 6, 0, 1, 2541, 0, 0, 103, 130, 30, 1483, 1459, 6, 0, 0, 4, 0},
{34, 2779, 0, 17, 14, 2634, 934, 758, 503, 1528, 498, 277, 2182, 0, 8, 2415, 2373},
{2939, 0, 3293, 3783, 0, 2, 2369, 670, 816, 1438, 464, 931, 533, 2938, 24, 0, 0},
{0, 3, 0, 23, 0, 2, 3, 1851, 2031, 95, 230, 41, 0, 0, 3192, 0, 2},
}
},
{
"SOX7_ssDNA-binding_HT-SELEX_ID-0783",
17,
{
{52, 210, 1, 12, 210, 210, 0, 4, 34, 0, 210, 0, 0, 0, 210, 14, 64},
{35, 0, 0, 0, 0, 0, 1, 0, 16, 158, 0, 0, 0, 210, 0, 2, 32},
{69, 4, 0, 210, 0, 3, 0, 52, 72, 0, 0, 113, 0, 0, 0, 2, 67},
{53, 4, 210, 0, 1, 0, 210, 158, 87, 52, 0, 97, 210, 0, 2, 210, 47},
}
},
{
"MEIS2_dimeric_HT-SELEX_ID-0163",
14,
{
{986, 2, 2, 1494, 0, 1474, 0, 0, 0, 4, 19, 0, 1395, 1615},
{0, 0, 0, 0, 1619, 3, 0, 490, 0, 6, 3, 1631, 0, 690},
{63, 1, 2113, 0, 0, 1, 2270, 287, 0, 2120, 0, 0, 103, 0},
{1162, 1595, 3, 0, 5, 0, 0, 8, 1610, 0, 1605, 1, 0, 90},
}
},
{
"TP63_tetrameric_HT-SELEX_ID-0734",
17,
{
{1586, 2261, 0, 2246, 692, 0, 14, 97, 649, 112, 993, 2192, 0, 2151, 75, 0, 49},
{26, 1, 2533, 0, 33, 0, 85, 1025, 478, 681, 1, 0, 2788, 0, 617, 0, 202},
{997, 185, 0, 76, 0, 4021, 0, 26, 2070, 1656, 2132, 48, 0, 1, 8, 3532, 1},
{115, 21, 0, 4, 2353, 0, 3025, 1961, 13, 829, 47, 45, 0, 192, 2823, 0, 3126},
}
},
{
"E2F2_dimeric_HT-SELEX_ID-0752",
16,
{
{40, 41, 41, 34, 17, 0, 0, 0, 0, 0, 0, 36, 19, 9, 1, 9},
{0, 0, 0, 1, 1, 6, 0, 31, 0, 31, 31, 3, 1, 0, 0, 3},
{0, 0, 0, 3, 8, 68, 68, 0, 70, 0, 3, 0, 0, 0, 0, 1},
{3, 2, 1, 13, 46, 2, 0, 0, 0, 0, 0, 8, 42, 51, 52, 37},
}
},
{
"FOXB1_ONECUT2_composite_CAP-SELEX_ID-1813",
17,
{
{472, 1052, 2, 2, 79, 1052, 5, 398, 840, 655, 234, 22, 1052, 1052, 1052, 7, 1052},
{0, 9, 0, 1052, 0, 0, 17, 32, 58, 11, 22, 198, 106, 95, 3, 1052, 20},
{580, 42, 1, 3, 1052, 0, 1, 3, 137, 83, 1052, 3, 3, 6, 36, 18, 35},
{0, 6, 1052, 9, 0, 2, 1052, 619, 17, 303, 45, 1052, 6, 3, 89, 484, 17},
}
},
{
"SRY_ssDNA-binding_HT-SELEX_ID-0799",
16,
{
{475, 475, 2, 475, 475, 0, 214, 161, 85, 80, 475, 2, 1, 0, 0, 8},
{12, 0, 475, 0, 6, 4, 105, 93, 161, 475, 1, 0, 1, 3, 0, 9},
{15, 1, 0, 2, 0, 0, 35, 46, 63, 26, 1, 2, 0, 475, 0, 3},
{13, 2, 0, 3, 0, 475, 121, 175, 166, 109, 0, 475, 475, 2, 475, 475},
}
},
{
"SOX7_ssDNA-binding_HT-SELEX_ID-0781",
16,
{
{282, 282, 1, 282, 282, 0, 103, 74, 48, 55, 282, 1, 2, 1, 1, 2},
{1, 1, 282, 0, 0, 1, 5, 11, 51, 164, 0, 0, 0, 0, 1, 2},
{1, 0, 0, 0, 12, 0, 129, 44, 79, 5, 0, 105, 0, 282, 1, 2},
{0, 0, 0, 0, 1, 282, 45, 153, 104, 58, 1, 177, 282, 0, 282, 282},
}
},
{
"SOX21_ssDNA-binding_HT-SELEX_ID-0770",
15,
{
{15806, 15806, 15, 15806, 15806, 6, 348, 1909, 128, 15806, 64, 84, 10, 33, 279},
{83, 250, 15806, 7, 13, 3, 15, 1271, 7221, 20, 9, 15, 4, 17, 790},
{199, 2008, 28, 22, 56, 30, 9624, 7901, 73, 40, 10733, 77, 15806, 37, 484},
{106, 232, 24, 1, 0, 15806, 5819, 4725, 8384, 1, 5073, 15806, 8, 15806, 15806},
}
},
{
"ELK1_dimeric_HT-SELEX_ID-0090",
17,
{
{680, 2650, 5, 237, 1, 1, 0, 8, 4, 31, 15, 8, 2887, 2844, 896, 293, 848},
{1305, 92, 3802, 0, 5, 4004, 3945, 19, 1983, 4137, 22, 22, 17, 38, 458, 1830, 633},
{748, 249, 227, 18, 0, 0, 0, 4152, 2130, 13, 4124, 4196, 36, 17, 2683, 334, 1410},
{885, 28, 198, 3595, 3651, 3, 2, 24, 4, 73, 10, 9, 8, 270, 38, 2421, 674},
}
},
{
"ESR1_dimeric_HT-SELEX_ID-3568",
17,
{
{571, 1549, 4, 6, 0, 0, 1549, 161, 69, 325, 0, 3, 1549, 2, 17, 2, 220},
{246, 36, 0, 1, 1, 1549, 2, 993, 698, 96, 51, 0, 19, 1549, 1549, 375, 529},
{519, 431, 1549, 1549, 1, 6, 2, 83, 711, 964, 1, 1549, 0, 0, 3, 51, 216},
{213, 1, 31, 0, 1549, 2, 0, 312, 70, 165, 1498, 2, 0, 2, 3, 1549, 583},
}
},
{
"RARA_dimeric_HT-SELEX_ID-0697",
15,
{
{3009, 1216, 2, 5, 147, 9, 3548, 3382, 3525, 3297, 2, 0, 21, 2, 3495},
{249, 24, 1, 0, 27, 4075, 0, 20, 25, 5, 0, 2, 13, 4029, 3},
{574, 1401, 2998, 2729, 49, 20, 92, 70, 19, 522, 2940, 2812, 16, 5, 1},
{204, 0, 1, 430, 2924, 48, 1, 316, 574, 0, 1, 893, 3106, 111, 1},
}
},
{
"ESRRA_dimeric_HT-SELEX_ID-0661",
17,
{
{5090, 5450, 110, 16, 247, 41, 4930, 1255, 1532, 373, 5566, 5621, 9, 1, 311, 6, 5553},
{40, 59, 181, 36, 51, 6144, 44, 706, 1661, 6006, 5, 9, 3, 3, 16, 6079, 18},
{400, 117, 5849, 5800, 646, 123, 1441, 416, 854, 895, 91, 25, 5673, 5709, 584, 122, 517},
{77, 40, 146, 31, 4771, 572, 362, 2928, 3565, 304, 17, 1, 158, 30, 4952, 556, 40},
}
},
{
"BATF3_dimeric_HT-SELEX_ID-0356",
14,
{
{40, 23, 396, 1, 0, 429, 1, 8, 0, 6, 420, 5, 18, 357},
{98, 11, 11, 0, 0, 0, 497, 0, 0, 513, 0, 39, 520, 24},
{30, 777, 20, 0, 776, 0, 0, 746, 2, 2, 0, 27, 7, 147},
{625, 17, 1, 732, 0, 0, 0, 0, 692, 3, 2, 684, 16, 49},
}
},
{
"NR2F6_dimeric_HT-SELEX_ID-0683",
14,
{
{4381, 8329, 10, 15, 1, 73, 13750, 13074, 13254, 5, 27, 1, 6, 12817},
{1100, 33, 1, 3, 42, 15733, 0, 35, 0, 3, 3, 39, 16374, 87},
{5303, 3734, 10418, 10366, 79, 112, 40, 470, 502, 10283, 10049, 78, 149, 1276},
{891, 5, 95, 130, 11035, 852, 1, 272, 2, 14, 235, 10827, 539, 24},
}
},
{
"ETV2_SPDEF_composite_CAP-SELEX_ID-0894",
17,
{
{5202, 5923, 8698, 9, 0, 20660, 9418, 43, 8, 20770, 10270, 17880, 3, 23, 19, 23, 152},
{5784, 10910, 19289, 14, 42, 179, 19079, 0, 13, 17, 5331, 208, 13, 20774, 20771, 1057, 10203},
{7466, 7770, 303, 20784, 20783, 123, 21, 20787, 20783, 9, 21, 12436, 24, 12, 9, 19505, 10147},
{2335, 972, 33, 28, 42, 34, 50, 2, 41, 7, 7911, 203, 20775, 12, 14, 6693, 6278},
}
},
{
"USF2_GABPA_composite_CAP-SELEX_ID-2512",
17,
{
{39, 4, 190, 0, 12, 1, 1, 190, 4, 10, 0, 0, 190, 190, 34, 8, 35},
{42, 190, 10, 118, 10, 3, 1, 1, 190, 190, 0, 1, 1, 1, 4, 38, 35},
{67, 6, 11, 10, 190, 3, 190, 7, 7, 3, 190, 190, 1, 1, 190, 15, 85},
{41, 0, 14, 71, 0, 190, 5, 4, 3, 1, 0, 2, 0, 21, 0, 190, 34},
}
},
{
"EGR1_RUNX2_composite_CAP-SELEX_ID-1628",
17,
{
{2907, 16, 441, 16, 7, 4, 2933, 7, 2126, 48, 721, 2265, 219, 93, 282, 188, 733},
{119, 3044, 169, 3041, 3042, 3046, 214, 3047, 30, 2977, 131, 83, 171, 1213, 362, 2982, 617},
{6, 7, 3027, 33, 16, 1, 22, 0, 865, 3, 2120, 161, 31, 91, 3012, 198, 2916},
{15, 20, 27, 46, 5, 191, 9, 2, 26, 19, 74, 538, 2626, 2987, 193, 270, 320},
}
},
{
"SRY_ssDNA-binding_HT-SELEX_ID-0800",
13,
{
{27, 0, 1611, 1611, 0, 1611, 824, 0, 1611, 6, 0, 5, 1611},
{60, 1611, 0, 1, 2, 20, 476, 1611, 0, 2, 1, 8, 35},
{2, 0, 1, 0, 2, 133, 116, 0, 0, 1, 2, 1611, 0},
{1611, 2, 0, 4, 1611, 42, 194, 0, 0, 1611, 1611, 0, 134},
}
},
{
"SOX21_ssDNA-binding_HT-SELEX_ID-0771",
16,
{
{888, 888, 4, 888, 888, 0, 279, 106, 178, 46, 888, 0, 4, 0, 6, 24},
{2, 13, 888, 0, 0, 1, 41, 27, 84, 465, 1, 3, 1, 2, 3, 70},
{10, 147, 5, 1, 1, 0, 441, 342, 411, 23, 4, 616, 0, 888, 10, 37},
{19, 23, 1, 1, 0, 888, 128, 413, 216, 353, 0, 272, 888, 0, 888, 888},
}
},
{
"E2F4_dimeric_HT-SELEX_ID-0754",
12,
{
{33, 10, 0, 0, 0, 0, 0, 0, 0, 196, 196, 196},
{0, 0, 0, 1, 0, 196, 1, 196, 196, 1, 3, 0},
{1, 3, 0, 196, 196, 0, 196, 0, 1, 0, 0, 0},
{196, 196, 196, 0, 0, 0, 0, 0, 0, 2, 5, 6},
}
},
{
"POU6F2_dimeric_HT-SELEX_ID-0229",
16,
{
{389, 0, 1025, 1021, 22, 18, 1042, 27, 57, 36, 650, 1082, 8, 49, 1090, 613},
{306, 1, 2, 4, 22, 39, 9, 185, 933, 10, 375, 23, 0, 1, 0, 87},
{145, 1, 7, 3, 81, 885, 3, 1618, 65, 11, 15, 8, 0, 0, 0, 255},
{571, 1683, 82, 0, 1638, 790, 23, 99, 53, 1614, 31, 11, 1550, 1515, 5, 396},
}
},
{
"HSF5_FOXA1_composite_CAP-SELEX_ID-2074",
17,
{
{719, 91, 422, 21, 13, 4, 8, 1245, 834, 379, 3, 1243, 1261, 1284, 0, 1282, 548},
{88, 1169, 27, 78, 4, 1286, 5, 6, 13, 6, 337, 143, 63, 4, 1056, 1, 196},
{370, 116, 1068, 6, 10, 2, 5, 97, 22, 903, 1, 4, 1, 7, 1, 11, 189},
{109, 123, 5, 1257, 1281, 5, 1286, 2, 441, 30, 949, 11, 7, 6, 509, 8, 354},
}
},
{
"SRY_ssDNA-binding_HT-SELEX_ID-0801",
13,
{
{6, 3, 674, 674, 1, 674, 279, 0, 674, 0, 1, 0, 674},
{4, 0, 0, 4, 2, 17, 204, 674, 1, 0, 0, 674, 7},
{0, 674, 0, 0, 2, 125, 88, 2, 0, 0, 0, 3, 3},
{674, 2, 5, 1, 674, 21, 104, 5, 3, 674, 674, 44, 27},
}
},
{
"RARG_dimeric_HT-SELEX_ID-0704",
17,
{
{117, 245, 0, 0, 1, 1, 265, 193, 9, 6, 229, 134, 203, 1, 0, 1, 6},
{4, 4, 0, 1, 0, 348, 0, 7, 58, 108, 20, 6, 9, 2, 2, 5, 369},
{100, 16, 185, 182, 1, 0, 6, 38, 106, 34, 18, 87, 66, 172, 138, 3, 2},
{6, 2, 4, 7, 205, 0, 1, 8, 39, 101, 54, 4, 1, 1, 49, 204, 19},
}
},
{
"HOXD12_ELK1_composite_CAP-SELEX_ID-0987",
16,
{
{501, 335, 143, 0, 17, 991, 991, 9, 4, 991, 991, 0, 991, 991, 991, 804},
{259, 576, 991, 2, 0, 4, 0, 9, 286, 673, 15, 3, 2, 5, 12, 107},
{490, 415, 5, 991, 991, 0, 0, 991, 0, 107, 514, 0, 5, 0, 6, 16},
{120, 197, 0, 5, 8, 6, 64, 0, 991, 6, 9, 991, 287, 1, 4, 64},
}
},
{
"CLOCK_EVX1_composite_CAP-SELEX_ID-1074",
16,
{
{1, 1859, 5, 13, 24, 4, 22, 350, 74, 190, 1859, 1859, 9, 280, 1859, 59},
{1859, 27, 1859, 0, 55, 3, 542, 507, 274, 320, 341, 46, 197, 458, 14, 39},
{0, 70, 0, 1859, 22, 1859, 100, 971, 1331, 29, 88, 12, 27, 1431, 1, 98},
{0, 0, 117, 4, 1859, 15, 1195, 30, 179, 1859, 37, 0, 1859, 427, 0, 1859},
}
},
{
"IRF3_trimeric_Methyl-HT-SELEX_ID-3450",
17,
{
{235, 170, 3188, 1046, 455, 282, 1, 2, 1063, 4741, 272, 238, 12665, 12670, 12605, 2893, 3029},
{455, 12636, 62, 3298, 1, 3, 526, 12670, 12586, 2869, 2145, 1, 0, 0, 34, 10927, 6145},
{8391, 13, 3997, 11444, 1, 1, 0, 2, 1155, 91, 12519, 12669, 22, 2, 2, 2145, 2007},
{3589, 1888, 5423, 564, 12610, 12670, 12670, 9, 767, 4969, 661, 13, 2, 84, 340, 199, 4461},
}
},
{
"VDR_dimeric_HT-SELEX_ID-0732",
16,
{
{5712, 20648, 8, 5, 267, 43, 35680, 3643, 6013, 5903, 20690, 6, 2, 263, 7, 37729},
{1471, 11, 5, 13, 455, 46948, 130, 8775, 12672, 2186, 14, 2, 7, 391, 45781, 137},
{23911, 12584, 28323, 3866, 919, 62, 3649, 1638, 2619, 22959, 12607, 28372, 2512, 1241, 73, 4040},
{173, 1, 11, 29506, 30107, 884, 210, 19613, 13845, 464, 3, 5, 29193, 28965, 1671, 149},
}
},
{
"E2F3_dimeric_HT-SELEX_ID-0076",
17,
{
{1369, 1917, 2202, 2309, 2207, 740, 53, 0, 0, 0, 0, 97, 2024, 1399, 1093, 437, 74},
{284, 46, 0, 0, 0, 0, 520, 3, 2490, 3, 2429, 2411, 653, 30, 10, 24, 429},
{588, 565, 13, 0, 46, 1453, 3761, 3871, 0, 3985, 0, 550, 0, 22, 12, 14, 127},
{399, 36, 234, 184, 466, 1985, 129, 0, 0, 0, 0, 36, 433, 2424, 2921, 2843, 2269},
}
},
{
"FOXD2_TCF3_composite_CAP-SELEX_ID-1830",
16,
{
{2693, 0, 7175, 18, 7, 8, 77, 3714, 4427, 759, 7175, 7175, 7175, 35, 7175, 3161},
{1567, 7175, 0, 7175, 7175, 9, 3, 666, 131, 1906, 348, 278, 48, 7175, 163, 1451},
{2790, 1, 2, 1005, 100, 4, 7175, 226, 2748, 33, 23, 35, 203, 39, 308, 1027},
{125, 5, 0, 25, 27, 7175, 1, 2569, 74, 5270, 499, 112, 62, 430, 396, 1537},
}
},
{
"RORB_dimeric_HT-SELEX_ID-1407",
17,
{
{5587, 4905, 734, 241, 5366, 1, 13, 21, 36, 6004, 745, 68, 5682, 7, 13, 221, 9},
{463, 89, 1118, 562, 91, 3, 3, 234, 5294, 0, 1428, 151, 77, 3, 6, 300, 5967},
{310, 377, 2926, 1249, 3331, 5993, 5999, 900, 16, 7, 5552, 226, 2572, 5988, 6000, 491, 56},
{918, 3844, 1225, 5539, 12, 95, 22, 5666, 3031, 31, 369, 5948, 10, 176, 16, 5842, 202},
}
},
{
"MLX_GABPA_composite_CAP-SELEX_ID-2172",
16,
{
{80, 284, 27, 27, 1, 0, 284, 284, 201, 0, 284, 2, 6, 2, 3, 111},
{82, 57, 284, 284, 2, 0, 2, 9, 13, 284, 1, 284, 2, 6, 3, 84},
{73, 91, 45, 2, 284, 284, 1, 1, 83, 1, 8, 1, 284, 4, 284, 58},
{49, 30, 7, 0, 1, 3, 3, 63, 6, 4, 3, 4, 1, 284, 1, 31},
}
},
{
"LHX6_dimeric_HT-SELEX_ID-0575",
16,
{
{15, 2564, 2661, 0, 0, 2692, 264, 236, 933, 57, 1, 1571, 2760, 0, 15, 2167},
{469, 68, 5, 3, 151, 4, 452, 1755, 401, 1591, 40, 19, 23, 54, 147, 11},
{5, 408, 5, 21, 29, 216, 3382, 343, 2213, 277, 6, 1442, 3, 5, 122, 844},
{2675, 22, 5, 2986, 2910, 0, 157, 1377, 84, 1461, 2923, 11, 0, 2874, 2766, 2},
}
},
{
"HOXD12_ELK1_composite_CAP-SELEX_ID-0986",
17,
{
{135, 230, 148, 95, 3, 0, 487, 487, 17, 7, 52, 54, 0, 487, 487, 487, 190},
{78, 77, 240, 487, 0, 0, 1, 2, 3, 0, 303, 0, 0, 10, 0, 59, 80},
{182, 257, 247, 34, 487, 487, 0, 0, 487, 0, 5, 487, 7, 5, 5, 3, 96},
{92, 61, 30, 5, 0, 8, 0, 29, 0, 487, 127, 0, 487, 75, 0, 27, 121},
}
},
{
"GMEB2_tetrameric_HT-SELEX_ID-3690",
17,
{
{25, 30, 2638, 0, 6, 19, 2638, 640, 15, 98, 197, 2638, 8, 0, 16, 1989, 573},
{1226, 803, 3, 2638, 3, 120, 33, 1244, 1252, 775, 168, 19, 2638, 5, 50, 200, 837},
{750, 163, 25, 0, 2638, 0, 138, 682, 1404, 1140, 55, 44, 0, 2638, 0, 649, 1142},
{637, 1836, 10, 5, 4, 2638, 310, 72, 0, 624, 2638, 21, 12, 0, 2638, 76, 86},
}
},
{
"E2F4_dimeric_HT-SELEX_ID-0753",
12,
{
{230, 230, 30, 1, 0, 0, 0, 0, 0, 230, 230, 230},
{0, 0, 0, 1, 0, 230, 0, 230, 230, 0, 3, 0},
{0, 8, 57, 230, 230, 0, 230, 0, 0, 0, 2, 0},
{15, 38, 230, 2, 0, 0, 0, 0, 0, 0, 2, 9},
}
},
{
"VENTX_dimeric_HT-SELEX_ID-0651",
17,
{
{3428, 2522, 970, 98, 15866, 15709, 17, 169, 856, 6029, 11155, 15722, 15186, 10147, 118, 1522, 15894},
{12885, 9522, 11154, 16, 43, 102, 45, 14712, 946, 1402, 40, 47, 302, 3924, 20982, 1376, 114},
{4459, 9847, 724, 36, 112, 105, 81, 10899, 20864, 12994, 204, 55, 50, 2610, 69, 20214, 12},
{2298, 1106, 7494, 17516, 16, 17, 17439, 3380, 393, 452, 4331, 1927, 1736, 306, 62, 26, 41},
}
},
{
"NR1D2_dimeric_HT-SELEX_ID-1403",
15,
{
{804, 29828, 66, 107, 28, 26, 60895, 3894, 67, 44879, 63, 262, 1549, 42, 56565},
{1877, 939, 85, 20, 481, 30265, 0, 7626, 466, 439, 25, 81, 2348, 56830, 44},
{5429, 30693, 58866, 60974, 4341, 13, 2, 50343, 969, 40772, 57509, 61054, 5189, 924, 9354},
{57431, 256, 4734, 37, 58858, 30822, 309, 2922, 60489, 127, 13104, 69, 57177, 7273, 538},
}
},
{
"SPDEF_unknown_HT-SELEX_ID-0121",
15,
{
{112, 148, 73, 16, 28, 15, 1, 0, 0, 0, 1271, 16, 11, 1216, 183},
{55, 21, 19, 11, 28, 1583, 1604, 1602, 0, 0, 8, 16, 648, 50, 164},
{664, 350, 673, 702, 11, 19, 8, 0, 703, 703, 0, 4, 1, 4, 125},
{154, 747, 180, 12, 945, 5, 1, 0, 0, 1, 5, 937, 553, 186, 770},
}
},
{
"E2F3_dimeric_HT-SELEX_ID-3362",
16,
{
{11774, 9758, 4706, 2828, 2537, 72, 11, 17, 26, 14, 0, 27525, 27860, 28547, 25059, 6056},
{2813, 153, 81, 320, 98, 3846, 0, 29393, 14, 29427, 29368, 3862, 113, 80, 397, 8775},
{8684, 336, 83, 109, 3968, 29311, 29421, 9, 29386, 0, 3755, 78, 272, 92, 114, 2756},
{6153, 25118, 28522, 27783, 27496, 0, 12, 24, 25, 8, 71, 2530, 2677, 4552, 9732, 11838},
}
},
{
"RUNX3_FOXD2_composite_CAP-SELEX_ID-2403",
17,
{
{195, 454, 771, 856, 31, 40, 34, 14, 856, 849, 708, 470, 216, 845, 825, 856, 0},
{334, 60, 18, 7, 843, 854, 13, 843, 3, 11, 103, 7, 279, 104, 13, 2, 849},
{138, 11, 187, 31, 26, 4, 853, 3, 2, 29, 196, 387, 15, 2, 3, 10, 2},
{190, 391, 47, 15, 22, 24, 10, 47, 42, 0, 47, 0, 661, 109, 55, 5, 26},
}
},
{
"SRF_dimeric_HT-SELEX_ID-0160",
16,
{
{214, 75, 627, 0, 3, 1137, 54, 1163, 1, 1162, 439, 8, 8, 262, 337, 913},
{125, 152, 611, 1771, 1787, 13, 0, 0, 5, 0, 12, 9, 2, 105, 1023, 63},
{80, 1144, 144, 15, 11, 18, 6, 2, 8, 0, 0, 1896, 1872, 670, 145, 98},
{1129, 372, 167, 0, 19, 61, 1571, 0, 1610, 16, 1074, 0, 7, 686, 72, 248},
}
},
{
"E2F8_dimeric_HT-SELEX_ID-0755",
12,
{
{3, 0, 0, 0, 0, 0, 4, 0, 2, 80, 83, 79},
{3, 3, 0, 98, 96, 97, 7, 96, 93, 1, 0, 2},
{1, 0, 1, 0, 0, 1, 119, 0, 4, 3, 0, 1},
{87, 90, 92, 1, 3, 0, 0, 1, 0, 1, 0, 4},
}
},
{
"ESRRG_dimeric_HT-SELEX_ID-0664",
17,
{
{2868, 3068, 24, 6, 195, 16, 2867, 578, 549, 105, 453, 2648, 3134, 31, 0, 163, 9},
{50, 50, 0, 0, 11, 3057, 12, 796, 695, 700, 1597, 6, 92, 2, 3, 3, 3429},
{268, 72, 3528, 3561, 285, 91, 779, 363, 654, 223, 1242, 683, 40, 3413, 3614, 360, 50},
{55, 4, 148, 8, 2897, 630, 19, 1446, 1340, 2215, 188, 81, 0, 68, 4, 2784, 286},
}
},
{
"FOXB1_TCF4_composite_CAP-SELEX_ID-1820",
17,
{
{3047, 6557, 67, 17585, 81, 75, 27, 307, 6299, 3795, 96, 15438, 17315, 17526, 19, 17458, 5686},
{7135, 3031, 17607, 37, 15710, 17559, 7, 21, 581, 630, 4526, 4589, 903, 89, 9799, 135, 4055},
{2442, 9646, 11, 74, 5596, 385, 20, 17547, 400, 15680, 38, 90, 80, 130, 118, 226, 3068},
{4986, 694, 25, 32, 190, 69, 17607, 26, 15819, 2336, 13074, 390, 510, 152, 7756, 222, 4801},
}
},
{
"ELK1_IRF8_composite_CAP-SELEX_ID-1680",
17,
{
{1436, 2300, 217, 131, 0, 486, 2300, 2300, 1255, 5, 3, 2300, 2300, 2300, 98, 231, 797},
{115, 152, 2300, 2300, 2, 14, 9, 9, 940, 1067, 6, 125, 15, 8, 2300, 756, 403},
{302, 109, 207, 2, 2300, 2300, 5, 0, 2300, 5, 2300, 6, 27, 14, 171, 122, 712},
{447, 422, 54, 2, 2, 3, 5, 272, 249, 1233, 11, 9, 217, 47, 23, 1544, 388},
}
},
{
"ERF_SREBF2_composite_CAP-SELEX_ID-1080",
17,
{
{73, 93, 58, 5, 2, 373, 373, 227, 4, 37, 373, 0, 0, 30, 0, 299, 7},
{99, 211, 373, 7, 15, 7, 61, 0, 4, 373, 2, 373, 96, 10, 0, 0, 111},
{122, 162, 1, 373, 373, 0, 0, 146, 13, 7, 4, 5, 373, 8, 373, 24, 8},
{78, 17, 34, 0, 14, 31, 73, 1, 352, 12, 1, 15, 5, 373, 10, 50, 246},
}
},
{
"CREB3L1_dimeric_HT-SELEX_ID-0818",
14,
{
{21, 2, 0, 1, 0, 65, 0, 0, 0, 4, 65, 3, 3, 65},
{13, 9, 0, 65, 65, 0, 65, 0, 0, 65, 2, 24, 65, 5},
{20, 1, 65, 0, 0, 0, 0, 65, 0, 1, 5, 12, 1, 6},
{12, 65, 0, 0, 0, 0, 0, 0, 65, 0, 2, 27, 3, 2},
}
},
{
"ALX1_dimeric_HT-SELEX_ID-2994",
11,
{
{87, 18064, 18064, 1, 3, 18064, 6395, 18064, 0, 2, 18064},
{0, 0, 0, 0, 8, 237, 37, 6, 0, 6, 0},
{0, 0, 3, 0, 0, 145, 18064, 28, 3, 1, 0},
{18064, 79, 1, 18064, 18064, 304, 0, 2, 18064, 18064, 24},
}
},
{
"CPSF4_ssDNA-binding_HT-SELEX_ID-3779",
17,
{
{287, 20, 306, 659, 4, 223, 709, 17, 67, 997, 9, 32, 19, 11, 642, 80, 24},
{1006, 1503, 1360, 167, 1505, 1502, 63, 1506, 1508, 81, 1512, 1513, 1510, 1516, 74, 1471, 1509},
{125, 17, 103, 212, 15, 151, 508, 7, 57, 305, 2, 23, 12, 10, 450, 12, 16},
{139, 11, 62, 477, 34, 61, 234, 13, 152, 132, 23, 2, 30, 14, 348, 2, 12},
}
},
{
"IRF3_trimeric_HT-SELEX_ID-0147",
17,
{
{4596, 3597, 8451, 12887, 18311, 19157, 14210, 288, 154, 19385, 19350, 19428, 423, 711, 394, 19322, 19386},
{6118, 7115, 700, 17, 83, 214, 14600, 7338, 14, 15, 15, 22, 18363, 18316, 8, 137, 51},
{7839, 9273, 14773, 9047, 3484, 193, 5575, 26852, 27999, 55, 59, 43, 1150, 3396, 27995, 83, 36},
{4120, 2952, 2099, 629, 2153, 377, 6865, 3058, 19, 10, 54, 324, 864, 2348, 8, 26, 486},
}
},
{
"NR2F6_dimeric_HT-SELEX_ID-3507",
15,
{
{6349, 8959, 31, 38, 26, 4, 9114, 2492, 66, 387, 11749, 159, 82, 23, 910},
{727, 26, 1, 12, 78, 11749, 39, 3333, 333, 206, 255, 11749, 11749, 2844, 3745},
{3736, 2789, 11749, 11749, 253, 216, 2634, 2972, 67, 11749, 107, 0, 9, 26, 718},
{937, 20, 124, 145, 11749, 443, 46, 2952, 11749, 9, 3, 36, 24, 8905, 6376},
}
},
{
"GCM1_ELK3_composite_CAP-SELEX_ID-0937",
16,
{
{535, 0, 8, 164, 0, 4, 621, 185, 0, 8, 0, 6, 632, 639, 65, 4},
{45, 632, 628, 498, 25, 605, 0, 110, 634, 636, 37, 17, 26, 70, 85, 216},
{176, 0, 0, 0, 627, 14, 0, 247, 54, 3, 635, 641, 21, 1, 566, 42},
{35, 7, 0, 19, 12, 121, 12, 93, 18, 0, 11, 52, 35, 100, 26, 373},
}
},
{
"BACH2_dimeric_HT-SELEX_ID-3209",
17,
{
{178, 202, 250, 50, 15, 324, 4, 96, 323, 0, 0, 0, 0, 322, 0, 2, 106},
{32, 11, 11, 85, 196, 0, 0, 0, 0, 324, 0, 0, 320, 15, 63, 100, 94},
{50, 26, 27, 93, 114, 0, 0, 326, 1, 0, 327, 0, 116, 0, 0, 189, 68},
{61, 90, 46, 93, 0, 3, 317, 0, 0, 0, 0, 323, 0, 0, 259, 31, 54},
}
},
{
"SOX21_ssDNA-binding_HT-SELEX_ID-0773",
13,
{
{141, 59, 5839, 5839, 8, 222, 745, 69, 5839, 0, 1, 24, 5839},
{22, 0, 3, 0, 3, 9, 531, 1920, 11, 0, 4, 5839, 38},
{85, 5839, 17, 11, 12, 4460, 2202, 42, 26, 1796, 0, 23, 125},
{5839, 0, 0, 0, 5839, 1148, 2361, 3808, 6, 4042, 5839, 0, 12},
}
},
{
"NFATC1_dimeric_HT-SELEX_ID-0187",
15,
{
{577, 9, 3, 0, 61, 8746, 755, 5052, 6660, 300, 200, 63, 10372, 10067, 9133},
{77, 24, 1412, 14826, 14670, 167, 5883, 699, 421, 2376, 377, 39, 10, 11, 541},
{795, 0, 0, 4, 1310, 3839, 585, 1538, 5336, 263, 17064, 17150, 911, 9, 45},
{12535, 13590, 13786, 20, 230, 107, 7416, 4597, 617, 12044, 85, 3, 14, 0, 586},
}
},
{
"ETV6_dimeric_HT-SELEX_ID-0107",
15,
{
{496, 758, 39, 133, 3611, 3599, 346, 110, 15, 2, 3644, 3668, 300, 15, 1076},
{3347, 4186, 78, 121, 12, 72, 1320, 4209, 1, 1, 3, 10, 51, 1151, 360},
{875, 274, 2663, 2682, 22, 34, 1640, 11, 2656, 2657, 69, 6, 2565, 56, 1413},
{373, 189, 61, 43, 44, 18, 2, 303, 1, 0, 7, 7, 4, 2360, 245},
}
},
{
"TFCP2_tetrameric_Methyl-HT-SELEX_ID-3338",
17,
{
{174, 137, 0, 9, 40, 3, 43, 10, 29, 74, 178, 124, 0, 2, 27, 1, 44},
{0, 2, 182, 167, 3, 0, 6, 4, 47, 19, 8, 1, 189, 166, 0, 4, 4},
{0, 0, 8, 5, 168, 187, 0, 6, 24, 59, 10, 7, 0, 6, 178, 180, 0},
{30, 49, 0, 19, 0, 1, 135, 180, 86, 34, 20, 56, 0, 46, 5, 0, 143},
}
},
{
"HOXB2_PAX9_composite_CAP-SELEX_ID-0981",
16,
{
{204, 0, 111, 0, 2533, 3, 0, 0, 652, 15, 21, 2533, 112, 0, 1028, 1029},
{1798, 0, 68, 2533, 11, 2533, 0, 2533, 925, 941, 2533, 0, 347, 99, 1, 827},
{736, 2533, 6, 0, 7, 9, 2533, 590, 236, 0, 374, 446, 275, 0, 616, 679},
{142, 23, 2533, 73, 2, 164, 5, 7, 720, 2533, 5, 0, 2533, 2533, 889, 0},
}
},
{
"RORA_dimeric_HT-SELEX_ID-0706",
17,
{
{1160, 4246, 4078, 5388, 0, 6, 16, 1, 5209, 4707, 2652, 613, 835, 1229, 4296, 0, 0},
{2362, 1157, 222, 2, 2, 0, 11, 5908, 9, 579, 1514, 1005, 1699, 1434, 11, 2, 4},
{1433, 777, 2211, 180, 7033, 6983, 45, 16, 21, 197, 870, 455, 402, 2991, 1068, 6965, 6758},
{972, 498, 507, 0, 6, 12, 5847, 3, 6, 426, 440, 3821, 2963, 619, 4, 9, 0},
}
},
{
"MGA_EVX1_composite_CAP-SELEX_ID-1015",
17,
{
{1838, 296, 0, 96, 0, 767, 1, 1838, 1838, 57, 0, 995, 1146, 97, 804, 133, 183},
{106, 4, 8, 18, 0, 159, 3, 0, 1, 0, 18, 165, 377, 1169, 133, 2, 66},
{1074, 1838, 1838, 0, 1838, 219, 58, 0, 67, 18, 1143, 324, 71, 463, 657, 96, 0},
{488, 1, 0, 1838, 1, 692, 1838, 39, 7, 1838, 694, 843, 244, 108, 244, 1607, 1838},
}
},
{
"MYBL2_dimeric_HT-SELEX_ID-0182",
16,
{
{1746, 135, 223, 36, 6, 6, 2069, 1194, 1664, 2039, 145, 157, 85, 3, 12, 2036},
{64, 1750, 1713, 9, 10, 7, 20, 451, 8, 78, 1843, 1837, 3, 27, 29, 86},
{907, 52, 354, 3302, 127, 5, 330, 945, 639, 281, 56, 224, 3232, 226, 3, 338},
{291, 4, 26, 3, 2627, 2622, 92, 179, 34, 184, 34, 85, 1, 2605, 2629, 187},
}
},
{
"ZNF238_FLI1_composite_CAP-SELEX_ID-2555",
17,
{
{202, 447, 87, 165, 1, 1, 745, 624, 262, 115, 736, 24, 737, 23, 6, 24, 7},
{208, 45, 525, 692, 0, 1, 0, 17, 22, 703, 7, 738, 22, 40, 708, 71, 16},
{208, 249, 188, 21, 745, 745, 0, 2, 582, 40, 88, 91, 19, 120, 38, 43, 743},
{127, 80, 38, 0, 0, 0, 5, 287, 1, 39, 17, 20, 17, 713, 13, 733, 31},
}
},
{
"PPARD_dimeric_HT-SELEX_ID-3548",
16,
{
{4797, 4470, 6328, 101, 126, 21, 46, 13105, 12527, 12693, 35, 29, 0, 115, 12302, 3806},
{2889, 1311, 75, 20, 10, 28, 11669, 0, 34, 7, 12, 1, 39, 11920, 39, 3779},
{2378, 7620, 6808, 13067, 12074, 415, 931, 151, 866, 1081, 13135, 12249, 406, 655, 1641, 2027},
{3116, 977, 13, 87, 2112, 12957, 1894, 0, 400, 0, 45, 1832, 12921, 1600, 51, 3568},
}
},
{
"TBX3_GABPA_composite_CAP-SELEX_ID-2438",
17,
{
{325, 90, 22, 1, 0, 446, 446, 154, 4, 200, 446, 0, 446, 11, 42, 87, 116},
{29, 446, 446, 0, 0, 2, 15, 69, 7, 82, 8, 446, 1, 446, 446, 97, 177},
{65, 96, 0, 446, 446, 0, 2, 446, 3, 130, 102, 5, 20, 14, 96, 43, 73},
{26, 8, 0, 0, 1, 6, 94, 10, 446, 34, 30, 4, 3, 4, 97, 446, 80},
}
},
{
"SPDEF_unknown_HT-SELEX_ID-0119",
16,
{
{1468, 312, 5473, 97, 2053, 5750, 5764, 1179, 5403, 4410, 68, 124, 5731, 2366, 3784, 1829},
{675, 5037, 203, 1, 243, 3, 22, 21, 4, 1265, 139, 76, 0, 3, 850, 3732},
{2903, 385, 170, 5689, 1386, 4, 58, 4700, 443, 0, 5764, 249, 99, 0, 7, 30},
{720, 277, 103, 33, 2085, 26, 0, 33, 7, 116, 0, 5683, 273, 3405, 1299, 341},
}
},
{
"HNF4A_dimeric_HT-SELEX_ID-0670",
16,
{
{508, 662, 12, 135, 12, 0, 1850, 1850, 1850, 0, 0, 69, 4, 1136, 0, 263},
{165, 28, 0, 29, 25, 1850, 5, 0, 22, 2, 0, 1850, 1850, 3, 582, 442},
{1341, 1187, 1850, 1850, 619, 8, 85, 46, 12, 1850, 38, 298, 10, 713, 429, 327},
{275, 17, 1, 124, 1850, 196, 0, 29, 8, 0, 1850, 305, 132, 71, 839, 818},
}
},
{
"PITX1_TBX21_spacing_CAP-SELEX_ID-1361",
16,
{
{341, 60, 0, 6, 4, 69, 31, 388, 371, 178, 55, 20, 396, 7, 24, 407},
{4, 15, 0, 73, 0, 127, 38, 0, 13, 27, 2, 0, 0, 0, 4, 0},
{90, 342, 399, 35, 406, 13, 342, 50, 84, 212, 383, 401, 23, 17, 0, 8},
{13, 68, 0, 400, 8, 196, 69, 3, 39, 14, 6, 1, 6, 396, 398, 12},
}
},
{
"GMEB2_tetrameric_HT-SELEX_ID-0253",
14,
{
{551, 716, 3, 1, 0, 1042, 1042, 166, 15, 1042, 0, 0, 1, 698},
{7, 0, 1042, 0, 33, 26, 53, 1042, 1042, 4, 1042, 57, 176, 0},
{85, 325, 1, 1042, 0, 356, 5, 351, 11, 31, 0, 1042, 1, 4},
{490, 1, 0, 1, 1042, 1, 22, 49, 139, 2, 0, 1, 866, 339},
}
},
{
"RORB_dimeric_HT-SELEX_ID-1408",
17,
{
{1221, 760, 221, 110, 1203, 1, 12, 47, 1, 1304, 12, 50, 1290, 6, 38, 0, 1213},
{132, 33, 509, 185, 30, 1, 8, 159, 1353, 3, 245, 1, 135, 1357, 1349, 513, 261},
{87, 71, 422, 338, 508, 1354, 1354, 186, 9, 231, 3, 1349, 152, 4, 2, 34, 241},
{190, 583, 207, 1213, 3, 35, 18, 1299, 57, 9, 1303, 1, 65, 10, 4, 1206, 98},
}
},
{
"SPDEF_unknown_HT-SELEX_ID-0118",
15,
{
{79, 48, 31, 7, 31, 0, 0, 0, 0, 0, 232, 15, 3, 239, 20},
{16, 13, 14, 32, 0, 285, 271, 272, 0, 0, 4, 10, 71, 1, 33},
{238, 51, 224, 227, 4, 12, 4, 0, 235, 232, 0, 0, 0, 0, 22},
{46, 196, 89, 77, 205, 0, 3, 0, 0, 3, 2, 201, 162, 7, 175},
}
},
{
"HES7_dimeric_HT-SELEX_ID-0320",
12,
{
{168, 24, 160, 1, 1864, 0, 4, 3, 2, 8, 0, 946},
{790, 19, 29, 1864, 3, 1864, 1, 3, 1, 1864, 1864, 47},
{43, 1864, 1864, 0, 7, 0, 1864, 1, 1864, 5, 9, 734},
{863, 3, 2, 3, 0, 0, 1, 1864, 0, 93, 9, 137},
}
},
{
"NKX2-8_dimeric_Methyl-HT-SELEX_ID-2819",
14,
{
{176, 1592, 120, 147, 6, 5, 5, 0, 0, 1614, 23, 79, 83, 270},
{249, 18, 94, 15, 1, 1766, 8, 2, 9, 18, 829, 239, 50, 1299},
{1221, 302, 0, 1740, 0, 32, 1777, 0, 0, 179, 34, 59, 1727, 83},
{131, 71, 1762, 0, 1772, 0, 0, 1779, 1777, 16, 948, 1615, 51, 126},
}
},
{
"EGR1_RFX3_composite_CAP-SELEX_ID-1627",
17,
{
{126, 9, 27, 297, 8, 176, 50, 48, 367, 367, 2, 160, 11, 96, 4, 0, 20},
{73, 367, 367, 42, 8, 2, 46, 367, 0, 1, 367, 122, 367, 15, 367, 367, 367},
{85, 14, 0, 19, 1, 191, 316, 23, 29, 11, 0, 50, 0, 271, 1, 4, 5},
{82, 21, 19, 70, 367, 0, 4, 13, 38, 5, 45, 35, 8, 51, 8, 0, 40},
}
},
{
"HESX1_dimeric_HT-SELEX_ID-0513",
15,
{
{255, 21, 1185, 1176, 11, 22, 420, 182, 15, 1167, 1200, 20, 87, 1186, 471},
{472, 28, 1, 1, 4, 17, 2, 0, 872, 46, 40, 27, 41, 2, 99},
{183, 11, 18, 6, 14, 22, 1014, 1301, 15, 33, 31, 7, 7, 24, 416},
{460, 1242, 37, 3, 1247, 1225, 8, 129, 552, 53, 21, 1222, 1218, 32, 311},
}
},
{
"RFX4_dimeric_HT-SELEX_ID-0239",
15,
{
{811, 61, 2, 168, 294, 1, 7, 3499, 1601, 4, 831, 4172, 4295, 10, 741},
{2231, 0, 35, 344, 67, 4324, 1339, 724, 111, 3, 3978, 7, 19, 4263, 1332},
{1303, 5474, 4, 9, 5375, 0, 22, 1212, 3171, 5409, 6, 176, 24, 0, 2711},
{779, 89, 4893, 4804, 77, 3, 3205, 0, 55, 2, 594, 1167, 2, 8, 181},
}
},
{
"ELK1_FOXI1_composite_CAP-SELEX_ID-0844",
16,
{
{512, 116, 0, 0, 176, 1043, 1043, 14, 183, 304, 672, 1043, 1043, 0, 1043, 251},
{0, 793, 1043, 0, 0, 4, 0, 252, 607, 5, 371, 32, 13, 1043, 18, 2},
{531, 251, 0, 1043, 1043, 0, 4, 741, 860, 17, 0, 22, 528, 0, 1, 340},
{10, 0, 7, 23, 0, 36, 35, 36, 18, 739, 9, 0, 0, 170, 211, 450},
}
},
{
"ETV3_dimeric_HT-SELEX_ID-3296",
17,
{
{40, 5, 98, 0, 0, 98, 98, 33, 3, 14, 6, 8, 72, 0, 21, 3, 1},
{15, 39, 1172, 0, 0, 0, 4, 0, 1, 7, 30, 60, 2, 63, 0, 0, 98},
{25, 30, 7, 98, 98, 0, 1, 65, 2, 53, 51, 5, 27, 0, 7, 0, 0},
{17, 24, 0, 0, 0, 3, 14, 0, 92, 24, 10, 25, 0, 36, 98, 98, 1},
}
},
{
"SOX14_ssDNA-binding_HT-SELEX_ID-0761",
12,
{
{2057, 0, 2057, 2057, 0, 2057, 940, 14, 2057, 0, 0, 5},
{21, 2057, 5, 726, 7, 14, 642, 2057, 0, 6, 0, 2},
{21, 11, 0, 0, 0, 76, 265, 4, 1, 0, 1, 2057},
{174, 0, 33, 4, 2057, 495, 210, 2, 1, 2057, 2057, 0},
}
},
{
"KLF10_dimeric_HT-SELEX_ID-3807",
17,
{
{4746, 6633, 633, 18751, 238, 13506, 1, 0, 0, 7545, 934, 2787, 7207, 890, 18980, 162, 11219},
{2435, 12654, 19619, 1663, 19907, 11, 19995, 19994, 19244, 11403, 13118, 3192, 11150, 19414, 1558, 19883, 62},
{14086, 1299, 98, 1723, 3, 6234, 2, 0, 0, 587, 770, 11670, 1323, 173, 1232, 0, 8480},
{1251, 1373, 485, 6, 157, 543, 0, 0, 2198, 2686, 6274, 2346, 3556, 519, 27, 266, 541},
}
},
{
"SPIB_HOXC10_composite_CAP-SELEX_ID-2422",
17,
{
{70, 109, 114, 85, 18, 51, 1, 0, 137, 137, 0, 3, 51, 54, 5, 137, 137},
{19, 33, 0, 5, 9, 84, 0, 1, 0, 0, 6, 10, 86, 7, 13, 7, 8},
{39, 4, 5, 8, 119, 35, 137, 137, 0, 0, 137, 0, 0, 83, 3, 9, 9},
{10, 28, 23, 52, 7, 2, 1, 1, 0, 3, 0, 137, 30, 3, 137, 21, 5},
}
},
{
"FOXB1_dimeric_HT-SELEX_ID-0400",
17,
{
{1320, 2012, 968, 552, 42, 2351, 3081, 3101, 6, 3106, 83, 84, 196, 3076, 167, 2327, 464},
{324, 221, 272, 98, 399, 937, 132, 21, 147, 8, 12, 15, 13, 37, 3189, 242, 963},
{161, 750, 487, 3632, 14, 7, 4, 15, 9, 101, 32, 61, 3249, 212, 118, 217, 213},
{1836, 363, 2148, 109, 3538, 8, 22, 61, 3605, 3, 3607, 3589, 1314, 86, 855, 822, 1843},
}
},
{
"NFATC3_dimeric_Methyl-HT-SELEX_ID-3678",
14,
{
{408, 153, 9, 22, 0, 36, 1304, 2, 3, 2, 2738, 2738, 2738, 1193},
{433, 31, 10, 28, 2738, 2738, 0, 1442, 18, 24, 22, 26, 331, 731},
{734, 358, 12, 27, 19, 6, 1433, 0, 2738, 2738, 3, 17, 33, 387},
{1162, 2738, 2738, 2738, 7, 7, 6, 1296, 28, 9, 14, 11, 174, 426},
}
},
{
"ATF3_ONECUT1_composite_CAP-SELEX_ID-1437",
17,
{
{84, 0, 0, 256, 2, 54, 0, 17, 256, 2, 28, 41, 109, 256, 8, 31, 100},
{66, 0, 2, 0, 256, 3, 2, 256, 2, 72, 104, 140, 0, 54, 11, 256, 23},
{106, 0, 256, 3, 0, 256, 0, 12, 0, 12, 20, 18, 138, 83, 103, 44, 256},
{0, 256, 2, 2, 12, 0, 256, 0, 0, 170, 104, 57, 9, 17, 256, 41, 6},
}
},
{
"IRF3_trimeric_HT-SELEX_ID-3453",
17,
{
{18171, 4160, 7986, 41075, 41212, 41451, 8335, 4502, 4858, 41028, 40291, 41456, 2024, 2776, 2091, 40003, 41333},
{10241, 10453, 824, 284, 78, 449, 23534, 13883, 41, 138, 14, 32, 32753, 30418, 33, 1349, 213},
{4483, 29636, 39062, 3585, 1996, 61, 7825, 22409, 40730, 1875, 155, 19, 8147, 6805, 41341, 1882, 169},
{8963, 3120, 1061, 1910, 990, 1629, 2164, 11546, 91, 320, 2603, 2785, 2654, 8076, 15, 130, 2357},
}
},
{
"ATF3_ONECUT1_composite_CAP-SELEX_ID-1438",
17,
{
{0, 0, 256, 2, 54, 0, 17, 256, 2, 28, 41, 109, 256, 8, 31, 100, 256},
{0, 2, 0, 256, 3, 2, 256, 2, 72, 104, 140, 0, 54, 11, 256, 25, 9},
{0, 256, 3, 0, 256, 0, 12, 0, 12, 20, 18, 138, 84, 103, 44, 256, 144},
{256, 2, 2, 12, 0, 256, 0, 0, 170, 104, 57, 9, 18, 256, 41, 6, 109},
}
},
{
"ELK1_IRF8_composite_CAP-SELEX_ID-1681",
17,
{
{1692, 6683, 201, 2523, 301, 27, 19, 22, 1543, 4019, 3256, 325, 172, 10021, 9977, 10076, 326},
{5384, 1196, 7830, 106, 79, 10171, 10171, 117, 1393, 455, 923, 9080, 55, 311, 101, 121, 9661},
{940, 3142, 632, 248, 43, 17, 37, 9961, 7470, 78, 1696, 415, 10169, 228, 309, 98, 2312},
{2162, 651, 2106, 9195, 10152, 24, 17, 574, 4006, 5627, 4303, 2659, 43, 179, 848, 186, 258},
}
},
{
"ETV5_ETV7_composite_CAP-SELEX_ID-0900",
17,
{
{118, 136, 4, 1, 458, 273, 0, 3, 458, 20, 124, 41, 8, 3, 93, 74, 68},
{108, 123, 0, 0, 9, 185, 0, 3, 0, 132, 2, 8, 458, 458, 134, 201, 86},
{159, 153, 458, 458, 4, 0, 458, 458, 0, 4, 323, 11, 5, 7, 458, 257, 200},
{73, 46, 0, 0, 0, 0, 0, 0, 1, 458, 135, 458, 2, 39, 243, 190, 104},
}
},
{
"ETV7_dimeric_HT-SELEX_ID-3325",
16,
{
{2801, 4836, 43, 12, 17686, 17686, 3944, 608, 11612, 263, 447, 340, 10, 26, 1727, 1973},
{7595, 12850, 20, 14, 80, 218, 1003, 4938, 530, 13878, 46, 18, 17686, 17686, 3535, 5348},
{5333, 3532, 17686, 17686, 16, 39, 13742, 518, 4963, 1018, 271, 73, 18, 25, 12887, 7644},
{1957, 1720, 8, 19, 337, 446, 235, 11622, 580, 3808, 17686, 17686, 6, 28, 4799, 2721},
}
},
{
"NFATC1_ONECUT1_spacing_CAP-SELEX_ID-2710",
17,
{
{124, 305, 34, 3, 2, 305, 4, 6, 47, 56, 11, 2, 3, 305, 305, 305, 213},
{134, 1, 2, 305, 2, 1, 55, 219, 41, 55, 71, 7, 5, 10, 12, 52, 18},
{21, 10, 7, 5, 305, 4, 9, 6, 213, 106, 7, 305, 305, 15, 4, 26, 20},
{27, 24, 305, 75, 1, 9, 305, 73, 4, 88, 234, 4, 2, 8, 8, 56, 54},
}
},
{
"GMEB1_tetrameric_HT-SELEX_ID-3691",
17,
{
{115, 562, 8890, 14, 26, 14, 8890, 5649, 2571, 185, 373, 8890, 20, 318, 93, 6786, 5676},
{517, 578, 22, 8890, 10, 1241, 1804, 2810, 1861, 262, 732, 19, 8890, 11, 1078, 2104, 2491},
{2509, 1866, 1078, 7, 8890, 35, 709, 252, 2001, 2529, 1851, 1258, 17, 8890, 33, 508, 612},
{5749, 7025, 98, 331, 20, 8890, 375, 179, 2457, 5915, 8890, 18, 31, 8, 8890, 566, 111},
}
},
{
"MYBL1_ELF1_composite_CAP-SELEX_ID-1017",
14,
{
{154, 187, 29, 33, 0, 15, 370, 370, 10, 3, 0, 0, 0, 290},
{87, 183, 370, 370, 15, 20, 0, 7, 370, 370, 3, 0, 0, 33},
{73, 33, 131, 11, 370, 370, 0, 4, 4, 6, 370, 0, 0, 80},
{55, 84, 4, 0, 14, 0, 18, 7, 0, 0, 0, 370, 370, 25},
}
},
{
"NR3C1_dimeric_HT-SELEX_ID-0685",
17,
{
{6520, 8885, 40, 8932, 18207, 0, 18421, 2470, 7736, 11413, 81, 0, 8, 8832, 33, 234, 6219},
{2274, 107, 7, 599, 8, 24481, 18, 9569, 3656, 964, 565, 11, 9, 3149, 24380, 14665, 8912},
{9169, 12768, 27337, 2854, 9, 14, 698, 1583, 5589, 7861, 50, 27160, 50, 648, 5, 188, 3101},
{4861, 225, 38, 10448, 10, 0, 71, 10711, 5972, 1822, 23751, 5, 24434, 10375, 58, 9821, 5075},
}
},
{
"PRDM1_FOXD2_composite_CAP-SELEX_ID-2382",
17,
{
{120, 219, 596, 370, 408, 150, 591, 654, 659, 8, 659, 652, 33, 40, 33, 655, 650},
{189, 20, 31, 104, 30, 227, 60, 6, 7, 655, 1, 7, 4, 127, 11, 43, 7},
{39, 5, 97, 148, 251, 7, 5, 1, 9, 1, 0, 18, 464, 168, 652, 20, 32},
{314, 428, 10, 40, 3, 412, 143, 9, 2, 24, 6, 34, 184, 326, 8, 5, 5},
}
},
{
"SPDEF_unknown_HT-SELEX_ID-0122",
16,
{
{493, 129, 2189, 69, 828, 2329, 2329, 587, 2001, 1259, 0, 5, 2331, 1605, 888, 1430},
{334, 2103, 183, 36, 241, 8, 14, 37, 9, 1016, 84, 0, 0, 0, 1103, 875},
{1423, 183, 86, 2278, 532, 0, 33, 1838, 333, 15, 2334, 224, 17, 0, 4, 15},
{83, 62, 40, 44, 731, 2, 0, 12, 29, 60, 0, 2232, 102, 723, 409, 53},
}
},
{
"HES7_ETV5_composite_CAP-SELEX_ID-1916",
17,
{
{255, 200, 169, 29, 2243, 481, 479, 21, 75, 603, 46, 257, 57, 98, 2235, 1820, 272},
{262, 118, 140, 2276, 3, 2267, 1, 551, 1, 616, 2264, 2246, 77, 123, 312, 96, 871},
{50, 2248, 2154, 43, 79, 25, 2274, 26, 2275, 486, 38, 73, 1967, 2265, 48, 42, 1314},
{1709, 52, 77, 10, 38, 37, 17, 1724, 39, 572, 55, 30, 407, 252, 181, 911, 61},
}
},
{
"CUX1_HOXA13_composite_CAP-SELEX_ID-0828",
17,
{
{556, 0, 10, 52, 556, 7, 20, 487, 35, 29, 22, 163, 305, 1, 556, 556, 556},
{0, 0, 556, 32, 0, 0, 245, 26, 245, 290, 275, 556, 17, 15, 261, 41, 4},
{6, 0, 0, 505, 0, 19, 6, 15, 44, 221, 39, 108, 251, 16, 35, 16, 20},
{48, 556, 57, 2, 9, 556, 285, 28, 232, 16, 281, 171, 10, 556, 125, 63, 32},
}
},
{
"SOX9_TBX6_composite_CAP-SELEX_ID-2420",
16,
{
{822, 2057, 2593, 16, 2593, 2593, 22, 2593, 170, 14, 2, 25, 405, 230, 2135, 966},
{298, 231, 1, 2593, 2, 19, 63, 12, 1130, 12, 17, 1, 963, 440, 11, 175},
{1182, 536, 41, 33, 17, 127, 15, 842, 2593, 2593, 0, 2593, 77, 1084, 458, 948},
{291, 197, 40, 63, 3, 9, 2593, 102, 152, 2, 2593, 0, 2593, 840, 365, 504},
}
},
{
"BHLHE22_TBX21_composite_CAP-SELEX_ID-1503",
14,
{
{107, 4, 646, 156, 646, 689, 0, 3, 0, 1, 42, 14, 646, 516},
{399, 646, 6, 11, 7, 46, 0, 2, 9, 0, 490, 166, 1, 41},
{140, 3, 71, 57, 2, 12, 646, 646, 3, 646, 12, 646, 12, 37},
{0, 20, 29, 646, 2, 646, 7, 5, 646, 0, 646, 139, 9, 51},
}
},
{
"GCM1_ELK3_composite_CAP-SELEX_ID-0938",
15,
{
{1376, 40, 411, 172, 25, 1, 0, 82, 8, 72, 2119, 2026, 227, 154, 481},
{104, 72, 61, 1953, 5, 49, 0, 2118, 21, 9, 87, 97, 46, 423, 109},
{653, 128, 2056, 339, 2091, 2123, 2127, 56, 2120, 2111, 162, 198, 2040, 399, 1177},
{28, 2060, 15, 294, 15, 0, 0, 57, 27, 66, 109, 227, 22, 1893, 355},
}
},
{
"FOXB1_dimeric_HT-SELEX_ID-3380",
17,
{
{3684, 7292, 9037, 6687, 3791, 88, 12715, 17613, 17674, 0, 17651, 122, 144, 1729, 16278, 543, 11157},
{4965, 1325, 1606, 1755, 999, 10445, 4983, 147, 17, 317, 4, 32, 50, 20, 108, 16415, 1457},
{2515, 398, 4958, 2902, 16576, 25, 11, 29, 19, 0, 148, 94, 113, 13897, 5406, 486, 764},
{6534, 9747, 2096, 9523, 1220, 15035, 32, 67, 81, 17637, 0, 17664, 17625, 7873, 302, 3619, 5960},
}
},
{
"POU2F1_DLX2_composite_CAP-SELEX_ID-1362",
17,
{
{379, 134, 755, 877, 1, 877, 13, 0, 109, 877, 16, 295, 0, 713, 0, 4, 877},
{108, 18, 122, 6, 0, 0, 4, 7, 877, 40, 67, 476, 669, 97, 583, 163, 100},
{346, 877, 0, 30, 0, 0, 73, 335, 26, 264, 86, 66, 40, 67, 203, 0, 0},
{877, 275, 0, 37, 877, 0, 877, 542, 306, 374, 708, 40, 169, 0, 91, 877, 29},
}
},
{
"FLI1_FOXI1_composite_CAP-SELEX_ID-0912",
12,
{
{279, 817, 817, 817, 817, 6, 3, 0, 817, 817, 817, 233},
{2, 1, 0, 0, 20, 817, 817, 0, 2, 0, 76, 564},
{817, 21, 0, 0, 19, 4, 25, 817, 131, 0, 8, 3},
{77, 3, 0, 0, 0, 0, 0, 4, 0, 131, 153, 17},
}
},
{
"CUX1_TBX21_composite_CAP-SELEX_ID-0830",
17,
{
{144, 83, 286, 968, 0, 968, 38, 499, 134, 18, 490, 968, 0, 2, 364, 968, 108},
{126, 190, 968, 35, 968, 14, 968, 469, 285, 292, 26, 5, 9, 968, 4, 0, 0},
{378, 21, 293, 52, 13, 99, 20, 151, 35, 119, 298, 0, 178, 0, 604, 0, 3},
{321, 968, 65, 44, 20, 11, 8, 324, 514, 539, 154, 0, 968, 7, 5, 16, 968},
}
},
{
"ELK1_SREBF2_composite_CAP-SELEX_ID-0855",
16,
{
{533, 175, 13, 3, 0, 973, 973, 122, 12, 74, 436, 30, 51, 88, 51, 973},
{53, 779, 973, 17, 12, 10, 11, 2, 30, 481, 10, 973, 68, 127, 48, 37},
{439, 193, 15, 973, 973, 1, 8, 848, 15, 492, 537, 114, 973, 31, 973, 86},
{290, 50, 59, 0, 34, 31, 204, 0, 973, 82, 10, 113, 5, 973, 45, 186},
}
},
{
"HOXC11_TBX21_composite_CAP-SELEX_ID-2005",
16,
{
{602, 124, 102, 1568, 2629, 24, 33, 2629, 53, 1, 3, 9, 396, 91, 2629, 1466},
{180, 19, 4, 30, 8, 1839, 3, 1, 815, 99, 156, 0, 1798, 518, 34, 356},
{946, 149, 48, 53, 11, 53, 2439, 284, 2629, 2629, 2, 2629, 270, 2629, 411, 337},
{902, 2629, 2629, 2629, 23, 790, 190, 10, 812, 3, 2629, 2, 2629, 945, 50, 470},
}
},
{
"HES5_dimeric_HT-SELEX_ID-0319",
12,
{
{216, 47, 764, 0, 1559, 1, 1, 0, 0, 0, 0, 651},
{779, 6, 63, 1559, 0, 1559, 0, 7, 0, 1559, 1559, 153},
{30, 1559, 1559, 0, 1, 0, 1559, 0, 1559, 14, 1, 475},
{535, 1, 0, 0, 0, 1, 0, 1559, 0, 267, 14, 279},
}
},
{
"ETV5_RUNX2_composite_CAP-SELEX_ID-1754",
17,
{
{545, 121, 81, 398, 43, 674, 524, 572, 22, 33, 1, 0, 674, 557, 140, 6, 141},
{38, 674, 674, 186, 674, 110, 61, 33, 674, 674, 0, 13, 0, 5, 158, 491, 24},
{15, 93, 117, 674, 227, 93, 65, 29, 35, 3, 674, 674, 1, 3, 674, 31, 49},
{76, 100, 68, 56, 57, 124, 24, 40, 5, 2, 2, 1, 1, 117, 9, 183, 460},
}
},
{
"NFAT5_dimeric_HT-SELEX_ID-0185",
14,
{
{6103, 40, 2, 1, 11522, 11522, 11522, 11522, 1570, 430, 8996, 4, 5251, 3425},
{362, 850, 1, 1, 0, 0, 0, 201, 1014, 852, 2526, 11522, 2289, 1716},
{5419, 11, 11522, 11522, 3, 1, 38, 1458, 2283, 2, 5, 0, 528, 4915},
{88, 11522, 4, 6, 0, 0, 136, 3541, 6655, 11522, 51, 4, 3454, 1465},
}
},
{
"TCF12_FOXD2_composite_CAP-SELEX_ID-2449",
16,
{
{1163, 23, 3723, 77, 9, 12, 1599, 1916, 2153, 235, 3723, 3723, 3723, 2, 3723, 1187},
{1008, 3723, 26, 3723, 3723, 7, 4, 589, 173, 1469, 433, 213, 14, 3723, 170, 1168},
{1196, 11, 50, 1809, 87, 2, 3723, 220, 1570, 5, 2, 6, 82, 6, 211, 372},
{356, 15, 28, 143, 68, 3723, 6, 1807, 49, 2254, 321, 75, 36, 227, 448, 996},
}
},
{
"FOXR2_dimeric_HT-SELEX_ID-3370",
17,
{
{917, 176, 1085, 32, 1502, 995, 1502, 1, 1502, 7, 1502, 1502, 1502, 549, 809, 592, 649},
{100, 632, 136, 320, 2, 30, 1, 1502, 11, 1, 1, 127, 4, 185, 150, 283, 272},
{351, 70, 417, 2, 1, 244, 168, 0, 5, 2, 1, 88, 4, 214, 533, 56, 180},
{134, 870, 18, 1502, 0, 506, 5, 163, 5, 1502, 6, 368, 4, 1502, 10, 570, 400},
}
},
{
"FOXO1_FLI1_composite_CAP-SELEX_ID-1108",
14,
{
{39, 100, 142, 208, 208, 0, 208, 12, 8, 208, 208, 47, 5, 27},
{16, 57, 65, 5, 0, 208, 10, 4, 0, 0, 4, 12, 44, 21},
{169, 15, 0, 0, 0, 0, 1, 208, 208, 0, 0, 208, 16, 93},
{0, 208, 4, 0, 6, 3, 0, 0, 1, 1, 34, 0, 208, 67},
}
},
{
"ETV2_NHLH1_composite_CAP-SELEX_ID-1185",
17,
{
{2234, 1933, 2162, 3, 0, 4247, 4247, 802, 321, 1441, 1731, 1371, 181, 19, 4247, 27, 25},
{241, 4247, 4247, 1, 8, 175, 425, 612, 374, 212, 826, 2033, 151, 4247, 10, 69, 4247},
{449, 2299, 57, 4247, 4247, 13, 15, 2831, 2001, 1851, 887, 473, 3559, 0, 0, 4247, 0},
{1324, 974, 5, 8, 0, 56, 3633, 2, 1552, 744, 803, 370, 357, 49, 0, 22, 0},
}
},
{
"NR2F6_dimeric_Methyl-HT-SELEX_ID-3506",
15,
{
{9894, 15326, 52, 220, 0, 13, 12479, 4967, 15, 768, 20724, 313, 696, 17, 2243},
{1954, 15, 24, 0, 254, 20724, 128, 5292, 8316, 531, 989, 20724, 20724, 5384, 6492},
{6665, 5398, 20724, 20724, 935, 571, 8245, 5411, 137, 20724, 241, 11, 13, 80, 2036},
{2211, 35, 684, 397, 20724, 828, 33, 5053, 12408, 3, 0, 231, 51, 15340, 9953},
}
},
{
"PRDM1_dimeric_HT-SELEX_ID-0025",
15,
{
{807, 879, 2061, 2120, 2148, 45, 43, 61, 2161, 2094, 2202, 15, 9, 560, 740},
{394, 50, 133, 32, 18, 32, 324, 1, 15, 9, 13, 10, 108, 268, 540},
{407, 1552, 75, 111, 29, 2890, 365, 2912, 9, 187, 18, 2953, 99, 1481, 648},
{693, 54, 143, 66, 6, 56, 1789, 1, 4, 2, 8, 11, 1937, 759, 451},
}
},
{
"NR1D1_dimeric_HT-SELEX_ID-3533",
17,
{
{1809, 6595, 3121, 1179, 318, 3233, 16, 51, 0, 0, 6595, 625, 20, 3576, 0, 8, 213},
{864, 658, 13, 1445, 848, 358, 2, 0, 206, 6595, 2, 1241, 117, 92, 0, 0, 429},
{1997, 441, 162, 2727, 1560, 3362, 6595, 6595, 1647, 2, 2, 4428, 213, 3018, 6595, 6595, 700},
{1925, 2072, 3473, 1244, 6595, 43, 723, 12, 6595, 4243, 7, 301, 6595, 11, 1113, 6, 6595},
}
},
{
"FOXG1_unknown_HT-SELEX_ID-0414",
12,
{
{428, 22, 17, 10, 683, 0, 691, 2, 702, 687, 10, 359},
{65, 433, 0, 0, 8, 463, 4, 460, 13, 0, 0, 11},
{351, 4, 1347, 1342, 10, 0, 3, 7, 14, 7, 37, 608},
{42, 107, 14, 0, 0, 11, 0, 5, 3, 11, 872, 103},
}
},
{
"ESRRG_TBX21_composite_CAP-SELEX_ID-1713",
16,
{
{5736, 14039, 1126, 3, 2, 4, 34, 76, 14882, 14892, 3062, 1151, 1025, 2426, 12695, 1985},
{1721, 191, 4032, 863, 255, 6, 944, 2850, 8, 52, 411, 477, 2192, 13906, 356, 4998},
{4820, 2111, 12717, 14785, 9, 14892, 11, 14101, 53, 207, 14760, 14807, 3667, 2236, 4748, 2186},
{2617, 573, 653, 21, 14854, 11, 14184, 477, 4, 103, 920, 1711, 14452, 1535, 887, 5726},
}
},
{
"CLOCK_RUNX2_composite_CAP-SELEX_ID-1528",
15,
{
{337, 779, 18, 44, 118, 62, 779, 330, 115, 779, 0, 21, 1, 2, 54},
{38, 180, 779, 779, 44, 779, 85, 19, 779, 11, 779, 0, 24, 0, 300},
{377, 123, 43, 35, 660, 41, 96, 449, 0, 6, 1, 779, 2, 779, 120},
{26, 157, 18, 23, 37, 53, 46, 4, 4, 0, 18, 0, 779, 13, 304},
}
},
{
"GCM1_ONECUT2_composite_CAP-SELEX_ID-0949",
16,
{
{1403, 137, 485, 317, 85, 4, 0, 810, 1658, 2038, 31, 7, 530, 2038, 23, 1262},
{358, 253, 53, 2038, 58, 0, 0, 361, 22, 16, 66, 2038, 110, 24, 24, 428},
{635, 205, 2038, 296, 2038, 2038, 2038, 218, 265, 122, 35, 0, 2038, 83, 52, 777},
{119, 2038, 26, 726, 49, 6, 35, 649, 93, 81, 2038, 53, 83, 107, 2038, 479},
}
},
{
"PAX7_dimeric_HT-SELEX_ID-3584",
12,
{
{7946, 1710, 26813, 26813, 0, 0, 0, 26813, 0, 0, 26813, 6102},
{6179, 0, 0, 0, 0, 18284, 0, 0, 0, 0, 414, 6446},
{6617, 487, 0, 0, 0, 0, 26813, 0, 0, 0, 0, 5984},
{6071, 26813, 0, 0, 26813, 8529, 0, 0, 26813, 26813, 1931, 8281},
}
},
{
"FERD3L_unknown_HT-SELEX_ID-3155",
14,
{
{358, 33, 6695, 4083, 0, 11947, 0, 11947, 0, 0, 102, 0, 11947, 0},
{0, 8420, 357, 6826, 11947, 3, 2615, 4568, 0, 0, 1497, 3821, 0, 11947},
{11947, 0, 4924, 956, 0, 23, 3753, 2467, 0, 11947, 3785, 1372, 3944, 0},
{0, 3527, 0, 82, 0, 0, 11947, 0, 11947, 0, 6563, 6767, 59, 0},
}
},
{
"BHLHB2_FLI1_composite_CAP-SELEX_ID-1495",
16,
{
{3421, 6872, 2739, 2101, 6, 20, 10045, 9889, 3022, 111, 736, 9958, 746, 981, 863, 335},
{2203, 910, 9723, 9858, 5, 3, 20, 203, 241, 483, 9812, 732, 9930, 533, 1297, 186},
{2382, 3008, 2431, 79, 10049, 10047, 17, 18, 7015, 482, 956, 1431, 698, 9890, 781, 8946},
{2042, 1477, 480, 9, 8, 65, 41, 2543, 25, 9995, 668, 719, 1033, 488, 20036, 580},
}
},
{
"E2F3_FOXO6_composite_CAP-SELEX_ID-0837",
17,
{
{365, 971, 1288, 200, 135, 1493, 8, 1537, 25, 86, 75, 5, 114, 303, 100, 229, 871},
{356, 428, 432, 260, 65, 98, 1523, 23, 1534, 988, 68, 1534, 50, 1481, 1495, 1261, 321},
{636, 245, 137, 109, 1477, 28, 0, 7, 0, 187, 1536, 22, 1506, 31, 20, 57, 66},
{184, 160, 142, 1364, 30, 36, 197, 0, 7, 281, 53, 0, 79, 93, 42, 115, 284},
}
},
{
"MEOX2_dimeric_HT-SELEX_ID-0589",
14,
{
{1420, 459, 4640, 8150, 42, 292, 8150, 13, 2052, 8150, 82, 309, 8150, 3606},
{2884, 1339, 3510, 33, 27, 8150, 41, 100, 8150, 12, 31, 1597, 126, 918},
{2659, 116, 129, 76, 65, 110, 52, 19, 15, 160, 32, 34, 243, 1677},
{1186, 8150, 326, 33, 8150, 1417, 7, 8150, 119, 51, 8150, 8150, 386, 1949},
}
},
{
"CREB3_dimeric_HT-SELEX_ID-0366",
14,
{
{18, 28, 57, 0, 0, 114, 0, 0, 0, 0, 114, 1, 11, 57},
{40, 25, 5, 0, 1, 0, 114, 0, 1, 114, 1, 53, 114, 29},
{20, 38, 57, 0, 114, 0, 0, 114, 0, 1, 1, 6, 5, 20},
{36, 22, 1, 114, 3, 1, 1, 1, 114, 0, 1, 61, 8, 8},
}
},
{
"HOXD12_ELK3_composite_CAP-SELEX_ID-0990",
16,
{
{12, 13, 14, 0, 0, 91, 91, 24, 3, 77, 34, 0, 91, 91, 91, 56},
{8, 36, 91, 0, 0, 0, 6, 12, 10, 91, 0, 0, 12, 0, 15, 7},
{79, 54, 0, 91, 91, 0, 0, 91, 0, 33, 91, 0, 1, 0, 15, 6},
{47, 19, 0, 0, 0, 0, 14, 0, 91, 75, 3, 91, 41, 2, 78, 21},
}
},
{
"ELF2_IRF8_composite_CAP-SELEX_ID-1655",
16,
{
{649, 385, 262, 25, 554, 1219, 1219, 359, 8, 21, 1219, 1219, 1219, 58, 129, 375},
{373, 1219, 1219, 18, 8, 8, 3, 444, 697, 0, 19, 16, 19, 1219, 395, 106},
{80, 502, 60, 1219, 1219, 8, 0, 1219, 1, 1219, 37, 14, 8, 422, 38, 654},
{117, 74, 25, 4, 2, 37, 50, 98, 523, 4, 2, 92, 20, 19, 824, 85},
}
},
{
"FERD3L_unknown_HT-SELEX_ID-3154",
14,
{
{2158, 450, 14384, 15390, 36, 29605, 0, 3649, 81, 0, 1268, 103, 29605, 0},
{68, 20049, 2443, 9363, 29605, 126, 841, 29605, 129, 0, 3878, 8664, 809, 29605},
{29605, 348, 12703, 3142, 0, 118, 29605, 471, 210, 29605, 3395, 5920, 9815, 0},
{225, 9557, 74, 1710, 0, 144, 4691, 0, 29605, 0, 21065, 14919, 958, 48},
}
},
{
"IRF5_dimeric_HT-SELEX_ID-3449",
14,
{
{1606, 339, 336, 7719, 7719, 7719, 93, 139, 326, 7719, 7719, 7719, 162, 929},
{3021, 6588, 90, 373, 176, 4, 7719, 7719, 4, 200, 50, 9, 7719, 3401},
{1475, 119, 7719, 179, 354, 8, 573, 26, 7719, 108, 496, 12, 1055, 612},
{1616, 1131, 90, 166, 1742, 9, 129, 509, 26, 47, 2023, 47, 120, 4318},
}
},
{
"IRF7_dimeric_HT-SELEX_ID-0152",
17,
{
{5101, 8486, 8486, 2837, 1149, 428, 8486, 8486, 8486, 5166, 17, 90, 678, 2643, 1306, 1269, 1224},
{1260, 119, 983, 2007, 8486, 3, 1, 4, 2, 839, 162, 8486, 710, 1785, 507, 816, 3423},
{3384, 721, 444, 1444, 808, 8486, 23, 3, 3, 14, 55, 9, 8486, 1850, 758, 161, 1139},
{852, 1129, 1416, 2198, 411, 12, 1, 77, 44, 3320, 8486, 263, 612, 2208, 8486, 8486, 5063},
}
},
{
"NRF1_dimeric_HT-SELEX_ID-0194",
12,
{
{41, 987, 35, 59, 1, 2831, 21, 0, 5, 3, 8, 1301},
{1024, 6, 2831, 5, 2831, 43, 121, 4, 2831, 40, 2831, 497},
{26, 2831, 9, 2831, 0, 64, 46, 2831, 4, 2831, 12, 446},
{1807, 0, 2, 4, 1, 20, 2831, 2, 48, 64, 657, 587},
}
},
{
"MEIS1_SOX2_composite_CAP-SELEX_ID-1353",
17,
{
{17, 5, 163, 0, 163, 14, 38, 15, 0, 163, 163, 0, 163, 163, 0, 35, 2},
{9, 0, 6, 163, 0, 9, 24, 18, 26, 14, 0, 163, 0, 44, 8, 40, 26},
{8, 163, 0, 5, 2, 59, 108, 28, 46, 0, 19, 24, 19, 5, 2, 163, 40},
{163, 0, 7, 0, 32, 103, 0, 102, 96, 11, 8, 26, 55, 0, 163, 29, 95},
}
},
{
"RXRG_dimeric_HT-SELEX_ID-3526",
14,
{
{803, 1264, 0, 7, 12, 0, 2117, 0, 64, 2117, 144, 144, 23, 135},
{164, 7, 107, 31, 5, 2117, 15, 838, 55, 214, 2117, 2117, 882, 996},
{1071, 853, 2117, 2117, 33, 1, 0, 0, 2117, 78, 63, 176, 57, 226},
{79, 0, 0, 99, 2117, 16, 0, 1279, 26, 119, 64, 37, 1235, 761},
}
},
{
"SOX10_ssDNA-binding_HT-SELEX_ID-3421",
17,
{
{2665, 2665, 0, 2665, 2665, 491, 763, 665, 791, 526, 273, 154, 2665, 2, 1, 46, 110},
{863, 0, 2665, 2, 58, 86, 235, 592, 715, 611, 1140, 1486, 125, 112, 3, 38, 2},
{1055, 2, 13, 0, 100, 109, 1516, 1131, 606, 730, 585, 232, 78, 39, 0, 2665, 0},
{906, 99, 44, 0, 4, 2665, 151, 276, 553, 799, 667, 794, 495, 2665, 2665, 0, 2665},
}
},
{
"MEIS1_EVX1_composite_CAP-SELEX_ID-1006",
16,
{
{159, 0, 1015, 7, 1015, 58, 81, 12, 858, 912, 222, 347, 1015, 118, 40, 1015},
{30, 47, 26, 1015, 23, 40, 657, 27, 62, 56, 89, 1015, 50, 14, 5, 69},
{0, 1015, 7, 34, 120, 229, 233, 19, 75, 17, 67, 191, 218, 53, 99, 46},
{1015, 25, 198, 39, 78, 687, 43, 957, 19, 30, 1015, 199, 50, 1015, 1015, 58},
}
},
{
"BHLHE22_GMEB2_composite_CAP-SELEX_ID-1502",
16,
{
{88, 359, 2, 3, 7, 233, 140, 4, 359, 0, 359, 5, 1, 7, 30, 65},
{27, 17, 359, 0, 69, 6, 139, 359, 0, 5, 4, 77, 1, 83, 114, 58},
{82, 240, 0, 359, 6, 126, 75, 0, 81, 6, 2, 0, 359, 154, 28, 111},
{163, 9, 2, 0, 359, 6, 5, 5, 14, 359, 0, 359, 3, 115, 245, 125},
}
},
{
"GCM1_ELK1_composite_CAP-SELEX_ID-0935",
17,
{
{1078, 122, 484, 298, 140, 47, 2, 23, 30, 5, 1636, 1590, 605, 200, 59, 86, 1647},
{324, 92, 179, 553, 9, 6, 68, 1867, 74, 5, 33, 30, 595, 1750, 64, 95, 177},
{167, 87, 430, 130, 561, 597, 599, 7, 592, 591, 9, 10, 298, 36, 574, 560, 34},
{12, 1351, 22, 507, 85, 9, 17, 65, 0, 29, 14, 126, 21, 275, 8, 77, 107},
}
},
{
"BHLHB2_TBX21_composite_CAP-SELEX_ID-1496",
15,
{
{86, 50, 38, 34, 387, 48, 281, 315, 1161, 0, 2, 2, 1, 555, 54},
{35, 25, 93, 12, 173, 248, 9, 1161, 27, 1161, 4, 10, 1, 606, 317},
{919, 1161, 85, 1161, 248, 1161, 880, 3, 22, 9, 1161, 8, 1161, 38, 414},
{121, 97, 1161, 69, 1161, 382, 158, 1, 24, 2, 0, 1161, 4, 79, 376},
}
},
{
"ATF4_TEF_composite_CAP-SELEX_ID-0826",
13,
{
{936, 317, 1907, 9, 22, 2936, 0, 0, 0, 2936, 2936, 52, 1463},
{85, 279, 1029, 0, 0, 0, 1244, 22, 2936, 0, 0, 513, 1081},
{2001, 1568, 263, 23, 2936, 27, 2, 2936, 0, 0, 8, 52, 236},
{450, 772, 0, 2936, 13, 0, 2936, 2, 81, 4, 0, 2936, 157},
}
},
{
"MEIS1_ONECUT2_composite_CAP-SELEX_ID-1008",
16,
{
{2759, 703, 23606, 499, 22555, 1945, 10256, 13247, 21536, 23932, 217, 203, 9378, 23535, 2178, 11199},
{4570, 0, 22, 25028, 24, 4378, 4560, 754, 2891, 1092, 567, 24820, 263, 188, 87, 3129},
{1132, 24692, 2191, 66, 4631, 22336, 5445, 129, 1777, 3902, 161, 19, 15517, 281, 97, 12082},
{21020, 111, 332, 428, 314, 7063, 4896, 11809, 1968, 869, 25033, 366, 729, 2151, 24425, 5384},
}
},
{
"SOHLH2_FLI1_composite_CAP-SELEX_ID-2414",
15,
{
{326, 108, 113, 3, 1, 593, 415, 89, 8, 593, 13, 23, 53, 24, 117},
{28, 593, 593, 0, 3, 3, 19, 12, 593, 32, 593, 22, 60, 20, 347},
{182, 190, 10, 593, 593, 9, 3, 504, 19, 89, 21, 593, 37, 593, 89},
{57, 30, 0, 0, 1, 36, 178, 6, 50, 25, 16, 17, 593, 37, 40},
}
},
{
"BACH2_dimeric_HT-SELEX_ID-3208",
17,
{
{26746, 38327, 59307, 12404, 9369, 62993, 1, 6, 67846, 50, 3, 115, 68264, 47, 4522, 19650, 18457},
{12203, 8823, 5534, 21218, 61580, 260, 7, 0, 1088, 37438, 20, 68215, 2, 11634, 35220, 17682, 13438},
{13720, 9605, 8490, 21257, 6727, 15304, 1, 68240, 13, 30785, 856, 0, 11, 2028, 30498, 19155, 7650},
{15601, 24469, 15405, 13391, 8116, 0, 68266, 54, 6, 18, 67975, 3, 0, 63746, 5274, 11783, 54749},
}
},
{
"ATF6B_dimeric_HT-SELEX_ID-3190",
12,
{
{1982, 365, 4407, 217, 21938, 16, 31, 4, 287, 21938, 417, 4153},
{8224, 94, 21938, 21938, 135, 21938, 73, 56, 21938, 137, 13028, 11544},
{1656, 21938, 36, 6, 3, 21, 21938, 136, 113, 248, 2722, 3308},
{21938, 524, 54, 245, 0, 26, 25, 21938, 29, 30, 8910, 2932},
}
},
{
"MYOG_FLI1_composite_CAP-SELEX_ID-2204",
17,
{
{745, 318, 361, 24, 20, 1130, 1130, 1130, 2, 1130, 269, 156, 54, 4, 54, 75, 213},
{59, 1130, 1130, 7, 2, 12, 28, 15, 1130, 6, 236, 541, 37, 2, 474, 534, 318},
{164, 312, 71, 1130, 1130, 9, 21, 256, 0, 66, 416, 118, 18, 1130, 120, 317, 261},
{162, 116, 9, 17, 18, 39, 83, 9, 20, 28, 210, 315, 1130, 4, 1130, 1130, 337},
}
},
{
"ARNTL_dimeric_HT-SELEX_ID-0307",
10,
{
{73, 23, 3, 963, 0, 0, 0, 0, 958, 10},
{16, 0, 704, 0, 697, 0, 0, 0, 20, 663},
{1488, 95, 1, 18, 8, 1677, 3, 1691, 13, 20},
{19, 1292, 4, 0, 1, 4, 1292, 6, 7, 64},
}
},
{
"FOXI1_ELF1_composite_CAP-SELEX_ID-1831",
15,
{
{706, 103, 527, 185, 133, 129, 1735, 91, 24, 18, 3266, 3240, 1342, 281, 931},
{380, 157, 40, 93, 8, 64, 1469, 3218, 0, 12, 6, 19, 120, 881, 366},
{859, 89, 3037, 57, 163, 1898, 226, 54, 3277, 3278, 0, 13, 2657, 282, 1476},
{1337, 3207, 13, 3186, 3214, 1344, 45, 4, 25, 18, 55, 159, 3, 2605, 508},
}
},
{
"ELK3_unknown_HT-SELEX_ID-3314",
12,
{
{81, 42, 107, 0, 0, 902, 902, 902, 0, 88, 59, 512},
{670, 75, 902, 0, 1, 0, 0, 6, 4, 45, 902, 121},
{93, 53, 0, 902, 4, 0, 0, 44, 2, 902, 18, 139},
{57, 902, 0, 1, 902, 10, 4, 8, 902, 13, 44, 130},
}
},
{
"FOXJ2_dimeric_HT-SELEX_ID-3393",
14,
{
{22238, 19285, 820, 24229, 385, 138, 578, 1562, 67265, 69395, 71228, 539, 69097, 22596},
{10779, 13605, 469, 0, 0, 131, 0, 1016, 10608, 4710, 500, 37367, 1653, 14853},
{12406, 16539, 855, 60431, 75, 286, 71240, 523, 62, 0, 522, 3047, 1643, 16974},
{26325, 35153, 70441, 961, 71518, 71541, 356, 70485, 104, 301, 0, 33360, 2075, 17326},
}
},
{
"ETV5_FIGLA_composite_CAP-SELEX_ID-0901",
15,
{
{797, 405, 774, 12, 0, 1839, 1839, 700, 7, 1839, 15, 64, 18, 15, 236},
{214, 577, 1839, 4, 3, 41, 47, 177, 1839, 10, 377, 477, 12, 12, 296},
{1043, 1262, 401, 1839, 1839, 25, 56, 1139, 20, 26, 1839, 1839, 40, 1839, 930},
{228, 161, 72, 5, 98, 24, 598, 35, 24, 3, 10, 5, 1839, 34, 378},
}
},
{
"E2F3_FOXO6_composite_CAP-SELEX_ID-0836",
17,
{
{152, 474, 480, 73, 0, 611, 7, 606, 1, 16, 37, 29, 122, 21, 79, 315, 77},
{126, 92, 176, 69, 54, 0, 613, 29, 598, 67, 613, 62, 585, 609, 516, 169, 377},
{232, 110, 40, 42, 606, 6, 15, 17, 41, 607, 55, 602, 8, 1, 19, 58, 76},
{100, 51, 135, 587, 59, 15, 125, 6, 0, 1, 9, 36, 0, 23, 6, 68, 81},
}
},
{
"DUXA_RUNX2_composite_CAP-SELEX_ID-1621",
17,
{
{331, 947, 212, 162, 404, 100, 425, 788, 946, 60, 1, 16, 947, 947, 1, 0, 947},
{173, 279, 947, 947, 133, 947, 143, 0, 0, 546, 382, 194, 20, 0, 8, 947, 14},
{364, 197, 131, 110, 543, 89, 88, 158, 1, 79, 46, 56, 14, 1, 1, 1, 18},
{79, 156, 124, 136, 101, 170, 522, 1, 0, 262, 518, 947, 0, 0, 947, 47, 66},
}
},
{
"IRF3_trimeric_Methyl-HT-SELEX_ID-3452",
17,
{
{1723, 205, 604, 3916, 3691, 3864, 456, 261, 330, 3915, 4028, 3941, 196, 311, 565, 3933, 3915},
{1097, 676, 34, 12, 9, 15, 822, 925, 0, 8, 0, 2, 2257, 1336, 1, 321, 69},
{435, 3290, 3984, 664, 552, 58, 1834, 2937, 3886, 420, 13, 0, 1703, 2099, 3816, 155, 27},
{780, 401, 184, 107, 395, 543, 924, 891, 5, 100, 184, 291, 204, 1360, 5, 20, 494},
}
},
{
"NR3C1_dimeric_HT-SELEX_ID-3572",
15,
{
{806, 19, 851, 1789, 5, 1789, 280, 661, 1083, 1, 0, 22, 981, 16, 134},
{131, 11, 65, 0, 1789, 0, 368, 226, 49, 114, 12, 1, 348, 1789, 750},
{703, 1789, 363, 24, 0, 7, 80, 193, 404, 8, 1789, 14, 55, 7, 129},
{148, 3, 937, 11, 5, 12, 1061, 710, 253, 1675, 1, 1789, 808, 11, 776},
}
},
{
"NR2F1_TBX4_composite_CAP-SELEX_ID-2223",
15,
{
{173, 288, 4, 0, 0, 0, 288, 324, 288, 19, 288, 20, 2, 2, 28},
{9, 2, 4, 0, 21, 288, 6, 288, 57, 288, 45, 288, 288, 49, 149},
{82, 72, 288, 288, 3, 4, 32, 165, 292, 55, 29, 0, 1, 4, 23},
{24, 1, 2, 8, 288, 11, 2, 30, 338, 2, 1, 2, 4, 239, 88},
}
},
{
"TEAD4_ELK1_composite_CAP-SELEX_ID-1044",
14,
{
{397, 162, 1119, 1119, 28, 0, 0, 0, 0, 1119, 1119, 220, 93, 223},
{6, 35, 146, 0, 9, 569, 1119, 6, 0, 7, 10, 68, 494, 193},
{722, 1119, 0, 5, 0, 550, 7, 1119, 1119, 11, 14, 1119, 27, 476},
{58, 30, 236, 40, 1119, 205, 12, 1, 0, 12, 196, 9, 625, 227},
}
},
{
"ATF6_dimeric_HT-SELEX_ID-3188",
12,
{
{1951, 8009, 6, 11, 14970, 0, 11, 10, 128, 14970, 146, 2651},
{2250, 1234, 15, 63, 0, 14970, 0, 26, 14970, 0, 7062, 8092},
{8066, 6961, 0, 14970, 25, 0, 14970, 0, 44, 11, 1204, 2259},
{2703, 153, 14970, 153, 0, 6, 0, 14970, 11, 0, 7908, 1968},
}
},
{
"ZBTB20_FLI1_composite_CAP-SELEX_ID-2552",
17,
{
{457, 54, 47, 21, 11, 848, 662, 289, 61, 38, 846, 20, 871, 33, 259, 120, 94},
{20, 603, 861, 5, 7, 15, 15, 265, 851, 91, 34, 32, 30, 574, 31, 158, 192},
{320, 257, 14, 872, 872, 4, 6, 740, 42, 97, 73, 34, 38, 265, 609, 41, 144},
{75, 10, 10, 3, 15, 29, 374, 29, 91, 834, 38, 869, 16, 200, 82, 694, 651},
}
},
{
"HSF5_dimeric_HT-SELEX_ID-3427",
16,
{
{970, 1478, 114, 195, 62, 37, 80, 7, 2101, 80, 2249, 2220, 0, 120, 102, 388},
{482, 93, 2073, 35, 67, 61, 2245, 159, 169, 69, 80, 67, 1259, 178, 651, 372},
{321, 697, 93, 2155, 54, 60, 87, 185, 204, 2239, 53, 125, 4, 2071, 188, 439},
{489, 111, 180, 0, 2237, 2244, 68, 2137, 9, 95, 47, 46, 999, 112, 1495, 1063},
}
},
{
"SRF_dimeric_HT-SELEX_ID-0159",
12,
{
{600, 2, 0, 717, 49, 717, 30, 717, 227, 4, 0, 169},
{117, 717, 717, 5, 0, 3, 3, 1, 6, 1, 2, 292},
{86, 0, 0, 22, 0, 2, 1, 0, 3, 717, 717, 53},
{121, 0, 5, 114, 717, 11, 717, 87, 490, 0, 1, 203},
}
},
{
"FOS_dimeric_HT-SELEX_ID-1390",
14,
{
{226, 262, 1519, 3, 39, 1672, 10, 50, 24, 110, 1671, 19, 253, 847},
{460, 364, 77, 10, 38, 14, 1663, 2, 0, 1634, 0, 345, 1515, 73},
{466, 1283, 517, 16, 1647, 35, 2, 1666, 29, 22, 18, 49, 152, 805},
{525, 394, 33, 1675, 60, 4, 80, 14, 1669, 30, 0, 1549, 145, 51},
}
},
{
"E2F1_HES7_composite_CAP-SELEX_ID-1151",
17,
{
{298, 271, 24, 1098, 0, 33, 8, 4, 64, 172, 460, 484, 160, 118, 40, 0, 46},
{328, 156, 1399, 18, 1399, 4, 307, 94, 972, 993, 143, 94, 339, 442, 90, 1399, 1},
{1101, 1128, 7, 301, 38, 1399, 0, 1399, 342, 144, 638, 240, 158, 957, 1399, 18, 1399},
{220, 146, 25, 41, 35, 4, 1092, 12, 427, 89, 158, 581, 742, 16, 51, 12, 0},
}
},
{
"HOXD12_ELK3_composite_CAP-SELEX_ID-0989",
16,
{
{85, 47, 32, 0, 0, 113, 113, 4, 11, 113, 113, 0, 113, 113, 113, 29},
{5, 50, 113, 0, 0, 0, 3, 21, 23, 34, 10, 0, 11, 0, 13, 11},
{28, 63, 1, 113, 113, 0, 2, 113, 3, 84, 77, 0, 21, 4, 22, 63},
{9, 12, 0, 0, 0, 0, 6, 0, 113, 13, 4, 113, 64, 18, 12, 10},
}
},
{
"POU2F1_DLX2_composite_CAP-SELEX_ID-1363",
17,
{
{76, 226, 1172, 1774, 15, 1774, 3, 10, 0, 1774, 511, 854, 568, 344, 45, 1774, 1774},
{653, 7, 602, 135, 3, 7, 0, 8, 1774, 740, 618, 125, 593, 263, 352, 3, 0},
{770, 1774, 48, 70, 0, 0, 39, 1084, 59, 373, 196, 136, 239, 455, 51, 28, 95},
{1774, 95, 20, 181, 1774, 8, 1774, 690, 39, 143, 450, 659, 374, 712, 1774, 37, 65},
}
},
{
"ATF7_dimeric_HT-SELEX_ID-0354",
14,
{
{3922, 5130, 19329, 11, 26, 19329, 20, 79, 25, 2698, 19329, 82, 5628, 5680},
{6606, 2440, 368, 4, 7, 8, 19329, 9, 16, 19329, 2, 7305, 8116, 4920},
{4161, 7299, 3772, 43, 19329, 58, 33, 19329, 77, 51, 49, 440, 2129, 5892},
{4641, 4461, 41, 19329, 1759, 12, 68, 4, 19329, 22, 11, 19329, 3456, 2839},
}
},
{
"ETV2_SREBF2_composite_CAP-SELEX_ID-1084",
16,
{
{202, 79, 53, 250, 5, 24, 13, 3, 363, 0, 7, 3, 363, 332, 198, 30},
{158, 37, 310, 6, 363, 6, 46, 0, 15, 363, 1, 1, 0, 45, 71, 116},
{161, 19, 334, 113, 141, 363, 9, 363, 32, 0, 363, 363, 19, 18, 363, 45},
{9, 363, 7, 22, 13, 1, 363, 0, 16, 25, 2, 33, 17, 31, 35, 172},
}
},
{
"TEAD4_MAX_spacing_CAP-SELEX_ID-1060",
14,
{
{297, 147, 1389, 1389, 6, 73, 166, 366, 0, 1389, 20, 74, 3, 20},
{35, 371, 221, 31, 158, 22, 699, 252, 1377, 19, 1389, 41, 44, 29},
{1093, 1389, 88, 11, 12, 1389, 142, 765, 8, 0, 7, 1389, 6, 1389},
{83, 44, 971, 73, 1389, 321, 690, 7, 8, 7, 40, 16, 1389, 13},
}
},
{
"HOXB2_ELK1_composite_CAP-SELEX_ID-0968",
15,
{
{27, 467, 467, 19, 38, 306, 14, 19, 1, 3, 467, 467, 66, 0, 134},
{27, 29, 37, 76, 110, 15, 467, 467, 0, 0, 3, 12, 72, 80, 48},
{13, 157, 21, 41, 175, 161, 52, 1, 467, 467, 5, 8, 467, 36, 189},
{467, 20, 30, 467, 291, 0, 10, 5, 2, 0, 2, 38, 16, 353, 95},
}
},
{
"NR2F1_TBX21_composite_CAP-SELEX_ID-2222",
15,
{
{164, 276, 3, 3, 1, 1, 276, 171, 276, 13, 276, 8, 10, 2, 62},
{15, 0, 1, 0, 5, 276, 1, 276, 47, 276, 60, 276, 276, 70, 71},
{86, 66, 276, 276, 3, 7, 13, 121, 223, 73, 14, 2, 0, 3, 16},
{11, 2, 8, 9, 276, 6, 13, 32, 346, 2, 3, 11, 5, 206, 126},
}
},
{
"BHLHB8_FLI1_composite_CAP-SELEX_ID-1498",
16,
{
{229, 520, 155, 242, 6, 3, 728, 728, 728, 10, 728, 21, 266, 40, 10, 44},
{187, 59, 572, 728, 6, 2, 4, 19, 86, 728, 17, 61, 728, 67, 19, 180},
{155, 208, 176, 19, 728, 728, 4, 1, 195, 2, 17, 728, 40, 34, 728, 231},
{157, 130, 44, 8, 4, 2, 8, 137, 0, 14, 17, 201, 18, 728, 61, 273},
}
},
{
"FOXA2_POU3F1_composite_CAP-SELEX_ID-1803",
17,
{
{387, 484, 1099, 1915, 42, 54, 1036, 626, 29, 1930, 13, 1912, 1076, 747, 38, 1707, 1821},
{638, 326, 599, 18, 13, 94, 14, 231, 1933, 14, 4, 27, 81, 84, 628, 460, 271},
{496, 203, 383, 17, 41, 10, 0, 1631, 4, 22, 1, 87, 90, 1150, 64, 135, 46},
{415, 1630, 187, 56, 1936, 1870, 900, 95, 29, 78, 1936, 57, 688, 257, 1301, 575, 153},
}
},
{
"ATF3_GABPA_composite_CAP-SELEX_ID-1436",
16,
{
{169, 202, 25, 37, 1155, 1155, 324, 0, 19, 1155, 15, 240, 79, 477, 1155, 97},
{697, 1155, 35, 45, 61, 82, 22, 5, 17, 12, 1155, 51, 141, 677, 30, 294},
{260, 81, 1155, 1155, 45, 54, 831, 1, 1155, 56, 50, 1155, 49, 81, 125, 354},
{29, 64, 31, 29, 86, 264, 6, 1155, 156, 15, 349, 12, 1155, 37, 59, 410},
}
},
{
"RFX3_HES7_spacing_CAP-SELEX_ID-1367",
17,
{
{35, 680, 325, 239, 1630, 1630, 31, 189, 279, 484, 54, 1245, 20, 188, 34, 51, 152},
{122, 88, 124, 1630, 32, 40, 1630, 561, 440, 275, 1630, 0, 1630, 65, 556, 49, 963},
{26, 950, 1630, 38, 134, 49, 21, 765, 644, 817, 47, 385, 9, 1630, 34, 1630, 213},
{1447, 17, 34, 260, 26, 61, 50, 115, 267, 53, 17, 64, 106, 19, 1074, 57, 301},
}
},
{
"CREM_HOXA2_composite_CAP-SELEX_ID-1562",
9,
{
{3455, 0, 0, 0, 1000, 3456, 0, 0, 3452},
{0, 3475, 0, 0, 2476, 0, 0, 0, 0},
{0, 0, 3416, 0, 0, 0, 0, 0, 0},
{0, 0, 0, 3416, 0, 0, 3422, 3416, 0},
}
},
{
"TEAD4_CEBPB_spacing_CAP-SELEX_ID-1253",
17,
{
{659, 2, 0, 232, 19, 34, 7, 1111, 1111, 6, 436, 258, 240, 216, 348, 183, 46},
{67, 1, 0, 3, 1111, 3, 730, 22, 0, 410, 292, 361, 396, 175, 302, 27, 103},
{378, 0, 68, 879, 26, 1111, 2, 16, 3, 69, 291, 288, 220, 338, 136, 1111, 1111},
{7, 1111, 1111, 21, 24, 3, 381, 0, 0, 627, 93, 204, 255, 383, 326, 15, 24},
}
},
{
"CREB3L1_dimeric_Methyl-HT-SELEX_ID-3197",
13,
{
{58, 2, 16, 1, 1929, 0, 774, 104, 383, 89, 1929, 12, 1202},
{1141, 1, 1929, 1929, 0, 1929, 17, 1205, 166, 279, 42, 1929, 124},
{17, 1929, 6, 0, 3, 0, 1155, 0, 1929, 351, 955, 12, 727},
{1929, 5, 0, 10, 0, 2, 0, 724, 10, 1929, 323, 59, 104},
}
},
{
"FOXE1_dimeric_HT-SELEX_ID-3377",
15,
{
{54, 288, 37, 191, 664, 664, 664, 0, 664, 664, 664, 0, 664, 521, 148},
{289, 381, 298, 0, 15, 57, 0, 324, 10, 8, 0, 664, 0, 84, 180},
{165, 283, 38, 0, 30, 58, 228, 0, 0, 0, 0, 0, 3, 123, 100},
{155, 0, 366, 664, 0, 194, 0, 340, 0, 0, 0, 0, 0, 142, 235},
}
},
{
"ELF2_ONECUT1_composite_CAP-SELEX_ID-1656",
16,
{
{1363, 15, 26, 842, 1363, 38, 832, 617, 188, 334, 14, 40, 1363, 1363, 624, 257},
{8, 5, 1363, 15, 15, 20, 83, 213, 753, 1363, 28, 15, 69, 86, 237, 496},
{61, 18, 4, 1363, 3, 6, 102, 222, 366, 51, 1363, 1363, 15, 11, 739, 174},
{24, 1363, 152, 9, 80, 1363, 347, 310, 56, 42, 37, 20, 271, 325, 52, 867},
}
},
{
"HOXC11_FLI1_composite_CAP-SELEX_ID-1987",
16,
{
{723, 457, 575, 9, 33, 1480, 1480, 658, 12, 281, 590, 9, 1480, 1480, 1480, 454},
{136, 1022, 1480, 12, 15, 6, 19, 40, 65, 1480, 12, 15, 67, 19, 256, 318},
{343, 423, 59, 1480, 1480, 3, 15, 1480, 0, 25, 1480, 22, 40, 28, 46, 281},
{278, 101, 12, 15, 39, 28, 188, 2, 1480, 651, 21, 1480, 1140, 192, 272, 426},
}
},
{
"PITX1_HES7_composite_CAP-SELEX_ID-1357",
15,
{
{87, 6, 152, 4, 9, 3, 0, 22, 35, 17, 10, 152, 14, 12, 152},
{19, 152, 2, 152, 4, 19, 11, 18, 43, 10, 0, 0, 3, 3, 0},
{49, 0, 37, 0, 152, 36, 152, 68, 62, 152, 152, 0, 0, 7, 0},
{0, 0, 70, 6, 0, 152, 9, 45, 13, 37, 5, 15, 152, 152, 4},
}
},
{
"ARNTL_PITX1_spacing_CAP-SELEX_ID-1139",
16,
{
{0, 2168, 4, 1, 0, 0, 642, 304, 571, 333, 561, 2168, 139, 159, 2168, 459},
{2168, 37, 2168, 0, 3, 0, 1252, 215, 862, 272, 123, 1044, 27, 593, 250, 446},
{1, 43, 1, 2168, 26, 2168, 78, 804, 374, 1835, 2168, 324, 175, 112, 336, 166},
{0, 6, 0, 8, 2168, 86, 195, 845, 362, 85, 664, 37, 2168, 2168, 491, 1097},
}
},
{
"PAX2_TBX21_composite_CAP-SELEX_ID-2295",
17,
{
{367, 177, 462, 113, 2004, 45, 807, 4, 866, 413, 9, 1927, 1990, 0, 2027, 32, 27},
{957, 109, 385, 1972, 113, 1950, 32, 1886, 63, 585, 549, 99, 104, 2068, 22, 2058, 2040},
{372, 1882, 145, 54, 122, 13, 1773, 512, 213, 27, 73, 485, 258, 5, 336, 45, 27},
{372, 807, 1859, 662, 104, 426, 14, 31, 1152, 1424, 1501, 36, 213, 18, 32, 0, 122},
}
},
{
"PROX1_dimeric_HT-SELEX_ID-0233",
12,
{
{174, 3367, 3367, 63, 3367, 31, 15, 11, 3, 4, 17, 2133},
{1503, 17, 229, 0, 21, 3367, 2, 1692, 3367, 3, 171, 553},
{543, 94, 48, 3367, 84, 0, 3367, 8, 12, 128, 39, 607},
{1147, 46, 420, 1, 2, 36, 299, 1675, 18, 3367, 3367, 74},
}
},
{
"PAX1_ELK3_composite_CAP-SELEX_ID-2251",
17,
{
{374, 831, 155, 114, 9, 3, 1259, 1234, 86, 32, 1174, 56, 67, 29, 641, 35, 63},
{374, 174, 1193, 1253, 13, 10, 13, 8, 574, 377, 48, 1136, 19, 1186, 95, 349, 396},
{301, 384, 159, 12, 1262, 1275, 19, 44, 676, 32, 203, 38, 1243, 317, 143, 10, 844},
{225, 209, 126, 2, 2, 10, 9, 212, 111, 866, 82, 247, 9, 6, 552, 923, 63},
}
},
{
"NFE2_dimeric_HT-SELEX_ID-0392",
11,
{
{5589, 18831, 2, 0, 18831, 37, 0, 1, 18831, 0, 487},
{7208, 9, 8, 0, 11, 14360, 20, 18831, 13, 2689, 9860},
{5303, 1306, 0, 18831, 0, 4472, 3, 0, 8, 10, 5067},
{731, 5, 18831, 2, 4, 17, 18831, 3, 5, 18831, 3417},
}
},
{
"HOXD12_EOMES_composite_CAP-SELEX_ID-0992",
17,
{
{79, 37, 178, 414, 12, 22, 414, 21, 0, 194, 222, 0, 139, 34, 34, 122, 0},
{36, 23, 1, 0, 414, 18, 0, 48, 135, 39, 27, 331, 200, 2, 414, 14, 0},
{61, 22, 32, 2, 17, 414, 12, 221, 273, 34, 23, 100, 84, 37, 0, 414, 4},
{238, 331, 203, 18, 165, 9, 29, 123, 10, 147, 143, 0, 0, 414, 21, 3, 414},
}
},
{
"DBP_dimeric_Methyl-HT-SELEX_ID-3252",
12,
{
{7470, 26579, 0, 0, 70690, 0, 0, 0, 70690, 70690, 0, 21850},
{24653, 2849, 0, 0, 0, 38411, 0, 0, 0, 0, 40186, 14934},
{15375, 44111, 0, 0, 0, 0, 70690, 0, 0, 0, 3383, 24986},
{23192, 0, 70690, 70690, 0, 32279, 0, 70690, 0, 0, 30504, 8921},
}
},
{
"GCM1_ELF1_composite_CAP-SELEX_ID-0934",
16,
{
{83, 272, 0, 37, 38, 140, 6, 359, 9, 0, 14, 480, 480, 81, 20, 131},
{201, 46, 480, 480, 480, 0, 378, 29, 480, 29, 0, 31, 0, 72, 70, 76},
{82, 208, 44, 47, 78, 340, 11, 94, 12, 480, 480, 0, 0, 480, 65, 196},
{114, 28, 0, 0, 51, 61, 85, 0, 0, 0, 22, 0, 47, 0, 325, 78},
}
},
{
"POU2F2_FOXA1_composite_CAP-SELEX_ID-2347",
17,
{
{594, 39, 126, 579, 358, 66, 858, 14, 858, 450, 290, 11, 858, 858, 858, 16, 858},
{76, 47, 165, 42, 31, 858, 253, 3, 15, 40, 33, 407, 138, 163, 8, 858, 66},
{70, 15, 43, 10, 858, 14, 141, 0, 78, 56, 568, 8, 16, 8, 26, 23, 43},
{118, 858, 858, 858, 21, 6, 235, 858, 23, 312, 143, 452, 28, 41, 76, 756, 51},
}
},
{
"ELF2_TBX21_composite_CAP-SELEX_ID-1657",
16,
{
{283, 476, 25, 17, 1140, 1140, 230, 19, 1140, 1140, 3, 1140, 54, 268, 185, 336},
{551, 1140, 14, 14, 12, 47, 209, 71, 366, 68, 1140, 8, 1140, 1140, 359, 365},
{254, 129, 1140, 1140, 8, 10, 1140, 15, 336, 151, 3, 103, 24, 166, 68, 153},
{51, 56, 5, 5, 36, 230, 103, 1140, 41, 131, 4, 5, 12, 210, 1140, 287},
}
},
{
"MYBL2_dimeric_HT-SELEX_ID-0184",
15,
{
{785, 1232, 87, 107, 5, 9, 0, 1232, 1232, 1232, 14, 57, 82, 228, 40},
{34, 122, 1232, 1232, 0, 6, 9, 74, 31, 38, 1232, 418, 123, 466, 655},
{447, 722, 85, 190, 1232, 24, 0, 77, 16, 28, 6, 467, 1232, 95, 18},
{41, 464, 39, 30, 1, 1232, 1232, 561, 4, 79, 4, 289, 95, 766, 577},
}
},
{
"BHLHB8_TBX21_composite_CAP-SELEX_ID-1500",
17,
{
{461, 1133, 168, 14, 6, 9, 129, 53, 1220, 1005, 76, 1181, 31, 924, 111, 23, 40},
{163, 40, 133, 25, 68, 7, 411, 95, 13, 176, 1229, 38, 93, 1018, 93, 30, 183},
{443, 244, 1149, 1234, 9, 1243, 98, 836, 91, 123, 38, 176, 1102, 207, 91, 1222, 565},
{178, 100, 150, 28, 1215, 7, 1107, 260, 9, 28, 21, 102, 843, 59, 1202, 84, 631},
}
},
{
"GCM1_ETV4_composite_CAP-SELEX_ID-0940",
15,
{
{1330, 351, 827, 294, 45, 13, 23, 67, 8, 68, 2274, 2214, 360, 197, 580},
{323, 265, 154, 2348, 50, 6, 4, 2601, 38, 13, 0, 153, 84, 871, 183},
{389, 23, 968, 211, 1049, 1039, 1050, 0, 1053, 1055, 9, 0, 1010, 215, 720},
{140, 2103, 0, 342, 28, 0, 0, 101, 27, 39, 87, 413, 31, 1759, 231},
}
},
{
"BHLHB8_FLI1_composite_CAP-SELEX_ID-1499",
16,
{
{291, 687, 216, 367, 4, 9, 924, 924, 924, 6, 924, 6, 924, 80, 6, 44},
{210, 77, 708, 924, 8, 7, 8, 16, 180, 924, 8, 96, 201, 280, 31, 226},
{211, 237, 216, 30, 924, 924, 8, 6, 346, 6, 237, 266, 55, 13, 924, 377},
{212, 182, 50, 6, 4, 4, 13, 71, 2, 8, 10, 924, 15, 924, 91, 276},
}
},
{
"GLI3_RFX3_composite_CAP-SELEX_ID-1886",
17,
{
{322, 105, 23, 369, 40, 134, 53, 351, 27, 15, 61, 41, 20, 23, 19, 354, 27},
{25, 389, 381, 48, 389, 384, 388, 42, 335, 0, 17, 59, 2, 279, 210, 8, 102},
{39, 26, 27, 10, 38, 34, 29, 68, 49, 389, 8, 3, 389, 23, 11, 23, 29},
{4, 14, 23, 19, 5, 15, 14, 80, 29, 2, 347, 382, 3, 104, 179, 56, 276},
}
},
{
"E2F3_FOXI1_composite_CAP-SELEX_ID-0835",
15,
{
{400, 449, 1953, 155, 2250, 45, 53, 101, 17, 209, 39, 88, 608, 1615, 355},
{411, 155, 297, 2250, 121, 2250, 2250, 154, 2250, 233, 2250, 2250, 2250, 635, 1558},
{400, 1563, 133, 80, 6, 57, 186, 2250, 0, 2250, 49, 0, 32, 126, 184},
{1040, 82, 101, 217, 55, 13, 124, 68, 51, 83, 54, 92, 75, 296, 154},
}
},
{
"LHX2_dimeric_HT-SELEX_ID-0573",
15,
{
{1361, 52013, 55533, 1221, 1762, 51597, 22008, 17844, 6226, 3335, 55694, 56625, 596, 2045, 38656},
{27893, 10100, 601, 1008, 2304, 708, 22559, 16843, 68235, 3643, 1665, 326, 1296, 1391, 333},
{1421, 2909, 2439, 1662, 1369, 8773, 10793, 33124, 8871, 595, 1321, 711, 475, 11648, 26176},
{39447, 2307, 1133, 60411, 60102, 2102, 11491, 6021, 12571, 57114, 828, 399, 59072, 56331, 1209},
}
},
{
"HOXB2_ESRRB_spacing_CAP-SELEX_ID-1228",
17,
{
{44, 405, 405, 4, 0, 242, 85, 39, 117, 54, 45, 0, 405, 405, 9, 4, 0},
{37, 58, 0, 9, 27, 26, 149, 133, 67, 104, 124, 336, 5, 11, 2, 0, 3},
{10, 37, 4, 13, 200, 162, 96, 148, 99, 104, 28, 68, 44, 12, 405, 405, 43},
{405, 4, 0, 405, 205, 35, 74, 84, 122, 143, 208, 1, 16, 6, 8, 0, 405},
}
},
{
"FOXB1_TGIF2LX_composite_CAP-SELEX_ID-1822",
14,
{
{581, 106, 1480, 1765, 1765, 13, 1765, 51, 46, 14, 1765, 8, 1765, 105},
{298, 1186, 285, 149, 84, 147, 8, 16, 4, 0, 6, 1765, 80, 780},
{590, 47, 23, 64, 60, 33, 172, 53, 9, 1765, 24, 15, 193, 212},
{296, 579, 138, 80, 111, 1765, 15, 1765, 1765, 187, 31, 64, 176, 669},
}
},
{
"HOXD13_TEAD4_composite_CAP-SELEX_ID-2045",
16,
{
{802, 743, 357, 2731, 2969, 86, 24, 21, 224, 367, 801, 11, 2777, 2964, 2894, 1150},
{795, 89, 247, 277, 23, 174, 305, 2955, 818, 2745, 32, 31, 18, 20, 88, 433},
{202, 2845, 2913, 146, 34, 70, 1933, 65, 156, 67, 2856, 80, 59, 30, 64, 741},
{1179, 173, 145, 632, 104, 2939, 894, 81, 2552, 573, 99, 2977, 613, 92, 267, 655},
}
},
{
"TFAP4_GABPA_composite_CAP-SELEX_ID-2476",
16,
{
{53, 148, 28, 21, 0, 0, 148, 119, 77, 0, 148, 5, 43, 18, 3, 42},
{31, 29, 148, 148, 1, 1, 0, 1, 14, 148, 5, 28, 148, 17, 2, 28},
{38, 76, 42, 5, 148, 148, 0, 1, 71, 2, 14, 148, 56, 8, 148, 48},
{25, 18, 5, 0, 0, 1, 2, 29, 3, 6, 6, 13, 7, 148, 5, 30},
}
},
{
"ETV2_FOXD2_composite_CAP-SELEX_ID-1730",
15,
{
{332, 334, 206, 830, 830, 830, 5, 830, 37, 22, 830, 830, 496, 55, 326},
{94, 24, 198, 33, 20, 4, 830, 378, 33, 29, 16, 28, 11, 205, 111},
{151, 496, 39, 3, 8, 17, 4, 8, 830, 830, 8, 15, 334, 41, 298},
{253, 11, 830, 14, 10, 8, 1, 6, 32, 51, 15, 194, 11, 625, 94},
}
},
{
"LIN28B_ssDNA-binding_HT-SELEX_ID-3864",
15,
{
{7, 77, 12, 10, 621, 168, 452, 127, 289, 348, 0, 621, 150, 1, 93},
{621, 0, 621, 0, 0, 10, 0, 76, 57, 87, 621, 81, 20, 621, 15},
{0, 621, 0, 621, 215, 18, 165, 94, 203, 143, 0, 321, 621, 21, 621},
{0, 2, 0, 41, 51, 425, 5, 324, 72, 43, 30, 188, 15, 0, 25},
}
},
{
"ATF6B_TBX21_composite_CAP-SELEX_ID-1455",
16,
{
{195, 32, 18, 457, 33, 38, 9, 457, 63, 1, 2, 0, 58, 7, 457, 178},
{48, 70, 91, 18, 457, 6, 14, 3, 134, 0, 12, 0, 56, 101, 34, 46},
{181, 26, 457, 118, 66, 457, 28, 43, 457, 457, 2, 457, 16, 388, 61, 68},
{33, 457, 85, 163, 26, 22, 405, 14, 56, 1, 457, 0, 457, 69, 18, 164},
}
},
{
"GATA5_IRF8_spacing_CAP-SELEX_ID-2649",
17,
{
{53, 72, 693, 680, 696, 30, 14, 1, 693, 696, 645, 74, 101, 110, 199, 139, 653},
{328, 24, 54, 0, 7, 658, 464, 0, 182, 0, 1, 693, 431, 197, 162, 202, 280},
{75, 688, 0, 22, 2, 118, 2, 696, 0, 89, 0, 72, 35, 210, 26, 671, 119},
{240, 5, 1, 45, 8, 52, 232, 4, 1, 51, 71, 31, 235, 179, 309, 209, 395},
}
},
{
"GCM1_ELK1_composite_CAP-SELEX_ID-0936",
15,
{
{1362, 372, 817, 1308, 338, 19, 0, 29, 3, 0, 2415, 2415, 612, 761, 491},
{318, 375, 205, 2415, 19, 0, 8, 2415, 0, 0, 71, 56, 228, 1579, 323},
{1053, 545, 2415, 1124, 2415, 2415, 2415, 23, 2415, 2415, 11, 37, 2415, 1790, 1166},
{326, 2415, 14, 1613, 159, 0, 0, 6, 0, 0, 58, 671, 0, 2415, 435},
}
},
{
"PHOX2B_dimeric_HT-SELEX_ID-3002",
11,
{
{1537, 23310, 23310, 21, 238, 23310, 14876, 23310, 11, 196, 23310},
{344, 19, 0, 84, 1106, 4712, 2823, 89, 13, 727, 136},
{70, 560, 0, 4, 441, 3802, 23310, 2298, 10, 46, 339},
{23310, 523, 0, 23310, 23310, 6427, 358, 387, 23310, 23310, 1767},
}
},
{
"ETV2_TEF_spacing_CAP-SELEX_ID-1326",
17,
{
{0, 57, 1216, 0, 80, 61, 1125, 1155, 67, 230, 489, 333, 221, 322, 845, 43, 44},
{10, 13, 117, 1216, 13, 93, 46, 52, 676, 548, 487, 512, 297, 240, 124, 1216, 1216},
{33, 103, 132, 22, 1216, 64, 13, 3, 204, 300, 206, 181, 487, 258, 158, 57, 0},
{1216, 1216, 0, 114, 1, 1216, 32, 5, 269, 138, 35, 190, 211, 396, 89, 101, 0},
}
},
{
"THRB_dimeric_HT-SELEX_ID-3554",
17,
{
{1010, 26, 252, 4111, 29, 1, 0, 286, 2454, 1060, 63, 1469, 4111, 0, 0, 1688, 199},
{624, 618, 642, 351, 4111, 4111, 1178, 1512, 241, 1033, 1266, 904, 106, 3, 0, 470, 4111},
{1640, 15, 4111, 432, 2, 2, 77, 872, 1353, 939, 312, 1488, 1233, 4111, 4111, 303, 686},
{837, 4111, 230, 1787, 0, 8, 4111, 1441, 63, 1079, 2470, 251, 2, 0, 30, 4111, 291},
}
},
{
"TFAP4_FOXA1_composite_CAP-SELEX_ID-2470",
16,
{
{430, 24, 1090, 33, 34, 7, 51, 452, 369, 35, 1090, 1090, 1090, 34, 1090, 489},
{290, 1090, 19, 81, 1090, 4, 0, 25, 65, 482, 256, 220, 84, 677, 47, 107},
{118, 6, 29, 1090, 51, 0, 1090, 92, 721, 16, 52, 35, 52, 25, 56, 112},
{253, 17, 43, 68, 30, 1090, 4, 522, 334, 608, 103, 65, 55, 413, 56, 383},
}
},
{
"PTF1A_dimeric_HT-SELEX_ID-3153",
12,
{
{479, 189, 233, 165, 0, 2205, 0, 25, 0, 0, 70, 184},
{397, 1366, 0, 29, 2205, 0, 81, 2205, 0, 27, 344, 262},
{1082, 50, 2205, 7, 0, 0, 2205, 62, 0, 2205, 282, 449},
{246, 840, 0, 2205, 0, 0, 158, 0, 2205, 3, 1510, 1943},
}
},
{
"FOXB1_unknown_HT-SELEX_ID-0399",
14,
{
{143, 500, 524, 0, 27, 533, 17, 540, 4, 350, 101, 104, 106, 351},
{88, 53, 4, 13, 0, 12, 682, 2, 675, 47, 18, 603, 61, 123},
{704, 63, 18, 5, 849, 10, 0, 14, 11, 258, 791, 91, 705, 87},
{147, 41, 25, 786, 11, 5, 79, 0, 5, 34, 29, 58, 191, 60},
}
},
{
"PAX5_GATA4_composite_CAP-SELEX_ID-2307",
17,
{
{80, 1, 174, 6, 174, 0, 4, 25, 174, 0, 35, 19, 63, 0, 0, 140, 37},
{53, 14, 4, 15, 53, 0, 0, 174, 7, 174, 0, 174, 8, 68, 106, 3, 40},
{16, 174, 11, 1, 30, 174, 2, 4, 11, 2, 174, 87, 15, 0, 53, 34, 41},
{25, 2, 9, 174, 57, 31, 174, 71, 9, 41, 0, 1, 88, 106, 15, 11, 56},
}
},
{
"HNF1B_dimeric_HT-SELEX_ID-0519",
13,
{
{1528, 541, 5730, 30839, 30839, 1944, 6502, 30839, 1323, 80, 30839, 30839, 1790},
{1030, 2552, 3466, 13, 1163, 809, 9236, 73, 416, 665, 794, 1472, 17114},
{30839, 1434, 778, 398, 140, 66, 9626, 600, 1589, 1, 5271, 1980, 725},
{1628, 30839, 30839, 49, 612, 30839, 5474, 1047, 30839, 30839, 3119, 406, 13724},
}
},
{
"BHLHB2_FLI1_composite_CAP-SELEX_ID-1494",
17,
{
{1278, 2321, 786, 562, 155, 107, 3424, 2768, 2193, 89, 3412, 207, 137, 119, 191, 2452, 287},
{711, 367, 2797, 3301, 83, 206, 205, 275, 145, 3450, 71, 3429, 66, 202, 156, 993, 2035},
{694, 896, 566, 300, 3462, 3426, 118, 99, 1142, 158, 243, 134, 3441, 106, 3449, 149, 412},
{790, 561, 371, 50, 56, 161, 101, 1259, 297, 195, 73, 170, 95, 3451, 303, 132, 738},
}
},
{
"GCM2_TBX21_composite_CAP-SELEX_ID-0963",
15,
{
{4220, 553, 86, 0, 233, 731, 325, 2600, 1768, 1077, 583, 124, 23, 225, 640},
{244, 152, 0, 33, 18, 87, 2552, 35, 25, 173, 1842, 47, 7, 31, 1076},
{723, 4220, 4220, 351, 4220, 439, 959, 1556, 11, 4220, 2379, 4220, 4220, 4220, 461},
{1207, 805, 0, 4220, 0, 4220, 384, 29, 2416, 65, 653, 227, 40, 39, 2043},
}
},
{
"E2F1_dimeric_HT-SELEX_ID-3365",
16,
{
{1965, 1657, 790, 405, 745, 151, 0, 2, 0, 0, 6, 4828, 2978, 2174, 2286, 1004},
{668, 260, 320, 199, 183, 839, 26, 5852, 0, 5839, 5785, 1942, 230, 402, 566, 1666},
{1886, 327, 373, 242, 1081, 5773, 5830, 0, 5855, 43, 1539, 184, 183, 292, 377, 757},
{1338, 3962, 5226, 5519, 5170, 0, 0, 0, 0, 0, 261, 1566, 2650, 3397, 3142, 2430},
}
},
{
"ATOH1_FLI1_composite_CAP-SELEX_ID-1457",
15,
{
{78, 29, 37, 1, 1, 135, 135, 135, 0, 135, 6, 65, 14, 6, 14},
{10, 135, 135, 2, 4, 4, 1, 12, 135, 3, 20, 135, 15, 4, 52},
{31, 56, 3, 135, 135, 2, 2, 47, 1, 10, 135, 23, 4, 135, 21},
{16, 9, 1, 0, 1, 7, 12, 1, 4, 7, 34, 6, 135, 4, 48},
}
},
{
"ETV2_HOXB13_composite_CAP-SELEX_ID-0889",
15,
{
{2545, 725, 599, 0, 0, 4791, 4791, 2114, 722, 4791, 8, 4791, 4791, 4791, 1478},
{720, 4791, 4791, 0, 0, 13, 804, 1649, 2627, 70, 270, 166, 49, 773, 1879},
{953, 838, 42, 4791, 4791, 12, 14, 1003, 47, 1344, 0, 231, 16, 312, 624},
{573, 284, 6, 3, 0, 0, 2050, 25, 2164, 76, 4791, 2611, 326, 442, 810},
}
},
{
"GMEB2_tetrameric_HT-SELEX_ID-0254",
15,
{
{415, 4457, 8, 3, 553, 4337, 4100, 697, 301, 122, 4375, 41, 16, 163, 4570},
{1372, 73, 4661, 28, 530, 293, 870, 3781, 954, 1368, 56, 4637, 52, 1540, 353},
{511, 456, 9, 4663, 24, 412, 504, 587, 1028, 2123, 552, 192, 4670, 123, 359},
{2903, 60, 6, 100, 4190, 383, 117, 580, 2388, 1512, 121, 13, 102, 3504, 166},
}
},
{
"GATA1_dimeric_HT-SELEX_ID-3824",
15,
{
{44, 534, 2, 534, 534, 23, 147, 137, 100, 297, 9, 8, 534, 16, 33},
{41, 12, 24, 9, 35, 71, 53, 131, 260, 135, 7, 9, 6, 12, 534},
{534, 14, 2, 7, 15, 145, 247, 134, 55, 77, 42, 11, 29, 10, 33},
{34, 12, 534, 3, 1, 295, 87, 132, 119, 25, 534, 534, 2, 534, 42},
}
},
{
"EBF1_dimeric_HT-SELEX_ID-0079",
14,
{
{1110, 257, 37, 0, 3, 0, 562, 777, 21, 107, 6, 1544, 604, 250},
{115, 276, 232, 1544, 1544, 1544, 391, 77, 6, 8, 0, 17, 586, 364},
{166, 334, 0, 3, 4, 0, 63, 208, 1544, 1544, 1544, 84, 145, 81},
{153, 678, 1544, 1, 18, 6, 529, 482, 0, 0, 22, 24, 209, 849},
}
},
{
"DMRTC2_dimeric_HT-SELEX_ID-3361",
10,
{
{201, 1011, 1011, 17, 4, 1011, 11, 1011, 3, 1011},
{100, 14, 0, 1011, 4, 0, 9, 0, 1011, 180},
{1011, 7, 2, 0, 1011, 6, 0, 4, 1, 255},
{54, 18, 8, 108, 3, 27, 1011, 5, 0, 16},
}
},
{
"GSC_FLI1_composite_CAP-SELEX_ID-1891",
15,
{
{2580, 1109, 12635, 12635, 768, 6294, 6, 915, 16, 6, 6, 10, 1134, 3953, 2961},
{4204, 431, 138, 166, 1667, 6341, 12635, 30, 4, 12635, 12635, 138, 4148, 7616, 3342},
{2597, 152, 982, 191, 1621, 2404, 80, 747, 8, 0, 0, 12635, 12635, 1725, 3015},
{3254, 12635, 273, 99, 12635, 2088, 2443, 12635, 12635, 2, 3, 3433, 4732, 12635, 3318},
}
},
{
"HOXC11_TGIF2LX_spacing_CAP-SELEX_ID-2671",
17,
{
{824, 1101, 206, 794, 1407, 23, 3136, 3136, 3136, 1163, 631, 82, 52, 105, 23, 3136, 882},
{722, 960, 921, 2342, 116, 58, 248, 30, 52, 656, 1906, 652, 31, 145, 3136, 112, 820},
{1109, 2035, 72, 111, 1729, 32, 107, 21, 33, 443, 546, 34, 3136, 21, 42, 307, 694},
{481, 200, 2215, 356, 41, 3136, 1458, 202, 100, 874, 52, 3136, 17, 3136, 37, 160, 740},
}
},
{
"ETV4_unknown_HT-SELEX_ID-3306",
12,
{
{100, 63, 32, 7, 1, 433, 433, 433, 1, 20, 22, 244},
{112, 96, 433, 0, 0, 0, 0, 1, 0, 123, 411, 66},
{174, 67, 0, 433, 0, 1, 6, 18, 7, 433, 9, 53},
{47, 433, 4, 2, 433, 0, 1, 11, 433, 1, 28, 70},
}
},
{
"TFAP2C_HOXB13_composite_CAP-SELEX_ID-1069",
17,
{
{166, 19, 16, 98, 203, 422, 327, 0, 122, 84, 1106, 0, 108, 299, 31, 796, 1106},
{441, 1106, 1106, 244, 392, 163, 0, 21, 198, 1106, 55, 201, 724, 20, 4, 54, 36},
{665, 14, 12, 333, 423, 326, 786, 1106, 1106, 98, 434, 0, 40, 1106, 38, 61, 1},
{29, 6, 314, 431, 87, 195, 0, 0, 128, 181, 17, 1106, 234, 79, 1106, 310, 28},
}
},
{
"TFAP4_IRF7_composite_CAP-SELEX_ID-2477",
15,
{
{5033, 554, 31982, 127, 1247, 421, 506, 25285, 15618, 3387, 5925, 31339, 32337, 31764, 12537},
{15598, 32365, 452, 1680, 31915, 102, 22, 712, 4218, 29141, 3180, 4847, 2684, 2244, 8607},
{1692, 0, 775, 31582, 921, 67, 32778, 3648, 3333, 3883, 30778, 2465, 2879, 2181, 9029},
{10587, 43, 177, 1314, 136, 32812, 116, 3264, 9741, 5991, 4044, 2469, 2678, 3719, 2736},
}
},
{
"SOX7_ssDNA-binding_HT-SELEX_ID-3416",
13,
{
{16897, 0, 16897, 16897, 61, 4261, 4470, 3512, 16897, 181, 524, 132, 1957},
{1126, 16897, 514, 1625, 0, 1365, 3900, 7583, 9, 482, 4, 23, 1308},
{1328, 0, 11, 414, 22, 7668, 4099, 1350, 14, 1654, 506, 16897, 1340},
{2032, 141, 538, 178, 16897, 3603, 4428, 4452, 82, 16897, 16897, 21, 16897},
}
},
{
"POU2F1_HOXB13_composite_CAP-SELEX_ID-1032",
16,
{
{811, 886, 1637, 2911, 43, 3060, 1384, 2806, 118, 1239, 2907, 2830, 51, 2748, 3017, 2720},
{525, 250, 1325, 51, 256, 27, 34, 38, 3058, 2707, 455, 22, 40, 27, 10, 378},
{335, 2126, 155, 264, 52, 60, 137, 573, 37, 119, 174, 619, 0, 307, 34, 230},
{1393, 99, 255, 343, 2996, 37, 2775, 1379, 63, 362, 512, 160, 3054, 733, 186, 284},
}
},
{
"POU2F1_SOX2_composite_CAP-SELEX_ID-1035",
16,
{
{17253, 1863, 2105, 10171, 7627, 3732, 18372, 93, 8269, 18730, 605, 18854, 18768, 8073, 8445, 5045},
{2167, 683, 2838, 732, 1188, 17560, 526, 24, 2722, 218, 17836, 237, 538, 980, 2391, 4883},
{1468, 449, 440, 391, 17147, 295, 915, 21, 5416, 130, 1345, 114, 335, 506, 8412, 7114},
{4889, 18642, 17852, 16252, 417, 746, 373, 18885, 2502, 1360, 2764, 249, 183, 16423, 2994, 1867},
}
},
{
"PAX3_dimeric_HT-SELEX_ID-1417",
14,
{
{6922, 8329, 4070, 25320, 25320, 49, 19, 596, 25320, 16, 111, 25320, 5723, 4014},
{4510, 6558, 1242, 54, 36, 131, 10698, 384, 29, 40, 183, 3829, 3504, 8047},
{9224, 4095, 2709, 195, 13, 38, 237, 25320, 307, 28, 82, 1829, 6750, 5449},
{4664, 6338, 25320, 63, 4, 25320, 14622, 31, 37, 25320, 25320, 6252, 9343, 7811},
}
},
{
"FOXB1_GCM1_composite_CAP-SELEX_ID-1809",
17,
{
{238, 330, 732, 420, 248, 14, 1189, 1189, 1189, 1, 1189, 493, 250, 11, 29, 121, 347},
{337, 98, 70, 100, 75, 320, 198, 41, 8, 61, 21, 271, 105, 21, 12, 521, 158},
{136, 32, 457, 145, 1189, 4, 11, 15, 2, 0, 34, 182, 1189, 1189, 1189, 132, 366},
{478, 859, 90, 768, 91, 869, 32, 13, 1, 1189, 0, 243, 726, 60, 16, 668, 317},
}
},
{
"ZBTB43_unknown_HT-SELEX_ID-3918",
17,
{
{2085, 116, 5, 0, 0, 8, 2502, 1078, 2292, 1642, 1613, 1322, 1284, 469, 5059, 12, 0},
{1001, 40, 10, 0, 5059, 5059, 1121, 1570, 937, 1095, 1085, 931, 976, 3296, 169, 3, 5059},
{810, 5059, 0, 5059, 10, 1, 306, 249, 771, 966, 818, 1628, 1818, 154, 10, 5059, 28},
{1164, 105, 5059, 0, 29, 0, 1130, 2162, 1059, 1357, 1543, 1178, 981, 1764, 181, 4, 1153},
}
},
{
"HOXB2_HOXB13_composite_CAP-SELEX_ID-0973",
13,
{
{57, 287, 772, 0, 32, 772, 38, 0, 225, 0, 772, 772, 772},
{253, 387, 11, 32, 772, 115, 191, 708, 15, 16, 5, 0, 80},
{52, 77, 3, 0, 58, 46, 80, 0, 772, 1, 23, 1, 7},
{410, 21, 10, 772, 251, 0, 772, 86, 40, 772, 271, 9, 0},
}
},
{
"E2F1_EOMES_composite_CAP-SELEX_ID-1149",
17,
{
{273, 419, 47, 28, 3, 153, 39, 455, 510, 250, 61, 0, 5, 7, 0, 0, 60},
{186, 222, 50, 124, 0, 194, 71, 51, 27, 0, 284, 30, 701, 0, 701, 265, 179},
{190, 701, 701, 108, 701, 62, 701, 68, 34, 176, 701, 701, 9, 701, 133, 436, 100},
{52, 106, 24, 701, 4, 701, 130, 127, 130, 282, 102, 0, 0, 0, 4, 73, 363},
}
},
{
"RXRG_dimeric_Methyl-HT-SELEX_ID-3524",
14,
{
{477, 786, 30, 33, 0, 0, 1328, 9, 57, 1328, 194, 82, 23, 160},
{212, 64, 25, 0, 11, 1328, 0, 793, 6, 112, 1328, 1328, 628, 595},
{501, 542, 1328, 1328, 39, 54, 272, 0, 1328, 51, 5, 43, 25, 180},
{138, 0, 45, 275, 1328, 111, 0, 535, 15, 39, 6, 25, 701, 393},
}
},
{
"BARHL2_TCF4_spacing_CAP-SELEX_ID-2574",
17,
{
{102, 58, 536, 536, 324, 156, 134, 118, 94, 105, 177, 0, 536, 5, 15, 2, 1},
{224, 18, 18, 4, 47, 317, 49, 190, 89, 170, 71, 536, 0, 536, 536, 3, 2},
{81, 11, 39, 11, 150, 244, 536, 105, 117, 64, 252, 1, 3, 123, 76, 4, 536},
{130, 536, 11, 11, 536, 536, 53, 123, 237, 197, 35, 1, 1, 77, 3, 536, 15},
}
},
{
"CREM_GABPA_composite_CAP-SELEX_ID-1561",
14,
{
{290, 299, 12, 19, 1959, 1959, 581, 10, 84, 1959, 90, 209, 326, 796},
{1262, 1959, 22, 28, 40, 81, 37, 34, 98, 76, 1959, 66, 811, 454},
{358, 67, 1959, 1959, 24, 33, 1378, 7, 1959, 168, 93, 1959, 158, 454},
{49, 37, 16, 50, 78, 455, 1, 1959, 256, 92, 217, 66, 1959, 254},
}
},
{
"BARX1_dimeric_HT-SELEX_ID-0465",
17,
{
{420, 734, 1696, 7, 7, 1841, 1720, 1668, 885, 1662, 587, 290, 628, 1716, 4, 24, 1860},
{1863, 696, 305, 9, 66, 8, 115, 194, 67, 189, 619, 2124, 520, 396, 4, 74, 13},
{245, 540, 235, 4, 6, 16, 148, 165, 102, 297, 559, 259, 1026, 191, 0, 5, 36},
{735, 186, 134, 2200, 2166, 71, 416, 572, 1033, 454, 395, 293, 74, 213, 2101, 2097, 157},
}
},
{
"FOXI1_TGIF2LX_composite_CAP-SELEX_ID-1845",
15,
{
{62, 155, 82, 260, 367, 367, 5, 367, 34, 9, 1, 367, 3, 367, 33},
{145, 51, 58, 107, 22, 24, 111, 5, 8, 3, 1, 8, 367, 4, 102},
{89, 212, 30, 4, 5, 12, 0, 74, 17, 0, 367, 9, 6, 60, 109},
{71, 15, 367, 7, 10, 26, 367, 2, 367, 367, 29, 34, 28, 20, 123},
}
},
{
"NR3C1_dimeric_Methyl-HT-SELEX_ID-3571",
15,
{
{635, 40, 716, 1570, 0, 1570, 209, 574, 1042, 7, 18, 10, 897, 32, 171},
{197, 20, 77, 18, 1570, 11, 250, 146, 63, 588, 2, 0, 473, 1570, 579},
{557, 1570, 339, 0, 17, 130, 260, 240, 287, 1, 1570, 0, 42, 11, 120},
{181, 24, 854, 17, 12, 31, 851, 611, 179, 983, 6, 1570, 673, 18, 700},
}
},
{
"ETV7_dimeric_HT-SELEX_ID-3326",
13,
{
{7200, 213, 1498, 946, 185, 113, 474, 107, 38, 13318, 13318, 6150, 1799},
{871, 7277, 83, 21, 13318, 13318, 6574, 109, 56, 108, 512, 794, 3571},
{3545, 721, 526, 129, 42, 127, 6744, 13318, 13318, 29, 100, 7168, 837},
{1701, 6041, 13318, 13318, 61, 142, 536, 110, 207, 979, 1540, 281, 7111},
}
},
{
"MEIS2_dimeric_HT-SELEX_ID-3473",
12,
{
{528, 61, 6868, 29, 6868, 87, 1049, 39, 150, 1177, 52, 6868},
{595, 334, 63, 6868, 6, 1938, 3835, 352, 29, 524, 6868, 262},
{248, 6868, 552, 22, 296, 3814, 1896, 8, 6868, 40, 291, 629},
{6868, 31, 1174, 120, 41, 1029, 88, 6868, 32, 6868, 70, 468},
}
},
{
"MYBL1_HOXA13_spacing_CAP-SELEX_ID-1354",
17,
{
{44, 44, 47, 208, 8, 791, 799, 796, 486, 288, 310, 170, 72, 425, 337, 84, 4},
{774, 162, 796, 14, 8, 4, 0, 41, 52, 187, 154, 121, 167, 78, 445, 726, 3},
{91, 25, 4, 592, 9, 6, 0, 17, 21, 125, 175, 251, 349, 246, 14, 72, 800},
{25, 722, 76, 10, 797, 191, 26, 2, 308, 200, 161, 258, 212, 118, 57, 0, 3},
}
},
{
"GCM1_ETV1_composite_CAP-SELEX_ID-0939",
15,
{
{316, 125, 231, 35, 31, 0, 0, 29, 0, 8, 474, 474, 72, 60, 71},
{65, 74, 47, 140, 11, 0, 2, 474, 2, 5, 0, 46, 44, 200, 48},
{157, 107, 242, 200, 434, 474, 474, 0, 474, 474, 42, 96, 474, 337, 196},
{17, 474, 8, 98, 0, 0, 0, 4, 7, 1, 51, 393, 6, 474, 158},
}
},
{
"ELF1_RUNX2_composite_CAP-SELEX_ID-1644",
15,
{
{89, 74, 3, 0, 271, 229, 61, 1, 42, 6, 21, 20, 18, 32, 86},
{62, 197, 0, 2, 0, 7, 12, 8, 22, 44, 271, 21, 14, 7, 87},
{110, 24, 271, 271, 13, 0, 210, 2, 35, 271, 85, 271, 271, 37, 15},
{10, 3, 2, 10, 26, 42, 9, 271, 271, 12, 68, 14, 24, 271, 185},
}
},
{
"XBP1_dimeric_HT-SELEX_ID-0398",
14,
{
{4396, 3270, 1104, 974, 3699, 167, 7840, 9, 52, 0, 380, 8004, 230, 989},
{558, 1017, 1191, 367, 3809, 7169, 17, 7356, 0, 16, 7264, 48, 2273, 6313},
{801, 2413, 2669, 9168, 59, 222, 276, 2, 11353, 8, 47, 173, 3157, 1217},
{2467, 1780, 3999, 2321, 247, 442, 118, 10, 10, 9107, 35, 92, 6389, 1250},
}
},
{
"ETV2_CLOCK_spacing_CAP-SELEX_ID-1321",
17,
{
{3910, 5907, 1088, 13630, 5, 1819, 99, 8, 705, 2377, 4277, 1511, 5634, 4469, 3678, 2, 10},
{2284, 4216, 13630, 72, 13630, 0, 1169, 1, 4007, 4990, 3310, 4637, 2301, 13630, 13630, 5, 6},
{5424, 2591, 30, 1322, 83, 13630, 62, 13630, 4307, 2882, 2668, 3260, 2771, 2682, 718, 13630, 13630},
{2012, 916, 82, 70, 1095, 37, 13630, 1356, 4610, 3380, 3375, 4223, 2924, 1287, 6, 4, 10},
}
},
{
"HOXC11_IRF8_composite_CAP-SELEX_ID-1990",
17,
{
{64, 16, 5, 163, 163, 161, 10, 4, 4, 166, 164, 140, 5, 5, 52, 36, 47},
{47, 102, 0, 0, 3, 23, 120, 80, 3, 7, 1, 0, 63, 18, 56, 44, 15},
{10, 54, 161, 2, 2, 2, 12, 3, 161, 9, 4, 10, 93, 7, 31, 63, 25},
{44, 43, 0, 5, 64, 13, 23, 86, 4, 3, 19, 28, 5, 135, 26, 23, 163},
}
},
{
"MYBL2_dimeric_HT-SELEX_ID-0181",
14,
{
{481, 481, 15, 17, 4, 68, 0, 481, 481, 0, 82, 65, 116, 43},
{9, 14, 481, 481, 1, 47, 13, 0, 72, 481, 449, 72, 126, 164},
{72, 40, 3, 573, 481, 11, 0, 15, 42, 3, 481, 481, 16, 8},
{8, 62, 1, 83, 3, 481, 481, 2, 38, 15, 136, 131, 223, 266},
}
},
{
"IRF5_dimeric_HT-SELEX_ID-0149",
14,
{
{35, 10, 15, 223, 224, 225, 1, 0, 105, 224, 206, 223, 29, 22},
{169, 177, 3, 2, 5, 0, 180, 182, 30, 11, 6, 84, 171, 80},
{22, 17, 357, 6, 4, 5, 0, 0, 365, 7, 25, 12, 25, 23},
{42, 38, 21, 7, 44, 1, 4, 37, 8, 1, 40, 15, 22, 157},
}
},
{
"POU6F1_dimeric_HT-SELEX_ID-3657",
17,
{
{66, 308, 0, 24, 308, 1, 24, 37, 68, 77, 83, 56, 20, 308, 0, 308, 308},
{153, 0, 0, 10, 7, 22, 60, 148, 72, 80, 86, 48, 206, 32, 2, 14, 0},
{39, 5, 0, 17, 0, 32, 196, 69, 82, 79, 58, 152, 45, 31, 2, 21, 14},
{49, 0, 308, 308, 0, 308, 28, 54, 86, 72, 81, 51, 36, 23, 308, 28, 11},
}
},
{
"ESR2_TBX21_composite_CAP-SELEX_ID-1712",
15,
{
{2149, 7064, 1549, 0, 0, 7, 744, 183, 7727, 3213, 1091, 412, 1210, 7585, 2502},
{1643, 151, 246, 7, 480, 0, 933, 941, 16, 436, 980, 779, 7245, 672, 1226},
{2676, 954, 5749, 7696, 5, 7728, 83, 7437, 200, 6892, 7644, 347, 832, 1261, 333},
{1264, 249, 1027, 51, 7437, 0, 7265, 832, 77, 2550, 586, 7703, 797, 806, 3670},
}
},
{
"ETV2_TBX21_composite_CAP-SELEX_ID-1732",
14,
{
{96, 900, 36, 352, 3, 14, 27, 0, 0, 9, 26, 96, 160, 900},
{208, 36, 428, 9, 3, 900, 900, 13, 17, 87, 38, 337, 316, 54},
{226, 313, 30, 26, 6, 2, 2, 900, 900, 0, 900, 102, 900, 111},
{370, 26, 473, 900, 900, 0, 3, 319, 53, 900, 54, 900, 719, 87},
}
},
{
"PROX2_MAFK_composite_CAP-SELEX_ID-2390",
15,
{
{938, 724, 641, 3772, 3755, 13, 520, 28, 123, 34, 60, 3237, 511, 738, 719},
{1295, 677, 266, 12, 104, 8, 413, 3742, 0, 43, 3753, 1046, 270, 3204, 577},
{637, 3364, 670, 110, 3, 3772, 3300, 26, 3744, 83, 3, 313, 1153, 851, 1565},
{919, 949, 3531, 0, 6, 29, 846, 146, 16, 3733, 61, 1200, 3290, 881, 929},
}
},
{
"CREB3L1_dimeric_Methyl-HT-SELEX_ID-3193",
14,
{
{480, 76, 9, 98, 0, 1803, 5, 408, 100, 391, 119, 1803, 152, 989},
{358, 873, 1, 1803, 1803, 21, 1803, 28, 765, 173, 259, 242, 1803, 167},
{620, 39, 1803, 29, 5, 0, 2, 1803, 5, 1803, 516, 938, 84, 514},
{345, 1803, 2, 27, 0, 0, 23, 0, 1038, 108, 1803, 353, 167, 133},
}
},
{
"MYBL1_dimeric_HT-SELEX_ID-0178",
12,
{
{1591, 347, 258, 49, 9, 10, 2209, 2209, 14, 164, 493, 332},
{25, 2209, 2209, 7, 26, 8, 0, 18, 2209, 1733, 362, 765},
{391, 122, 266, 2209, 0, 0, 12, 24, 1, 2209, 2209, 40},
{201, 112, 0, 4, 2209, 2209, 14, 0, 12, 945, 888, 1072},
}
},
{
"NFIX_dimeric_HT-SELEX_ID-0193",
15,
{
{4793, 862, 11, 690, 14569, 26565, 17051, 18549, 18400, 11044, 874, 223, 6, 67572, 58277},
{34395, 786, 11, 10, 63932, 12418, 23752, 18296, 13358, 7917, 881, 66771, 66848, 5319, 3734},
{2449, 5251, 79856, 80487, 1225, 16425, 14384, 19335, 25034, 7372, 83093, 31, 1, 980, 13310},
{37897, 76662, 17, 362, 1111, 17674, 18234, 18266, 18651, 66568, 11389, 391, 16, 734, 7772},
}
},
{
"JUN_dimeric_HT-SELEX_ID-1401",
10,
{
{1004, 0, 0, 1004, 1, 33, 5, 137, 1004, 32},
{98, 9, 6, 0, 1004, 0, 12, 1004, 0, 474},
{519, 3, 1004, 1, 14, 1004, 7, 6, 0, 137},
{37, 1004, 92, 17, 37, 2, 1004, 0, 4, 1004},
}
},
{
"E2F3_DRGX_composite_CAP-SELEX_ID-0833",
12,
{
{128, 5, 26, 5, 3, 13, 1293, 1293, 29, 26, 325, 196},
{544, 75, 1293, 0, 1293, 337, 49, 0, 0, 20, 176, 450},
{750, 1293, 1, 1293, 109, 28, 38, 2, 19, 58, 829, 373},
{150, 8, 19, 4, 21, 1293, 0, 18, 1293, 1293, 464, 275},
}
},
{
"RORC_dimeric_HT-SELEX_ID-3576",
14,
{
{93, 603, 14, 16, 107, 23, 547, 0, 42, 824, 13, 74, 15, 496},
{97, 21, 39, 38, 161, 824, 2, 19, 6, 119, 824, 824, 239, 148},
{138, 222, 824, 824, 272, 23, 277, 3, 824, 100, 9, 21, 34, 108},
{496, 24, 167, 52, 824, 27, 4, 824, 0, 41, 21, 1, 585, 71},
}
},
{
"POU2F2_FOXD2_composite_CAP-SELEX_ID-2348",
17,
{
{144, 217, 49, 63, 233, 121, 41, 383, 1, 383, 261, 244, 49, 383, 383, 383, 7},
{94, 79, 31, 108, 14, 18, 383, 422, 0, 1, 35, 16, 195, 67, 48, 15, 383},
{78, 34, 7, 18, 11, 383, 7, 42, 1, 34, 43, 139, 3, 3, 12, 31, 16},
{67, 53, 383, 383, 383, 34, 7, 274, 383, 1, 44, 10, 188, 35, 18, 20, 49},
}
},
{
"HOXD4_TBX4_composite_CAP-SELEX_ID-2062",
15,
{
{236, 728, 147, 9, 10, 10, 203, 28, 202, 128, 728, 4, 18, 728, 263},
{61, 23, 178, 20, 67, 11, 24, 72, 216, 600, 10, 6, 56, 11, 89},
{255, 124, 728, 728, 1, 728, 51, 210, 69, 22, 17, 16, 56, 54, 248},
{176, 56, 52, 22, 728, 5, 525, 518, 728, 7, 0, 728, 728, 112, 128},
}
},
{
"FOXO1_ELF1_composite_CAP-SELEX_ID-0923",
15,
{
{92, 27, 86, 16, 42, 22, 94, 42, 2, 0, 440, 440, 110, 59, 107},
{68, 25, 7, 6, 0, 10, 311, 440, 2, 7, 20, 0, 37, 87, 67},
{164, 0, 440, 0, 127, 440, 21, 31, 440, 440, 20, 15, 331, 112, 155},
{116, 440, 13, 440, 440, 156, 14, 6, 0, 13, 21, 56, 23, 183, 112},
}
},
{
"ELK1_RUNX2_composite_CAP-SELEX_ID-1684",
17,
{
{396, 187, 97, 1, 0, 930, 930, 358, 20, 156, 89, 85, 100, 71, 65, 159, 530},
{100, 802, 842, 1, 61, 7, 15, 248, 190, 65, 164, 750, 45, 150, 94, 209, 70},
{346, 228, 41, 930, 930, 4, 10, 725, 20, 188, 923, 129, 915, 924, 114, 329, 83},
{89, 126, 6, 2, 22, 13, 282, 45, 924, 856, 40, 403, 95, 71, 909, 819, 247},
}
},
{
"PPARD_dimeric_Methyl-HT-SELEX_ID-3547",
16,
{
{683, 680, 915, 38, 56, 62, 17, 380, 33, 75, 1664, 200, 80, 25, 145, 340},
{379, 119, 27, 112, 85, 130, 1688, 5, 686, 30, 85, 1620, 1680, 761, 947, 230},
{270, 967, 773, 1672, 1664, 77, 56, 1321, 18, 1672, 61, 100, 104, 63, 152, 444},
{369, 104, 25, 113, 117, 1683, 59, 7, 1247, 44, 45, 44, 45, 936, 661, 687},
}
},
{
"ETV7_dimeric_HT-SELEX_ID-1389",
15,
{
{462, 1724, 29, 484, 366, 13, 6, 199, 30, 20, 3807, 3807, 1997, 314, 1280},
{1838, 662, 1799, 0, 2, 3807, 3807, 550, 176, 51, 52, 410, 198, 892, 382},
{498, 1017, 374, 370, 37, 0, 0, 3807, 3807, 3807, 16, 36, 1810, 796, 2527},
{1010, 404, 2008, 3807, 3807, 0, 2, 224, 128, 262, 654, 881, 58, 1805, 388},
}
},
{
"BARHL2_TEAD4_composite_CAP-SELEX_ID-1489",
13,
{
{147, 467, 631, 16, 32, 1032, 1032, 341, 1032, 12, 213, 20, 41},
{858, 142, 150, 15, 41, 21, 18, 1032, 6, 11, 10, 1032, 1032},
{74, 297, 36, 17, 12, 32, 107, 56, 25, 10, 58, 38, 21},
{173, 125, 400, 1032, 1032, 52, 52, 4, 3, 1032, 1032, 33, 244},
}
},
{
"GCM1_ERG_composite_CAP-SELEX_ID-1114",
15,
{
{115, 0, 38, 0, 1, 0, 4, 17, 1, 14, 167, 167, 60, 8, 28},
{27, 8, 0, 133, 0, 7, 0, 167, 0, 14, 12, 7, 3, 25, 18},
{52, 20, 128, 14, 167, 167, 167, 34, 167, 167, 43, 52, 107, 80, 103},
{10, 167, 2, 34, 0, 0, 0, 9, 23, 8, 53, 54, 14, 87, 17},
}
},
{
"BBX_ssDNA-binding_HT-SELEX_ID-3403",
13,
{
{105, 17, 1345, 978, 18, 503, 195, 192, 70, 368, 21, 6, 1345},
{0, 0, 55, 0, 1345, 124, 474, 529, 113, 27, 4, 1345, 54},
{60, 1345, 0, 23, 120, 546, 452, 124, 1345, 1, 29, 0, 0},
{1345, 1, 32, 367, 70, 173, 224, 500, 15, 977, 1345, 28, 84},
}
},
{
"ELF2_IRF7_composite_CAP-SELEX_ID-1654",
16,
{
{7422, 6481, 2075, 1856, 11081, 11540, 11142, 994, 1132, 119, 3264, 11671, 11280, 3790, 1440, 4237},
{952, 2757, 10234, 1825, 314, 193, 1382, 4560, 11547, 13, 11, 65, 57, 1000, 2033, 921},
{1945, 3375, 4493, 11407, 3269, 351, 954, 7044, 98, 11665, 11139, 199, 24, 10647, 320, 5438},
{1357, 4323, 2494, 1140, 481, 1370, 1306, 32, 244, 19, 40, 143, 531, 303, 10910, 1080},
}
},
{
"GCM1_FOXI1_composite_CAP-SELEX_ID-0943",
14,
{
{661, 214, 338, 172, 69, 31, 1978, 36, 977, 179, 203, 24, 91, 211},
{195, 152, 21, 81, 116, 0, 111, 82, 0, 1183, 0, 0, 8, 776},
{843, 146, 1978, 334, 236, 1978, 185, 56, 1001, 482, 1978, 1978, 1978, 243},
{279, 1978, 20, 1978, 1978, 246, 115, 1978, 0, 134, 54, 0, 26, 748},
}
},
{
"BHLHE22_dimeric_HT-SELEX_ID-0313",
12,
{
{2550, 5005, 2779, 21, 5005, 0, 5005, 47, 0, 13, 243, 1523},
{686, 55, 1286, 5005, 0, 4, 5, 115, 4, 1203, 1468, 911},
{858, 890, 932, 0, 67, 1, 3, 5, 5005, 1771, 92, 964},
{912, 44, 8, 0, 17, 5005, 0, 5005, 7, 2018, 5005, 1606},
}
},
{
"MGA_DLX3_composite_CAP-SELEX_ID-1013",
16,
{
{1601, 4005, 15940, 0, 61, 15940, 6449, 9688, 1422, 0, 0, 1, 4838, 241, 15940, 8576},
{9215, 4676, 1082, 77, 2417, 493, 2970, 761, 982, 1701, 1188, 1, 2540, 1797, 59, 810},
{2190, 5770, 4784, 1, 182, 2144, 3624, 6252, 15940, 15940, 0, 15940, 598, 15940, 3883, 4103},
{6725, 1489, 1343, 15940, 15940, 2870, 2898, 2798, 1400, 156, 15940, 0, 15940, 2278, 604, 2451},
}
},
{
"NRL_TEAD4_composite_CAP-SELEX_ID-2229",
15,
{
{2109, 2044, 280, 1324, 10342, 224, 101, 10191, 3240, 10100, 1648, 850, 1816, 1346, 3043},
{4035, 750, 186, 10143, 213, 133, 10349, 6, 6683, 154, 40, 174, 8956, 8048, 1272},
{1255, 9423, 171, 157, 209, 10098, 84, 1289, 1203, 361, 29, 208, 1052, 1169, 1868},
{2971, 591, 10320, 504, 279, 884, 89, 80, 1108, 1959, 10297, 10118, 5397, 5892, 4187},
}
},
{
"ETV2_SREBF2_composite_CAP-SELEX_ID-1083",
16,
{
{260, 31, 16, 411, 28, 47, 7, 1, 375, 25, 73, 11, 0, 411, 238, 106},
{88, 22, 411, 11, 411, 105, 223, 222, 4, 411, 411, 2, 68, 28, 62, 99},
{151, 17, 59, 92, 59, 411, 3, 189, 14, 56, 54, 411, 411, 34, 20, 150},
{6, 411, 7, 32, 16, 10, 188, 19, 19, 24, 10, 20, 5, 7, 173, 56},
}
},
{
"PITX1_HES7_composite_CAP-SELEX_ID-1358",
16,
{
{78, 24, 142, 14, 45, 36, 0, 16, 67, 0, 34, 0, 207, 0, 23, 207},
{0, 207, 11, 207, 0, 75, 17, 35, 35, 35, 12, 21, 0, 0, 13, 1},
{87, 3, 64, 44, 207, 32, 207, 106, 74, 90, 207, 207, 22, 24, 0, 0},
{42, 15, 7, 74, 0, 207, 15, 50, 32, 82, 10, 0, 11, 207, 207, 15},
}
},
{
"FOXC1_dimeric_HT-SELEX_ID-0403",
13,
{
{2886, 1657, 1306, 752, 2886, 2886, 2886, 12, 2886, 2886, 2886, 498, 2886},
{190, 317, 98, 324, 324, 53, 8, 1057, 38, 53, 82, 2886, 156},
{622, 248, 1580, 35, 25, 32, 110, 8, 9, 52, 107, 204, 220},
{231, 663, 205, 2886, 7, 57, 7, 1829, 0, 57, 184, 969, 142},
}
},
{
"SREBF2_dimeric_HT-SELEX_ID-1414",
12,
{
{443, 930, 42, 6, 1409, 4, 433, 5, 13, 1409, 3, 299},
{268, 69, 28, 1409, 0, 1409, 416, 1409, 1409, 0, 977, 694},
{335, 479, 5, 4, 6, 7, 1409, 0, 252, 3, 17, 97},
{363, 14, 1409, 1, 17, 12, 20, 15, 65, 6, 431, 319},
}
},
{
"PAX7_FLI1_composite_CAP-SELEX_ID-2315",
17,
{
{28, 77, 14, 23, 0, 0, 128, 76, 61, 0, 128, 8, 8, 0, 48, 10, 23},
{53, 14, 128, 128, 0, 0, 1, 5, 68, 58, 17, 128, 2, 128, 19, 27, 56},
{28, 51, 25, 2, 128, 128, 0, 18, 41, 1, 18, 6, 128, 81, 11, 14, 73},
{20, 17, 5, 1, 0, 0, 0, 52, 15, 71, 18, 36, 0, 3, 51, 101, 37},
}
},
{
"TBX21_RUNX2_composite_CAP-SELEX_ID-2434",
17,
{
{40, 343, 39, 29, 117, 39, 342, 42, 271, 283, 339, 39, 3, 2, 1, 9, 226},
{18, 73, 342, 345, 104, 341, 66, 260, 26, 12, 15, 66, 14, 37, 19, 240, 34},
{41, 124, 43, 33, 313, 35, 54, 36, 39, 23, 38, 318, 347, 0, 349, 18, 59},
{251, 35, 35, 31, 103, 28, 40, 11, 13, 30, 14, 53, 4, 345, 6, 104, 30},
}
},
{
"TBX19_dimeric_HT-SELEX_ID-3696",
17,
{
{2204, 6787, 1134, 851, 7, 46, 594, 150, 7414, 3280, 3438, 1613, 65, 1818, 6113, 15, 7313},
{1441, 643, 2511, 370, 565, 10, 3605, 862, 26, 2025, 472, 804, 348, 3268, 602, 7475, 72},
{2212, 1110, 2274, 7036, 33, 7468, 284, 4351, 184, 563, 356, 1917, 28, 1995, 3027, 4, 500},
{1620, 838, 1558, 647, 7363, 15, 6224, 2890, 52, 1609, 3210, 3143, 7375, 396, 1051, 20, 3},
}
},
{
"MESP2_dimeric_HT-SELEX_ID-3150",
12,
{
{305, 2227, 1465, 18, 2227, 726, 2227, 0, 19, 0, 5, 497},
{1248, 0, 762, 2227, 0, 0, 0, 9, 5, 73, 1310, 216},
{340, 449, 68, 0, 12, 0, 0, 18, 2227, 1301, 0, 1293},
{335, 14, 0, 0, 25, 2227, 478, 2227, 1, 927, 917, 222},
}
},
{
"MSC_dimeric_HT-SELEX_ID-0816",
10,
{
{69, 69, 0, 69, 0, 0, 0, 0, 3, 0},
{0, 12, 69, 0, 12, 69, 0, 0, 10, 9},
{18, 3, 3, 0, 69, 3, 0, 69, 4, 4},
{7, 0, 1, 0, 0, 0, 69, 4, 69, 69},
}
},
{
"E2F2_dimeric_HT-SELEX_ID-3364",
11,
{
{66, 221, 210, 60, 37, 9, 252, 70, 1705, 745, 5123},
{31, 9712, 29, 9712, 92, 9712, 120, 9712, 2878, 3655, 1217},
{9712, 426, 9712, 154, 9712, 12, 9712, 567, 9712, 873, 993},
{224, 509, 3, 155, 23, 69, 149, 173, 1304, 6057, 4588},
}
},
{
"GLI3_RFX3_composite_CAP-SELEX_ID-1887",
17,
{
{39, 371, 92, 74, 552, 35, 135, 71, 495, 47, 29, 95, 93, 68, 44, 35, 508},
{93, 80, 563, 563, 51, 555, 436, 555, 55, 510, 51, 35, 172, 3, 431, 326, 76},
{368, 157, 23, 65, 65, 32, 38, 15, 139, 60, 569, 20, 4, 567, 38, 84, 138},
{71, 21, 16, 13, 31, 12, 0, 20, 41, 31, 14, 568, 536, 4, 104, 237, 127},
}
},
{
"PAX2_ELK3_composite_CAP-SELEX_ID-2273",
17,
{
{295, 671, 127, 101, 13, 16, 1058, 948, 81, 13, 1040, 67, 58, 46, 576, 124, 74},
{282, 283, 921, 1039, 21, 11, 13, 43, 782, 249, 62, 883, 31, 1053, 116, 377, 623},
{236, 346, 221, 13, 1058, 1061, 13, 13, 262, 13, 194, 54, 1061, 166, 217, 57, 414},
{250, 151, 201, 18, 12, 18, 22, 237, 109, 811, 57, 397, 30, 27, 439, 630, 186},
}
},
{
"ELK1_FOXI1_composite_CAP-SELEX_ID-0845",
12,
{
{3177, 1685, 391, 0, 60, 4751, 16561, 201, 0, 620, 974, 2649},
{345, 4134, 4751, 17, 0, 0, 495, 50, 173, 48, 358, 229},
{1574, 618, 0, 4751, 4751, 0, 17, 4751, 78, 376, 1864, 504},
{398, 207, 0, 0, 0, 32, 4751, 69, 4751, 4375, 2887, 1370},
}
},
{
"E2F4_dimeric_HT-SELEX_ID-3366",
14,
{
{4332, 3440, 2541, 946, 318, 10, 15, 9, 0, 29, 12269, 4886, 4627, 5354},
{1036, 926, 476, 489, 2176, 50, 13954, 7, 13939, 13730, 4540, 2001, 906, 2863},
{1772, 968, 3027, 1561, 13671, 13939, 2, 13950, 53, 3993, 1062, 524, 846, 2397},
{9141, 12851, 12536, 13460, 20, 0, 11, 25, 0, 577, 2504, 8279, 8792, 6866},
}
},
{
"ARNT_dimeric_HT-SELEX_ID-2761",
12,
{
{1132, 1750, 282, 20, 4569, 0, 6, 10, 0, 4569, 283, 1192},
{1042, 1157, 84, 4569, 3, 4569, 6, 32, 11, 865, 4569, 1191},
{1182, 4569, 863, 15, 10, 1, 4569, 1, 4569, 108, 1176, 1075},
{1213, 305, 4569, 3, 11, 9, 2, 4569, 13, 243, 1752, 1110},
}
},
{
"NFKB2_dimeric_HT-SELEX_ID-3687",
13,
{
{772, 15, 0, 0, 617, 2208, 1591, 328, 160, 1491, 17, 0, 375},
{478, 0, 0, 0, 0, 5, 57, 307, 1232, 717, 2208, 2208, 235},
{643, 2208, 2208, 2208, 2208, 154, 25, 1078, 11, 0, 0, 87, 811},
{315, 20, 10, 105, 196, 88, 617, 496, 976, 14, 0, 29, 787},
}
},
{
"DLX4_ELK3_composite_CAP-SELEX_ID-1592",
16,
{
{362, 5, 603, 603, 4, 27, 603, 90, 18, 28, 92, 603, 537, 115, 68, 105},
{25, 36, 21, 91, 62, 16, 1, 513, 603, 67, 110, 47, 28, 217, 159, 82},
{128, 16, 18, 136, 9, 131, 79, 99, 12, 603, 603, 29, 12, 488, 96, 139},
{89, 567, 16, 2, 603, 603, 42, 223, 27, 28, 63, 59, 66, 30, 444, 277},
}
},
{
"LMX1A_TBX4_composite_CAP-SELEX_ID-2108",
15,
{
{929, 2872, 771, 22, 20, 16, 596, 98, 215, 1550, 2872, 6, 771, 2872, 937},
{400, 177, 738, 121, 291, 8, 137, 627, 567, 1321, 7, 4, 379, 118, 579},
{768, 653, 2872, 2872, 20, 2872, 167, 577, 242, 104, 9, 2, 52, 158, 774},
{775, 500, 436, 43, 2872, 16, 2872, 2872, 2872, 128, 7, 2872, 2872, 878, 582},
}
},
{
"MAF_FLI1_composite_CAP-SELEX_ID-2133",
15,
{
{85, 149, 23, 42, 524, 524, 285, 19, 25, 179, 40, 60, 524, 103, 136},
{326, 524, 15, 15, 1, 6, 17, 122, 42, 524, 26, 15, 25, 524, 74},
{86, 40, 524, 524, 4, 1, 238, 6, 524, 38, 10, 524, 29, 145, 181},
{28, 15, 8, 24, 4, 98, 25, 524, 3, 50, 524, 126, 23, 180, 133},
}
},
{
"MYF6_dimeric_HT-SELEX_ID-0331",
10,
{
{444, 444, 0, 444, 159, 12, 11, 0, 2, 0},
{12, 18, 444, 3, 30, 353, 0, 2, 22, 159},
{70, 24, 0, 7, 256, 35, 0, 444, 0, 7},
{7, 1, 0, 0, 12, 56, 444, 0, 444, 444},
}
},
{
"GCM1_FLI1_composite_CAP-SELEX_ID-1878",
14,
{
{1592, 447, 520, 41, 31, 3326, 209, 216, 78, 108, 77, 72, 262, 1186},
{144, 2408, 3326, 32, 126, 272, 14, 1388, 3326, 39, 169, 48, 1325, 447},
{874, 918, 198, 3326, 3326, 95, 3, 3326, 144, 3326, 3326, 3326, 173, 1061},
{715, 120, 115, 100, 135, 237, 3326, 1, 674, 444, 88, 104, 2001, 633},
}
},
{
"TFCP2_tetrameric_HT-SELEX_ID-0063",
16,
{
{418, 0, 4, 125, 0, 195, 160, 83, 336, 444, 424, 20, 41, 184, 62, 173},
{0, 382, 368, 0, 0, 41, 24, 154, 68, 30, 16, 373, 319, 27, 62, 60},
{30, 11, 2, 859, 905, 4, 16, 73, 138, 86, 87, 47, 23, 790, 892, 26},
{172, 0, 98, 32, 3, 404, 486, 281, 84, 42, 108, 30, 223, 101, 51, 379},
}
},
{
"ONECUT2_POU3F1_composite_CAP-SELEX_ID-2237",
16,
{
{69, 222, 22, 28, 155, 222, 51, 87, 222, 12, 4, 19, 103, 222, 222, 22},
{27, 16, 7, 222, 20, 4, 3, 20, 3, 3, 10, 222, 8, 15, 19, 4},
{80, 58, 4, 27, 222, 3, 9, 4, 2, 8, 222, 44, 7, 27, 16, 9},
{46, 39, 222, 150, 24, 30, 222, 222, 6, 222, 22, 93, 119, 26, 17, 187},
}
},
{
"HOXB2_HOXB13_composite_CAP-SELEX_ID-0975",
14,
{
{116, 86, 261, 725, 8, 0, 725, 387, 725, 0, 725, 725, 725, 388},
{325, 286, 464, 52, 49, 725, 350, 725, 21, 0, 43, 0, 28, 247},
{196, 89, 59, 15, 20, 0, 7, 0, 377, 4, 15, 1, 0, 23},
{89, 264, 54, 61, 725, 59, 44, 166, 21, 725, 117, 9, 0, 67},
}
},
{
"GSC_ONECUT1_spacing_CAP-SELEX_ID-2654",
15,
{
{3410, 8, 10, 1556, 3410, 376, 1371, 752, 869, 424, 3410, 3410, 249, 588, 1001},
{50, 17, 3410, 119, 10, 8, 641, 1184, 1050, 151, 106, 15, 212, 3410, 3410},
{532, 4, 19, 3410, 5, 5, 1010, 781, 917, 24, 623, 54, 391, 604, 1712},
{128, 3410, 31, 104, 137, 3410, 389, 694, 574, 3410, 633, 31, 3410, 913, 1557},
}
},
{
"ATF3_TBX4_composite_CAP-SELEX_ID-1441",
10,
{
{1246, 2009, 19, 37, 14747, 351, 107, 103, 410, 4012},
{956, 333, 184, 6, 34, 14747, 16, 601, 80, 496},
{14747, 14747, 31, 14747, 341, 6123, 14747, 307, 14747, 2815},
{642, 104, 14747, 41, 716, 410, 40, 14747, 112, 14747},
}
},
{
"CREB3L1_dimeric_HT-SELEX_ID-3196",
14,
{
{383, 116, 29, 82, 35, 1375, 7, 8, 53, 454, 127, 1375, 250, 658},
{307, 431, 19, 1375, 1375, 10, 1375, 3, 154, 194, 304, 553, 1375, 214},
{398, 118, 1375, 25, 6, 6, 0, 1375, 22, 1375, 840, 860, 164, 355},
{288, 1375, 16, 9, 12, 0, 10, 0, 1375, 155, 1375, 369, 252, 148},
}
},
{
"CREM_RFX3_composite_CAP-SELEX_ID-1563",
14,
{
{68, 102, 94, 148, 255, 46, 19, 668, 5, 0, 12, 132, 668, 4},
{264, 80, 128, 53, 63, 668, 53, 0, 668, 0, 7, 668, 25, 378},
{199, 668, 167, 68, 668, 21, 28, 15, 31, 668, 75, 36, 9, 39},
{137, 69, 668, 668, 45, 286, 668, 23, 31, 0, 668, 35, 4, 247},
}
},
{
"HOXD12_ELK3_composite_CAP-SELEX_ID-2028",
17,
{
{774, 1846, 539, 331, 70, 94, 3160, 3074, 359, 31, 1130, 1204, 257, 2648, 3072, 2942, 1190},
{815, 294, 2728, 3116, 69, 57, 77, 153, 135, 396, 1797, 219, 258, 306, 327, 529, 871},
{871, 1098, 803, 92, 3172, 3177, 58, 140, 3090, 52, 368, 1951, 142, 158, 222, 259, 420},
{727, 545, 223, 62, 55, 105, 115, 300, 10, 3107, 495, 132, 3122, 1392, 428, 588, 707},
}
},
{
"FOXO6_TBX21_composite_CAP-SELEX_ID-1852",
16,
{
{84, 226, 40, 0, 2, 4, 41, 15, 226, 146, 226, 226, 226, 22, 226, 109},
{15, 13, 17, 7, 15, 0, 22, 25, 2, 27, 48, 11, 17, 226, 9, 34},
{57, 10, 226, 226, 2, 226, 11, 141, 27, 31, 11, 31, 55, 19, 17, 21},
{69, 15, 87, 0, 226, 0, 226, 44, 2, 226, 28, 25, 23, 66, 51, 61},
}
},
{
"FLI1_TCF3_composite_CAP-SELEX_ID-1099",
15,
{
{73, 16, 53, 0, 0, 209, 117, 79, 12, 209, 0, 17, 0, 33, 29},
{31, 209, 209, 0, 17, 7, 9, 0, 209, 24, 102, 146, 0, 26, 108},
{63, 54, 17, 209, 209, 0, 0, 130, 0, 0, 106, 62, 27, 209, 43},
{41, 19, 9, 0, 4, 20, 89, 5, 5, 15, 20, 7, 209, 71, 101},
}
},
{
"CEBPG_CREB3L1_composite_CAP-SELEX_ID-0827",
12,
{
{48, 155, 106, 271, 940, 0, 0, 0, 940, 940, 15, 397},
{232, 58, 940, 940, 0, 940, 0, 940, 0, 51, 417, 380},
{92, 940, 99, 184, 0, 0, 940, 1, 57, 6, 0, 100},
{569, 0, 189, 304, 0, 40, 0, 147, 0, 0, 523, 63},
}
},
{
"SMAD5_dimeric_Methyl-HT-SELEX_ID-3463",
10,
{
{63, 0, 103, 25, 11, 1127, 9, 1127, 0, 1127},
{894, 2, 19, 1127, 53, 0, 26, 167, 1127, 175},
{17, 1127, 85, 0, 12, 11, 1127, 29, 2, 948},
{233, 3, 1127, 0, 1127, 2, 7, 72, 9, 352},
}
},
{
"TEAD4_TCF3_composite_CAP-SELEX_ID-1065",
15,
{
{355, 101, 1344, 0, 75, 0, 18, 532, 109, 697, 1344, 1, 45, 129, 405},
{213, 1344, 0, 187, 724, 13, 9, 429, 159, 183, 41, 202, 163, 624, 265},
{605, 0, 0, 1344, 1344, 11, 1344, 238, 1344, 60, 79, 46, 1344, 171, 477},
{172, 49, 7, 70, 31, 1344, 27, 144, 100, 646, 30, 1344, 651, 720, 196},
}
},
{
"ETV4_FOXD2_composite_CAP-SELEX_ID-1735",
17,
{
{300, 165, 184, 40, 52, 756, 326, 24, 1, 21, 634, 175, 20, 172, 37, 515, 311},
{67, 424, 730, 27, 30, 17, 9, 1, 25, 12, 16, 26, 220, 242, 127, 17, 49},
{268, 318, 91, 748, 757, 39, 5, 767, 2, 41, 487, 424, 177, 503, 58, 32, 301},
{133, 67, 49, 53, 46, 61, 729, 0, 764, 764, 461, 712, 692, 541, 733, 248, 106},
}
},
{
"GRHL1_dimeric_HT-SELEX_ID-0061",
12,
{
{1345, 2491, 2491, 2491, 0, 371, 332, 0, 76, 127, 761, 685},
{472, 109, 3, 1, 2491, 2491, 52, 1, 4, 186, 537, 289},
{247, 409, 112, 7, 0, 51, 2491, 2491, 2, 12, 244, 655},
{427, 418, 62, 28, 0, 221, 200, 0, 2491, 2491, 2491, 862},
}
},
{
"ETV7_dimeric_HT-SELEX_ID-1388",
16,
{
{504, 692, 7, 52, 3041, 3009, 903, 87, 1202, 136, 396, 333, 55, 128, 317, 308},
{736, 1303, 39, 47, 102, 182, 323, 161, 253, 2258, 130, 89, 3070, 3064, 448, 1069},
{1457, 672, 3074, 3068, 47, 108, 2590, 146, 2508, 767, 467, 250, 167, 232, 1479, 1049},
{382, 411, 38, 22, 168, 243, 66, 2993, 147, 1105, 2931, 3020, 112, 155, 834, 653},
}
},
{
"HAND2_dimeric_HT-SELEX_ID-3156",
10,
{
{4951, 4951, 0, 4951, 4, 5, 25, 0, 23, 2096},
{1620, 689, 4951, 3, 4951, 4951, 2, 26, 3572, 262},
{379, 349, 0, 13, 6, 153, 0, 4951, 1299, 1463},
{177, 29, 0, 0, 81, 5, 4951, 0, 1379, 1130},
}
},
{
"TEAD4_HOXB13_composite_CAP-SELEX_ID-1059",
13,
{
{110, 38, 231, 231, 14, 0, 0, 231, 175, 14, 231, 231, 231},
{5, 17, 25, 2, 4, 5, 231, 58, 32, 12, 28, 19, 16},
{122, 194, 12, 0, 2, 231, 0, 24, 56, 3, 29, 16, 14},
{2, 23, 26, 3, 231, 0, 43, 58, 0, 231, 56, 4, 50},
}
},
{
"ATOH1_dimeric_HT-SELEX_ID-3125",
10,
{
{1368, 1008, 0, 1368, 0, 204, 0, 0, 93, 0},
{171, 179, 1368, 0, 0, 1368, 0, 0, 296, 943},
{466, 182, 0, 0, 1368, 0, 0, 1368, 35, 0},
{0, 0, 0, 76, 181, 0, 1368, 0, 944, 426},
}
},
{
"PITX1_EOMES_spacing_CAP-SELEX_ID-1355",
16,
{
{31, 2, 172, 0, 26, 172, 54, 15, 172, 49, 0, 0, 9, 66, 20, 104},
{5, 2, 47, 1, 15, 3, 11, 94, 67, 39, 31, 16, 14, 46, 22, 1},
{172, 172, 0, 0, 0, 16, 95, 34, 127, 123, 172, 0, 172, 91, 120, 50},
{9, 32, 27, 172, 172, 0, 12, 30, 51, 31, 0, 172, 4, 172, 52, 17},
}
},
{
"ETV5_FOXI1_composite_CAP-SELEX_ID-0902",
13,
{
{94, 75, 317, 431, 431, 0, 431, 12, 12, 431, 280, 53, 46},
{34, 50, 113, 15, 0, 431, 165, 46, 2, 1, 22, 6, 115},
{431, 105, 8, 17, 77, 24, 15, 431, 431, 18, 17, 378, 70},
{0, 431, 5, 2, 4, 48, 0, 0, 40, 15, 151, 0, 199},
}
},
{
"TFEC_ETV5_composite_CAP-SELEX_ID-2485",
17,
{
{67, 1, 382, 19, 72, 3, 4, 404, 18, 105, 37, 39, 385, 244, 223, 59, 62},
{67, 405, 30, 406, 39, 12, 12, 7, 385, 369, 70, 57, 80, 41, 135, 220, 115},
{1, 6, 104, 19, 392, 27, 405, 45, 31, 49, 406, 402, 69, 70, 247, 65, 176},
{270, 3, 99, 94, 5, 406, 12, 15, 79, 2, 32, 16, 17, 162, 50, 285, 52},
}
},
{
"MAFG_TBX21_composite_CAP-SELEX_ID-2150",
15,
{
{221, 90, 51, 170, 86, 283, 1096, 107, 5, 0, 6, 159, 18, 1006, 454},
{130, 386, 78, 1096, 94, 13, 11, 530, 109, 35, 0, 59, 337, 24, 202},
{296, 56, 1096, 44, 76, 1096, 18, 1096, 1096, 0, 1096, 238, 366, 89, 155},
{449, 1096, 47, 73, 1096, 308, 15, 198, 88, 1096, 3, 1096, 374, 42, 285},
}
},
{
"HOXB2_ETV7_spacing_CAP-SELEX_ID-1342",
17,
{
{80, 45, 122, 3, 0, 226, 226, 48, 39, 108, 76, 70, 53, 0, 111, 226, 7},
{49, 149, 226, 0, 0, 34, 49, 3, 33, 0, 46, 26, 50, 62, 115, 24, 0},
{85, 77, 49, 226, 226, 0, 0, 178, 0, 100, 72, 132, 113, 16, 0, 138, 9},
{13, 9, 13, 7, 12, 7, 7, 0, 167, 32, 31, 0, 10, 152, 23, 29, 226},
}
},
{
"HES6_dimeric_HT-SELEX_ID-3106",
10,
{
{12, 16, 17, 439, 2, 10, 0, 0, 33, 79},
{39, 35, 439, 0, 439, 12, 7, 0, 21, 152},
{439, 439, 19, 9, 9, 439, 29, 439, 0, 0},
{43, 13, 15, 11, 16, 0, 439, 0, 439, 209},
}
},
{
"BACH1_dimeric_HT-SELEX_ID-1383",
9,
{
{32322, 7, 0, 32322, 551, 534, 2834, 32322, 4970},
{1482, 25, 13, 38, 32322, 31, 32322, 39, 8737},
{6187, 25, 32322, 24, 0, 3303, 52, 50, 2962},
{1048, 32322, 811, 14, 517, 32322, 18, 17, 32322},
}
},
{
"POU2F2_SOX11_composite_CAP-SELEX_ID-2352",
13,
{
{2057, 4377, 445, 4377, 4377, 292, 127, 61, 4377, 4377, 4377, 232, 901},
{768, 16, 4377, 336, 0, 55, 5, 4377, 145, 539, 21, 110, 381},
{949, 173, 120, 157, 5, 24, 4377, 230, 43, 121, 86, 105, 1830},
{602, 622, 1088, 1229, 0, 4377, 362, 276, 489, 2431, 828, 4377, 1264},
}
},
{
"HOXB2_RFX5_composite_CAP-SELEX_ID-1231",
16,
{
{114, 1129, 1129, 46, 43, 790, 175, 148, 319, 117, 526, 197, 69, 1129, 1129, 0},
{21, 19, 0, 122, 144, 163, 544, 584, 358, 254, 163, 21, 1129, 20, 35, 1129},
{3, 182, 12, 40, 562, 339, 246, 255, 259, 120, 423, 1129, 29, 86, 35, 17},
{1129, 80, 0, 1129, 567, 149, 164, 142, 194, 638, 17, 20, 396, 61, 22, 52},
}
},
{
"MLX_ERG_composite_CAP-SELEX_ID-2168",
14,
{
{201, 429, 15, 24, 1164, 1164, 757, 23, 1164, 49, 204, 99, 54, 336},
{663, 1164, 13, 8, 18, 75, 106, 1164, 47, 1164, 55, 140, 56, 381},
{257, 79, 1164, 1164, 17, 23, 408, 44, 202, 69, 1164, 62, 1164, 216},
{43, 33, 10, 34, 32, 453, 28, 151, 59, 107, 20, 1164, 191, 232},
}
},
{
"NHLH1_dimeric_HT-SELEX_ID-0336",
10,
{
{30, 34, 4, 189, 0, 5, 4, 2, 0, 32},
{189, 36, 189, 1, 38, 189, 0, 0, 189, 98},
{14, 189, 0, 3, 189, 1, 0, 189, 0, 189},
{11, 12, 0, 0, 19, 1, 189, 0, 0, 67},
}
},
{
"SREBF2_dimeric_HT-SELEX_ID-3116",
10,
{
{2281, 57, 11, 2281, 6, 487, 30, 0, 2281, 1},
{372, 186, 2281, 0, 2281, 446, 2281, 2281, 2, 1525},
{784, 12, 44, 55, 35, 2281, 10, 444, 10, 29},
{24, 2281, 0, 11, 63, 43, 50, 81, 6, 756},
}
},
{
"E2F8_dimeric_HT-SELEX_ID-3367",
14,
{
{442, 637, 135, 139, 73, 1, 0, 9, 2, 18, 1549, 1549, 1549, 827},
{360, 615, 449, 138, 1549, 1549, 1549, 1, 1549, 1549, 111, 447, 595, 167},
{277, 542, 96, 18, 79, 263, 0, 1549, 28, 332, 80, 169, 245, 74},
{470, 1549, 1549, 1549, 7, 0, 1, 6, 4, 80, 116, 331, 509, 481},
}
},
{
"PROP1_dimeric_Methyl-HT-SELEX_ID-3018",
11,
{
{230, 3312, 3312, 229, 640, 2038, 386, 2481, 10, 0, 3312},
{124, 0, 0, 1199, 1115, 213, 3312, 0, 0, 0, 0},
{0, 16, 7, 6, 806, 2876, 269, 3312, 0, 0, 0},
{3312, 46, 14, 2113, 750, 3312, 312, 0, 3312, 3312, 159},
}
},
{
"PITX2_TEAD4_spacing_CAP-SELEX_ID-2738",
13,
{
{142, 53, 323, 3, 9, 323, 323, 153, 323, 5, 144, 25, 29},
{23, 53, 90, 3, 32, 3, 6, 323, 8, 5, 15, 323, 323},
{323, 323, 1, 0, 2, 2, 29, 33, 23, 11, 49, 46, 14},
{40, 31, 12, 323, 323, 14, 36, 8, 7, 323, 323, 45, 138},
}
},
{
"FOXJ2_HOXB13_composite_CAP-SELEX_ID-1102",
14,
{
{311, 0, 763, 763, 763, 16, 399, 296, 763, 0, 565, 763, 763, 763},
{71, 139, 184, 132, 33, 763, 130, 175, 13, 24, 22, 2, 28, 224},
{453, 126, 33, 46, 145, 42, 67, 0, 245, 134, 0, 0, 0, 153},
{68, 763, 12, 64, 0, 0, 364, 296, 19, 763, 198, 0, 18, 169},
}
},
{
"TFAP4_MAX_spacing_CAP-SELEX_ID-1301",
17,
{
{3441, 190, 12662, 209, 1632, 91, 0, 4219, 1490, 3783, 3446, 3151, 3926, 2271, 207, 12662, 160},
{2173, 12662, 196, 3059, 12662, 183, 141, 2252, 3513, 3241, 2190, 2689, 3302, 2706, 12662, 88, 12662},
{3313, 78, 411, 12662, 2462, 324, 12662, 2988, 3355, 2534, 4176, 3968, 2929, 5185, 0, 417, 437},
{3735, 111, 655, 1125, 40, 12662, 213, 3203, 4304, 3103, 2849, 2855, 2505, 2500, 49, 38, 487},
}
},
{
"CREB1_FLI1_composite_CAP-SELEX_ID-1535",
17,
{
{496, 1298, 373, 371, 16, 18, 1492, 1411, 799, 65, 1259, 155, 175, 150, 501, 1464, 129},
{293, 212, 1309, 1411, 7, 7, 8, 42, 125, 665, 270, 1455, 78, 184, 1372, 145, 566},
{383, 496, 334, 32, 1492, 1489, 18, 22, 658, 120, 1228, 101, 1469, 107, 213, 187, 212},
{321, 366, 113, 19, 22, 25, 25, 443, 46, 1342, 246, 169, 120, 1469, 199, 171, 587},
}
},
{
"GCM1_SPDEF_composite_CAP-SELEX_ID-0951",
17,
{
{229, 43, 130, 190, 40, 1, 11, 21, 0, 16, 514, 102, 94, 29, 105, 138, 46},
{56, 35, 30, 228, 16, 9, 0, 504, 5, 0, 8, 156, 58, 137, 182, 46, 226},
{264, 99, 375, 206, 285, 521, 513, 7, 512, 513, 0, 40, 274, 132, 145, 250, 158},
{29, 477, 14, 37, 218, 5, 7, 12, 12, 20, 39, 219, 91, 220, 86, 83, 87},
}
},
{
"HOXC11_TBX20_composite_CAP-SELEX_ID-1999",
15,
{
{947, 2120, 460, 279, 203, 275, 111, 2, 1483, 2120, 12, 188, 2120, 119, 194},
{334, 434, 634, 581, 279, 42, 8, 0, 0, 0, 2120, 7, 5, 1009, 827},
{277, 700, 662, 2120, 77, 2120, 51, 4, 54, 26, 25, 2120, 87, 535, 807},
{561, 720, 364, 313, 2120, 406, 2120, 2120, 2120, 13, 830, 31, 20, 1111, 292},
}
},
{
"TGIF2_ELK3_composite_CAP-SELEX_ID-2487",
15,
{
{249, 973, 368, 539, 7, 10, 1355, 1355, 545, 37, 140, 1355, 47, 1355, 166},
{382, 120, 1355, 816, 55, 5, 50, 56, 227, 73, 67, 167, 1355, 51, 206},
{573, 382, 439, 28, 1355, 1355, 5, 11, 1355, 27, 1355, 254, 61, 509, 595},
{151, 148, 168, 8, 10, 24, 9, 216, 101, 1355, 68, 833, 73, 150, 388},
}
},
{
"LBX2_TBX4_composite_CAP-SELEX_ID-2097",
15,
{
{1034, 528, 3821, 3821, 412, 3464, 3821, 165, 29, 42, 37, 607, 144, 2549, 959},
{813, 722, 134, 199, 3821, 165, 4, 130, 31, 153, 58, 583, 1244, 162, 741},
{699, 275, 461, 186, 604, 3821, 36, 3821, 3821, 23, 3821, 138, 1288, 1272, 1031},
{1275, 3821, 439, 95, 3675, 1081, 44, 134, 5, 3821, 26, 2493, 1145, 412, 1091},
}
},
{
"TEAD4_SPDEF_composite_CAP-SELEX_ID-1062",
13,
{
{240, 14, 777, 777, 0, 0, 47, 12, 14, 777, 174, 346, 142},
{18, 212, 174, 4, 106, 61, 777, 20, 48, 29, 307, 150, 225},
{537, 777, 5, 0, 6, 777, 6, 777, 777, 24, 47, 431, 64},
{79, 15, 226, 10, 777, 17, 36, 16, 24, 113, 603, 112, 777},
}
},
{
"MYBL1_ONECUT2_composite_CAP-SELEX_ID-1135",
15,
{
{59, 636, 636, 37, 21, 94, 100, 88, 636, 42, 21, 35, 636, 51, 27},
{274, 0, 19, 636, 95, 74, 117, 53, 62, 63, 451, 86, 22, 136, 289},
{84, 0, 15, 0, 636, 636, 38, 23, 26, 107, 34, 636, 33, 59, 117},
{219, 36, 0, 26, 30, 151, 380, 472, 0, 636, 185, 78, 48, 389, 203},
}
},
{
"FLI1_FOXO1_composite_CAP-SELEX_ID-1791",
13,
{
{36, 55, 0, 0, 311, 311, 311, 93, 311, 311, 0, 311, 111},
{206, 255, 16, 16, 0, 8, 13, 94, 16, 18, 212, 31, 93},
{52, 12, 311, 311, 6, 1, 50, 0, 63, 37, 9, 27, 34},
{16, 4, 0, 16, 17, 8, 0, 311, 25, 24, 99, 27, 72},
}
},
{
"GCM2_PITX1_composite_CAP-SELEX_ID-0962",
14,
{
{4134, 766, 2033, 3425, 1538, 0, 7, 588, 53, 6672, 0, 670, 6672, 1756},
{1557, 996, 719, 6672, 17, 0, 12, 3401, 74, 1562, 146, 585, 205, 1037},
{2538, 646, 4639, 1641, 6672, 6672, 6672, 3271, 6672, 149, 44, 133, 523, 2372},
{702, 6672, 18, 2618, 740, 0, 23, 766, 250, 128, 6672, 6672, 1556, 1507},
}
},
{
"ELK1_EOMES_composite_CAP-SELEX_ID-0840",
13,
{
{1266, 2443, 5841, 693, 9374, 455, 1022, 19, 0, 9374, 9374, 2594, 938},
{2514, 4353, 875, 9374, 135, 9374, 9374, 0, 12, 27, 306, 2124, 2544},
{1422, 1780, 3533, 768, 3140, 780, 47, 9374, 9374, 5, 20, 9374, 1610},
{9374, 798, 1433, 552, 152, 98, 12, 8, 45, 106, 2233, 380, 4281},
}
},
{
"ETV7_TBX21_spacing_CAP-SELEX_ID-1329",
17,
{
{146, 21, 127, 0, 0, 394, 394, 228, 66, 121, 119, 190, 101, 77, 11, 150, 394},
{147, 296, 394, 0, 0, 3, 13, 47, 200, 101, 96, 74, 123, 71, 33, 394, 15},
{79, 98, 28, 394, 394, 1, 0, 166, 12, 118, 145, 47, 56, 68, 9, 111, 136},
{22, 11, 15, 1, 0, 3, 0, 1, 115, 54, 34, 83, 114, 178, 394, 17, 35},
}
},
{
"TCF12_FOXD3_composite_CAP-SELEX_ID-2450",
15,
{
{56, 2, 217, 6, 6, 1, 105, 92, 217, 217, 30, 217, 217, 8, 123},
{75, 217, 7, 217, 217, 5, 0, 52, 90, 121, 79, 26, 15, 217, 28},
{59, 2, 2, 110, 16, 0, 217, 14, 54, 14, 2, 10, 26, 5, 27},
{27, 2, 5, 11, 6, 217, 6, 60, 16, 43, 138, 6, 11, 46, 38},
}
},
{
"GCM1_FOXO1_composite_CAP-SELEX_ID-0945",
14,
{
{23, 42, 44, 127, 127, 0, 127, 70, 6, 0, 1, 5, 74, 11},
{5, 10, 83, 15, 2, 2, 2, 56, 7, 2, 1, 42, 12, 23},
{104, 25, 9, 16, 12, 4, 33, 23, 127, 127, 127, 4, 53, 61},
{5, 127, 8, 2, 2, 127, 0, 11, 20, 0, 0, 85, 13, 31},
}
},
{
"HOXC11_TBX4_composite_CAP-SELEX_ID-2007",
16,
{
{629, 228, 124, 1436, 3033, 33, 109, 3033, 41, 157, 110, 238, 539, 256, 1637, 556},
{251, 59, 28, 52, 32, 2163, 19, 4, 680, 601, 293, 145, 564, 884, 285, 640},
{875, 331, 27, 127, 73, 31, 3033, 346, 1630, 3033, 131, 3033, 435, 1066, 1396, 1190},
{1278, 3033, 3033, 3033, 20, 870, 321, 45, 724, 184, 3033, 165, 1495, 827, 500, 647},
}
},
{
"DMRT3_dimeric_HT-SELEX_ID-3357",
13,
{
{5939, 7611, 7181, 1798, 1055, 7, 5546, 954, 10433, 0, 10433, 3459, 1671},
{1152, 813, 421, 710, 2201, 4, 1687, 233, 12, 10433, 63, 670, 1803},
{1752, 1399, 803, 310, 1682, 10433, 0, 10, 23, 3, 40, 667, 1331},
{1590, 2822, 3252, 10433, 10433, 0, 3201, 10433, 14, 24, 2064, 10433, 10433},
}
},
{
"GATA4_TBX21_composite_CAP-SELEX_ID-1860",
15,
{
{91, 282, 21, 4, 1, 0, 7, 89, 282, 153, 282, 57, 282, 282, 25},
{48, 5, 18, 0, 6, 0, 55, 61, 2, 44, 1, 17, 15, 47, 80},
{42, 41, 282, 282, 2, 282, 29, 282, 20, 282, 29, 12, 28, 106, 126},
{101, 377, 47, 3, 282, 0, 282, 344, 3, 71, 57, 282, 148, 24, 51},
}
},
{
"HOXD12_TBX21_composite_CAP-SELEX_ID-1000",
14,
{
{156, 600, 794, 0, 1686, 78, 502, 7, 270, 1215, 20, 1259, 1686, 1686},
{524, 428, 87, 1686, 56, 1686, 965, 43, 1686, 16, 14, 9, 7, 684},
{213, 476, 892, 0, 125, 200, 721, 8, 3, 1686, 18, 0, 14, 326},
{1163, 182, 252, 196, 17, 0, 84, 1686, 280, 95, 1686, 427, 121, 953},
}
},
{
"HOXA10_PAX2_composite_CAP-SELEX_ID-1923",
17,
{
{463, 1772, 483, 7571, 221, 718, 247, 2336, 506, 936, 7457, 794, 1186, 7341, 7034, 1218, 316},
{230, 1026, 6868, 562, 7154, 135, 5132, 1576, 3144, 6343, 104, 1214, 670, 101, 1729, 2626, 4308},
{7111, 288, 159, 347, 43, 7411, 2401, 1648, 61, 1733, 1380, 886, 218, 2379, 1364, 1358, 266},
{1598, 7058, 3290, 251, 1756, 43, 142, 2135, 4338, 553, 27, 7401, 7146, 502, 75, 2493, 3240},
}
},
{
"OTX1_ELF1_composite_CAP-SELEX_ID-2241",
16,
{
{17, 51, 22, 5, 17, 0, 3, 51, 51, 4, 2, 51, 5, 13, 51, 9},
{10, 4, 28, 36, 33, 5, 0, 4, 0, 0, 1, 7, 3, 8, 5, 9},
{10, 15, 10, 15, 1, 51, 51, 1, 0, 51, 30, 13, 3, 5, 13, 17},
{14, 10, 22, 4, 1, 0, 2, 3, 2, 0, 21, 6, 51, 51, 1, 16},
}
},
{
"TEAD4_HOXA13_composite_CAP-SELEX_ID-1054",
13,
{
{89, 30, 176, 154, 0, 667, 667, 667, 59, 381, 112, 98, 258},
{667, 142, 667, 5, 12, 7, 33, 15, 66, 20, 667, 667, 82},
{168, 27, 11, 512, 9, 5, 2, 0, 9, 64, 113, 55, 193},
{12, 524, 165, 8, 667, 14, 0, 1, 667, 286, 46, 175, 133},
}
},
{
"TEAD4_FOXI1_spacing_CAP-SELEX_ID-1373",
14,
{
{26, 0, 81, 134, 3, 4, 11, 32, 43, 67, 134, 134, 7, 134},
{7, 24, 0, 0, 0, 1, 74, 19, 29, 67, 64, 10, 134, 18},
{134, 134, 0, 4, 0, 134, 2, 134, 29, 0, 1, 19, 0, 42},
{5, 5, 53, 3, 134, 18, 60, 11, 134, 0, 33, 18, 35, 21},
}
},
{
"TCF12_FLI1_composite_CAP-SELEX_ID-2446",
14,
{
{995, 2383, 38, 34, 4060, 2115, 1662, 32, 4060, 130, 525, 248, 199, 569},
{1654, 4060, 44, 40, 57, 698, 319, 4060, 29, 4060, 4060, 236, 95, 1383},
{1101, 574, 4060, 4060, 34, 50, 2398, 37, 83, 1570, 793, 628, 4060, 957},
{310, 156, 33, 74, 102, 1945, 140, 496, 36, 1092, 120, 4060, 861, 1151},
}
},
{
"POU4F3_TBX21_composite_CAP-SELEX_ID-2379",
17,
{
{560, 1574, 374, 32, 19, 46, 51, 88, 1574, 1574, 491, 1305, 1574, 472, 231, 384, 1574},
{218, 176, 463, 111, 157, 14, 102, 250, 69, 417, 88, 236, 23, 46, 74, 458, 83},
{435, 611, 1574, 1574, 5, 1574, 23, 819, 42, 56, 83, 245, 88, 278, 750, 273, 116},
{361, 375, 555, 116, 1574, 19, 1574, 417, 51, 583, 1574, 1574, 319, 1574, 1574, 458, 87},
}
},
{
"TBX3_IRF7_composite_CAP-SELEX_ID-2440",
14,
{
{52, 31, 348, 348, 348, 56, 0, 156, 348, 8, 348, 3, 106, 49},
{196, 25, 16, 15, 26, 152, 25, 42, 28, 348, 2, 348, 348, 135},
{22, 348, 17, 16, 8, 196, 3, 103, 88, 0, 47, 13, 131, 19},
{152, 16, 8, 18, 81, 30, 348, 48, 70, 0, 0, 0, 109, 348},
}
},
{
"ELK1_FOXI1_composite_CAP-SELEX_ID-0846",
14,
{
{426, 233, 88, 193, 239, 648, 0, 9, 54, 1152, 778, 135, 47, 196},
{110, 51, 492, 103, 35, 504, 1152, 8, 0, 31, 0, 1, 312, 107},
{55, 1152, 123, 145, 575, 139, 23, 1152, 1152, 8, 0, 1017, 45, 462},
{727, 111, 1152, 1152, 578, 0, 67, 1, 123, 97, 374, 12, 1152, 388},
}
},
{
"ERF_EOMES_composite_CAP-SELEX_ID-0862",
15,
{
{301, 158, 40, 315, 356, 2, 360, 23, 159, 0, 6, 367, 337, 259, 26},
{177, 87, 56, 332, 9, 367, 17, 355, 366, 0, 2, 8, 58, 65, 349},
{129, 71, 36, 170, 191, 1, 105, 54, 0, 367, 368, 23, 0, 539, 179},
{327, 51, 369, 134, 71, 3, 27, 0, 0, 0, 0, 0, 202, 86, 315},
}
},
{
"FOXJ2_PITX1_composite_CAP-SELEX_ID-1105",
12,
{
{48, 189, 189, 189, 23, 189, 26, 41, 189, 0, 4, 189},
{23, 3, 0, 3, 189, 29, 0, 7, 24, 0, 19, 16},
{0, 0, 8, 12, 6, 16, 189, 189, 9, 0, 2, 12},
{189, 58, 28, 28, 63, 60, 47, 0, 0, 189, 189, 11},
}
},
{
"BHLHB3_dimeric_HT-SELEX_ID-0312",
10,
{
{4564, 1300, 43, 20724, 0, 130, 199, 0, 10558, 2833},
{6627, 342, 20724, 156, 20724, 36, 279, 30, 10166, 11473},
{6855, 10753, 0, 86, 7, 20724, 86, 20724, 84, 2682},
{2678, 9971, 0, 109, 41, 0, 20724, 51, 417, 3736},
}
},
{
"TFAP4_TBX21_composite_CAP-SELEX_ID-2478",
14,
{
{148, 438, 53, 19, 13, 24, 71, 1, 438, 28, 68, 28, 13, 90},
{49, 39, 63, 31, 47, 6, 45, 438, 0, 53, 438, 20, 12, 35},
{162, 216, 438, 438, 21, 438, 26, 42, 15, 438, 182, 21, 438, 190},
{79, 80, 68, 25, 438, 5, 438, 24, 3, 54, 16, 438, 13, 124},
}
},
{
"EVX2_PAX2_composite_CAP-SELEX_ID-1769",
16,
{
{138, 60, 331, 77, 1095, 45, 180, 41, 296, 46, 267, 1095, 81, 14, 1095, 347},
{579, 44, 226, 1095, 18, 1095, 30, 764, 417, 311, 1095, 0, 122, 122, 11, 375},
{239, 1095, 30, 33, 54, 22, 1095, 331, 196, 8, 337, 156, 128, 16, 321, 356},
{138, 421, 1095, 423, 29, 294, 11, 24, 185, 784, 68, 1, 1095, 1095, 85, 17},
}
},
{
"CREB3L1_dimeric_HT-SELEX_ID-3200",
13,
{
{73, 21, 21, 0, 337, 0, 15, 25, 186, 95, 337, 20, 164},
{185, 0, 337, 337, 0, 337, 0, 94, 122, 191, 144, 337, 132},
{31, 337, 3, 4, 0, 1, 337, 0, 337, 279, 340, 71, 173},
{337, 23, 0, 0, 2, 0, 0, 337, 41, 337, 123, 67, 47},
}
},
{
"TEAD4_ELK1_composite_CAP-SELEX_ID-1045",
13,
{
{1554, 1255, 2699, 139, 1692, 171, 1, 118, 108, 2699, 1756, 846, 115},
{201, 1445, 223, 68, 21, 2699, 2699, 103, 218, 93, 412, 481, 303},
{1145, 200, 174, 91, 56, 48, 18, 2699, 2699, 122, 76, 1853, 203},
{308, 70, 149, 2699, 1007, 38, 0, 87, 162, 89, 943, 303, 2079},
}
},
{
"FIGLA_ETV1_composite_CAP-SELEX_ID-1780",
16,
{
{95, 21, 351, 13, 28, 8, 23, 53, 83, 13, 9, 351, 236, 76, 25, 79},
{83, 351, 43, 177, 125, 9, 4, 116, 351, 9, 14, 13, 20, 30, 120, 56},
{115, 15, 35, 351, 351, 16, 351, 149, 39, 351, 351, 23, 20, 275, 46, 139},
{57, 10, 16, 40, 14, 351, 25, 33, 36, 6, 17, 15, 115, 14, 231, 77},
}
},
{
"ERF_FOXO1_composite_CAP-SELEX_ID-0868",
14,
{
{156, 173, 207, 347, 347, 11, 347, 9, 15, 347, 347, 120, 54, 43},
{16, 38, 140, 0, 12, 347, 101, 11, 0, 55, 10, 13, 85, 112},
{191, 69, 37, 68, 20, 0, 26, 347, 347, 0, 18, 227, 99, 157},
{0, 347, 19, 73, 0, 0, 0, 0, 24, 16, 66, 0, 110, 35},
}
},
{
"HOXB2_PITX1_spacing_CAP-SELEX_ID-1128",
14,
{
{29, 155, 155, 0, 0, 155, 30, 31, 2, 0, 155, 0, 6, 155},
{2, 46, 24, 35, 0, 40, 46, 4, 19, 0, 7, 17, 8, 1},
{0, 48, 4, 35, 71, 5, 34, 99, 155, 155, 12, 6, 17, 1},
{155, 10, 12, 155, 84, 31, 45, 22, 15, 17, 19, 155, 155, 24},
}
},
{
"MYCL2_dimeric_HT-SELEX_ID-1402",
8,
{
{5044, 0, 31224, 0, 0, 0, 0, 0},
{9380, 31224, 0, 31224, 0, 97, 0, 21336},
{21844, 0, 122, 0, 31224, 0, 31224, 9888},
{0, 0, 0, 0, 0, 31224, 0, 5511},
}
},
{
"HOXC11_MEF2C_composite_CAP-SELEX_ID-1992",
14,
{
{11, 0, 42, 25, 53, 7, 13, 53, 6, 0, 53, 53, 53, 11},
{53, 32, 4, 7, 0, 0, 5, 4, 1, 1, 5, 6, 4, 53},
{3, 0, 2, 6, 1, 0, 1, 4, 53, 53, 3, 6, 4, 16},
{4, 21, 11, 28, 13, 53, 53, 24, 0, 1, 19, 3, 9, 5},
}
},
{
"FOXO3_unknown_HT-SELEX_ID-3371",
11,
{
{373, 388, 63, 150, 52, 1, 1292, 1, 1292, 108, 316},
{263, 381, 1292, 1292, 1292, 1292, 0, 1292, 12, 1292, 295},
{149, 192, 61, 7, 0, 0, 25, 0, 17, 40, 498},
{507, 1292, 47, 23, 21, 42, 33, 18, 0, 122, 184},
}
},
{
"FOXB1_ONECUT1_composite_CAP-SELEX_ID-1812",
16,
{
{7646, 827, 659, 2442, 7853, 445, 2033, 4657, 3323, 1757, 379, 7457, 7237, 7797, 118, 7836},
{399, 496, 7814, 423, 495, 536, 477, 638, 669, 1036, 3206, 2818, 1348, 233, 5405, 295},
{1062, 313, 486, 7463, 441, 164, 97, 2124, 1257, 4597, 106, 561, 417, 577, 374, 311},
{444, 7860, 1073, 548, 662, 7874, 5358, 546, 2715, 576, 4702, 815, 953, 762, 7673, 731},
}
},
{
"ETV5_HOXB13_composite_CAP-SELEX_ID-1094",
15,
{
{1092, 377, 305, 0, 1, 2481, 1417, 474, 103, 834, 789, 365, 1576, 2481, 2481},
{197, 954, 2481, 0, 0, 2, 135, 50, 655, 751, 117, 120, 111, 229, 737},
{849, 971, 124, 2481, 2481, 0, 6, 2481, 9, 370, 1385, 429, 209, 277, 544},
{343, 179, 0, 0, 97, 128, 923, 0, 1714, 525, 190, 2481, 905, 423, 547},
}
},
{
"NFAT5_dimeric_Methyl-HT-SELEX_ID-3667",
13,
{
{2237, 234, 3, 0, 4179, 4179, 4179, 1711, 771, 649, 4179, 5, 1025},
{303, 2109, 0, 40, 76, 48, 202, 643, 670, 1527, 409, 4179, 1040},
{1364, 116, 4179, 4179, 30, 51, 568, 1096, 1463, 84, 51, 72, 1366},
{275, 2070, 0, 9, 73, 19, 1136, 729, 1275, 4179, 181, 22, 748},
}
},
{
"MSX1_ELF5_composite_CAP-SELEX_ID-2181",
14,
{
{200, 263, 15, 5, 426, 426, 76, 1, 426, 426, 27, 100, 426, 108},
{134, 163, 4, 24, 18, 23, 31, 149, 74, 18, 16, 53, 33, 92},
{89, 35, 426, 426, 5, 29, 426, 9, 45, 47, 15, 21, 125, 112},
{3, 13, 19, 15, 12, 35, 22, 426, 27, 9, 426, 426, 57, 114},
}
},
{
"E2F2_dimeric_HT-SELEX_ID-3363",
16,
{
{1371, 1926, 1329, 1251, 1129, 282, 2, 20, 17, 3, 348, 4319, 1764, 1645, 2183, 726},
{681, 316, 528, 314, 163, 1370, 32, 4669, 0, 4645, 4434, 1192, 579, 516, 1016, 1710},
{1951, 811, 1082, 876, 927, 4565, 4653, 0, 4673, 26, 1102, 271, 118, 528, 575, 803},
{671, 2567, 3641, 3872, 4386, 33, 1, 0, 4, 1, 229, 1123, 2759, 2678, 2187, 1435},
}
},
{
"POU2F1_TBX21_composite_CAP-SELEX_ID-1036",
17,
{
{1993, 196, 85, 92, 741, 1451, 2578, 1214, 3541, 5018, 11, 5116, 42, 96, 1472, 999, 1902},
{1343, 1367, 1494, 37, 1705, 808, 251, 634, 1575, 42, 2, 11, 80, 82, 2306, 1057, 1293},
{470, 4480, 237, 5091, 933, 1312, 1674, 2144, 21, 52, 118, 96, 0, 1542, 477, 514, 92},
{1311, 1668, 4814, 252, 1737, 1546, 615, 1125, 353, 382, 5116, 71, 5041, 3575, 862, 2547, 1830},
}
},
{
"ZBTB7A_FLI1_composite_CAP-SELEX_ID-2554",
16,
{
{114, 112, 397, 38, 33, 54, 92, 12, 136, 5, 2, 0, 9, 12, 66, 76},
{186, 171, 226, 397, 397, 397, 212, 397, 6, 7, 397, 397, 37, 116, 196, 157},
{67, 397, 54, 35, 34, 28, 23, 17, 20, 2, 0, 2, 397, 213, 20, 82},
{31, 139, 80, 32, 21, 32, 70, 153, 397, 397, 2, 1, 131, 57, 201, 83},
}
},
{
"ELF4_POU2F2_composite_CAP-SELEX_ID-1669",
15,
{
{60, 159, 30, 29, 237, 74, 237, 2, 9, 12, 140, 237, 237, 33, 34},
{71, 237, 24, 31, 12, 15, 1, 10, 8, 237, 1, 7, 3, 18, 55},
{78, 68, 237, 237, 14, 1, 15, 3, 237, 40, 7, 24, 9, 15, 54},
{29, 42, 23, 24, 33, 163, 7, 237, 15, 59, 98, 25, 16, 237, 95},
}
},
{
"TEAD4_HOXB13_composite_CAP-SELEX_ID-1056",
13,
{
{162, 55, 68, 95, 9, 334, 334, 334, 334, 19, 9, 10, 72},
{334, 90, 334, 4, 0, 8, 0, 4, 19, 53, 25, 233, 71},
{146, 33, 16, 334, 1, 58, 0, 0, 0, 14, 334, 14, 154},
{2, 334, 220, 0, 334, 85, 46, 25, 0, 334, 37, 101, 38},
}
},
{
"EOMES_IRF8_composite_CAP-SELEX_ID-1705",
16,
{
{53, 5, 18, 276, 276, 276, 6, 20, 276, 276, 8, 276, 41, 100, 70, 50},
{149, 193, 1, 9, 1, 10, 276, 79, 143, 107, 276, 18, 276, 276, 120, 98},
{51, 1, 276, 4, 3, 1, 74, 0, 104, 87, 9, 87, 41, 117, 32, 52},
{23, 83, 1, 0, 43, 36, 11, 276, 59, 58, 7, 15, 24, 143, 156, 77},
}
},
{
"HOXC11_TBX20_composite_CAP-SELEX_ID-2001",
16,
{
{757, 496, 147, 3017, 3930, 47, 205, 3930, 113, 451, 128, 428, 1558, 513, 3015, 1034},
{192, 64, 21, 33, 37, 2535, 13, 17, 1338, 1936, 652, 168, 2015, 981, 299, 630},
{1743, 120, 14, 110, 45, 56, 3562, 754, 920, 3930, 87, 3930, 669, 904, 915, 1117},
{1238, 3930, 3930, 3930, 63, 1395, 368, 152, 1558, 569, 3930, 271, 3930, 1532, 540, 1149},
}
},
{
"ATF3_FOXA1_composite_CAP-SELEX_ID-1435",
17,
{
{179, 1, 14, 346, 0, 72, 20, 180, 308, 66, 29, 346, 346, 346, 20, 346, 102},
{29, 11, 37, 7, 346, 20, 25, 132, 1, 54, 241, 95, 166, 61, 198, 62, 60},
{132, 0, 346, 5, 10, 346, 0, 23, 10, 166, 20, 53, 59, 121, 24, 69, 48},
{7, 346, 121, 5, 67, 37, 303, 11, 27, 61, 106, 76, 79, 81, 148, 55, 137},
}
},
{
"MEIS1_ELF1_composite_CAP-SELEX_ID-1004",
12,
{
{1581, 441, 348, 2046, 135, 54, 0, 4995, 4995, 1200, 1183, 1366},
{1582, 513, 381, 4995, 4995, 1, 0, 27, 98, 1074, 2365, 1060},
{1251, 179, 4995, 165, 7, 4995, 4995, 0, 12, 4995, 838, 1503},
{581, 4995, 152, 797, 4, 3, 0, 100, 403, 154, 4995, 1066},
}
},
{
"DMRTC2_dimeric_HT-SELEX_ID-3359",
10,
{
{523, 1686, 1686, 60, 0, 1686, 15, 1686, 28, 1686},
{363, 61, 65, 1686, 0, 268, 0, 0, 1686, 253},
{1162, 138, 14, 50, 1686, 0, 0, 0, 0, 192},
{252, 162, 196, 1290, 0, 602, 1686, 0, 0, 29},
}
},
{
"CREB3L4_ELK3_composite_CAP-SELEX_ID-1545",
16,
{
{80, 266, 23, 36, 24, 34, 84, 35, 55, 12, 12, 266, 189, 123, 12, 41},
{77, 20, 266, 16, 30, 211, 11, 266, 266, 2, 3, 1, 11, 70, 62, 30},
{62, 47, 20, 266, 18, 266, 144, 20, 9, 266, 266, 1, 15, 143, 46, 80},
{47, 24, 24, 48, 266, 35, 28, 10, 6, 1, 7, 27, 77, 9, 204, 114},
}
},
{
"TBX4_OTP_composite_CAP-SELEX_ID-2445",
13,
{
{561, 2325, 269, 60, 10, 10, 714, 399, 2325, 2325, 77, 275, 915},
{203, 182, 479, 77, 309, 6, 917, 72, 11, 36, 66, 851, 258},
{564, 1289, 2325, 2325, 18, 2325, 186, 62, 195, 44, 52, 535, 1410},
{997, 388, 143, 45, 2325, 24, 2325, 2325, 91, 17, 2325, 2325, 673},
}
},
{
"OLIG2_dimeric_HT-SELEX_ID-3133",
10,
{
{59, 59, 1, 59, 0, 32, 0, 0, 0, 2},
{0, 11, 59, 1, 15, 59, 5, 1, 15, 17},
{0, 0, 0, 6, 59, 3, 2, 59, 0, 26},
{3, 1, 0, 0, 24, 0, 59, 0, 59, 42},
}
},
{
"FOXI1_TCF3_composite_CAP-SELEX_ID-1844",
13,
{
{551, 902, 501, 2309, 2309, 2309, 0, 2309, 130, 336, 23, 14, 59},
{444, 216, 785, 761, 552, 186, 2309, 18, 587, 271, 15, 14, 725},
{676, 1406, 216, 318, 98, 383, 0, 4, 2309, 2309, 18, 2309, 404},
{638, 363, 2309, 363, 326, 16, 3, 0, 117, 51, 2309, 13, 1121},
}
},
{
"SPIB_TBX4_composite_CAP-SELEX_ID-2424",
17,
{
{44, 248, 30, 1, 7, 2, 51, 9, 43, 45, 117, 144, 119, 40, 73, 8, 5},
{19, 15, 51, 4, 37, 1, 36, 72, 26, 51, 20, 6, 6, 24, 81, 4, 3},
{139, 102, 248, 248, 11, 248, 72, 101, 140, 110, 74, 39, 36, 168, 86, 248, 248},
{45, 45, 19, 3, 248, 3, 248, 66, 39, 42, 36, 60, 87, 15, 7, 2, 6},
}
},
{
"FIGLA_dimeric_HT-SELEX_ID-3175",
9,
{
{6048, 4482, 0, 15795, 0, 0, 0, 0, 893},
{4605, 8701, 15795, 0, 15795, 15795, 0, 0, 3983},
{1560, 1754, 0, 0, 25, 69, 0, 15795, 4781},
{3582, 857, 0, 0, 0, 0, 15795, 0, 6138},
}
},
{
"MAFF_FOXD2_composite_CAP-SELEX_ID-2132",
16,
{
{105, 105, 16, 60, 37, 60, 418, 60, 238, 0, 418, 418, 261, 3, 418, 149},
{84, 125, 13, 418, 29, 0, 3, 418, 81, 63, 86, 5, 5, 418, 24, 94},
{97, 37, 418, 10, 5, 115, 76, 60, 418, 3, 3, 39, 418, 26, 118, 60},
{133, 418, 8, 233, 418, 418, 5, 277, 42, 418, 37, 68, 71, 26, 133, 115},
}
},
{
"TEAD4_GSC2_spacing_CAP-SELEX_ID-1053",
14,
{
{337, 309, 701, 1376, 0, 0, 272, 213, 1320, 1384, 83, 126, 191, 178},
{112, 191, 208, 63, 383, 34, 497, 66, 30, 1, 9, 1209, 1120, 271},
{1028, 1278, 51, 56, 33, 1325, 122, 21, 79, 24, 305, 267, 760, 1056},
{130, 168, 647, 48, 1347, 116, 1234, 1320, 0, 0, 1310, 165, 356, 251},
}
},
{
"OLIG3_TEAD4_spacing_CAP-SELEX_ID-2731",
17,
{
{377, 1081, 758, 474, 1862, 7, 1936, 32, 5, 30, 162, 333, 430, 471, 354, 1051, 656},
{601, 132, 1155, 1786, 60, 9, 46, 231, 2, 439, 312, 520, 492, 418, 649, 30, 1832},
{626, 675, 457, 5, 150, 104, 21, 0, 1874, 853, 354, 247, 307, 404, 169, 883, 206},
{344, 400, 12, 8, 52, 1906, 14, 1819, 141, 964, 1645, 848, 719, 654, 776, 36, 5},
}
},
{
"LEF1_TEAD4_composite_CAP-SELEX_ID-2100",
16,
{
{660, 275, 777, 359, 118, 1008, 1014, 1005, 109, 58, 1029, 49, 515, 174, 55, 371},
{210, 426, 54, 73, 1003, 235, 114, 96, 12, 991, 21, 29, 20, 945, 971, 49},
{88, 585, 51, 102, 156, 28, 28, 121, 1030, 124, 67, 8, 137, 152, 123, 169},
{82, 117, 238, 865, 51, 110, 112, 132, 9, 50, 86, 1028, 937, 271, 310, 451},
}
},
{
"FOXL1_dimeric_HT-SELEX_ID-0425",
13,
{
{1453, 1598, 789, 3159, 3220, 3252, 19, 3334, 3364, 3352, 223, 3399, 2536},
{759, 249, 308, 578, 220, 10, 2118, 24, 40, 51, 3774, 228, 1043},
{768, 2796, 148, 46, 148, 268, 1, 10, 50, 167, 225, 236, 903},
{2358, 716, 4870, 339, 275, 45, 2905, 20, 128, 376, 1499, 238, 1361},
}
},
{
"NFATC1_POU2F2_composite_CAP-SELEX_ID-2213",
17,
{
{291, 152, 97, 161, 704, 716, 675, 447, 70, 735, 15, 11, 38, 649, 707, 693, 103},
{92, 264, 99, 226, 82, 68, 102, 92, 30, 7, 48, 4, 634, 31, 68, 48, 36},
{167, 55, 718, 696, 113, 103, 59, 60, 26, 1, 25, 698, 74, 29, 61, 89, 97},
{187, 437, 144, 212, 148, 115, 162, 138, 695, 17, 732, 192, 243, 332, 149, 64, 502},
}
},
{
"HOXB2_TBX3_composite_CAP-SELEX_ID-0985",
12,
{
{934, 127, 0, 0, 2, 52, 124, 934, 934, 9, 53, 242},
{86, 151, 14, 125, 0, 273, 83, 5, 13, 117, 96, 114},
{433, 934, 934, 3, 934, 45, 91, 265, 11, 117, 596, 391},
{158, 46, 20, 934, 0, 934, 934, 12, 10, 934, 337, 187},
}
},
{
"BARHL2_ELK3_composite_CAP-SELEX_ID-1476",
15,
{
{155, 84, 34, 4, 9, 332, 332, 73, 12, 332, 332, 13, 57, 332, 125},
{22, 332, 332, 0, 0, 5, 6, 75, 130, 68, 97, 395, 139, 15, 70},
{108, 63, 17, 332, 332, 3, 2, 332, 1, 60, 62, 73, 25, 35, 72},
{47, 19, 4, 1, 19, 19, 67, 12, 202, 42, 157, 332, 332, 91, 66},
}
},
{
"HOXA10_ETV1_composite_CAP-SELEX_ID-1919",
16,
{
{25, 30, 21, 48, 79, 10, 15, 79, 12, 2, 0, 0, 79, 38, 31, 8},
{12, 16, 5, 15, 30, 79, 3, 8, 79, 79, 0, 2, 2, 13, 8, 16},
{18, 23, 15, 7, 15, 13, 79, 20, 12, 1, 79, 79, 0, 3, 48, 12},
{25, 79, 79, 79, 5, 51, 15, 8, 9, 0, 0, 2, 5, 41, 5, 43},
}
},
{
"HOXD12_FIGLA_spacing_CAP-SELEX_ID-1235",
17,
{
{136, 46, 213, 210, 0, 438, 438, 438, 209, 137, 108, 119, 7, 438, 3, 16, 0},
{97, 184, 224, 44, 0, 57, 22, 91, 49, 106, 93, 134, 438, 0, 183, 238, 17},
{341, 19, 79, 228, 0, 21, 9, 40, 73, 109, 127, 86, 25, 30, 255, 199, 0},
{38, 254, 97, 35, 438, 294, 51, 91, 107, 86, 110, 99, 4, 3, 0, 16, 438},
}
},
{
"HOXD12_HOXA3_composite_CAP-SELEX_ID-1134",
16,
{
{201, 219, 1439, 1439, 166, 57, 455, 408, 18, 887, 1105, 17, 1439, 1439, 1439, 567},
{622, 65, 67, 70, 150, 183, 44, 630, 388, 552, 41, 0, 132, 12, 188, 412},
{200, 39, 199, 56, 493, 609, 985, 809, 20, 252, 334, 21, 0, 1, 48, 246},
{416, 1439, 486, 116, 1439, 830, 29, 77, 1013, 151, 127, 1439, 347, 173, 173, 215},
}
},
{
"FOXJ2_ELF1_composite_CAP-SELEX_ID-0917",
14,
{
{575, 495, 1514, 1514, 1514, 95, 1514, 217, 23, 1514, 1514, 516, 390, 599},
{238, 331, 406, 327, 197, 1514, 1028, 119, 0, 0, 0, 124, 223, 153},
{456, 248, 100, 116, 157, 84, 48, 1514, 1514, 4, 0, 1514, 17, 485},
{245, 1018, 288, 366, 33, 156, 35, 22, 0, 9, 86, 47, 884, 277},
}
},
{
"LBX2_SOX11_composite_CAP-SELEX_ID-2094",
16,
{
{382, 752, 1092, 13, 1092, 1092, 699, 648, 279, 130, 1092, 1092, 20, 234, 1092, 392},
{192, 339, 2, 1092, 12, 8, 44, 66, 362, 758, 644, 334, 31, 265, 155, 212},
{305, 318, 9, 36, 5, 10, 38, 1092, 434, 144, 442, 548, 23, 42, 264, 179},
{212, 182, 19, 83, 9, 9, 392, 50, 16, 334, 242, 237, 1092, 1092, 152, 309},
}
},
{
"CUX1_TBX21_composite_CAP-SELEX_ID-0831",
12,
{
{379, 233, 1327, 0, 1327, 58, 52, 87, 1327, 1327, 42, 1327},
{324, 1093, 59, 1327, 16, 1327, 1327, 853, 180, 29, 37, 518},
{23, 200, 395, 0, 331, 2, 96, 0, 613, 97, 0, 373},
{1327, 30, 119, 0, 0, 19, 64, 473, 329, 99, 1327, 522},
}
},
{
"IRX3_dimeric_Methyl-HT-SELEX_ID-3078",
17,
{
{1793, 6274, 13, 2867, 1116, 2225, 2303, 1777, 2253, 2438, 2343, 2369, 351, 1268, 83, 142, 150},
{94, 69, 6274, 67, 2028, 794, 1317, 1077, 506, 698, 1215, 501, 4363, 83, 6274, 38, 239},
{1108, 304, 37, 6274, 51, 4049, 689, 1207, 826, 525, 849, 1290, 381, 6274, 36, 6274, 81},
{3279, 152, 186, 63, 4246, 682, 1965, 2213, 2689, 2613, 1867, 2114, 1911, 2891, 1347, 55, 6274},
}
},
{
"FOXB1_ELF5_composite_CAP-SELEX_ID-1805",
16,
{
{265, 305, 56, 1150, 1253, 1273, 35, 1269, 1185, 86, 67, 1265, 1200, 515, 310, 615},
{88, 96, 433, 407, 161, 20, 964, 53, 334, 68, 136, 47, 228, 74, 294, 122},
{330, 936, 56, 145, 57, 33, 64, 83, 198, 1270, 1260, 83, 63, 757, 245, 355},
{596, 130, 841, 67, 106, 56, 972, 16, 109, 73, 170, 77, 203, 43, 995, 188},
}
},
{
"EOMES_RUNX2_composite_CAP-SELEX_ID-1707",
17,
{
{3, 6, 45, 57, 5, 57, 7, 12, 6, 6, 9, 57, 8, 12, 28, 9, 48},
{5, 10, 12, 14, 57, 16, 57, 57, 35, 11, 5, 22, 57, 57, 34, 57, 9},
{13, 2, 4, 6, 1, 5, 2, 7, 1, 3, 41, 16, 12, 2, 57, 4, 6},
{36, 47, 1, 7, 1, 3, 1, 1, 15, 37, 2, 14, 7, 12, 11, 3, 7},
}
},
{
"MAF_TBX21_composite_CAP-SELEX_ID-2155",
13,
{
{520, 289, 79, 524, 29, 188, 1706, 0, 1706, 76, 1130, 487, 440},
{290, 607, 81, 1706, 58, 114, 7, 1706, 11, 1706, 1706, 245, 526},
{388, 103, 1706, 64, 5, 1706, 16, 8, 168, 70, 1071, 292, 302},
{508, 1706, 89, 262, 1706, 64, 25, 22, 26, 81, 376, 1706, 438},
}
},
{
"E2F8_dimeric_HT-SELEX_ID-1424",
14,
{
{314, 249, 305, 160, 28, 2, 4, 1, 1, 3, 775, 677, 446, 244},
{121, 127, 94, 52, 110, 7, 988, 1, 219, 33, 66, 48, 157, 185},
{231, 213, 176, 231, 850, 990, 3, 996, 776, 938, 60, 170, 159, 258},
{334, 411, 425, 557, 12, 2, 4, 2, 4, 26, 100, 106, 238, 313},
}
},
{
"ETV2_DRGX_composite_CAP-SELEX_ID-0875",
13,
{
{667, 185, 131, 5, 0, 1060, 634, 400, 242, 1060, 322, 137, 1060},
{94, 823, 1060, 0, 0, 0, 101, 116, 414, 83, 130, 166, 98},
{393, 238, 17, 1060, 1060, 0, 2, 660, 49, 380, 178, 107, 137},
{176, 83, 0, 3, 2, 0, 426, 25, 646, 64, 1060, 1060, 283},
}
},
{
"RARA_dimeric_Methyl-HT-SELEX_ID-3535",
14,
{
{303, 551, 30, 17, 158, 4, 370, 12, 37, 812, 204, 51, 34, 110},
{113, 116, 68, 21, 97, 812, 7, 154, 4, 168, 812, 812, 227, 299},
{276, 261, 812, 812, 281, 34, 442, 8, 812, 95, 19, 14, 182, 102},
{119, 31, 100, 211, 812, 46, 3, 812, 3, 71, 8, 17, 585, 301},
}
},
{
"FOXM1_dimeric_HT-SELEX_ID-2765",
13,
{
{22, 36, 10, 104, 104, 104, 1, 104, 104, 104, 6, 104, 42},
{38, 22, 19, 22, 28, 7, 75, 4, 0, 3, 104, 19, 26},
{20, 68, 13, 2, 0, 21, 1, 1, 10, 15, 7, 11, 12},
{23, 0, 84, 0, 11, 0, 28, 0, 4, 0, 0, 4, 23},
}
},
{
"PAX7_TBX4_composite_CAP-SELEX_ID-2317",
14,
{
{194, 496, 0, 496, 15, 28, 23, 46, 87, 496, 27, 187, 59, 94},
{156, 50, 496, 5, 496, 496, 25, 49, 496, 28, 496, 55, 496, 209},
{127, 106, 0, 58, 24, 45, 75, 11, 64, 52, 17, 309, 189, 47},
{18, 178, 0, 0, 8, 53, 496, 390, 106, 53, 100, 16, 76, 146},
}
},
{
"NEUROG1_FOXD2_composite_CAP-SELEX_ID-2206",
17,
{
{104, 107, 64, 311, 311, 311, 13, 311, 70, 33, 108, 180, 11, 311, 11, 311, 106},
{74, 28, 97, 37, 16, 4, 174, 10, 31, 34, 18, 30, 311, 29, 77, 9, 15},
{39, 204, 7, 12, 2, 15, 4, 79, 15, 18, 132, 74, 63, 83, 13, 2, 45},
{94, 10, 214, 43, 22, 23, 137, 20, 196, 227, 53, 27, 29, 259, 311, 61, 205},
}
},
{
"SRF_TBX21_composite_CAP-SELEX_ID-2428",
16,
{
{64, 38, 172, 121, 209, 124, 195, 276, 4, 0, 12, 6, 32, 22, 276, 115},
{276, 276, 49, 19, 25, 55, 6, 7, 1, 1, 28, 3, 107, 86, 23, 47},
{49, 17, 83, 16, 94, 31, 24, 59, 276, 276, 6, 276, 21, 276, 103, 42},
{35, 92, 104, 154, 67, 152, 81, 55, 2, 1, 276, 2, 276, 133, 39, 73},
}
},
{
"SRF_FOXA1_composite_CAP-SELEX_ID-2427",
12,
{
{40, 0, 144, 144, 144, 0, 144, 0, 51, 3, 144, 14},
{42, 144, 23, 3, 0, 18, 0, 6, 4, 0, 39, 91},
{41, 0, 1, 0, 0, 2, 11, 8, 152, 144, 29, 11},
{21, 76, 37, 27, 0, 144, 0, 144, 144, 112, 28, 28},
}
},
{
"HOXB2_PITX1_spacing_CAP-SELEX_ID-1129",
13,
{
{52, 245, 245, 0, 31, 140, 45, 13, 15, 245, 0, 27, 245},
{18, 30, 0, 27, 34, 11, 50, 10, 58, 43, 16, 9, 0},
{46, 77, 0, 54, 118, 105, 95, 245, 245, 2, 11, 23, 13},
{245, 28, 23, 245, 127, 10, 55, 6, 17, 23, 245, 245, 0},
}
},
{
"FOXC2_dimeric_HT-SELEX_ID-3379",
12,
{
{1063, 812, 2470, 2470, 2470, 0, 2470, 2470, 2470, 76, 2470, 702},
{184, 1046, 710, 739, 36, 1623, 79, 137, 99, 2470, 125, 922},
{1115, 54, 162, 162, 271, 0, 9, 32, 239, 17, 284, 301},
{108, 1425, 0, 144, 0, 847, 14, 92, 120, 191, 129, 545},
}
},
{
"PAX2_RUNX2_composite_CAP-SELEX_ID-2294",
17,
{
{9, 1, 54, 3, 71, 7, 10, 1, 77, 3, 3, 135, 11, 9, 53, 45, 42},
{81, 16, 33, 40, 135, 135, 3, 135, 17, 135, 135, 0, 60, 60, 6, 50, 22},
{19, 135, 1, 14, 30, 1, 135, 41, 31, 1, 32, 75, 27, 7, 135, 34, 52},
{26, 50, 135, 135, 27, 21, 0, 1, 135, 176, 23, 0, 36, 135, 4, 6, 20},
}
},
{
"HMX3_RUNX2_composite_CAP-SELEX_ID-1918",
14,
{
{237, 453, 902, 19, 48, 267, 3, 902, 902, 339, 322, 902, 483, 99},
{270, 94, 48, 902, 902, 268, 902, 20, 113, 125, 217, 207, 419, 634},
{39, 449, 34, 6, 10, 902, 3, 85, 62, 214, 87, 188, 124, 40},
{356, 80, 16, 3, 10, 47, 4, 37, 89, 902, 902, 234, 171, 129},
}
},
{
"BARHL2_GABPA_composite_CAP-SELEX_ID-1483",
15,
{
{36, 24, 8, 3, 3, 75, 65, 26, 7, 51, 52, 1, 9, 75, 23},
{4, 75, 75, 4, 6, 1, 0, 14, 75, 3, 16, 3, 12, 3, 10},
{12, 18, 3, 75, 75, 3, 0, 49, 1, 75, 14, 6, 6, 6, 29},
{23, 10, 4, 4, 9, 12, 10, 11, 35, 1, 75, 75, 75, 14, 13},
}
},
{
"CREB3L1_dimeric_HT-SELEX_ID-3199",
12,
{
{242, 141, 237, 215, 928, 0, 0, 0, 137, 84, 66, 928},
{599, 34, 928, 928, 0, 928, 2, 80, 128, 102, 928, 240},
{322, 928, 95, 127, 57, 0, 928, 9, 928, 928, 51, 593},
{928, 49, 93, 184, 1, 0, 0, 928, 212, 215, 142, 233},
}
},
{
"HOXA10_TBX4_composite_CAP-SELEX_ID-1930",
17,
{
{292, 199, 576, 775, 51, 836, 1386, 1370, 1285, 1241, 1205, 223, 28, 38, 43, 375, 106},
{229, 474, 778, 74, 54, 57, 15, 84, 125, 132, 228, 236, 113, 276, 14, 315, 342},
{749, 171, 143, 608, 30, 103, 57, 87, 291, 338, 513, 1319, 1383, 34, 1409, 299, 520},
{147, 871, 208, 107, 1410, 558, 133, 127, 356, 573, 327, 129, 74, 1359, 13, 1222, 450},
}
},
{
"CLOCK_dimeric_HT-SELEX_ID-0317",
10,
{
{226, 429, 11, 429, 16, 40, 3, 0, 1, 89},
{35, 85, 429, 5, 429, 0, 5, 3, 152, 128},
{93, 89, 2, 15, 0, 429, 5, 429, 110, 39},
{75, 13, 2, 0, 28, 0, 429, 9, 429, 174},
}
},
{
"DUXA_TBX4_spacing_CAP-SELEX_ID-2615",
17,
{
{164, 95, 42, 819, 14, 28, 472, 389, 397, 3, 7, 488, 273, 178, 229, 233, 139},
{240, 72, 17, 12, 7, 78, 21, 147, 198, 1, 306, 63, 173, 249, 274, 229, 463},
{218, 24, 819, 7, 6, 60, 347, 215, 175, 3, 14, 106, 166, 234, 160, 223, 65},
{196, 819, 2, 15, 819, 819, 70, 67, 48, 812, 492, 163, 207, 157, 157, 134, 356},
}
},
{
"NFAT5_dimeric_HT-SELEX_ID-3668",
13,
{
{274, 122, 0, 0, 714, 714, 714, 225, 114, 50, 714, 1, 180},
{68, 197, 0, 4, 65, 39, 109, 128, 94, 142, 33, 714, 187},
{328, 95, 714, 714, 68, 21, 162, 253, 301, 2, 16, 82, 211},
{44, 517, 0, 5, 37, 6, 241, 108, 204, 714, 0, 0, 136},
}
},
{
"CREB1_dimeric_HT-SELEX_ID-3183",
9,
{
{1234, 2486, 0, 54, 6821, 0, 0, 39, 3411},
{1789, 169, 53, 88, 37, 6821, 0, 1977, 537},
{2156, 4335, 0, 6821, 131, 0, 6821, 0, 2312},
{1641, 125, 6821, 131, 0, 0, 0, 6821, 560},
}
},
{
"TCFL5_dimeric_HT-SELEX_ID-3112",
10,
{
{2810, 0, 72543, 0, 1566, 1765, 3520, 1593, 72543, 10588},
{10582, 72543, 0, 72543, 0, 57092, 657, 72543, 44394, 47538},
{22297, 0, 29710, 0, 72543, 0, 72543, 4594, 19096, 5747},
{36854, 0, 9359, 1643, 0, 15451, 0, 635, 25921, 8670},
}
},
{
"RFX5_dimeric_HT-SELEX_ID-3665",
17,
{
{2427, 834, 3246, 1684, 556, 6238, 6619, 126, 646, 120, 370, 754, 2511, 594, 187, 6085, 1419},
{1555, 2656, 687, 1230, 6106, 335, 573, 6632, 3282, 960, 221, 563, 224, 6409, 3138, 645, 1140},
{1221, 647, 3242, 4803, 331, 1128, 446, 1107, 3105, 6690, 264, 112, 5982, 1523, 367, 367, 1279},
{1554, 3680, 463, 648, 2155, 1164, 526, 277, 632, 52, 6717, 6510, 346, 230, 3500, 1097, 2918},
}
},
{
"POU2F1_EOMES_composite_CAP-SELEX_ID-1027",
16,
{
{1384, 401, 217, 288, 1390, 913, 1487, 403, 3111, 3111, 0, 3111, 301, 187, 450, 866},
{610, 1150, 948, 10, 1138, 439, 285, 280, 1192, 55, 28, 0, 54, 114, 2035, 1149},
{1727, 3111, 234, 3111, 353, 684, 888, 2023, 297, 0, 16, 17, 52, 1162, 229, 472},
{985, 766, 3111, 264, 3111, 1075, 450, 405, 303, 495, 3111, 49, 3111, 1949, 397, 625},
}
},
{
"FOXM1_dimeric_HT-SELEX_ID-2766",
14,
{
{24, 7, 6, 0, 68, 0, 7, 68, 12, 68, 68, 7, 57, 19},
{6, 15, 6, 68, 4, 3, 68, 12, 20, 8, 6, 68, 0, 10},
{17, 15, 68, 0, 22, 4, 3, 8, 0, 20, 8, 3, 11, 20},
{21, 52, 6, 3, 6, 68, 2, 3, 48, 7, 5, 7, 2, 19},
}
},
{
"HOXB2_ELF1_composite_CAP-SELEX_ID-0966",
13,
{
{145, 242, 0, 12, 802, 802, 28, 71, 396, 492, 59, 156, 802},
{437, 560, 0, 71, 21, 7, 24, 93, 406, 128, 62, 344, 99},
{365, 60, 802, 802, 62, 10, 802, 52, 174, 310, 147, 108, 202},
{44, 19, 8, 44, 48, 79, 0, 802, 93, 35, 802, 802, 132},
}
},
{
"ELK1_TCF7L1_composite_CAP-SELEX_ID-1688",
17,
{
{35, 10, 5, 0, 6, 50, 35, 20, 0, 21, 2, 50, 37, 6, 50, 50, 50},
{0, 50, 50, 0, 4, 9, 3, 17, 3, 7, 26, 17, 19, 50, 20, 1, 26},
{0, 0, 0, 50, 50, 8, 2, 14, 3, 7, 12, 11, 20, 0, 21, 14, 12},
{16, 8, 0, 3, 20, 11, 10, 0, 44, 14, 9, 30, 50, 20, 21, 10, 7},
}
},
{
"ETV5_FOXI1_composite_CAP-SELEX_ID-0903",
12,
{
{585, 244, 129, 0, 0, 1375, 668, 164, 56, 418, 440, 378},
{70, 796, 1375, 3, 4, 0, 27, 20, 184, 690, 278, 196},
{790, 578, 52, 1375, 1375, 0, 0, 1375, 39, 902, 1375, 215},
{253, 133, 55, 0, 5, 3, 1375, 15, 1375, 1375, 942, 586},
}
},
{
"ATOH1_POU2F2_composite_CAP-SELEX_ID-1459",
12,
{
{124, 654, 4, 654, 5, 3, 21, 249, 654, 654, 189, 257},
{654, 19, 26, 7, 8, 5, 654, 58, 74, 76, 95, 281},
{100, 76, 28, 1, 4, 654, 377, 8, 119, 42, 180, 268},
{60, 69, 654, 2, 654, 15, 462, 654, 93, 77, 654, 373},
}
},
{
"MIXL1_dimeric_HT-SELEX_ID-3023",
11,
{
{1209, 11032, 11032, 502, 537, 2698, 6363, 11032, 0, 217, 11032},
{683, 0, 7, 1779, 4572, 2864, 2565, 335, 0, 2192, 140},
{195, 2160, 0, 303, 2585, 2771, 4669, 1669, 0, 32, 677},
{11032, 175, 0, 11032, 6459, 2698, 568, 501, 11032, 11032, 1217},
}
},
{
"FOXB1_SOX11_composite_CAP-SELEX_ID-1814",
12,
{
{4742, 6635, 399, 15398, 15398, 15398, 0, 15398, 15398, 9092, 6200, 4273},
{2538, 1695, 5540, 2518, 3552, 0, 15398, 0, 382, 933, 1669, 4038},
{3445, 15398, 329, 450, 701, 31, 67, 11, 409, 516, 15398, 6007},
{4673, 2249, 9858, 790, 973, 25, 1079, 11, 493, 6307, 1759, 1081},
}
},
{
"GATA2_TEAD4_composite_CAP-SELEX_ID-1855",
17,
{
{9, 0, 41, 10, 41, 41, 15, 16, 26, 16, 41, 1, 60, 1, 6, 15, 11},
{32, 9, 13, 6, 5, 22, 11, 9, 1, 41, 0, 2, 2, 41, 41, 12, 13},
{2, 41, 5, 3, 14, 6, 9, 5, 15, 1, 0, 1, 4, 2, 3, 8, 13},
{12, 4, 4, 41, 17, 15, 6, 11, 3, 0, 0, 41, 41, 2, 9, 27, 4},
}
},
{
"TBX2_HOXB2_composite_CAP-SELEX_ID-2436",
12,
{
{523, 75, 40, 131, 29, 68, 25, 523, 523, 9, 7, 380},
{57, 153, 35, 188, 28, 158, 21, 8, 0, 79, 31, 13},
{108, 523, 523, 40, 523, 61, 21, 73, 0, 12, 259, 143},
{80, 71, 59, 523, 27, 523, 523, 13, 3, 523, 263, 13},
}
},
{
"OTX2_SOX11_composite_CAP-SELEX_ID-2249",
13,
{
{163, 418, 13, 418, 418, 266, 75, 24, 418, 31, 88, 418, 127},
{101, 10, 418, 9, 10, 35, 6, 72, 105, 40, 62, 20, 87},
{93, 14, 29, 9, 22, 28, 418, 418, 35, 33, 33, 33, 97},
{61, 24, 50, 13, 6, 152, 10, 7, 26, 418, 418, 82, 106},
}
},
{
"FOXO1_HOXB13_composite_CAP-SELEX_ID-1112",
16,
{
{75, 80, 80, 177, 177, 0, 177, 34, 13, 79, 98, 28, 119, 177, 177, 177},
{51, 30, 97, 55, 25, 177, 16, 117, 101, 99, 7, 15, 0, 1, 7, 96},
{102, 19, 0, 6, 24, 5, 1, 60, 13, 8, 79, 8, 8, 3, 5, 56},
{12, 97, 14, 30, 6, 31, 6, 27, 76, 34, 19, 177, 58, 32, 5, 90},
}
},
{
"HOXB13_ONECUT2_composite_CAP-SELEX_ID-1121",
16,
{
{93, 40, 107, 271, 11, 414, 414, 414, 157, 414, 54, 73, 17, 414, 49, 65},
{127, 145, 120, 2, 50, 22, 7, 52, 66, 13, 5, 192, 16, 14, 115, 212},
{105, 77, 21, 143, 6, 35, 21, 14, 55, 26, 9, 0, 414, 41, 45, 31},
{89, 152, 166, 49, 414, 203, 77, 129, 257, 23, 414, 222, 20, 4, 299, 202},
}
},
{
"GCM2_DLX3_spacing_CAP-SELEX_ID-1214",
17,
{
{2925, 75, 1338, 1320, 437, 0, 0, 621, 1271, 968, 1283, 893, 925, 1109, 4120, 4120, 511},
{671, 305, 206, 4120, 36, 24, 26, 1275, 904, 812, 766, 1114, 709, 763, 354, 32, 467},
{1195, 133, 2782, 1341, 4120, 4120, 4120, 347, 825, 1088, 875, 1019, 1008, 359, 647, 232, 793},
{163, 4120, 0, 836, 361, 6, 59, 1877, 1120, 1253, 1196, 1094, 1479, 4120, 586, 429, 4120},
}
},
{
"GCM1_NHLH1_spacing_CAP-SELEX_ID-1332",
17,
{
{7, 11, 178, 12, 16, 12, 3, 25, 19, 50, 17, 46, 42, 24, 77, 32, 37},
{24, 178, 16, 27, 178, 3, 0, 66, 9, 19, 72, 63, 80, 53, 25, 12, 12},
{106, 30, 0, 178, 8, 7, 178, 35, 105, 29, 49, 27, 51, 55, 67, 44, 141},
{40, 11, 5, 8, 11, 178, 0, 51, 45, 80, 40, 41, 5, 45, 9, 178, 0},
}
},
{
"MYBL1_dimeric_HT-SELEX_ID-0177",
12,
{
{1280, 204, 284, 27, 21, 59, 1280, 1280, 1280, 265, 21, 339},
{68, 1280, 761, 0, 0, 79, 310, 81, 55, 1280, 422, 296},
{618, 8, 239, 1280, 0, 0, 188, 80, 79, 56, 449, 1280},
{267, 73, 0, 78, 1280, 1280, 243, 77, 130, 103, 388, 229},
}
},
{
"CUX1_SOX15_spacing_CAP-SELEX_ID-1313",
17,
{
{29, 102, 1, 1, 45, 102, 10, 39, 34, 29, 29, 27, 24, 17, 102, 102, 5},
{5, 2, 0, 102, 1, 0, 0, 18, 21, 30, 41, 18, 21, 30, 48, 10, 102},
{36, 3, 1, 0, 57, 0, 1, 30, 23, 24, 16, 27, 27, 30, 63, 4, 8},
{32, 2, 102, 13, 0, 5, 102, 15, 24, 20, 16, 30, 30, 26, 21, 60, 11},
}
},
{
"MAF_ELK3_composite_CAP-SELEX_ID-2129",
14,
{
{229, 275, 12, 476, 1116, 140, 11, 517, 672, 1116, 1116, 826, 89, 259},
{442, 365, 36, 1116, 14, 73, 1116, 26, 98, 11, 9, 160, 284, 140},
{70, 1116, 124, 41, 41, 1116, 0, 1116, 1116, 28, 15, 420, 310, 277},
{376, 133, 1116, 57, 0, 98, 10, 111, 189, 215, 300, 290, 832, 440},
}
},
{
"SOX11_ssDNA-binding_HT-SELEX_ID-2770",
16,
{
{27, 70, 4, 70, 70, 35, 27, 16, 3, 20, 70, 10, 7, 6, 14, 15},
{9, 7, 70, 0, 5, 11, 20, 25, 20, 27, 3, 9, 1, 7, 0, 21},
{15, 6, 5, 1, 2, 6, 19, 17, 29, 6, 12, 8, 3, 70, 7, 10},
{18, 15, 0, 0, 8, 70, 5, 12, 18, 16, 12, 70, 70, 0, 70, 24},
}
},
{
"FOXJ3_TBX21_composite_CAP-SELEX_ID-0921",
11,
{
{4839, 11123, 11123, 226, 11123, 11123, 712, 11123, 1847, 3359, 3438},
{1926, 726, 0, 11123, 269, 492, 11123, 86, 11123, 7764, 3585},
{277, 215, 1445, 54, 374, 349, 224, 1030, 475, 1164, 445},
{6284, 930, 915, 2461, 55, 1043, 430, 267, 156, 2453, 7538},
}
},
{
"MEIS2_MSX2_composite_CAP-SELEX_ID-2159",
12,
{
{272, 143, 15, 882, 2, 882, 882, 882, 23, 91, 438, 216},
{127, 121, 3, 13, 882, 4, 184, 128, 58, 52, 27, 276},
{232, 53, 882, 75, 0, 22, 310, 155, 36, 68, 882, 277},
{251, 882, 5, 122, 8, 106, 208, 11, 882, 882, 41, 113},
}
},
{
"SOHLH2_dimeric_HT-SELEX_ID-3111",
10,
{
{230, 172, 45, 1212, 0, 14, 36, 41, 272, 381},
{485, 264, 1212, 0, 1212, 0, 65, 4, 1212, 239},
{184, 1212, 29, 41, 11, 1212, 0, 1212, 172, 369},
{313, 276, 70, 0, 7, 15, 1212, 4, 153, 224},
}
},
{
"MAFG_dimeric_HT-SELEX_ID-3267",
13,
{
{123, 9, 207, 29, 45, 1241, 65, 227, 336, 922, 187, 31, 793},
{478, 8, 1241, 28, 18, 45, 668, 240, 154, 681, 21, 1241, 100},
{39, 1241, 30, 10, 1241, 18, 240, 376, 424, 653, 1241, 45, 449},
{1241, 0, 40, 1241, 290, 71, 268, 397, 327, 1241, 12, 120, 199},
}
},
{
"POU6F1_dimeric_HT-SELEX_ID-3656",
13,
{
{20, 175, 0, 16, 10, 59, 61, 44, 41, 22, 175, 4, 175},
{13, 1, 8, 5, 175, 30, 39, 44, 17, 175, 11, 0, 38},
{13, 7, 4, 175, 10, 41, 24, 44, 175, 16, 10, 2, 29},
{175, 5, 175, 5, 41, 45, 52, 43, 24, 11, 12, 175, 32},
}
},
{
"HOXD10_TBX20_composite_CAP-SELEX_ID-2016",
14,
{
{296, 765, 238, 42, 38, 47, 627, 89, 1083, 1083, 18, 64, 1083, 41},
{116, 156, 228, 207, 236, 23, 181, 25, 10, 5, 1083, 34, 78, 469},
{238, 318, 444, 1083, 41, 1083, 51, 47, 13, 12, 27, 1083, 190, 293},
{433, 240, 173, 74, 1083, 94, 1083, 1083, 897, 15, 622, 137, 111, 279},
}
},
{
"FOXJ2_HOXB13_composite_CAP-SELEX_ID-1103",
14,
{
{272, 7, 24, 270, 888, 28, 111, 465, 151, 357, 888, 888, 88, 888},
{60, 74, 0, 94, 0, 360, 25, 92, 246, 531, 277, 0, 888, 175},
{416, 89, 11, 53, 0, 66, 319, 424, 141, 0, 38, 56, 20, 162},
{888, 888, 888, 619, 156, 888, 433, 37, 350, 33, 111, 192, 159, 67},
}
},
{
"JUN_dimeric_HT-SELEX_ID-3211",
11,
{
{183, 1116, 0, 0, 1116, 18, 134, 59, 1116, 94, 304},
{232, 104, 72, 50, 51, 1116, 42, 1116, 0, 417, 414},
{472, 430, 40, 1116, 0, 27, 564, 12, 47, 82, 204},
{229, 74, 1116, 45, 60, 52, 552, 18, 0, 1116, 194},
}
},
{
"SRF_dimeric_HT-SELEX_ID-3465",
10,
{
{169, 0, 1861, 419, 894, 167, 2296, 707, 138, 27},
{2819, 2819, 40, 35, 664, 57, 0, 680, 0, 66},
{26, 0, 457, 2, 2819, 2, 112, 449, 2819, 2819},
{21, 284, 958, 2819, 763, 2819, 523, 982, 0, 233},
}
},
{
"ERG_TEAD4_composite_CAP-SELEX_ID-1711",
14,
{
{173, 354, 169, 154, 88, 48, 521, 390, 521, 0, 521, 91, 61, 286},
{107, 79, 521, 521, 27, 79, 4, 131, 2, 8, 12, 521, 521, 29},
{62, 167, 163, 23, 521, 521, 41, 6, 11, 0, 437, 121, 88, 90},
{179, 124, 68, 28, 95, 59, 0, 12, 0, 521, 425, 40, 172, 117},
}
},
{
"PROX1_dimeric_HT-SELEX_ID-2773",
12,
{
{131, 1139, 1139, 0, 320, 36, 122, 61, 38, 526, 123, 256},
{204, 23, 268, 64, 2, 1139, 17, 36, 1139, 205, 178, 291},
{382, 287, 122, 1139, 819, 1, 1139, 27, 33, 522, 48, 488},
{422, 38, 238, 72, 40, 89, 0, 1139, 18, 1139, 1139, 105},
}
},
{
"GATA4_ONECUT1_spacing_CAP-SELEX_ID-2645",
15,
{
{806, 54, 51, 181, 806, 77, 272, 181, 135, 475, 152, 806, 33, 806, 806},
{23, 12, 806, 17, 49, 63, 200, 188, 230, 331, 50, 162, 23, 405, 126},
{25, 28, 15, 806, 21, 20, 62, 198, 202, 92, 806, 32, 71, 156, 154},
{38, 806, 119, 47, 45, 806, 272, 239, 238, 304, 54, 111, 806, 256, 402},
}
},
{
"SIX4_FLI1_composite_CAP-SELEX_ID-2413",
12,
{
{305, 310, 7, 7, 1686, 1686, 749, 29, 1686, 321, 737, 695},
{983, 1376, 12, 14, 35, 71, 46, 210, 367, 327, 1686, 243},
{259, 33, 1686, 1686, 14, 36, 1686, 199, 684, 336, 350, 507},
{139, 15, 15, 26, 33, 280, 0, 1686, 252, 1686, 711, 242},
}
},
{
"PGR_dimeric_HT-SELEX_ID-1419",
15,
{
{370, 56, 192, 750, 9, 399, 118, 201, 245, 106, 1, 17, 241, 67, 132},
{99, 39, 147, 11, 750, 19, 258, 164, 139, 98, 26, 37, 135, 750, 375},
{381, 750, 145, 0, 0, 352, 130, 189, 255, 30, 750, 3, 121, 23, 120},
{109, 82, 266, 30, 7, 59, 244, 195, 111, 750, 0, 750, 253, 80, 375},
}
},
{
"ELF4_TGIF2LX_composite_CAP-SELEX_ID-1674",
13,
{
{154, 293, 28, 23, 881, 881, 208, 28, 102, 452, 97, 881, 193},
{363, 587, 18, 32, 37, 50, 109, 81, 53, 62, 881, 73, 160},
{295, 96, 881, 881, 32, 56, 881, 28, 881, 94, 149, 368, 364},
{69, 16, 19, 39, 36, 92, 28, 881, 25, 429, 91, 109, 163},
}
},
{
"RARA_dimeric_HT-SELEX_ID-3536",
16,
{
{280, 555, 42, 10, 90, 52, 958, 322, 281, 484, 19, 3, 114, 27, 958, 192},
{159, 191, 26, 12, 113, 958, 5, 231, 143, 165, 15, 2, 113, 958, 10, 321},
{374, 402, 958, 958, 367, 161, 298, 183, 397, 474, 958, 958, 350, 199, 241, 256},
{146, 68, 124, 174, 958, 116, 10, 222, 136, 39, 80, 190, 958, 131, 14, 189},
}
},
{
"MYBL1_EOMES_spacing_CAP-SELEX_ID-1018",
17,
{
{2453, 1587, 913, 168, 244, 2021, 729, 1509, 6389, 6389, 109, 397, 803, 1635, 1647, 1533, 735},
{1706, 2865, 2841, 3433, 45, 1506, 6389, 2840, 1, 88, 6389, 1824, 563, 2009, 2856, 1843, 1661},
{1250, 1090, 3548, 71, 6389, 1340, 1420, 357, 16, 71, 28, 2928, 4041, 345, 325, 789, 349},
{979, 847, 946, 2956, 83, 1522, 1544, 1683, 18, 0, 18, 1239, 982, 2400, 1560, 2223, 3645},
}
},
{
"POU1F1_FLI1_composite_CAP-SELEX_ID-2345",
15,
{
{9, 11, 1, 0, 58, 58, 30, 7, 32, 28, 58, 16, 52, 58, 17},
{37, 47, 0, 0, 1, 1, 2, 40, 14, 58, 23, 21, 32, 18, 12},
{10, 3, 58, 58, 0, 1, 28, 6, 58, 23, 35, 16, 22, 21, 12},
{1, 0, 0, 0, 0, 10, 0, 58, 37, 14, 24, 58, 58, 45, 17},
}
},
{
"MYOD1_dimeric_HT-SELEX_ID-3165",
12,
{
{32, 48, 799, 38, 534, 0, 43, 0, 24, 70, 1, 132},
{434, 7, 463, 534, 0, 84, 289, 59, 0, 202, 160, 125},
{23, 534, 234, 0, 64, 364, 166, 23, 534, 158, 61, 249},
{100, 0, 534, 26, 0, 113, 37, 534, 0, 534, 375, 29},
}
},
{
"MEIS1_DRGX_composite_CAP-SELEX_ID-1003",
9,
{
{1261, 1057, 2903, 245, 26907, 26907, 723, 1485, 26907},
{5144, 349, 2912, 26907, 274, 4282, 2782, 1850, 1837},
{1955, 26907, 587, 239, 115, 1775, 1935, 1744, 3036},
{26907, 258, 26907, 991, 150, 1308, 26907, 26907, 6018},
}
},
{
"PBX1_TEAD4_composite_CAP-SELEX_ID-2326",
13,
{
{146, 47, 372, 494, 3, 1, 21, 263, 494, 178, 60, 494, 494},
{25, 62, 59, 2, 5, 38, 494, 231, 26, 20, 494, 39, 202},
{494, 494, 6, 6, 0, 186, 16, 79, 118, 86, 115, 20, 129},
{28, 60, 122, 2, 494, 308, 182, 88, 52, 494, 44, 100, 221},
}
},
{
"TCF4_NEUROG2_composite_CAP-SELEX_ID-2462",
11,
{
{866, 2360, 27, 2181, 18, 351, 13, 0, 54, 279, 618},
{285, 2181, 2181, 7, 1843, 2181, 9, 0, 1079, 1972, 778},
{886, 512, 27, 52, 543, 57, 0, 2181, 773, 697, 494},
{145, 88, 4, 59, 2181, 4, 2181, 0, 2181, 2181, 291},
}
},
{
"TFAP2E_dimeric_HT-SELEX_ID-3330",
12,
{
{875, 1495, 110, 0, 0, 95, 1114, 2976, 382, 0, 238, 1833},
{1616, 1116, 6449, 6449, 6449, 2240, 2423, 1582, 0, 214, 6449, 1163},
{328, 6449, 2122, 0, 65, 1148, 2193, 1820, 6449, 6449, 2440, 2231},
{6449, 224, 376, 0, 1230, 2966, 719, 71, 20, 0, 462, 1222},
}
},
{
"CPEB1_ssDNA-binding_HT-SELEX_ID-0749",
8,
{
{9764, 14398, 81, 14398, 14398, 14398, 14398, 9703},
{954, 233, 0, 0, 0, 16, 0, 1692},
{4634, 2389, 63, 185, 91, 507, 84, 4695},
{3221, 380, 14398, 86, 679, 423, 0, 2706},
}
},
{
"TCF12_NEUROG2_composite_CAP-SELEX_ID-2452",
12,
{
{650, 3510, 2225, 69, 3510, 62, 546, 8, 0, 62, 406, 1085},
{825, 1375, 1286, 3510, 34, 2782, 3510, 13, 5, 1664, 2207, 1010},
{1040, 2083, 322, 2, 71, 685, 207, 36, 3510, 1395, 1175, 835},
{995, 663, 83, 5, 55, 3510, 7, 3510, 0, 3510, 3510, 581},
}
},
{
"ETV4_RFX3_composite_CAP-SELEX_ID-1746",
16,
{
{48, 63, 16, 22, 275, 275, 52, 21, 8, 7, 52, 38, 3, 3, 275, 49},
{114, 212, 35, 16, 44, 76, 68, 70, 3, 17, 92, 10, 192, 174, 13, 20},
{97, 90, 275, 275, 99, 48, 275, 56, 275, 38, 32, 275, 29, 16, 56, 57},
{16, 51, 7, 18, 53, 130, 38, 129, 3, 275, 275, 18, 84, 101, 50, 150},
}
},
{
"FOXO1_SPDEF_composite_CAP-SELEX_ID-1113",
13,
{
{187, 138, 37, 114, 8, 4, 308, 39, 86, 0, 79, 82, 112},
{29, 169, 237, 308, 0, 9, 0, 22, 16, 31, 33, 0, 40},
{39, 129, 70, 77, 308, 308, 0, 0, 308, 11, 77, 98, 82},
{121, 56, 5, 44, 10, 0, 51, 308, 9, 308, 231, 127, 196},
}
},
{
"HOXC11_MEIS3_spacing_CAP-SELEX_ID-2669",
16,
{
{327, 200, 365, 652, 35, 1301, 1301, 1301, 386, 271, 69, 110, 221, 24, 1301, 393},
{314, 515, 935, 93, 77, 239, 81, 166, 394, 668, 493, 17, 338, 1301, 210, 355},
{558, 137, 102, 649, 43, 142, 44, 81, 282, 315, 32, 1301, 25, 12, 298, 264},
{102, 786, 185, 46, 1301, 700, 154, 166, 239, 47, 1301, 26, 1301, 19, 276, 289},
}
},
{
"NFATC4_HOXB5_composite_CAP-SELEX_ID-2214",
13,
{
{4, 16, 103, 103, 4, 8, 44, 0, 18, 103, 103, 91, 46},
{43, 0, 1, 0, 7, 1, 44, 11, 24, 23, 5, 4, 27},
{24, 0, 28, 3, 2, 89, 31, 103, 103, 18, 14, 2, 18},
{32, 103, 7, 10, 103, 14, 59, 9, 28, 26, 9, 12, 12},
}
},
{
"CREB3L4_ELK3_composite_CAP-SELEX_ID-1544",
12,
{
{50, 488, 15, 2, 20, 0, 0, 488, 488, 63, 186, 82},
{180, 1, 488, 9, 191, 0, 0, 455, 100, 290, 313, 111},
{194, 43, 14, 488, 0, 488, 488, 10, 147, 488, 271, 182},
{63, 12, 23, 2, 488, 4, 106, 22, 147, 105, 488, 114},
}
},
{
"NFATC1_HOXB5_composite_CAP-SELEX_ID-2212",
13,
{
{47, 42, 384, 394, 20, 65, 32, 2, 9, 388, 396, 378, 203},
{91, 20, 0, 4, 36, 1, 70, 49, 67, 27, 42, 44, 84},
{73, 43, 73, 41, 37, 335, 55, 396, 402, 67, 37, 39, 40},
{188, 345, 8, 16, 392, 54, 321, 18, 54, 98, 29, 58, 71},
}
},
{
"HSFY2_dimeric_HT-SELEX_ID-0145",
9,
{
{1877, 2499, 185, 1236, 0, 5948, 5948, 10, 751},
{906, 105, 158, 5948, 0, 7, 35, 4409, 989},
{792, 593, 87, 794, 5948, 7, 184, 95, 5948},
{4071, 5948, 5948, 13, 27, 57, 192, 1539, 774},
}
},
{
"TCF15_dimeric_HT-SELEX_ID-1412",
10,
{
{5466, 14442, 0, 14442, 0, 14442, 0, 0, 923, 2312},
{3512, 3871, 14442, 0, 7460, 1196, 132, 0, 3304, 4417},
{3210, 2248, 0, 137, 616, 5369, 0, 14442, 5191, 1849},
{2253, 612, 0, 0, 6982, 0, 14442, 0, 5024, 5864},
}
},
{
"PBX4_HOXA10_composite_CAP-SELEX_ID-1022",
10,
{
{258, 255, 517, 31, 517, 517, 517, 32, 31, 517},
{517, 517, 24, 0, 170, 26, 19, 8, 517, 84},
{135, 121, 111, 0, 0, 0, 4, 8, 0, 57},
{245, 140, 0, 517, 49, 66, 0, 517, 27, 94},
}
},
{
"IRF8_FLI1_composite_CAP-SELEX_ID-2075",
15,
{
{147, 60, 61, 584, 584, 584, 83, 90, 7, 188, 584, 584, 636, 88, 168},
{151, 407, 93, 124, 96, 19, 584, 584, 3, 19, 12, 47, 404, 259, 107},
{179, 110, 584, 217, 101, 30, 186, 12, 584, 584, 14, 8, 584, 144, 226},
{106, 177, 54, 93, 274, 38, 18, 16, 1, 20, 28, 243, 47, 325, 82},
}
},
{
"FOXA2_ONECUT1_composite_CAP-SELEX_ID-1802",
14,
{
{40, 23, 175, 175, 175, 6, 175, 85, 175, 22, 25, 75, 175, 23},
{31, 71, 174, 32, 3, 122, 16, 13, 10, 14, 175, 10, 9, 22},
{175, 24, 5, 16, 5, 3, 27, 56, 26, 10, 7, 99, 6, 7},
{43, 175, 27, 23, 25, 53, 33, 21, 18, 175, 34, 6, 9, 175},
}
},
{
"XPA_unknown_HT-SELEX_ID-3863",
11,
{
{176, 119, 800, 5, 40, 135, 3, 800, 0, 800, 102},
{345, 800, 205, 800, 800, 66, 800, 116, 800, 330, 436},
{186, 146, 93, 0, 43, 166, 0, 79, 0, 174, 81},
{93, 131, 46, 0, 16, 800, 45, 75, 0, 91, 181},
}
},
{
"OLIG3_dimeric_HT-SELEX_ID-3135",
10,
{
{278, 119, 30, 278, 6, 146, 0, 8, 1, 4},
{48, 74, 278, 6, 6, 278, 0, 0, 13, 65},
{46, 82, 0, 16, 278, 24, 30, 278, 15, 55},
{29, 2, 15, 40, 190, 17, 278, 0, 278, 278},
}
},
{
"GATA4_TEAD4_spacing_CAP-SELEX_ID-2647",
14,
{
{68, 19, 68, 6, 9, 27, 16, 28, 19, 68, 2, 14, 9, 6},
{19, 3, 8, 3, 68, 3, 23, 6, 68, 4, 5, 5, 68, 68},
{13, 5, 1, 3, 1, 34, 17, 30, 13, 7, 1, 7, 7, 5},
{68, 68, 6, 68, 4, 68, 12, 4, 5, 3, 68, 54, 14, 14},
}
},
{
"GSC_TBX20_composite_CAP-SELEX_ID-1893",
12,
{
{1698, 949, 539, 403, 3339, 380, 4612, 4612, 232, 390, 284, 280},
{929, 1846, 2873, 377, 2747, 114, 0, 22, 135, 4612, 4612, 295},
{1110, 4612, 283, 4612, 503, 155, 172, 39, 476, 2917, 505, 3795},
{874, 1139, 4612, 246, 4612, 4612, 58, 47, 4612, 590, 1769, 241},
}
},
{
"CREB3_dimeric_HT-SELEX_ID-3203",
12,
{
{241, 372, 413, 204, 1553, 17, 11, 0, 330, 76, 723, 453},
{414, 114, 1553, 1553, 0, 1553, 3, 106, 330, 161, 831, 564},
{316, 1553, 110, 276, 31, 1, 1553, 0, 1553, 709, 239, 339},
{582, 341, 174, 226, 5, 26, 2, 1553, 183, 845, 319, 198},
}
},
{
"LMX1B_SOX11_composite_CAP-SELEX_ID-2116",
14,
{
{245, 81, 918, 918, 108, 292, 918, 918, 195, 918, 918, 465, 502, 193},
{162, 267, 86, 46, 65, 98, 12, 18, 918, 29, 68, 89, 229, 240},
{241, 51, 82, 45, 88, 301, 41, 66, 114, 55, 44, 30, 918, 402},
{271, 651, 81, 57, 918, 918, 19, 50, 230, 58, 154, 453, 223, 84},
}
},
{
"TFAP4_FLI1_composite_CAP-SELEX_ID-2469",
15,
{
{138, 219, 31, 26, 778, 575, 370, 115, 161, 778, 95, 327, 169, 52, 175},
{437, 778, 39, 51, 31, 28, 27, 200, 778, 310, 321, 778, 142, 34, 154},
{164, 60, 778, 778, 24, 21, 408, 45, 100, 160, 778, 307, 90, 778, 178},
{40, 52, 20, 45, 59, 203, 16, 578, 60, 64, 285, 159, 778, 125, 271},
}
},
{
"SHOX_TGIF2LX_composite_CAP-SELEX_ID-2412",
11,
{
{1455, 293, 334, 412, 40, 5977, 5977, 687, 2569, 5977, 1425},
{2997, 752, 114, 226, 5977, 37, 1302, 622, 1300, 588, 1234},
{1170, 145, 5977, 146, 18, 87, 546, 417, 891, 1012, 2120},
{355, 5977, 113, 5977, 206, 146, 593, 5977, 5977, 1133, 1197},
}
},
{
"HOXA3_EOMES_composite_CAP-SELEX_ID-0965",
13,
{
{238, 910, 910, 11, 27, 910, 338, 22, 72, 58, 118, 137, 910},
{63, 56, 3, 379, 54, 62, 220, 93, 212, 30, 154, 331, 66},
{11, 39, 20, 88, 679, 298, 910, 910, 95, 910, 131, 418, 325},
{910, 150, 8, 910, 231, 71, 266, 83, 910, 47, 507, 493, 181},
}
},
{
"ERG_FOXO1_composite_CAP-SELEX_ID-1709",
13,
{
{129, 173, 0, 0, 550, 568, 524, 36, 493, 511, 26, 520, 167},
{367, 388, 74, 38, 69, 112, 33, 397, 131, 172, 387, 90, 148},
{41, 18, 540, 544, 80, 0, 258, 0, 353, 213, 56, 169, 114},
{31, 9, 0, 91, 0, 0, 0, 452, 4, 54, 173, 39, 138},
}
},
{
"PAX1_HOXB2_composite_CAP-SELEX_ID-2258",
15,
{
{67, 28, 281, 353, 1, 30, 353, 50, 24, 157, 353, 33, 47, 50, 73},
{22, 129, 72, 6, 13, 76, 107, 42, 65, 353, 25, 249, 37, 206, 50},
{214, 17, 74, 58, 11, 0, 88, 353, 51, 50, 41, 16, 353, 146, 79},
{50, 224, 6, 41, 353, 353, 37, 10, 353, 116, 47, 104, 44, 47, 151},
}
},
{
"MSGN1_dimeric_HT-SELEX_ID-3149",
12,
{
{1190, 3096, 663, 0, 6373, 2424, 3766, 10, 0, 412, 514, 1388},
{2080, 576, 6373, 6373, 0, 627, 190, 287, 10, 1132, 3269, 1976},
{1615, 3277, 1613, 17, 374, 112, 814, 17, 6373, 3104, 1503, 1781},
{1488, 408, 726, 0, 0, 3950, 2607, 6373, 0, 3269, 3104, 1228},
}
},
{
"HOXB2_SOX15_spacing_CAP-SELEX_ID-1346",
17,
{
{201, 0, 201, 201, 50, 67, 58, 64, 86, 80, 48, 45, 37, 115, 201, 13, 27},
{0, 201, 3, 2, 0, 22, 68, 76, 40, 38, 63, 56, 122, 86, 42, 4, 101},
{13, 13, 11, 0, 3, 133, 133, 38, 44, 28, 58, 68, 31, 57, 26, 11, 38},
{20, 65, 2, 25, 150, 38, 8, 22, 29, 55, 32, 31, 79, 25, 27, 201, 201},
}
},
{
"GATA6_TBX21_composite_CAP-SELEX_ID-1870",
14,
{
{570, 99, 1480, 208, 1480, 1480, 103, 98, 114, 101, 450, 77, 1012, 469},
{336, 66, 99, 125, 161, 21, 222, 100, 283, 51, 488, 343, 86, 211},
{147, 1480, 175, 150, 110, 124, 1480, 1480, 183, 1480, 460, 597, 468, 390},
{427, 96, 100, 1480, 261, 104, 103, 98, 1480, 56, 1480, 463, 157, 409},
}
},
{
"ONECUT2_IRF7_composite_CAP-SELEX_ID-2235",
13,
{
{172, 618, 889, 889, 264, 29, 9, 889, 889, 889, 251, 164, 300},
{277, 126, 37, 26, 193, 889, 0, 14, 49, 98, 227, 292, 150},
{225, 271, 191, 48, 187, 41, 889, 18, 20, 51, 293, 112, 304},
{216, 99, 130, 48, 889, 7, 0, 14, 245, 120, 117, 597, 135},
}
},
{
"MAFG_dimeric_HT-SELEX_ID-3266",
10,
{
{193, 12, 434, 30, 81, 1946, 12, 1254, 374, 715},
{543, 23, 1946, 40, 28, 0, 1946, 158, 599, 158},
{64, 1946, 22, 0, 1946, 0, 146, 1946, 193, 756},
{1946, 7, 71, 1946, 533, 35, 695, 1050, 1346, 317},
}
},
{
"FOXC2_TGIF2LX_composite_CAP-SELEX_ID-1829",
14,
{
{90, 98, 123, 181, 181, 4, 181, 28, 3, 1, 181, 4, 181, 30},
{26, 59, 58, 47, 32, 61, 8, 20, 10, 0, 3, 181, 20, 61},
{46, 27, 13, 29, 32, 9, 97, 15, 1, 181, 5, 2, 60, 41},
{18, 122, 45, 29, 41, 181, 14, 181, 181, 28, 37, 23, 27, 48},
}
},
{
"MSX2_PAX5_composite_CAP-SELEX_ID-2199",
17,
{
{35, 24, 124, 152, 2, 21, 152, 19, 152, 1, 25, 7, 49, 12, 7, 99, 30},
{50, 89, 27, 32, 22, 46, 35, 152, 11, 114, 5, 152, 23, 70, 70, 10, 54},
{43, 26, 24, 19, 8, 41, 37, 9, 25, 2, 152, 33, 14, 5, 57, 53, 36},
{24, 63, 19, 13, 152, 152, 105, 58, 6, 37, 5, 4, 66, 81, 18, 0, 32},
}
},
{
"OTX2_FLI1_composite_CAP-SELEX_ID-2246",
14,
{
{47, 86, 0, 5, 350, 350, 119, 24, 92, 350, 52, 129, 350, 78},
{228, 350, 5, 9, 9, 16, 16, 91, 79, 232, 74, 123, 58, 96},
{62, 14, 350, 350, 5, 11, 231, 83, 350, 106, 63, 83, 112, 90},
{14, 11, 6, 11, 16, 79, 9, 152, 74, 75, 350, 350, 141, 86},
}
},
{
"GATA3_TEAD4_composite_CAP-SELEX_ID-1858",
15,
{
{102, 38, 167, 24, 167, 167, 26, 37, 66, 37, 167, 2, 40, 19, 16},
{64, 24, 31, 31, 19, 53, 75, 62, 8, 130, 6, 5, 1, 167, 167},
{13, 167, 20, 17, 15, 48, 46, 42, 101, 38, 6, 3, 17, 18, 0},
{56, 21, 34, 167, 35, 63, 21, 25, 15, 0, 4, 167, 127, 22, 46},
}
},
{
"ASCL2_dimeric_HT-SELEX_ID-3163",
10,
{
{993, 0, 993, 2, 290, 993, 27, 222, 193, 255},
{250, 993, 83, 993, 130, 124, 993, 7, 993, 124},
{232, 10, 116, 65, 993, 13, 11, 993, 114, 367},
{96, 33, 36, 83, 56, 33, 49, 0, 158, 247},
}
},
{
"YBX1_ssDNA-binding_HT-SELEX_ID-3344",
9,
{
{1864, 1264, 538, 6435, 2594, 0, 10617, 55, 0},
{4963, 446, 2910, 1736, 10617, 10617, 21, 3520, 10617},
{751, 10617, 194, 235, 0, 0, 2, 0, 0},
{5654, 1186, 10617, 4182, 611, 1784, 498, 7098, 0},
}
},
{
"HOXD12_ETV5_composite_CAP-SELEX_ID-2030",
15,
{
{38, 90, 26, 58, 224, 150, 38, 4, 69, 77, 9, 154, 224, 224, 81},
{109, 224, 41, 48, 18, 33, 24, 33, 154, 14, 15, 20, 6, 44, 47},
{59, 50, 224, 224, 27, 38, 224, 1, 28, 147, 10, 0, 13, 22, 37},
{18, 39, 31, 43, 21, 74, 0, 224, 33, 7, 224, 69, 24, 47, 59},
}
},
{
"FOSL1_dimeric_HT-SELEX_ID-3221",
11,
{
{168, 654, 0, 0, 972, 389, 91, 28, 972, 40, 200},
{208, 73, 26, 76, 168, 62, 66, 972, 10, 351, 374},
{383, 318, 0, 972, 33, 101, 109, 61, 45, 130, 232},
{213, 45, 972, 17, 83, 421, 972, 0, 3, 621, 167},
}
},
{
"GMEB2_dimeric_HT-SELEX_ID-0739",
8,
{
{34, 25, 239, 4, 0, 0, 239, 239},
{75, 10, 0, 239, 4, 21, 66, 84},
{109, 86, 5, 0, 239, 0, 12, 24},
{239, 239, 0, 0, 0, 239, 9, 5},
}
},
{
"GATA6_TBX21_composite_CAP-SELEX_ID-1869",
12,
{
{634, 1951, 454, 479, 24, 39, 162, 154, 1951, 286, 218, 521},
{211, 200, 501, 159, 336, 78, 197, 125, 12, 140, 1951, 66},
{671, 832, 1951, 1951, 50, 1951, 78, 580, 55, 138, 254, 584},
{435, 449, 394, 150, 1951, 17, 1951, 1951, 16, 1951, 155, 780},
}
},
{
"TFAP4_ETV4_composite_CAP-SELEX_ID-2467",
16,
{
{75, 171, 72, 66, 3, 10, 276, 276, 117, 13, 276, 50, 197, 51, 34, 74},
{73, 26, 176, 276, 14, 9, 16, 34, 53, 276, 18, 79, 276, 41, 8, 51},
{79, 105, 100, 28, 276, 276, 5, 26, 99, 5, 57, 276, 172, 46, 276, 66},
{50, 71, 34, 15, 7, 29, 11, 196, 7, 55, 41, 88, 63, 276, 46, 86},
}
},
{
"RFX5_TCF3_composite_CAP-SELEX_ID-2402",
13,
{
{163, 196, 204, 208, 556, 141, 12, 1808, 154, 100, 99, 294, 138},
{641, 87, 125, 317, 93, 1808, 1413, 15, 367, 116, 358, 119, 433},
{553, 1808, 243, 265, 1808, 386, 19, 205, 1808, 1808, 375, 1808, 379},
{452, 106, 1808, 1808, 331, 452, 396, 58, 570, 44, 1808, 106, 859},
}
},
{
"ATF6B_GABPA_composite_CAP-SELEX_ID-1454",
15,
{
{70, 89, 16, 16, 563, 518, 311, 30, 491, 112, 119, 134, 218, 511, 119},
{390, 512, 16, 25, 34, 40, 52, 163, 68, 543, 153, 169, 512, 174, 185},
{94, 5, 562, 558, 23, 32, 245, 32, 296, 165, 533, 150, 225, 241, 68},
{10, 26, 26, 21, 20, 128, 18, 395, 88, 77, 77, 506, 155, 147, 193},
}
},
{
"HOXD10_RUNX2_composite_CAP-SELEX_ID-2015",
13,
{
{244, 470, 76, 150, 139, 10, 470, 470, 123, 470, 470, 470, 182},
{41, 77, 470, 470, 29, 470, 51, 22, 37, 41, 44, 251, 194},
{99, 80, 76, 127, 470, 1, 13, 33, 33, 33, 7, 46, 35},
{86, 10, 50, 88, 32, 89, 4, 36, 470, 271, 40, 86, 58},
}
},
{
"FOXI1_ELK3_composite_CAP-SELEX_ID-1835",
12,
{
{196, 938, 283, 276, 0, 15, 938, 938, 938, 102, 938, 362},
{217, 76, 938, 938, 8, 25, 17, 49, 138, 938, 220, 188},
{139, 176, 174, 26, 938, 938, 0, 0, 618, 47, 390, 138},
{387, 148, 101, 26, 4, 609, 2, 60, 75, 567, 233, 250},
}
},
{
"PBX1_EN2_composite_CAP-SELEX_ID-2323",
14,
{
{27, 221, 221, 10, 26, 221, 221, 34, 83, 39, 221, 7, 58, 221},
{70, 4, 0, 4, 12, 2, 42, 69, 59, 221, 28, 33, 221, 80},
{12, 69, 10, 7, 38, 168, 37, 96, 27, 47, 111, 10, 17, 47},
{221, 24, 0, 221, 221, 15, 44, 22, 52, 65, 37, 221, 66, 58},
}
},
{
"ALX4_EOMES_spacing_CAP-SELEX_ID-0821",
17,
{
{1410, 1273, 45, 51, 890, 1109, 5733, 5733, 1038, 1349, 2797, 2051, 2212, 992, 1228, 232, 1650},
{2030, 1756, 2474, 3, 4030, 740, 0, 296, 2013, 717, 927, 856, 808, 1276, 870, 507, 1486},
{2102, 5733, 182, 5733, 221, 1196, 159, 394, 344, 690, 388, 757, 754, 1589, 601, 144, 1450},
{191, 3279, 3259, 34, 1703, 5733, 350, 296, 3720, 2977, 1621, 2070, 1958, 1876, 3034, 5733, 1147},
}
},
{
"MAFG_ATF7_composite_CAP-SELEX_ID-2143",
11,
{
{32, 7, 36, 9, 12, 196, 13, 60, 11, 161, 196},
{74, 5, 196, 12, 4, 5, 196, 46, 24, 196, 6},
{9, 196, 14, 2, 196, 4, 30, 196, 9, 38, 62},
{196, 7, 15, 196, 114, 4, 61, 31, 196, 46, 17},
}
},
{
"GATA6_TBX21_composite_CAP-SELEX_ID-1868",
11,
{
{1246, 332, 95, 46, 15, 497, 23, 1246, 326, 1246, 1246},
{144, 186, 52, 153, 12, 789, 58, 5, 127, 140, 138},
{572, 1246, 1246, 100, 1246, 39, 1246, 23, 89, 282, 389},
{339, 340, 76, 1246, 12, 1246, 79, 19, 1246, 282, 522},
}
},
{
"DMBX1_TEAD4_spacing_CAP-SELEX_ID-2609",
15,
{
{84, 258, 120, 372, 9, 64, 372, 372, 134, 372, 6, 273, 48, 65, 111},
{104, 175, 166, 163, 15, 99, 20, 47, 372, 8, 3, 9, 372, 372, 52},
{92, 372, 372, 42, 2, 32, 24, 132, 54, 45, 7, 117, 79, 13, 91},
{92, 121, 132, 75, 372, 372, 70, 76, 1, 1, 372, 372, 57, 220, 119},
}
},
{
"BHLHA15_dimeric_HT-SELEX_ID-3128",
10,
{
{697, 897, 47, 1504, 11, 445, 54, 0, 54, 202},
{281, 607, 1504, 33, 30, 1504, 4, 0, 610, 410},
{357, 591, 6, 33, 1504, 72, 0, 1504, 489, 316},
{170, 81, 33, 137, 467, 11, 1504, 0, 1015, 577},
}
},
{
"ETV4_FOXA1_composite_CAP-SELEX_ID-1733",
13,
{
{35, 48, 35, 18, 234, 55, 43, 7, 103, 87, 234, 50, 70},
{127, 234, 16, 9, 2, 2, 4, 45, 52, 60, 35, 234, 33},
{54, 3, 234, 234, 7, 0, 234, 13, 161, 109, 107, 56, 31},
{18, 15, 11, 20, 12, 179, 0, 234, 234, 234, 22, 89, 99},
}
},
{
"JUND_dimeric_HT-SELEX_ID-3213",
11,
{
{133, 490, 14, 49, 883, 16, 115, 11, 883, 174, 153},
{266, 30, 39, 114, 34, 883, 0, 883, 26, 471, 319},
{354, 393, 56, 883, 12, 62, 883, 20, 270, 93, 288},
{130, 61, 883, 62, 50, 133, 0, 150, 25, 883, 123},
}
},
{
"NR1I3_dimeric_HT-SELEX_ID-1423",
16,
{
{248, 5, 8, 74, 12, 248, 46, 57, 70, 70, 248, 0, 12, 61, 26, 248},
{16, 17, 0, 55, 248, 12, 75, 63, 46, 41, 23, 7, 1, 42, 248, 30},
{92, 248, 127, 158, 34, 174, 57, 91, 61, 64, 99, 248, 92, 101, 24, 183},
{11, 5, 248, 248, 94, 30, 70, 36, 70, 72, 2, 4, 248, 248, 81, 30},
}
},
{
"PBX4_HOXA1_composite_CAP-SELEX_ID-1021",
11,
{
{1008, 441, 929, 3648, 14, 1502, 3648, 3648, 40, 104, 3648},
{959, 1963, 1780, 199, 242, 2147, 859, 218, 154, 3648, 600},
{1252, 201, 476, 336, 57, 84, 381, 330, 10, 39, 376},
{430, 1685, 463, 87, 3648, 288, 167, 126, 3648, 363, 671},
}
},
{
"TGIF2_TBX21_composite_CAP-SELEX_ID-2499",
14,
{
{352, 432, 157, 1522, 601, 1522, 285, 182, 17, 42, 386, 113, 1522, 502},
{311, 462, 112, 99, 1522, 14, 278, 228, 111, 49, 209, 1522, 77, 367},
{520, 314, 1522, 456, 309, 138, 1522, 1522, 5, 1522, 134, 580, 446, 302},
{338, 1522, 66, 324, 472, 16, 442, 140, 1522, 64, 1522, 376, 186, 351},
}
},
{
"MAFF_NFATC1_composite_CAP-SELEX_ID-2134",
14,
{
{37, 27, 47, 54, 20, 39, 118, 8, 0, 4, 118, 118, 97, 47},
{20, 31, 15, 118, 37, 27, 5, 82, 0, 26, 7, 0, 20, 30},
{21, 10, 118, 30, 27, 118, 0, 6, 118, 118, 4, 12, 15, 19},
{39, 87, 15, 46, 118, 26, 21, 35, 8, 6, 7, 5, 9, 21},
}
},
{
"HOXD12_EOMES_composite_CAP-SELEX_ID-0991",
17,
{
{2679, 850, 41, 9, 5, 940, 60, 2753, 1035, 922, 1139, 786, 1659, 693, 1474, 204, 437},
{650, 781, 192, 1800, 19, 1099, 770, 4, 897, 409, 704, 403, 307, 1047, 460, 658, 206},
{543, 2582, 2728, 0, 2770, 220, 2637, 574, 246, 1102, 615, 477, 196, 430, 240, 684, 149},
{342, 870, 211, 964, 0, 1630, 289, 26, 589, 335, 309, 1101, 605, 598, 594, 1222, 1975},
}
},
{
"EN2_SIX6_composite_CAP-SELEX_ID-1699",
12,
{
{46, 84, 26, 8, 294, 0, 294, 294, 17, 43, 294, 84},
{82, 136, 8, 11, 0, 13, 26, 52, 14, 49, 177, 68},
{84, 294, 294, 6, 57, 0, 15, 37, 294, 84, 176, 90},
{82, 138, 3, 294, 1, 294, 57, 29, 9, 294, 178, 52},
}
},
{
"ETV4_FOXO1_composite_CAP-SELEX_ID-1736",
14,
{
{133, 205, 40, 35, 614, 352, 232, 74, 614, 614, 614, 51, 614, 183},
{308, 614, 20, 23, 13, 40, 32, 156, 238, 181, 74, 382, 90, 130},
{136, 54, 614, 614, 14, 18, 614, 57, 109, 74, 154, 42, 104, 111},
{37, 40, 30, 41, 32, 263, 0, 614, 110, 123, 110, 232, 148, 191},
}
},
{
"HSF5_dimeric_Methyl-HT-SELEX_ID-3425",
17,
{
{1122, 11888, 1, 31948, 31948, 0, 6548, 2120, 5217, 8994, 8163, 5325, 9060, 8915, 7643, 6988, 6004},
{14856, 154, 0, 0, 1, 15391, 3511, 12930, 6574, 6773, 8772, 7807, 5158, 7139, 11814, 12378, 9056},
{573, 19912, 31948, 4543, 264, 141, 17432, 1806, 4679, 13201, 8040, 13094, 10183, 7704, 4937, 7867, 8043},
{17092, 0, 0, 56, 214, 16419, 4456, 15091, 15478, 2980, 6973, 5722, 7546, 8190, 7554, 4714, 8844},
}
},
{
"GSX2_TBX4_composite_CAP-SELEX_ID-1910",
14,
{
{308, 1117, 284, 33, 24, 17, 382, 165, 1117, 1117, 202, 464, 562, 290},
{160, 124, 339, 83, 235, 9, 515, 146, 27, 60, 125, 200, 132, 299},
{395, 309, 1117, 1117, 23, 1117, 81, 114, 153, 86, 181, 634, 555, 338},
{254, 225, 214, 55, 1117, 23, 1117, 1117, 49, 55, 1117, 1117, 195, 191},
}
},
{
"MAFG_ELF1_composite_CAP-SELEX_ID-2144",
14,
{
{22, 50, 48, 55, 101, 73, 31, 6, 3, 12, 8, 13, 101, 4},
{31, 52, 19, 19, 3, 15, 5, 15, 9, 101, 0, 5, 26, 52},
{26, 17, 101, 101, 10, 4, 71, 5, 101, 0, 15, 101, 10, 29},
{22, 7, 13, 31, 25, 28, 26, 101, 3, 4, 101, 26, 1, 17},
}
},
{
"FOXI1_ETV4_composite_CAP-SELEX_ID-1839",
15,
{
{26, 77, 10, 106, 46, 18, 9, 7, 14, 135, 135, 135, 6, 135, 43},
{55, 24, 81, 10, 2, 135, 135, 9, 17, 43, 61, 16, 98, 17, 39},
{19, 58, 14, 15, 13, 12, 7, 135, 50, 4, 6, 26, 1, 23, 24},
{35, 17, 54, 135, 135, 10, 5, 1, 135, 25, 33, 18, 38, 22, 29},
}
},
{
"POU4F3_CREM_composite_CAP-SELEX_ID-2376",
17,
{
{4, 52, 0, 7, 7, 3, 35, 4, 18, 13, 22, 9, 35, 18, 4, 26, 22},
{12, 9, 52, 8, 0, 52, 0, 18, 9, 21, 21, 17, 0, 4, 8, 4, 0},
{52, 21, 12, 52, 11, 21, 4, 0, 13, 9, 0, 0, 9, 13, 31, 4, 4},
{41, 12, 13, 0, 52, 2, 13, 30, 13, 9, 9, 27, 9, 18, 9, 18, 27},
}
},
{
"FOXC2_ELK3_composite_CAP-SELEX_ID-1824",
17,
{
{97, 187, 90, 69, 66, 111, 290, 290, 168, 24, 145, 59, 290, 290, 290, 21, 290},
{85, 54, 201, 221, 39, 30, 23, 16, 24, 125, 47, 66, 123, 46, 43, 186, 36},
{55, 103, 55, 6, 290, 290, 9, 0, 122, 30, 145, 16, 17, 52, 22, 9, 25},
{53, 83, 53, 12, 12, 63, 35, 81, 40, 111, 13, 165, 92, 37, 30, 104, 21},
}
},
{
"GSC2_TEAD4_spacing_CAP-SELEX_ID-2653",
14,
{
{68, 208, 258, 91, 78, 350, 350, 87, 350, 12, 163, 9, 26, 147},
{46, 142, 187, 143, 81, 168, 19, 350, 2, 0, 3, 350, 350, 43},
{138, 577, 92, 63, 49, 183, 182, 33, 31, 2, 53, 22, 8, 56},
{98, 175, 143, 350, 350, 127, 29, 3, 0, 350, 350, 11, 108, 105},
}
},
{
"IRF8_TEAD4_spacing_CAP-SELEX_ID-2681",
17,
{
{10, 8, 132, 132, 132, 11, 29, 47, 48, 45, 44, 25, 30, 65, 70, 132, 27},
{132, 7, 1, 7, 2, 132, 49, 18, 32, 30, 33, 49, 59, 16, 132, 25, 41},
{4, 132, 8, 1, 4, 29, 4, 34, 16, 29, 21, 32, 18, 45, 42, 38, 15},
{29, 2, 4, 31, 8, 7, 50, 33, 35, 29, 34, 25, 25, 5, 26, 26, 132},
}
},
{
"TEAD4_EOMES_composite_CAP-SELEX_ID-1047",
11,
{
{286, 98, 832, 832, 0, 12, 4, 114, 295, 199, 832},
{0, 246, 132, 6, 49, 51, 350, 45, 326, 390, 112},
{546, 832, 0, 0, 155, 832, 0, 832, 146, 832, 104},
{161, 19, 282, 37, 832, 51, 483, 63, 832, 508, 171},
}
},
{
"CEBPD_ETV5_composite_CAP-SELEX_ID-1518",
17,
{
{75, 70, 53, 16, 17, 134, 134, 56, 2, 21, 84, 21, 69, 57, 134, 134, 18},
{9, 134, 134, 20, 18, 18, 24, 7, 11, 1, 8, 98, 27, 134, 36, 23, 33},
{23, 56, 13, 134, 134, 10, 30, 69, 0, 39, 32, 22, 134, 50, 16, 13, 13},
{27, 26, 19, 12, 20, 14, 75, 2, 121, 73, 9, 36, 21, 57, 14, 35, 70},
}
},
{
"FOXA2_GABPA_composite_CAP-SELEX_ID-1801",
16,
{
{23, 62, 34, 43, 0, 3, 77, 56, 14, 5, 77, 77, 77, 11, 77, 26},
{21, 16, 43, 77, 4, 3, 0, 0, 3, 34, 30, 55, 19, 39, 18, 15},
{17, 15, 20, 8, 77, 77, 1, 1, 63, 29, 26, 24, 21, 11, 40, 20},
{16, 14, 9, 5, 3, 11, 0, 21, 3, 77, 18, 27, 28, 38, 21, 16},
}
},
{
"FLI1_TEAD4_composite_CAP-SELEX_ID-1795",
13,
{
{669, 358, 427, 528, 247, 1407, 1080, 1407, 0, 1407, 306, 172, 571},
{146, 1407, 1407, 234, 623, 80, 327, 13, 29, 38, 1407, 1407, 137},
{304, 454, 78, 1407, 1407, 238, 31, 38, 0, 836, 355, 151, 269},
{287, 185, 51, 663, 351, 66, 20, 12, 1407, 1030, 130, 429, 429},
}
},
{
"TFAP2C_DLX3_spacing_CAP-SELEX_ID-1287",
17,
{
{260, 103, 0, 5, 18, 90, 451, 416, 14, 55, 0, 1022, 246, 253, 216, 249, 134},
{316, 440, 1022, 1022, 341, 296, 286, 60, 41, 510, 1022, 204, 268, 220, 351, 265, 489},
{252, 582, 70, 16, 194, 333, 231, 605, 1022, 1022, 203, 377, 88, 376, 222, 378, 13},
{194, 66, 11, 228, 468, 303, 54, 8, 7, 55, 187, 192, 419, 173, 232, 129, 532},
}
},
{
"NFATC4_NKX2-6_spacing_CAP-SELEX_ID-2714",
14,
{
{22, 5, 50, 178, 178, 178, 129, 74, 37, 178, 56, 32, 34, 90},
{67, 13, 6, 18, 8, 36, 13, 18, 178, 12, 178, 8, 67, 27},
{10, 178, 178, 8, 13, 13, 19, 30, 18, 23, 12, 35, 15, 45},
{79, 15, 19, 12, 11, 34, 16, 57, 87, 47, 32, 178, 178, 16},
}
},
{
"ETV4_TGIF2LX_composite_CAP-SELEX_ID-1751",
13,
{
{97, 335, 163, 162, 29, 6, 474, 337, 18, 140, 134, 474, 102},
{109, 60, 474, 474, 12, 24, 61, 57, 11, 38, 474, 136, 125},
{180, 139, 231, 42, 474, 474, 39, 11, 474, 10, 234, 178, 133},
{89, 116, 61, 15, 7, 6, 26, 474, 0, 474, 81, 80, 114},
}
},
{
"ONECUT2_TGIF2LX_composite_CAP-SELEX_ID-2239",
13,
{
{97, 464, 52, 17, 61, 464, 30, 49, 61, 464, 61, 464, 66},
{104, 29, 28, 321, 22, 12, 55, 125, 42, 57, 464, 63, 111},
{120, 48, 19, 10, 464, 17, 21, 27, 464, 98, 51, 191, 169},
{142, 47, 464, 143, 70, 26, 464, 464, 47, 180, 97, 101, 118},
}
},
{
"HOXC11_TBX20_composite_CAP-SELEX_ID-2002",
17,
{
{231, 111, 196, 465, 100, 794, 794, 794, 794, 146, 183, 118, 139, 307, 128, 576, 273},
{174, 267, 507, 30, 46, 77, 22, 55, 166, 235, 231, 230, 15, 370, 90, 105, 183},
{374, 30, 19, 329, 27, 57, 12, 26, 78, 151, 794, 163, 794, 247, 201, 218, 88},
{16, 528, 73, 115, 794, 337, 125, 80, 162, 264, 183, 794, 92, 794, 375, 156, 250},
}
},
{
"ETV5_TEAD4_composite_CAP-SELEX_ID-1758",
14,
{
{364, 98, 331, 108, 63, 38, 66, 87, 792, 209, 390, 75, 80, 315},
{95, 534, 80, 64, 792, 792, 14, 473, 264, 46, 47, 792, 792, 79},
{244, 77, 107, 54, 79, 66, 792, 226, 52, 48, 261, 148, 49, 219},
{88, 258, 792, 792, 589, 47, 15, 5, 286, 792, 792, 71, 263, 180},
}
},
{
"DRGX_TGIF2LX_spacing_CAP-SELEX_ID-2613",
14,
{
{179, 283, 1418, 1418, 82, 522, 1418, 335, 121, 75, 567, 93, 1418, 530},
{259, 1000, 349, 222, 137, 514, 159, 513, 642, 46, 125, 1418, 88, 313},
{149, 169, 247, 150, 72, 307, 393, 531, 46, 1418, 77, 140, 121, 246},
{832, 418, 226, 130, 1418, 1418, 284, 39, 1418, 46, 1418, 88, 127, 328},
}
},
{
"FOXN2_dimeric_HT-SELEX_ID-3369",
17,
{
{159, 122, 29, 45, 122, 50, 68, 152, 108, 157, 180, 87, 75, 530, 75, 57, 16},
{112, 174, 19, 530, 22, 82, 386, 128, 143, 118, 99, 193, 154, 44, 530, 16, 530},
{124, 106, 530, 21, 530, 50, 144, 172, 102, 116, 142, 121, 376, 62, 23, 530, 26},
{136, 128, 26, 44, 64, 530, 78, 78, 177, 139, 109, 129, 65, 56, 128, 31, 33},
}
},
{
"MBNL2_ssDNA-binding_HT-SELEX_ID-3778",
12,
{
{804, 231, 300, 126, 341, 447, 427, 380, 52, 369, 446, 735},
{649, 1600, 449, 3056, 2982, 283, 1736, 519, 3056, 2136, 762, 1278},
{480, 30, 3056, 3, 23, 144, 53, 3056, 37, 187, 242, 233},
{1123, 1456, 233, 222, 3056, 3056, 1320, 200, 112, 3056, 3056, 810},
}
},
{
"GSX2_ONECUT1_composite_CAP-SELEX_ID-1906",
12,
{
{1133, 127, 106, 426, 1133, 31, 560, 1133, 1133, 148, 238, 647},
{45, 82, 1133, 91, 118, 45, 133, 162, 78, 83, 673, 91},
{100, 113, 106, 1133, 63, 47, 22, 230, 60, 125, 296, 486},
{129, 1133, 251, 151, 127, 1133, 573, 242, 247, 1133, 1133, 148},
}
},
{
"PBX1_EN2_composite_CAP-SELEX_ID-2322",
10,
{
{124, 940, 940, 30, 106, 940, 940, 77, 940, 82},
{251, 56, 0, 8, 42, 7, 98, 250, 334, 940},
{49, 248, 6, 27, 158, 613, 109, 940, 169, 154},
{940, 54, 7, 940, 940, 52, 148, 105, 351, 614},
}
},
{
"HOXB13_EOMES_spacing_CAP-SELEX_ID-1119",
17,
{
{85, 61, 248, 329, 45, 462, 462, 462, 142, 98, 184, 462, 32, 462, 133, 105, 87},
{218, 204, 215, 15, 55, 27, 16, 90, 88, 126, 278, 89, 462, 22, 462, 192, 117},
{99, 34, 31, 133, 3, 33, 10, 30, 113, 56, 87, 173, 30, 140, 77, 56, 46},
{60, 163, 149, 45, 462, 201, 59, 146, 119, 462, 87, 96, 35, 19, 32, 108, 212},
}
},
{
"ELK1_TEAD4_spacing_CAP-SELEX_ID-2621",
17,
{
{72, 65, 61, 52, 346, 346, 220, 44, 117, 54, 63, 70, 65, 171, 187, 346, 5},
{159, 282, 58, 66, 29, 138, 76, 96, 26, 138, 161, 94, 122, 24, 346, 3, 5},
{75, 24, 346, 346, 45, 14, 126, 42, 115, 72, 51, 56, 84, 175, 64, 30, 3},
{40, 21, 61, 70, 28, 92, 52, 250, 87, 82, 72, 126, 75, 12, 16, 7, 346},
}
},
{
"IRX5_dimeric_HT-SELEX_ID-3081",
15,
{
{645, 318, 1152, 131, 94, 227, 793, 456, 603, 1878, 41, 1878, 339, 720, 430},
{343, 1878, 104, 304, 52, 246, 381, 466, 118, 129, 1878, 63, 688, 559, 467},
{422, 563, 725, 45, 1878, 163, 84, 466, 292, 306, 43, 314, 56, 1878, 322},
{468, 705, 377, 1878, 18, 1878, 621, 490, 865, 206, 73, 111, 1190, 278, 659},
}
},
{
"TGIF2_HOXB2_composite_CAP-SELEX_ID-2490",
11,
{
{4887, 6034, 1888, 855, 1897, 1714, 17376, 1669, 2858, 17376, 4513},
{3922, 11342, 6786, 777, 674, 17376, 45, 1510, 4232, 2406, 3482},
{5315, 3903, 1673, 17376, 213, 330, 774, 708, 1152, 2863, 5800},
{3253, 3572, 17376, 238, 17376, 214, 146, 17376, 17376, 5775, 3581},
}
},
{
"TFAP4_TGIF2LX_composite_CAP-SELEX_ID-2479",
11,
{
{745, 120, 1901, 187, 322, 39, 15, 1901, 83, 1901, 259},
{544, 1901, 168, 579, 1901, 36, 3, 140, 1901, 550, 603},
{260, 83, 144, 1901, 418, 30, 1901, 239, 183, 854, 674},
{351, 84, 177, 393, 142, 1901, 12, 2889, 496, 657, 365},
}
},
{
"ELK1_SOX11_composite_CAP-SELEX_ID-1685",
13,
{
{599, 608, 273, 133, 152, 1592, 1592, 99, 1592, 1592, 701, 703, 268},
{128, 1592, 1592, 214, 44, 145, 0, 1592, 162, 365, 377, 252, 498},
{355, 656, 85, 1592, 1592, 103, 0, 291, 141, 285, 122, 890, 552},
{511, 252, 64, 103, 507, 141, 59, 44, 461, 232, 892, 220, 274},
}
},
{
"NKX2-3_TEAD4_composite_CAP-SELEX_ID-2216",
13,
{
{59, 458, 177, 30, 30, 453, 468, 181, 478, 39, 214, 78, 89},
{420, 56, 442, 24, 101, 124, 40, 446, 56, 54, 37, 460, 440},
{18, 80, 23, 84, 4, 153, 103, 63, 73, 16, 108, 97, 41},
{252, 87, 34, 486, 473, 77, 58, 27, 40, 484, 448, 93, 213},
}
},
{
"POU2F2_dimeric_HT-SELEX_ID-3612",
12,
{
{393, 198, 307, 414, 946, 166, 946, 58, 72, 32, 946, 271},
{127, 138, 64, 946, 48, 42, 54, 173, 35, 946, 81, 123},
{114, 47, 946, 20, 157, 50, 58, 60, 946, 90, 181, 114},
{313, 946, 32, 42, 107, 946, 148, 946, 379, 355, 155, 439},
}
},
{
"DLX5_RUNX2_composite_CAP-SELEX_ID-1599",
10,
{
{1853, 724, 921, 613, 71, 1853, 1853, 115, 171, 1853},
{357, 1853, 1853, 650, 1853, 55, 29, 44, 103, 57},
{431, 651, 598, 1853, 23, 34, 69, 33, 32, 134},
{356, 583, 788, 413, 1089, 92, 45, 1853, 1853, 214},
}
},
{
"POU2F3_TGIF2LX_composite_CAP-SELEX_ID-2357",
15,
{
{282, 263, 1575, 183, 1513, 93, 1672, 106, 132, 198, 1491, 1549, 1650, 351, 318},
{222, 410, 136, 1658, 98, 380, 154, 216, 92, 1478, 343, 168, 148, 164, 360},
{170, 1630, 155, 190, 750, 246, 174, 76, 1617, 240, 176, 346, 200, 221, 509},
{1618, 205, 763, 268, 248, 982, 182, 1657, 463, 920, 998, 737, 236, 1288, 516},
}
},
{
"CREB1_ETV4_composite_CAP-SELEX_ID-1533",
16,
{
{82, 360, 78, 139, 140, 350, 519, 31, 137, 42, 28, 519, 271, 162, 72, 126},
{112, 24, 519, 75, 81, 519, 34, 228, 519, 39, 52, 40, 60, 63, 244, 118},
{132, 88, 95, 519, 108, 315, 70, 78, 49, 519, 519, 31, 26, 357, 80, 150},
{193, 47, 119, 70, 519, 164, 49, 182, 15, 16, 64, 48, 247, 33, 274, 124},
}
},
{
"NFATC1_OTP_spacing_CAP-SELEX_ID-2711",
16,
{
{55, 15, 3, 2, 107, 107, 107, 52, 32, 27, 107, 107, 2, 11, 107, 38},
{12, 34, 17, 7, 16, 4, 44, 23, 13, 43, 109, 27, 6, 24, 39, 25},
{25, 10, 107, 107, 16, 14, 8, 17, 11, 18, 45, 22, 12, 16, 13, 28},
{15, 73, 7, 9, 15, 5, 25, 15, 50, 64, 18, 18, 107, 107, 48, 16},
}
},
{
"DRGX_FOXD2_spacing_CAP-SELEX_ID-2610",
16,
{
{318, 512, 1552, 1552, 106, 373, 895, 640, 841, 136, 1552, 1552, 1552, 54, 1552, 539},
{448, 509, 404, 324, 433, 168, 101, 318, 168, 528, 543, 152, 111, 1552, 217, 330},
{396, 280, 496, 513, 168, 45, 656, 328, 711, 12, 25, 27, 234, 67, 312, 273},
{389, 1552, 431, 123, 1552, 1552, 54, 266, 168, 1552, 368, 94, 260, 337, 406, 409},
}
},
{
"BHLHA15_TBX21_composite_CAP-SELEX_ID-1491",
14,
{
{31, 14, 99, 11, 99, 227, 8, 7, 9, 7, 13, 33, 99, 49},
{35, 99, 11, 23, 11, 12, 1, 8, 32, 9, 84, 45, 19, 21},
{28, 17, 32, 29, 12, 23, 99, 99, 15, 99, 9, 99, 29, 5},
{6, 12, 11, 99, 6, 99, 4, 26, 99, 2, 99, 96, 39, 24},
}
},
{
"ATF4_ISX_composite_CAP-SELEX_ID-1448",
13,
{
{560, 75, 215, 1101, 64, 121, 68, 1101, 1101, 33, 494, 1101, 297},
{237, 86, 151, 55, 1101, 88, 256, 578, 40, 88, 457, 345, 269},
{238, 68, 1101, 108, 96, 1101, 21, 259, 58, 129, 515, 879, 307},
{66, 1101, 233, 82, 279, 88, 1101, 200, 71, 1101, 1101, 398, 227},
}
},
{
"TGIF2_ATF7_composite_CAP-SELEX_ID-2486",
14,
{
{17, 13, 6, 78, 9, 39, 7, 78, 21, 5, 26, 7, 78, 19},
{14, 7, 6, 0, 78, 4, 31, 40, 26, 5, 14, 78, 11, 22},
{26, 7, 78, 9, 9, 78, 14, 58, 4, 78, 7, 9, 16, 15},
{20, 78, 6, 1, 13, 20, 78, 27, 78, 4, 78, 12, 21, 22},
}
},
{
"MAFA_FLI1_composite_CAP-SELEX_ID-2124",
14,
{
{12, 16, 6, 7, 6, 9, 47, 4, 5, 4, 47, 32, 17, 4},
{8, 14, 6, 47, 4, 0, 10, 47, 2, 9, 5, 7, 7, 11},
{10, 11, 47, 5, 9, 47, 8, 1, 47, 47, 7, 5, 29, 7},
{17, 47, 4, 9, 47, 7, 3, 4, 5, 11, 7, 14, 4, 25},
}
},
{
"HOXB13_EOMES_composite_CAP-SELEX_ID-1118",
15,
{
{486, 110, 70, 32, 21, 210, 81, 132, 185, 486, 43, 486, 486, 486, 219},
{96, 88, 97, 117, 7, 127, 239, 120, 187, 18, 29, 29, 6, 89, 90},
{217, 188, 486, 20, 486, 139, 247, 66, 7, 98, 23, 41, 17, 43, 71},
{153, 100, 91, 486, 24, 486, 158, 169, 108, 63, 486, 225, 86, 90, 107},
}
},
{
"TGIF2_TBX21_composite_CAP-SELEX_ID-2497",
11,
{
{5312, 17415, 6230, 1056, 28, 18, 4732, 591, 17415, 11495, 5775},
{4819, 1303, 7493, 5277, 771, 7, 1054, 17415, 152, 5104, 3742},
{4232, 3140, 17415, 17415, 0, 17415, 755, 6386, 1400, 4612, 3621},
{3052, 1619, 7589, 2219, 17415, 21, 17415, 2590, 470, 5920, 4278},
}
},
{
"TGIF2_SOX11_composite_CAP-SELEX_ID-2496",
11,
{
{1113, 3143, 297, 3143, 3143, 523, 318, 3143, 194, 3143, 646},
{737, 207, 3143, 119, 372, 120, 113, 394, 3143, 324, 658},
{1019, 261, 383, 179, 344, 61, 3143, 365, 176, 734, 1086},
{274, 314, 527, 176, 440, 3143, 240, 1486, 178, 357, 754},
}
},
{
"VAX1_GCM1_composite_CAP-SELEX_ID-2514",
15,
{
{104, 170, 518, 518, 122, 83, 518, 26, 226, 260, 161, 6, 12, 135, 169},
{145, 108, 96, 33, 90, 99, 23, 48, 60, 518, 46, 12, 6, 239, 93},
{136, 74, 174, 66, 168, 284, 143, 45, 292, 298, 518, 518, 518, 96, 147},
{133, 518, 151, 88, 518, 234, 17, 518, 4, 245, 215, 19, 22, 279, 109},
}
},
{
"POU2F3_SOX11_composite_CAP-SELEX_ID-2355",
16,
{
{50, 53, 69, 47, 40, 46, 144, 42, 144, 144, 5, 144, 144, 86, 65, 33},
{26, 25, 32, 12, 25, 144, 21, 15, 46, 3, 144, 8, 11, 38, 11, 46},
{26, 22, 30, 14, 144, 12, 53, 36, 63, 4, 4, 6, 5, 17, 78, 47},
{42, 91, 75, 96, 25, 36, 27, 144, 29, 9, 42, 4, 20, 144, 35, 18},
}
},
{
"GATA6_SOX11_composite_CAP-SELEX_ID-1867",
13,
{
{303, 1082, 88, 1082, 114, 1082, 1082, 13, 1082, 1082, 449, 376, 273},
{273, 946, 275, 138, 208, 77, 0, 1082, 50, 200, 172, 304, 315},
{311, 259, 1082, 151, 247, 105, 11, 128, 130, 124, 96, 706, 367},
{195, 976, 167, 89, 1082, 70, 16, 172, 42, 134, 633, 182, 127},
}
},
{
"GATA4_TBX20_composite_CAP-SELEX_ID-1859",
12,
{
{203, 298, 26, 715, 1, 715, 715, 35, 715, 309, 504, 167},
{154, 225, 51, 49, 22, 53, 57, 715, 62, 715, 715, 195},
{250, 20, 715, 25, 5, 20, 105, 119, 503, 365, 549, 121},
{108, 192, 31, 44, 715, 105, 89, 46, 52, 204, 522, 231},
}
},
{
"HELT_dimeric_HT-SELEX_ID-2768",
10,
{
{11, 23, 0, 54, 0, 5, 6, 0, 54, 0},
{14, 31, 54, 9, 54, 5, 29, 11, 30, 54},
{15, 23, 6, 13, 8, 54, 7, 54, 3, 1},
{14, 54, 13, 0, 0, 2, 54, 0, 6, 11},
}
},
{
"GMEB2_dimeric_HT-SELEX_ID-0252",
8,
{
{1790, 1289, 7714, 8, 33, 76, 7714, 3463},
{2710, 2894, 91, 7714, 19, 3252, 794, 4250},
{1021, 3133, 249, 0, 7714, 72, 1136, 854},
{7714, 7714, 77, 22, 18, 4461, 1242, 914},
}
},
{
"HOXD10_TEAD4_spacing_CAP-SELEX_ID-2675",
17,
{
{271, 188, 592, 1007, 276, 1293, 1381, 1334, 769, 447, 313, 349, 209, 585, 648, 1386, 189},
{226, 477, 766, 76, 118, 144, 132, 235, 154, 290, 401, 360, 421, 60, 1251, 40, 63},
{779, 132, 106, 370, 140, 129, 103, 71, 120, 186, 349, 325, 371, 699, 122, 135, 55},
{138, 902, 139, 217, 1386, 523, 140, 615, 371, 490, 350, 380, 412, 70, 251, 84, 1406},
}
},
{
"CREB3L4_TGIF2LX_composite_CAP-SELEX_ID-1549",
12,
{
{282, 451, 342, 1066, 63, 1066, 22, 128, 80, 181, 1066, 173},
{285, 518, 257, 638, 1066, 13, 1066, 81, 85, 1066, 104, 609},
{259, 396, 1066, 140, 37, 211, 60, 1066, 37, 191, 168, 270},
{240, 1066, 377, 398, 97, 16, 106, 29, 1066, 84, 97, 457},
}
},
{
"LMX1A_ELK3_composite_CAP-SELEX_ID-2104",
15,
{
{176, 129, 72, 76, 100, 394, 298, 184, 14, 394, 394, 34, 172, 394, 143},
{45, 264, 321, 47, 76, 59, 28, 162, 97, 61, 41, 21, 75, 24, 85},
{102, 91, 43, 394, 394, 31, 30, 394, 13, 80, 22, 17, 48, 71, 77},
{71, 77, 51, 88, 74, 55, 96, 197, 297, 83, 24, 394, 394, 81, 87},
}
},
{
"FOSL1_dimeric_HT-SELEX_ID-3222",
9,
{
{309, 448, 0, 14, 448, 0, 448, 24, 126},
{43, 20, 65, 13, 6, 301, 2, 448, 58},
{139, 152, 46, 448, 41, 0, 197, 64, 448},
{109, 19, 448, 44, 52, 147, 23, 27, 98},
}
},
{
"CREB5_SOX11_composite_CAP-SELEX_ID-1555",
14,
{
{666, 1778, 172, 1778, 1778, 230, 250, 1778, 90, 998, 387, 882, 1778, 345},
{411, 237, 1778, 269, 141, 65, 92, 116, 1778, 222, 713, 896, 473, 624},
{485, 320, 293, 288, 212, 6, 1778, 271, 326, 1778, 204, 344, 545, 278},
{216, 244, 436, 135, 105, 1778, 377, 141, 499, 78, 1778, 288, 1131, 532},
}
},
{
"MAF_ATF7_composite_CAP-SELEX_ID-2128",
13,
{
{485, 179, 444, 1201, 125, 433, 101, 508, 1201, 125, 14, 1201, 395},
{409, 576, 282, 103, 1201, 283, 195, 693, 93, 45, 1201, 94, 224},
{198, 64, 1201, 169, 268, 1201, 43, 15, 227, 1201, 27, 296, 211},
{110, 1201, 721, 175, 473, 70, 1201, 89, 246, 299, 22, 195, 372},
}
},
{
"CEBPE_TGIF2LX_composite_CAP-SELEX_ID-1525",
12,
{
{220, 1282, 125, 102, 650, 212, 44, 1282, 246, 1282, 145, 369},
{353, 390, 123, 75, 70, 838, 109, 96, 1282, 1, 982, 341},
{357, 1117, 101, 265, 1282, 70, 1282, 24, 13, 177, 634, 298},
{352, 140, 1282, 1282, 426, 1282, 55, 1184, 10, 14, 1282, 274},
}
},
{
"POU3F2_TGIF2LX_composite_CAP-SELEX_ID-2360",
14,
{
{23, 120, 22, 30, 24, 69, 120, 120, 3, 1, 79, 11, 120, 17},
{26, 13, 39, 6, 81, 15, 17, 27, 10, 9, 8, 120, 13, 28},
{11, 18, 14, 120, 28, 11, 18, 12, 2, 120, 6, 47, 47, 35},
{61, 24, 120, 15, 39, 51, 20, 20, 120, 20, 41, 10, 24, 41},
}
},
{
"MYBL1_MAX_spacing_CAP-SELEX_ID-1243",
17,
{
{87, 504, 504, 24, 45, 144, 132, 146, 151, 98, 134, 105, 125, 94, 158, 102, 2},
{203, 3, 21, 504, 404, 93, 155, 147, 101, 164, 136, 125, 117, 87, 104, 114, 504},
{54, 26, 18, 15, 504, 504, 39, 53, 165, 93, 135, 108, 168, 234, 123, 201, 0},
{300, 14, 16, 0, 192, 248, 178, 157, 87, 148, 99, 166, 94, 89, 119, 87, 3},
}
},
{
"MAFA_FOSB_composite_CAP-SELEX_ID-2125",
11,
{
{215, 54, 359, 81, 93, 920, 289, 79, 134, 920, 83},
{337, 65, 920, 110, 62, 375, 285, 48, 920, 53, 518},
{120, 920, 56, 34, 920, 74, 635, 122, 41, 114, 107},
{583, 25, 89, 920, 256, 308, 110, 920, 30, 40, 402},
}
},
{
"SREBF1_dimeric_HT-SELEX_ID-3113",
10,
{
{191, 163, 21, 542, 0, 41, 0, 26, 542, 21},
{96, 149, 542, 18, 542, 64, 209, 80, 104, 212},
{224, 67, 100, 272, 64, 542, 0, 542, 153, 88},
{31, 542, 0, 0, 55, 0, 542, 48, 253, 221},
}
},
{
"XBP1_HOXB5_composite_CAP-SELEX_ID-2550",
13,
{
{53, 380, 12, 30, 27, 113, 19, 159, 380, 69, 100, 380, 122},
{71, 17, 380, 12, 141, 21, 23, 380, 138, 95, 82, 117, 71},
{110, 56, 26, 380, 18, 380, 127, 52, 139, 44, 35, 111, 103},
{146, 33, 54, 4, 380, 9, 380, 87, 86, 380, 380, 147, 84},
}
},
{
"BARHL1_TBX4_composite_CAP-SELEX_ID-1471",
15,
{
{34, 28, 47, 44, 10, 44, 154, 51, 8, 16, 22, 59, 4, 71, 31},
{42, 154, 15, 52, 11, 13, 0, 20, 23, 41, 18, 25, 36, 20, 30},
{42, 21, 154, 27, 37, 52, 1, 154, 154, 27, 154, 22, 69, 84, 33},
{37, 61, 16, 154, 154, 154, 9, 23, 25, 154, 12, 96, 45, 22, 60},
}
},
{
"HOXD12_TGIF2LX_composite_CAP-SELEX_ID-2038",
14,
{
{140, 75, 189, 252, 55, 500, 500, 500, 122, 39, 197, 23, 500, 137},
{94, 177, 312, 47, 60, 90, 66, 315, 224, 15, 40, 500, 42, 146},
{226, 38, 99, 248, 21, 62, 55, 93, 24, 500, 38, 38, 79, 117},
{41, 323, 102, 61, 500, 194, 88, 68, 500, 35, 500, 43, 53, 101},
}
},
{
"POU2F3_SOX11_composite_CAP-SELEX_ID-2354",
15,
{
{45, 60, 176, 49, 41, 17, 176, 176, 176, 9, 176, 176, 129, 62, 34},
{32, 35, 17, 70, 27, 114, 21, 47, 4, 176, 6, 20, 34, 22, 49},
{32, 19, 20, 26, 176, 24, 40, 46, 10, 22, 17, 11, 25, 114, 66},
{67, 116, 24, 176, 51, 62, 62, 101, 9, 43, 4, 37, 176, 24, 27},
}
},
{
"IRX5_TBX20_composite_CAP-SELEX_ID-2083",
12,
{
{205, 278, 54, 278, 278, 41, 54, 5, 21, 50, 30, 242},
{36, 17, 278, 17, 44, 106, 31, 14, 2, 88, 72, 30},
{222, 50, 48, 49, 34, 278, 278, 6, 278, 15, 60, 37},
{278, 48, 49, 87, 111, 67, 65, 278, 7, 278, 117, 47},
}
},
{
"TFE3_CUX2_composite_CAP-SELEX_ID-2480",
12,
{
{6, 49, 0, 17, 5, 1, 49, 1, 11, 40, 49, 31},
{49, 8, 49, 10, 3, 4, 5, 39, 49, 17, 21, 11},
{0, 11, 0, 49, 8, 49, 3, 12, 16, 49, 23, 12},
{8, 3, 12, 4, 49, 4, 7, 49, 38, 18, 33, 49},
}
},
{
"ONECUT2_TGIF2LX_composite_CAP-SELEX_ID-2238",
12,
{
{196, 545, 45, 29, 228, 545, 15, 162, 545, 92, 545, 95},
{36, 38, 46, 484, 49, 53, 45, 290, 70, 545, 77, 135},
{255, 114, 57, 27, 545, 59, 1, 545, 70, 91, 240, 195},
{58, 48, 545, 61, 51, 69, 545, 211, 361, 99, 102, 121},
}
},
{
"ONECUT2_TGIF2LX_composite_CAP-SELEX_ID-2240",
12,
{
{82, 165, 106, 52, 15, 0, 348, 348, 58, 348, 348, 103},
{87, 183, 199, 3, 22, 348, 7, 64, 61, 235, 309, 90},
{90, 86, 76, 348, 0, 0, 90, 36, 50, 109, 173, 60},
{89, 108, 348, 14, 348, 4, 0, 64, 348, 122, 292, 95},
}
},
{
"HOXD3_SOX11_composite_CAP-SELEX_ID-2051",
14,
{
{139, 36, 365, 365, 60, 119, 365, 365, 7, 365, 365, 147, 227, 96},
{64, 199, 274, 98, 36, 80, 30, 9, 365, 22, 40, 40, 84, 93},
{105, 28, 104, 63, 50, 185, 87, 39, 31, 35, 29, 17, 365, 126},
{57, 166, 90, 41, 365, 365, 21, 32, 42, 47, 115, 217, 128, 49},
}
},
{
"HSF5_dimeric_HT-SELEX_ID-3426",
17,
{
{511, 1231, 16, 4309, 4309, 3, 667, 478, 928, 1256, 1047, 781, 1009, 1099, 1070, 899, 906},
{1562, 1777, 57, 60, 53, 2864, 487, 1670, 965, 955, 1277, 1197, 1062, 1141, 1533, 1604, 1346},
{549, 1288, 4309, 419, 238, 85, 2636, 420, 886, 1488, 1117, 1464, 1290, 1107, 829, 1163, 1099},
{2747, 13, 23, 24, 187, 1357, 519, 1742, 1530, 610, 867, 867, 948, 963, 877, 643, 958},
}
},
{
"NKX2-3_TGIF2LX_composite_CAP-SELEX_ID-2217",
12,
{
{81, 186, 49, 304, 55, 25, 13, 64, 304, 35, 304, 36},
{109, 304, 304, 83, 304, 50, 20, 36, 9, 304, 60, 120},
{55, 148, 28, 30, 28, 26, 0, 304, 8, 37, 96, 89},
{59, 93, 82, 91, 37, 304, 304, 17, 114, 19, 52, 59},
}
},
{
"IRX5_dimeric_Methyl-HT-SELEX_ID-3080",
15,
{
{136, 22, 142, 18, 15, 95, 94, 64, 91, 200, 6, 163, 55, 65, 30},
{23, 239, 19, 239, 49, 65, 43, 65, 45, 32, 239, 4, 239, 24, 45},
{31, 42, 239, 3, 239, 20, 29, 56, 20, 37, 11, 239, 9, 239, 10},
{49, 69, 25, 181, 39, 144, 73, 53, 82, 39, 105, 39, 145, 29, 155},
}
},
{
"HOXC11_RUNX2_composite_CAP-SELEX_ID-1996",
14,
{
{35, 41, 100, 12, 150, 150, 150, 150, 55, 102, 113, 55, 150, 72},
{32, 109, 5, 88, 14, 0, 1, 25, 150, 150, 56, 150, 27, 18},
{20, 9, 50, 6, 23, 13, 9, 13, 14, 28, 150, 47, 58, 37},
{63, 23, 40, 150, 82, 9, 7, 10, 54, 67, 46, 62, 67, 23},
}
},
{
"BATF_dimeric_HT-SELEX_ID-3231",
10,
{
{90, 218, 430, 20, 0, 430, 0, 430, 3, 85},
{96, 211, 124, 236, 89, 114, 430, 0, 430, 57},
{178, 122, 171, 37, 430, 82, 11, 113, 41, 194},
{65, 38, 22, 430, 0, 53, 125, 0, 28, 93},
}
},
{
"HOXA9_TEAD4_composite_CAP-SELEX_ID-1948",
12,
{
{370, 1963, 1963, 16, 72, 74, 164, 1963, 1963, 1210, 827, 1963},
{372, 323, 22, 166, 215, 757, 668, 495, 265, 1087, 433, 277},
{1963, 47, 10, 25, 1963, 228, 673, 338, 626, 1696, 543, 1334},
{347, 899, 81, 1963, 833, 904, 458, 540, 463, 1963, 1963, 270},
}
},
{
"IRX1_TBX20_composite_CAP-SELEX_ID-2081",
12,
{
{463, 467, 62, 127, 460, 396, 1815, 1815, 148, 1815, 1072, 312},
{473, 297, 384, 38, 316, 247, 71, 106, 1815, 254, 947, 264},
{574, 1815, 43, 1815, 150, 458, 224, 182, 160, 675, 448, 991},
{305, 610, 1815, 76, 1815, 714, 300, 159, 216, 423, 1815, 248},
}
},
{
"ELF1_TGIF2LX_composite_CAP-SELEX_ID-1647",
11,
{
{39, 27, 102, 2, 162, 15, 13, 162, 162, 26, 25},
{20, 14, 4, 162, 57, 17, 37, 29, 66, 29, 51},
{35, 162, 14, 11, 21, 162, 162, 33, 49, 162, 85},
{162, 14, 60, 11, 0, 15, 27, 49, 79, 17, 162},
}
},
{
"TCF4_dimeric_HT-SELEX_ID-0346",
10,
{
{182, 259, 24, 638, 0, 79, 0, 101, 66, 197},
{211, 122, 638, 37, 638, 638, 57, 295, 213, 123},
{81, 200, 41, 7, 49, 39, 0, 638, 158, 144},
{163, 55, 0, 155, 53, 64, 638, 182, 201, 174},
}
},
{
"PAX7_MYBL2_composite_CAP-SELEX_ID-2316",
12,
{
{97, 129, 374, 374, 155, 26, 71, 374, 21, 95, 374, 109},
{73, 89, 19, 17, 374, 374, 13, 45, 35, 73, 98, 93},
{87, 63, 39, 25, 61, 250, 374, 12, 11, 39, 75, 64},
{116, 374, 49, 9, 242, 299, 11, 156, 374, 374, 180, 107},
}
},
{
"EVX2_GMEB2_composite_CAP-SELEX_ID-1768",
12,
{
{43, 164, 18, 33, 19, 78, 164, 164, 8, 24, 164, 34},
{27, 31, 164, 12, 47, 164, 52, 36, 5, 47, 1, 28},
{32, 144, 38, 164, 51, 16, 80, 14, 4, 25, 12, 59},
{62, 31, 21, 5, 164, 130, 28, 12, 164, 164, 19, 43},
}
},
{
"SREBF1_dimeric_HT-SELEX_ID-3114",
10,
{
{215, 266, 19, 518, 34, 191, 56, 99, 518, 18},
{110, 239, 518, 25, 518, 213, 518, 518, 30, 332},
{175, 128, 44, 90, 74, 518, 44, 359, 80, 20},
{19, 518, 58, 0, 68, 14, 134, 72, 4, 186},
}
},
{
"HOXD12_TEAD3_composite_CAP-SELEX_ID-2035",
12,
{
{199, 143, 323, 413, 96, 827, 827, 827, 182, 536, 156, 129},
{222, 338, 504, 136, 209, 32, 419, 41, 88, 118, 827, 827},
{317, 100, 81, 414, 68, 119, 26, 5, 55, 262, 165, 139},
{89, 489, 170, 146, 827, 122, 12, 20, 827, 827, 91, 228},
}
},
{
"HOXD13_MEIS3_composite_CAP-SELEX_ID-2039",
12,
{
{222, 674, 133, 674, 674, 674, 127, 12, 268, 22, 674, 188},
{205, 166, 149, 195, 157, 231, 320, 7, 201, 674, 113, 159},
{44, 427, 108, 202, 132, 156, 21, 674, 36, 20, 142, 164},
{202, 138, 674, 264, 152, 121, 674, 0, 674, 29, 122, 163},
}
},
{
"POU2F2_FOXO1_composite_CAP-SELEX_ID-2350",
13,
{
{241, 590, 365, 764, 695, 1100, 182, 1100, 1100, 1100, 205, 1100, 311},
{271, 206, 206, 131, 1100, 100, 63, 97, 250, 219, 1100, 143, 194},
{144, 122, 88, 1100, 52, 131, 17, 79, 86, 288, 138, 189, 188},
{444, 510, 1100, 124, 141, 109, 1100, 154, 276, 612, 636, 185, 409},
}
},
{
"GATA6_FOXA1_composite_CAP-SELEX_ID-1864",
14,
{
{135, 95, 366, 51, 366, 366, 136, 12, 366, 366, 366, 14, 366, 114},
{99, 110, 209, 19, 46, 31, 52, 201, 125, 131, 37, 209, 68, 73},
{30, 366, 97, 14, 40, 102, 230, 10, 25, 66, 58, 27, 89, 80},
{103, 51, 138, 366, 56, 104, 44, 165, 53, 62, 79, 157, 77, 99},
}
},
{
"MYBL1_MAX_spacing_CAP-SELEX_ID-1244",
17,
{
{62, 385, 385, 11, 52, 145, 69, 123, 68, 110, 99, 77, 89, 111, 108, 104, 54},
{161, 0, 12, 385, 281, 26, 105, 144, 93, 79, 105, 87, 137, 74, 65, 74, 132},
{15, 25, 24, 16, 385, 385, 16, 24, 159, 77, 98, 133, 91, 127, 161, 119, 139},
{224, 11, 22, 8, 127, 127, 195, 94, 65, 118, 83, 88, 68, 73, 51, 88, 60},
}
},
{
"LMX1B_TEF_composite_CAP-SELEX_ID-2122",
14,
{
{50, 89, 309, 309, 9, 23, 309, 48, 228, 48, 309, 309, 65, 97},
{77, 131, 114, 39, 7, 35, 9, 309, 74, 223, 138, 50, 180, 83},
{72, 73, 111, 46, 6, 77, 125, 75, 309, 27, 65, 65, 84, 102},
{110, 309, 142, 40, 309, 309, 11, 163, 54, 309, 62, 63, 129, 26},
}
},
{
"BARHL1_TEAD4_composite_CAP-SELEX_ID-1473",
16,
{
{24, 51, 62, 2, 51, 21, 18, 31, 22, 70, 62, 62, 8, 21, 62, 14},
{3, 62, 4, 5, 8, 62, 62, 8, 9, 62, 52, 19, 4, 22, 40, 12},
{32, 16, 4, 4, 17, 9, 19, 10, 22, 62, 32, 13, 10, 8, 26, 25},
{2, 16, 2, 62, 62, 8, 23, 12, 8, 45, 17, 35, 62, 62, 34, 10},
}
},
{
"ETV5_FOXO1_composite_CAP-SELEX_ID-1753",
11,
{
{186, 395, 122, 40, 34, 490, 490, 490, 90, 490, 130},
{85, 490, 490, 8, 39, 41, 55, 93, 490, 185, 119},
{59, 270, 146, 490, 840, 9, 5, 285, 74, 191, 100},
{160, 222, 77, 0, 490, 18, 42, 37, 401, 188, 142},
}
},
{
"GATA5_TBX20_composite_CAP-SELEX_ID-1861",
11,
{
{134, 97, 29, 1, 10, 41, 43, 264, 78, 74, 202},
{75, 114, 53, 119, 12, 39, 57, 1, 46, 264, 42},
{130, 264, 264, 9, 264, 30, 93, 30, 61, 80, 264},
{80, 119, 70, 264, 17, 264, 264, 20, 264, 20, 336},
}
},
{
"BARHL1_MEF2C_composite_CAP-SELEX_ID-1466",
10,
{
{396, 203, 684, 196, 684, 684, 684, 48, 183, 322},
{684, 684, 411, 19, 0, 0, 28, 336, 18, 270},
{285, 341, 261, 20, 0, 7, 142, 28, 684, 684},
{257, 476, 523, 684, 102, 54, 405, 348, 108, 287},
}
},
{
"TGIF2_MYBL2_composite_CAP-SELEX_ID-2495",
11,
{
{138, 94, 563, 78, 563, 136, 273, 142, 33, 56, 67},
{171, 134, 130, 563, 22, 38, 563, 563, 13, 78, 154},
{143, 563, 130, 83, 168, 311, 168, 129, 563, 84, 45},
{563, 147, 358, 98, 27, 77, 97, 188, 16, 563, 563},
}
},
{
"GATA6_TGIF2LX_composite_CAP-SELEX_ID-1872",
12,
{
{129, 92, 99, 246, 63, 452, 30, 452, 17, 452, 452, 62},
{120, 117, 46, 25, 452, 50, 58, 90, 89, 188, 154, 129},
{120, 88, 452, 46, 74, 38, 452, 85, 34, 199, 251, 212},
{83, 452, 27, 207, 51, 96, 25, 75, 452, 219, 218, 49},
}
},
{
"POU3F2_MEIS3_spacing_CAP-SELEX_ID-2741",
14,
{
{23, 22, 8, 102, 1, 102, 7, 34, 102, 102, 21, 11, 67, 23},
{23, 21, 1, 11, 102, 13, 39, 54, 50, 20, 34, 27, 26, 26},
{22, 21, 102, 15, 3, 46, 34, 45, 56, 21, 23, 63, 37, 34},
{34, 102, 2, 35, 7, 13, 22, 102, 39, 25, 102, 38, 34, 19},
}
},
{
"CREB3L1_TBX4_composite_CAP-SELEX_ID-1543",
13,
{
{239, 88, 51, 29, 48, 247, 27, 23, 9, 32, 91, 104, 222},
{108, 128, 64, 69, 55, 34, 249, 6, 107, 9, 90, 221, 78},
{153, 237, 257, 40, 259, 67, 133, 265, 22, 261, 138, 218, 221},
{126, 98, 30, 254, 31, 120, 54, 13, 254, 26, 244, 175, 123},
}
},
{
"BARHL2_TGIF2LX_spacing_CAP-SELEX_ID-2575",
13,
{
{167, 89, 68, 277, 6, 506, 124, 506, 506, 506, 48, 189, 139},
{130, 97, 57, 49, 506, 43, 107, 92, 100, 132, 279, 114, 103},
{99, 46, 506, 22, 73, 193, 92, 96, 75, 226, 30, 506, 110},
{110, 506, 37, 229, 35, 103, 506, 209, 81, 443, 228, 176, 154},
}
},
{
"TCF23_dimeric_HT-SELEX_ID-2771",
12,
{
{35, 76, 69, 19, 126, 66, 128, 5, 0, 52, 36, 24},
{31, 42, 126, 126, 19, 41, 16, 16, 2, 77, 108, 41},
{24, 126, 54, 3, 53, 33, 80, 18, 126, 126, 40, 36},
{36, 43, 45, 2, 18, 126, 126, 126, 0, 49, 126, 25},
}
},
{
"PBX1_MEIS3_composite_CAP-SELEX_ID-2325",
11,
{
{243, 109, 180, 92, 17, 437, 437, 44, 40, 437, 147},
{437, 361, 57, 307, 437, 286, 296, 58, 437, 144, 158},
{244, 58, 437, 33, 0, 117, 174, 39, 29, 88, 56},
{209, 437, 58, 437, 14, 103, 124, 437, 48, 154, 76},
}
},
{
"GATA6_TBX6_composite_CAP-SELEX_ID-1871",
13,
{
{90, 29, 232, 23, 232, 232, 26, 73, 73, 48, 109, 40, 117},
{51, 15, 23, 33, 33, 20, 82, 38, 112, 32, 118, 48, 56},
{27, 232, 39, 35, 51, 45, 232, 232, 131, 232, 154, 73, 116},
{65, 19, 34, 232, 64, 30, 30, 19, 232, 45, 232, 71, 69},
}
},
{
"ONECUT2_ISX_composite_CAP-SELEX_ID-2236",
12,
{
{206, 680, 857, 857, 81, 50, 857, 857, 97, 210, 857, 241},
{203, 781, 257, 140, 202, 857, 110, 68, 63, 350, 244, 246},
{173, 459, 541, 200, 189, 67, 95, 66, 63, 302, 330, 208},
{274, 857, 269, 138, 857, 89, 81, 57, 857, 857, 353, 162},
}
},
{
"BARHL1_TBX6_composite_CAP-SELEX_ID-1472",
13,
{
{109, 46, 33, 30, 15, 90, 54, 234, 234, 155, 81, 94, 47},
{26, 62, 29, 83, 24, 131, 49, 7, 32, 54, 134, 52, 61},
{61, 187, 234, 29, 234, 56, 97, 27, 33, 180, 150, 234, 66},
{38, 54, 55, 234, 13, 234, 234, 24, 14, 234, 234, 79, 59},
}
},
{
"TGIF2_GCM1_composite_CAP-SELEX_ID-2489",
15,
{
{26, 90, 30, 40, 74, 22, 37, 19, 21, 37, 23, 51, 16, 123, 36},
{36, 30, 65, 14, 123, 15, 30, 17, 74, 32, 9, 38, 123, 18, 21},
{29, 33, 16, 83, 62, 86, 123, 123, 24, 31, 123, 23, 51, 39, 28},
{32, 10, 123, 12, 37, 37, 18, 23, 49, 123, 7, 123, 11, 18, 38},
}
},
{
"HOXA4_CREM_composite_CAP-SELEX_ID-1936",
10,
{
{184, 35, 79, 11, 68, 184, 17, 46, 184, 184},
{57, 184, 30, 32, 184, 1, 52, 96, 25, 118},
{98, 44, 184, 15, 24, 36, 24, 45, 43, 112},
{69, 53, 26, 184, 18, 5, 184, 184, 61, 104},
}
},
{
"FIGLA_EVX2_composite_CAP-SELEX_ID-1784",
10,
{
{123, 378, 75, 84, 3, 65, 378, 80, 210, 378},
{378, 69, 253, 198, 25, 38, 187, 48, 175, 159},
{134, 88, 378, 378, 0, 313, 298, 64, 182, 211},
{123, 98, 74, 48, 378, 5, 303, 378, 378, 206},
}
},
{
"ESR2_dimeric_HT-SELEX_ID-2762",
17,
{
{27, 28, 20, 23, 22, 97, 26, 32, 31, 18, 24, 25, 36, 32, 15, 12, 97},
{23, 28, 23, 18, 97, 16, 23, 19, 20, 39, 19, 30, 21, 18, 21, 5, 36},
{26, 97, 97, 18, 16, 25, 17, 20, 23, 21, 36, 21, 17, 23, 9, 97, 6},
{21, 24, 21, 97, 27, 20, 31, 26, 23, 18, 18, 22, 23, 24, 97, 11, 13},
}
},
{
"IRX1_dimeric_Methyl-HT-SELEX_ID-3076",
17,
{
{35, 133, 23, 73, 33, 106, 20, 44, 36, 34, 34, 54, 68, 51, 21, 23, 38},
{18, 30, 133, 12, 86, 76, 46, 29, 24, 32, 34, 23, 133, 13, 133, 25, 67},
{37, 60, 29, 133, 8, 133, 24, 30, 37, 26, 34, 32, 75, 83, 21, 133, 35},
{43, 35, 29, 27, 48, 62, 43, 30, 35, 41, 32, 25, 114, 31, 83, 17, 133},
}
},
{
"Sox11_ssDNA-binding_HT-SELEX_ID-0805",
15,
{
{305, 305, 0, 305, 305, 0, 0, 41, 0, 305, 0, 0, 0, 0, 1},
{0, 0, 305, 0, 0, 0, 1, 39, 305, 0, 0, 0, 0, 0, 14},
{0, 0, 0, 0, 0, 0, 0, 305, 0, 0, 305, 2, 305, 0, 5},
{0, 0, 0, 0, 0, 305, 305, 425, 1, 0, 99, 305, 0, 305, 305},
}
},
{
"Sox3_ssDNA-binding_HT-SELEX_ID-0814",
17,
{
{1057, 5752, 13, 12, 5752, 5752, 1, 0, 1153, 1, 5752, 6, 7, 4, 5752, 592, 2317},
{427, 82, 2, 1, 1, 2, 2, 2, 1382, 2865, 1, 6, 6, 5752, 4, 45, 303},
{2420, 253, 1, 5752, 4, 3, 1, 4032, 2155, 8, 2, 1365, 4, 2, 4, 247, 2402},
{1848, 289, 5752, 0, 2, 2, 5752, 1720, 1062, 2887, 1, 5752, 5752, 2, 4, 5752, 729},
}
},
{
"Sox17_ssDNA-binding_HT-SELEX_ID-0807",
15,
{
{441, 4, 35, 441, 441, 1, 200, 131, 12, 441, 1, 3, 0, 441, 32},
{12, 3, 0, 1, 13, 0, 12, 77, 441, 0, 1, 0, 441, 0, 12},
{16, 0, 441, 0, 10, 0, 18, 98, 8, 0, 102, 0, 0, 0, 23},
{35, 441, 0, 1, 0, 441, 241, 135, 34, 0, 441, 441, 10, 3, 441},
}
},
{
"Creb3l2_dimeric_HT-SELEX_ID-0369",
13,
{
{35, 5, 98, 0, 2857, 2, 17, 0, 26, 2988, 18, 33, 2804},
{354, 0, 3181, 3299, 3, 3322, 2, 1, 3383, 5, 714, 3426, 59},
{53, 3854, 10, 1, 1, 1, 3736, 1, 13, 27, 382, 34, 284},
{3038, 25, 4, 8, 0, 4, 0, 3333, 3, 10, 2358, 45, 73},
}
},
{
"Vdr_dimeric_HT-SELEX_ID-0733",
16,
{
{99, 225, 0, 1, 3, 0, 354, 21, 105, 46, 145, 0, 0, 1, 0, 420},
{32, 0, 2, 2, 2, 520, 0, 154, 183, 30, 0, 0, 0, 2, 500, 4},
{260, 166, 415, 66, 10, 3, 68, 14, 20, 372, 301, 420, 38, 6, 6, 38},
{2, 0, 0, 368, 400, 15, 12, 256, 101, 2, 0, 1, 366, 390, 23, 7},
}
},
{
"Sox1_ssDNA-binding_HT-SELEX_ID-0808",
15,
{
{1369, 2316, 0, 2316, 2316, 13, 1682, 782, 4, 2316, 0, 0, 0, 79, 222},
{396, 51, 2316, 12, 325, 0, 5, 508, 2316, 0, 0, 14, 0, 260, 329},
{356, 36, 0, 0, 0, 0, 359, 525, 51, 0, 244, 0, 2316, 58, 265},
{195, 85, 0, 7, 0, 2316, 634, 502, 33, 0, 2316, 2316, 0, 2316, 1499},
}
},
{
"Tp53_tetrameric_HT-SELEX_ID-0736",
17,
{
{7761, 0, 7918, 4585, 33, 129, 514, 2714, 4192, 3467, 2888, 7486, 23, 8666, 2682, 28, 371},
{7, 13200, 48, 60, 24, 1542, 11025, 2143, 1871, 1228, 85, 25, 12857, 23, 157, 125, 972},
{804, 0, 62, 438, 12932, 28, 772, 2095, 2988, 2932, 8363, 1394, 0, 71, 1283, 13534, 70},
{213, 8, 4, 5255, 216, 11821, 1435, 4388, 1653, 3586, 1190, 132, 5, 41, 7505, 110, 11850},
}
},
{
"Tp53_tetrameric_HT-SELEX_ID-0737",
17,
{
{7544, 10514, 45, 11931, 1710, 8, 244, 1228, 1145, 3851, 3584, 7104, 0, 12925, 1825, 327, 879},
{1037, 116, 19689, 204, 374, 2, 12014, 17286, 11875, 1474, 756, 26, 19350, 250, 118, 33, 3338},
{6563, 2433, 13, 653, 137, 20393, 109, 417, 2151, 9954, 17846, 8821, 4, 157, 89, 20549, 116},
{2268, 735, 837, 739, 18893, 0, 7106, 2642, 3774, 2118, 1546, 190, 1, 1155, 17864, 68, 17859},
}
},
{
"Rxra_dimeric_HT-SELEX_ID-0726",
12,
{
{899, 2, 0, 3, 0, 1681, 1, 11, 1925, 70, 1, 2},
{1, 0, 2, 4, 2113, 0, 193, 0, 6, 1709, 1701, 1179},
{1513, 2810, 2588, 24, 9, 539, 3, 3561, 2, 16, 15, 1},
{0, 1, 105, 2018, 26, 2, 2230, 4, 2, 3, 0, 646},
}
},
{
"Sox1_ssDNA-binding_HT-SELEX_ID-0811",
14,
{
{0, 0, 417, 417, 0, 190, 129, 112, 85, 417, 0, 0, 0, 417},
{8, 0, 0, 9, 27, 5, 55, 115, 182, 0, 0, 0, 417, 11},
{11, 417, 0, 0, 0, 122, 140, 43, 0, 14, 14, 12, 0, 0},
{417, 0, 0, 0, 417, 100, 93, 146, 158, 0, 417, 417, 0, 0},
}
},
{
"Atf4_dimeric_HT-SELEX_ID-0355",
14,
{
{598, 327, 90, 1024, 0, 1, 1114, 0, 0, 0, 1083, 1090, 0, 466},
{125, 37, 322, 89, 2, 0, 0, 437, 4, 1195, 0, 2, 156, 641},
{146, 927, 764, 67, 0, 1132, 0, 2, 1234, 0, 0, 0, 34, 55},
{177, 133, 202, 0, 1061, 3, 1, 969, 0, 49, 0, 0, 1019, 17},
}
},
{
"Foxj3_unknown_HT-SELEX_ID-0444",
11,
{
{782, 88, 18, 1, 782, 2, 782, 0, 782, 782, 20},
{29, 782, 1, 0, 0, 782, 0, 782, 0, 1, 3},
{156, 9, 782, 782, 2, 4, 0, 0, 0, 0, 11},
{33, 29, 0, 29, 10, 0, 2, 0, 14, 32, 782},
}
},
{
"Tcf21_dimeric_HT-SELEX_ID-0351",
14,
{
{55, 28, 171, 171, 0, 171, 0, 0, 0, 0, 0, 5, 50, 30},
{29, 76, 1, 10, 171, 1, 0, 171, 0, 0, 4, 23, 23, 49},
{70, 22, 23, 0, 0, 0, 171, 1, 0, 171, 20, 0, 80, 32},
{17, 46, 3, 0, 0, 0, 2, 1, 171, 0, 171, 171, 19, 60},
}
},
{
"Mafb_dimeric_HT-SELEX_ID-0391",
17,
{
{849, 547, 107, 31, 288, 156, 192, 1968, 11, 324, 58, 926, 1622, 131, 5, 1615, 476},
{215, 415, 627, 31, 1774, 80, 70, 9, 1710, 120, 169, 846, 62, 17, 1741, 27, 557},
{206, 574, 36, 2496, 6, 42, 2200, 37, 114, 2206, 28, 47, 272, 2422, 35, 172, 491},
{686, 558, 1414, 7, 28, 2157, 184, 8, 298, 25, 2178, 97, 296, 292, 31, 213, 599},
}
},
{
"Tp73_tetrameric_HT-SELEX_ID-0738",
17,
{
{3617, 6206, 0, 8760, 3837, 8, 130, 1377, 2166, 3488, 3988, 9639, 0, 10125, 256, 16, 993},
{313, 429, 10829, 124, 293, 28, 2591, 8161, 2940, 2418, 441, 145, 11703, 143, 5965, 170, 6944},
{3891, 3304, 0, 557, 806, 11787, 91, 783, 2230, 3558, 7797, 1414, 0, 279, 130, 13026, 181},
{3689, 208, 0, 198, 11480, 1, 11892, 2749, 4242, 2457, 1002, 442, 0, 2302, 8476, 39, 6995},
}
},
{
"Pou2f2_dimeric_HT-SELEX_ID-0231",
14,
{
{1663, 5950, 1084, 587, 6874, 9207, 265, 9207, 192, 27, 106, 9207, 5029, 5864},
{2440, 935, 546, 69, 2333, 35, 24, 30, 32, 31, 8822, 402, 985, 570},
{688, 964, 554, 8620, 32, 50, 7, 21, 23, 3990, 52, 265, 770, 1858},
{4416, 3257, 9207, 150, 38, 172, 9207, 285, 9207, 5217, 385, 572, 4178, 915},
}
},
{
"Foxg1_unknown_HT-SELEX_ID-0442",
12,
{
{54, 51, 0, 0, 147, 9, 154, 0, 154, 138, 12, 6},
{119, 124, 0, 1, 0, 220, 7, 219, 12, 23, 6, 176},
{20, 8, 275, 280, 0, 2, 2, 0, 9, 14, 17, 15},
{5, 45, 2, 3, 13, 7, 0, 3, 7, 5, 241, 48},
}
},
{
"Mafb_dimeric_HT-SELEX_ID-0390",
17,
{
{2289, 1827, 591, 48, 722, 1012, 555, 5462, 712, 973, 1316, 5381, 326, 8, 4867, 1533, 2056},
{746, 1131, 1724, 64, 5046, 480, 221, 553, 3026, 99, 4680, 148, 25, 4797, 88, 1539, 631},
{813, 2081, 171, 8546, 22, 292, 8073, 97, 3099, 1104, 289, 726, 9071, 88, 1706, 1384, 1168},
{2375, 1802, 6240, 4, 148, 7100, 1236, 571, 817, 7111, 424, 947, 1036, 76, 607, 2325, 3128},
}
},
{
"Irx3_dimeric_HT-SELEX_ID-0569",
12,
{
{15, 330, 855, 0, 855, 50, 152, 855, 348, 855, 588, 563},
{462, 7, 0, 855, 0, 205, 9, 22, 507, 37, 100, 35},
{23, 133, 3, 0, 0, 8, 855, 40, 19, 10, 19, 19},
{356, 524, 1, 5, 0, 855, 29, 105, 69, 53, 267, 237},
}
},
{
"Ascl2_dimeric_HT-SELEX_ID-0308",
10,
{
{237, 128, 3, 300, 7, 3, 4, 0, 6, 34},
{36, 41, 300, 0, 23, 300, 0, 1, 206, 101},
{63, 172, 0, 0, 300, 2, 0, 300, 15, 28},
{16, 1, 1, 15, 18, 1, 300, 2, 94, 199},
}
},
{
"gntR_ATF7_spacing_CAP-SELEX_ID-2652",
16,
{
{3, 0, 107, 0, 12, 2, 29, 107, 14, 21, 107, 52, 61, 40, 46, 107},
{6, 0, 3, 107, 2, 2, 78, 3, 23, 26, 40, 44, 41, 54, 57, 38},
{0, 107, 3, 0, 107, 0, 3, 6, 20, 34, 64, 43, 107, 38, 24, 48},
{107, 58, 1, 5, 0, 107, 9, 14, 107, 26, 76, 107, 69, 107, 107, 49},
}
},
{
"MA0002.3_Runx1",
9,
{
{123, 57, 0, 87, 0, 17, 10, 131, 500},
{1072, 0, 75, 127, 0, 42, 400, 463, 158},
{149, 7, 1872, 70, 1987, 1848, 251, 81, 289},
{656, 1936, 53, 1716, 13, 93, 1339, 1325, 1053},
}
},
{
"MA0003.5_TFAP2A",
9,
{
{1088, 280, 116, 278, 530, 13567, 186, 154, 1221},
{3615, 15321, 15351, 1173, 13536, 739, 217, 234, 9445},
{9961, 187, 212, 750, 1406, 1229, 15432, 15422, 4098},
{1304, 180, 289, 13767, 496, 433, 133, 158, 1204},
}
},
{
"MA0006.2_Ahr::Arnt",
5,
{
{0, 0, 0, 0, 0},
{0, 23, 0, 0, 0},
{23, 0, 23, 0, 24},
{1, 1, 1, 24, 0},
}
},
{
"MA0014.4_PAX5",
8,
{
{18, 18, 111, 94, 16, 1243, 32, 69},
{151, 1276, 35, 88, 37, 39, 1305, 1081},
{1231, 34, 1243, 30, 1355, 70, 57, 118},
{12, 84, 23, 1200, 4, 60, 18, 144},
}
},
{
"MA0018.5_CREB1",
8,
{
{1911, 1728, 73505, 2186, 1417, 8889, 3533, 75819},
{970, 2298, 1748, 14144, 1895, 1231, 71982, 1018},
{1109, 72555, 2012, 6339, 74401, 1207, 2177, 1222},
{75554, 2963, 2279, 56875, 1831, 68217, 1852, 1485},
}
},
{
"MA0019.2_Ddit3::Cebpa",
10,
{
{18, 0, 0, 4, 38, 36, 0, 14, 4, 0},
{3, 1, 0, 33, 1, 2, 6, 17, 23, 26},
{15, 0, 38, 0, 0, 1, 0, 5, 9, 6},
{3, 38, 1, 2, 0, 0, 33, 3, 3, 7},
}
},
{
"MA0025.3_NFIL3",
9,
{
{870, 468, 21353, 659, 1460, 1358, 21848, 21911, 2193},
{681, 208, 220, 1511, 467, 12004, 543, 251, 4959},
{518, 1714, 990, 492, 20459, 454, 171, 360, 2701},
{20927, 20606, 433, 20334, 610, 9180, 434, 474, 13143},
}
},
{
"MA0029.2_Mecom",
11,
{
{20, 0, 27, 1, 27, 26, 0, 27, 0, 24, 23},
{1, 1, 0, 10, 0, 0, 0, 0, 3, 1, 0},
{2, 25, 0, 0, 0, 1, 27, 0, 0, 0, 4},
{4, 1, 0, 16, 0, 0, 0, 0, 24, 2, 0},
}
},
{
"MA0035.5_GATA1",
7,
{
{3953, 1314, 49692, 67550, 2206, 2567, 7397},
{62419, 595, 710, 1292, 1238, 65937, 3025},
{2712, 652, 856, 988, 618, 1471, 765},
{2744, 69267, 20570, 1998, 67766, 1853, 60641},
}
},
{
"MA0036.4_GATA2",
7,
{
{940, 444, 417, 14098, 145, 96, 2373},
{10607, 259, 34, 14, 77, 13786, 492},
{1223, 150, 21, 43, 48, 126, 367},
{1443, 13360, 13741, 58, 13943, 205, 10981},
}
},
{
"MA0037.5_Gata3",
8,
{
{2016, 946, 794, 984, 22974, 427, 294, 3100},
{3859, 19702, 928, 758, 566, 282, 23839, 903},
{2551, 2165, 280, 960, 528, 291, 255, 608},
{16442, 2055, 22866, 22166, 800, 23868, 480, 20257},
}
},
{
"MA0040.2_Foxq1",
10,
{
{13, 5, 3, 0, 0, 0, 0, 17, 0, 6},
{1, 2, 0, 0, 0, 0, 0, 0, 1, 0},
{3, 0, 0, 18, 0, 0, 0, 1, 4, 3},
{1, 11, 15, 0, 18, 18, 18, 0, 13, 9},
}
},
{
"MA0041.3_FOXD3",
14,
{
{86, 120, 91, 56, 99, 171, 171, 171, 0, 171, 171, 171, 13, 125},
{22, 17, 45, 17, 109, 37, 8, 1, 43, 4, 11, 17, 171, 20},
{13, 52, 45, 115, 8, 1, 0, 7, 0, 2, 8, 20, 13, 30},
{85, 22, 81, 10, 171, 2, 7, 2, 128, 7, 11, 35, 30, 47},
}
},
{
"MA0043.4_HLF",
9,
{
{295, 162, 22746, 197, 2418, 369, 24156, 24055, 1399},
{242, 96, 125, 1548, 112, 17203, 122, 67, 13237},
{148, 895, 1344, 253, 21705, 199, 48, 189, 3300},
{23739, 23271, 209, 22426, 189, 6653, 98, 113, 6488},
}
},
{
"MA0052.5_MEF2A",
10,
{
{1984, 627, 12437, 13132, 14680, 14453, 14956, 441, 15582, 2566},
{10919, 2974, 1013, 253, 141, 231, 173, 349, 50, 1060},
{1007, 236, 1066, 610, 506, 241, 202, 215, 422, 11104},
{2252, 12325, 1646, 2167, 835, 1237, 831, 15157, 108, 1432},
}
},
{
"MA0056.3_MZF1",
8,
{
{5855, 7149, 106, 100, 135, 111, 117, 6036},
{1016, 426, 56, 7949, 7939, 7919, 7673, 611},
{999, 385, 98, 100, 54, 58, 83, 484},
{372, 282, 7982, 93, 114, 154, 369, 1111},
}
},
{
"MA0059.2_MAX::MYC",
10,
{
{15, 2, 1, 21, 0, 1, 0, 0, 1, 3},
{1, 9, 20, 0, 20, 0, 1, 0, 1, 5},
{4, 9, 0, 0, 0, 20, 0, 21, 18, 0},
{1, 1, 0, 0, 1, 0, 20, 0, 1, 13},
}
},
{
"MA0062.4_GABPA",
10,
{
{7639, 52260, 929, 3885, 862, 1398, 993, 1722, 2219, 5344},
{41398, 3988, 55664, 1443, 1230, 61373, 63107, 1542, 6328, 12006},
{6989, 4873, 2169, 965, 1633, 1150, 520, 4561, 51920, 7720},
{9453, 4358, 6717, 59186, 61754, 1558, 859, 57654, 5012, 40409},
}
},
{
"MA0063.3_NKX2-5",
7,
{
{96, 5246, 144, 135, 222, 4819, 4931},
{5002, 48, 5098, 82, 4319, 120, 165},
{24, 76, 49, 61, 62, 217, 98},
{322, 74, 153, 5166, 841, 288, 250},
}
},
{
"MA0065.3_Pparg::Rxra",
13,
{
{390, 100, 139, 145, 71, 819, 522, 713, 82, 41, 22, 54, 676},
{23, 3, 15, 129, 547, 21, 48, 5, 2, 9, 99, 555, 58},
{368, 671, 674, 395, 179, 15, 270, 137, 767, 693, 263, 144, 47},
{79, 87, 34, 193, 66, 8, 23, 9, 12, 120, 479, 109, 81},
}
},
{
"MA0066.2_PPARG",
19,
{
{3, 19, 0, 1, 0, 2, 26, 5, 5, 4, 1, 2, 22, 1, 0, 3, 22, 5, 7},
{0, 0, 1, 0, 1, 23, 1, 15, 7, 2, 0, 5, 5, 27, 25, 12, 5, 12, 0},
{0, 9, 27, 26, 4, 3, 0, 4, 10, 18, 2, 20, 0, 0, 0, 0, 0, 6, 1},
{25, 0, 0, 1, 23, 0, 1, 4, 6, 4, 25, 1, 1, 0, 3, 13, 1, 5, 20},
}
},
{
"MA0069.1_PAX6",
14,
{
{2, 2, 4, 39, 3, 1, 1, 21, 1, 2, 36, 11, 1, 1},
{4, 2, 26, 2, 34, 0, 37, 2, 4, 14, 0, 11, 5, 0},
{4, 0, 1, 1, 1, 41, 4, 2, 1, 25, 6, 13, 3, 17},
{33, 39, 12, 1, 5, 1, 1, 18, 37, 2, 1, 8, 34, 25},
}
},
{
"MA0070.2_PBX1",
9,
{
{16, 1, 0, 17, 17, 0, 0, 16, 12},
{1, 1, 18, 1, 0, 0, 18, 1, 0},
{1, 0, 0, 0, 0, 1, 0, 0, 1},
{0, 16, 0, 0, 1, 17, 0, 1, 5},
}
},
{
"MA0072.2_RORA",
11,
{
{15, 35, 23, 2, 0, 28, 0, 0, 0, 0, 36},
{0, 1, 0, 12, 0, 0, 0, 0, 0, 36, 0},
{3, 0, 0, 13, 0, 8, 36, 36, 0, 0, 0},
{18, 0, 13, 9, 36, 0, 0, 0, 36, 0, 0},
}
},
{
"MA0073.2_RREB1",
19,
{
{3, 1, 3, 0, 7, 9, 8, 4, 0, 11, 4, 1, 3, 4, 2, 4, 4, 4, 1},
{8, 10, 8, 11, 4, 2, 3, 6, 11, 0, 7, 10, 8, 6, 9, 5, 5, 6, 7},
{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 3},
{0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 2, 1, 1, 0},
}
},
{
"MA0077.2_SOX9",
8,
{
{3, 8, 71, 2, 7, 2, 13, 9},
{55, 38, 1, 1, 0, 2, 0, 7},
{9, 6, 0, 2, 4, 72, 4, 6},
{9, 24, 4, 71, 65, 0, 59, 54},
}
},
{
"MA0078.3_Sox17",
10,
{
{7836, 2720, 8708, 11818, 271, 11906, 11634, 1005, 1324, 1224},
{957, 885, 1111, 124, 11241, 140, 258, 138, 251, 1012},
{1889, 6638, 1561, 163, 490, 105, 281, 189, 10241, 9181},
{1605, 2044, 907, 182, 285, 136, 114, 10955, 471, 870},
}
},
{
"MA0080.7_Spi1",
13,
{
{66531, 82280, 81461, 8636, 89952, 4077, 2028, 102012, 99529, 7616, 16997, 9972, 23194},
{6863, 5758, 2330, 12201, 2594, 550, 831, 1095, 958, 7067, 3716, 6075, 11577},
{22807, 10614, 10220, 79986, 9636, 99360, 101383, 1063, 1822, 89140, 5128, 83385, 57669},
{8997, 6546, 11187, 4375, 3016, 1211, 956, 1028, 2889, 1375, 79357, 5766, 12758},
}
},
{
"MA0081.3_SPIB",
13,
{
{2179, 379, 24319, 239, 450, 190, 206, 275, 865, 1020, 4963, 2838, 4159},
{6429, 23971, 619, 22730, 236, 200, 26145, 25492, 4517, 20113, 3922, 5425, 6029},
{3193, 1721, 669, 2516, 157, 243, 153, 129, 1829, 2316, 781, 2087, 2409},
{15129, 859, 1323, 1445, 26087, 26297, 426, 1034, 19719, 3481, 17264, 16580, 14333},
}
},
{
"MA0087.3_Sox5",
8,
{
{104, 122, 0, 120, 114, 6, 20, 13},
{4, 0, 120, 2, 5, 3, 0, 14},
{12, 1, 2, 2, 4, 1, 101, 90},
{4, 1, 2, 0, 1, 114, 3, 7},
}
},
{
"MA0088.3_ZNF143",
23,
{
{71, 325, 285, 218, 28, 92, 438, 20, 33, 102, 4, 7, 1, 28, 798, 413, 297, 17, 12, 35, 848, 5, 9},
{654, 58, 165, 30, 20, 584, 334, 183, 171, 642, 124, 0, 2, 2, 13, 100, 63, 72, 2, 18, 5, 8, 6},
{34, 405, 320, 357, 822, 166, 30, 38, 326, 70, 2, 882, 886, 849, 35, 272, 70, 30, 869, 36, 32, 874, 17},
{130, 101, 119, 284, 19, 47, 87, 648, 359, 75, 759, 0, 0, 10, 43, 104, 459, 770, 6, 800, 4, 2, 857},
}
},
{
"MA0091.2_TAL1::TCF3",
10,
{
{39, 20, 0, 44, 0, 12, 0, 0, 0, 4},
{0, 24, 43, 0, 1, 32, 0, 0, 3, 4},
{3, 0, 1, 0, 11, 0, 0, 43, 20, 2},
{2, 0, 0, 0, 32, 0, 44, 1, 21, 34},
}
},
{
"MA0092.2_Hand1::Tcf3",
9,
{
{10, 2, 0, 0, 0, 0, 9, 16, 5},
{0, 2, 28, 0, 0, 3, 14, 0, 4},
{15, 1, 0, 0, 29, 25, 1, 3, 4},
{4, 24, 1, 29, 0, 1, 5, 10, 16},
}
},
{
"MA0093.4_USF1",
10,
{
{7574, 3841, 533, 53654, 418, 3453, 448, 403, 45587, 1845},
{3030, 9543, 53536, 654, 13185, 1387, 264, 817, 3045, 41450},
{43094, 3912, 766, 477, 3666, 50076, 601, 53634, 4679, 3018},
{1636, 38038, 499, 549, 38065, 418, 54021, 480, 2023, 9021},
}
},
{
"MA0095.4_Yy1",
8,
{
{3123, 41529, 39666, 30769, 41506, 689, 561, 1597},
{33122, 926, 1447, 2536, 746, 241, 165, 971},
{3684, 287, 1320, 8658, 712, 708, 42263, 39612},
{3419, 606, 915, 1385, 384, 41710, 359, 1168},
}
},
{
"MA0100.4_MYB",
6,
{
{0, 1478, 1519, 0, 1, 8},
{1513, 3, 2, 1527, 60, 3},
{5, 39, 0, 0, 68, 1516},
{9, 7, 6, 0, 1398, 0},
}
},
{
"MA0102.5_CEBPA",
10,
{
{54374, 869, 1002, 9252, 1148, 62409, 6095, 71916, 75177, 4506},
{7284, 826, 282, 936, 75124, 3535, 61538, 5655, 1034, 16193},
{12772, 722, 2365, 57887, 678, 6751, 1583, 340, 1381, 7312},
{4573, 76586, 75354, 10928, 2053, 6308, 9787, 1092, 1411, 50992},
}
},
{
"MA0103.4_ZEB1",
6,
{
{114, 19905, 32, 193, 4, 441},
{19195, 0, 19878, 19257, 501, 178},
{158, 223, 97, 649, 355, 19381},
{662, 1, 122, 30, 19269, 129},
}
},
{
"MA0104.5_MYCN",
8,
{
{480, 34, 6369, 22, 323, 274, 7, 420},
{5341, 6929, 56, 6517, 122, 285, 14, 743},
{743, 14, 285, 122, 6517, 56, 6929, 5341},
{420, 7, 274, 323, 22, 6369, 34, 480},
}
},
{
"MA0111.1_Spz1",
11,
{
{9, 0, 2, 0, 1, 8, 6, 1, 10, 0, 2},
{0, 2, 0, 0, 0, 0, 0, 9, 0, 1, 8},
{3, 9, 10, 11, 1, 0, 2, 2, 2, 9, 2},
{0, 1, 0, 1, 10, 4, 4, 0, 0, 2, 0},
}
},
{
"MA0115.1_NR1H2::RXRA",
17,
{
{17, 17, 20, 0, 0, 0, 0, 25, 24, 25, 0, 0, 0, 0, 25, 20, 0},
{5, 1, 0, 0, 0, 0, 25, 0, 0, 0, 0, 0, 0, 25, 0, 1, 15},
{0, 5, 5, 25, 24, 0, 0, 0, 0, 0, 25, 25, 0, 0, 0, 2, 6},
{3, 2, 0, 0, 1, 25, 0, 0, 1, 0, 0, 0, 25, 0, 0, 2, 4},
}
},
{
"MA0116.2_ZNF423",
13,
{
{215, 87, 186, 23, 7, 12, 279, 40, 72, 186, 19, 490, 77},
{85, 540, 318, 854, 941, 972, 151, 18, 106, 9, 28, 198, 169},
{621, 284, 83, 52, 6, 5, 39, 881, 805, 735, 950, 84, 693},
{82, 92, 416, 74, 49, 14, 534, 64, 20, 73, 6, 231, 64},
}
},
{
"MA0130.1_ZNF354C",
6,
{
{7, 3, 0, 0, 16, 0},
{6, 2, 16, 16, 0, 15},
{3, 0, 0, 0, 0, 1},
{0, 11, 0, 0, 0, 0},
}
},
{
"MA0135.2_Lhx3",
12,
{
{9, 16, 19, 0, 0, 19, 20, 2, 0, 16, 9, 2},
{0, 2, 0, 0, 0, 0, 0, 2, 1, 1, 0, 8},
{3, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0},
{8, 0, 1, 20, 20, 1, 0, 16, 19, 3, 8, 10},
}
},
{
"MA0136.4_Elf5",
8,
{
{29427, 38778, 512, 587, 40896, 40552, 2609, 5180},
{6065, 978, 182, 510, 580, 389, 1234, 3355},
{5204, 2049, 41025, 40626, 390, 481, 37803, 4948},
{1450, 341, 427, 423, 280, 724, 500, 28663},
}
},
{
"MA0138.3_REST",
20,
{
{58, 76, 1452, 34, 122, 1575, 3, 35, 913, 219, 39, 20, 1406, 13, 1574, 42, 205, 366, 213, 179},
{269, 1366, 30, 44, 978, 7, 1586, 1481, 201, 375, 7, 5, 112, 1280, 9, 13, 1007, 31, 933, 1114},
{146, 50, 94, 1516, 323, 12, 12, 20, 162, 124, 1551, 1577, 34, 233, 7, 1530, 183, 688, 319, 37},
{1124, 105, 26, 10, 182, 12, 5, 70, 329, 886, 7, 2, 51, 74, 10, 9, 198, 507, 125, 260},
}
},
{
"MA0139.2_CTCF",
15,
{
{281, 56, 8, 744, 40, 107, 851, 5, 333, 54, 12, 56, 104, 372, 82},
{49, 800, 903, 13, 528, 433, 11, 0, 3, 12, 0, 8, 733, 13, 482},
{449, 21, 0, 65, 334, 48, 32, 903, 566, 504, 890, 775, 5, 507, 307},
{134, 36, 2, 91, 11, 324, 18, 3, 9, 341, 8, 71, 67, 17, 37},
}
},
{
"MA0142.1_Pou5f1::Sox2",
15,
{
{63, 579, 11, 47, 118, 415, 206, 1235, 17, 10, 14, 1050, 887, 1200, 198},
{846, 58, 50, 12, 363, 18, 365, 30, 5, 16, 1029, 16, 68, 33, 119},
{66, 28, 36, 79, 825, 29, 186, 24, 15, 1239, 129, 30, 315, 75, 207},
{389, 701, 1270, 1231, 63, 907, 612, 80, 1332, 104, 196, 269, 92, 53, 837},
}
},
{
"MA0143.5_SOX2",
7,
{
{83515, 1307, 81587, 80825, 4815, 9926, 14772},
{436, 78356, 1205, 1742, 732, 800, 6264},
{418, 1243, 550, 2002, 930, 73372, 54414},
{1385, 4848, 2412, 1185, 79277, 1656, 10304},
}
},
{
"MA0145.2_Tfcp2l1",
14,
{
{8, 285, 2437, 24, 710, 402, 707, 1462, 2585, 1612, 16, 253, 2199, 49},
{3768, 3304, 21, 98, 1380, 1183, 1630, 922, 286, 212, 3811, 3324, 30, 118},
{255, 22, 1117, 3949, 103, 253, 616, 1026, 780, 1263, 223, 12, 1232, 3881},
{40, 465, 507, 12, 1890, 2246, 1134, 681, 441, 1003, 34, 491, 612, 17},
}
},
{
"MA0146.3_Zfx",
10,
{
{72, 10, 6, 30, 191, 8, 0, 0, 0, 0},
{49, 297, 361, 124, 153, 2, 3, 481, 480, 1},
{297, 144, 2, 183, 122, 470, 477, 0, 0, 0},
{61, 30, 112, 144, 15, 1, 1, 0, 1, 480},
}
},
{
"MA0149.1_EWSR1-FLI1",
18,
{
{0, 2, 104, 104, 1, 2, 103, 102, 0, 0, 99, 105, 0, 0, 100, 102, 5, 3},
{0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 4, 0, 0, 2, 3, 0, 0, 3},
{105, 103, 1, 1, 104, 102, 2, 3, 104, 103, 2, 0, 105, 103, 0, 2, 97, 97},
{0, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 2, 1, 3, 2},
}
},
{
"MA0151.1_Arid3a",
6,
{
{27, 0, 1, 27, 27, 20},
{0, 0, 9, 0, 0, 0},
{0, 0, 0, 0, 0, 1},
{0, 27, 17, 0, 0, 6},
}
},
{
"MA0154.5_EBF1",
11,
{
{2352, 1321, 568, 648, 2539, 34745, 3502, 2617, 1515, 8856, 31636},
{4506, 34665, 43256, 42562, 39675, 1707, 814, 495, 455, 2462, 6355},
{5497, 1920, 371, 443, 862, 1723, 38728, 41651, 42789, 32761, 4957},
{33070, 7519, 1230, 1772, 2349, 7250, 2381, 662, 666, 1346, 2477},
}
},
{
"MA0155.1_INSM1",
12,
{
{1, 0, 0, 6, 16, 0, 0, 0, 0, 0, 3, 10},
{0, 0, 8, 15, 0, 0, 1, 0, 0, 2, 16, 0},
{4, 20, 3, 0, 0, 24, 23, 24, 24, 16, 0, 12},
{19, 4, 13, 3, 8, 0, 0, 0, 0, 6, 5, 2},
}
},
{
"MA0161.3_NFIC",
7,
{
{412, 154, 352, 310, 223, 264, 10158},
{10542, 303, 333, 129, 121, 10725, 397},
{329, 369, 177, 11087, 10973, 88, 478},
{324, 10781, 10745, 81, 290, 530, 574},
}
},
{
"MA0164.2_Nr2e3",
6,
{
{23, 23, 0, 0, 0, 0},
{0, 0, 1, 23, 0, 0},
{0, 0, 22, 0, 0, 0},
{0, 0, 0, 0, 23, 23},
}
},
{
"MA0258.2_ESR2",
15,
{
{5410, 429, 59, 74, 0, 8098, 502, 2092, 1808, 1602, 1121, 3278, 434, 1111, 834},
{96, 0, 0, 147, 7621, 1, 4202, 3235, 2510, 975, 398, 2056, 6469, 5854, 2708},
{2563, 7170, 8143, 989, 533, 57, 2738, 1688, 2173, 533, 6658, 1391, 363, 0, 606},
{174, 644, 41, 7033, 89, 87, 801, 1228, 1752, 5133, 66, 1518, 977, 1278, 4095},
}
},
{
"MA0259.2_ARNT::HIF1A",
5,
{
{78, 0, 0, 0, 0},
{2, 103, 0, 0, 0},
{23, 0, 104, 0, 104},
{1, 1, 0, 104, 0},
}
},
{
"MA0442.3_SOX10",
6,
{
{2023, 3, 2029, 1968, 1959, 10},
{4, 1989, 7, 28, 23, 13},
{3, 11, 7, 20, 12, 2012},
{25, 52, 12, 39, 61, 20},
}
},
{
"MA0462.3_BATF::JUN",
7,
{
{367, 834, 37280, 1399, 755, 3955, 36854},
{275, 400, 204, 31168, 241, 32770, 318},
{182, 33135, 350, 4188, 539, 522, 424},
{37330, 3785, 320, 1399, 36619, 907, 558},
}
},
{
"MA0465.3_CDX2",
8,
{
{3157, 1226, 26720, 29957, 274, 29221, 30645, 30125},
{2096, 26587, 3312, 414, 391, 761, 349, 595},
{24214, 607, 184, 1196, 386, 999, 366, 502},
{2559, 3606, 1810, 459, 30975, 1045, 666, 804},
}
},
{
"MA0473.4_ELF1",
9,
{
{3094, 42164, 320, 649, 45930, 45243, 4063, 3009, 5688},
{37923, 4038, 421, 505, 796, 705, 1570, 1993, 4236},
{4819, 932, 46642, 45970, 676, 779, 41738, 2007, 34757},
{1934, 636, 387, 646, 368, 1043, 399, 40761, 3089},
}
},
{
"MA0474.4_Erg",
10,
{
{19688, 1837, 26773, 170, 297, 29248, 27881, 4894, 2318, 4846},
{2742, 24759, 2559, 133, 265, 355, 370, 1173, 3310, 3938},
{4936, 2732, 463, 29562, 29221, 274, 277, 23600, 2870, 18018},
{2695, 733, 266, 196, 278, 184, 1533, 394, 21563, 3259},
}
},
{
"MA0479.2_FOXH1",
8,
{
{8211, 7547, 0, 2374, 1414, 8211, 0, 7138},
{0, 0, 0, 5773, 6797, 0, 8211, 0},
{0, 229, 0, 0, 0, 0, 0, 0},
{0, 435, 8211, 64, 0, 0, 0, 1073},
}
},
{
"MA0482.3_GATA4",
8,
{
{3977, 3150, 1586, 1650, 54420, 770, 480, 7659},
{38289, 50062, 1429, 1377, 1703, 582, 56544, 1792},
{5099, 1103, 749, 808, 1245, 539, 568, 1376},
{11649, 4699, 55250, 55179, 1646, 57123, 1422, 48187},
}
},
{
"MA0483.2_Gfi1B",
10,
{
{1124, 1761, 1759, 0, 0, 1033, 61, 1116, 57, 142},
{438, 0, 0, 338, 1761, 21, 1312, 0, 1, 1328},
{104, 0, 2, 28, 0, 0, 388, 1, 1676, 76},
{95, 0, 0, 1395, 0, 707, 0, 644, 27, 215},
}
},
{
"MA0488.2_JUN",
10,
{
{16526, 0, 0, 20967, 0, 0, 938, 6904, 20968, 203},
{729, 0, 0, 0, 3438, 608, 3531, 14064, 0, 3704},
{3713, 0, 20849, 0, 4512, 20360, 0, 0, 0, 1016},
{0, 20968, 119, 1, 13018, 0, 16499, 0, 0, 16045},
}
},
{
"MA0489.3_Jun",
8,
{
{1166, 968, 89245, 3860, 3034, 3691, 89496, 4975},
{716, 1468, 1493, 71105, 920, 88215, 1827, 14637},
{718, 88928, 1717, 14953, 1009, 1228, 1147, 13040},
{91503, 2739, 1648, 4185, 89140, 969, 1633, 61451},
}
},
{
"MA0492.2_JUND",
11,
{
{13616, 25347, 0, 0, 33631, 0, 5124, 0, 8793, 33631, 267},
{2452, 169, 0, 0, 0, 10406, 1824, 3935, 24697, 0, 5470},
{15761, 8115, 0, 33511, 0, 8287, 26683, 0, 141, 0, 2407},
{1802, 0, 33631, 120, 0, 14938, 0, 29696, 0, 0, 25487},
}
},
{
"MA0493.3_KLF1",
8,
{
{1, 1, 1, 125, 1, 1, 82, 1},
{1, 1, 1, 529, 1, 1, 1, 1},
{998, 998, 998, 1, 998, 675, 896, 998},
{1, 1, 1, 346, 1, 324, 21, 1},
}
},
{
"MA0496.4_MAFK",
10,
{
{14089, 1616, 1108, 47484, 2492, 2722, 1818, 47675, 1439, 2664},
{27000, 1568, 1366, 1670, 39125, 1133, 47872, 882, 1921, 43458},
{6706, 1058, 46695, 1306, 7573, 1081, 957, 1267, 44013, 3327},
{3939, 47492, 2565, 1274, 2544, 46798, 1087, 1910, 4361, 2285},
}
},
{
"MA0497.2_MEF2C",
11,
{
{382, 0, 1616, 1706, 2107, 2131, 2135, 56, 2177, 389, 975},
{1412, 985, 256, 32, 0, 0, 0, 62, 0, 120, 836},
{78, 0, 74, 241, 87, 2, 4, 0, 32, 1671, 148},
{337, 1224, 263, 230, 15, 76, 70, 2091, 0, 29, 250},
}
},
{
"MA0499.3_MYOD1",
9,
{
{4549, 349, 32281, 463, 534, 241, 208, 402, 1808},
{5622, 33328, 583, 25275, 32504, 563, 386, 2555, 19052},
{21884, 354, 849, 7336, 932, 366, 33468, 1699, 4440},
{2245, 269, 587, 1226, 330, 33130, 238, 29644, 9000},
}
},
{
"MA0500.3_MYOG",
8,
{
{7159, 86, 21782, 95, 167, 163, 182, 1667},
{2730, 21988, 176, 130, 21964, 238, 102, 10792},
{10790, 101, 236, 21963, 131, 179, 21985, 2706},
{1678, 182, 163, 169, 95, 21777, 88, 7192},
}
},
{
"MA0502.3_NFYB",
9,
{
{438, 193, 6983, 134, 84, 53, 63, 154, 154},
{2705, 5447, 181, 241, 37, 41, 58, 6488, 5823},
{901, 1481, 57, 227, 102, 7250, 7272, 173, 139},
{3410, 333, 233, 6852, 7231, 110, 61, 639, 1338},
}
},
{
"MA0505.3_Nr5a2",
9,
{
{4020, 2032, 19888, 327, 299, 364, 266, 340, 26370},
{3118, 869, 1185, 29854, 29734, 694, 338, 870, 645},
{2303, 27158, 6736, 124, 166, 359, 285, 29010, 2402},
{21101, 483, 2733, 237, 343, 29125, 29653, 322, 1125},
}
},
{
"MA0506.3_Nrf1",
12,
{
{1289, 744, 445, 408, 286, 147, 4332, 128, 68, 131, 274, 426},
{7208, 1831, 339, 11783, 193, 11838, 5475, 577, 251, 12143, 576, 8461},
{3330, 864, 11841, 343, 12026, 510, 2514, 446, 12324, 201, 11169, 1008},
{902, 9290, 104, 195, 224, 234, 408, 11578, 86, 254, 710, 2834},
}
},
{
"MA0508.4_PRDM1",
7,
{
{1199, 1283, 2181, 1813, 1377, 3549, 1710},
{52752, 467, 1346, 488, 53465, 1076, 52821},
{701, 826, 1011, 561, 207, 1390, 290},
{829, 52905, 50943, 52619, 432, 49466, 660},
}
},
{
"MA0510.3_RFX5",
14,
{
{90, 4, 47, 821, 3, 1, 2146, 144, 760, 143, 139, 2166, 2206, 26},
{0, 33, 98, 81, 2378, 2118, 42, 56, 11, 48, 1613, 10, 21, 2379},
{2819, 15, 10, 1675, 38, 7, 47, 22, 2266, 2664, 61, 99, 16, 12},
{9, 2902, 2842, 142, 69, 725, 188, 2872, 8, 0, 882, 46, 9, 67},
}
},
{
"MA0514.3_Sox3",
7,
{
{11761, 150, 11284, 11623, 573, 1617, 1759},
{52, 11125, 312, 143, 150, 133, 1582},
{76, 178, 93, 143, 104, 10041, 7664},
{89, 525, 289, 69, 11151, 187, 973},
}
},
{
"MA0515.1_Sox6",
10,
{
{4, 0, 161, 0, 0, 0, 0, 0, 4, 14},
{139, 221, 0, 0, 0, 0, 0, 115, 112, 76},
{50, 0, 0, 0, 0, 249, 0, 5, 0, 31},
{56, 28, 88, 249, 249, 0, 249, 129, 133, 128},
}
},
{
"MA0516.3_SP2",
9,
{
{153.226, 167.889, 0.733138, 0.733138, 112.17, 0.733138, 0.733138, 120.968, 206.012},
{0.733138, 0.733138, 0.733138, 0.733138, 886.364, 0.733138, 0.733138, 0.733138, 164.956},
{766.129, 830.645, 997.801, 997.801, 0.733138, 997.801, 974.34, 877.566, 610.704},
{79.912, 0.733138, 0.733138, 0.733138, 0.733138, 0.733138, 24.1935, 0.733138, 18.3284},
}
},
{
"MA0521.3_Tcf12",
6,
{
{367, 72283, 836, 1565, 341, 549},
{72674, 739, 1814, 69780, 632, 402},
{404, 632, 69780, 1814, 738, 72670},
{550, 341, 1565, 836, 72284, 374},
}
},
{
"MA0522.4_TCF3",
7,
{
{469, 28916, 309, 1127, 380, 1089, 295},
{29379, 396, 28640, 27199, 2003, 1038, 28742},
{708, 1574, 1362, 2652, 1339, 28642, 987},
{705, 375, 950, 283, 27539, 492, 1237},
}
},
{
"MA0528.3_ZNF263",
7,
{
{1610, 789, 950, 53900, 830, 695, 52499},
{1659, 1544, 972, 1660, 966, 2190, 1758},
{51804, 52818, 53435, 163, 52875, 52741, 1448},
{1270, 1192, 986, 620, 1672, 717, 638},
}
},
{
"MA0591.2_Bach1::Mafk",
12,
{
{15, 66, 2, 0, 113, 0, 1, 5, 108, 0, 0, 98},
{41, 16, 1, 0, 0, 94, 0, 107, 1, 1, 114, 4},
{54, 32, 0, 107, 0, 20, 4, 2, 3, 113, 0, 6},
{4, 0, 111, 7, 1, 0, 109, 0, 2, 0, 0, 6},
}
},
{
"MA0593.2_FOXP2",
9,
{
{340, 160, 59, 766, 766, 766, 0, 766, 297},
{7, 0, 0, 0, 0, 0, 757, 0, 154},
{142, 606, 0, 0, 0, 0, 0, 0, 293},
{277, 0, 707, 0, 0, 0, 9, 0, 22},
}
},
{
"MA0595.1_SREBF1",
10,
{
{28, 0, 0, 58, 0, 6, 0, 2, 58, 0},
{14, 0, 58, 0, 51, 38, 44, 45, 0, 26},
{16, 0, 0, 0, 7, 13, 0, 11, 0, 7},
{0, 58, 0, 0, 0, 1, 14, 0, 0, 25},
}
},
{
"MA0596.1_SREBF2",
10,
{
{24, 0, 0, 10, 2, 2, 0, 0, 47, 2},
{9, 0, 3, 0, 10, 9, 0, 0, 0, 16},
{14, 0, 44, 37, 27, 36, 0, 47, 0, 2},
{0, 47, 0, 0, 8, 0, 47, 0, 0, 27},
}
},
{
"MA0597.3_THAP1",
8,
{
{477, 553, 4731, 22, 40, 91, 98, 4900},
{966, 3351, 219, 127, 183, 67, 4861, 95},
{3186, 933, 220, 4958, 4893, 4942, 104, 172},
{549, 341, 8, 71, 62, 78, 115, 11},
}
},
{
"MA0598.4_EHF",
9,
{
{2114, 13414, 169, 427, 140, 195, 158, 428, 695},
{8887, 456, 13116, 167, 164, 14833, 14997, 608, 2983},
{1540, 775, 377, 152, 199, 139, 101, 1538, 9061},
{2827, 723, 1706, 14622, 14865, 201, 112, 12794, 2629},
}
},
{
"MA0599.1_KLF5",
10,
{
{1429, 0, 0, 3477, 0, 5051, 0, 0, 0, 3915},
{2023, 11900, 12008, 9569, 13611, 0, 13611, 13611, 13135, 5595},
{7572, 0, 0, 0, 0, 5182, 0, 0, 0, 0},
{2587, 1711, 1603, 565, 0, 3378, 0, 0, 476, 4101},
}
},
{
"MA0600.3_RFX2",
14,
{
{270, 28, 1990, 3948, 12, 2, 9773, 215, 3132, 2007, 1359, 9266, 9876, 7},
{12, 38, 888, 237, 13197, 12326, 38, 88, 7, 128, 8298, 26, 14, 14067},
{13942, 14, 14, 8026, 93, 5, 65, 29, 12113, 13075, 354, 958, 25, 1},
{8, 13836, 12503, 1175, 1459, 3386, 184, 13479, 2, 3, 4297, 1194, 16, 309},
}
},
{
"MA0601.2_Arid3b",
7,
{
{273, 609, 104, 0, 1000, 911, 89},
{80, 119, 0, 0, 0, 0, 0},
{80, 34, 0, 0, 0, 0, 0},
{566, 238, 895, 1000, 0, 89, 911},
}
},
{
"MA0602.2_Arid5a",
8,
{
{16, 85, 96, 6, 93, 2, 4, 23},
{32, 3, 0, 0, 1, 1, 9, 3},
{3, 7, 1, 1, 1, 1, 4, 52},
{48, 5, 2, 93, 6, 96, 83, 22},
}
},
{
"MA0604.1_Atf1",
8,
{
{462, 24, 0, 1000, 0, 7, 90, 600},
{86, 16, 22, 0, 1000, 0, 198, 138},
{387, 0, 803, 0, 0, 993, 0, 163},
{65, 960, 175, 0, 0, 0, 712, 100},
}
},
{
"MA0606.3_Nfat5",
8,
{
{279, 35, 13, 16, 328, 336, 334, 315},
{17, 10, 0, 8, 8, 1, 4, 8},
{47, 9, 332, 325, 15, 10, 8, 19},
{13, 302, 11, 7, 5, 9, 10, 14},
}
},
{
"MA0610.2_DMRT3",
7,
{
{106, 0, 0, 999, 202, 0, 618},
{22, 0, 0, 0, 0, 999, 188},
{22, 999, 0, 0, 104, 0, 97},
{851, 0, 999, 0, 694, 0, 97},
}
},
{
"MA0611.3_Dux",
11,
{
{830, 118, 3041, 18, 8, 409, 2985, 3025, 9, 30, 2766},
{70, 16, 9, 10, 220, 920, 22, 22, 6, 2912, 47},
{248, 2896, 6, 58, 22, 827, 48, 5, 3, 7, 23},
{1919, 37, 11, 2981, 2817, 911, 12, 15, 3049, 118, 231},
}
},
{
"MA0615.2_Gmeb1",
6,
{
{5, 71, 0, 1, 0, 59},
{4, 1, 99, 0, 28, 33},
{33, 28, 0, 99, 1, 4},
{59, 0, 1, 0, 71, 5},
}
},
{
"MA0619.2_LIN54",
7,
{
{0, 0, 0, 438, 999, 999, 104},
{0, 0, 212, 0, 0, 0, 211},
{0, 0, 0, 562, 0, 0, 0},
{999, 999, 788, 0, 0, 0, 685},
}
},
{
"MA0621.2_mix-a",
7,
{
{130, 0, 1000, 1000, 0, 0, 938},
{146, 0, 0, 0, 0, 0, 21},
{46, 0, 0, 0, 0, 0, 21},
{679, 1000, 0, 0, 1000, 1000, 21},
}
},
{
"MA0624.3_Nfatc1",
6,
{
{128, 55, 62, 6080, 6107, 5947},
{227, 13, 16, 30, 13, 77},
{65, 6106, 6058, 27, 32, 43},
{5771, 17, 55, 54, 39, 124},
}
},
{
"MA0626.2_Npas2",
8,
{
{154, 0, 999, 81, 81, 0, 81, 74},
{377, 999, 0, 918, 0, 0, 0, 172},
{420, 0, 0, 0, 918, 0, 918, 188},
{48, 0, 0, 0, 0, 999, 0, 566},
}
},
{
"MA0627.3_POU2F3",
9,
{
{8522, 54550, 1090, 980, 946, 54915, 51382, 55302, 5115},
{6885, 194, 322, 251, 50288, 80, 567, 164, 3478},
{3029, 354, 1251, 51971, 1079, 138, 804, 233, 4098},
{37593, 931, 53366, 2827, 3716, 896, 3276, 330, 43338},
}
},
{
"MA0629.2_Rhox11",
9,
{
{13, 3, 9, 1, 4, 1, 56, 78, 52},
{56, 1, 76, 0, 0, 1, 0, 4, 10},
{6, 95, 15, 1, 94, 0, 0, 3, 1},
{25, 1, 0, 99, 2, 99, 43, 15, 36},
}
},
{
"MA0631.2_Six3",
11,
{
{72, 23, 47, 7, 2, 16, 0, 97, 0, 1, 92},
{8, 5, 10, 7, 2, 1, 0, 0, 0, 97, 3},
{8, 17, 32, 82, 90, 83, 4, 3, 0, 0, 3},
{12, 55, 10, 4, 7, 0, 95, 0, 99, 1, 2},
}
},
{
"MA0633.3_Twist2",
6,
{
{15, 48915, 9, 21, 0, 60},
{49473, 345, 16, 49583, 369, 81},
{81, 369, 49583, 16, 342, 49473},
{60, 0, 21, 9, 48918, 15},
}
},
{
"MA0635.2_BARHL2",
6,
{
{643, 12855, 12855, 12855, 443, 1570},
{0, 0, 0, 116, 12855, 0},
{0, 0, 0, 1086, 127, 12855},
{12855, 1969, 0, 4032, 7756, 1335},
}
},
{
"MA0640.3_ELF3",
9,
{
{6456, 40643, 554, 1171, 432, 662, 447, 776, 2377},
{27973, 2040, 41950, 1368, 943, 46481, 47107, 1315, 9278},
{4122, 2615, 1365, 768, 954, 566, 473, 1989, 28319},
{9951, 3204, 4633, 45195, 46173, 793, 475, 44422, 8528},
}
},
{
"MA0659.4_Mafg",
12,
{
{1157, 8434, 582, 416, 18141, 831, 804, 695, 18664, 273, 516, 12447},
{2388, 9862, 928, 397, 410, 15032, 387, 18563, 173, 222, 18113, 1934},
{15608, 1015, 361, 18551, 1193, 3504, 282, 449, 622, 18733, 878, 2413},
{965, 807, 18247, 754, 374, 751, 18645, 411, 659, 890, 611, 3324},
}
},
{
"MA0668.3_Neurod2",
8,
{
{20692, 214, 32478, 289, 29423, 752, 179, 586},
{5909, 32326, 131, 532, 2571, 548, 151, 1828},
{5852, 246, 211, 30524, 708, 313, 32176, 27651},
{504, 171, 137, 1612, 255, 31344, 451, 2892},
}
},
{
"MA0670.2_NFIA",
6,
{
{0, 0, 0, 0, 89071, 89418},
{0, 0, 93597, 93394, 0, 0},
{0, 98253, 0, 0, 0, 0},
{95496, 0, 0, 0, 0, 0},
}
},
{
"MA0671.2_NFIX",
6,
{
{11279, 132, 3, 0, 32864, 32864},
{9695, 186, 32864, 32864, 2230, 1356},
{5911, 32864, 3257, 0, 180, 12688},
{32864, 2539, 29, 0, 110, 2399},
}
},
{
"MA0679.3_ONECUT1",
9,
{
{37926, 52146, 60015, 482, 1345, 59595, 60870, 225, 48524},
{7555, 1011, 358, 294, 60181, 438, 247, 356, 3451},
{6149, 7794, 1166, 241, 278, 1226, 366, 162, 6072},
{10589, 1268, 680, 61202, 415, 960, 736, 61476, 4172},
}
},
{
"MA0680.3_Pax7",
10,
{
{9362, 38618, 39010, 872, 1152, 35354, 38882, 1086, 1108, 32141},
{3522, 858, 674, 1092, 31089, 1721, 542, 430, 1805, 1551},
{3149, 904, 719, 831, 1356, 3677, 1095, 494, 708, 1612},
{25396, 1049, 1026, 38634, 7832, 677, 910, 39419, 37808, 6125},
}
},
{
"MA0681.3_PHOX2B",
12,
{
{10344, 42696, 51239, 1742, 2451, 43074, 48550, 50675, 921, 4103, 42869, 16088},
{2748, 1935, 496, 615, 36619, 1895, 1453, 451, 329, 1923, 1936, 4909},
{2542, 2289, 508, 467, 1873, 588, 1418, 761, 372, 1232, 2155, 5569},
{37602, 6316, 993, 50412, 12293, 7679, 1815, 1349, 51614, 45978, 6276, 26670},
}
},
{
"MA0684.3_RUNX3",
8,
{
{19136, 26243, 427, 495, 6357, 611, 26121, 16137},
{2662, 315, 26293, 26208, 419, 26015, 414, 3077},
{3500, 431, 198, 385, 1911, 390, 338, 4696},
{2079, 388, 459, 289, 18690, 361, 504, 3467},
}
},
{
"MA0685.2_SP4",
9,
{
{149.038, 0.686813, 0.686813, 0.686813, 275.412, 0.686813, 0.686813, 289.148, 0.686813},
{0.686813, 0.686813, 0.686813, 0.686813, 723.214, 0.686813, 0.686813, 0.686813, 0.686813},
{654.533, 997.94, 997.94, 997.94, 0.686813, 997.94, 921.016, 660.027, 997.94},
{195.742, 0.686813, 0.686813, 0.686813, 0.686813, 0.686813, 77.6099, 50.1374, 0.686813},
}
},
{
"MA0697.3_Zic3",
7,
{
{345, 23947, 331, 354, 22980, 393, 347},
{25035, 872, 670, 24272, 568, 500, 955},
{460, 759, 24907, 756, 1768, 24314, 24340},
{334, 596, 266, 792, 858, 967, 532},
}
},
{
"MA0700.3_LHX2",
6,
{
{44, 5790, 6022, 129, 67, 6275},
{5612, 71, 101, 58, 5, 13},
{37, 52, 77, 64, 5, 6},
{640, 420, 133, 6082, 6256, 39},
}
},
{
"MA0702.3_LMX1A",
7,
{
{90, 0, 7355, 7355, 0, 0, 7355},
{2222, 31, 0, 9, 50, 0, 102},
{305, 19, 0, 0, 0, 0, 501},
{5133, 7355, 0, 0, 7355, 7355, 0},
}
},
{
"MA0705.2_Lhx8",
6,
{
{0, 5092, 5092, 0, 0, 5092},
{1996, 160, 0, 0, 2083, 0},
{0, 1670, 0, 0, 88, 1929},
{5092, 0, 0, 5092, 5092, 0},
}
},
{
"MA0707.3_MNX1",
6,
{
{0, 19178, 19178, 0, 0, 19178},
{8120, 3243, 0, 0, 2158, 0},
{0, 16561, 0, 0, 797, 0},
{11058, 0, 0, 19178, 19178, 0},
}
},
{
"MA0710.2_NOTO",
7,
{
{774, 7097, 15096, 21405, 0, 374, 21405},
{13986, 4001, 6310, 0, 0, 62, 0},
{617, 573, 0, 0, 0, 422, 2057},
{7419, 21405, 139, 0, 21405, 21405, 1904},
}
},
{
"MA0742.2_KLF12",
9,
{
{101.948, 86.3636, 0.649351, 0.649351, 47.4026, 0.649351, 5.84416, 68.1818, 0.649351},
{0.649351, 0.649351, 0.649351, 0.649351, 951.299, 0.649351, 78.5714, 0.649351, 0.649351},
{709.74, 912.338, 998.052, 998.052, 0.649351, 998.052, 725.325, 930.519, 969.481},
{187.662, 0.649351, 0.649351, 0.649351, 0.649351, 0.649351, 190.26, 0.649351, 29.2208},
}
},
{
"MA0745.3_SNAI2",
8,
{
{10322, 408, 44963, 112, 246, 78, 179, 814},
{6393, 44463, 202, 45144, 44739, 313, 254, 6467},
{26742, 323, 424, 326, 487, 196, 45257, 1263},
{2359, 622, 227, 234, 344, 45229, 126, 37272},
}
},
{
"MA0750.4_ZBTB7A",
8,
{
{417, 1, 2, 3, 18, 10, 12, 21},
{4, 0, 0, 1, 0, 982, 267, 572},
{570, 943, 995, 989, 269, 2, 267, 111},
{6, 53, 0, 4, 710, 3, 451, 293},
}
},
{
"MA0761.3_ETV1",
9,
{
{22801, 1848, 33305, 231, 378, 36130, 33368, 4235, 3343},
{4339, 32139, 3064, 275, 271, 471, 486, 1307, 3889},
{6015, 2389, 573, 36483, 36121, 375, 412, 31256, 3146},
{4184, 963, 397, 350, 569, 363, 3073, 541, 26961},
}
},
{
"MA0768.3_Lef1",
8,
{
{73, 26, 12, 19, 18, 73, 987, 130},
{788, 989, 19, 47, 18, 75, 28, 28},
{130, 21, 14, 39, 15, 882, 25, 51},
{90, 45, 1036, 976, 1030, 51, 41, 872},
}
},
{
"MA0769.3_TCF7",
7,
{
{252, 246, 302, 360, 266, 14577, 4421},
{14379, 125, 248, 62, 278, 63, 855},
{206, 67, 266, 83, 13972, 115, 1220},
{157, 14556, 14178, 14489, 478, 239, 8498},
}
},
{
"MA0782.3_PKNOX1",
10,
{
{5222, 1654, 36759, 2325, 1140, 555, 36374, 651, 33982, 2745},
{1625, 1160, 678, 4123, 878, 1004, 410, 37846, 944, 4759},
{3322, 36106, 1330, 26182, 1027, 37713, 2459, 580, 2408, 27367},
{29794, 1043, 1196, 7333, 36918, 691, 720, 886, 2629, 5092},
}
},
{
"MA0798.3_RFX3",
16,
{
{57, 6, 0, 257, 820, 2, 0, 2249, 8, 261, 506, 188, 2249, 2249, 1, 222},
{1429, 0, 6, 264, 20, 1859, 2111, 3, 5, 1, 14, 2249, 0, 2, 2249, 774},
{583, 2249, 3, 2, 1429, 15, 1, 3, 6, 1987, 1743, 21, 180, 6, 0, 1174},
{180, 0, 2249, 1992, 106, 389, 137, 7, 2249, 0, 2, 102, 6, 0, 3, 80},
}
},
{
"MA0814.3_TFAP2C",
9,
{
{3782, 736, 482, 1367, 1323, 51058, 874, 714, 4313},
{14686, 57108, 57617, 5539, 3036, 4733, 1486, 1575, 42758},
{37729, 2273, 2060, 4910, 55222, 3944, 57995, 57916, 9867},
{4622, 702, 660, 49003, 1238, 1084, 464, 614, 3881},
}
},
{
"MA0819.3_CLOCK",
7,
{
{2009, 146, 2009, 0, 244, 7, 5},
{584, 2009, 3, 2009, 11, 87, 1},
{383, 0, 52, 4, 2009, 6, 2009},
{89, 0, 0, 302, 0, 2009, 52},
}
},
{
"MA0820.2_FIGLA",
6,
{
{0, 1780, 0, 9, 56, 36},
{1780, 46, 1780, 1780, 0, 33},
{0, 0, 527, 311, 17, 1780},
{29, 14, 0, 0, 1780, 65},
}
},
{
"MA0829.3_SREBF1",
10,
{
{4921, 178, 103, 6892, 48, 191, 130, 63, 6710, 141},
{484, 165, 6770, 61, 5502, 4187, 100, 221, 118, 1456},
{1576, 128, 158, 57, 1467, 2702, 45, 6786, 116, 510},
{160, 6670, 110, 131, 124, 61, 6866, 71, 197, 5034},
}
},
{
"MA0830.3_TCF4",
8,
{
{4168, 243, 27023, 216, 356, 372, 251, 1694},
{5062, 28686, 635, 26765, 27724, 1016, 540, 18935},
{18498, 321, 1295, 1733, 1197, 679, 28432, 5281},
{1737, 215, 512, 751, 188, 27398, 242, 3555},
}
},
{
"MA0835.3_BATF3",
7,
{
{132, 245, 11670, 408, 267, 1248, 11529},
{59, 62, 92, 10589, 79, 10347, 84},
{37, 10420, 87, 560, 117, 88, 117},
{11737, 1238, 116, 408, 11502, 282, 235},
}
},
{
"MA0836.3_CEBPD",
8,
{
{210, 199, 1867, 263, 15974, 1341, 20540, 20374},
{297, 81, 299, 20683, 1022, 17458, 652, 315},
{200, 233, 17309, 214, 2625, 377, 75, 404},
{20745, 20939, 1977, 292, 1831, 2276, 185, 359},
}
},
{
"MA0853.2_Alx4",
12,
{
{16, 10, 19, 40, 2, 1, 99, 98, 1, 0, 92, 62},
{59, 24, 44, 15, 34, 8, 1, 0, 1, 1, 0, 1},
{15, 56, 16, 29, 1, 0, 1, 1, 0, 1, 8, 34},
{11, 10, 21, 16, 62, 92, 0, 1, 98, 99, 1, 2},
}
},
{
"MA0869.3_Sox11",
8,
{
{1014, 7912, 9856, 119, 10020, 9676, 9276, 506},
{764, 766, 100, 9471, 108, 264, 61, 148},
{8063, 1298, 211, 501, 49, 248, 233, 9486},
{407, 272, 81, 157, 71, 60, 678, 108},
}
},
{
"MA0874.2_Arx",
10,
{
{22, 50, 1, 1, 98, 99, 1, 1, 86, 60},
{56, 6, 38, 13, 0, 0, 1, 0, 0, 1},
{13, 38, 1, 0, 0, 1, 0, 0, 13, 38},
{10, 7, 60, 86, 1, 1, 99, 98, 1, 1},
}
},
{
"MA0877.4_BARHL1",
6,
{
{202, 833, 281, 0, 96, 3960},
{3960, 34, 223, 4, 9, 16},
{3, 3960, 33, 0, 0, 26},
{26, 46, 3960, 3960, 3960, 125},
}
},
{
"MA0883.2_Dmbx1",
10,
{
{49, 49, 25, 28, 6, 0, 94, 0, 1, 97},
{8, 8, 36, 50, 1, 1, 6, 0, 1, 0},
{31, 13, 18, 20, 93, 99, 0, 0, 0, 0},
{12, 30, 21, 3, 0, 0, 0, 99, 98, 3},
}
},
{
"MA0884.2_DUXA",
13,
{
{1136, 161, 3876, 8485, 21, 17, 4230, 6890, 5695, 0, 0, 8485, 5397},
{3104, 54, 0, 0, 2789, 1616, 508, 8, 34, 0, 4637, 10, 907},
{916, 9, 4610, 3, 34, 25, 489, 1595, 2790, 0, 0, 60, 3088},
{5381, 8485, 0, 0, 5696, 6869, 4255, 16, 29, 8485, 3848, 163, 1135},
}
},
{
"MA0885.3_Dlx2",
8,
{
{402, 288, 7088, 7045, 156, 70, 6924, 931},
{424, 6082, 164, 135, 45, 316, 22, 537},
{6256, 159, 47, 114, 61, 103, 114, 5246},
{355, 908, 138, 143, 7175, 6948, 377, 723},
}
},
{
"MA0895.2_HMBOX1",
7,
{
{75, 1231, 2, 26, 237, 1231, 753},
{25, 0, 51, 1, 50, 4, 478},
{63, 367, 1231, 5, 8, 17, 130},
{1231, 44, 5, 1231, 1231, 102, 140},
}
},
{
"MA0896.2_Hmx1",
9,
{
{69, 13, 1, 87, 88, 0, 2, 95, 88},
{6, 8, 95, 0, 11, 0, 6, 0, 1},
{16, 72, 0, 12, 0, 0, 0, 1, 4},
{9, 7, 4, 1, 1, 99, 93, 3, 6},
}
},
{
"MA0897.2_Hmx2",
15,
{
{55, 77, 17, 1, 85, 85, 1, 2, 93, 89, 36, 25, 41, 47, 9},
{19, 6, 15, 97, 0, 13, 0, 6, 0, 1, 19, 21, 27, 10, 7},
{17, 12, 57, 0, 15, 1, 0, 0, 1, 2, 11, 41, 27, 25, 9},
{9, 6, 11, 1, 0, 1, 99, 93, 5, 8, 34, 14, 5, 18, 74},
}
},
{
"MA0898.2_Hmx3",
9,
{
{76, 15, 2, 84, 87, 1, 1, 92, 87},
{7, 10, 94, 0, 12, 0, 4, 0, 2},
{11, 59, 0, 16, 0, 0, 0, 2, 3},
{6, 15, 4, 1, 1, 99, 94, 5, 7},
}
},
{
"MA0904.3_HOXB5",
6,
{
{0, 3067, 3067, 0, 6, 3067},
{537, 1031, 0, 0, 26, 0},
{0, 0, 0, 0, 1061, 564},
{3067, 0, 0, 3067, 3067, 0},
}
},
{
"MA0909.4_Hoxd13",
7,
{
{16, 5775, 5923, 0, 5955, 5923, 4227},
{5866, 5, 13, 2, 4, 37, 704},
{34, 148, 11, 3, 7, 2, 379},
{61, 49, 30, 5972, 11, 15, 667},
}
},
{
"MA0914.2_ISL2",
6,
{
{160, 5631, 3161, 218, 278, 5631},
{5631, 162, 5631, 130, 718, 206},
{126, 134, 171, 169, 13, 59},
{1019, 248, 398, 5631, 5631, 1354},
}
},
{
"MA1102.3_CTCFL",
8,
{
{1301, 17270, 86, 684, 349, 193, 351, 181},
{12867, 413, 481, 600, 1141, 767, 270, 17593},
{2033, 329, 17285, 16511, 15425, 16819, 17001, 68},
{1836, 25, 185, 242, 1122, 258, 415, 195},
}
},
{
"MA1104.3_GATA6",
8,
{
{5912, 4535, 2560, 5044, 76686, 1507, 1096, 13149},
{11831, 62936, 1439, 1393, 815, 852, 75930, 3228},
{7066, 6459, 580, 615, 819, 456, 712, 1810},
{54635, 5514, 74865, 72392, 1124, 76629, 1706, 61257},
}
},
{
"MA1105.3_GRHL2",
8,
{
{36467, 37065, 503, 34024, 2824, 642, 1878, 1752},
{1147, 712, 40446, 1543, 581, 987, 2331, 2000},
{2646, 2841, 609, 485, 37226, 39624, 748, 1220},
{1618, 1260, 320, 5826, 1247, 625, 36921, 36906},
}
},
{
"MA1107.3_KLF9",
11,
{
{2862, 4664, 287, 21899, 221, 19187, 224, 2428, 146, 18837, 792},
{4342, 17839, 24709, 2559, 24863, 1070, 24365, 22117, 24682, 4339, 20644},
{16852, 1660, 291, 708, 353, 4340, 735, 605, 205, 852, 1778},
{1523, 1416, 292, 413, 142, 982, 255, 429, 546, 1551, 2365},
}
},
{
"MA1108.3_MXI1",
6,
{
{109, 21870, 10, 20506, 0, 527},
{21382, 1, 21552, 0, 507, 114},
{97, 170, 18, 1542, 0, 21232},
{460, 7, 468, 0, 21541, 175},
}
},
{
"MA1109.2_NEUROD1",
8,
{
{1289, 17, 2241, 16, 2034, 55, 13, 59},
{452, 2240, 7, 24, 150, 51, 7, 93},
{494, 13, 16, 2152, 77, 19, 2231, 1962},
{47, 12, 18, 90, 21, 2157, 31, 168},
}
},
{
"MA1110.3_Nr1H4",
6,
{
{4597, 13, 31, 1, 163, 4589},
{83, 150, 4, 0, 4351, 29},
{49, 4542, 4671, 0, 10, 118},
{7, 31, 30, 4735, 212, 0},
}
},
{
"MA1114.2_PBX3",
11,
{
{596, 228, 6426, 335, 247, 146, 6164, 150, 6091, 369, 884},
{225, 227, 125, 788, 199, 242, 108, 6524, 129, 412, 1377},
{503, 6406, 214, 4929, 285, 6550, 604, 209, 425, 5691, 4077},
{5697, 160, 256, 969, 6290, 83, 145, 138, 376, 549, 683},
}
},
{
"MA1115.2_POU5F1",
7,
{
{12693, 83, 717, 533, 11756, 10560, 12280},
{122, 130, 192, 10310, 132, 690, 270},
{229, 67, 11571, 548, 118, 1026, 257},
{70, 12834, 634, 1723, 1108, 838, 307},
}
},
{
"MA1117.2_RELB",
7,
{
{2833, 210, 90, 144, 92, 146, 79},
{127, 107, 103, 2928, 3098, 3013, 3035},
{157, 159, 53, 40, 28, 58, 107},
{173, 2814, 3044, 178, 72, 73, 69},
}
},
{
"MA1118.2_SIX1",
9,
{
{96, 400, 1049, 1076, 43, 112, 51, 48, 1070},
{43, 77, 18, 8, 959, 871, 46, 9, 7},
{859, 90, 6, 10, 12, 31, 30, 1025, 11},
{110, 541, 35, 14, 94, 94, 981, 26, 20},
}
},
{
"MA1119.2_SIX2",
11,
{
{840, 165, 3578, 4885, 5275, 190, 586, 325, 321, 5202, 553},
{215, 56, 319, 264, 39, 4367, 4169, 295, 114, 75, 615},
{561, 5065, 273, 66, 74, 170, 196, 175, 4830, 85, 1193},
{3837, 167, 1283, 238, 65, 726, 502, 4658, 188, 91, 3092},
}
},
{
"MA1120.2_SOX13",
7,
{
{4451, 55, 4329, 4390, 156, 585, 778},
{22, 4276, 55, 48, 77, 57, 647},
{40, 60, 50, 63, 28, 3837, 2666},
{39, 161, 118, 51, 4291, 73, 461},
}
},
{
"MA1121.2_TEAD2",
7,
{
{441, 39, 517, 2, 15, 8, 8},
{17, 478, 5, 10, 8, 500, 513},
{70, 14, 11, 6, 9, 10, 3},
{14, 11, 9, 524, 510, 24, 18},
}
},
{
"MA1122.2_TFDP1",
8,
{
{263, 48, 28, 14, 36, 27, 1855, 1645},
{684, 71, 1886, 54, 80, 32, 24, 170},
{940, 1862, 22, 1932, 1865, 1919, 98, 137},
{120, 26, 71, 7, 26, 29, 30, 55},
}
},
{
"MA1124.1_ZNF24",
13,
{
{2055, 18028, 958, 432, 326, 22437, 97, 182, 354, 22034, 1010, 985, 2062},
{17056, 1816, 2102, 544, 22137, 219, 887, 330, 22068, 402, 2062, 2128, 17701},
{1345, 1967, 739, 461, 118, 501, 128, 182, 93, 589, 811, 1045, 856},
{2848, 1493, 19505, 21867, 723, 147, 22192, 22610, 789, 279, 19421, 19146, 2685},
}
},
{
"MA1125.2_ZNF384",
8,
{
{30354, 30191, 30072, 30252, 30202, 30406, 20322, 18916},
{7, 35, 21, 13, 26, 6, 2908, 3963},
{13, 19, 26, 15, 14, 0, 2767, 2898},
{59, 188, 314, 153, 191, 21, 4436, 4656},
}
},
{
"MA1146.2_NR1H4::RXRA",
13,
{
{653, 29, 22, 24, 11, 720, 144, 23, 108, 763, 134, 113, 25},
{55, 15, 9, 49, 875, 13, 121, 92, 102, 112, 773, 798, 383},
{280, 937, 646, 101, 13, 249, 75, 48, 753, 78, 9, 38, 71},
{11, 19, 324, 826, 100, 17, 660, 838, 37, 48, 83, 51, 521},
}
},
{
"MA1150.2_RORB",
10,
{
{785, 526, 233, 53, 602, 16, 32, 28, 47, 896},
{14, 26, 162, 165, 14, 25, 13, 146, 781, 15},
{29, 24, 201, 235, 358, 907, 928, 50, 17, 63},
{172, 425, 403, 547, 26, 52, 27, 776, 155, 26},
}
},
{
"MA1152.2_SOX15",
7,
{
{32, 62, 631, 3, 3, 83, 24},
{554, 412, 3, 3, 2, 21, 2},
{147, 26, 5, 6, 2, 890, 3},
{267, 501, 362, 988, 994, 5, 971},
}
},
{
"MA1153.2_Smad4",
7,
{
{88, 0, 0, 0, 0, 596, 0},
{250, 0, 0, 1000, 0, 0, 0},
{81, 1000, 0, 0, 0, 404, 1000},
{581, 0, 1000, 0, 1000, 0, 0},
}
},
{
"MA1467.3_Atoh1",
7,
{
{273, 20977, 165, 21079, 117, 280, 1158},
{20657, 170, 425, 115, 552, 159, 2163},
{208, 257, 18911, 189, 99, 20837, 15743},
{339, 73, 1976, 94, 20709, 201, 2413},
}
},
{
"MA1472.3_Bhlha15",
8,
{
{15173, 269, 21245, 113, 570, 385, 98, 562},
{3298, 21196, 127, 329, 20904, 159, 353, 2883},
{2883, 353, 159, 20904, 329, 127, 21196, 3298},
{562, 98, 385, 570, 113, 21245, 269, 15173},
}
},
{
"MA1476.3_Dlx5",
8,
{
{216, 142, 3906, 3898, 68, 33, 3836, 554},
{183, 3363, 88, 62, 26, 143, 6, 304},
{3490, 78, 19, 59, 23, 52, 37, 2658},
{188, 494, 64, 58, 3960, 3849, 198, 561},
}
},
{
"MA1478.2_DMRTA2",
6,
{
{0, 727, 578, 1710, 0, 1710},
{1, 527, 147, 9, 1710, 23},
{1710, 10, 29, 71, 0, 78},
{6, 983, 1710, 13, 3, 261},
}
},
{
"MA1484.2_ETS2",
9,
{
{16738, 643, 1279, 7, 4, 16738, 11582, 3050, 0},
{471, 16738, 16738, 0, 7, 13, 204, 0, 8136},
{3136, 1306, 0, 16738, 16738, 7, 0, 13730, 415},
{727, 0, 0, 5, 0, 0, 4953, 0, 8190},
}
},
{
"MA1487.3_FOXE1",
12,
{
{86, 581, 3126, 2547, 2255, 587, 3126, 3126, 3126, 0, 3126, 2026},
{1646, 43, 28, 113, 117, 1062, 362, 90, 0, 3126, 32, 392},
{57, 0, 402, 116, 871, 17, 0, 0, 23, 0, 18, 258},
{1479, 2545, 43, 579, 27, 2064, 20, 53, 9, 85, 110, 450},
}
},
{
"MA1499.2_HOXB4",
6,
{
{0, 3621, 9080, 0, 0, 9080},
{2103, 5459, 0, 0, 0, 0},
{0, 0, 265, 0, 271, 55},
{9080, 0, 0, 9080, 9080, 0},
}
},
{
"MA1504.2_HOXC4",
6,
{
{188, 3607, 8759, 0, 0, 8759},
{3111, 5152, 0, 0, 0, 0},
{0, 0, 583, 0, 0, 825},
{8759, 0, 0, 8759, 8759, 0},
}
},
{
"MA1507.2_HOXD4",
6,
{
{0, 1542, 3405, 0, 0, 3405},
{1184, 1862, 0, 0, 0, 0},
{0, 0, 176, 0, 0, 194},
{3405, 0, 0, 3405, 3405, 0},
}
},
{
"MA1513.2_KLF15",
8,
{
{937, 40, 93, 0, 0, 11, 55, 12},
{6506, 11234, 10940, 11368, 0, 11345, 10954, 11254},
{2117, 86, 333, 1, 11369, 2, 359, 100},
{1809, 9, 3, 0, 0, 11, 1, 3},
}
},
{
"MA1523.2_MSANTD3",
7,
{
{64, 980, 31, 37, 47, 775, 271},
{723, 0, 896, 7, 862, 140, 568},
{31, 2, 27, 0, 29, 24, 63},
{180, 16, 45, 954, 60, 59, 96},
}
},
{
"MA1524.3_Msgn1",
10,
{
{193, 363, 0, 537, 460, 537, 18, 1, 5, 37},
{21, 128, 539, 3, 8, 4, 6, 2, 8, 140},
{324, 46, 2, 0, 52, 0, 3, 531, 512, 50},
{4, 5, 1, 2, 22, 1, 515, 8, 17, 315},
}
},
{
"MA1535.2_NR2C1",
6,
{
{4866, 0, 0, 0, 0, 9622},
{227, 0, 0, 0, 9622, 0},
{4756, 9622, 9622, 271, 321, 1716},
{55, 297, 0, 9622, 0, 0},
}
},
{
"MA1537.2_NR2F1",
13,
{
{20462, 317, 468, 8, 10, 33956, 33956, 33956, 13, 242, 21, 37, 33956},
{436, 122, 42, 465, 33956, 6, 228, 48, 0, 0, 751, 33956, 279},
{13494, 33956, 33956, 1340, 641, 606, 3361, 2542, 33956, 33956, 1854, 1543, 6237},
{280, 767, 744, 33956, 2239, 19, 2711, 41, 59, 494, 33956, 4148, 720},
}
},
{
"MA1547.2_PITX2",
8,
{
{924, 0, 8019, 8019, 0, 0, 0, 881},
{2782, 51, 0, 0, 0, 8019, 8019, 4129},
{454, 0, 0, 0, 668, 0, 0, 786},
{3859, 8019, 0, 0, 8019, 0, 189, 2222},
}
},
{
"MA1548.2_PLAGL2",
8,
{
{39, 0, 0, 0, 0, 0, 0, 90},
{39, 0, 151, 799, 999, 999, 925, 684},
{813, 999, 848, 200, 0, 0, 0, 25},
{107, 0, 0, 0, 0, 0, 74, 198},
}
},
{
"MA1563.2_SOX18",
8,
{
{424, 424, 0, 424, 424, 0, 203, 382},
{81, 0, 424, 0, 35, 0, 0, 551},
{170, 0, 91, 0, 17, 0, 221, 424},
{34, 0, 2, 0, 0, 447, 228, 0},
}
},
{
"MA1578.2_VEZF1",
6,
{
{71, 1, 4, 2, 6, 10},
{790, 997, 995, 997, 989, 977},
{137, 0, 0, 0, 0, 3},
{0, 0, 0, 0, 4, 8},
}
},
{
"MA1579.2_ZBTB26",
8,
{
{274, 9, 20, 5, 1535, 27, 1582, 1134},
{872, 5, 1592, 1503, 17, 3, 22, 138},
{123, 5, 12, 13, 49, 1581, 9, 223},
{358, 1608, 3, 106, 26, 16, 14, 132},
}
},
{
"MA1581.2_ZBTB6",
9,
{
{312, 94, 29, 207, 13, 2158, 58, 56, 102},
{1157, 2080, 104, 45, 59, 28, 20, 2087, 1814},
{593, 25, 52, 409, 2148, 20, 2135, 38, 88},
{165, 28, 2042, 1566, 7, 21, 14, 46, 223},
}
},
{
"MA1583.2_ZFP57",
7,
{
{12, 24, 26, 11, 91, 38, 5116},
{37, 71, 6254, 5595, 16, 5828, 331},
{140, 6213, 16, 719, 6166, 279, 729},
{6143, 24, 36, 7, 59, 187, 156},
}
},
{
"MA1585.2_ZKSCAN1",
9,
{
{4633, 187, 6054, 18, 0, 6079, 12, 13, 605},
{456, 2268, 53, 5, 0, 48, 101, 12, 1303},
{584, 364, 20, 6092, 0, 0, 5980, 6075, 750},
{454, 3308, 0, 12, 6127, 0, 34, 27, 3469},
}
},
{
"MA1587.1_ZNF135",
14,
{
{49, 16, 4, 7, 60, 886, 17, 1, 1, 3, 36, 55, 303, 449},
{595, 858, 37, 772, 25, 3, 896, 939, 6, 936, 800, 399, 66, 35},
{122, 22, 15, 10, 862, 52, 26, 2, 2, 6, 7, 48, 523, 421},
{182, 52, 892, 159, 1, 7, 9, 6, 939, 3, 105, 446, 56, 43},
}
},
{
"MA1588.1_ZNF136",
15,
{
{1129, 1628, 3078, 38, 27, 57, 39, 433, 287, 110, 157, 83, 165, 1889, 575},
{142, 151, 29, 34, 69, 2910, 83, 93, 17, 48, 672, 60, 40, 120, 1973},
{1820, 286, 69, 34, 27, 31, 46, 511, 2799, 2995, 33, 102, 2904, 1048, 82},
{110, 1136, 25, 3095, 3078, 203, 3033, 2164, 98, 48, 2339, 2956, 92, 144, 571},
}
},
{
"MA1593.2_ZNF317",
8,
{
{9381, 281, 10344, 691, 395, 9323, 284, 10825},
{357, 10821, 85, 192, 10608, 250, 186, 208},
{480, 183, 317, 10374, 223, 289, 10730, 206},
{1245, 178, 717, 206, 237, 1601, 263, 224},
}
},
{
"MA1594.1_ZNF382",
24,
{
{3566, 620, 305, 1784, 276, 3587, 155, 4177, 420, 93, 4192, 58, 600, 4204, 14, 1957, 558, 3943, 122, 915, 184, 360, 3404, 171},
{119, 120, 332, 47, 41, 246, 2049, 16, 232, 2762, 12, 3882, 1693, 16, 4073, 1446, 43, 62, 1605, 2982, 3607, 2615, 153, 3415},
{342, 2797, 3518, 2131, 3822, 307, 305, 44, 163, 36, 25, 170, 31, 24, 39, 91, 3578, 167, 95, 143, 61, 88, 249, 143},
{225, 715, 97, 290, 113, 112, 1743, 15, 3437, 1361, 23, 142, 1928, 8, 126, 758, 73, 80, 2430, 212, 400, 1189, 446, 523},
}
},
{
"MA1596.1_ZNF460",
16,
{
{412, 49, 19, 27, 17, 851, 61, 6, 1, 13, 3, 5, 12, 516, 987, 243},
{131, 1264, 1460, 218, 1519, 495, 23, 1588, 1596, 12, 1584, 1583, 1533, 110, 175, 158},
{1023, 185, 67, 83, 47, 181, 1493, 7, 9, 17, 15, 15, 27, 930, 421, 1147},
{46, 114, 66, 1284, 29, 85, 35, 11, 6, 1570, 10, 9, 40, 56, 29, 64},
}
},
{
"MA1597.1_ZNF528",
17,
{
{84, 69, 100, 524, 32, 7, 22, 608, 579, 5, 35, 15, 606, 11, 1, 11, 16},
{380, 367, 404, 12, 3, 5, 2, 3, 4, 1, 414, 590, 2, 47, 97, 129, 558},
{66, 87, 64, 61, 573, 598, 590, 3, 26, 608, 54, 3, 7, 11, 14, 62, 8},
{86, 93, 48, 19, 8, 6, 2, 2, 7, 2, 113, 8, 1, 547, 504, 414, 34},
}
},
{
"MA1599.2_ZNF682",
11,
{
{110, 103, 100, 48, 953, 999, 6, 13, 5, 7, 66},
{85, 42, 795, 597, 72, 31, 7, 999, 1033, 1034, 896},
{774, 877, 105, 55, 20, 22, 1038, 13, 9, 10, 32},
{89, 36, 58, 358, 13, 6, 7, 33, 11, 7, 64},
}
},
{
"MA1602.2_ZSCAN29",
11,
{
{68, 20, 0, 4, 0, 989, 4, 647, 0, 306, 127},
{497, 0, 16, 993, 48, 4, 838, 0, 961, 207, 40},
{124, 977, 4, 0, 0, 0, 0, 350, 24, 310, 786},
{310, 0, 977, 0, 949, 4, 155, 0, 12, 175, 44},
}
},
{
"MA1603.2_Dmrt1",
9,
{
{3915, 17933, 211, 17489, 15568, 12433, 727, 547, 10367},
{1228, 69, 17633, 110, 482, 205, 185, 161, 1233},
{918, 82, 139, 104, 456, 322, 17032, 200, 2521},
{12234, 211, 312, 592, 1789, 5335, 351, 17387, 4174},
}
},
{
"MA1604.2_Ebf2",
9,
{
{196, 513, 435, 19235, 19155, 737, 1276, 971, 21802},
{25497, 24252, 25137, 3744, 1347, 239, 220, 580, 1437},
{376, 259, 242, 1427, 3635, 25103, 24386, 24124, 1701},
{192, 1237, 447, 1855, 2124, 182, 379, 586, 1321},
}
},
{
"MA1608.2_Isl1",
7,
{
{356, 432, 5476, 67, 64, 5462, 1089},
{4710, 4885, 30, 54, 104, 45, 410},
{192, 54, 99, 34, 39, 20, 3702},
{379, 266, 32, 5482, 5430, 110, 436},
}
},
{
"MA1615.2_Plagl1",
8,
{
{1919, 197, 1213, 187, 180, 782, 181, 12064},
{1471, 243, 356, 266, 336, 12737, 13152, 686},
{1338, 13595, 12261, 13517, 13495, 313, 422, 1032},
{9425, 118, 323, 183, 142, 321, 398, 371},
}
},
{
"MA1616.2_Prdm15",
11,
{
{252, 2011, 2121, 1942, 1801, 67, 222, 220, 19, 64, 1531},
{325, 60, 34, 47, 138, 1941, 1886, 361, 7, 23, 314},
{1333, 135, 58, 200, 152, 101, 107, 28, 2199, 2126, 220},
{327, 31, 24, 48, 146, 128, 22, 1628, 12, 24, 172},
}
},
{
"MA1618.2_Ptf1A",
9,
{
{8554, 133, 14064, 250, 12132, 126, 241, 965, 1511},
{2747, 14006, 118, 466, 1724, 224, 122, 2058, 2341},
{2414, 130, 153, 13072, 437, 118, 13868, 2854, 2295},
{726, 172, 106, 653, 148, 13973, 210, 8564, 8294},
}
},
{
"MA1620.2_Ptf1A",
8,
{
{6867, 184, 10033, 116, 256, 85, 68, 527},
{1188, 9887, 60, 8567, 9612, 94, 109, 1615},
{1410, 113, 84, 1182, 294, 98, 9972, 1516},
{826, 107, 114, 426, 129, 10014, 142, 6633},
}
},
{
"MA1623.2_Stat2",
10,
{
{969, 3554, 3736, 3738, 286, 3146, 152, 3700, 3747, 3514},
{306, 76, 75, 72, 2907, 151, 45, 49, 45, 147},
{2287, 168, 71, 87, 524, 74, 3707, 163, 98, 157},
{397, 161, 77, 62, 242, 588, 55, 47, 69, 141},
}
},
{
"MA1627.2_Wt1",
10,
{
{839, 48, 120, 21, 40, 43, 850, 31, 3294, 158},
{2948, 4546, 69, 4602, 4354, 4252, 3636, 4573, 53, 3749},
{404, 58, 319, 42, 75, 120, 101, 46, 990, 436},
{500, 39, 4183, 26, 222, 276, 104, 41, 354, 348},
}
},
{
"MA1628.2_Zic1::Zic2",
7,
{
{29, 9238, 96, 75, 8950, 11, 46},
{9594, 384, 195, 9293, 311, 512, 91},
{106, 266, 9527, 96, 627, 9279, 9631},
{163, 4, 74, 428, 4, 90, 124},
}
},
{
"MA1629.2_Zic2",
9,
{
{1161, 6888, 135, 11074, 140, 80, 10625, 192, 96},
{9933, 1765, 11476, 391, 228, 11272, 118, 133, 204},
{585, 829, 188, 186, 11484, 269, 735, 11184, 11465},
{240, 2437, 120, 268, 67, 298, 441, 410, 154},
}
},
{
"MA1630.3_ZNF281",
10,
{
{1, 1, 35, 1, 1, 720, 122, 1, 41, 47},
{1, 1, 1, 1, 1, 183, 1, 1, 1, 27},
{998, 998, 963, 998, 998, 1, 772, 998, 940, 920},
{1, 1, 1, 1, 1, 96, 105, 1, 18, 7},
}
},
{
"MA1631.2_ASCL1",
9,
{
{5836, 184, 32315, 163, 196, 368, 251, 399, 4490},
{6654, 33562, 563, 30169, 33402, 740, 445, 28844, 17883},
{18576, 321, 860, 3209, 607, 492, 33411, 2719, 2966},
{3290, 289, 618, 815, 151, 32756, 249, 2394, 9017},
}
},
{
"MA1632.2_ATF2",
10,
{
{48582, 516, 1170, 57761, 1051, 1365, 963, 4372, 57899, 2949},
{3145, 899, 408, 396, 16970, 886, 316, 53464, 218, 14153},
{6229, 328, 55318, 262, 23207, 56882, 283, 649, 768, 5971},
{1438, 57651, 2498, 975, 18166, 261, 57832, 909, 509, 36321},
}
},
{
"MA1634.2_BATF",
7,
{
{483, 1139, 45946, 2051, 1130, 4742, 45316},
{355, 570, 250, 37333, 306, 40279, 431},
{283, 40617, 341, 5573, 836, 711, 507},
{45887, 4682, 471, 2051, 44736, 1276, 754},
}
},
{
"MA1635.2_BHLHE22",
6,
{
{0, 18267, 1, 14, 0, 14},
{18331, 37, 53, 18288, 52, 15},
{11, 52, 18288, 53, 37, 18327},
{14, 0, 14, 1, 18267, 0},
}
},
{
"MA1637.2_EBF3",
9,
{
{219, 382, 336, 15089, 15926, 515, 881, 569, 16662},
{21297, 20681, 21017, 3634, 1150, 260, 230, 515, 1819},
{361, 261, 324, 1436, 3374, 21188, 20589, 20515, 1985},
{185, 738, 385, 1903, 1612, 99, 362, 463, 1596},
}
},
{
"MA1638.2_HAND2",
6,
{
{19, 29222, 12, 30192, 14, 234},
{30062, 410, 42, 30, 2276, 149},
{132, 647, 30144, 38, 31, 29851},
{70, 4, 85, 23, 27962, 49},
}
},
{
"MA1641.2_MYF5",
8,
{
{7490, 95, 10965, 100, 223, 129, 42, 578},
{1368, 10911, 47, 230, 10657, 68, 161, 1775},
{1774, 161, 69, 10658, 230, 47, 10912, 1368},
{578, 43, 129, 222, 100, 10966, 95, 7489},
}
},
{
"MA1642.2_NEUROG2",
7,
{
{278, 33720, 400, 32746, 649, 280, 1523},
{33559, 211, 793, 952, 904, 205, 2966},
{317, 301, 30392, 418, 323, 33422, 24998},
{237, 159, 2806, 275, 32515, 484, 4904},
}
},
{
"MA1644.2_NFYC",
7,
{
{287, 380, 12776, 12317, 259, 532, 11826},
{12507, 12880, 325, 376, 374, 11224, 711},
{394, 111, 103, 549, 71, 1464, 891},
{428, 245, 412, 374, 12912, 396, 188},
}
},
{
"MA1645.2_NKX2-2",
8,
{
{2438, 618, 23748, 478, 490, 397, 21326, 20003},
{20232, 24341, 463, 24693, 452, 24058, 2772, 2104},
{2293, 176, 257, 420, 295, 838, 580, 2266},
{1060, 888, 1555, 432, 24786, 730, 1345, 1650},
}
},
{
"MA1646.2_OSR2",
8,
{
{8520, 254, 13599, 216, 11678, 13725, 416, 666},
{2221, 13937, 197, 229, 703, 288, 170, 12109},
{2117, 406, 737, 14206, 901, 516, 13982, 841},
{1950, 211, 275, 157, 1526, 279, 240, 1192},
}
},
{
"MA1648.2_TCF12",
7,
{
{955, 52529, 744, 1913, 1380, 2819, 1089},
{57848, 2007, 55598, 55765, 3886, 2088, 55061},
{1186, 5607, 3780, 3536, 2625, 55922, 2314},
{1887, 1733, 1754, 662, 53985, 1047, 3412},
}
},
{
"MA1649.2_ZBTB12",
7,
{
{144, 130, 1841, 86, 4475, 4508, 51},
{4377, 216, 73, 80, 114, 65, 4511},
{175, 190, 2797, 4478, 106, 103, 50},
{71, 4231, 56, 123, 72, 91, 155},
}
},
{
"MA1650.2_ZBTB14",
8,
{
{335, 41, 93, 68, 132, 56, 4500, 99},
{3525, 4292, 294, 4078, 305, 4178, 37, 3674},
{614, 155, 4098, 319, 4043, 261, 10, 651},
{73, 59, 62, 82, 67, 52, 0, 123},
}
},
{
"MA1652.2_ZKSCAN5",
9,
{
{136, 38, 3199, 1446, 92, 73, 43, 3199, 375},
{30, 27, 62, 27, 37, 86, 24, 41, 370},
{3111, 3236, 47, 1827, 3149, 76, 3251, 62, 2034},
{50, 26, 19, 27, 49, 3092, 9, 25, 548},
}
},
{
"MA1654.2_ZNF16",
21,
{
{664, 362, 48, 353, 17, 12, 1, 832, 13, 7, 10, 800, 31, 165, 24, 611, 524, 66, 89, 59, 32},
{91, 222, 79, 14, 2, 4, 10, 0, 1, 794, 748, 17, 174, 26, 16, 92, 17, 4, 7, 160, 56},
{58, 227, 128, 312, 809, 804, 821, 1, 816, 4, 0, 12, 31, 436, 782, 95, 215, 711, 725, 75, 138},
{20, 22, 578, 154, 5, 13, 1, 0, 3, 28, 75, 4, 597, 206, 11, 35, 77, 52, 12, 539, 607},
}
},
{
"MA1655.2_ZNF341",
8,
{
{1504, 17074, 17700, 301, 17627, 168, 227, 3082},
{2043, 955, 211, 16813, 399, 359, 18003, 10946},
{13739, 513, 576, 1033, 468, 17972, 270, 2289},
{1442, 186, 241, 581, 234, 229, 228, 2411},
}
},
{
"MA1656.2_ZNF449",
10,
{
{4135, 6239, 108, 139, 64, 68, 6851, 6620, 184, 1143},
{1759, 582, 92, 7088, 7540, 7479, 300, 96, 7244, 5029},
{1463, 224, 7368, 322, 28, 54, 182, 829, 167, 473},
{303, 615, 92, 111, 28, 59, 327, 115, 65, 1015},
}
},
{
"MA1657.2_ZNF652",
9,
{
{11418, 11220, 267, 7606, 178, 220, 240, 11708, 9189},
{372, 89, 573, 106, 109, 155, 274, 215, 1216},
{317, 660, 10998, 4279, 11940, 182, 249, 205, 1032},
{266, 404, 535, 382, 146, 11816, 11610, 245, 936},
}
},
{
"MA1684.1_Foxn1",
6,
{
{1464, 0, 5235, 2287, 0, 0},
{0, 0, 0, 2948, 0, 5235},
{2558, 5235, 0, 0, 5235, 0},
{1213, 0, 0, 0, 0, 0},
}
},
{
"MA1709.2_ZIM3",
11,
{
{5336, 16896, 16502, 853, 17067, 194, 15879, 16933, 14228, 2482, 1365},
{8338, 118, 107, 15856, 38, 72, 840, 90, 306, 7474, 15232},
{1327, 106, 229, 435, 39, 16877, 165, 110, 575, 3674, 109},
{2219, 100, 382, 76, 76, 77, 336, 87, 2111, 3590, 514},
}
},
{
"MA1710.2_ZNF257",
10,
{
{1, 924, 1, 1, 239, 549, 832, 1, 434, 112},
{1, 1, 1, 1, 637, 55, 1, 1, 85, 101},
{997, 1, 997, 997, 1, 396, 166, 997, 480, 625},
{1, 74, 1, 1, 124, 1, 1, 1, 1, 162},
}
},
{
"MA1712.2_ZNF454",
17,
{
{58, 32, 6, 6, 6, 83, 160, 109, 6, 135, 109, 135, 6, 58, 263, 109, 109},
{58, 83, 853, 186, 981, 468, 314, 32, 6, 571, 724, 776, 519, 83, 288, 160, 160},
{878, 878, 6, 6, 6, 263, 391, 853, 981, 160, 32, 6, 58, 596, 417, 391, 699},
{6, 6, 135, 801, 6, 186, 135, 6, 6, 135, 135, 83, 417, 263, 32, 340, 32},
}
},
{
"MA1713.2_ZNF610",
10,
{
{176, 354, 68, 37, 18, 18, 4, 18, 6, 123},
{1222, 1347, 121, 2245, 2312, 45, 2357, 34, 2315, 1976},
{738, 392, 2118, 84, 41, 2312, 21, 45, 62, 186},
{250, 293, 79, 20, 15, 11, 4, 2289, 3, 101},
}
},
{
"MA1714.2_ZNF675",
19,
{
{142, 90, 391, 186, 140, 441, 313, 42, 695, 35, 30, 590, 110, 781, 676, 994, 991, 30, 37},
{39, 35, 261, 361, 338, 245, 19, 10, 21, 7, 5, 304, 656, 83, 108, 3, 5, 224, 5},
{651, 797, 247, 133, 94, 174, 647, 934, 233, 843, 857, 78, 35, 33, 172, 3, 3, 46, 937},
{167, 78, 101, 320, 428, 140, 21, 14, 51, 115, 108, 28, 199, 103, 44, 1, 1, 699, 21},
}
},
{
"MA1715.1_ZNF707",
15,
{
{37, 37, 12, 41, 1109, 9, 5, 4, 12, 17, 42, 57, 40, 853, 135},
{960, 1057, 1109, 1044, 5, 1111, 11, 821, 1079, 83, 15, 15, 64, 145, 819},
{34, 31, 9, 8, 17, 5, 2, 11, 9, 5, 1033, 1066, 58, 49, 121},
{126, 32, 27, 64, 26, 32, 1139, 321, 57, 1052, 67, 19, 995, 110, 82},
}
},
{
"MA1718.1_ZNF8",
20,
{
{335, 262, 2016, 58, 791, 48, 2519, 12, 1859, 49, 2538, 6, 51, 2579, 66, 2431, 458, 115, 145, 153},
{46, 343, 149, 77, 6, 81, 51, 333, 21, 11, 1, 2670, 2606, 12, 2219, 55, 73, 107, 149, 118},
{2073, 53, 432, 34, 1827, 1973, 99, 9, 774, 27, 142, 1, 15, 80, 74, 133, 749, 147, 182, 177},
{236, 2032, 93, 2521, 66, 588, 21, 2336, 36, 2603, 9, 13, 18, 19, 331, 71, 1410, 2321, 2214, 2242},
}
},
{
"MA1719.2_ZNF816",
15,
{
{155, 31, 10, 7, 15, 1037, 19, 786, 47, 38, 136, 404, 246, 149, 126},
{61, 4, 6, 6, 12, 3, 1015, 143, 85, 27, 612, 210, 106, 90, 126},
{284, 1006, 1033, 1035, 1020, 10, 13, 89, 111, 949, 53, 174, 508, 732, 683},
{553, 12, 4, 5, 6, 3, 6, 35, 810, 39, 252, 265, 193, 82, 118},
}
},
{
"MA1720.2_ZNF85",
12,
{
{155, 488, 4, 573, 5, 7, 395, 2, 323, 28, 12, 450},
{66, 4, 5, 2, 2, 5, 136, 578, 15, 21, 544, 34},
{328, 71, 571, 5, 12, 3, 42, 3, 27, 308, 14, 38},
{35, 21, 4, 4, 565, 569, 11, 1, 219, 227, 14, 62},
}
},
{
"MA1721.2_ZNF93",
14,
{
{467, 175, 117, 1455, 61, 38, 1001, 18, 23, 1659, 30, 19, 340, 72},
{279, 233, 1120, 177, 114, 2278, 92, 26, 2279, 96, 20, 2292, 138, 134},
{1499, 1857, 211, 663, 1483, 22, 1263, 2334, 42, 576, 2328, 33, 1784, 2145},
{143, 123, 940, 93, 730, 50, 32, 10, 44, 57, 10, 44, 126, 37},
}
},
{
"MA1723.2_PRDM9",
20,
{
{336, 151, 248, 37, 55, 134, 300, 774, 160, 125, 29, 450, 2, 20, 353, 397, 371, 265, 783, 318},
{37, 29, 11, 2, 2, 169, 379, 11, 204, 11, 2, 90, 2, 2, 292, 178, 2, 423, 2, 81},
{458, 713, 336, 906, 941, 485, 213, 204, 529, 853, 932, 344, 993, 976, 204, 274, 441, 107, 169, 572},
{169, 107, 406, 55, 2, 213, 107, 11, 107, 11, 37, 116, 2, 2, 151, 151, 186, 204, 46, 29},
}
},
{
"MA1724.2_Rfx6",
9,
{
{187, 1093, 344, 7215, 179, 378, 8085, 7740, 552},
{7859, 6405, 1066, 64, 102, 7474, 117, 258, 6811},
{232, 242, 146, 1205, 8215, 359, 132, 339, 552},
{272, 810, 6994, 66, 54, 339, 216, 213, 635},
}
},
{
"MA1725.2_ZNF189",
9,
{
{1112, 1467, 288, 318, 389, 336, 160, 194, 237},
{3088, 735, 15091, 413, 919, 380, 218, 15342, 15192},
{2540, 10201, 271, 414, 14163, 254, 335, 181, 135},
{9206, 3543, 296, 14801, 475, 14976, 15233, 229, 382},
}
},
{
"MA1726.2_ZNF331",
10,
{
{152, 12, 17, 864, 16, 1098, 64, 18, 165, 163},
{61, 14, 1114, 28, 10, 23, 11, 1103, 845, 660},
{83, 1115, 9, 44, 1121, 19, 1075, 15, 42, 146},
{857, 12, 13, 217, 6, 13, 3, 17, 101, 184},
}
},
{
"MA1727.2_ZNF417",
7,
{
{1, 1, 7, 1, 1, 31, 984},
{1, 1, 936, 1, 990, 954, 13},
{996, 996, 1, 996, 1, 1, 1},
{1, 1, 55, 1, 7, 13, 1},
}
},
{
"MA1728.2_ZNF549",
8,
{
{483, 72, 50, 229, 28, 55, 106, 183},
{349, 161, 4622, 175, 80, 4364, 4435, 4133},
{498, 4489, 77, 128, 4566, 177, 98, 75},
{3497, 105, 78, 4295, 153, 231, 188, 436},
}
},
{
"MA1729.2_ZNF680",
11,
{
{418, 1120, 5394, 4522, 43, 5681, 5479, 494, 5661, 4020, 202},
{4870, 4324, 60, 17, 14, 23, 13, 40, 41, 808, 396},
{133, 69, 208, 1116, 5691, 44, 203, 5144, 39, 163, 213},
{345, 253, 104, 111, 18, 18, 71, 88, 25, 775, 4955},
}
},
{
"MA1730.2_ZNF708",
9,
{
{24, 7, 7, 13, 11, 403, 5, 4, 5},
{13, 835, 54, 7, 28, 4, 771, 828, 31},
{792, 4, 8, 827, 19, 436, 49, 12, 13},
{20, 3, 780, 2, 791, 6, 24, 5, 800},
}
},
{
"MA1731.2_ZNF768",
9,
{
{211, 29, 43, 34, 1, 6, 1, 1, 1},
{478, 768, 655, 39, 950, 6, 987, 1, 25},
{268, 62, 179, 11, 29, 43, 11, 11, 973},
{43, 141, 123, 917, 20, 945, 1, 987, 1},
}
},
{
"MA1928.2_BNC2",
7,
{
{147, 134, 5303, 227, 86, 216, 5483},
{66, 72, 117, 838, 106, 5238, 54},
{96, 5184, 61, 4332, 80, 112, 56},
{5363, 282, 191, 275, 5400, 106, 79},
}
},
{
"MA1929.2_CTCF",
31,
{
{905, 914, 163, 287, 4559, 1658, 592, 1133, 720, 775, 2055, 1473, 1639, 1959, 1569, 827, 1483, 1649, 730, 224, 4283, 433, 1251, 5212, 210, 2494, 495, 232, 347, 1034, 2737},
{3839, 405, 132, 5468, 627, 1155, 986, 777, 3973, 3913, 1851, 1915, 2308, 1412, 1431, 2470, 1392, 791, 5068, 6321, 357, 3551, 2748, 244, 114, 86, 254, 76, 381, 4715, 466},
{1235, 319, 6252, 241, 390, 3322, 571, 1773, 764, 544, 1141, 2079, 1441, 1429, 2192, 942, 2269, 3152, 518, 79, 935, 2483, 618, 787, 6387, 4085, 3487, 6326, 5406, 246, 3084},
{787, 5128, 219, 770, 1190, 631, 4617, 3083, 1309, 1534, 1719, 1299, 1378, 1966, 1574, 2527, 1622, 1174, 450, 142, 1191, 299, 2149, 523, 55, 101, 2530, 132, 632, 771, 479},
}
},
{
"MA1940.2_ETV2::DRGX",
12,
{
{409, 0, 0, 1566, 1566, 416, 50, 1566, 1566, 10, 163, 1566},
{1566, 5, 2, 7, 94, 235, 730, 250, 165, 26, 178, 43},
{67, 1566, 1566, 6, 23, 870, 98, 380, 137, 22, 47, 73},
{2, 0, 4, 13, 600, 45, 836, 220, 122, 1566, 1566, 233},
}
},
{
"MA1959.2_KLF7",
8,
{
{1, 1, 1, 45, 1, 1, 150, 1},
{1, 1, 1, 788, 1, 25, 42, 1},
{997, 997, 997, 1, 997, 720, 642, 997},
{1, 1, 1, 167, 1, 254, 167, 1},
}
},
{
"MA1963.2_SATB1",
7,
{
{262, 492, 33670, 32708, 288, 32009, 30660},
{33122, 195, 164, 115, 128, 485, 881},
{140, 37, 221, 120, 123, 889, 1071},
{700, 33500, 169, 1281, 33685, 841, 1612},
}
},
{
"MA1964.2_SMAD2",
6,
{
{42, 6, 3447, 7, 3747, 1},
{3610, 3484, 149, 30, 0, 3757},
{86, 171, 154, 3703, 0, 0},
{20, 97, 8, 18, 11, 0},
}
},
{
"MA1965.2_SP5",
6,
{
{6, 7, 0, 47, 11, 0},
{20683, 20286, 0, 20649, 20451, 20604},
{3, 403, 231, 0, 234, 92},
{4, 0, 20465, 0, 0, 0},
}
},
{
"MA1967.2_TFAP4::FLI1",
14,
{
{1076, 200, 175, 0, 53, 1076, 1076, 1076, 0, 1076, 0, 0, 0, 0},
{114, 1076, 1076, 54, 104, 21, 11, 23, 1076, 0, 8, 1076, 0, 0},
{350, 365, 50, 1076, 1076, 15, 0, 169, 0, 1, 1076, 15, 0, 1076},
{103, 47, 12, 14, 91, 21, 149, 25, 0, 1, 0, 0, 1076, 0},
}
},
{
"MA1969.2_THRA",
18,
{
{24, 2, 8, 47, 4, 1, 0, 5, 158, 24, 56, 0, 20, 141, 10, 2, 2, 4},
{33, 15, 9, 5, 176, 179, 20, 138, 3, 48, 19, 5, 9, 9, 164, 177, 30, 86},
{109, 0, 160, 19, 2, 0, 0, 18, 16, 43, 77, 3, 150, 27, 3, 0, 1, 29},
{16, 165, 5, 111, 0, 2, 162, 21, 5, 67, 30, 174, 3, 5, 5, 3, 149, 63},
}
},
{
"MA1970.2_TRPS1",
8,
{
{1359, 941, 645, 874, 17440, 312, 252, 2790},
{2547, 14262, 560, 462, 215, 265, 17146, 792},
{1749, 1426, 320, 449, 329, 179, 263, 716},
{12628, 1654, 16758, 16498, 299, 17527, 622, 13985},
}
},
{
"MA1971.2_ZBED2",
7,
{
{42, 19, 1247, 1264, 1131, 17, 75},
{1195, 21, 13, 13, 94, 1217, 962},
{42, 1252, 29, 8, 41, 43, 47},
{18, 5, 8, 12, 31, 20, 213},
}
},
{
"MA1972.1_ZFP14",
15,
{
{137.739, 118.631, 994.427, 0.796178, 86.7834, 233.28, 354.299, 134.554, 223.726, 121.815, 7.16561, 978.503, 596.338, 150.478, 39.0127},
{13.535, 0.796178, 3.98089, 0.796178, 220.541, 545.382, 351.115, 675.955, 207.803, 0.796178, 0.796178, 0.796178, 89.9682, 268.312, 58.121},
{832.006, 876.592, 0.796178, 994.427, 691.879, 172.771, 64.4904, 93.1529, 182.325, 755.573, 991.242, 19.9045, 309.713, 246.019, 803.344},
{16.7197, 3.98089, 0.796178, 3.98089, 0.796178, 48.5669, 230.096, 96.3376, 386.146, 121.815, 0.796178, 0.796178, 3.98089, 335.191, 99.5223},
}
},
{
"MA1973.2_ZKSCAN3",
14,
{
{23, 17, 36, 188, 6, 0, 5, 2, 197, 3, 36, 0, 1, 136},
{149, 152, 115, 2, 1, 5, 183, 6, 3, 6, 168, 193, 192, 24},
{17, 15, 38, 19, 201, 203, 4, 2, 8, 188, 4, 1, 2, 16},
{21, 26, 21, 1, 2, 2, 18, 200, 2, 13, 2, 16, 15, 34},
}
},
{
"MA1974.2_ZNF211",
10,
{
{43, 757, 3, 781, 4, 774, 3, 10, 712, 76},
{275, 21, 17, 4, 11, 7, 776, 741, 21, 262},
{83, 13, 5, 7, 3, 6, 7, 5, 20, 44},
{393, 3, 769, 2, 776, 7, 8, 38, 41, 412},
}
},
{
"MA1975.2_ZNF214",
13,
{
{211, 158, 956, 60, 47, 871, 969, 119, 230, 100, 60, 2, 21},
{113, 708, 34, 21, 668, 2, 15, 237, 21, 113, 773, 989, 80},
{21, 34, 2, 106, 87, 126, 15, 387, 649, 191, 158, 2, 2},
{655, 100, 8, 812, 198, 2, 2, 257, 100, 596, 8, 8, 897},
}
},
{
"MA1976.3_ZNF320",
10,
{
{233, 63, 27, 23, 34, 273, 153, 563, 315, 51},
{29, 3, 0, 1, 30, 712, 768, 5, 14, 237},
{592, 809, 971, 976, 908, 5, 15, 71, 542, 145},
{146, 125, 2, 0, 28, 10, 64, 361, 129, 567},
}
},
{
"MA1977.2_ZNF324",
14,
{
{743, 47, 328, 199, 923, 706, 79, 1, 757, 84, 158, 1, 20, 20},
{10, 29, 301, 513, 10, 33, 1, 10, 56, 38, 6, 1, 291, 10},
{135, 863, 149, 15, 10, 209, 918, 987, 6, 43, 835, 997, 1, 167},
{112, 61, 222, 273, 56, 52, 1, 1, 181, 835, 1, 1, 688, 803},
}
},
{
"MA1978.2_ZNF354A",
20,
{
{277, 736, 682, 385, 223, 574, 115, 845, 845, 791, 196, 115, 304, 466, 142, 277, 709, 520, 196, 115},
{115, 88, 142, 142, 196, 88, 115, 7, 34, 88, 34, 34, 115, 196, 520, 142, 223, 34, 196, 34},
{61, 7, 34, 196, 142, 277, 34, 115, 61, 61, 196, 845, 466, 196, 34, 142, 34, 169, 169, 61},
{547, 169, 142, 277, 439, 61, 736, 34, 61, 61, 574, 7, 115, 142, 304, 439, 34, 277, 439, 791},
}
},
{
"MA1979.2_ZNF416",
10,
{
{47, 197, 48, 1, 2, 1, 2, 0, 4, 212},
{32, 25, 28, 334, 6, 7, 5, 1, 320, 38},
{26, 77, 15, 7, 1, 335, 335, 341, 3, 29},
{240, 46, 254, 3, 336, 2, 3, 3, 18, 66},
}
},
{
"MA1980.1_ZNF418",
15,
{
{487.968, 397.059, 60.1604, 616.31, 268.717, 65.508, 33.4225, 38.7701, 840.909, 733.957, 990.642, 905.08, 151.07, 6.68449, 963.904},
{295.455, 12.0321, 6.68449, 92.246, 6.68449, 6.68449, 947.861, 231.283, 28.0749, 167.112, 1.3369, 1.3369, 6.68449, 947.861, 17.3797},
{161.765, 359.626, 910.428, 44.1176, 717.914, 899.733, 17.3797, 6.68449, 86.8984, 54.8128, 6.68449, 81.5508, 803.476, 1.3369, 1.3369},
{54.8128, 231.283, 22.7273, 247.326, 6.68449, 28.0749, 1.3369, 723.262, 44.1176, 44.1176, 1.3369, 12.0321, 38.7701, 44.1176, 17.3797},
}
},
{
"MA1981.2_ZNF530",
14,
{
{46, 505, 932, 428, 33, 2, 537, 396, 893, 2, 110, 2, 8, 97},
{8, 346, 46, 53, 8, 2, 295, 193, 2, 2, 8, 2, 301, 785},
{944, 110, 14, 339, 957, 995, 78, 295, 65, 995, 881, 995, 670, 72},
{2, 40, 8, 180, 2, 2, 91, 116, 40, 2, 2, 2, 21, 46},
}
},
{
"MA1982.2_ZNF574",
14,
{
{97, 33, 68, 43, 997, 1, 983, 58, 302, 19, 58, 121, 90, 121},
{26, 409, 877, 231, 1, 4, 8, 12, 512, 15, 118, 802, 558, 490},
{618, 540, 54, 19, 1, 994, 8, 930, 129, 965, 689, 12, 224, 324},
{260, 19, 1, 707, 1, 1, 1, 1, 58, 1, 136, 65, 129, 65},
}
},
{
"MA1983.2_ZNF582",
19,
{
{25, 26, 30, 31, 6, 4, 248, 10, 7, 2, 4, 3, 262, 8, 5, 6, 127, 244, 233},
{36, 174, 33, 57, 11, 4, 40, 270, 13, 1, 1, 285, 14, 10, 283, 213, 61, 12, 15},
{34, 24, 18, 161, 4, 7, 1, 1, 7, 1, 282, 1, 5, 265, 2, 1, 59, 23, 29},
{198, 69, 212, 44, 272, 278, 4, 12, 266, 289, 6, 4, 12, 10, 3, 73, 46, 14, 16},
}
},
{
"MA1984.2_ZNF667",
11,
{
{13, 13, 855, 539, 276, 803, 13, 13, 171, 13, 855},
{66, 66, 13, 224, 13, 13, 13, 961, 118, 961, 118},
{276, 118, 66, 66, 697, 171, 908, 13, 13, 13, 13},
{645, 803, 66, 171, 13, 13, 66, 13, 697, 13, 13},
}
},
{
"MA1985.1_ZNF669",
15,
{
{145, 25, 25, 125, 45, 5, 925, 5, 5, 705, 5, 25, 485, 105, 65},
{125, 5, 5, 185, 625, 5, 65, 485, 5, 205, 885, 805, 65, 485, 105},
{585, 965, 965, 585, 5, 985, 5, 5, 985, 25, 5, 85, 385, 225, 105},
{145, 5, 5, 105, 325, 5, 5, 505, 5, 65, 105, 85, 65, 185, 725},
}
},
{
"MA1986.2_ZNF692",
8,
{
{1403, 0, 31, 27, 41, 3, 10535, 852},
{1314, 90, 4, 10689, 10446, 10545, 0, 4998},
{6833, 10642, 10684, 7, 241, 176, 210, 3703},
{1195, 13, 26, 22, 17, 21, 0, 1192},
}
},
{
"MA1987.2_ZNF701",
17,
{
{27, 943, 27, 301, 836, 51, 86, 443, 443, 432, 74, 15, 15, 182, 110, 432, 693},
{15, 3, 27, 610, 15, 515, 503, 158, 122, 98, 3, 3, 51, 3, 3, 86, 51},
{955, 51, 943, 86, 134, 253, 146, 193, 217, 384, 896, 979, 920, 753, 872, 455, 146},
{3, 3, 3, 3, 15, 182, 265, 205, 217, 86, 27, 3, 15, 62, 15, 27, 110},
}
},
{
"MA1988.2_Atf3",
7,
{
{581, 1561, 53318, 2262, 2338, 5421, 52046},
{669, 443, 356, 45670, 504, 46610, 673},
{357, 48774, 471, 4498, 1365, 574, 1086},
{53085, 3914, 547, 2262, 50485, 2087, 887},
}
},
{
"MA1989.2_Bcl11B",
9,
{
{24743, 31408, 36130, 1391, 1058, 36734, 1718, 36053, 23689},
{5084, 2339, 1397, 36798, 37476, 940, 35985, 1397, 3546},
{3712, 3044, 1662, 762, 416, 796, 1217, 1246, 7120},
{6252, 3000, 602, 840, 841, 1321, 871, 1095, 5436},
}
},
{
"MA1992.2_Ikzf3",
9,
{
{51, 1054, 4, 18, 1130, 1058, 102, 115, 125},
{998, 62, 7, 16, 25, 12, 45, 147, 141},
{103, 48, 1166, 1141, 22, 20, 1011, 111, 808},
{31, 19, 6, 8, 6, 93, 25, 810, 109},
}
},
{
"MA1993.2_Neurod2",
6,
{
{14, 53280, 8, 17, 0, 39},
{53913, 310, 15, 53984, 434, 58},
{58, 434, 53984, 15, 310, 53913},
{39, 0, 17, 8, 53280, 14},
}
},
{
"MA1994.2_Nkx2-1",
7,
{
{289, 15478, 168, 369, 252, 895, 15245},
{14886, 275, 15640, 162, 518, 657, 243},
{181, 146, 118, 605, 315, 14172, 213},
{886, 343, 316, 15106, 15157, 518, 541},
}
},
{
"MA1996.2_Nr1H2",
6,
{
{8549, 88, 91, 61, 147, 8642},
{191, 171, 36, 35, 8483, 51},
{132, 8521, 8740, 41, 72, 241},
{99, 191, 104, 8834, 269, 37},
}
},
{
"MA1997.2_Olig2",
6,
{
{10, 59733, 14, 41, 0, 50},
{60968, 668, 18, 61069, 741, 114},
{114, 741, 61069, 18, 668, 60968},
{50, 0, 41, 14, 59733, 10},
}
},
{
"MA1998.2_Prdm14",
8,
{
{735, 293, 544, 267, 415, 132, 203, 12559},
{1081, 571, 381, 12509, 1276, 12030, 278, 505},
{11199, 12447, 1234, 562, 183, 891, 128, 393},
{826, 530, 11682, 503, 11967, 788, 13232, 384},
}
},
{
"MA1999.2_Prdm5",
11,
{
{36, 59, 18, 20, 39, 16, 22, 575, 18, 43, 88},
{60, 86, 43, 677, 31, 677, 685, 81, 59, 518, 145},
{580, 50, 37, 13, 20, 30, 18, 40, 128, 86, 67},
{64, 545, 642, 30, 650, 17, 15, 44, 535, 93, 440},
}
},
{
"MA2001.2_Six4",
7,
{
{4063, 3970, 209, 480, 202, 124, 4124},
{99, 112, 3506, 3352, 268, 146, 62},
{57, 62, 115, 114, 210, 3906, 52},
{72, 147, 461, 345, 3611, 115, 53},
}
},
{
"MA2002.2_Zfp335",
7,
{
{12, 2, 78, 0, 0, 2, 72},
{5, 82, 3, 2, 0, 81, 1},
{15, 0, 0, 81, 82, 1, 10},
{52, 0, 3, 1, 2, 0, 1},
}
},
{
"MA2093.1_HOXB1",
7,
{
{71, 0, 2003, 2003, 0, 0, 2003},
{705, 412, 450, 0, 0, 253, 47},
{1298, 0, 307, 0, 1, 262, 633},
{0, 2003, 0, 0, 2003, 2003, 0},
}
},
{
"MA2098.1_ZNF766",
9,
{
{6635, 7378, 51, 7935, 8002, 7986, 67, 326, 1645},
{373, 20, 67, 95, 26, 15, 7904, 7492, 1715},
{831, 431, 5092, 20, 21, 47, 35, 56, 321},
{230, 240, 2859, 19, 20, 21, 63, 195, 4388},
}
},
{
"MA2099.1_ZNF770",
8,
{
{292, 3968, 179, 101, 37, 87, 35, 9257},
{12613, 857, 79, 13393, 14096, 140, 14154, 3865},
{374, 9119, 13947, 681, 133, 215, 86, 485},
{1052, 387, 126, 156, 65, 13889, 56, 724},
}
},
{
"MA2101.1_ZNF677",
12,
{
{515, 1022, 254, 1498, 1515, 31, 1499, 1339, 34, 1475, 43, 165},
{98, 145, 373, 18, 6, 10, 51, 43, 1447, 9, 35, 869},
{811, 271, 125, 49, 22, 1511, 17, 65, 40, 9, 1413, 185},
{157, 143, 829, 16, 38, 29, 14, 134, 60, 88, 90, 362},
}
},
{
"MA2102.1_ZBTB17",
8,
{
{206, 277, 1, 6, 32, 284, 4, 16},
{34, 7, 13, 238, 23, 0, 10, 41},
{42, 10, 0, 23, 234, 13, 7, 33},
{16, 4, 284, 31, 9, 1, 277, 208},
}
},
{
"MA2121.1_ZNF213",
12,
{
{119, 26, 18, 15, 577, 10, 12, 16, 229, 42, 61, 216},
{89, 581, 603, 630, 34, 13, 25, 642, 97, 76, 319, 86},
{403, 52, 34, 34, 54, 661, 639, 22, 124, 519, 260, 330},
{76, 28, 32, 8, 22, 3, 11, 7, 237, 50, 47, 55},
}
},
{
"MA2122.1_Ebf4",
11,
{
{619, 323, 159, 252, 476, 7458, 763, 618, 468, 1348, 7681},
{821, 6941, 8753, 8501, 8145, 423, 247, 118, 96, 404, 802},
{1246, 474, 87, 83, 219, 421, 7880, 8414, 8591, 7354, 498},
{6701, 1649, 388, 551, 547, 1085, 497, 237, 232, 281, 406},
}
},
{
"MA2124.1_Hmga1",
8,
{
{25051, 820, 1034, 695, 651, 770, 24433, 9680},
{71, 393, 200, 194, 264, 409, 473, 2348},
{188, 421, 303, 138, 237, 294, 358, 2438},
{496, 24172, 24269, 24779, 24654, 24333, 542, 11340},
}
},
{
"MA2125.1_Zfp809",
9,
{
{828, 23, 15, 20, 10, 1529, 32, 287, 217},
{66, 41, 1607, 1610, 1621, 26, 35, 1218, 1091},
{81, 23, 18, 14, 16, 73, 1572, 99, 115},
{690, 1578, 25, 21, 18, 37, 26, 61, 242},
}
},
{
"MA2126.1_Zfp961",
8,
{
{18, 13, 11, 8, 23, 12, 9, 1214},
{20, 22, 13, 1219, 8, 1367, 1353, 74},
{1372, 1312, 1278, 9, 1372, 23, 30, 69},
{8, 71, 116, 182, 15, 16, 26, 61},
}
},
{
"MA2323.1_Pgr",
17,
{
{272, 366, 33, 334, 453, 11, 428, 247, 285, 135, 33, 20, 14, 58, 12, 29, 58},
{85, 7, 14, 41, 12, 438, 17, 77, 61, 94, 24, 21, 20, 75, 440, 83, 67},
{73, 99, 432, 61, 12, 26, 21, 87, 61, 96, 17, 444, 11, 35, 7, 11, 98},
{63, 21, 14, 57, 16, 18, 27, 82, 86, 168, 419, 8, 448, 325, 34, 370, 270},
}
},
{
"MA2324.1_BCL11A",
7,
{
{343, 180, 125, 5724, 155, 143, 4495},
{5024, 120, 281, 92, 5855, 5964, 641},
{591, 165, 5747, 100, 141, 55, 385},
{307, 5800, 112, 349, 114, 103, 744},
}
},
{
"MA2325.1_EPAS1",
9,
{
{73, 28, 1, 620, 2, 7, 5, 410, 14},
{352, 23, 635, 4, 629, 2, 36, 174, 323},
{115, 545, 1, 15, 6, 626, 16, 43, 255},
{100, 44, 3, 1, 3, 5, 583, 13, 48},
}
},
{
"MA2326.1_IKZF2",
6,
{
{11101, 2, 5, 11264, 11159, 21},
{208, 127, 7, 25, 191, 57},
{79, 11244, 11270, 17, 26, 11273},
{6, 21, 112, 88, 18, 43},
}
},
{
"MA2327.1_PGR",
9,
{
{29390, 299, 27485, 5276, 8275, 8527, 328, 765, 173},
{121, 28612, 363, 6470, 6654, 9602, 1695, 185, 190},
{189, 185, 1689, 9598, 6656, 6465, 364, 28617, 122},
{164, 768, 327, 8520, 8279, 5270, 27477, 297, 29379},
}
},
{
"MA2328.1_ZBED4",
10,
{
{41, 26, 29, 17, 6, 11, 14, 12, 22, 19},
{479, 419, 549, 14, 621, 391, 598, 604, 19, 589},
{80, 65, 62, 608, 26, 28, 34, 23, 580, 35},
{60, 150, 20, 21, 7, 230, 14, 21, 39, 17},
}
},
{
"MA2329.1_ZBTB11",
9,
{
{128, 1935, 13, 79, 38, 29, 15, 25, 44},
{1926, 120, 2192, 39, 33, 2342, 2328, 74, 230},
{188, 262, 84, 101, 31, 15, 25, 1977, 2030},
{153, 78, 106, 2176, 2293, 9, 27, 319, 91},
}
},
{
"MA2330.2_ZBTB24",
12,
{
{7, 179, 110, 91, 182, 920, 57, 14, 852, 22, 34, 24},
{937, 54, 54, 659, 725, 8, 5, 15, 11, 933, 870, 196},
{19, 26, 380, 90, 31, 52, 916, 964, 66, 11, 8, 49},
{37, 741, 456, 160, 62, 20, 22, 7, 71, 34, 88, 731},
}
},
{
"MA2331.1_ZNF157",
21,
{
{371, 50, 44, 105, 58, 450, 55, 4, 530, 369, 2, 512, 0, 522, 2, 59, 14, 52, 48, 421, 35},
{15, 27, 64, 331, 404, 17, 13, 515, 3, 1, 8, 3, 245, 3, 524, 293, 23, 48, 205, 47, 412},
{117, 422, 417, 40, 13, 10, 443, 0, 2, 163, 3, 16, 1, 9, 2, 23, 12, 54, 24, 34, 45},
{33, 37, 11, 60, 61, 59, 25, 17, 1, 3, 523, 5, 290, 2, 8, 161, 487, 382, 259, 34, 44},
}
},
{
"MA2332.1_ZNF175",
9,
{
{923, 114, 1333, 26, 44, 1399, 1343, 99, 126},
{177, 1138, 66, 26, 12, 32, 32, 44, 144},
{207, 142, 42, 1397, 1373, 21, 28, 1309, 102},
{169, 82, 35, 27, 47, 24, 73, 24, 1104},
}
},
{
"MA2333.1_ZNF35",
7,
{
{13011, 12763, 836, 719, 1097, 548, 13931},
{834, 690, 655, 762, 12495, 450, 385},
{554, 693, 561, 626, 898, 172, 460},
{871, 1124, 13218, 13163, 780, 14100, 494},
}
},
{
"MA2334.1_ZNF547",
13,
{
{42, 16, 3, 38, 402, 423, 27, 2, 3, 280, 238, 3, 289},
{15, 12, 420, 12, 13, 2, 11, 8, 429, 43, 10, 411, 69},
{42, 394, 3, 4, 12, 10, 2, 393, 3, 16, 177, 4, 20},
{338, 15, 11, 383, 10, 2, 397, 34, 2, 98, 12, 19, 59},
}
},
{
"MA2335.1_ZNF558",
29,
{
{540, 190, 75, 62, 129, 504, 16, 53, 619, 605, 609, 25, 602, 16, 643, 3, 251, 606, 619, 78, 208, 2, 590, 75, 643, 149, 548, 19, 65},
{22, 28, 114, 23, 9, 19, 33, 8, 10, 31, 1, 5, 11, 519, 2, 56, 91, 16, 11, 139, 362, 146, 12, 532, 0, 150, 10, 35, 320},
{52, 71, 40, 67, 509, 110, 10, 555, 18, 9, 43, 609, 33, 7, 5, 9, 249, 18, 16, 35, 15, 62, 27, 10, 5, 258, 55, 14, 25},
{41, 366, 426, 503, 8, 22, 596, 39, 8, 10, 2, 16, 9, 113, 5, 587, 64, 15, 9, 403, 70, 445, 26, 38, 7, 98, 42, 587, 245},
}
},
{
"MA2336.1_ZSCAN21",
7,
{
{703, 896, 28, 17, 893, 25, 37},
{124, 16, 25, 744, 21, 881, 9},
{55, 25, 853, 32, 22, 30, 16},
{65, 10, 41, 154, 11, 11, 885},
}
},
{
"MA2337.1_Nr1h3",
6,
{
{3796, 0, 2, 10, 5, 3836},
{31, 27, 17, 5, 3851, 6},
{35, 3832, 3839, 1600, 1, 19},
{0, 3, 4, 2247, 5, 1},
}
},
{
"MA2339.1_Nanog",
7,
{
{480, 143, 6992, 7959, 235, 348, 8076},
{164, 7298, 400, 206, 96, 7421, 131},
{7830, 93, 365, 196, 124, 149, 180},
{190, 1130, 907, 303, 8209, 746, 277},
}
},
{
"MA2341.1_FEZF2",
8,
{
{17, 5, 4, 231, 6, 8, 7, 14},
{202, 206, 258, 15, 8, 224, 247, 10},
{10, 9, 0, 14, 251, 28, 2, 8},
{36, 45, 3, 5, 0, 5, 9, 233},
}
},
{
"MA2457.1_ZNF260",
22,
{
{1630, 135, 659, 1637, 68, 80, 82, 1994, 1806, 8, 1993, 14, 34, 1998, 5, 230, 30, 1973, 331, 13, 335, 1597},
{89, 1581, 1097, 43, 89, 2, 1, 5, 19, 21, 3, 1605, 33, 6, 349, 6, 1902, 3, 10, 1942, 1316, 24},
{174, 90, 90, 293, 35, 1916, 1921, 5, 182, 3, 8, 159, 6, 1, 8, 1481, 43, 21, 1660, 8, 17, 357},
{115, 202, 162, 35, 1816, 10, 4, 4, 1, 1976, 4, 230, 1935, 3, 1646, 291, 33, 11, 7, 45, 340, 30},
}
},
{
"MA2458.1_ZNF146",
15,
{
{1323, 5494, 8578, 35, 11014, 3659, 41, 11063, 37, 63, 52, 289, 10334, 293, 941},
{219, 3688, 220, 84, 68, 468, 126, 35, 830, 89, 10685, 10576, 217, 1979, 927},
{9506, 203, 2539, 59, 194, 7011, 62, 245, 147, 61, 29, 14, 538, 344, 3712},
{374, 2037, 85, 11244, 146, 284, 11193, 79, 10408, 11209, 656, 543, 333, 8806, 5842},
}
},
{
"MA2462.1_ZNF250",
14,
{
{43, 160, 219, 32, 27, 251, 247, 247, 250, 0, 237, 21, 58, 125},
{13, 42, 8, 23, 198, 4, 1, 0, 1, 249, 0, 0, 50, 32},
{30, 19, 8, 7, 4, 1, 9, 8, 5, 2, 4, 216, 11, 80},
{171, 36, 22, 195, 28, 1, 0, 2, 1, 6, 16, 20, 138, 20},
}
},
{
"MA2470.1_ZBTB48",
7,
{
{21, 1, 0, 0, 9, 369, 529},
{139, 983, 992, 1000, 12, 24, 60},
{29, 12, 1, 0, 0, 313, 398},
{812, 5, 8, 1, 980, 295, 14},
}
},
{
"MA2484.1_Dmrtb1",
13,
{
{434, 1671, 931, 4003, 54, 3842, 3130, 2262, 131, 91, 3349, 1040, 449},
{244, 1082, 426, 20, 3906, 50, 232, 29, 67, 38, 125, 156, 3065},
{3029, 259, 247, 25, 78, 11, 197, 95, 3844, 62, 272, 829, 254},
{386, 1081, 2489, 45, 55, 190, 534, 1707, 51, 3902, 347, 2068, 325},
}
},
{
"MA2485.1_Duxbl1",
13,
{
{164, 60, 770, 971, 28, 8, 14, 987, 990, 3, 0, 850, 915},
{308, 86, 15, 7, 301, 928, 251, 10, 2, 5, 994, 6, 8},
{46, 39, 202, 17, 13, 11, 9, 1, 4, 1, 1, 1, 42},
{483, 816, 14, 6, 659, 54, 727, 3, 5, 992, 6, 144, 36},
}
},
{
"MA2486.1_Fosb",
7,
{
{207, 466, 19732, 824, 385, 2090, 19346},
{269, 124, 98, 16751, 65, 17493, 185},
{114, 18103, 101, 1628, 313, 108, 338},
{19492, 1389, 151, 879, 19319, 391, 213},
}
},
{
"MA2487.1_ZBTB21",
6,
{
{8504, 34, 180, 34, 150, 8141},
{0, 8462, 6333, 18, 8246, 84},
{30, 7, 2008, 210, 28, 302},
{15, 46, 28, 8287, 125, 22},
}
},
{
"MA2488.1_ZBTB40",
11,
{
{7717, 7718, 11435, 11268, 306, 280, 250, 146, 12315, 453, 1198},
{1394, 1788, 397, 184, 11831, 133, 143, 158, 190, 467, 1097},
{1690, 1338, 397, 918, 297, 101, 272, 98, 197, 194, 952},
{2122, 2079, 694, 553, 489, 12409, 12258, 12521, 221, 11809, 9676},
}
},
{
"MA2489.1_ZFP28",
18,
{
{413, 198, 63, 126, 9, 5, 38, 797, 7, 14, 5, 5, 109, 33, 22, 110, 111, 192},
{47, 135, 34, 71, 8, 938, 107, 27, 41, 40, 3, 952, 104, 21, 855, 67, 47, 48},
{396, 64, 40, 75, 3, 7, 6, 148, 5, 10, 4, 4, 11, 4, 8, 26, 217, 629},
{163, 622, 882, 747, 999, 69, 868, 47, 966, 955, 1007, 58, 795, 961, 134, 816, 644, 150},
}
},
{
"MA2490.1_ZFP3",
12,
{
{333, 517, 540, 5, 2, 1, 11, 2, 547, 14, 121, 16},
{42, 28, 8, 567, 7, 559, 550, 3, 7, 316, 47, 473},
{189, 23, 27, 3, 1, 0, 4, 3, 18, 27, 83, 21},
{14, 10, 3, 3, 568, 18, 13, 570, 6, 221, 327, 68},
}
},
{
"MA2491.1_ZNF134",
15,
{
{116, 61, 203, 11, 9, 1442, 706, 3, 26, 47, 1378, 9, 113, 1109, 267},
{1196, 1408, 225, 31, 1602, 91, 860, 1639, 12, 18, 196, 27, 106, 43, 86},
{201, 105, 150, 147, 12, 77, 45, 6, 25, 1570, 53, 15, 384, 464, 1200},
{144, 83, 1079, 1468, 34, 47, 46, 9, 1594, 22, 30, 1606, 1054, 41, 104},
}
},
{
"MA2492.1_ZNF18",
9,
{
{1820, 163, 142, 168, 464, 161, 11717, 8942, 690},
{268, 184, 249, 102, 149, 73, 386, 682, 7005},
{9763, 12510, 105, 12617, 644, 12597, 162, 1889, 1930},
{1090, 84, 12445, 54, 11684, 110, 676, 1428, 3316},
}
},
{
"MA2493.1_ZNF322",
13,
{
{56, 83, 9, 8, 34, 20, 10, 565, 3, 283, 34, 240, 53},
{60, 464, 580, 3, 8, 459, 12, 20, 591, 43, 229, 89, 70},
{310, 20, 8, 5, 555, 113, 4, 10, 2, 117, 286, 103, 413},
{176, 35, 5, 586, 5, 10, 576, 7, 6, 159, 53, 170, 66},
}
},
{
"MA2494.1_ZNF436",
22,
{
{116, 2112, 82, 19, 190, 81, 64, 93, 82, 130, 3196, 339, 69, 3329, 3630, 14, 117, 66, 97, 151, 30, 108},
{2911, 395, 3549, 3104, 73, 3696, 3262, 113, 3566, 3445, 66, 27, 11, 304, 30, 5, 2906, 3619, 1455, 352, 3621, 3246},
{137, 777, 63, 47, 158, 28, 31, 53, 64, 15, 426, 3163, 3772, 197, 157, 3835, 260, 25, 48, 227, 31, 85},
{697, 577, 167, 691, 3440, 56, 504, 3602, 149, 271, 173, 332, 9, 31, 44, 7, 578, 151, 2261, 3131, 179, 422},
}
},
{
"MA2495.1_ZNF490",
10,
{
{1022, 2484, 58, 5464, 287, 97, 5383, 292, 5287, 180},
{268, 374, 5437, 21, 42, 5430, 123, 433, 65, 1261},
{3531, 2369, 37, 54, 5232, 18, 30, 995, 178, 120},
{772, 366, 61, 54, 32, 48, 57, 3873, 63, 4032},
}
},
{
"MA2496.1_ZNF596",
11,
{
{421, 535, 48, 2198, 15, 2220, 49, 651, 70, 1935, 214},
{411, 1790, 22, 139, 54, 158, 38, 1739, 112, 270, 376},
{1524, 107, 2400, 101, 2419, 70, 2392, 62, 2269, 213, 1784},
{146, 70, 32, 64, 14, 54, 23, 50, 51, 84, 128},
}
},
{
"MA2497.1_ZNF623",
20,
{
{624, 126, 178, 20, 4221, 4395, 4253, 109, 145, 46, 162, 35, 254, 79, 2433, 133, 191, 139, 2604, 722},
{48, 96, 22, 4354, 159, 15, 12, 24, 18, 3517, 4203, 4362, 232, 18, 126, 17, 83, 2608, 396, 231},
{3736, 100, 4160, 9, 33, 33, 155, 4173, 4211, 143, 18, 6, 88, 4336, 1144, 4270, 4093, 82, 1030, 3168},
{39, 4125, 87, 64, 34, 4, 27, 141, 73, 741, 64, 44, 3873, 14, 744, 27, 80, 1618, 417, 326},
}
},
{
"MA2504.1_BCL11A",
8,
{
{166, 17, 20, 2110, 15, 21, 2130, 1259},
{300, 10, 11, 16, 2128, 2122, 18, 430},
{190, 19, 2118, 28, 12, 7, 8, 257},
{1517, 2127, 24, 19, 18, 23, 17, 227},
}
},
{
"MA2506.1_MYT1",
7,
{
{546, 939, 1000, 0, 0, 0, 70},
{88, 56, 0, 1000, 0, 0, 88},
{75, 0, 0, 0, 0, 0, 25},
{291, 5, 0, 0, 1000, 1000, 817},
}
},
{
"MA2507.1_NACC2",
24,
{
{424, 163, 633, 9, 794, 16, 26, 148, 274, 694, 353, 493, 495, 234, 160, 95, 858, 0, 976, 5, 217, 15, 239, 164},
{9, 441, 13, 754, 8, 18, 16, 77, 292, 146, 9, 44, 102, 198, 15, 359, 4, 942, 2, 167, 8, 220, 67, 195},
{293, 42, 351, 21, 195, 1, 913, 35, 354, 1, 283, 4, 128, 8, 432, 418, 110, 0, 21, 18, 762, 19, 575, 20},
{274, 354, 3, 216, 3, 965, 45, 740, 80, 159, 355, 459, 275, 560, 393, 128, 28, 58, 1, 810, 13, 746, 119, 621},
}
},
{
"MA2508.1_CASZ1",
14,
{
{409, 325, 198, 104, 121, 270, 256, 190, 18, 209, 998, 955, 922, 611},
{61, 18, 27, 209, 221, 235, 644, 800, 749, 643, 2, 0, 0, 70},
{72, 31, 0, 25, 94, 213, 67, 10, 16, 25, 0, 20, 0, 51},
{458, 626, 775, 662, 564, 282, 33, 0, 217, 123, 0, 25, 78, 268},
}
},
{
"MA2509.1_ZBTB5",
10,
{
{61, 73, 6, 1000, 6, 0, 55, 835, 0, 24},
{0, 0, 0, 0, 0, 1000, 586, 43, 542, 159},
{866, 500, 994, 0, 0, 0, 18, 73, 348, 12},
{73, 427, 0, 0, 994, 0, 341, 49, 110, 805},
}
},
{
"MA2510.1_ZBTB41",
18,
{
{236, 4, 0, 24, 39, 87, 197, 256, 179, 116, 220, 725, 132, 16, 4, 181, 67, 112},
{26, 0, 2, 16, 287, 360, 545, 472, 272, 335, 222, 37, 45, 0, 0, 124, 252, 65},
{712, 953, 996, 915, 554, 266, 165, 55, 277, 250, 395, 173, 823, 976, 900, 620, 592, 555},
{26, 43, 2, 45, 120, 287, 93, 217, 272, 299, 163, 65, 0, 8, 96, 75, 89, 268},
}
},
{
"MA2511.1_ZNF335",
8,
{
{1000, 48, 0, 963, 0, 0, 41, 223},
{0, 0, 0, 26, 1000, 1000, 914, 658},
{0, 952, 1000, 0, 0, 0, 19, 33},
{0, 0, 0, 11, 0, 0, 26, 86},
}
},
{
"MA2512.1_ZNF648",
9,
{
{14, 24, 0, 0, 0, 40, 52, 218, 124},
{976, 0, 830, 1000, 962, 888, 410, 296, 710},
{6, 78, 8, 0, 0, 0, 8, 52, 78},
{4, 898, 162, 0, 38, 72, 530, 434, 88},
}
},
{
"MA2513.1_FLYWCH1",
21,
{
{963, 0, 1, 11, 4, 845, 0, 3, 4, 27, 905, 4, 4, 5, 2, 915, 2, 5, 54, 63, 963},
{11, 10, 0, 922, 894, 2, 10, 0, 814, 20, 2, 33, 0, 895, 625, 3, 0, 1, 854, 354, 2},
{15, 0, 116, 10, 1, 42, 1, 0, 1, 889, 59, 125, 11, 61, 199, 45, 2, 25, 7, 390, 1},
{11, 990, 883, 57, 101, 111, 989, 997, 181, 64, 34, 838, 985, 39, 174, 37, 996, 969, 85, 193, 34},
}
},
{
"MA2514.1_ZNF853",
8,
{
{203, 222, 900, 849, 26, 10, 196, 32},
{709, 286, 23, 87, 31, 969, 13, 605},
{52, 78, 30, 22, 914, 12, 779, 49},
{36, 414, 47, 42, 29, 9, 12, 314},
}
},
{
"MA2515.1_ZNF865",
12,
{
{31, 32, 1, 1, 1, 1, 62, 32, 224, 95, 159, 63},
{1, 32, 1, 1, 1, 190, 1, 929, 1, 725, 32, 905},
{967, 32, 997, 1, 997, 31, 936, 19, 660, 63, 746, 31},
{1, 904, 1, 997, 1, 778, 1, 20, 115, 117, 63, 1},
}
},
{
"MA2516.1_ZSCAN2",
30,
{
{890, 938, 7, 7, 0, 7, 34, 82, 7, 34, 96, 199, 417, 294, 185, 0, 0, 28, 780, 664, 7, 0, 130, 274, 602, 514, 41, 34, 34, 62},
{89, 0, 0, 0, 569, 986, 199, 62, 849, 671, 55, 171, 185, 55, 28, 21, 993, 21, 48, 137, 972, 637, 103, 377, 199, 41, 96, 678, 583, 472},
{0, 34, 993, 28, 34, 0, 0, 62, 21, 14, 144, 390, 192, 233, 780, 21, 7, 0, 151, 151, 0, 0, 110, 185, 130, 315, 130, 76, 34, 62},
{21, 28, 0, 965, 397, 7, 767, 794, 123, 281, 705, 240, 206, 418, 7, 958, 0, 951, 21, 48, 21, 363, 657, 164, 69, 130, 733, 212, 349, 404},
}
},
{
"MA2517.1_ZSCAN25",
12,
{
{187, 46, 1000, 3, 24, 0, 12, 68, 3, 793, 189, 15},
{0, 838, 0, 0, 0, 0, 22, 0, 0, 58, 3, 0},
{813, 41, 0, 997, 976, 1000, 963, 12, 997, 81, 803, 657},
{0, 75, 0, 0, 0, 0, 3, 920, 0, 68, 5, 328},
}
},
{
"MA2518.1_ZNF551",
24,
{
{32, 22, 17, 13, 333, 280, 7, 342, 340, 340, 325, 325, 0, 6, 19, 10, 7, 67, 318, 15, 297, 24, 31, 144},
{251, 238, 280, 303, 8, 5, 19, 1, 0, 1, 2, 12, 343, 57, 281, 8, 1, 19, 14, 286, 16, 253, 131, 13},
{11, 4, 13, 1, 1, 53, 2, 0, 2, 2, 10, 3, 0, 16, 22, 3, 334, 250, 4, 10, 17, 6, 20, 174},
{50, 80, 34, 27, 2, 6, 316, 1, 2, 1, 7, 4, 1, 265, 22, 323, 2, 8, 8, 33, 14, 61, 162, 13},
}
},
{
"MA2519.1_ZNF606",
14,
{
{31, 50, 133, 23, 22, 4, 2, 1, 7, 2, 4, 46, 8, 634},
{835, 885, 18, 1079, 12, 9, 15, 376, 2, 1110, 1097, 95, 993, 192},
{131, 32, 119, 8, 1076, 1104, 5, 10, 2, 4, 4, 45, 27, 174},
{123, 153, 850, 10, 10, 3, 1098, 733, 1109, 4, 15, 934, 92, 120},
}
},
{
"MA2520.1_ZNF678",
9,
{
{13, 8, 0, 0, 1, 74, 0, 0, 3},
{7, 1, 74, 75, 2, 0, 75, 75, 62},
{41, 17, 1, 0, 0, 1, 0, 0, 3},
{14, 49, 0, 0, 72, 0, 0, 0, 7},
}
},
{
"MA2521.1_FIZ1",
19,
{
{80, 102, 41, 43, 489, 92, 1, 2, 3, 1131, 1460, 1397, 5, 0, 32, 86, 161, 411, 85},
{883, 1089, 64, 27, 13, 6, 1, 4, 1460, 28, 0, 0, 5, 1241, 1389, 88, 28, 704, 1068},
{140, 100, 8, 1407, 944, 1392, 1, 70, 2, 282, 31, 94, 4, 14, 15, 14, 1298, 302, 63},
{389, 201, 1379, 15, 46, 2, 1489, 1416, 27, 51, 1, 1, 1478, 237, 56, 1304, 5, 75, 276},
}
},
{
"MA2522.1_ZNF683",
14,
{
{237, 293, 339, 158, 127, 2183, 9, 36, 12, 54, 32, 607, 233, 335},
{1707, 379, 459, 250, 2222, 170, 2508, 47, 128, 36, 2366, 309, 1921, 944},
{180, 122, 186, 123, 63, 25, 5, 8, 18, 35, 32, 56, 114, 85},
{424, 1754, 1564, 2017, 136, 170, 26, 2457, 2390, 2423, 118, 1576, 280, 1184},
}
},
{
"MA2523.1_ZNF689",
13,
{
{315, 140, 808, 837, 174, 18, 18, 1113, 1120, 4, 1120, 716, 238},
{691, 727, 106, 45, 90, 4, 1075, 12, 12, 13, 6, 101, 137},
{62, 41, 33, 190, 11, 1112, 6, 13, 25, 30, 8, 97, 632},
{96, 256, 217, 92, 889, 30, 65, 26, 7, 1117, 30, 250, 157},
}
},
{
"MA2524.1_ZNF696",
21,
{
{11, 13, 4, 0, 3, 0, 70, 82, 0, 77, 81, 40, 1, 72, 0, 2, 0, 10, 0, 77, 5},
{6, 5, 1, 0, 0, 1, 0, 0, 0, 3, 0, 0, 1, 2, 4, 4, 79, 5, 1, 3, 0},
{15, 59, 6, 82, 5, 0, 12, 0, 82, 0, 1, 39, 79, 8, 8, 15, 2, 1, 79, 1, 72},
{50, 5, 71, 0, 74, 81, 0, 0, 0, 2, 0, 3, 1, 0, 70, 61, 1, 66, 2, 1, 5},
}
},
{
"MA2525.1_ZNF699",
14,
{
{22, 8, 126, 121, 47, 15, 185, 194, 0, 0, 4, 0, 6, 162},
{31, 99, 23, 20, 9, 44, 12, 2, 1, 0, 2, 1, 1, 26},
{141, 14, 33, 36, 20, 129, 4, 4, 201, 201, 196, 2, 193, 8},
{9, 82, 21, 26, 127, 15, 2, 3, 1, 2, 1, 200, 3, 7},
}
},
{
"MA2526.1_ZNF721",
14,
{
{752, 1417, 1554, 1573, 1419, 94, 1590, 22, 219, 183, 82, 209, 223, 156},
{149, 24, 12, 7, 11, 1467, 2, 126, 121, 107, 80, 165, 182, 1168},
{568, 150, 37, 14, 175, 29, 6, 1453, 150, 1262, 95, 80, 160, 59},
{148, 26, 14, 23, 12, 27, 19, 16, 1127, 65, 1360, 1163, 1052, 234},
}
},
{
"MA2527.1_ZNF726",
11,
{
{15, 69, 73, 0, 20, 71, 73, 1, 22, 7, 12},
{13, 3, 0, 0, 50, 0, 0, 1, 39, 41, 49},
{1, 0, 0, 73, 0, 1, 0, 0, 10, 4, 2},
{44, 1, 0, 0, 3, 1, 0, 71, 2, 21, 10},
}
},
{
"MA2528.1_ZNF732",
16,
{
{7, 1036, 4, 7, 15, 14, 4, 786, 618, 116, 12, 323, 661, 743, 300, 245},
{1047, 5, 7, 2, 1, 877, 1043, 101, 37, 2, 20, 22, 47, 44, 74, 191},
{0, 7, 1034, 2, 1037, 11, 4, 66, 337, 925, 1006, 646, 325, 168, 577, 546},
{0, 6, 9, 1043, 1, 152, 3, 101, 62, 11, 16, 63, 21, 99, 103, 72},
}
},
{
"MA2529.1_ZNF772",
19,
{
{9, 7, 46, 7, 0, 113, 113, 0, 0, 112, 0, 3, 7, 0, 103, 5, 8, 5, 16},
{2, 46, 61, 101, 1, 0, 0, 0, 112, 0, 0, 7, 6, 0, 2, 76, 22, 12, 8},
{11, 7, 5, 1, 0, 0, 0, 0, 0, 1, 113, 0, 3, 112, 6, 8, 7, 9, 6},
{91, 53, 1, 4, 112, 0, 0, 113, 1, 0, 0, 103, 97, 1, 2, 24, 76, 87, 83},
}
},
{
"MA2530.1_ZNF773",
14,
{
{8, 4, 1, 74, 0, 0, 0, 72, 71, 33, 0, 5, 6, 61},
{32, 22, 4, 0, 0, 0, 0, 3, 1, 1, 62, 63, 49, 6},
{3, 4, 2, 1, 75, 75, 75, 0, 1, 38, 5, 2, 4, 6},
{32, 45, 68, 0, 0, 0, 0, 0, 2, 3, 8, 5, 16, 2},
}
},
{
"MA2531.1_ZNF775",
15,
{
{1031, 1074, 655, 794, 1379, 5006, 570, 213, 174, 261, 491, 291, 927, 859, 1353},
{1852, 1801, 7397, 1928, 6214, 1712, 8868, 371, 306, 9273, 291, 8913, 7574, 7588, 2223},
{930, 1017, 899, 302, 575, 1368, 341, 133, 220, 175, 147, 306, 346, 318, 576},
{6343, 6264, 1205, 7132, 1988, 2070, 377, 9439, 9456, 447, 9227, 646, 1309, 1391, 6004},
}
},
{
"MA2532.1_ZNF780B",
10,
{
{5, 10, 3, 0, 0, 0, 348, 351, 284, 22},
{312, 5, 0, 349, 1, 0, 0, 0, 11, 234},
{4, 5, 347, 2, 1, 351, 1, 0, 27, 22},
{30, 331, 1, 0, 349, 0, 2, 0, 29, 73},
}
},
{
"MA2533.1_ZNF814",
16,
{
{78, 297, 44, 387, 2, 3, 464, 0, 2, 0, 471, 6, 0, 15, 412, 200},
{103, 89, 98, 12, 239, 3, 27, 3, 1, 3, 0, 1, 2, 1, 46, 211},
{278, 68, 243, 46, 33, 36, 2, 497, 497, 495, 2, 490, 498, 456, 11, 67},
{41, 46, 115, 55, 226, 458, 7, 0, 0, 2, 27, 3, 0, 28, 31, 22},
}
},
{
"MA2534.1_ZNF831",
11,
{
{415, 613, 427, 7596, 7343, 137, 82, 173, 490, 640, 1286},
{413, 51, 33, 250, 184, 231, 6564, 7770, 7479, 6290, 992},
{6765, 7758, 7942, 559, 207, 127, 75, 145, 210, 604, 1316},
{887, 58, 78, 75, 746, 7985, 1759, 392, 301, 946, 4886},
}
},
{
"MA2535.1_MYPOP",
13,
{
{860, 3960, 2555, 465, 453, 129, 44, 21, 16, 5871, 6477, 3181, 583},
{3869, 995, 942, 496, 152, 34, 6513, 21, 6418, 50, 129, 167, 5200},
{1237, 1052, 2395, 504, 5851, 6577, 46, 6708, 40, 324, 147, 176, 636},
{813, 772, 887, 5314, 323, 39, 176, 29, 305, 534, 26, 3255, 360},
}
},
{
"MA2536.1_PRDM13",
10,
{
{2925, 1551, 626, 26458, 94, 237, 1766, 504, 205, 3967},
{4742, 21700, 25012, 273, 26666, 26848, 1055, 757, 25041, 6115},
{16944, 2432, 590, 466, 532, 304, 423, 25836, 557, 1524},
{2890, 1818, 1273, 304, 209, 112, 24257, 404, 1698, 15895},
}
},
{
"MA2537.1_SALL3",
9,
{
{134, 0, 202, 0, 200, 0, 202, 49, 48},
{4, 0, 0, 202, 0, 0, 0, 27, 22},
{13, 0, 0, 0, 2, 0, 0, 6, 23},
{51, 202, 0, 0, 0, 202, 0, 120, 109},
}
},
{
"MA2538.1_CGGBP1",
12,
{
{156, 378, 242, 0, 0, 0, 1, 0, 0, 5, 235, 459},
{6334, 5918, 149, 7300, 7306, 0, 7298, 7306, 0, 7277, 6013, 405},
{452, 319, 6897, 0, 0, 7306, 0, 0, 7306, 1, 530, 6043},
{364, 691, 18, 6, 0, 0, 7, 0, 0, 23, 528, 399},
}
},
{
"MA2540.1_SP140L",
6,
{
{9958, 0, 0, 578, 242, 8550},
{23, 10112, 92, 259, 9214, 151},
{95, 0, 10020, 7640, 265, 1299},
{36, 0, 0, 1635, 391, 112},
}
},
{
"MA2542.1_SCAND3",
8,
{
{4074, 402, 371, 271, 278, 174, 42006, 28141},
{27542, 1332, 125, 180, 42535, 42052, 278, 3833},
{3903, 205, 42704, 42685, 232, 486, 743, 8724},
{7818, 41398, 137, 201, 292, 625, 310, 2639},
}
},
{
"MA2544.1_ZKSCAN4",
24,
{
{198, 133, 15, 178, 12, 82, 1, 2, 12, 2, 255, 3, 267, 2, 263, 2, 3, 5, 250, 12, 184, 18, 27, 196},
{20, 28, 22, 7, 78, 11, 3, 1, 0, 0, 10, 77, 0, 3, 0, 269, 2, 16, 2, 47, 23, 217, 25, 20},
{35, 41, 14, 68, 10, 17, 3, 267, 259, 267, 3, 0, 3, 4, 5, 0, 5, 2, 16, 9, 63, 5, 5, 21},
{18, 69, 220, 18, 171, 161, 264, 1, 0, 2, 3, 191, 1, 262, 3, 0, 261, 248, 3, 203, 1, 31, 214, 34},
}
},
{
"MA2545.1_ZNF57",
24,
{
{8, 17, 11, 29, 2, 2, 4, 71, 3, 0, 3, 6, 0, 1, 76, 1, 22, 9, 8, 7, 44, 9, 48, 43},
{7, 7, 42, 4, 0, 2, 1, 5, 0, 2, 0, 1, 1, 1, 0, 33, 3, 14, 15, 55, 8, 47, 9, 12},
{59, 48, 16, 35, 75, 71, 71, 0, 74, 74, 73, 0, 76, 0, 1, 3, 2, 46, 7, 5, 6, 8, 8, 12},
{3, 5, 8, 9, 0, 2, 1, 1, 0, 1, 1, 70, 0, 75, 0, 40, 50, 8, 47, 10, 19, 13, 12, 10},
}
},
{
"MA2546.1_ZNF131",
13,
{
{272, 144, 77, 83, 83, 136, 366, 115, 138, 90, 112, 698, 615},
{4075, 4372, 392, 5516, 405, 5264, 3695, 4707, 495, 5493, 626, 3532, 3085},
{1282, 978, 5276, 209, 5277, 348, 1676, 543, 5071, 209, 4971, 1049, 1721},
{245, 380, 129, 66, 109, 126, 137, 509, 170, 82, 165, 595, 453},
}
},
{
"MA2548.1_ZNF226",
17,
{
{124, 42, 101, 162, 1, 227, 3, 217, 192, 222, 7, 114, 13, 4, 131, 192, 161},
{5, 19, 30, 2, 4, 3, 6, 2, 24, 1, 11, 1, 0, 4, 44, 7, 19},
{92, 12, 53, 19, 209, 0, 1, 3, 10, 4, 26, 97, 218, 215, 19, 26, 26},
{10, 158, 47, 48, 17, 1, 221, 9, 5, 4, 187, 19, 0, 8, 37, 6, 25},
}
},
{
"MA2549.1_ZNF234",
18,
{
{70, 42, 231, 2, 3, 50, 458, 10, 11, 5, 601, 3, 29, 134, 137, 435, 15, 164},
{119, 247, 88, 562, 591, 145, 69, 40, 87, 6, 5, 10, 558, 18, 312, 83, 410, 50},
{83, 65, 34, 4, 3, 8, 69, 2, 35, 3, 12, 4, 29, 11, 65, 4, 9, 56},
{352, 270, 271, 56, 27, 421, 28, 572, 491, 610, 6, 607, 8, 461, 110, 102, 190, 354},
}
},
{
"MA2550.1_ZNF275",
15,
{
{7, 101, 36, 92, 28, 12, 11, 214, 509, 14, 2, 523, 2, 1, 45},
{6, 59, 19, 177, 481, 517, 489, 66, 1, 3, 531, 3, 529, 493, 60},
{518, 273, 462, 43, 14, 4, 2, 23, 7, 517, 3, 3, 1, 9, 46},
{6, 104, 20, 225, 14, 4, 35, 234, 20, 3, 1, 8, 5, 34, 386},
}
},
{
"MA2551.1_ZNF286B",
21,
{
{14, 7, 10, 79, 2, 13, 2, 3, 48, 72, 7, 2, 0, 0, 90, 0, 0, 74, 2, 7, 12},
{13, 8, 4, 8, 44, 0, 0, 0, 4, 0, 5, 91, 0, 92, 1, 20, 0, 17, 89, 68, 11},
{56, 23, 74, 3, 0, 77, 89, 87, 35, 19, 78, 0, 0, 1, 2, 3, 0, 1, 1, 2, 1},
{10, 55, 5, 3, 47, 3, 2, 3, 6, 2, 3, 0, 93, 0, 0, 70, 93, 1, 1, 16, 69},
}
},
{
"MA2552.1_ZNF367",
9,
{
{8075, 755, 35941, 273, 328, 1087, 41496, 41302, 12897},
{24138, 39269, 3707, 349, 238, 247, 375, 534, 22251},
{4995, 799, 387, 203, 390, 236, 258, 379, 1734},
{5614, 1999, 2787, 41997, 41866, 41252, 693, 607, 5940},
}
},
{
"MA2553.1_ZNF407",
17,
{
{4, 12, 103, 0, 2, 0, 86, 78, 4, 0, 3, 2, 46, 53, 33, 35, 11},
{80, 19, 4, 114, 1, 0, 19, 14, 4, 113, 106, 15, 16, 17, 8, 20, 10},
{17, 13, 6, 1, 114, 117, 7, 18, 108, 3, 0, 95, 19, 39, 72, 42, 82},
{16, 73, 4, 2, 0, 0, 5, 7, 1, 1, 8, 5, 36, 8, 4, 20, 14},
}
},
{
"MA2554.1_ZNF471",
14,
{
{2063, 374, 210, 51, 927, 8548, 65, 143, 126, 55, 1344, 281, 301, 912},
{950, 4730, 224, 7940, 7333, 232, 572, 6625, 76, 9040, 348, 197, 564, 696},
{1241, 565, 44, 43, 322, 142, 53, 139, 20, 37, 173, 123, 254, 1830},
{5242, 3827, 9018, 1462, 914, 574, 8806, 2589, 9274, 364, 7631, 8895, 8377, 6058},
}
},
{
"MA2555.1_ZNF493",
14,
{
{9, 13, 1, 2, 0, 0, 11, 26, 0, 0, 0, 9, 0, 3},
{1, 10, 2, 0, 0, 0, 15, 0, 26, 0, 1, 0, 3, 22},
{5, 0, 2, 24, 26, 26, 0, 0, 0, 0, 25, 1, 4, 0},
{11, 3, 21, 0, 0, 0, 0, 0, 0, 26, 0, 16, 19, 1},
}
},
{
"MA2556.1_ZNF510",
15,
{
{16, 16, 62, 98, 12, 0, 101, 2, 1, 53, 103, 100, 2, 10, 73},
{23, 5, 7, 2, 7, 0, 4, 0, 0, 2, 1, 1, 103, 62, 7},
{9, 9, 32, 6, 2, 106, 1, 105, 105, 44, 2, 3, 0, 2, 11},
{59, 77, 6, 1, 86, 1, 1, 0, 1, 8, 1, 3, 2, 33, 16},
}
},
{
"MA2557.1_ZGLP1",
4,
{
{25, 983, 7, 18},
{24, 5, 5, 609},
{933, 5, 5, 202},
{18, 7, 983, 171},
}
},
{
"MA2558.1_MSANTD4",
9,
{
{788, 179, 4, 61, 1000, 0, 59, 757, 135},
{76, 123, 407, 0, 0, 1000, 0, 243, 675},
{41, 580, 0, 0, 0, 0, 0, 0, 76},
{95, 118, 589, 939, 0, 0, 941, 0, 114},
}
},
{
"MA2559.1_NACC2",
5,
{
{1000, 0, 1000, 0, 220},
{0, 1000, 0, 0, 0},
{0, 0, 0, 0, 780},
{0, 0, 0, 1000, 0},
}
},
{
"MA2560.1_POGK",
14,
{
{0, 10, 603, 728, 5, 997, 0, 1000, 736, 0, 0, 0, 0, 989},
{994, 0, 370, 5, 1, 0, 0, 0, 0, 0, 0, 1000, 0, 0},
{0, 990, 5, 163, 2, 3, 0, 0, 264, 1000, 0, 0, 999, 9},
{6, 0, 22, 104, 992, 0, 1000, 0, 0, 0, 1000, 0, 1, 2},
}
},
{
"MA2561.1_TIGD4",
15,
{
{906, 3, 3, 3, 2, 10, 263, 0, 994, 575, 13, 790, 130, 156, 712},
{47, 990, 945, 909, 856, 24, 8, 2, 0, 76, 97, 2, 505, 247, 173},
{43, 0, 1, 0, 127, 959, 15, 0, 1, 291, 51, 207, 179, 592, 76},
{4, 7, 51, 88, 15, 7, 714, 998, 5, 58, 839, 1, 186, 5, 39},
}
},
{
"MA2562.1_TIGD5",
13,
{
{0, 0, 0, 63, 144, 0, 1000, 0, 1000, 912, 0, 0, 2},
{926, 649, 629, 135, 181, 0, 0, 0, 0, 51, 999, 0, 998},
{0, 0, 277, 713, 91, 0, 0, 0, 0, 37, 1, 1000, 0},
{74, 351, 94, 89, 584, 1000, 0, 1000, 0, 0, 0, 0, 0},
}
},
{
"MA2563.1_TIGD7",
12,
{
{92, 0, 1000, 1000, 0, 0, 0, 0, 0, 989, 136, 170},
{725, 31, 0, 0, 0, 0, 997, 0, 31, 0, 864, 162},
{111, 0, 0, 0, 0, 0, 0, 1000, 924, 8, 0, 75},
{72, 969, 0, 0, 1000, 1000, 3, 0, 45, 3, 0, 593},
}
},
{
"MA2564.1_ZNF43",
12,
{
{50, 0, 584, 147, 554, 0, 19, 34, 26, 78, 280, 120},
{660, 401, 125, 6, 0, 0, 0, 2, 971, 73, 521, 653},
{262, 0, 197, 734, 446, 0, 0, 931, 0, 56, 82, 117},
{28, 599, 94, 113, 0, 1000, 981, 33, 3, 793, 117, 110},
}
},
{
"MA2565.1_ZNF70",
6,
{
{521, 0, 15, 934, 7, 0},
{8, 13, 0, 10, 26, 8},
{362, 984, 985, 0, 953, 980},
{109, 3, 0, 56, 14, 12},
}
},
{
"MA2566.1_ZNF395",
6,
{
{231, 7, 6, 6, 6, 11},
{58, 975, 981, 6, 8, 683},
{697, 11, 6, 981, 980, 33},
{14, 7, 7, 7, 6, 273},
}
},
{
"MA2569.1_ZNF676",
16,
{
{2, 12, 1000, 13, 31, 0, 40, 50, 322, 37, 147, 474, 1, 20, 894, 1},
{979, 24, 0, 91, 4, 0, 288, 385, 310, 386, 651, 473, 2, 959, 2, 998},
{0, 958, 0, 638, 810, 1000, 10, 136, 322, 28, 9, 31, 988, 2, 101, 0},
{19, 6, 0, 258, 155, 0, 662, 429, 46, 549, 193, 22, 9, 19, 3, 1},
}
},
{
"MA2570.1_ZNF746",
11,
{
{257, 0, 0, 0, 94, 0, 59, 10, 131, 197, 172},
{0, 953, 1000, 983, 14, 988, 937, 768, 346, 657, 505},
{646, 0, 0, 17, 51, 0, 4, 28, 25, 5, 49},
{97, 47, 0, 0, 841, 12, 0, 194, 498, 141, 274},
}
},
{
"MA2571.1_ZNF800",
6,
{
{133, 121, 1, 1, 1, 415},
{198, 2, 973, 27, 540, 355},
{45, 857, 25, 970, 1, 27},
{624, 20, 1, 2, 458, 203},
}
},
{
"MA2572.1_ZNF827",
5,
{
{15, 16, 15, 851, 593},
{958, 952, 17, 30, 113},
{14, 16, 14, 78, 205},
{13, 16, 954, 41, 89},
}
},
{
"MA2573.1_ZNF836",
15,
{
{81, 9, 31, 15, 1, 89, 1, 3, 401, 3, 0, 11, 939, 65, 18},
{11, 16, 5, 0, 985, 163, 0, 0, 0, 968, 416, 1, 16, 53, 153},
{897, 4, 964, 985, 0, 747, 3, 901, 599, 13, 11, 988, 26, 348, 213},
{11, 971, 0, 0, 14, 1, 996, 96, 0, 16, 573, 0, 19, 534, 616},
}
},
{
"MA2575.1_ZNF536",
5,
{
{27, 0, 1000, 1000, 169},
{0, 0, 0, 0, 21},
{0, 0, 0, 0, 729},
{973, 1000, 0, 0, 81},
}
},
{
"MA2576.1_ZXDB",
7,
{
{130, 880, 114, 0, 18, 61, 55},
{742, 30, 142, 3, 0, 19, 535},
{54, 71, 737, 984, 982, 880, 113},
{74, 19, 7, 13, 0, 40, 297},
}
},
{
"MA2577.1_ZXDC",
8,
{
{75, 34, 997, 27, 1, 1, 10, 9},
{99, 955, 1, 82, 1, 1, 1, 729},
{772, 10, 1, 882, 997, 997, 974, 1},
{54, 1, 1, 9, 1, 1, 15, 261},
}
},
{
"MA2578.1_ZBTB8A",
9,
{
{65, 107, 552, 1, 1, 1, 251, 146, 63},
{39, 1, 136, 1, 1, 1, 747, 1, 279},
{688, 891, 1, 997, 997, 997, 1, 852, 657},
{208, 1, 311, 1, 1, 1, 1, 1, 1},
}
},
{
"MA2579.1_ZBTB8B",
7,
{
{0, 0, 5, 0, 0, 215, 0},
{950, 0, 0, 0, 106, 156, 589},
{0, 1000, 968, 1000, 0, 5, 138},
{50, 0, 27, 0, 894, 624, 273},
}
},
{
"MA2580.1_ZNF20",
10,
{
{846, 16, 0, 920, 0, 593, 0, 79, 1, 0},
{12, 49, 0, 14, 947, 7, 913, 2, 970, 984},
{31, 935, 0, 66, 0, 41, 0, 66, 15, 0},
{111, 0, 1000, 0, 53, 359, 87, 853, 14, 16},
}
},
{
"MA2581.1_ZNF66",
8,
{
{0, 0, 746, 0, 0, 200, 16, 0},
{0, 308, 254, 0, 995, 0, 0, 870},
{1000, 692, 0, 1000, 5, 76, 984, 130},
{0, 0, 0, 0, 0, 724, 0, 0},
}
},
{
"MA2582.1_ZNF121",
10,
{
{56, 1, 1, 11, 1, 997, 997, 1, 965, 1},
{1, 1, 1, 33, 997, 1, 1, 898, 1, 169},
{67, 997, 997, 955, 1, 1, 1, 11, 33, 56},
{876, 1, 1, 1, 1, 1, 1, 90, 1, 774},
}
},
{
"MA2583.1_ZNF142",
12,
{
{92, 67, 10, 0, 0, 0, 0, 99, 18, 0, 30, 82},
{452, 744, 0, 1000, 1000, 1000, 0, 865, 825, 1000, 0, 749},
{414, 89, 973, 0, 0, 0, 924, 19, 157, 0, 962, 124},
{42, 100, 17, 0, 0, 0, 76, 17, 0, 0, 8, 45},
}
},
{
"MA2584.1_DNTTIP1",
11,
{
{62, 206, 41, 31, 0, 969, 0, 0, 0, 722, 0},
{82, 0, 0, 0, 938, 0, 10, 41, 639, 0, 62},
{10, 753, 0, 969, 0, 21, 0, 907, 21, 278, 0},
{846, 41, 959, 0, 62, 10, 990, 52, 340, 0, 938},
}
},
{
"MA2585.1_ZNF500",
10,
{
{57, 41, 15, 0, 7, 711, 41, 988, 11, 56},
{608, 0, 4, 974, 355, 159, 824, 4, 970, 564},
{131, 955, 19, 0, 0, 15, 94, 8, 19, 59},
{204, 4, 962, 26, 638, 115, 41, 0, 0, 321},
}
},
{
"MA2586.1_ZNF518B",
13,
{
{215, 109, 0, 964, 0, 551, 264, 237, 63, 0, 0, 942, 77},
{39, 0, 0, 0, 0, 15, 111, 211, 286, 1000, 177, 51, 448},
{242, 891, 0, 36, 1000, 245, 182, 245, 15, 0, 56, 7, 19},
{504, 0, 1000, 0, 0, 189, 443, 307, 636, 0, 767, 0, 456},
}
},
{
"MA2587.1_ZNF672",
15,
{
{109, 975, 92, 17, 17, 0, 0, 0, 126, 0, 0, 134, 17, 50, 227},
{782, 0, 151, 428, 983, 983, 958, 1000, 8, 0, 807, 698, 151, 774, 445},
{25, 8, 336, 160, 0, 0, 0, 0, 76, 1000, 0, 92, 336, 50, 34},
{84, 17, 421, 395, 0, 17, 42, 0, 790, 0, 193, 76, 496, 126, 294},
}
},
{
"MA2588.1_FAM200B",
8,
{
{90, 137, 14, 13, 794, 0, 7, 0},
{783, 60, 814, 14, 69, 1000, 993, 1000},
{52, 792, 120, 973, 107, 0, 0, 0},
{75, 11, 52, 0, 30, 0, 0, 0},
}
},
{
"MA2589.1_ZNF728",
12,
{
{671, 59, 0, 0, 18, 69, 23, 175, 347, 8, 784, 13},
{46, 15, 1000, 23, 0, 5, 23, 147, 638, 848, 5, 23},
{144, 905, 0, 0, 964, 916, 303, 49, 5, 8, 154, 956},
{139, 21, 0, 977, 18, 10, 651, 629, 10, 136, 57, 8},
}
},
{
"MA2590.1_ZNF841",
15,
{
{947, 20, 7, 993, 14, 0, 7, 1000, 456, 0, 33, 14, 953, 20, 219},
{0, 0, 973, 0, 627, 980, 986, 0, 33, 0, 120, 880, 0, 947, 655},
{33, 980, 0, 0, 246, 0, 0, 0, 438, 1000, 27, 0, 47, 0, 0},
{20, 0, 20, 7, 113, 20, 7, 0, 73, 0, 820, 106, 0, 33, 126},
}
},
{
"MA2591.1_ZNF850",
15,
{
{5, 797, 5, 954, 306, 941, 35, 54, 0, 16, 27, 0, 0, 5, 0},
{995, 3, 0, 0, 5, 0, 5, 0, 0, 3, 946, 13, 854, 990, 802},
{0, 13, 995, 46, 686, 32, 960, 946, 995, 973, 0, 5, 5, 0, 0},
{0, 187, 0, 0, 3, 27, 0, 0, 5, 8, 27, 982, 141, 5, 198},
}
},
{
"MA2592.1_MKX",
6,
{
{0, 988, 0, 0, 0, 0},
{1000, 0, 0, 0, 0, 0},
{0, 6, 0, 1000, 0, 0},
{0, 6, 1000, 0, 1000, 1000},
}
},
{
"MA2593.1_ZNF362",
10,
{
{17698, 14398, 25558, 25555, 25549, 25550, 25554, 25559, 14345, 15141},
{2124, 2773, 0, 0, 1, 3, 1, 1, 1858, 2036},
{2390, 2440, 1, 0, 0, 0, 0, 0, 5771, 5210},
{3348, 5949, 1, 5, 10, 7, 5, 0, 3586, 3173},
}
},
{
"MA2594.1_DMTF1",
11,
{
{373, 4089, 242, 5371, 42, 242, 72, 295, 39, 58, 484},
{1781, 523, 5137, 139, 130, 5455, 5591, 116, 94, 112, 716},
{3324, 816, 249, 125, 384, 44, 29, 3779, 5550, 5567, 703},
{304, 354, 154, 147, 5226, 41, 90, 1592, 99, 45, 3879},
}
},
{
"MA2595.1_ZNF700",
10,
{
{1532, 1871, 263, 85, 168, 2349, 2301, 45, 2323, 1372},
{304, 116, 50, 21, 2077, 56, 38, 50, 45, 265},
{182, 337, 72, 2294, 97, 17, 89, 55, 40, 312},
{458, 152, 2091, 76, 134, 54, 48, 2326, 68, 527},
}
},
{
"MA2596.1_ZXDA",
8,
{
{164, 26, 3274, 17, 39, 48, 93, 45},
{402, 3289, 47, 115, 136, 129, 70, 3247},
{2712, 74, 50, 3276, 3146, 3175, 3201, 58},
{135, 24, 42, 5, 92, 61, 49, 63},
}
},
{
"MA2597.1_LEUTX",
8,
{
{672, 775, 225, 120, 5350, 33, 38, 5313},
{710, 337, 78, 41, 40, 66, 96, 39},
{767, 3729, 5054, 5224, 38, 45, 45, 34},
{3329, 637, 121, 93, 50, 5334, 5299, 92},
}
},
{
"MA2598.1_MSANTD1",
10,
{
{11068, 50336, 3256, 974, 953, 59686, 59794, 3803, 6896, 9382},
{34190, 1832, 53001, 920, 682, 786, 418, 2046, 3035, 7462},
{7464, 3035, 2047, 419, 786, 683, 921, 53002, 1834, 34199},
{9384, 6903, 3802, 59793, 59685, 951, 973, 3255, 50341, 11063},
}
},
{
"MA2599.1_TIGD3",
8,
{
{3668, 1608, 42943, 1130, 1829, 943, 43262, 2744},
{2524, 1529, 995, 139, 1748, 43290, 273, 2770},
{1746, 1001, 605, 497, 35969, 704, 243, 37141},
{37806, 41606, 1201, 43978, 6198, 807, 1966, 3089},
}
},
{
"MA2600.1_TPRX1",
10,
{
{45050, 55083, 53776, 50917, 4755, 3296, 55155, 1166, 4639, 37712},
{2538, 476, 1040, 616, 513, 1586, 1557, 449, 2673, 2709},
{2770, 778, 1079, 2556, 50463, 51084, 461, 256, 1340, 2727},
{8187, 2208, 2650, 4456, 2814, 2579, 1372, 56674, 49893, 15397},
}
},
{
"MA2601.1_USF3",
8,
{
{517, 143, 8807, 61, 95, 217, 14, 710},
{7506, 9153, 96, 9037, 155, 228, 38, 615},
{615, 38, 228, 155, 9037, 96, 9153, 7506},
{710, 14, 217, 95, 61, 8807, 143, 517},
}
},
{
"MA2603.1_ZFTA",
9,
{
{7390, 423, 563, 367, 412, 95, 34103, 793, 23267},
{806, 529, 314, 397, 36306, 36611, 2103, 35616, 4347},
{28305, 35922, 36084, 36175, 227, 295, 701, 596, 4690},
{667, 294, 207, 229, 223, 167, 261, 163, 4864},
}
},
{
"MA2674.1_HIF3A",
6,
{
{761, 1, 16, 0, 2, 272},
{26, 964, 15, 1, 0, 566},
{199, 2, 966, 1, 997, 52},
{14, 33, 3, 998, 1, 110},
}
},
{
"MA2676.1_HSF5",
8,
{
{6658, 54, 1759, 0, 0, 5, 17, 7035},
{269, 8657, 9, 1, 0, 8962, 3220, 446},
{1810, 69, 7200, 0, 0, 1, 2590, 1098},
{231, 188, 0, 8967, 8968, 0, 3141, 389},
}
},
{
"MA2677.1_HOXD1",
9,
{
{931, 3, 1, 2442, 2447, 0, 0, 2232, 92},
{614, 1080, 45, 0, 0, 0, 16, 0, 1408},
{892, 385, 0, 5, 0, 0, 25, 213, 815},
{10, 979, 2401, 0, 0, 2447, 2406, 2, 132},
}
},
{
"MA2678.1_IRX1",
6,
{
{116, 5725, 0, 0, 0, 4319},
{6169, 0, 0, 0, 0, 494},
{1104, 81, 0, 7594, 0, 1},
{205, 1788, 7594, 0, 7594, 2780},
}
},
{
"MA2679.1_IRX2",
6,
{
{3737, 6682, 0, 6682, 63, 0},
{0, 0, 6682, 0, 0, 0},
{108, 0, 0, 0, 0, 6682},
{2837, 0, 0, 0, 6619, 0},
}
},
{
"MA2680.1_IRX5",
6,
{
{421, 5295, 1, 0, 1, 3613},
{7196, 20, 6, 0, 59, 1272},
{1279, 1004, 0, 9539, 0, 130},
{643, 3220, 9532, 0, 9479, 4524},
}
},
{
"MA2681.1_KLF8",
11,
{
{409, 190, 79, 10, 16, 197, 24, 12, 186, 24, 179},
{70, 9, 5, 5, 5, 695, 2, 1, 4, 1, 636},
{470, 663, 911, 958, 975, 2, 959, 825, 785, 954, 57},
{48, 135, 2, 24, 1, 103, 12, 159, 22, 18, 125},
}
},
{
"MA2682.1_MYT1L",
6,
{
{560, 965, 973, 4, 6, 39},
{119, 7, 1, 0, 7, 21},
{274, 21, 7, 989, 2, 110},
{41, 1, 13, 1, 979, 824},
}
},
{
"MA2683.1_NPAS3",
6,
{
{755, 46, 37, 3, 1, 339},
{39, 843, 6, 2, 0, 533},
{182, 12, 941, 0, 994, 55},
{20, 95, 12, 991, 1, 69},
}
},
{
"MA2684.1_SOX30",
8,
{
{399, 718, 8758, 1, 1, 50, 9, 503},
{4462, 5365, 14, 7, 6, 31, 55, 2991},
{2370, 1687, 26, 1, 0, 8910, 7, 936},
{1760, 1221, 193, 8982, 8984, 0, 8920, 4561},
}
},
{
"MA2685.1_TLX3",
8,
{
{421, 22, 0, 2243, 2244, 195, 144, 1025},
{450, 176, 12, 0, 0, 391, 195, 36},
{1278, 41, 0, 1, 0, 195, 743, 1146},
{95, 2005, 2232, 0, 0, 1463, 1162, 37},
}
},
{
"MA2686.1_ZEB2",
6,
{
{79, 994, 5, 13, 68, 171},
{840, 3, 5, 6, 5, 8},
{73, 4, 989, 982, 9, 810},
{11, 2, 4, 2, 921, 14},
}
},
{
"MA2687.1_ZNF251",
20,
{
{269, 279, 332, 125, 113, 166, 545, 50, 65, 18, 5, 1814, 5, 15, 29, 1909, 356, 7, 1712, 123},
{184, 155, 390, 895, 287, 510, 403, 33, 81, 30, 1923, 56, 1877, 6, 61, 5, 19, 1932, 45, 1317},
{186, 1079, 1066, 177, 68, 61, 94, 14, 25, 97, 3, 35, 30, 7, 18, 30, 1564, 2, 162, 39},
{1332, 458, 183, 774, 1503, 1234, 929, 1874, 1800, 1826, 40, 66, 59, 1943, 1863, 27, 32, 30, 52, 492},
}
},
{
"MA2688.1_ZNF347",
16,
{
{345, 216, 949, 81, 46, 46, 19, 31, 42, 15, 18, 23, 75, 1480, 222, 93},
{1543, 1381, 313, 100, 1915, 2155, 2202, 2163, 138, 208, 240, 2065, 1942, 452, 474, 1216},
{124, 262, 250, 77, 13, 5, 19, 15, 23, 52, 11, 19, 29, 118, 1010, 86},
{276, 429, 776, 2030, 314, 82, 48, 79, 2085, 2013, 2019, 181, 242, 238, 582, 893},
}
},
{
"MA2689.1_ZNF470",
16,
{
{1, 12, 5, 0, 1, 4, 1, 2, 2, 6, 2, 1, 10, 19, 11, 8},
{10, 23, 30, 0, 66, 0, 1, 68, 2, 1, 4, 5, 8, 28, 49, 10},
{9, 8, 9, 0, 3, 2, 0, 2, 0, 57, 10, 7, 12, 14, 3, 5},
{52, 29, 28, 72, 2, 66, 70, 0, 68, 8, 56, 59, 42, 11, 9, 49},
}
},
{
"MA2690.1_ZNF724",
24,
{
{52, 146, 3, 160, 7, 30, 5, 1, 13, 3, 7, 195, 0, 1, 0, 38, 4, 46, 14, 130, 4, 43, 8, 9},
{23, 7, 190, 5, 1, 8, 157, 5, 1, 2, 0, 0, 196, 1, 4, 7, 188, 6, 47, 9, 80, 4, 37, 41},
{110, 14, 0, 2, 2, 147, 4, 0, 22, 151, 187, 0, 0, 1, 1, 3, 3, 1, 132, 44, 48, 4, 5, 128},
{12, 30, 4, 30, 187, 12, 31, 191, 161, 41, 3, 2, 1, 194, 192, 149, 2, 144, 4, 14, 65, 146, 147, 19},
}
},
{
"MA2691.1_ZNF841",
13,
{
{46, 11, 74, 82, 0, 0, 84, 2, 1, 28, 78, 35, 3},
{31, 3, 3, 0, 0, 84, 0, 5, 79, 55, 2, 2, 2},
{2, 43, 6, 2, 84, 0, 0, 73, 0, 0, 1, 42, 75},
{5, 27, 1, 0, 0, 0, 0, 4, 4, 1, 3, 5, 4},
}
},
{
"MA2692.1_ZNF43",
12,
{
{225, 29, 254, 651, 657, 662, 5, 3, 2, 14, 16, 352},
{67, 612, 399, 2, 0, 2, 2, 11, 16, 5, 13, 27},
{26, 14, 5, 16, 11, 2, 2, 0, 2, 397, 614, 68},
{353, 16, 13, 2, 3, 5, 662, 657, 651, 255, 28, 224},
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
"MA0090.4_TEAD1",
9,
{
{58030, 6096, 68106, 535, 4976, 1348, 702, 57190, 9124},
{1248, 61276, 646, 700, 622, 66953, 67635, 1729, 6215},
{9179, 1923, 946, 646, 1210, 765, 374, 2051, 47856},
{1941, 1103, 700, 68517, 63590, 1332, 1687, 9428, 7203},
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
"SpliceDonor_consensus_MAGGTRAGT",
9,
{
{50, 100, 0, 0, 0, 50, 100, 0, 0},
{50, 0, 0, 0, 0, 0, 0, 0, 0},
{0, 0, 100, 100, 0, 50, 0, 100, 0},
{0, 0, 0, 0, 100, 0, 0, 0, 100},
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
"TSS_tatabox",
8,
{
{10938, 15022, 24027, 3531, 24027, 24027, 24027, 22350},
{20214, 19709, 5788, 4749, 1455, 4570, 12590, 8270},
{23645, 14789, 4583, 5546, 6852, 5535, 18568, 24006},
{10956, 24027, 8974, 24027, 6432, 21324, 14359, 9609},
}
}
};

const int INLINED_MOTIFS_COUNT = 1987;

#define INLINED_MOTIFS_COUNT \
(sizeof(INLINED_MOTIFS)/sizeof(INLINED_MOTIFS[0]))



