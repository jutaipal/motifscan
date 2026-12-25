//
// orient.c — ADDED: one pass over a sequence file for many wildcard patterns at once (included by tss_lib.c).
//
// A pattern is a run of up to 32 bases, each one base or "any" (2 bits per base, first base in the highest bits;
// value/mask over the last len bases). The file is read once (plain or gzipped, FASTA or one sequence per line,
// optional regions as in tss_count_kmers), forward strand only: a caller that wants both strands passes the
// reverse complement of a pattern as a second pattern (a self-reverse-complement pattern is passed once, and
// then counts each locus once, on whichever strand the site lies).
// Used by tss_motif.orient (arrangement counts of half-sites; the windows around palindromic seeds).
//
#include <stdint.h>

/* counts[p]  = number of matches of pattern p (all of them, also beyond max_hits)
   hits       = npat x max_hits array (row p holds the codes of the last len[p] bases of the first max_hits matches
                of pattern p); max_hits 0 = count only, hits may then be NULL
   cnt_out[3] = records, ACGT bases scanned (inside regions), records not in the regions mask
   Returns 0, -1 memory, -2 bad arguments, -10 cannot open file. */
int tss_pattern_scan(const char *path, int npat, const uint64_t *val, const uint64_t *mask, const int *len,
                     long max_hits, uint64_t *hits, long *counts, long *cnt_out,
                     const char *reg_names, int reg_n, const int64_t *reg_off, const int64_t *reg_st,
                     const int64_t *reg_en, int *reg_found, int reg_invert)
{
    if (npat < 1 || max_hits < 0 || (max_hits > 0 && !hits)) return -2;
    int maxlen = 0;
    for (int p = 0; p < npat; p++) {
        if (len[p] < 1 || len[p] > 32) return -2;
        if (len[p] > maxlen) maxlen = len[p];
        counts[p] = 0;
    }
    int rc = 0;
    SeqIn fa = {0}; char *hdr = NULL, *seq = NULL; size_t hcap = 0, scap = 0, slen = 0;
    long nrec = 0, nacgt = 0, nnoreg = 0;
    Regions R;
    if (regions_init(&R, reg_names, reg_n, reg_off, reg_st, reg_en, reg_found, reg_invert)) return -1;
    if (seqin_open(&fa, path)) { free(R.names); return -10; }
    while (seqin_next(&fa, &hdr, &hcap, &seq, &scap, &slen)) {
        nrec++;
        int ci = regions_lookup(&R, hdr);
        if (ci == -1) nnoreg++;
        for (int64_t rj = 0; rj < regions_count(&R, ci); rj++) {
            size_t lo, hi;
            regions_range(&R, ci, rj, slen, &lo, &hi);
            size_t i = lo;
            while (i < hi) {
                while (i < hi && encode_base(seq[i]) == UINT64_MAX) i++;
                size_t a = i;
                uint64_t code = 0;
                while (i < hi) {
                    uint64_t b = encode_base(seq[i]);
                    if (b == UINT64_MAX) break;
                    code = (code << 2) | b;
                    i++;
                    size_t have = i - a;                                   /* bases of this ACGT run seen so far */
                    for (int p = 0; p < npat; p++) {
                        if (have < (size_t)len[p]) continue;
                        if ((code & mask[p]) != val[p]) continue;
                        if (max_hits > 0 && counts[p] < max_hits)
                            hits[(size_t)p * (size_t)max_hits + (size_t)counts[p]] =
                                len[p] == 32 ? code : (code & (((uint64_t)1 << (2 * len[p])) - 1));
                        counts[p]++;
                    }
                }
                nacgt += (long)(i - a);
            }
        }
    }
    cnt_out[0] = nrec; cnt_out[1] = nacgt; cnt_out[2] = nnoreg;
    free(R.names); seqin_close(&fa); free(hdr); free(seq);
    return rc;
}
