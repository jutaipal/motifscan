"""Motif building (localmax-motif motif mode) and the autoseed pipeline, in memory.

build_motifs()  PWM counts from IUPAC seeds (multinomial: all sites within `mismatches` of the seed, with
                5 flanking bases), background corrected by subtraction: signal x size factor - lambda x background.
autoseed()      find_seeds -> extend_seeds -> iterative seed refinement -> similarity filter, as autoseed_v2.2.py,
                returning motifs (counts, TF guess, SVG logos) instead of writing files.

legacy=True reproduces the programs (localmax-motif v0.21, seedextender v1.1, autoseed_v2.2.py) exactly,
including their remaining bugs; it exists for the tests. (localmax-motif < v0.21 used an uninitialised lambda,
~0, and seedextender < v1.1 read the seed counts from the wrong columns; both are fixed in the programs.) Differences of the default (legacy=False):
  - localmax-motif counted the first-scanned strand twice and the other strand not at all for reads with a
    match on the first-scanned strand: now both strands are scanned once;
  - autoseed's convergence history was shared by all seeds (a seed stopped when it reached any earlier seed's
    consensus): now per seed, so seeds are independent and run in parallel;
  - extension uses the conditional (incremental excess) rule;
  - motif similarity: all-zero columns are set to 0.25 per base (the program returned nan).
"""
import ctypes
import os
import re
import numpy as np

from . import _lib, _prepare_regions, _threads, _region_summary, _ERR, find_seeds, extend_seeds
from .similarity import motif_similarity, similarity_as_autoseed

_IUPAC_OK = set("ACGTRYMKWSBDHVNn")
MAX_SEED = 20          # localmax-motif copies at most 20 characters of the seed (strncpy(seed, argv[3], 20))


# ---------------------------------------------------------------- motif building (localmax-motif motif mode)
class MotifSource:
    """Background and signal sequences loaded and 2-bit encoded once; build() runs many seeds in parallel.

    Use as a context manager or call close(). kmer_length: k-mers used for lambda (localmax-motif -kl, 8)."""

    def __init__(self, signal, background, kmer_length=8, non_acgt="split", signal_regions=None,
                 background_regions=None, exclude=None, background_exclude=None, pad=0, summit=None, _legacy=False):
        if non_acgt not in ("split", "skip"):
            raise ValueError('non_acgt must be "split" or "skip"')
        if not 1 <= int(kmer_length) <= 13:
            raise ValueError("kmer_length must be within 1..13")
        bex = [x for x in (exclude, background_exclude) if x is not None]
        bex = [y for x in bex for y in ([x] if isinstance(x, (str, os.PathLike, dict)) else list(x))] or None
        sr = _prepare_regions(signal_regions, exclude, pad, summit)
        br = _prepare_regions(background_regions, bex, 0, None)
        cnt = np.zeros(4, np.dtype("l"))
        err = ctypes.c_int()
        self._h = _lib.tss_motif_data_new(os.fsencode(background), os.fsencode(signal), int(kmer_length),
                                          int(non_acgt == "skip"), int(bool(_legacy)), cnt, ctypes.byref(err),
                                          *br[0], *sr[0])
        if not self._h:
            raise RuntimeError("loading sequences failed: %s" % _ERR.get(err.value, err.value))
        self.legacy = bool(_legacy)
        self.reads = {"background": int(cnt[0]), "signal": int(cnt[1])}
        self.summary = {"background": _region_summary(br[1], br[2], br[3], cnt[2]),
                        "signal": _region_summary(sr[1], sr[2], sr[3], cnt[3])}

    def close(self):
        if self._h:
            _lib.tss_motif_data_free(self._h)
            self._h = None

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass

    def dinucleotide_table(self):
        """dinucleotide correction factors P(x) P(y) / P(xy) of the background (rows: first base A C G T)"""
        out = np.zeros(16)
        _lib.tss_motif_dinuc_table(self._h, out)
        return out.reshape(4, 4)

    def build(self, seeds, mismatches=1, background_correction=True, lambda_=None, threads=None,
              dinucleotide_correction=False, dinucleotide_table=None, local_prior=200.0):
        """-> list of dicts (one per seed): seed, counts (corrected, 4 x (len(seed) + 10), rows A C G T,
        as localmax-motif prints them), signal_counts, background_counts (raw), matched_signal,
        matched_background (sites), lambda, sizefactor.
        dinucleotide_correction: "site" (or True = "flanks", the site with 5 flanking bases each side): each site
        counts with weight prod P(x) P(y) / P(xy) over its adjacent bases (background dinucleotide model, both
        strands), so genomic dinucleotide bias (CpG depletion) does not shape the matrix; "local": as "site", with
        P from the region (or read) the site is in, blended with the model as P = (n + local_prior x P_model) /
        (N + local_prior) dinucleotides (CpG islands are then not over-corrected); False = off (not with _legacy).
        dinucleotide_table: 4 x 4 dinucleotide counts or frequencies (rows first base A C G T) for the model
        instead of the background sequences."""
        if not self._h:
            raise ValueError("MotifSource is closed")
        seeds = [seeds] if isinstance(seeds, str) else list(seeds)
        if not seeds:
            return []
        for s in seeds:
            if not s or len(s) > MAX_SEED or any(c not in _IUPAC_OK for c in s):
                raise ValueError("seed must be 1..%d IUPAC characters: %r" % (MAX_SEED, s))
        if not 0 <= int(mismatches) < 20:
            raise ValueError("mismatches must be within 0..19")
        n = len(seeds)
        out = np.zeros((n, 2, 4, 40)); width = np.zeros(n, np.int32)
        matched = np.zeros(2 * n, np.dtype("l")); ls = np.zeros(2)
        blob = b"".join(s.encode() + b"\0" for s in seeds)
        lam_in = 0.0 if lambda_ is None else float(lambda_)
        if dinucleotide_table is not None:
            tb = np.ascontiguousarray(np.asarray(dinucleotide_table, float).reshape(16))
            if tb.min() < 0 or tb.sum() <= 0:
                raise ValueError("dinucleotide_table: 4 x 4 non-negative counts or frequencies")
            _lib.tss_motif_set_dinuc(self._h, tb.ctypes.data, float(local_prior))
        else:
            _lib.tss_motif_set_dinuc(self._h, None, float(local_prior))
        rc = _lib.tss_motif_counts(self._h, blob, n, int(mismatches), lam_in, _threads(threads), out, width,
                                   matched, ls, {False: 0, None: 0, True: 1, "flanks": 1, "site": 2,
                                                 "local": 3}[dinucleotide_correction])
        if rc != 0:
            raise RuntimeError("motif building failed: %s" % _ERR.get(rc, rc))
        lam, sf = float(ls[0]), float(ls[1])
        res = []
        for i, s in enumerate(seeds):
            W = int(width[i])
            sig, bg = out[i, 1, :, 1:W], out[i, 0, :, 1:W]
            if background_correction or self.legacy:
                cor = np.maximum(sig * sf - lam * bg, 0.0)
            else:
                cor = sig.copy()
            res.append({"seed": s, "counts": cor, "signal_counts": sig.copy(), "background_counts": bg.copy(),
                        "matched_signal": int(matched[2 * i + 1]), "matched_background": int(matched[2 * i]),
                        "lambda": lam if (background_correction or self.legacy) else 0.0, "sizefactor": sf})
        return res


def _genomic(**reg):
    """regions on a genome are used (default for dinucleotide_correction)"""
    return any(reg.get(k) is not None for k in ("signal_regions", "background_regions", "exclude",
                                                "background_exclude", "summit"))


def build_motifs(signal, background, seeds, mismatches=1, background_correction=True, lambda_=None, kmer_length=8,
                 non_acgt="split", signal_regions=None, background_regions=None, exclude=None,
                 background_exclude=None, pad=0, summit=None, threads=None, dinucleotide_correction=None,
                 dinucleotide_table=None, local_prior=200.0):
    """PWM count matrices for IUPAC seeds, as localmax-motif motif mode (`bg signal SEED mismatches`).

    Every site within `mismatches` substitutions of the seed (either strand, each strand once) adds its bases
    and 5 flanking bases on each side. counts = signal x size factor - lambda x background (negative -> 0),
    size factor = background / signal k-mer totals, lambda = ratio of the middle-quartile k-mer fractions
    (or lambda_). dinucleotide_correction (default: on when regions on a genome are used, off for sequence
    files such as SELEX or STARR-seq reads): see MotifSource.build.
    Returns dict: motifs (list, see MotifSource.build), reads, summary."""
    if dinucleotide_correction is None:
        dinucleotide_correction = "local" if _genomic(signal_regions=signal_regions, background_regions=background_regions,
                                                     exclude=exclude, background_exclude=background_exclude,
                                                     summit=summit) else False
    with MotifSource(signal, background, kmer_length, non_acgt, signal_regions, background_regions, exclude,
                     background_exclude, pad, summit) as src:
        m = src.build(seeds, mismatches, background_correction, lambda_, threads, dinucleotide_correction,
                      dinucleotide_table, local_prior)
        return {"motifs": m, "reads": src.reads, "summary": src.summary}


# ---------------------------------------------------------------- copied from autoseed_v2.2.py
# (unchanged logic; file reads/writes replaced by arrays and strings)
tf_data = [
    ("AAAAAA", "NONE"), ("AATCAA", "PBX"), ("ACATGT", "P53"), ("ACCGCA", "RUNX"),
    ("ACCGGA", "ETSI"), ("AGATAA", "GATA"), ("AGGTCA", "NucRes1"), ("ATCGAT", "CUT"),
    ("CAACAG", "SCRT"), ("CACCTG", "TCF4"), ("CACGCA", "EGR"), ("CACGTC", "CREB3"),
    ("CACGTG", "EboxHLH"), ("CACTTA", "NKX"), ("CAGCTG", "NHLH"), ("CATAAA", "HOX9to12"),
    ("CATATG", "bHLHcat"), ("CATTCC", "TEAD"), ("CATATA", "SRF"), ("CCATTA", "PITX"),
    ("CCCGCC", "HighE2F"), ("CCCGGA", "ETSII"), ("CCGGAT", "SPDEF"), ("CCGTTA", "MYB"),
    ("CGAAAC", "IRF"), ("CGTAAA", "HOX13"), ("CTAGTG", "CTCF"), ("CTGTCA", "MEIS"),
    ("GAAACC", "IRF2"), ("GAACAA", "SOX"), ("GACCAC", "GLI"), ("GACGTC", "cre_bZIP"),
    ("GAGGAA", "ETSIII"), ("GCCACG", "SP_KLF"), ("GGCAAC", "RFX"), ("GGCGCC", "LowE2F"),
    ("GGGGAA", "NFKB1"), ("GGTACA", "AR"), ("GGTGTG", "Tbox"), ("GTCACG", "PAX"),
    ("TAAACA", "FOX"), ("TAATTA", "Homeo"), ("TACGTA", "TEF_GMEB"), ("TATGCA", "POU"),
    ("TGACAG", "MEIS"), ("TGCATA", "CUT2"), ("TGCCAA", "NFI"), ("TGCGCA", "CEBP"),
    ("TGCGGG", "GCM"), ("TGCTGA", "MAF"), ("TGGAAA", "NFAT"), ("TTCTAG", "HSF"),
    ("ATGCCC", "HIC"), ("GTCCGC", "HINFP"), ("GTGAAA", "PRD_IRF"), ("CGCCAT", "YY"),
    ("TATCGC", "ZBED"), ("CGACCA", "ZBTB7"), ("CGCTGT", "ZIC"), ("ACCCAC", "ZNF143"),
    ("ACCGGT", "GRHL"), ("CCATGG", "EBF"), ("ATCAAA", "TCF7_LEF"), ("AACGAT", "HOMEZ"),
    ("TTCGAA", "HSFY"), ("AAATAG", "MEF"), ("TCTAGA", "SMAD3"), ("TGCCCT", "TFAP"),
    ("CACGCC", "SREBF"), ("GATGCA", "CRE_CEBP"), ("TGACTC", "prebZIP1"), ("TGAGTC", "prebZIP2"),
    ("TGACAC", "oddFox_a"), ("TCCCCA", "FOXO"), ("TAAACG", "BARHLa"), ("TAATTG", "BARHLb"),
    ("CAATAA", "HOX9to12b"), ("ACATGA", "IRX"), ("CAAGGT", "ESRR"), ("GTCCAA", "HNF4"),
    ("AAGTCA", "NRE"), ("AGTTCA", "VDR"), ("GCATGC", "NRF1"), ("TCTCGC", "BANP")
]
tf_kmers = [kmer for kmer, name in tf_data]
tf_names = [name for kmer, name in tf_data]
dnaforward = "ACGTN"


class _OrientedMatch:
    def __init__(self):
        self.position = 0
        self.strand = 0
        self.score = 0.0
        self.id = 0


def _normalize_pfm_to_pwm(counts):
    column_sums = np.sum(counts, axis=0)
    column_sums = np.where(column_sums == 0, 1, column_sums)
    return counts / column_sums


def _generate_sequence_value(searchstring):
    query_sequence_length = len(searchstring)
    query_sequence_value = 0
    position_value = 4 ** (query_sequence_length - 1)
    for position in range(query_sequence_length):
        nucleotide_value = 0
        for nuc_idx in range(4):
            if searchstring[position] == dnaforward[nuc_idx]:
                nucleotide_value = nuc_idx
                break
        else:
            raise ValueError(f"Invalid nucleotide in sequence: {searchstring[position]}")
        query_sequence_value += position_value * nucleotide_value
        position_value //= 4
    return query_sequence_value


def _kmer_pos_and_score(pwm, pwm_width, kmer_sequence_value, kmer_length, o, o2):
    best_score = -100.0
    second_best_score = -100.0
    reverse_complement_kmer_sequence_value = 0
    current_kmer_sequence_value = kmer_sequence_value
    for counter in range(kmer_length):
        reverse_complement_kmer_sequence_value <<= 2
        reverse_complement_kmer_sequence_value |= (3 ^ (current_kmer_sequence_value & 3))
        current_kmer_sequence_value >>= 2
    for pwm_position in range(pwm_width - kmer_length + 1):
        current_position = pwm_position + kmer_length - 1
        score = 0.0
        revscore = 0.0
        current_kmer_sequence_value = kmer_sequence_value
        current_reverse_complement_kmer_sequence_value = reverse_complement_kmer_sequence_value
        for kmer_position in range(kmer_length):
            nucleotide = current_kmer_sequence_value & 3
            rev_nucleotide = current_reverse_complement_kmer_sequence_value & 3
            score += pwm[nucleotide][current_position - kmer_position]
            revscore += pwm[rev_nucleotide][current_position - kmer_position]
            current_kmer_sequence_value >>= 2
            current_reverse_complement_kmer_sequence_value >>= 2
        current_strand = 1
        if revscore == score:
            current_strand = 0
        if revscore > score:
            score = revscore
            current_strand = -1
        if score >= best_score:
            second_best_score = best_score
            best_score = score
            o2.position = o.position
            o2.strand = o.strand
            o.position = pwm_position
            o.strand = current_strand
        elif score >= second_best_score:
            second_best_score = score
            o2.position = pwm_position
            o2.strand = current_strand
    o.score = best_score
    o2.score = second_best_score
    return 0


def predict_tf(counts):
    """Best match of the characteristic 6-mers of TF classes (autoseed's tf_data) to a count matrix:
    dict tf_name, kmer, strand (top/bottom/both), position (1-based), score."""
    pwm = _normalize_pfm_to_pwm(np.asarray(counts, dtype=float))
    pwm_width = len(pwm[0])
    kmer_length = len(tf_kmers[0])
    tf_kmer_values = [_generate_sequence_value(k) for k in tf_kmers]
    matches = []
    for current_kmer_number in range(len(tf_kmers)):
        match1 = _OrientedMatch()
        match2 = _OrientedMatch()
        match1.id = current_kmer_number
        match2.id = current_kmer_number
        _kmer_pos_and_score(pwm, pwm_width, tf_kmer_values[current_kmer_number], kmer_length, match1, match2)
        matches.append(match1)
        matches.append(match2)
    matches.sort(key=lambda x: x.score, reverse=True)
    best_match = matches[0]
    return {
        'tf_name': tf_names[best_match.id],
        'kmer': tf_kmers[best_match.id],
        'strand': 'top' if best_match.strand == 1 else ('bottom' if best_match.strand == -1 else 'both'),
        'position': best_match.position + 1,
        'score': best_match.score
    }


def svg_logo(counts, title="Sequence Logo"):
    """SVG sequence logo of a count matrix (autoseed's svg_logo; returns the SVG text)."""
    import math
    n_fraction = _normalize_pfm_to_pwm(np.asarray(counts, dtype=float))
    nucleotide_char = ['A', 'C', 'G', 'T']
    colors = ['green', 'blue', 'orange', 'red', 'black', 'lightgray', 'white',
              'cornflowerblue', 'none', 'orchid', 'midnightblue', 'aliceblue',
              'saddlebrown', 'moccasin']
    width = n_fraction.shape[1]
    current_pwm = 0
    top_position = 20
    offset = 0
    font = "Courier"
    svg_width = width * 20
    svg_height = 100 + 130 * 0
    svg_lines = []
    svg_lines.append('<?xml version="1.0" standalone="no"?>')
    svg_lines.append('<!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1.1//EN"')
    svg_lines.append('"http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd">')
    svg_lines.append(f'<svg width="{svg_width}" height="{svg_height}" x="0" y="0" version="1.1" xmlns="http://www.w3.org/2000/svg">')
    svg_lines.append(f'<title>{title}</title>')
    svg_lines.append(f'<g id="group{current_pwm}" transform="translate({0}, {current_pwm * 95 + offset})" >')
    for pwm_position in range(width):
        positive_sum = 0
        negative_sum = 0
        order = [[0, 0, 0, 0], [0.0, 0.0, 0.0, 0.0]]
        for counter in range(4):
            order[0][counter] = counter
            order[1][counter] = n_fraction[counter, pwm_position]
            if order[1][counter] > 0:
                positive_sum = positive_sum + order[1][counter]
            else:
                negative_sum = negative_sum + order[1][counter]
        for counter in range(3):
            for nucleotide_value in range(counter, 4):
                if math.isnan(order[1][counter]) or math.isinf(order[1][counter]):
                    order[1][counter] = 0
                if order[1][counter] < order[1][nucleotide_value]:
                    swap = order[0][counter]
                    order[0][counter] = order[0][nucleotide_value]
                    order[0][nucleotide_value] = swap
                    swap = order[1][counter]
                    order[1][counter] = order[1][nucleotide_value]
                    order[1][nucleotide_value] = swap
        font_position = 0
        for nucleotide_value in range(4):
            if order[1][nucleotide_value] > 0:
                nuc_idx = int(order[0][nucleotide_value])
                nuc_char = nucleotide_char[nuc_idx]
                value = order[1][nucleotide_value]
                color = colors[nuc_idx]
                x_pos = pwm_position * 20
                y_pos = font_position / (value * 4.5) + top_position - order[1][0] * 0.9
                y_scale = value * 4.5
                svg_lines.append(f'<text x="{x_pos}" y="{y_pos}" fill="{color}" font-size="30" font-family="{font}" transform="scale(1, {y_scale})">{nuc_char}</text>')
                font_position += (value * 90)
    svg_lines.append('</g>')
    svg_lines.append('</svg>')
    return '\n'.join(svg_lines)


def _consensus(matrix):
    """autoseed parse_motif_output: IUPAC consensus with information content 8..20 bits, or ''"""
    IUPAC_MAP = {1: 'A', 2: 'C', 3: 'M', 4: 'G', 5: 'R', 6: 'S', 7: 'V', 8: 'T', 9: 'W', 10: 'Y', 11: 'H', 12: 'K', 13: 'D', 14: 'B', 15: 'N'}
    primary_cutoff = 0.4
    secondary_cutoff = 0.5
    tertiary_cutoff = 0.6
    iter = 0
    while primary_cutoff <= 0.95 and primary_cutoff > 0 and iter < 50:
        consensus = []
        for col in range(len(matrix[0])):
            col_vals = [row[col] for row in matrix]
            total = sum(col_vals)
            if total <= 0:
                consensus.append('N')
                continue
            freqs = [val/total for val in col_vals]
            max_freq = max(freqs)
            max_idx = freqs.index(max_freq)
            sorted_freqs = sorted(freqs, reverse=True)
            if max_freq >= primary_cutoff:
                nuc_value = 1 << max_idx
            elif sorted_freqs[1] >= secondary_cutoff * max_freq:
                indices = [i for i, freq in enumerate(freqs) if freq >= secondary_cutoff * max_freq]
                nuc_value = sum(1 << i for i in indices)
            elif sorted_freqs[2] >= tertiary_cutoff * max_freq:
                indices = [i for i, freq in enumerate(freqs) if freq >= tertiary_cutoff * max_freq]
                nuc_value = sum(1 << i for i in indices)
            else:
                nuc_value = 15
            base = IUPAC_MAP.get(nuc_value, 'N')
            consensus.append(base)
        consensus = ''.join(consensus)
        low_info = set('BDHVN')
        while len(consensus) >= 3:
            if (consensus[0] in low_info and
                consensus[1] in low_info and
                consensus[2] in low_info):
                consensus = consensus[1:]
            else:
                break
        while len(consensus) >= 3:
            if (consensus[-3] in low_info and
                consensus[-2] in low_info and
                consensus[-1] in low_info):
                consensus = consensus[:-1]
            else:
                break
        ic = sum(2 if c in 'ACGT' else 1 if c in 'RYMKWS' else 0.415 if c in 'BDHV' else 0 for c in consensus)
        if 8 <= ic <= 20:
            if ic/(len(consensus)-consensus.upper().count('N')+0.001) >= 1:
                return consensus
        iter += 1
        if ic > 20:
            primary_cutoff += 0.025
            secondary_cutoff -= 0.025
            tertiary_cutoff -= 0.025
        else:
            primary_cutoff -= 0.025
            secondary_cutoff += 0.025
            tertiary_cutoff += 0.025
    return ""


def merged_svg(motifs):
    """autoseed's merged SVG (logos, TF arrows, count table) for autoseed() motifs; returns the SVG text."""
    def get_text_width(text, font_size, font_family="Courier"):
        return len(text) * (font_size * 0.6)

    def svg_table(data, column_widths, row_height, start_x, start_y, font_size=20, font_family="Courier",
                  font_color="black", h_padding=15, alignments=None):
        n_cols = len(data[0])
        if alignments is None:
            alignments = ["left"] + ["right"] * (n_cols - 1)
        x_positions = []
        curr_x = start_x
        for width in column_widths:
            curr_x += width
            x_positions.append(curr_x)
        svg = []
        for row_idx, row in enumerate(data):
            y = start_y + (row_idx * row_height)
            for col_idx, cell in enumerate(row):
                if alignments[col_idx] == "left":
                    x = x_positions[col_idx] - column_widths[col_idx] + h_padding
                    anchor = "start"
                elif alignments[col_idx] == "center":
                    x = x_positions[col_idx] - column_widths[col_idx]/2
                    anchor = "middle"
                else:
                    x = x_positions[col_idx] - h_padding
                    anchor = "end"
                if row_idx == 0:
                    x = x_positions[col_idx] - column_widths[col_idx]/2
                    anchor = "middle"
                svg.append(
                    f'<text x="{x}" y="{y}" '
                    f'font-size="{font_size}" font-family="{font_family}" '
                    f'text-anchor="{anchor}" fill="{font_color}">{cell}</text>'
                )
        return "\n".join(svg)

    table_font_size = 20
    filename_font_size = 16
    tf_label_font_size = 16
    font_family = "Courier"
    table_color = "black"
    filename_color = "gray"
    tf_color = "black"
    initial_offset = 50
    logo_height = 120
    extra_spacing = 30
    group_height = logo_height + extra_spacing
    merged_width = 3000
    left_margin = 10
    table_position = 550
    title_offset = 20
    header_offset = 40
    filename_offset = logo_height + 5
    current_y = initial_offset
    out = (
        '<?xml version="1.0" standalone="no"?>\n'
        '<!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1.1//EN" '
        '"http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd">\n'
        f'<svg version="1.1" xmlns="http://www.w3.org/2000/svg" '
        f'width="{merged_width}" height="{len(motifs) * group_height + initial_offset}">\n'
    )
    for m in motifs:
        content = m["svg"] if m.get("svg") else svg_logo(m["counts"])
        content = re.sub(r'<\?xml.*?\?>', '', content, flags=re.DOTALL)
        content = re.sub(r'<!DOCTYPE.*?>', '', content, flags=re.DOTALL)
        content = re.sub(r'<svg[^>]*>', '', content, flags=re.DOTALL)
        content = re.sub(r'</svg>', '', content, flags=re.DOTALL)
        content = content.strip()
        tf = m["tf"]
        tf_name, tf_strand, tf_position = tf['tf_name'], tf['strand'], tf['position']
        orig_seed, refined_seed = m["original_seed"], m["refined_seed"]
        oc, rc = m["original_counts"], m["refined_counts"]
        orig_sig, orig_bg = oc.get('signal', 0), oc.get('background', 0)
        orig_sig_pct, orig_bg_pct = oc.get('signal_percent', 0), oc.get('background_percent', 0)
        refined_sig, refined_bg = rc.get('signal', 0), rc.get('background', 0)
        refined_sig_pct, refined_bg_pct = rc.get('signal_percent', 0), rc.get('background_percent', 0)
        seed_width = max(
            get_text_width("Seed", table_font_size, font_family),
            get_text_width(f"Original: {orig_seed}", table_font_size, font_family),
            get_text_width(f"Refined:  {refined_seed}", table_font_size, font_family)
        )
        bg_width = max(
            get_text_width("Background", table_font_size, font_family),
            get_text_width(f"{orig_bg} ({orig_bg_pct:.2f}%)", table_font_size, font_family),
            get_text_width(f"{refined_bg} ({refined_bg_pct:.2f}%)", table_font_size, font_family)
        )
        sig_width = max(
            get_text_width("Signal", table_font_size, font_family),
            get_text_width(f"{orig_sig} ({orig_sig_pct:.2f}%)", table_font_size, font_family),
            get_text_width(f"{refined_sig} ({refined_sig_pct:.2f}%)", table_font_size, font_family)
        )
        extra_width = 20
        column_widths = [seed_width + extra_width, bg_width + extra_width, sig_width + extra_width]
        data = [
            ["Seed", "Background", "Signal"],
            [f"Original: {orig_seed}", f"{orig_bg} ({orig_bg_pct:.2f}%)", f"{orig_sig} ({orig_sig_pct:.2f}%)"],
            [f"Refined : {refined_seed}", f"{refined_bg} ({refined_bg_pct:.2f}%)", f"{refined_sig} ({refined_sig_pct:.2f}%)"]
        ]
        out += f'  <g transform="translate({left_margin}, {current_y})">\n'
        arrow_left = (tf_position - 1) * 20
        arrow_right = arrow_left + 6 * 20
        arrow_y = title_offset-2
        out += f'    <polyline points="{arrow_left},{arrow_y} {arrow_right},{arrow_y}" fill="none" stroke="{tf_color}" stroke-width="2"/>\n'
        if tf_strand == "top":
            out += f'    <polyline points="{arrow_right-4},{arrow_y-3} {arrow_right},{arrow_y} {arrow_right-4},{arrow_y+3}" fill="none" stroke="{tf_color}" stroke-width="2"/>\n'
        elif tf_strand == "bottom":
            out += f'    <polyline points="{arrow_left+4},{arrow_y-3} {arrow_left},{arrow_y} {arrow_left+4},{arrow_y+3}" fill="none" stroke="{tf_color}" stroke-width="2"/>\n'
        label_x = (arrow_left + arrow_right) // 2 - len(tf_name) * 5
        label_y = arrow_y - 8
        out += f'    <text x="{label_x}" y="{label_y}" fill="{tf_color}" font-size="{tf_label_font_size}" font-family="{font_family}" font-style="normal">{tf_name}</text>\n'
        out += f'    <g transform="translate(0, 20)">\n{content}\n    </g>\n'
        out += svg_table(data=data, column_widths=column_widths, row_height=25, start_x=table_position,
                         start_y=header_offset, font_size=table_font_size, font_family=font_family,
                         font_color=table_color, h_padding=10, alignments=["left", "right", "right"]) + "\n"
        bmm = m.get("best_match")
        if bmm and bmm.get("best"):                    # ADDED: best database match (bestmotif)
            from xml.sax.saxutils import escape
            if bmm.get("no_match"):
                label = "Best match: NO MATCH  (best %s, similarity %.3f)" % (bmm["best"], bmm["score"])
            else:
                label = "Best match: %s  (similarity %.3f)" % (bmm["best"], bmm["score"])
            ab = (bmm.get("contamination") or {}).get("windows_above_best_match")
            if ab:                                     # a constant sequence matches at least as well
                label += "  WARNING: %s scores higher" % max(ab, key=lambda x: x[1])[0]
            out += (f'    <text x="{table_position + 10}" y="{header_offset + 3 * 25}" font-size="16" '
                    f'font-family="{font_family}" fill="{table_color}">{escape(label)}</text>\n')
        out += (
            f'    <text x="{left_margin}" y="{filename_offset}" '
            f'font-size="{filename_font_size}" font-family="{font_family}" '
            f'fill="{filename_color}">{m["name"]}</text>\n'
        )
        out += "  </g>\n"
        current_y += group_height
    out += "</svg>\n"
    return out


# ---------------------------------------------------------------- autoseed pipeline
def _printed(counts):
    """matrix as localmax-motif prints it (%.0f) and autoseed reads it back"""
    return [["%.0f" % v for v in row] for row in counts]


def _seed_counts(r, reads):
    """autoseed's seed_counts entry from a motif run (percent as printed with %.4f)"""
    def pct(m, t):
        return float("%.4f" % (100.0 * m / t)) if t else float("nan")
    return {"signal": r["matched_signal"], "background": r["matched_background"],
            "signal_percent": pct(r["matched_signal"], reads["signal"]),
            "background_percent": pct(r["matched_background"], reads["background"])}


def _site_z(r):
    """excess / sd, sd^2 = signal matches + (lambda / size factor)^2 x background matches"""
    v = r["matched_signal"] + (r["lambda"] / r["sizefactor"]) ** 2 * r["matched_background"]
    return _site_excess(r) / np.sqrt(v) if v > 0 else 0.0


def _site_fold(r):
    """enrichment: signal sites / expected (lambda x background sites / size factor)"""
    e = r["lambda"] * r["matched_background"] / r["sizefactor"]
    return r["matched_signal"] / e if e > 0 else float("inf")


def _iupac_ic(s):
    """information content of an IUPAC seed (bits), as autoseed's consensus rule; n = N"""
    return sum(2 if c in 'ACGT' else 1 if c in 'RYMKWS' else 0.415 if c in 'BDHV' else 0 for c in s.upper())


def _site_excess(r):
    """excess sites of a motif run: signal matches - lambda x background matches scaled to the signal size"""
    return r["matched_signal"] - r["lambda"] * r["matched_background"] / r["sizefactor"]


def _expectation_matrix(r, g_cut):
    """ADDED: matrix for _consensus judged against the background expectation. Corrected counts in signal
    site units (counts / size factor); expected composition q = base frequencies of the background matches'
    flank columns (5 + 5). A column whose counts do not differ from n x q (G-test, 3 df, G < g_cut) is made
    uniform (-> N); other columns are given as n x (f / q) / sum(f / q). The first column is dropped as in
    autoseed's parse_motif_output."""
    c = np.asarray(r["counts"], float) / r["sizefactor"]
    b = np.asarray(r["background_counts"], float)
    fl = np.concatenate([b[:, :5], b[:, -5:]], axis=1).sum(axis=1)
    if fl.sum() <= 0:
        s = np.asarray(r["signal_counts"], float)
        fl = np.concatenate([s[:, :5], s[:, -5:]], axis=1).sum(axis=1)
    q = (fl + 1) / (fl.sum() + 4)
    out = np.zeros_like(c)
    for j in range(c.shape[1]):
        n = c[:, j].sum()
        if n <= 0:
            continue
        o = c[:, j]
        e = n * q
        g = 2 * np.sum(np.where(o > 0, o * np.log(np.where(o > 0, o, 1) / e), 0.0))
        if g < g_cut:
            out[:, j] = n / 4
        else:
            w = (o / n) / q
            out[:, j] = n * w / w.sum()
    return out[:, 1:].tolist()


def _trim(row, seed_length):
    start_trim = 5
    if seed_length > 20:
        end_trim = 5 - (seed_length - 20)
        end_trim = max(0, end_trim)
    else:
        end_trim = 5
    return row[start_trim:-end_trim] if end_trim > 0 else row[start_trim:]


def autoseed(signal, background, min_k=5, max_k=8, top_n=100, max_extension=4, count_threshold=100,
             length_cutoff=0.35, mismatches=1, similarity_cutoff=0.20, existing=None, background_correction=True,
             conditional=True, z=4.0, prior=20.0, max_iterations=20, svg=True, non_acgt="split",
             signal_regions=None, background_regions=None, exclude=None, background_exclude=None, pad=0,
             summit=None, threads=None, legacy=False, verbose=False, seed_sort="signal",
             refine="expectation", refine_g=16.27, motif_z=4.0, min_fold=1.2, best_match=True,
             min_similarity=0.1, dinucleotide_correction=None, dinucleotide_table=None, local_prior=200.0):
    """De novo motifs, as autoseed_v2.2.py `bg signal min_k max_k top_n max_extension count_threshold
    length_cutoff mismatches similarity_cutoff`, in memory.

    1. find_seeds: local-maximum k-mers (min_k..max_k), top_n by signal count (seed_sort="signal", as
       autoseed) or by excess (seed_sort="excess": signal - scaled background; favours enriched over abundant);
    2. extend_seeds: each seed extended by up to max_extension bases (the most-signal local maximum);
    3. refinement: PWM from all sites within `mismatches` of the seed (build_motifs) -> IUPAC consensus
       (8-20 bits) -> new seed, until the seed repeats (at most max_iterations + 1 rounds);
       refine="expectation" (default; not with legacy=True): each column is first tested against the base
       composition expected from the background matches' flanks (G-test on corrected counts in site units,
       3 df, G >= refine_g, default p = 0.001); columns that do not differ become N, the others are scored as
       observed / expected frequency; a consensus longer than 20 letters (after removing end N's) is not used;
       and a new seed is accepted only if its excess (signal sites - scaled background sites) is at least
       length_cutoff ^ (information gain in bits / 2) x the current seed's (the local maximum rule: a seed one
       base (2 bits) more specific needs 0.35 x the excess, one base less specific 1 / 0.35 x), otherwise
       refinement stops at the current seed. The final seed must have excess >= motif_z standard deviations
       (sd^2 = signal sites + (lambda / size factor)^2 x background sites), else it is rejected ("not enriched"),
       and its enrichment (signal sites / expected sites) must be >= min_fold (default 1.2; None = off), else
       "low enrichment" (removes short degenerate seeds whose tiny excess is significant only by sheer counts).
    dinucleotide_correction: motif counts corrected for the background's dinucleotide composition (CpG
       depletion etc.; MotifSource.build); default None = "local" when regions on a genome are used
       (signal_regions, background_regions, exclude, background_exclude, summit), False for sequence files
       (SELEX, STARR-seq); "flanks" also weights the 5 flanking bases each side (noisier); "local": the
       model of each site's own region blended with the background model (local_prior = 200 dinucleotides);
       dinucleotide_table: 4 x 4 counts for the model instead of the background (MotifSource.build).
    best_match: each accepted motif is matched to the motif database (best_motif; True = gapped 8, or a
       dict of best_motif options, False = off): motif["best_match"], motif["alignment_svg"]; the merged SVG
       shows the best match under each motif's table (not with legacy=True); similarity below
       min_similarity (default 0.1) is shown as "NO MATCH" (best_match["no_match"]; the best hit is kept).
       refine="autoseed": consensus from the printed matrix against 25 % per base, as autoseed_v2.2.py;
    4. the seed-width motif (5 flank columns removed each side) is kept unless its gapped 6-mer similarity
       to an accepted motif (or to one of `existing` count matrices) exceeds similarity_cutoff.

    Returns dict: motifs (list of dicts: name, index, original_seed, refined_seed, counts (seed-width matrix,
    rows A C G T), wide_counts (with flanks), tf (predict_tf), original_counts / refined_counts (matched sites
    and %), iterations (seed path), svg), rejected (list: original_seed, reason), merged_svg, seeds
    (find_seeds result), extensions (extend_seeds best), summary. legacy=True: as the programs (see module doc).
    """
    if seed_sort not in ("signal", "excess") or (legacy and seed_sort != "signal"):
        raise ValueError('seed_sort must be "signal" (autoseed) or "excess" (not with legacy=True)')
    if refine not in ("expectation", "autoseed"):
        raise ValueError('refine must be "expectation" or "autoseed"')
    expect = refine == "expectation" and not legacy
    if dinucleotide_correction is None:                  # default: "local" for regions on a genome (ADDED)
        dinucleotide_correction = "local" if _genomic(signal_regions=signal_regions, background_regions=background_regions,
                                                     exclude=exclude, background_exclude=background_exclude,
                                                     summit=summit) else False
    dinuc = False if legacy else dinucleotide_correction
    log = print if verbose else (lambda *a, **k: None)
    nth = _threads(threads)
    reg = dict(signal_regions=signal_regions, background_regions=background_regions, exclude=exclude,
               background_exclude=background_exclude, pad=pad, summit=summit)
    nacgt = "skip" if legacy else non_acgt
    # 1. seeds (autoseed: grep Localmax | sort -n -r -k5 | head -n top_n+1, then stable sort by signal, top_n)
    fs = find_seeds(signal, background, min_k, max_k, count_threshold, length_cutoff, non_acgt=nacgt,
                    sort=None, threads=nth, _legacy_scale=legacy, **reg)
    s = fs["seeds"]
    order = sorted(range(len(s["kmer"])), key=lambda i: s["kmer"][i].encode(), reverse=True)
    if seed_sort == "signal":
        order = sorted(order, key=lambda i: -int(s["signal"][i]))[:int(top_n) + 1][:int(top_n)]
    else:                 # ADDED: rank by excess = signal - background x scale (subtraction, as the local maxima)
        order = sorted(order, key=lambda i: -float(s["excess"][i]))[:int(top_n)]
    seeds = {k: ([v[i] for i in order] if isinstance(v, list) else np.asarray(v)[order]) for k, v in s.items()}
    log("Found %d initial seeds" % len(order))
    if not order:
        return {"motifs": [], "rejected": [], "merged_svg": None, "seeds": seeds, "extensions": None,
                "summary": fs["summary"]}
    # 2. extension
    ext_in = {"kmer": seeds["kmer"], "background": seeds["background"], "signal": seeds["signal"]}
    ex = extend_seeds(signal, background, ext_in, max_extension, count_threshold, length_cutoff,
                      conditional=(conditional and not legacy), z=z, prior=prior, robust=False, non_acgt=nacgt,
                      threads=nth, **reg)
    b = ex["best"]
    ext_order = sorted(range(len(b["kmer"])), key=lambda i: b["signal"][i], reverse=True)
    ext_seeds = [b["kmer"][i] for i in ext_order]
    log("Found %d extended seeds" % len(ext_seeds))
    # 3. refinement
    motifs, rejected, accepted = [], [], [np.asarray(e, dtype=float) for e in (existing or [])]
    with MotifSource(signal, background, 8, nacgt, _legacy=legacy, **reg) as src:
        cache = {}

        def run(seed_list):
            todo = list(dict.fromkeys(x[:MAX_SEED] for x in seed_list if x and x[:MAX_SEED] not in cache))
            if todo:
                for r in src.build(todo, mismatches, background_correction, None, nth, dinuc, dinucleotide_table,
                                   local_prior):
                    pr = _printed(r["counts"])
                    if expect:            # end N's removed; > MAX_SEED letters would be truncated: not a seed
                        cons = _consensus(_expectation_matrix(r, refine_g)).strip("N")
                        cons = cons if len(cons) <= MAX_SEED else ""
                    else:
                        cons = _consensus([[float(v) for v in row[1:]] for row in pr])
                    cache[r["seed"]] = (pr, cons, _seed_counts(r, src.reads), _site_excess(r), _site_z(r),
                                        _site_fold(r))
            return [cache[x[:MAX_SEED]][:3] for x in seed_list]

        def excess(seed):
            run([seed])
            return cache[seed[:MAX_SEED]][3]

        # precompute every seed's path in parallel rounds (paths do not depend on the convergence history)
        cur = {i: x for i, x in enumerate(ext_seeds)}
        seen = {i: [x] for i, x in enumerate(ext_seeds)}
        for _ in range(int(max_iterations) + 2):
            if not cur:
                break
            res = run(list(cur.values()))
            nxt = {}
            for (i, x), (_, new, _) in zip(cur.items(), res):
                if new and new not in seen[i] and len(seen[i]) <= max_iterations + 1:
                    nxt[i] = new
                seen[i].append(new)
            cur = nxt
        history = []                                        # autoseed's global seed_history (legacy)
        shared_counts = {}                                  # autoseed's global seed_counts (legacy)
        for idx, seed0 in enumerate(ext_seeds, start=1):
            hist = history if legacy else []
            seed_counts = shared_counts if legacy else {}
            seed_counts[seed0] = run([seed0])[0][2]
            current, it, final, new, path = seed0, 0, None, "", [seed0]
            fail = None
            while it <= max_iterations:
                pr, new, sc = run([current])[0]
                seed_counts[new] = sc
                path.append(new)
                if it == max_iterations:
                    fail = "failed to converge"
                    break
                if expect and (it > 0 or new) and (not new or excess(new) < excess(current) *
                                          float(length_cutoff) ** ((_iupac_ic(new) - _iupac_ic(current)) / 2)):
                    new = current         # ADDED: excess must not drop (local max rule per 2 bits): stop here
                    seed_counts[new] = sc
                    final = pr
                    break
                if not new:
                    fail = "empty seed"
                    break
                if it > 0 and (new == current or new in hist):
                    final = pr
                    break
                if it > 0:
                    hist.append(current)
                current = new
                it += 1
                final = pr
            if fail or not final or not new:
                rejected.append({"original_seed": seed0, "reason": fail or "no consensus", "iterations": path})
                log("Seed %s: %s" % (seed0, fail))
                continue
            if expect and run([new])[0] is not None and cache[new[:MAX_SEED]][4] < motif_z:   # ADDED
                rejected.append({"original_seed": seed0, "reason": "not enriched", "iterations": path,
                                 "z": float(cache[new[:MAX_SEED]][4])})
                log("Seed %s: not enriched" % seed0)
                continue
            if expect and min_fold and cache[new[:MAX_SEED]][5] < min_fold:                       # ADDED
                rejected.append({"original_seed": seed0, "reason": "low enrichment", "iterations": path,
                                 "fold": float(cache[new[:MAX_SEED]][5])})
                log("Seed %s: low enrichment" % seed0)
                continue
            trimmed = [_trim(row, len(new)) for row in final]
            counts = np.array([[float(v) for v in row] for row in trimmed])
            wide = np.array([[float(v) for v in row] for row in final])
            sim = [similarity_as_autoseed(motif_similarity(a, counts, gapped=6, fix_zero_columns=not legacy)["gapped"])
                   for a in accepted]
            if any(v > similarity_cutoff for v in sim):
                rejected.append({"original_seed": seed0, "reason": "similar", "iterations": path,
                                 "similarity": max(sim)})
                log("Seed %s REJECTED due to similarity" % seed0)
                continue
            accepted.append(counts)
            name = "refined_model_%d_for_seed_%s.pfm" % (idx, seed0)
            m = {"name": name, "index": idx, "original_seed": seed0, "refined_seed": new, "counts": counts,
                 "wide_counts": wide, "tf": predict_tf(counts), "original_counts": seed_counts[seed0],
                 "refined_counts": seed_counts[new], "iterations": path}
            m["svg"] = svg_logo(counts) if svg else None
            if best_match and not legacy:              # ADDED: best database match (bestmotif)
                from .bestmatch import best_motif
                opts = dict(gapped=8) if best_match is True else dict(best_match)
                bm = best_motif(counts, threads=nth, name=name, **opts)
                m["best_match"] = {k: bm.get(k) for k in ("best", "score", "top", "contamination", "alignment",
                                                          "alpha", "kmer", "gapped")}
                m["best_match"]["no_match"] = not bm["score"] >= min_similarity      # shown as NO MATCH
                m["alignment_svg"] = bm.get("svg")
            motifs.append(m)
            log("Seed %s -> %s ACCEPTED" % (seed0, new))
        reads = dict(src.reads)
    if legacy:                                              # the merged SVG read seed_counts at the end
        for m in motifs:
            m["original_counts"] = shared_counts.get(m["original_seed"], {})
            m["refined_counts"] = shared_counts.get(m["refined_seed"], {})
    summary = {"seeds": len(order), "extended_seeds": len(ext_seeds), "motifs": len(motifs),
               "dinucleotide_correction": dinuc,
               "rejected": len(rejected), "reads": reads, "legacy": bool(legacy),
               "find_seeds": fs["summary"], "extend_seeds": ex["summary"]}
    return {"motifs": motifs, "rejected": rejected, "merged_svg": merged_svg(motifs) if (svg and motifs) else None,
            "seeds": seeds, "extensions": b, "summary": summary}
