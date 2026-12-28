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
import math

import numpy as np

from . import (_lib, _prepare_regions, _threads, _region_summary, _ERR, find_seeds, extend_seeds,
               register_motifs, clear_motifs, _temp_motifs)
from .similarity import motif_similarity, similarity_as_autoseed, column_difference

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
        matched = np.zeros(2 * n, np.dtype("l")); matched_var = np.zeros(2 * n, np.float64); ls = np.zeros(2)
        blob = b"".join(s.encode() + b"\0" for s in seeds)
        lam_in = 0.0 if lambda_ is None else float(lambda_)
        if dinucleotide_table is not None:
            tb = np.ascontiguousarray(np.asarray(dinucleotide_table, float).reshape(16))
            if tb.min() < 0 or tb.sum() <= 0:
                raise ValueError("dinucleotide_table: 4 x 4 non-negative counts or frequencies")
            _lib.tss_motif_set_dinuc(self._h, tb.ctypes.data, float(local_prior))
        else:
            _lib.tss_motif_set_dinuc(self._h, None, float(local_prior))
        rc = _lib.tss_motif_counts_var(self._h, blob, n, int(mismatches), lam_in, _threads(threads), out, width,
                                       matched, matched_var, ls, {False: 0, None: 0, True: 1, "flanks": 1, "site": 2,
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
                        "matched_signal_var": float(matched_var[2 * i + 1]),
                        "matched_background_var": float(matched_var[2 * i]),
                        "lambda": lam if (background_correction or self.legacy) else 0.0, "sizefactor": sf})
        return res

    def adm_counts(self, seeds, one_per_read=False, threads=None, outside=0):
        """ADDED: adjacent dinucleotide counts for ADMs (spacek40 -dinuc): sites within 2 mismatches of each seed;
        the dinucleotide at seed positions j, j+1 is counted from sites with no mismatch outside that pair.
        one_per_read=True: as spacek, only reads with exactly one such site (both strands; a palindromic site
        once); False: every site on both strands (as the PWM counts). outside: mismatches allowed outside the
        pair (0 = multinomial 2, as spacek; 1 = sites within 3 mismatches, at most 1 outside the pair). -> list of dicts: seed, signal and
        background ((width - 1) x 16 counts of the seed's adjacent pairs, columns AA AC .. TT), signal_wide,
        background_wide ((width + 9) pairs: also into 5 flanking bases each side, which never count as
        mismatches), matched_signal, matched_background, lambda, sizefactor (of the data, as build)."""
        if not self._h:
            raise ValueError("MotifSource is closed")
        seeds = [seeds] if isinstance(seeds, str) else list(seeds)
        for s in seeds:
            if not s or len(s) > MAX_SEED or any(c not in _IUPAC_OK for c in s):
                raise ValueError("seed must be 1..%d IUPAC characters: %r" % (MAX_SEED, s))
        if not seeds:
            return []
        n = len(seeds)
        out = np.zeros((n, 2, 39, 16)); width = np.zeros(n, np.int32); matched = np.zeros(2 * n, np.dtype("l"))
        rc = _lib.tss_motif_adm_counts(self._h, b"".join(s.encode() + b"\0" for s in seeds), n, int(bool(one_per_read)),
                                       _threads(threads), out, width, matched, int(outside))
        if rc != 0:
            raise RuntimeError("ADM counting failed: %s" % _ERR.get(rc, rc))
        ls = np.zeros(2)
        _lib.tss_motif_lambda(self._h, 0.0, ls)
        res = []
        for i, s in enumerate(seeds):
            W = int(width[i])
            res.append({"seed": s, "signal": out[i, 1, 5:5 + W - 1].copy(), "background": out[i, 0, 5:5 + W - 1].copy(),
                        "signal_wide": out[i, 1, :W + 9].copy(), "background_wide": out[i, 0, :W + 9].copy(),
                        "matched_signal": int(matched[2 * i + 1]), "matched_background": int(matched[2 * i]),
                        "lambda": float(ls[0]), "sizefactor": float(ls[1])})
        return res


def adm_from_counts(signal, background=None, lambda_=None):
    """ADDED: ADM from adjacent dinucleotide counts ((width - 1) x 16, as MotifSource.adm_counts) as spacek40:
    background is None: Generate_ADM (P(next | previous) per pair, base frequencies from the dinucleotide
    counts; the last position from the last pair's second bases); else Generate_background_corrected_ADM: per
    pair, signal scaled to the background's total (size factor = background / signal dinucleotides of that pair)
    minus lambda_ x background, negatives set to 0, then normalized. -> {"mono": 4 x width, "trans": 16 x
    (width - 1)} (rows of trans AA AC .. TT; read_adm / write_adm format)."""
    S = np.asarray(signal, float)
    P = S.shape[0]
    mono = np.zeros((4, P + 1)); trans = np.zeros((16, P))
    if background is not None and lambda_ is None:
        raise ValueError("lambda_ is needed with background")
    B = None if background is None else np.asarray(background, float)
    sf = np.ones(P)
    for j in range(P):
        if B is None:
            c = S[j].reshape(4, 4)
        else:
            ts = S[j].sum()
            sf[j] = B[j].sum() / ts if ts > 0 else 0.0
            c = np.maximum(S[j].reshape(4, 4) * sf[j] - lambda_ * B[j].reshape(4, 4), 0.0)
        rs = c.sum(axis=1)
        trans[:, j] = np.where(rs[:, None] > 0, c / np.where(rs[:, None] > 0, rs[:, None], 1), 0.0).ravel()
        if B is None:
            mono[:, j] = rs / rs.sum() if rs.sum() > 0 else 0.0
        else:
            ms = np.maximum(S[j].reshape(4, 4).sum(axis=1) * sf[j] - lambda_ * B[j].reshape(4, 4).sum(axis=1), 0.0)
            mono[:, j] = ms / ms.sum() if ms.sum() > 0 else 0.0
    j = P - 1                                              # last position: second bases of the last pair
    if B is None:
        cs = S[j].reshape(4, 4).sum(axis=0)
        mono[:, P] = cs / S[j].sum() if S[j].sum() > 0 else 0.0
    else:
        ms = np.maximum(S[j].reshape(4, 4).sum(axis=0) * sf[j] - lambda_ * B[j].reshape(4, 4).sum(axis=0), 0.0)
        mono[:, P] = ms / ms.sum() if ms.sum() > 0 else 0.0
    return {"mono": mono, "trans": trans}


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
    from ._validate import check_counts
    counts = check_counts(counts, "counts", allow_negative=True)   # ADDED: shape and finiteness before use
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
    fam_gap = 24                                         # ADDED: families, if labelled (not in legacy mode)
    indent = 40
    labelled = any(m.get("label") for m in motifs)
    if labelled:
        motifs = sorted(motifs, key=lambda m: (m.get("family", 0), m.get("variant", "a")))
        nfam = len({m.get("family") for m in motifs})
        height = len(motifs) * group_height + initial_offset + nfam * fam_gap
    else:
        height = len(motifs) * group_height + initial_offset
    out = (
        '<?xml version="1.0" standalone="no"?>\n'
        '<!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1.1//EN" '
        '"http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd">\n'
        f'<svg version="1.1" xmlns="http://www.w3.org/2000/svg" '
        f'width="{merged_width}" height="{height}">\n'
    )
    last_family = None
    for m in motifs:
        if labelled:                                     # ADDED: a gap and a heading at each new family
            if last_family is not None and m.get("family") != last_family:
                current_y += fam_gap
            if m.get("family") != last_family:
                out += (f'  <text x="{left_margin}" y="{current_y - 6}" font-size="18" '
                        f'font-family="{font_family}" fill="black" font-weight="bold">'
                        f'Family {m.get("family")}</text>\n')
            last_family = m.get("family")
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
        off_x = left_margin + (indent if labelled and m.get("variant", "a") != "a" else 0)
        if labelled:                                     # ADDED: the label (1a, 1b, ...) left of the logo
            out += (f'  <text x="{left_margin}" y="{current_y + title_offset + 40}" font-size="18" '
                    f'font-family="{font_family}" fill="black">{m.get("label", "")}</text>\n')
        out += f'  <g transform="translate({off_x + (30 if labelled else 0)}, {current_y})">\n'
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


_RC_SEED = str.maketrans("ACGTRYMKWSBDHVNacgtrymkwsbdhvn", "TGCAYRKMWSVHDBNtgcayrkmwsvhdbn")


def _rc_seed(s):
    return s.translate(_RC_SEED)[::-1]


def _site_z(r):
    """excess / sd, sd^2 = signal matches + (lambda / size factor)^2 x background matches"""
    v = r["matched_signal"] + (r["lambda"] / r["sizefactor"]) ** 2 * r["matched_background"]
    return _site_excess(r) / np.sqrt(v) if v > 0 else 0.0


def _site_z_seq(r):
    """ADDED: sequence-level variance z: excess / sd with sd^2 = max(S, Var_seq(S)) + (lambda / sizefactor)^2 x
    max(B, Var_seq(B)). Reduces to _site_z under independent Poisson hits and inflates automatically for
    overdispersed repeats / clustered peaks and within-sequence strand correlation."""
    vs = r.get("matched_signal_var", r["matched_signal"])
    vb = r.get("matched_background_var", r["matched_background"])
    v = vs + (r["lambda"] / r["sizefactor"]) ** 2 * vb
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


def _extend_by_ic(wide, seed_len, q, g_cut, bits=0.25):
    """ADDED (report_width="ic"): the reported matrix may run past the seed into the flanking columns that
    build_motifs already counts (5 each side). A flank column is kept while it carries at least `bits` of
    information against the background flank composition q (sum p log2 p/q) AND differs from it by a G test
    above g_cut. The G test alone is not enough: it grows with the number of sites, so with thousands of sites
    every flank column passes and the motif runs to the edge of what was counted; the bits are scale-free and
    decide how much flank is real. Stops at the first column that fails, so the motif stays contiguous."""
    w = np.asarray(wide, float)
    n = w.shape[1]
    lo, hi = 5, min(5 + seed_len, n)                     # the seed's own columns inside the wide matrix
    qq = np.asarray(q, float).reshape(4, 1)

    def informative(j):
        c = w[:, j:j + 1]
        tot = c.sum()
        if tot <= 0:
            return False
        e = qq * tot
        with np.errstate(divide="ignore", invalid="ignore"):
            g = 2.0 * np.nansum(np.where(c > 0, c * np.log(c / e), 0.0))
            f = c / tot
            ic = float(np.nansum(np.where(f > 0, f * np.log2(f / qq), 0.0)))
        return g >= g_cut and ic >= bits
    while lo > 0 and informative(lo - 1):
        lo -= 1
    while hi < n and informative(hi):
        hi += 1
    return w[:, lo:hi], lo - 5, hi - (5 + seed_len)      # matrix, bases added left, bases added right


def _trim(row, seed_length):
    start_trim = 5
    if seed_length > 20:
        end_trim = 5 - (seed_length - 20)
        end_trim = max(0, end_trim)
    else:
        end_trim = 5
    return row[start_trim:-end_trim] if end_trim > 0 else row[start_trim:]



# ---------------------------------------------------------------- jump rescue (ADDED)
_IUP = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
        "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def _align_offset(cur, new):
    """offset o of seed cur within seed new (new[i + o] ~ cur[i]) with no incompatible position in the overlap and
    the most specific (1-2 base) positions shared; None if no compatible overlap of >= 3 specific positions"""
    cur, new = cur.upper(), new.upper()
    best, bo = 2, None
    for o in range(-len(cur) + 1, len(new)):
        pr = [(cur[i], new[i + o]) for i in range(len(cur)) if 0 <= i + o < len(new)]
        if any(not set(_IUP.get(a, "ACGT")) & set(_IUP.get(b, "ACGT")) for a, b in pr):
            continue
        s = sum(len(_IUP.get(a, "ACGT")) <= 2 and len(_IUP.get(b, "ACGT")) <= 2 for a, b in pr)
        if s > best:
            best, bo = s, o
    return bo


def _seed_contained(a, b):
    """seed a lies within seed b (either strand), all positions compatible, >= 6 identical single bases"""
    comp = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
    a, b = a.upper(), b.upper()
    if len(a) > len(b):
        return False
    for s in (a, a.translate(comp)[::-1]):
        for o in range(len(b) - len(s) + 1):
            pr = list(zip(s, b[o:o + len(s)]))
            if all(set(_IUP.get(x, "ACGT")) & set(_IUP.get(y, "ACGT")) for x, y in pr) and \
                    sum(x in "ACGT" and x == y for x, y in pr) >= 6:
                return True
    return False


def _leash_ok(seed0, new, k):
    """leash: the original seed lies within the new seed (either strand) with at most k of its single-base
    positions changed (a different or degenerate letter, or outside the new seed); N / IUPAC positions of the
    original are free"""
    if k is None or not new:
        return True
    comp = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
    a, b = seed0.upper(), new.upper()
    best = None
    for s in (a, a.translate(comp)[::-1]):
        for o in range(-len(s) + 1, len(b)):
            ch = 0
            for i, x in enumerate(s):
                if x not in "ACGT":
                    continue
                j = i + o
                if not (0 <= j < len(b)) or b[j] != x:
                    ch += 1
            best = ch if best is None else min(best, ch)
    return best is not None and best <= k


def _ic_blocks(m, bits=0.5, gap=3):
    """ADDED: informative blocks of a matrix: runs of columns with >= bits information content, merged across
    runs of fewer than gap weak columns. Returns (n_blocks, span) where span is first to last informative
    column. A monomer has one block; a CAP-SELEX dimer entry has two."""
    m = np.asarray(m, float)
    s = np.maximum(m.sum(0), 1e-12)
    f = m / s
    ic = 2.0 + (f * np.log2(np.maximum(f, 1e-12))).sum(0)
    on = ic >= bits
    if not on.any():
        return 0, 0
    idx = np.flatnonzero(on)
    n, weak = 1, 0
    for a, b in zip(idx[:-1], idx[1:]):
        weak = b - a - 1
        if weak >= gap:
            n += 1
    return n, int(idx[-1] - idx[0] + 1)


def _column_consistent_match(counts, top, margin=0.98, z=4.0, shift=0.25, normalise=True):
    """ADDED: among the database entries scoring at least margin x the best gapped-cosine score (a near-tie,
    2 per cent by default - a looser margin trades a clearly better match for a marginally cleaner one), the one whose
    matrix differs from the query in the fewest columns by the noise-aware column statistic, with a stringency
    difference removed first. The cosine ranks by overall k-mer agreement, which separates near-ties badly: two
    entries a per cent apart in score can differ at one base or at five. Ties keep the higher cosine. Returns
    (name, score, columns) or None."""
    from .bestmatch import motif_db_matrix
    from .similarity import column_difference
    if not top:
        return None
    floor = float(top[0][1]) * float(margin)
    best = None
    for name, score in top:
        if float(score) < floor:
            break
        d = column_difference(counts, motif_db_matrix(name), z=z, shift=shift, normalise=normalise)
        if d is None or d.get("too_little_overlap"):
            continue
        key = (int(d["columns"]), -float(score))
        if best is None or key < best[0]:
            best = (key, name, float(score), int(d["columns"]))
    return (best[1], best[2], best[3]) if best else None


def _width_consistent_match(counts, top, margin=0.9):
    """ADDED: the best database entry whose number of informative blocks fits the query, among entries scoring
    at least margin x the best score. A monomer-sized query (one informative block) then takes the best
    single-block entry, so a CAP-SELEX dimer whose matching half scores a fraction higher is not reported as
    the match; a query with two blocks may take a dimer. The margin keeps a clearly better dimer entry when no
    monomer comes close - for factors with no monomer in the database (JUN, FOS, SPIB, ATOH1, TFAP2C) a dimer
    entry is the only true match. Returns (name, score) or None when no entry fits."""
    from .bestmatch import motif_db_matrix
    qn, _ = _ic_blocks(counts)
    if qn == 0 or not top:
        return None
    floor = float(top[0][1]) * float(margin)
    for name, score in top:
        if float(score) < floor:
            break
        dn, _d = _ic_blocks(motif_db_matrix(name))
        if dn <= qn:
            return name, float(score)
    return None


def _auto_count_threshold(signal, regions, exclude, pad, summit, per_bp=40000.0, lo=5, hi=100):
    """ADDED: k-mer count threshold scaled to the size of the signal set (one count per 40 kb of signal,
    floor 5, never above the fixed default of 100). A fixed threshold silently discards real motifs in small
    sets: in 1000 x 200 bp peaks a motif present in a third of them has about 35 exact k-mer matches, so it
    never reaches seed finding at count_threshold=50 or 100."""
    if regions is not None:
        bp = float(_prepare_regions(regions, exclude, pad, summit)[1].get("mask_bp", 0))
    else:
        try:
            bp = float(os.path.getsize(signal))
        except (OSError, TypeError, ValueError):
            return int(hi)
    return int(max(lo, min(hi, round(bp / per_bp))))


def _families(mots, cutoff, gapped=6, prefilter=0.3):
    """ADDED: group accepted motifs into families and label them 1a, 1b, 2a ... Two motifs are in one family
    when their gapped k-mer similarity exceeds `cutoff`, i.e. when the gapped duplicate filter would have kept
    only one of them; the variants a, b, c follow the order they were accepted in. Families are therefore what
    the gapped rule would have reported, and the letters are what it would have thrown away."""
    n = len(mots)
    cs = [np.asarray(m["counts"], float) for m in mots]
    pre = None
    if prefilter is not None and n > 1:
        try:
            with _temp_motifs([("m%d" % i, c) for i, c in enumerate(cs)]) as ids:   # FIX: restores on error too
                S = np.zeros((n, n))
                for i, c in enumerate(cs):
                    out = np.zeros(n)
                    _lib.tss_best_match_alignscores(np.ascontiguousarray(c, float).ravel().copy(), c.shape[1],
                                                    np.array(ids, np.int32), n, out)
                    S[i] = out
            d = np.sqrt(np.clip(np.outer(np.diag(S), np.diag(S)), 1e-9, None))
            pre = S / d
        except Exception:
            pre = None
    leaders, members = [], []                            # leader clustering: no transitive chaining, so a
    for i in range(n):                                   # motif joins the family of the representative it is
        best, bi = 0.0, None                             # most similar to, exactly what the gapped filter
        for fi, li in enumerate(leaders):                # compared it against
            if pre is not None and pre[i, li] < float(prefilter):
                continue
            s = similarity_as_autoseed(motif_similarity(cs[li], cs[i], gapped=gapped, only_gapped=True)["gapped"])
            if s > cutoff and s > best:
                best, bi = s, fi
        if bi is None:
            leaders.append(i); members.append([i])
        else:
            members[bi].append(i)
    for mem in members:                                  # best member first, so "a" is the family's own model
        mem.sort(key=lambda i: -(((mots[i].get("best_match") or {}).get("score") or 0.0)))
    for fi, mem in enumerate(members, start=1):
        for k, i in enumerate(mem):
            mots[i]["family"] = fi
            mots[i]["variant"] = chr(ord("a") + k) if k < 26 else "z%d" % (k - 24)
            mots[i]["label"] = "%d%s" % (fi, mots[i]["variant"])
    return len(leaders)


def _restrict(current, new, mode):
    """ADDED refine_loop: "full" = new as is; "single" = the seed is kept (one build). Empty stays empty."""
    if mode == "full" or not new:
        return new
    return current


def _rescue_jump(seed0, cons_of, counts_of, excess, is_similar, enriched, length_cutoff, max_iterations,
                 accepted_seeds=()):
    """a seed distinct at the start whose refinement ended similar to an accepted motif (a jump to another,
    often more common motif): refine again from the start; when a step makes the motif similar to an accepted
    one, the step's extension (left and / or right of the current seed) is forbidden and the step redone from
    the current seed (consensus cut back on the forbidden side); stops at the current seed when nothing is left
    to forbid. -> (seed, info) if the result is distinct and passes the enrichment tests, else None"""
    if is_similar(counts_of(seed0)) or any(_seed_contained(seed0, s) for s in accepted_seeds):
        return None                                          # a duplicate from the start, not a jump
    cur, fl, fr, path, steps = seed0, False, False, [seed0], 0
    while steps <= max_iterations:
        steps += 1
        new = cons_of(cur)
        if not new:
            break
        o = _align_offset(cur, new)
        if o is None:
            break
        if fl and o > 0:
            new, o = new[o:], 0
        if fr and len(new) - o > len(cur):
            new = new[:o + len(cur)]
        new = new.strip("N")
        if not new or new == cur or new in path:
            break
        if excess(new) < excess(cur) * float(length_cutoff) ** ((_iupac_ic(new) - _iupac_ic(cur)) / 2):
            break
        if is_similar(counts_of(new)):
            o = _align_offset(cur, new)
            el, er = (o or 0) > 0, o is not None and len(new) - o > len(cur)
            if (not el or fl) and (not er or fr):
                break                                    # nothing left to forbid: stop at the current seed
            fl, fr = fl or el, fr or er
            continue
        path.append(new)
        cur = new
    if is_similar(counts_of(cur)) or not enriched(cur):
        return None
    return cur, {"path": path, "forbidden": ("left" if fl else "") + ("+" if fl and fr else "") + ("right" if fr else "")}


# ---------------------------------------------------------------- ADM track (ADDED)
def _adm_tables(c):
    """corrected 4 x 4 tables in signal-site units per adjacent pair: S - k B, k = lambda x signal / background
    dinucleotides of the pair (= spacek's (S x sf - lambda B) / sf), negatives 0; and k per pair"""
    S, B, lam = np.asarray(c["signal"], float), np.asarray(c["background"], float), c["lambda"]
    k = np.array([lam * S[j].sum() / B[j].sum() if B[j].sum() > 0 else 0.0 for j in range(len(S))])
    return np.maximum(S - k[:, None] * B, 0.0).reshape(-1, 4, 4), k


def _adm_columns(c):
    """the ADM's per-column counts in build()'s layout, for the PWM track's consensus rule: column k = first
    bases of pair k (last column: second bases of the last pair) over the site and 5 flank bases each side;
    counts = signal x size factor - lambda x background (negatives 0), size factor and lambda of the data, plus a
    leading unused column (as build's counts, which _expectation_matrix drops)"""
    S, B = np.asarray(c["signal_wide"], float), np.asarray(c["background_wide"], float)
    if len(S) == 0:
        return None
    def cols(X):
        T = X.reshape(-1, 4, 4)
        m = np.concatenate([T.sum(axis=2), T[-1:].sum(axis=1)], axis=0).T          # 4 x (pairs + 1)
        return np.concatenate([np.zeros((4, 1)), m], axis=1)
    sig, bg = cols(S), cols(B)
    return {"counts": np.maximum(sig * c["sizefactor"] - c["lambda"] * bg, 0.0), "signal_counts": sig,
            "background_counts": bg, "sizefactor": c["sizefactor"], "lambda": c["lambda"]}


def _adm_test(c, sims, alpha, rng):
    """per adjacent pair: G of the corrected table vs independence (product of its margins = the PWM), p from a
    parametric bootstrap of signal (independent motif part + scaled background) and background counts"""
    S, B = np.asarray(c["signal"], float), np.asarray(c["background"], float)
    C, k = _adm_tables(c)
    P = len(C)
    out = []
    for j in range(P):
        Cj, n = C[j], C[j].sum()
        rec = {"pair": j, "G": 0.0, "p": 1.0, "cells": []}
        if n <= 0:
            out.append(rec); continue
        E = np.outer(Cj.sum(axis=1), Cj.sum(axis=0)) / n

        def g(T):
            tot = T.sum(axis=(-2, -1), keepdims=True)
            Ex = T.sum(axis=-1, keepdims=True) * T.sum(axis=-2, keepdims=True) / np.where(tot > 0, tot, 1)
            return 2 * np.sum(np.where(T > 0, T * np.log(np.where(T > 0, T, 1) / np.where(Ex > 0, Ex, 1)), 0.0),
                              axis=(-2, -1))
        G = float(g(Cj))
        Sn, Bn = int(round(S[j].sum())), int(round(B[j].sum()))
        p0 = E.ravel() + k[j] * B[j]
        p0 = p0 / p0.sum() if p0.sum() > 0 else np.full(16, 1 / 16)
        pb = B[j] / B[j].sum() if B[j].sum() > 0 else np.full(16, 1 / 16)
        Ss = rng.multinomial(Sn, p0, size=sims).astype(float)
        Bs = rng.multinomial(Bn, pb, size=sims).astype(float) if Bn > 0 else np.zeros((sims, 16))
        Gs = g(np.maximum(Ss - k[j] * Bs, 0.0).reshape(sims, 4, 4))
        var = S[j].reshape(4, 4) + k[j] ** 2 * B[j].reshape(4, 4)
        resid = (Cj - E) / np.sqrt(np.maximum(var, 1.0))
        chi = (Cj - E) ** 2 / np.where(E > 0, E, 1)
        order = np.argsort(-chi.ravel())
        ex = int(np.sum(Gs >= G))
        if ex >= 5:
            pv = (1 + ex) / (sims + 1)
        else:                       # beyond the draws: null G as a scaled chi-square fitted to the draws
            mu, vr = float(Gs.mean()), float(Gs.var())
            if mu > 0 and vr > 0:
                nu, sc = 2 * mu * mu / vr, vr / (2 * mu)
                zz = ((G / sc / nu) ** (1 / 3) - (1 - 2 / (9 * nu))) / np.sqrt(2 / (9 * nu))   # Wilson-Hilferty
                pv = 0.5 * math.erfc(zz / np.sqrt(2))
            else:
                pv = 0.0 if G > mu else 1.0
        rec.update(G=G, p=float(pv), n=float(n),
                   top2_share=float(chi.ravel()[order[:2]].sum() / chi.sum()) if chi.sum() > 0 else 0.0,
                   cells=[("ACGT"[i // 4] + "ACGT"[i % 4], float(Cj.ravel()[i]), float(E.ravel()[i]),
                           float(resid.ravel()[i])) for i in order[:3]])
        out.append(rec)
    dep = [r for r in out if r["p"] < alpha / max(P, 1) and r["cells"] and max(abs(x[3]) for x in r["cells"]) >= 4]
    focused = [r for r in dep if r.get("top2_share", 0) >= 0.5]
    better = 1 <= len(dep) <= max(1, P // 3) and len(focused) == len(dep)
    if not dep:
        note = "no pair differs from the PWM beyond sampling error"
    elif better:
        note = "; ".join("positions %d-%d: %s" % (r["pair"] + 1, r["pair"] + 2,
                                                  ", ".join("%s %+.1f sd" % (x[0], x[3]) for x in r["cells"][:2]))
                         for r in dep)
    else:
        note = "%d of %d pairs differ%s: taken as noise / background" % (
            len(dep), P, "" if len(focused) == len(dep) else " (not at specific dinucleotides)")
    return out, better, note


def adm_svg(adm_motifs):
    """report of ADMs: per motif the base-frequency logo and, per adjacent pair, a 4 x 4 grid of log2(observed /
    expected under independence) (red above, blue below; outlined: dependent pair), with the test result"""
    rows, y = [], 10
    for m in adm_motifs:
        mono = np.asarray(m["adm"]["mono"], float)
        logo = svg_logo(mono * 100)
        body = logo[logo.index("<svg"):]
        rows.append('<text x="10" y="%d" font-family="Courier" font-size="14">%s  seed %s -> %s  %s</text>' % (
            y + 14, m["name"], m["original_seed"], m["refined_seed"],
            ("ADM fits better: " + m["adm_note"]) if m["adm_better"] else m["adm_note"]))
        rows.append('<g transform="translate(10,%d)">%s</g>' % (y + 22, body))
        C, _ = _adm_tables(m["adm_counts"])
        x0 = 10 + 30 * mono.shape[1] + 40
        for j, Cj in enumerate(C):
            n = Cj.sum()
            E = np.outer(Cj.sum(axis=1), Cj.sum(axis=0)) / n if n > 0 else np.ones((4, 4))
            tj = m["adm_test"][j]
            dep = tj["p"] < m["adm_alpha"] / max(len(C), 1) and bool(tj["cells"]) and max(abs(x[3]) for x in tj["cells"]) >= 4
            gx, gy = x0 + j * 52, y + 30
            for a in range(4):
                for b in range(4):
                    r = np.log2((Cj[a, b] + 1) / (E[a, b] + 1))
                    v = int(min(255, abs(r) * 200))
                    col = "rgb(255,%d,%d)" % (255 - v, 255 - v) if r > 0 else "rgb(%d,%d,255)" % (255 - v, 255 - v)
                    rows.append('<rect x="%d" y="%d" width="11" height="11" fill="%s"><title>%s%s obs %.0f exp %.0f</title></rect>'
                                % (gx + b * 11, gy + a * 11, col, "ACGT"[a], "ACGT"[b], Cj[a, b], E[a, b]))
            rows.append('<rect x="%d" y="%d" width="44" height="44" fill="none" stroke="%s" stroke-width="%d"/>'
                        % (gx, gy, "black" if dep else "#bbb", 3 if dep else 1))
            rows.append('<text x="%d" y="%d" font-family="Courier" font-size="10">%d-%d</text>' % (gx + 8, gy + 56, j + 1, j + 2))
        y += 140
    w = 1400
    return ('<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d"><rect width="100%%" height="100%%" '
            'fill="white"/>%s</svg>' % (w, y + 10, "".join(rows)))


def _adm_track(src, ext_seeds, loop, one, pwm_end, run, excess, cache, g_cut, length_cutoff, max_iterations,
               motif_z, min_fold, similarity_cutoff, sims, alpha, nth, log, svg, rescue=True, order="fold",
               leash=None, refine_loop="full", accept_fn=None):
    rng = np.random.default_rng(0)
    acache = {}

    def admc(seed):
        s = seed[:MAX_SEED]
        if s not in acache:
            acache[s] = src.adm_counts([s], one_per_read=one[0], threads=nth, outside=one[1])[0]
        return acache[s]

    def acons(seed):                         # consensus exactly as the PWM track, from the ADM's column counts
        r_ = _adm_columns(admc(seed))
        if r_ is None:
            return ""
        cons = _consensus(_expectation_matrix(r_, g_cut)).strip("N")
        return cons if len(cons) <= MAX_SEED else ""
    motifs, rejected, accepted, recs = [], [], [], []
    for idx, seed0 in enumerate(ext_seeds, start=1):          # refine every seed first (ADDED: as the PWM track)
        path, fail = [seed0], None
        if loop == "dedup":
            fail, new = pwm_end.get(seed0, ("no consensus", ""))
        else:                                   # the PWM track's loop, on the ADM's column counts
            current, hist, new, it = seed0, [], "", 0
            while it <= max_iterations:
                new = acons(current)
                if new and not _leash_ok(seed0, new, leash):
                    new = current
                new = _restrict(current, new, refine_loop)          # ADDED
                path.append(new)
                if it == max_iterations:
                    fail = "failed to converge"; break
                if (it > 0 or new) and (not new or excess(new) < excess(current) *
                                        float(length_cutoff) ** ((_iupac_ic(new) - _iupac_ic(current)) / 2)):
                    new = current; break
                if not new:
                    fail = "empty seed"; break
                if it > 0 and (new == current or new in hist):
                    break
                if it > 0:
                    hist.append(current)
                current = new
                it += 1
            if not fail and new:
                run([new])
                if accept_fn is not None:
                    acc_by, acc_fail, _, _ = accept_fn(new)
                    if acc_by is None:
                        fail = acc_fail
                elif cache[new[:MAX_SEED]][4] < motif_z:
                    fail = "not enriched"
                elif min_fold and cache[new[:MAX_SEED]][5] < min_fold:
                    fail = "low enrichment"
        recs.append((idx, seed0, path, fail, new))
    if order in ("z", "fold"):                                # best refined seed first
        col = 4 if order == "z" else 5

        def zkey(r_):
            s_ = r_[4][:MAX_SEED] if r_[4] else ""
            return -(float(cache[s_][col]) if (s_ and not r_[3] and s_ in cache) else float("-inf"))
        recs.sort(key=zkey)
    for idx, seed0, path, fail, new in recs:
        if fail or not new:
            rejected.append({"original_seed": seed0, "reason": fail or "no consensus", "iterations": path}); continue
        c = admc(new)
        if len(c["signal"]) < 1:
            rejected.append({"original_seed": seed0, "reason": "seed of one base", "iterations": path}); continue
        a = adm_from_counts(c["signal"], c["background"], lambda_=c["lambda"])
        aw = adm_from_counts(c["signal_wide"], c["background_wide"], lambda_=c["lambda"])
        rl = _adm_columns(c)
        mcounts = np.array([[float(v) for v in row] for row in (_trim(r_, len(new)) for r_ in _printed(rl["counts"]))])
        sim = [similarity_as_autoseed(motif_similarity(x, mcounts, gapped=6, only_gapped=True)["gapped"]) for x in accepted]
        rescued = None
        if any(v > similarity_cutoff for v in sim) and loop == "refine" and rescue:      # as the PWM track
            def _cnt(sd):
                r_ = _adm_columns(admc(sd))
                return np.array([[float(v) for v in row] for row in (_trim(rr, len(sd)) for rr in _printed(r_["counts"]))])

            def _sim(cn):
                return any(similarity_as_autoseed(motif_similarity(x, cn, gapped=6, only_gapped=True)["gapped"]) > similarity_cutoff
                           for x in accepted)

            def _enr(sd):
                run([sd])
                if accept_fn is not None:
                    return accept_fn(sd)[0] is not None
                return cache[sd[:MAX_SEED]][4] >= motif_z and not (min_fold and cache[sd[:MAX_SEED]][5] < min_fold)
            rescued = _rescue_jump(seed0, acons, _cnt, excess, _sim, _enr, length_cutoff, max_iterations,
                                   [m_["refined_seed"] for m_ in motifs])
            if rescued:
                new = rescued[0]
                path = path + ["rescue"] + rescued[1]["path"]
                c = admc(new)
                a = adm_from_counts(c["signal"], c["background"], lambda_=c["lambda"])
                aw = adm_from_counts(c["signal_wide"], c["background_wide"], lambda_=c["lambda"])
                mcounts = _cnt(new)
                sim = [0.0]
        if any(v > similarity_cutoff for v in sim):          # as the PWM track (own list of accepted ADMs)
            rejected.append({"original_seed": seed0, "reason": "similar", "iterations": path,
                             "similarity": max(sim)}); continue
        accepted.append(mcounts)
        test, better, note = _adm_test(c, int(sims), float(alpha), rng)
        motifs.append({"name": "refined_adm_%d_for_seed_%s.adm" % (idx, seed0), "index": idx, "original_seed": seed0,
                       "refined_seed": new, "adm": a, "adm_wide": aw, "column_counts": mcounts, "adm_counts": c, "adm_test": test, "adm_better": better,
                       "adm_note": note, "adm_alpha": float(alpha), "iterations": path,
                       "rescued": rescued[1] if rescued else None})
        log("ADM seed %s -> %s ACCEPTED (%s)" % (seed0, new, note))
    return {"adm_motifs": motifs, "adm_rejected": rejected,
            "adm_svg": adm_svg(motifs) if (svg and motifs) else None}


def _motif_names_cached(_c=[]):
    """ADDED: database size for the provenance stamp"""
    if not _c:
        from . import motif_names
        _c.append(len(motif_names()))
    return range(_c[0])


def _svg_stamp(svg, result):
    """ADDED: provenance comment at the top of a written .svg: package version, UTC date, the run's similarity
    settings and, per motif, its label, seed, site counts, fold and database match. XML comments are ignored by
    renderers, so the figure is unchanged."""
    import datetime
    from . import __version__
    s = (result.get("summary") or {}).get("settings") or {}
    out = ["motifscan (tss_motif) %s, written %sZ" % (__version__,
           datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M:%S"))]
    if s:
        out.append("     similarity: rule=%s cutoff=%s gapped=%s column_z=%s column_shift=%s column_cols=%s"
                   % (s.get("similarity_rule"), s.get("similarity_cutoff"), s.get("similarity_gapped"),
                      s.get("column_z"), s.get("column_shift"), s.get("column_cols")))
        out.append("     seeds: sort=%s top_n=%s count_threshold=%s z=%s extension=%s refine_loop=%s"
                   % (s.get("seed_sort"), s.get("top_n"), s.get("count_threshold"), s.get("z"),
                      s.get("conditional"), s.get("refine_loop")))
        out.append("     report_width=%s report_ic=%s match_width=%s database=%s motifs"
                   % (s.get("report_width"), s.get("report_ic"), s.get("match_width"), s.get("database_motifs")))
    for m in result.get("motifs", []):
        bm = m.get("best_match") or {}
        rc = m.get("refined_counts") or {}
        sig, bgc = rc.get("signal", 0), rc.get("background", 0)
        out.append("     %-5s %-16s sites %s/%s fold %s  match %s %s"
                   % (m.get("label", ""), m.get("refined_seed", ""), sig, bgc,
                      ("%.2f" % (sig / bgc)) if bgc else "na",
                      "NO MATCH" if bm.get("no_match") else bm.get("best", ""),
                      ("%.3f" % bm["score"]) if bm.get("score") is not None else ""))
    comment = "<!-- " + "\n".join(out).replace("--", "- -") + " -->\n"
    i, low = 0, svg.lower()                          # after the xml declaration and doctype, or the file starts
    if low.startswith("<?xml"):                      # with a comment before them, which is not valid XML
        i = svg.index("?>") + 2
        i += 1 if svg[i:i + 1] == "\n" else 0
    j = low.find("<!doctype", i)
    if j != -1:
        i = svg.index(">", j) + 1
        i += 1 if svg[i:i + 1] == "\n" else 0
    return svg[:i] + comment + svg[i:]


def write_results(result, prefix):
    """ADDED: write an autoseed result: prefix_pwm.svg, prefix_adm.svg, one .pfm per PWM motif and one .adm per
    ADM motif (names as motif["name"], prefixed by the family label when there is one, so the files, the table
    and the figure agree), prefix_summary.tsv with family, variant, label, site counts, fold, the matched
    database entry and its motif class (entries the column statistic cannot tell apart once a stringency
    difference is removed: ELK1, ERG, ETV1 and the other class I ETS factors share one, SPI1 has its own), and
    the
    list of files written."""
    import os as _os
    files = []

    def w(path, text):
        with open(path, "w") as f:
            f.write(text)
        files.append(path)
    d = _os.path.dirname(prefix)
    if d:
        _os.makedirs(d, exist_ok=True)
    if result.get("merged_svg"):
        w(prefix + "_pwm.svg", _svg_stamp(result["merged_svg"], result))
    if result.get("adm_svg"):
        w(prefix + "_adm.svg", _svg_stamp(result["adm_svg"], result))
    if result.get("motifs"):                             # ADDED: the HTML report
        from .report import html_report
        w(prefix + "_report.html", html_report(result, title=_os.path.basename(prefix) or "autoseed"))
    lines = ["type\tlabel\tfamily\tvariant\tname\toriginal_seed\trefined_seed\tsites_signal\t"
             "sites_background\tfold\tbest_match\tmotif_class\tsimilarity\tadm_better\tnote"]
    for m in result.get("motifs", []):
        nm = m["name"] if not m.get("label") else "%s_%s" % (m["label"], m["name"])   # ADDED: label in the name
        w("%s_%s" % (prefix, nm), "".join("\t".join("%.0f" % v for v in row) + "\n" for row in m["counts"]))
        pf = (result.get("pfme") or {}).get(m["name"])    # ADDED: the same matrix with its uncertainty
        if pf:
            w("%s_%s" % (prefix, nm[:-4] + ".pfme" if nm.endswith(".pfm") else nm + ".pfme"), pf)
        bm = m.get("best_match") or {}
        rc = m.get("refined_counts") or {}
        sig, bgc = rc.get("signal", 0), rc.get("background", 0)
        fold = m.get("fold")                                # FIX: was sig / bgc, which is not an enrichment
        if fold is None:                                    # the two sets differ in size, so the site counts
            sp, bp = rc.get("signal_percent"), rc.get("background_percent")   # have different denominators
            fold = (sp / bp) if (sp is not None and bp) else float("nan")
        lines.append("PWM\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t\t" % (
                     m.get("label", ""), m.get("family", ""), m.get("variant", ""), nm,
                     m["original_seed"], m["refined_seed"], sig, bgc,
                     "%.2f" % fold if fold == fold else "",
                     "NO MATCH" if bm.get("no_match") else bm.get("best", ""),
                     "" if bm.get("no_match") else bm.get("class", ""),   # ADDED: class of the matched entry
                     "%.3f" % bm["score"] if bm.get("score") is not None else ""))
    from .generate import write_adm
    for m in result.get("adm_motifs", []):
        path = "%s_%s" % (prefix, m["name"])
        write_adm(path, m["adm"]); files.append(path)
        lines.append("ADM\t\t\t\t%s\t%s\t%s\t\t\t\t\t\t\t%s\t%s"      # 15 fields, as the header
                     % (m["name"], m["original_seed"], m["refined_seed"],
                        m["adm_better"], m["adm_note"]))
    w(prefix + "_summary.tsv", "\n".join(lines) + "\n")
    return files




def _autoseed_dinuc_background(call):
    """ADDED: autoseed(background="dinucleotide_shuffle"): the signal reads, each dinucleotide-shuffled on its own
    (attribution._dinuc_shuffle), written to a temporary file that is the background; removed afterwards."""
    import random
    import tempfile
    from . import get_soft_mask
    from .generate import read_sequences
    from .attribution import _dinuc_shuffle
    if _genomic(**{k: call[k] for k in ("signal_regions", "background_regions", "exclude", "background_exclude",
                                        "summit")}):
        raise ValueError('background="dinucleotide_shuffle" needs a sequence file as signal, not regions')
    rng = random.Random(call["shuffle_seed"])
    soft = get_soft_mask()
    fd, path = tempfile.mkstemp(suffix=".seq")
    try:
        with os.fdopen(fd, "w") as fh:
            for s in read_sequences(call["signal"]):
                fh.write(_dinuc_shuffle(s if soft else s.upper(), rng) + "\n")   # lower case = bases unless soft mask
        return autoseed(**dict(call, background=path))
    finally:
        os.remove(path)


def _autoseed_markov_background(call):
    """ADDED: autoseed(background="markov"): an order-`markov_order` Markov chain (generate.markov_fit, both
    strands) fitted on the signal reads, sampled to as many reads as the signal with its length distribution
    (generate.generate_sequences, background only), written to a temporary file that is the background; removed
    afterwards."""
    import tempfile
    import warnings
    from . import get_soft_mask
    from .generate import read_sequences, encode, markov_fit, generate_sequences
    if _genomic(**{k: call[k] for k in ("signal_regions", "background_regions", "exclude", "background_exclude",
                                        "summit")}):
        raise ValueError('background="markov" needs a sequence file as signal, not regions')
    m = int(call["markov_order"])
    if not 1 <= m <= 5:
        raise ValueError("markov_order must be within 1..5")
    if m > 3:
        warnings.warn("markov_order > 3: an order-m chain reproduces all (m+1)-mers, so short motif cores "
                      "(e.g. 6-mers at order 5) become part of the background and can be lost")
    seqs = read_sequences(call["signal"])
    if get_soft_mask():                                    # lower case = N with soft masking, as elsewhere
        seqs = [s.translate(_SOFT_TO_N) for s in seqs]
    codes = encode(seqs)
    pi, T = markov_fit(codes, m)
    lengths = np.array([len(c) for c in codes])
    model = {"pi": pi, "T": T, "lengths": lengths, "probs": []}
    # the sampler holds (length + 1) x chunk x 4^m floats: keep that near 4e7 (~320 MB)
    chunk = min(2000, max(1, int(4e7 // (4 ** m * (int(lengths.max()) + 1)))))
    g = generate_sequences(model, len(codes), seed=call["shuffle_seed"], with_motifs=False, chunk=chunk)
    fd, path = tempfile.mkstemp(suffix=".seq")
    try:
        with os.fdopen(fd, "w") as fh:
            for s in g["sequences"]:
                fh.write(s + "\n")
        return autoseed(**dict(call, background=path))
    finally:
        os.remove(path)


_SOFT_TO_N = str.maketrans("acgtn", "NNNNN")

# ADDED: orientation of the final motifs (orient=True)
_RC_IUPAC = str.maketrans("ACGTRYSWKMBDHVNn", "TGCAYRSWMKVHDBNn")
_RC_PAIR = np.array([4 * (3 - (p % 4)) + (3 - p // 4) for p in range(16)])   # pair xy -> comp(y) comp(x)


def _flip_wanted(counts, bm=None):
    """canonical (Jolma) orientation, as spacek40's Seed_from_count_PWM: the best-matching characteristic TF-class
    6-mer (predict_tf) on the bottom strand -> True; palindromic (both) -> the strand of the alignment to the best
    database match (best_motif), if there is one; top -> False. A near-palindromic matrix whose best 6-mer is on the
    bottom strand of both the matrix and its reverse complement counts as palindromic (else orienting twice would
    flip it back)."""
    st = predict_tf(counts)["strand"]
    if st == "bottom" and predict_tf(np.asarray(counts)[::-1, ::-1])["strand"] == "bottom":
        st = "both"
    if st == "bottom":
        return True
    if st == "both" and bm and (bm.get("alignment") or {}).get("strand") == "-":
        return True
    return False


def _flip_pair_counts(x):
    """adjacent-dinucleotide counts (pairs x 16) of the reverse complement: pairs reversed, xy -> comp(y) comp(x)"""
    x = np.asarray(x)
    return x[::-1][:, _RC_PAIR].copy()


def _orient_palindromic_motifs(motifs, signal, background, reg_s, reg_b, best_match, nth, svg, B=50):
    """ADDED (orient_palindromes=True): see orient.py. Replaces counts and wide_counts of a palindromic-seed motif
    by the oriented matrix when the data support it. Returns the summary dict."""
    from . import orient as _o
    from .bestmatch import best_motif
    cand = []
    for m in motifs:
        sd = m["refined_seed"]
        if not _o.is_self_rc(sd):
            continue
        la, ra = m.get("reported_flanks") or (0, 0)
        wn = np.asarray(m["wide_counts"]).shape[1] - len(sd)
        if np.asarray(m["counts"]).shape[1] != len(sd) - int(la) + int(ra) or wn < 0 or wn % 2:
            m["orientation"] = {"decision": "untested", "reason": "matrix columns do not match seed and reported flanks"}
            continue                                         # e.g. merged motifs: no safe column mapping
        cand.append(m)
    if not cand:
        return {"tested": 0, "oriented": 0}
    fl = 3
    for m in cand:
        la, ra = m.get("reported_flanks") or (0, 0)
        fw = (np.asarray(m["wide_counts"]).shape[1] - len(m["refined_seed"])) / 2.0
        fl = max(fl, -int(la), int(ra), int(math.ceil(fw)))
    seeds = sorted({m["refined_seed"] for m in cand})
    ok = [sd for sd in seeds if len(sd) + 2 * fl <= 32]
    res = dict(zip(ok, _o.orient_seeds(ok, signal, background, flank=fl, B=B, reg_signal=reg_s,
                                       reg_background=reg_b))) if ok else {}
    n_or = 0
    for m in cand:
        r = res.get(m["refined_seed"])
        if r is None:
            m["orientation"] = {"decision": "untested", "reason": "seed + flanks longer than 32 bases"}
            continue
        info = {k: r.get(k) for k in ("stat", "bic_threshold", "p", "p_lower_bound", "windows", "n", "pi_bg",
                                      "flank", "lambda", "arrangement", "reason")}
        info["decision"] = "palindromic"
        m["orientation"] = info
        if not r["oriented"]:
            continue
        th = np.asarray(r["theta"])
        ic = (th * np.log2(4.0 * th)).sum(1)
        h = th.shape[0] // 2
        if ic[:h].sum() < ic[-h:].sum():                     # deterministic strand: the more informative half first
            th = th[::-1, ::-1]
        la, ra = m.get("reported_flanks") or (0, 0)
        c = np.asarray(m["counts"], float)
        wc = np.asarray(m["wide_counts"], float)
        a = fl + int(la)
        fw = (wc.shape[1] - len(m["refined_seed"])) // 2
        aw = fl - fw
        m["palindromic_counts"], m["palindromic_wide_counts"] = m["counts"], m["wide_counts"]
        m["counts"] = th[a:a + c.shape[1]].T * c.sum(0)[None, :]
        m["wide_counts"] = th[aw:aw + wc.shape[1]].T * wc.sum(0)[None, :]
        m["tf"] = predict_tf(m["counts"])
        if m.get("svg") is not None:
            m["svg"] = svg_logo(m["counts"])
        if m.get("best_match") is not None:
            opts = dict(gapped=8) if best_match is True else dict(best_match)
            bm = best_motif(m["counts"], threads=nth, name=m["name"], **opts)
            m["best_match"]["alignment"] = bm.get("alignment")
            m["alignment_svg"] = bm.get("svg")
        info["decision"] = "oriented"
        n_or += 1
    return {"tested": len(cand), "oriented": n_or, "flank": fl, "bootstrap": B}


def _orient_motifs(motifs, adm_res, best_match, nth, svg):
    """reverse-complements the motifs _flip_wanted picks: matrices, seed, reported flanks, TF arrow, logo and the
    alignment to the best database match (best_motif again on the flipped matrix; the match itself does not
    depend on the strand). ADM motifs: the column counts decide (no database match); the dinucleotide counts
    are flipped and the ADMs recomputed (P(next | previous) has a direction)."""
    from .bestmatch import best_motif
    for m in motifs:
        flip = _flip_wanted(m["counts"], m.get("best_match"))
        m["orientation_flipped"] = flip
        if not flip:
            continue
        m["counts"] = np.asarray(m["counts"])[::-1, ::-1].copy()
        m["wide_counts"] = np.asarray(m["wide_counts"])[::-1, ::-1].copy()
        m["refined_seed"] = m["refined_seed"].translate(_RC_IUPAC)[::-1]
        lf, rf = m.get("reported_flanks") or (0, 0)
        m["reported_flanks"] = (-rf, -lf)                   # stored as (-left, right): left and right swap
        m["tf"] = predict_tf(m["counts"])
        if m.get("svg") is not None:
            m["svg"] = svg_logo(m["counts"])
        if m.get("best_match") is not None:
            opts = dict(gapped=8) if best_match is True else dict(best_match)
            bm = best_motif(m["counts"], threads=nth, name=m["name"], **opts)
            m["best_match"]["alignment"] = bm.get("alignment")
            m["alignment_svg"] = bm.get("svg")
    if adm_res is None:
        return
    for m in adm_res["adm_motifs"]:
        flip = _flip_wanted(m["column_counts"])
        m["orientation_flipped"] = flip
        if not flip:
            continue
        c = dict(m["adm_counts"])                           # a copy: the original is shared with a cache
        for k in ("signal", "background", "signal_wide", "background_wide"):
            c[k] = _flip_pair_counts(c[k])
        m["adm_counts"] = c
        m["adm"] = adm_from_counts(c["signal"], c["background"], lambda_=c["lambda"])
        m["adm_wide"] = adm_from_counts(c["signal_wide"], c["background_wide"], lambda_=c["lambda"])
        m["column_counts"] = np.asarray(m["column_counts"])[::-1, ::-1].copy()
        m["refined_seed"] = m["refined_seed"].translate(_RC_IUPAC)[::-1]
    if svg and adm_res.get("adm_svg") is not None:
        adm_res["adm_svg"] = adm_svg(adm_res["adm_motifs"])



def _tandem_tracts(s, periods):
    """ADDED: maximal tandem tracts in one read, as (start, end, period), for each period in `periods`.
    A tract is a stretch where the `period`-base unit at its start repeats without a mismatch."""
    out = []
    n = len(s)
    for p in periods:
        p = int(p)
        if p < 1 or p > n:
            continue
        i = 0
        while i + p <= n:
            j = i
            while j + p < n and s[j:j + p] == s[j + p:j + 2 * p]:
                j += p
            if j > i:
                out.append((i, j + p, p))
                i = j + p
            else:
                i += 1
    return out


def _mask_microsatellites(s, periods, min_repeat_length):
    """ADDED: the tandem tracts of `s` whose redundant length (the bases beyond the first copy,
    end - start - period) reaches min_repeat_length, replaced by N. One copy of the unit is always free, so
    the threshold means the same amount of repeated sequence at every period: a (GT)n tract and a poly-A run
    are cut at the same number of redundant bases. A long tract inflates the count of its own k-mers by
    roughly its length, which no Markov background of any order removes, because a chain cannot reproduce
    long runs."""
    tr = [(a, b) for a, b, p in _tandem_tracts(s, periods) if (b - a) - p >= min_repeat_length]
    if not tr:
        return s
    out = list(s)
    for a, b in tr:
        out[a:b] = "N" * (b - a)
    return "".join(out)


def _autoseed_suppress_microsatellites(call):
    """ADDED: autoseed(suppress_microsatellites=periods): tandem tracts masked as N in the signal reads (and
    in the background reads when the background is a sequence file, so both sides lose the same sequence),
    then the run proceeds on the masked reads. This happens before any background is derived from the signal,
    so a Markov chain is fitted to masked composition."""
    import tempfile
    import warnings
    from . import get_soft_mask
    from .generate import read_sequences
    if _genomic(**{k: call[k] for k in ("signal_regions", "background_regions", "exclude", "background_exclude",
                                        "summit")}):
        warnings.warn("suppress_microsatellites needs reads, not regions: masking skipped for this run")
        return autoseed(**dict(call, suppress_microsatellites=False))   # a region run is not broken by the default
    periods = call["suppress_microsatellites"]
    if periods is True:
        periods = (1, 2, 3, 4)
    periods = tuple(sorted({int(p) for p in periods}))
    if not periods or min(periods) < 1:
        raise ValueError("suppress_microsatellites must be False or periods >= 1, e.g. (1, 2, 3, 4)")
    minrep = int(call["min_repeat_length"])
    if minrep < 1:
        raise ValueError("min_repeat_length must be at least 1 (redundant bases beyond the first copy)")
    soft = get_soft_mask()
    bg = call["background"]
    bg_is_file = (isinstance(bg, (str, os.PathLike))                 # Path as well as str: masking both
                  and str(bg) not in ("markov", "markov_ladder", "dinucleotide_shuffle"))
    tmp = []
    try:
        new = {}
        for key, src in (("signal", call["signal"]), ("background", bg if bg_is_file else None)):
            if src is None:
                continue
            fd, path = tempfile.mkstemp(suffix=".seq")
            tmp.append(path)
            with os.fdopen(fd, "w") as fh:
                for s in read_sequences(src):
                    fh.write(_mask_microsatellites(s if soft else s.upper(), periods, minrep) + "\n")
            new[key] = path
        return autoseed(**dict(call, suppress_microsatellites=False, **new))
    finally:
        for path in tmp:
            os.remove(path)


def _core_run(counts, bits=0.5):
    """ADDED: the longest run of adjacent informative columns of a matrix (information content >= bits).
    This, not the total number of informative columns, is what an order-m Markov background can absorb: a
    chain reproduces every (m+1)-mer, so it reproduces one contiguous stretch of that length, but never the
    pairing of two stretches at a fixed spacing. CGCGnCGCG constrains 8 bases in two runs of 4, so order 4
    cannot explain it, while an ungapped 5-mer core is gone by order 4."""
    m = np.asarray(counts, float)
    s = np.maximum(m.sum(0), 1e-12)
    f = m / s
    ic = 2.0 + (f * np.log2(np.maximum(f, 1e-12))).sum(0)
    best = run = 0
    for on in ic >= bits:
        run = run + 1 if on else 0
        best = max(best, run)
    return int(best)


def _autoseed_markov_ladder(call):
    """ADDED: autoseed(background="markov_ladder"): one run per order in `markov_orders` against a Markov
    background of that order (background="markov"), then one merged result.

    An order-m chain reproduces every (m+1)-mer, so a motif that specifies w bases carries information beyond
    the background only while w > m + 1: its highest testable order is w - 2. Each motif of the most sensitive
    run is therefore kept when it is still found at order min(w - 2, max(markov_orders)), and never judged at
    an order that would have absorbed it. Motifs are clustered by autoseed's own similarity rule first, so a
    cluster is tested once rather than once per near-duplicate variant.

    Motifs carry ladder_order (the highest order the motif was found at) and tested_order; rejected entries
    carry reason "not enriched at order <m>". summary["background"] records the ladder."""
    orders = tuple(sorted({int(o) for o in call["markov_orders"]}))
    if not orders or min(orders) < 1 or max(orders) > 5:
        raise ValueError("markov_orders must be orders within 1..5, e.g. (2, 3, 4)")
    runs = {}
    for o in orders:
        runs[o] = autoseed(**dict(call, background="markov", markov_order=o))
    base = runs[orders[0]]                                  # the lowest order finds the most
    cut = call["similarity_cutoff"]
    gapped = call["similarity_gapped"]

    def same(a, b):
        return similarity_as_autoseed(motif_similarity(a, b, gapped=gapped,
                                                       only_gapped=True)["gapped"]) > cut

    clusters = []                                           # dedup before testing: [[motif, ...], ...]
    for m in base["motifs"]:
        for c in clusters:
            if same(c[0]["counts"], m["counts"]):
                c.append(m)
                break
        else:
            clusters.append([m])
    kept, rejected = [], list(base.get("rejected", []))
    for c in clusters:
        w = max(_core_run(m["counts"]) for m in c)       # longest informative run in the cluster
        test = min(max(w - 2, orders[0]), orders[-1])       # never judge a motif past what its width allows
        test = max(o for o in orders if o <= test)
        found = [o for o in orders if any(any(same(m["counts"], x["counts"]) for x in runs[o]["motifs"])
                                          for m in c)]
        for m in c:
            m["ladder_order"] = max(found) if found else None
            m["tested_order"] = test
        if test in found:
            kept.extend(c)
        else:
            for m in c:
                rejected.append({"original_seed": m["refined_seed"],
                                 "reason": "not enriched at order %d" % test})
    out = dict(base)
    out["motifs"] = kept
    out["rejected"] = rejected
    out["ladder"] = {o: len(runs[o]["motifs"]) for o in orders}
    # FIX: everything derived from the motif list must describe the kept motifs, not the lowest run's
    keep_names = {m["name"] for m in kept}
    if base.get("pfme") is not None:
        out["pfme"] = {n: v for n, v in base["pfme"].items() if n in keep_names}
    if call["svg"]:
        out["merged_svg"] = merged_svg(kept) if kept else None
    summary = dict(base.get("summary", {}))
    summary["motifs"] = len(kept)
    summary["rejected"] = len(rejected)
    if "families" in summary:
        summary["families"] = len({m.get("family") for m in kept if m.get("family")})
    summary["background"] = {"markov_ladder": list(orders),
                             "motifs_per_order": {o: len(runs[o]["motifs"]) for o in orders},
                             "kept": len(kept), "clusters": len(clusters)}
    out["summary"] = summary
    return out



# ADDED: argument checks at the autoseed boundary (see _validate.py). Called once per call, before any work.
_BOOL_ARGS = ("background_correction", "svg", "legacy", "verbose", "adm", "adm_one_per_read", "rescue_jumps",
              "fast", "pfme", "match_columns", "column_normalise", "orient", "orient_palindromes")   # match_width: see below
_INT_ARGS = ("min_k", "max_k", "top_n", "max_extension", "mismatches", "max_iterations", "pad", "adm_sims",
             "adm_outside", "known_top", "similarity_gapped", "column_cols", "shuffle_seed", "markov_order",
             "min_repeat_length")
_NUMBER_ARGS = ("length_cutoff", "similarity_cutoff", "z", "prior", "refine_g", "motif_z",
                "min_similarity", "local_prior", "adm_alpha", "known_frac",
                "column_z", "column_shift", "report_ic")
_OPTIONAL_NUMBER_ARGS = ("min_fold", "similarity_prefilter")      # None switches these off


def _validate_autoseed_args(call):
    """ADDED: refuse arguments that used to change the result instead of raising - "False" read as true,
    True read as 1, 2.5 truncated to 2, NaN compared false against every threshold, and an unknown option
    string selecting the other branch. Options that are not plain values (prominence="sort", shoulder=3,
    known=[...], best_match={...}, count_threshold="auto") keep their own checks further down."""
    from ._validate import as_bool, as_int, as_number, one_of
    for k in _BOOL_ARGS:
        as_bool(call[k], k)
    for k in _INT_ARGS:
        as_int(call[k], k)
    as_int(call["threads"], "threads", allow=(None,))
    for k in _NUMBER_ARGS:
        as_number(call[k], k)
    for k in _OPTIONAL_NUMBER_ARGS:
        as_number(call[k], k, allow=(None,))
    if not isinstance(call["match_width"], (bool, np.bool_)):      # True, False, or a numeric width floor
        as_number(call["match_width"], "match_width")
    one_of(call["report_width"], "report_width", ("ic", "seed"))      # only "ic" was ever tested for
    one_of(call["non_acgt"], "non_acgt", ("split", "skip"))


def autoseed(signal, background, min_k=5, max_k=8, top_n=100, max_extension=4, count_threshold="auto",
             length_cutoff=0.35, mismatches=1, similarity_cutoff=0.20, existing=None, background_correction=True,
             conditional="shard", z=4.0, prior=20.0, max_iterations=20, svg=True, non_acgt="split",
             signal_regions=None, background_regions=None, exclude=None, background_exclude=None, pad=0,
             summit=None, threads=None, legacy=False, verbose=False, seed_sort=None,
             refine="expectation", refine_g=16.27, motif_z=4.0, min_fold=1.2, best_match=True,
             min_similarity=0.1, dinucleotide_correction=None, dinucleotide_table=None, local_prior=200.0,
             adm=True, adm_loop="refine", adm_one_per_read=False, adm_sims=200, adm_alpha=0.01, adm_outside=0,
             rescue_jumps=True, accept_order="fold", leash=None, refine_loop="single", shard_opts=None,
             known=False, known_frac=0.85, known_top=50, mode="denovo", length_rule=None,
             similarity_gapped=6, similarity_prefilter=0.3, similarity_rule="columns",
             prominence=True, shoulder=False, fast=False, pfme=False,
             column_z=4.0, column_shift=0.15, column_cols=1, report_width="ic", report_ic=0.40,
             match_width=True, match_columns=True, column_normalise=True, shuffle_seed=0, markov_order=2,
             markov_orders=(2, 3, 4), suppress_microsatellites=(1, 2, 3, 4), min_repeat_length=6,
             orient=True, orient_palindromes=True, seed_min_z="auto", exact_z="auto"):
    """De novo motifs, as autoseed_v2.2.py `bg signal min_k max_k top_n max_extension count_threshold
    length_cutoff mismatches similarity_cutoff`, in memory.

    1. find_seeds: local-maximum k-mers (min_k..max_k), top_n by excess (seed_sort="excess", the default:
       signal - scaled background; favours enriched over abundant) or by signal count (seed_sort="signal", as
       autoseed; the default with legacy=True). count_threshold="auto" (default) scales the minimum k-mer count
       with the size of the signal set (one per 40 kb, 5..100; 100 with legacy=True);
    2. extend_seeds: each seed extended by up to max_extension bases (flanks or gap filling);
       conditional="shard" (default; not with legacy=True): one-pass local maximum on the graph of k-mers that
       contain the seed, score = smoothed excess (signal - lambda x background, lambda = the seeds' scale) - seed
       excess / 4^added bases (the share a non-informative position would keep); an extension must exceed the
       seed by z x Poisson sd; the best-scoring local maximum is kept. True: incremental-excess rule; False:
       seedextender's rule (the most-signal local maximum; used with legacy=True);
    length_rule how k-mers of different length are compared when seeds are found (see find_seeds): "shard"
                (default; "ratio" with legacy=True), "ratio", or "both" - the two passes merged, so the
                high-count short seeds of the ratio rule are kept and the long, low-count seeds the shard rule
                finds are added. CHANGED default (was "ratio"): the shard rule does not over-extend seeds; its
                noise for a longer k-mer against its shorter neighbour is the binomial thinning of the shorter
                k-mer's sites, f(1-f)(signal + lambda^2 background) with f = 4^-(added bases).
    seed_min_z  (ADDED) seeds whose excess is below seed_min_z noise sd, excess / sqrt(signal + lambda^2
                background), are dropped before the top_n cut, so that abundant short k-mers whose excess is
                sampling noise cannot fill the top_n and push out a real, longer seed. "auto" (default) is 5.0
                with length_rule="shard" and no filter otherwise (with the ratio rule the filter was found to
                remove seeds that the rule relies on); None switches it off; a number sets it.
    exact_z     (ADDED) exact-pattern (mismatches=0) fallback acceptance threshold using sequence-level
                variance (sum_t (X_t - r L_t)^2 floored at Poisson counts). Sharp, specific motifs such as
                AP-1 (TGACTCA) or CRE (TGACGTCA) can fail the mismatches=1 PWM enrichment test because their
                single-mismatch neighbours are unenriched and swamp the exact site; when exact_z is set, a
                seed failing the mismatches=1 test is still accepted if its exact-pattern sequence-level z >=
                exact_z (and fold >= min_fold), tagged accepted_by="exact" and tier="copper" (with the
                replicate halves result kept in tier_halves). "auto" (default) is 6.0 with length_rule="shard"
                and None otherwise; None switches it off; a number sets it.
    mode        "denovo" (default): discovery only; "known": no discovery, only the enrichment of known
                motifs on these same sequences; "both": discovery, then the known table with the de novo
                motif that matches each known one (giving `known=` sets mode to "both" by itself).
    known       True = the whole database, or motif names / indices, or your own matrices or a file of them
                (see known_motifs); known_frac is the match cutoff, known_top the number reported.

    similarity_gapped (6, as motifsimilarity gapped 6): the gapped k-mer length of the duplicate filter -
       two halves of half that many bases, with every gap. 8 separates a long motif from a short one sharing a
       stretch far better, and costs about 20x more per pair, which the prefilter below largely pays for.
    report_width "ic" (default from v1.6.0): the reported matrix runs on from the refined seed into the
       flanking columns build_motifs already counts (5 each side) while they carry at least `report_ic` bits
       against the background flank composition (0.40) and differ from it by a G test above refine_g, so a
       motif wider than its seed is reported at its real width - a couple of bases, not the whole flank, since
       the bits do not grow with the number of sites. motif["reported_flanks"] gives the bases added each side.
    similarity_rule "columns" (default from v1.6.0): a candidate is the same motif as an accepted one unless
       `column_cols` aligned
       columns differ by at least `column_z` standard errors (multinomial, from both column counts) AND at
       least `column_shift` in base frequency - noise-free by construction, and it keeps motifs that differ at
       a few bases (ETS class I against class II) which the cosine merges. The variants it keeps are grouped
       into families (see below), so the top-level list stays as short as the cosine's. "gapped": the previous
       rule, a duplicate when the gapped k-mer cosine exceeds similarity_cutoff.
    similarity_prefilter (0.3; None = off): pairs are first scored with bestmotif's Align_pwm (normalised by
       the two self-scores), 0.002 ms a pair against 3.5 ms for gapped 6, and only pairs at or above this
       score get the gapped score; the rest count as not similar. Calibrated on 899 within-dataset pairs of 85
       motifs: every pair the gapped score called similar scored at least 0.553, so 0.3 keeps a wide margin
       and skipped about 78% of the pairs.

    3. refinement: PWM from all sites within `mismatches` of the seed (build_motifs) -> IUPAC consensus
       (8-20 bits) -> new seed, until the seed repeats (at most max_iterations + 1 rounds);
       refine_loop="single" (default; not with legacy=True): the extended seed is kept (one PWM build, no
       seed change, so no jumps between binding modes; rescue_jumps is not needed); "full": the loop above;
       "augment": the single build for every seed, then the loop only for the seeds it gave no motif for, so a
       seed that converged on its own keeps its unmoved, more specific model and jumps are possible only for
       the rest; "union": the loop for every seed as well, so one seed can yield two models (an unmoved one and
       a refined one) and the similarity filter decides - the only setting that reaches a motif whose seed must
       move to another local maximum, such as CTCF, at the cost of more jumps and roughly twice the refinement
       time;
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
    Every accepted motif carries "family" (1, 2, ...), "variant" ("a", "b", ...) and "label" ("1a"): motifs
    that the gapped duplicate filter would have merged form one family, so with similarity_rule="columns" the
    variants it keeps are labelled rather than lost, and summary["families"] counts the families. Families are
    numbered in acceptance order and the variants within one are ordered by database match, so "a" is the
    family's own model and the letters after it are the variants that differ from it at a few bases.

    match_columns (ADDED, default True): among the database entries within 2 per cent of the best cosine score,
        report the one that differs from the motif in the fewest columns by the column statistic, which
        separates near-ties the cosine cannot; the count is kept as best_match["differing_columns"]. The margin
        is deliberately tight: at 10 per cent the column count starts trading a clearly better match for a
        marginally cleaner one.
    column_normalise (ADDED, default True): fit and remove one sharpening exponent per pair before the column
        test, so the same motif measured at a different selection stringency - sharper, higher information
        content, same preference - is not called different. Affects deduplication, family grouping and
        identification.
    match_width (ADDED, default True): report the best database entry whose informative width fits the query -
        a query with one informative block takes the best single-block (monomer) entry, so a CAP-SELEX dimer
        whose matching half scores a fraction higher is not reported as the match; the unconstrained best is
        kept as best_match["best_any"]/["score_any"]. False = the best entry by score, as before.
    best_match: each accepted motif is matched to the motif database (best_motif; True = gapped 8, or a
       dict of best_motif options, False = off): motif["best_match"], motif["alignment_svg"]; the merged SVG
       shows the best match under each motif's table (not with legacy=True); similarity below
       min_similarity (default 0.1) is shown as "NO MATCH" (best_match["no_match"]; the best hit is kept).
       refine="autoseed": consensus from the printed matrix against 25 % per base, as autoseed_v2.2.py;
    4. the seed-width motif (5 flank columns removed each side) is kept unless its gapped 6-mer similarity
       to an accepted motif (or to one of `existing` count matrices) exceeds similarity_cutoff.
       accept_order="fold" (default; not with legacy=True): every seed is refined first and the motifs are then
       accepted in order of the refined seed's enrichment (signal sites / expected), so the similarity filter
       keeps the most specific representative of each binding mode, and common modes do not absorb rarer ones;
       "z": by enrichment z (favours abundant motifs); "seed": in seed order (autoseed: by signal count).
       leash (default None = off; not with legacy=True): a refinement step is accepted only if the original seed
       lies within the new seed (either strand) with at most `leash` of its single bases changed or made
       degenerate (else refinement stops at the current seed). Prevents jumps, but also blocks real changes
       (Sahu et al.: leash=1 lost the E-box and ELF2 and did not keep NRF1; see docs/GUIDE.md).
       rescue_jumps (default True; refine="expectation"): a seed that was distinct at the start but whose
       refinement ended similar to an accepted motif (a jump, often to a more common motif) is refined again;
       a step that makes it similar has its extension side (left / right) forbidden and is redone from the
       current seed; the result is kept if it is distinct and passes the enrichment tests (motif["rescued"]:
       path and forbidden side). Not for seeds lying within an accepted motif's seed (either strand), which
       are duplicates from the start. Same in the ADM track.

    5. ADM track (adm=True; not with legacy=True), separate from the PWM track so neither removes the other's
       motifs: adjacent dinucleotide models (ADMs, spacek40 -dinuc counting: MotifSource.adm_counts; background
       corrected as Generate_background_corrected_ADM with the data's lambda). adm_outside: mismatches allowed
       outside the counted pair (0 = multinomial 2, default; 1 = multinomial 3: more sites, but diluted by weak
       and random matches: a planted coupling fell from 45 to 5 sd and real-data ADMs matched the database less).
       adm_loop="refine" (default): the PWM track's refinement loop (step 3, same consensus rule, excess rule,
       iterations, enrichment tests and similarity rule), run on the ADM's column counts (dinucleotide pairs
       counted over the site and 5 flank bases each side, so the seed can grow as in the PWM track) instead of
       the PWM's, with its own list of accepted ADMs; "dedup": the PWM track's final seed (also when its PWM was
       rejected as similar), then the similarity rule among ADMs. motif["adm"]: the seed-width ADM (spacek40
       format); motif["adm_wide"]: with the flanks. Each ADM is tested against independence (= the PWM) at each
       adjacent pair: G of the corrected 4 x 4 table vs the product of its margins, null from adm_sims parametric
       bootstrap draws of signal and background counts (sampling error of both; beyond the draws, a scaled
       chi-square fitted to them); a pair is dependent if p < adm_alpha / pairs and one dinucleotide deviates
       by >= 4 sd (sd from signal and scaled background counts; guards against sites counted twice, e.g. a
       palindromic site on both strands, which the bootstrap does not model); motif["adm_better"] only if 1..max(1, pairs // 3) pairs are dependent and in each the
       two most deviating dinucleotides carry at least half of G (specific nucleotides; a small deviation in
       many pairs or cells is taken as noise). Results: adm_motifs (list: name, original_seed, refined_seed, adm
       {"mono", "trans"}, adm_counts, adm_test, adm_better, adm_note), adm_rejected, adm_svg.
    Returns dict: motifs (list of dicts: name, index, original_seed, refined_seed, counts (seed-width matrix,
    rows A C G T), wide_counts (with flanks), tf (predict_tf), original_counts / refined_counts (matched sites
    and %), iterations (seed path), svg), rejected (list: original_seed, reason), merged_svg, seeds
    (find_seeds result), extensions (extend_seeds best), summary. legacy=True: as the programs (see module doc).
    background="dinucleotide_shuffle" (ADDED): no background file; each signal read is dinucleotide-shuffled on
    its own (exact counts, Altschul & Erickson 1985; first and last base kept; non-ACGT or soft-masked
    characters stay in place and each contiguous ACGT stretch is dinucleotide-shuffled independently) and the
    shuffled reads are the background. Signal must be a sequence file (no regions); shuffle_seed sets the shuffle.
    background="markov" (ADDED): no background file; an order-`markov_order` (1..5, default 2) Markov chain is
    fitted on the signal reads (both strands) and sampled to as many reads as the signal, with its length
    distribution; the sampled reads are the background. Signal must be a sequence file (no regions);
    shuffle_seed sets the sampling. Note: going above order 3 risks losing sensitivity - an order-m chain
    reproduces every (m+1)-mer, so short motif cores (6-mers at order 5) are absorbed into the background.
    background="markov_ladder" (ADDED): no background file; one run per order in `markov_orders`
    (default (2, 3, 4)) against a Markov background of that order, merged into one result. Motifs are
    clustered by the similarity rule first, then a cluster is kept when it is still found at order
    min(w - 2, max(markov_orders)), where w is its longest run of informative columns: an order-m chain
    reproduces every (m+1)-mer, so a motif is only testable while w > m + 1. This keeps short cores a
    high order
    would absorb (GC boxes) and drops wide motifs that a higher order explains. Motifs carry
    ladder_order and tested_order; the result carries ladder (motifs found per order).
    suppress_microsatellites (ADDED): periods of tandem repeat to mask as N in the reads before
    anything else, default (1, 2, 3, 4); False turns it off. A tract is masked when its redundant
    length (bases beyond the first copy) reaches `min_repeat_length` (default 6), which is the same
    amount of repeated sequence at every period. Long tracts inflate their own k-mer counts and no
    Markov order removes them, because a chain cannot reproduce long runs. A sequence-file background is
    masked too. Masking needs reads: with signal_regions the run warns and goes on unmasked.
    orient (ADDED, default True; not with legacy=True): at the very end (after prominence, shoulders, the half
    runs and families, which can depend on the strand of a seed), every motif is put in the canonical (Jolma)
    orientation of spacek40's Seed_from_count_PWM: reverse-complemented when the best-matching characteristic
    TF-class 6-mer (predict_tf) lies on its bottom strand; when that 6-mer is palindromic, when the alignment
    to the best database match is on the minus strand. Counts, wide counts, refined seed, reported flanks, TF
    arrow, logo and the alignment are flipped together; original_seed and the name keep the seed as found.
    ADM motifs follow their column counts (no database fallback). motif["orientation_flipped"] says which.

    orient_palindromes (ADDED, default True; not with legacy=True): a motif whose refined seed is its own reverse
    complement (A, C, G, T and n only) has a matrix that is forced to be palindromic, because the site orientation
    is latent. After everything else, and before `orient`, one C pass over the signal and the background
    (tss_pattern_scan) collects the windows (seed +- flank) of all such seeds, and a palindromic and an oriented
    model are fitted (EM, the background as a fixed mixture component; see orient.py). The matrix is replaced by
    the oriented one only if a bootstrap from the palindromic fit gives p < 0.05 AND 2 x the log-likelihood gain
    exceeds the BIC penalty; the palindromic matrices are then kept in motif["palindromic_counts"] and
    ["palindromic_wide_counts"]. motif["orientation"] holds the test (decision, stat, p, windows, arrangement
    test). Needs sequence files for signal and background (the Markov backgrounds write one itself); ADM motifs are
    not re-oriented.
    False = the motifs as found, as before.
    """
    _call = dict(locals())          # ADDED: the arguments of this call, for the half runs
    _validate_autoseed_args(_call)  # ADDED: refuse wrong argument types before any work is done
    if suppress_microsatellites:            # ADDED: mask tandem tracts before any background is derived
        return _autoseed_suppress_microsatellites(_call)
    if isinstance(background, str) and background == "markov_ladder":           # ADDED: one run per order
        return _autoseed_markov_ladder(_call)
    if isinstance(background, str) and background == "dinucleotide_shuffle":   # ADDED: read-level background
        return _autoseed_dinuc_background(_call)
    if isinstance(background, str) and background == "markov":                  # ADDED: Markov-chain background
        return _autoseed_markov_background(_call)
    if seed_sort is None:                        # ADDED: default "excess" (enrichment), "signal" with legacy
        seed_sort = "signal" if legacy else "excess"
    if seed_sort not in ("signal", "excess") or (legacy and seed_sort != "signal"):
        raise ValueError('seed_sort must be "signal" (autoseed) or "excess" (not with legacy=True)')
    if isinstance(count_threshold, str) and count_threshold != "auto":
        raise ValueError('count_threshold must be a number or "auto"')
    if accept_order not in ("z", "fold", "seed"):
        raise ValueError('accept_order must be "z", "fold" or "seed"')
    if mode not in ("denovo", "known", "both"):
        raise ValueError('mode must be "denovo", "known" or "both"')
    if known is not False and mode == "denovo":
        mode = "both"                                    # known= given: report both unless told otherwise
    if mode != "denovo" and known is False:
        known = True                                     # mode="known"/"both" without known=: whole database
    if conditional not in (True, False, "shard"):
        raise ValueError('conditional must be "shard", True or False')
    if length_rule is None:                      # ADDED: default "shard", "ratio" with legacy=True
        length_rule = "ratio" if legacy else "shard"
    if length_rule not in ("ratio", "shard", "both"):
        raise ValueError('length_rule must be "ratio", "shard" or "both"')
    if seed_min_z != "auto" and seed_min_z is not None:
        from ._validate import as_number
        as_number(seed_min_z, "seed_min_z")
        if seed_min_z < 0:
            raise ValueError("seed_min_z must be 'auto', None or a number >= 0")
    if exact_z != "auto" and exact_z is not None:
        from ._validate import as_number
        as_number(exact_z, "exact_z")
        if exact_z < 0:
            raise ValueError("exact_z must be 'auto', None or a number >= 0")
    if similarity_rule not in ("gapped", "columns"):
        raise ValueError('similarity_rule must be "gapped" or "columns"')
    if similarity_gapped is not None and not 2 <= int(similarity_gapped) <= 10:
        raise ValueError("similarity_gapped must be within 2..10")
    if refine_loop not in ("full", "single", "augment", "union"):
        raise ValueError('refine_loop must be "single", "full", "augment" or "union"')
    if legacy:
        refine_loop = "full"
    if adm_loop not in ("refine", "dedup"):
        raise ValueError('adm_loop must be "refine" or "dedup"')
    if refine not in ("expectation", "autoseed"):
        raise ValueError('refine must be "expectation" or "autoseed"')
    expect = refine == "expectation" and not legacy
    if dinucleotide_correction is None:                  # default: "local" for regions on a genome (ADDED)
        dinucleotide_correction = "local" if _genomic(signal_regions=signal_regions, background_regions=background_regions,
                                                     exclude=exclude, background_exclude=background_exclude,
                                                     summit=summit) else False
    dinuc = False if legacy else dinucleotide_correction
    log = print if verbose else (lambda *a, **k: None)
    if count_threshold == "auto":                # ADDED: scale the threshold with the size of the signal set
        count_threshold = 100 if legacy else _auto_count_threshold(signal, signal_regions, exclude, pad, summit)
        log("count_threshold=auto -> %d" % count_threshold)
    nth = _threads(threads)
    reg = dict(signal_regions=signal_regions, background_regions=background_regions, exclude=exclude,
               background_exclude=background_exclude, pad=pad, summit=summit)
    nacgt = "skip" if legacy else non_acgt
    def known_table(dn=None):                            # ADDED: known motifs on these same sequences
        from .known import known_motifs
        return known_motifs(signal, background, motifs=(None if known is True else known), frac=known_frac,
                            signal_regions=signal_regions, background_regions=background_regions,
                            summit=summit, exclude=exclude, background_exclude=background_exclude, pad=pad,
                            threads=nth, top=known_top, denovo=dn)

    if mode == "known":                                  # ADDED: no de novo discovery at all
        k = known_table()
        log("Known motifs: %d of %d reported" % (k["summary"]["reported"], k["summary"]["motifs"]))
        return {"motifs": [], "rejected": [], "merged_svg": None, "seeds": None, "extensions": None,
                "known": k, "summary": dict(k["summary"], mode="known")}

    # 1. seeds (autoseed: grep Localmax | sort -n -r -k5 | head -n top_n+1, then stable sort by signal, top_n)
    _fs = lambda rule: find_seeds(signal, background, min_k, max_k, count_threshold, length_cutoff,
                                  non_acgt=nacgt, length_rule=rule, z=z, sort=None, threads=nth,
                                  _legacy_scale=legacy, keep_heights=bool(prominence), **reg)
    fs = _fs(length_rule)                                # "both" applies the two rules to the same counts
    s = fs["seeds"]
    order = sorted(range(len(s["kmer"])), key=lambda i: s["kmer"][i].encode(), reverse=True)
    _min_z = (5.0 if length_rule == "shard" else None) if seed_min_z == "auto" else seed_min_z
    if _min_z is not None and not legacy:        # ADDED: significance of the excess before the top_n cut
        def _seed_z(i):                          # excess / sd; lambda = (signal - excess) / background
            sg, bg_, ex_ = float(s["signal"][i]), float(s["background"][i]), float(s["excess"][i])
            lam = (sg - ex_) / bg_ if bg_ > 0 else 1.0
            return ex_ / math.sqrt(max(sg + lam * lam * bg_, 1.0))
        order = [i for i in order if _seed_z(i) >= _min_z]
    if seed_sort == "signal":
        order = sorted(order, key=lambda i: -int(s["signal"][i]))
    else:                 # ADDED: rank by excess = signal - background x scale (subtraction, as the local maxima)
        order = sorted(order, key=lambda i: -float(s["excess"][i]))
    if not legacy:        # ADDED: deduplicate exact reverse-complement pairs before top_n (strand-symmetric)
        _seen_rc, _dedup = set(), []
        for i in order:
            km = s["kmer"][i]
            canon = min(km, _rc_seed(km))
            if canon not in _seen_rc:
                _seen_rc.add(canon)
                _dedup.append(i)
        order = _dedup
    if seed_sort == "signal":
        order = order[:int(top_n) + 1][:int(top_n)]
    else:
        order = order[:int(top_n)]
    seeds = {k: ([v[i] for i in order] if isinstance(v, list) else np.asarray(v)[order]) for k, v in s.items()}
    log("Found %d initial seeds" % len(order))
    if not order:
        return {"motifs": [], "rejected": [], "merged_svg": None, "seeds": seeds, "extensions": None,
                "summary": fs["summary"], **({"known": known_table()} if mode == "both" else {})}
    # 2. extension
    ext_in = {"kmer": seeds["kmer"], "background": seeds["background"], "signal": seeds["signal"]}
    shard = conditional == "shard" and not legacy        # ADDED: shard extension (one-pass local max)
    lam_s = 1.0
    if shard:                                            # seed scale: signal total / background total
        bgs = np.asarray(seeds["background"], float)
        r = (np.asarray(seeds["signal"], float) - np.asarray(seeds["excess"], float))[bgs > 0] / bgs[bgs > 0]
        lam_s = float(np.median(r)) if len(r) else 1.0
    ex = extend_seeds(signal, background, ext_in, max_extension, 0 if shard else count_threshold, length_cutoff,
                      conditional=("shard" if shard else bool(conditional and not legacy)), z=z, prior=prior,
                      robust=False, non_acgt=nacgt, threads=nth, shard_lambda=lam_s,
                      **(dict({"shard_mt": True}, **dict(shard_opts or {})) if shard else {}), **reg)
    b = ex["best"]
    ext_order = sorted(range(len(b["kmer"])), key=lambda i: b["signal"][i], reverse=True)
    ext_seeds = [b["kmer"][i] for i in ext_order]
    log("Found %d extended seeds" % len(ext_seeds))
    # 3. refinement
    motifs, rejected, accepted = [], [], [np.asarray(e, dtype=float) for e in (existing or [])]
    # ADDED: duplicate filter. The gapped score costs 3.5 ms a pair at gapped 6 and 81 ms at gapped 8, so pairs
    # are first ranked by bestmotif's Align_pwm score (0.002 ms a pair, the prefilter best_motif uses),
    # normalised by the two self-scores. Calibration over 899 within-dataset pairs of 85 motifs: every pair the
    # gapped score calls similar scored at least 0.553, so a cutoff of 0.3 skips about 78% of the pairs and
    # missed none. similarity_prefilter=None computes the gapped score for every pair, as before.
    acc_self = []

    def _align_self(c):
        with _temp_motifs([("self", c)]) as ids:                     # FIX: was register/clear_motifs
            out = np.zeros(1)
            _lib.tss_best_match_alignscores(np.ascontiguousarray(c, float).ravel().copy(), c.shape[1],
                                            np.array(ids, np.int32), 1, out)
        return float(out[0])

    def _align_to_accepted(c):
        with _temp_motifs([("a%d" % i, a) for i, a in enumerate(accepted)] + [("q", c)]) as ids:   # FIX
            out = np.zeros(len(ids))
            _lib.tss_best_match_alignscores(np.ascontiguousarray(c, float).ravel().copy(), c.shape[1],
                                            np.array(ids, np.int32), len(ids), out)
        qs = out[-1]
        return [out[i] / math.sqrt(max(acc_self[i] * qs, 1e-9)) for i in range(len(accepted))]

    def _column_same(c, a):
        """ADDED: the same motif? See similarity.column_difference: no aligned column differs beyond its own
        sampling error by enough to matter."""
        d = column_difference(c, a, z=column_z, shift=column_shift, min_columns=column_cols,
                              normalise=column_normalise)     # ADDED: ignore a stringency difference
        return bool(d) and not d["differs"]

    def sims(c, gapped=None):
        """similarity of c to every accepted motif, prefiltered"""
        g = int(similarity_gapped if gapped is None else gapped)
        if not accepted:
            return []
        if similarity_rule == "columns":                 # ADDED: 1 = the same motif, 0 = a different one
            return [1.0 if _column_same(c, a) else 0.0 for a in accepted]
        pre = None
        if similarity_prefilter is not None and len(acc_self) == len(accepted):
            try:
                pre = _align_to_accepted(c)
            except Exception:                            # never let the prefilter decide by failing
                pre = None
        out = []
        for i, a in enumerate(accepted):
            if pre is not None and pre[i] < float(similarity_prefilter):
                out.append(0.0); continue
            out.append(similarity_as_autoseed(motif_similarity(a, c, gapped=g, fix_zero_columns=not legacy,
                                                               only_gapped=True)["gapped"]))
        return out
    _exact_z = (6.0 if length_rule == "shard" else None) if exact_z == "auto" else exact_z
    if legacy or int(mismatches) == 0:
        _exact_z = None
    with MotifSource(signal, background, 8, nacgt, _legacy=legacy, **reg) as src:
        cache = {}
        exact_cache = {}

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

        def run_exact(seed_list):
            todo = list(dict.fromkeys(x[:MAX_SEED] for x in seed_list if x and x[:MAX_SEED] not in exact_cache))
            if todo:
                for r in src.build(todo, 0, background_correction, None, nth, False):
                    exact_cache[r["seed"]] = (_site_z_seq(r), _site_fold(r), _seed_counts(r, src.reads))
            return [exact_cache[x[:MAX_SEED]] for x in seed_list]

        def eval_accept(sd):
            """Check PWM enrichment first, then optional exact-pattern sequence-level z fallback.
            Returns (accepted_by_or_None, fail_reason_or_None, z, fold)."""
            k = sd[:MAX_SEED]
            run([k])
            z1, f1 = float(cache[k][4]), float(cache[k][5])
            if z1 >= motif_z and not (min_fold and f1 < min_fold):
                return "pwm", None, z1, f1
            fail_reason = "not enriched" if z1 < motif_z else "low enrichment"
            if _exact_z is not None:
                z0, f0, _ = run_exact([k])[0]
                if z0 >= _exact_z and not (min_fold and f0 < min_fold):
                    return "exact", None, float(z0), float(f0)
                return None, fail_reason, float(z0), float(f0)
            return None, fail_reason, z1, f1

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
        pwm_end = {}                                        # ADDED: seed -> (PWM rejection or None, final seed)
        history = []                                        # autoseed's global seed_history (legacy)
        shared_counts = {}                                  # autoseed's global seed_counts (legacy)
        def final_seed(seed0):                          # ADDED: the loop below without side effects -> (seed, fail)
            cur, it, nw, h = seed0, 0, "", []
            while it <= max_iterations:
                nw = run([cur])[0][1]
                if nw and not _leash_ok(seed0, nw, leash):
                    nw = cur
                nw = _restrict(cur, nw, refine_loop)                 # ADDED
                if it == max_iterations:
                    return nw, "failed to converge"
                if expect and (it > 0 or nw) and (not nw or excess(nw) < excess(cur) *
                                                  float(length_cutoff) ** ((_iupac_ic(nw) - _iupac_ic(cur)) / 2)):
                    return cur, None
                if not nw:
                    return nw, "empty seed"
                if it > 0 and (nw == cur or nw in h):
                    return nw, None
                if it > 0:
                    h.append(cur)
                cur, it = nw, it + 1
            return nw, None
        order_idx = list(enumerate(ext_seeds, start=1))
        if _exact_z is not None and expect:         # batch exact-pattern counts once for all PWM-failing final seeds
            _need_ex = []
            for _, s_ in order_idx:
                nw, fl = final_seed(s_)
                if nw and not fl:
                    k_ = nw[:MAX_SEED]
                    run([k_])
                    if cache[k_][4] < motif_z or (min_fold and cache[k_][5] < min_fold):
                        _need_ex.append(k_)
            if _need_ex:
                run_exact(_need_ex)
        if accept_order in ("z", "fold") and not legacy:   # ADDED: best refined motif first (pwm before exact/copper)
            zs, col = {}, 4 if accept_order == "z" else 5
            for i_, s_ in order_idx:
                nw, fl = final_seed(s_)
                if nw and not fl and run([nw]):
                    k_ = nw[:MAX_SEED]
                    if expect:
                        acc_by, _, az, af = eval_accept(k_)
                        pri = 0 if acc_by == "pwm" else (1 if acc_by == "exact" else 2)
                        val = az if accept_order == "z" else af
                        zs[i_] = (pri, -float(val))
                    else:
                        zs[i_] = (0, -float(cache[k_][col]))
                else:
                    zs[i_] = (3, float("inf"))
            order_idx.sort(key=lambda x: zs[x[0]])
        def _todo():                                     # ADDED: "augment" = the single build for every seed,
            two = refine_loop in ("augment", "union")    # then the loop for the seeds it gave no motif for;
            first = "single" if two else refine_loop     # "union" = the loop for every seed, whether or not the
            for i_, s_ in order_idx:                     # single build already gave one (a seed can then yield
                yield i_, s_, first                      # two models, the similarity filter deciding)
            if not two:
                return
            if refine_loop == "union":
                log("Union: refining all %d seeds again with the loop" % len(order_idx))
                for i_, s_ in order_idx:
                    yield i_, s_, "full"
                return
            done = {m["original_seed"] for m in motifs}
            retry = [(i_, s_) for i_, s_ in order_idx if s_ not in done]
            if retry:
                log("Augment: %d of %d seeds gave no motif from the single build, refining those with the "
                    "loop" % (len(retry), len(order_idx)))
            for i_, s_ in retry:
                yield i_, s_, "full"

        for idx, seed0, rule in _todo():
            hist = history if legacy else []
            seed_counts = shared_counts if legacy else {}
            seed_counts[seed0] = run([seed0])[0][2]
            current, it, final, new, path = seed0, 0, None, "", [seed0]
            fail = None
            while it <= max_iterations:
                pr, new, sc = run([current])[0]
                if new and not _leash_ok(seed0, new, leash):     # ADDED: leash: the original seed's core stays
                    new = current
                new = _restrict(current, new, rule)                  # ADDED: refine_loop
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
            pwm_end[seed0] = (fail or (None if (final and new) else "no consensus"), new)   # ADDED (ADM dedup loop)
            if fail or not final or not new:
                rejected.append({"original_seed": seed0, "reason": fail or "no consensus", "iterations": path})
                log("Seed %s: %s" % (seed0, fail))
                continue
            acc_by = "pwm"
            if expect and run([new])[0] is not None:                                            # ADDED
                acc_by, acc_fail, acc_z, acc_f = eval_accept(new)
                if acc_by is None:
                    pwm_end[seed0] = (acc_fail, new)
                    rej = {"original_seed": seed0, "reason": acc_fail, "iterations": path,
                           "z": float(cache[new[:MAX_SEED]][4]), "fold": float(cache[new[:MAX_SEED]][5])}
                    if _exact_z is not None and new[:MAX_SEED] in exact_cache:
                        rej["exact_z"] = float(exact_cache[new[:MAX_SEED]][0])
                        rej["exact_fold"] = float(exact_cache[new[:MAX_SEED]][1])
                    rejected.append(rej)
                    log("Seed %s: %s" % (seed0, acc_fail))
                    continue
            trimmed = [_trim(row, len(new)) for row in final]
            counts = np.array([[float(v) for v in row] for row in trimmed])
            wide = np.array([[float(v) for v in row] for row in final])
            added = (0, 0)
            if report_width == "ic" and not legacy and acc_by != "exact":  # ADDED: report past the seed where the
                rr = cache[new[:MAX_SEED]][2] if new[:MAX_SEED] in cache else None   # flanks carry information (not for
                                                                                     # exact-only motifs whose mm=1 flanks
                                                                                     # can be net-depleted and zero-clamped)
                bq = None
                if isinstance(rr, dict) and rr.get("background_counts") is not None:
                    b = np.asarray(rr["background_counts"], float)
                    fl = np.concatenate([b[:, :5], b[:, -5:]], axis=1).sum(axis=1)
                    if fl.sum() > 0:
                        bq = (fl + 1) / (fl.sum() + 4)
                if bq is None:
                    fl = np.concatenate([wide[:, :5], wide[:, -5:]], axis=1).sum(axis=1)
                    bq = (fl + 1) / (fl.sum() + 4) if fl.sum() > 0 else np.full(4, 0.25)
                counts, la, ra = _extend_by_ic(wide, len(new), bq, refine_g, report_ic)
                added = (-la, ra)
            sim = sims(counts)                       # ADDED: align prefilter, then the gapped score
            rescued = None
            if any(v > similarity_cutoff for v in sim) and expect and rescue_jumps and rule == "full":  # ADDED
                def _cnt(sd):
                    return np.array([[float(v) for v in row] for row in (_trim(rr, len(sd)) for rr in run([sd])[0][0])])

                def _sim(cn):
                    return any(v > similarity_cutoff for v in sims(cn))

                def _enr(sd):
                    return eval_accept(sd)[0] is not None
                rescued = _rescue_jump(seed0, lambda sd: run([sd])[0][1], _cnt, excess, _sim, _enr, length_cutoff,
                                       max_iterations, [m_["refined_seed"] for m_ in motifs])
                if rescued:
                    new = rescued[0]
                    acc_by = eval_accept(new)[0] or "pwm"
                    final, sc_new = run([new])[0][0], run([new])[0][2]
                    seed_counts[new] = sc_new
                    path = path + ["rescue"] + rescued[1]["path"]
                    trimmed = [_trim(row, len(new)) for row in final]
                    counts = np.array([[float(v) for v in row] for row in trimmed])
                    wide = np.array([[float(v) for v in row] for row in final])
                    sim = [0.0]
                    log("Seed %s rescued from a jump: %s (forbidden %s)" % (seed0, new, rescued[1]["forbidden"]))
            if any(v > similarity_cutoff for v in sim):
                rejected.append({"original_seed": seed0, "reason": "similar", "iterations": path,
                                 "similarity": max(sim)})
                log("Seed %s REJECTED due to similarity" % seed0)
                continue
            accepted.append(counts)
            if similarity_prefilter is not None:
                acc_self.append(_align_self(counts))     # ADDED: for the normalised align prefilter
            name = "refined_model_%d_for_seed_%s.pfm" % (idx, seed0)
            _knew = new[:MAX_SEED]
            _fold = (float(exact_cache[_knew][1]) if (acc_by == "exact" and _knew in exact_cache)
                     else (float(cache[_knew][5]) if _knew in cache else None))
            m = {"name": name, "index": idx, "original_seed": seed0, "refined_seed": new, "counts": counts,
                 "reported_flanks": added,
                 "wide_counts": wide, "tf": predict_tf(counts), "original_counts": seed_counts[seed0],
                 "refined_counts": seed_counts[new], "iterations": path,
                 "fold": _fold,                                   # FIX: signal sites / expected from background
                 "accepted_by": acc_by,
                 "rescued": rescued[1] if rescued else None}
            if acc_by == "exact" and _knew in exact_cache:
                m["tier"] = "copper"
                m["exact_z"] = float(exact_cache[_knew][0])
                m["exact_fold"] = float(exact_cache[_knew][1])
                m["exact_counts"] = exact_cache[_knew][2]
            m["svg"] = svg_logo(counts) if svg else None
            if best_match and not legacy:              # ADDED: best database match (bestmotif)
                from .bestmatch import best_motif
                opts = dict(gapped=8) if best_match is True else dict(best_match)
                bm = best_motif(counts, threads=nth, name=name, **opts)
                m["best_match"] = {k: bm.get(k) for k in ("best", "score", "top", "contamination", "alignment",
                                                          "alpha", "kmer", "gapped")}
                if match_width and bm.get("top"):        # ADDED: report an entry whose width fits the query
                    pick = _width_consistent_match(counts, bm["top"],
                                                   0.9 if isinstance(match_width, (bool, np.bool_))
                                                   else float(match_width))
                    if pick and pick[0] != bm["best"]:
                        m["best_match"]["best_any"] = bm["best"]
                        m["best_match"]["score_any"] = bm["score"]
                        m["best_match"]["best"], m["best_match"]["score"] = pick
                if match_columns and bm.get("top"):      # ADDED: identify by the column statistic among near-ties
                    from .bestmatch import motif_db_matrix as _dbm
                    cand = bm["top"]
                    if match_width:
                        qn = _ic_blocks(counts)[0]
                        keep = [(n, s) for n, s in cand if _ic_blocks(_dbm(n))[0] <= qn]
                        cand = keep or cand
                    cpick = _column_consistent_match(counts, cand, z=column_z, shift=column_shift,
                                                     normalise=column_normalise)
                    if cpick:
                        if cpick[0] != m["best_match"]["best"]:
                            m["best_match"].setdefault("best_any", bm["best"])
                            m["best_match"].setdefault("score_any", bm["score"])
                            m["best_match"]["best"], m["best_match"]["score"] = cpick[0], cpick[1]
                        m["best_match"]["differing_columns"] = cpick[2]
                from .bestmatch import motif_class as _mcls      # ADDED: individual entry and its class
                m["best_match"]["class"] = _mcls(m["best_match"]["best"]) if m["best_match"].get("best") else ""
                m["best_match"]["no_match"] = not m["best_match"]["score"] >= min_similarity   # shown as NO MATCH
                m["alignment_svg"] = bm.get("svg")
            motifs.append(m)
            log("Seed %s -> %s ACCEPTED%s" % (seed0, new, " (loop)" if rule == "full" and
                                              refine_loop == "augment" else ""))
        adm_res = None
        if adm and not legacy:                              # ADDED: separate ADM track
            adm_res = _adm_track(src, ext_seeds, adm_loop, (adm_one_per_read, adm_outside), pwm_end, run, excess, cache, refine_g,
                                 length_cutoff, max_iterations, motif_z, min_fold, similarity_cutoff, adm_sims,
                                 adm_alpha, nth, log, svg, rescue_jumps and refine_loop == "full", accept_order, leash,
                                 refine_loop, accept_fn=(eval_accept if expect else None))
        reads = dict(src.reads)
    if legacy:                                              # the merged SVG read seed_counts at the end
        for m in motifs:
            m["original_counts"] = shared_counts.get(m["original_seed"], {})
            m["refined_counts"] = shared_counts.get(m["refined_seed"], {})
    shoulder_hits = None                                    # ADDED: shoulders of the strongest motifs
    if shoulder and motifs:
        from .shoulder import find_shoulders_many
        want = 1 if shoulder is True else int(shoulder)      # True checks the strongest motif, an int the top n
        doms = [m["refined_seed"] for m in motifs
                if "n" not in m["refined_seed"] and len(m["refined_seed"]) == max_k][:want]
        shoulder_hits = find_shoulders_many(signal, background, doms, k=max_k, threads=nth, non_acgt=non_acgt,
                                            signal_regions=signal_regions,
                                            background_regions=background_regions, exclude=exclude,
                                            background_exclude=background_exclude, pad=pad, summit=summit)
    if prominence and motifs:                               # ADDED: rank by topographical prominence
        seed_list = [m["refined_seed"] for m in motifs]
        if fs.get("heights"):                               # counted already by the seed search
            from .prominence import prominence_from_heights
            pv = prominence_from_heights(fs["heights"], seed_list, max_k)
        else:
            from .prominence import motif_prominence
            pv = motif_prominence(signal, background, seed_list, k=max_k, threads=nth,
                                  non_acgt=non_acgt, signal_regions=signal_regions,
                                  background_regions=background_regions, exclude=exclude,
                                  background_exclude=background_exclude, pad=pad, summit=summit)
        for m in motifs:
            m["prominence"] = pv.get(m["refined_seed"])
        if prominence == "sort":            # ordering by prominence is opt-in: it is no better than the
            motifs.sort(key=lambda m: -(m["prominence"] if m["prominence"] is not None else -1.0))
    if not fast and motifs:                 # ADDED: gold when both halves of the data find it too
        from .replicate import tier_by_halves
        tier_by_halves(motifs, _call)
    summary = {"seeds": len(order), "extended_seeds": len(ext_seeds), "motifs": len(motifs),
               "dinucleotide_correction": dinuc,
               "rejected": len(rejected), "reads": reads, "legacy": bool(legacy),
               "find_seeds": fs["summary"], "extend_seeds": ex["summary"],
               "settings": {                         # ADDED: provenance, stamped into written .svg files
                   "seed_sort": seed_sort, "length_rule": length_rule, "seed_min_z": _min_z,
                   "exact_z": _exact_z,
                   "count_threshold": count_threshold, "top_n": int(top_n),
                   "conditional": conditional, "z": z, "refine_loop": refine_loop,
                   "similarity_rule": similarity_rule, "similarity_cutoff": similarity_cutoff,
                   "similarity_gapped": similarity_gapped, "column_z": column_z,
                   "column_shift": column_shift, "column_cols": int(column_cols),
                   "report_width": report_width, "report_ic": report_ic, "match_width": match_width,
                   "database_motifs": len(_motif_names_cached())}}
    if motifs and not legacy:                            # ADDED: families, labelled 1a, 1b, ...
        nfam = _families(motifs, similarity_cutoff, similarity_gapped or 6, similarity_prefilter)
        summary["families"] = nfam
        log("Families: %d for %d motifs (%s)" % (nfam, len(motifs),
            ", ".join("%s %s" % (m["label"], m["refined_seed"]) for m in motifs[:6]) + (" ..." if len(motifs) > 6 else "")))
    if orient_palindromes and not legacy and motifs:     # ADDED: oriented matrices where the data support them
        summary["orient_palindromes"] = _orient_palindromic_motifs(
            motifs, signal, background, dict(regions=signal_regions, exclude=exclude, pad=pad, summit=summit),
            dict(regions=background_regions,
                 exclude=([y for x in (exclude, background_exclude) if x is not None
                           for y in ([x] if isinstance(x, (str, os.PathLike, dict)) else list(x))] or None)),
            best_match, nth, svg)
    if orient and not legacy:                            # ADDED: canonical (Jolma) orientation, at the very end
        _orient_motifs(motifs, adm_res, best_match, nth, svg)
    out = {"shoulders": shoulder_hits, "motifs": motifs, "rejected": rejected, "merged_svg": merged_svg(motifs) if (svg and motifs) else None,
           "seeds": seeds, "extensions": b, "summary": summary}
    if mode == "both":                                   # ADDED: the same sequences, scanned for known motifs
        out["known"] = known_table(out)
        summary["known_motifs"] = out["known"]["summary"]["reported"]
        log("Known motifs: %d of %d reported" % (out["known"]["summary"]["reported"],
                                                 out["known"]["summary"]["motifs"]))
    if adm_res is not None:
        out.update(adm_res)
        summary["adm_motifs"] = len(adm_res["adm_motifs"])
    if pfme and motifs:                                  # ADDED: matrices with their own uncertainty (.pfme)
        from .pfme import blocks as _pfme_blocks
        keep = ("signal_regions", "background_regions", "summit", "exclude", "background_exclude", "pad",
                "non_acgt")
        out["pfme"] = _pfme_blocks(out, signal, background, mismatches=mismatches, threads=nth,
                                   **{k: v for k, v in _call.items() if k in keep and v is not None})
    return out
