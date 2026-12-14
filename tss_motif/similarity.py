"""Motif similarity: port of motifsimilarity.c (J. Taipale 2022).

Cosine similarity between two PWMs, computed over all k-mers (and gapped k-mers) of the best log-ratio
score of each k-mer (either strand) in each PWM, x = 10^score. Same arithmetic as the program: column
normalisation of positive counts, log10((f + 0.0001) / (1.0001 - f)), flanks of too_long_kmer - 2 columns
filled with -0.60206, windows scanned as in fastKmerscore (the leftmost window is not scanned), sums in
long double. CHANGED (only when fix_zero_columns=True, the default): a column whose counts are all zero
is set to 0.25 per base; the program divides by zero there and returns nan.
"""
import collections
import itertools
import numpy as np

_PSEUDO = 0.0001
_FLANK = -0.60206


def _log_ratio(counts, fix_zero_columns):
    f = np.array(counts, dtype=np.float64)
    if f.ndim != 2 or f.shape[0] != 4 or f.shape[1] < 1:
        raise ValueError("PWM must be 4 rows (A, C, G, T) x width")
    tot = np.where(f > 0, f, 0).sum(axis=0)                     # Normalize_pwm (negative values not allowed)
    with np.errstate(invalid="ignore", divide="ignore"):
        f = f / tot
    f = np.where(f < 0, 0.0, f)
    if fix_zero_columns:
        f[:, tot == 0] = 0.25
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.log10((f + _PSEUDO) / (_PSEUDO + 1 - f))


def _flank(p, n):
    out = np.full((4, p.shape[1] + 2 * n), _FLANK)
    out[:, n:n + p.shape[1]] = p
    return out


def _all_kmers(k):
    return np.array(list(itertools.product(range(4), repeat=k)), dtype=np.int64).reshape(-1, k)


def _best_scores(pwm, seqs, offsets, order):
    """best score over windows (starts 1 .. W - L, as fastKmerscore / fastgappedKmerscore) of max(fwd, rc)
    for sequences given as bases at window offsets (symmetric), summed in the program's order"""
    W = pwm.shape[1]
    L = int(offsets[-1]) + 1
    rc_seqs = 3 - seqs[:, ::-1]                                 # aligned with the same (symmetric) offsets
    best = np.full(len(seqs), -100.0)
    for s in range(W - L, 0, -1):
        sc = np.zeros(len(seqs)); rs = np.zeros(len(seqs))
        for j in order:
            sc += pwm[seqs[:, j], s + offsets[j]]
            rs += pwm[rc_seqs[:, j], s + offsets[j]]
        best = np.maximum(best, np.maximum(sc, rs))
    return best


def _cosine(a, b):
    xx = np.sum(np.power(10.0, a + a).astype(np.longdouble))      # double pow, long double sums
    yy = np.sum(np.power(10.0, b + b).astype(np.longdouble))
    xy = np.sum(np.power(10.0, a + b).astype(np.longdouble))
    return float(xy / (np.sqrt(yy) * np.sqrt(xx)))


_GCACHE = collections.OrderedDict()                     # ADDED: gapped score vectors per (matrix, max width)


def _gapped_vector(M, max_w, gk, order):
    key = (M.tobytes(), M.shape, max_w, gk)
    v = _GCACHE.get(key)
    if v is None:
        half = _all_kmers(gk)
        pairs = np.concatenate([np.repeat(half, len(half), axis=0), np.tile(half, (len(half), 1))], axis=1)
        xs = []
        for g in range(max_w - 2 * gk, -1, -1):
            off = np.concatenate([np.arange(gk), np.arange(gk) + gk + g])
            xs.append(_best_scores(M, pairs, off, order))
        v = np.concatenate(xs) if xs else None
        _GCACHE[key] = v
        if len(_GCACHE) > 128:
            _GCACHE.popitem(last=False)
    else:
        _GCACHE.move_to_end(key)
    return v


def motif_similarity(pwm_a, pwm_b, kmer_length=None, second_length=None, gapped=6, fix_zero_columns=True,
                     only_gapped=False):
    """Similarity of two PWMs (count or frequency matrices, rows A C G T), as `motifsimilarity a b gapped 6`
    (default) or `motifsimilarity a b k1 k2` (gapped=None, kmer_length=k1, second_length=k2).

    Returns dict: first (k1-mer), second (k2-mer), gapped (gapped k-mer: two halves of gapped/2 bases with
    every gap that fits the wider PWM; None unless gapped), k1, k2. autoseed uses 'gapped' with gapped=6.
    only_gapped=True: first / second not computed (None; faster). Gapped score vectors are cached per matrix.
    """
    a = _log_ratio(pwm_a, fix_zero_columns)
    b = _log_ratio(pwm_b, fix_zero_columns)
    wa, wb = a.shape[1], b.shape[1]
    max_w = max(wa, wb)
    k1, k2 = wa, wb
    gk = 4
    if gapped is not None:
        k2 = int(gapped) - int(gapped) % 2
        gk = k2 // 2
        k1 = k2 // 2
        if max_w < gk * 2:
            gk = max_w // 2
    else:
        if kmer_length is not None:
            k1 = int(kmer_length)
        if second_length is not None:
            k2 = int(second_length) - int(second_length) % 2
    if k1 < 1 or k2 < 1 or max(k1, k2) > 10:
        raise ValueError("k-mer lengths must be within 1..10")
    tl = max(k1, k2)
    A, B = _flank(a, tl - 2), _flank(b, tl - 2)

    def ungapped(k):
        seqs = _all_kmers(k)
        off, order = np.arange(k), list(range(k - 1, -1, -1))
        return _cosine(_best_scores(A, seqs, off, order), _best_scores(B, seqs, off, order))

    if only_gapped and gapped is not None:
        first = second = None
    else:
        first = ungapped(k1)
        second = ungapped(k2) if k1 != k2 else first
    gap_sim = None
    if gapped is not None:
        order = [i for kp in range(gk) for i in (2 * gk - 1 - kp, gk - 1 - kp)]   # kmer1 then kmer2 base
        xa, xb = _gapped_vector(A, max_w, gk, order), _gapped_vector(B, max_w, gk, order)
        gap_sim = _cosine(xa, xb) if xa is not None else float("nan")
    return {"first": first, "second": second, "gapped": gap_sim, "k1": k1, "k2": k2,
            "gapped_length": gk * 2 if gapped is not None else None}


def similarity_as_autoseed(value):
    """autoseed reads the program's %Lg output and treats values printed with an exponent as 0"""
    s = "%g" % value
    return 0.0 if "e" in s.lower() else float(s)


def align_offset(query, target):
    """ADDED: align two count matrices with bestmotif's Align_pwm -> (offset of query relative to target,
    strand: 1 or -1), or None when the alignment fails. The matrices are registered with the C scanner, so
    this works for any pair, not only against the database."""
    import ctypes
    import numpy as _np
    from . import _lib, register_motifs, clear_motifs
    q = _np.ascontiguousarray(query, float)
    ids = register_motifs([("target", _np.ascontiguousarray(target, float))])
    try:
        w = q.shape[1]
        st, pos = ctypes.c_int(), ctypes.c_int()
        ps = _np.zeros(w)
        orient = _np.zeros(4 * w)
        rc = _lib.tss_best_match_align(q.ravel().copy(), w, ids[0], ctypes.byref(st), ctypes.byref(pos), ps,
                                       orient)
    finally:
        clear_motifs()
    return None if rc else (int(pos.value) - w, int(st.value))


def fit_exponent(query, target, offset, strand, pseudocount=0.5, min_gap=0.15):
    """ADDED: one sharpening exponent for a pair of aligned matrices. Selection stringency (SELEX cycle,
    protein concentration, peak strength) scales every log-odds of a motif by a common factor, so the same
    motif measured at two stringencies differs in information content without differing in preference. For the
    two best bases of a column that factor is the ratio of log(f_top / f_second), and the median of that ratio
    over the informative columns estimates it. Taking the median of the top-two ratio rather than a regression
    on all four bases is deliberate: a cell that is zero in both matrices carries the same pseudocounted value
    whatever the exponent is, and there are two or three of them in every informative column, so a plain
    least-squares slope collapses towards 1 even on noiseless matrices."""
    import numpy as _np
    a = _np.asarray(query, float)
    b = _np.asarray(target, float)
    aa = a[::-1, ::-1] if strand == -1 else a
    fa = (aa + pseudocount) / (aa + pseudocount).sum(0, keepdims=True)
    fb = (b + pseudocount) / (b + pseudocount).sum(0, keepdims=True)
    ratios = []
    for j in range(aa.shape[1]):
        k = j + offset
        if not (0 <= k < b.shape[1]):
            continue
        order = _np.argsort(-fa[:, j])
        top, second = int(order[0]), int(order[1])
        if fa[top, j] - fa[second, j] < min_gap:        # flat column carries no stringency information
            continue
        da = float(_np.log(fa[top, j] / fa[second, j]))
        db = float(_np.log(fb[top, k] / fb[second, k]))
        if da > 1e-6:
            ratios.append(db / da)
    return float(_np.median(ratios)) if ratios else 1.0


def apply_exponent(counts, exponent, pseudocount=0.5, lo=0.5, hi=2.0):
    """ADDED: a count matrix sharpened or flattened by an exponent, keeping each column's own count so the
    sampling error of the comparison is unchanged. The exponent is clamped to lo..hi: a wider range lets a
    nearly uniform matrix be sharpened into agreement with a real motif, which is how an 0.9 bit initiator
    profile ended up indistinguishable from 165 unrelated entries."""
    import numpy as _np
    m = _np.asarray(counts, float)
    n = _np.clip(m.sum(0, keepdims=True), 1e-9, None)
    f = (m + pseudocount) / (m + pseudocount).sum(0, keepdims=True)
    q = f ** min(max(float(exponent), lo), hi)
    return q / q.sum(0, keepdims=True) * n


def column_difference(query, target, z=4.0, shift=0.15, min_columns=1, min_overlap=4, normalise=False):
    """ADDED: do two motifs differ beyond sampling noise? The matrices are aligned, then each aligned column is
    tested for a base-frequency difference that is both larger than its own sampling error and large enough to
    matter:

        z_j     = max_b |f1_jb - f2_jb| / sd,  sd = sqrt(f(1-f) (1/N1 + 1/N2)),  f pooled, N the column counts
        shift_j = max_b |f1_jb - f2_jb|

    A column counts as different when z_j >= z and shift_j >= shift; the motifs differ when at least
    `min_columns` columns do. The difference is a subtraction against its own error, as for seeds and
    extension, so a column that differs only by noise contributes nothing however many sites back it: two
    noisy replicates of one motif come out the same at any depth, while a real difference at a few bases (ETS
    class I against class II) keeps them apart, which the gapped cosine does not.

    normalise=True first removes a stringency difference between the two: one sharpening exponent is fitted for
    the pair (fit_exponent) and applied to the query, so that the same motif measured at two selection
    stringencies is not called different for being sharper. Without it the shift floor absorbs a moderate
    difference and no more: on a 21.5 bit motif resampled at 2000 sites per column, an exponent of 1.6 (24.3
    bits) still reads as the same motif but 2.0 (25.2 bits) does not, while with normalise=True an exponent of
    3.0 still reads as the same. Real differences survive either way: ETS class I against class II differs in
    9 to 10 columns with or without it. The fitted exponent is returned as "exponent".

    Counts are required, not frequencies: each column's own sum is the number of sites behind it.
    Returns dict: differs, columns (how many differ), overlap, offset, strand, z (per column), shift (per
    column), or None when the two cannot be aligned.
    """
    import numpy as _np
    a = _np.asarray(query, float)
    b = _np.asarray(target, float)
    if a.ndim != 2 or a.shape[0] != 4 or b.ndim != 2 or b.shape[0] != 4:
        raise ValueError("both matrices must be 4 x L (rows A C G T)")
    r = align_offset(a, b)
    if r is None:
        return None
    off, strand = r
    exponent = 1.0
    if normalise:                               # ADDED: remove a stringency difference before testing
        exponent = fit_exponent(a, b, off, strand)
        half = float(_np.sqrt(min(max(exponent, 0.25), 4.0)))     # meet in the middle, so that the test is
        if strand != -1:                                         # symmetric: swapping the two matrices fits
            a = apply_exponent(a, half)                           # 1/T and lands on the same comparison
        else:
            a = apply_exponent(a[::-1, ::-1], half)[::-1, ::-1]
        b = apply_exponent(b, 1.0 / half)
    aa = a[::-1, ::-1] if strand == -1 else a
    f1 = aa / _np.clip(aa.sum(0, keepdims=True), 1e-9, None)
    f2 = b / _np.clip(b.sum(0, keepdims=True), 1e-9, None)
    n1, n2 = aa.sum(0), b.sum(0)
    zs, shifts, cols = [], [], []
    for j in range(aa.shape[1]):
        k = j + off
        if not (0 <= k < b.shape[1]):
            continue
        d = _np.abs(f1[:, j] - f2[:, k])
        fb = (f1[:, j] * n1[j] + f2[:, k] * n2[k]) / max(n1[j] + n2[k], 1e-9)
        sd = _np.sqrt(_np.clip(fb * (1 - fb), 1e-12, None) * (1.0 / max(n1[j], 1.0) + 1.0 / max(n2[k], 1.0)))
        zs.append(float(_np.max(d / sd)))
        shifts.append(float(d.max()))
        cols.append((j, k))
    n = sum(1 for zz, ss in zip(zs, shifts) if zz >= z and ss >= shift)
    return {"differs": (n >= min_columns) if len(zs) >= min_overlap else True,
            "columns": n, "overlap": len(zs), "offset": off, "strand": strand, "z": zs, "shift": shifts,
            "exponent": exponent,
            "pairs": cols, "too_little_overlap": len(zs) < min_overlap}
