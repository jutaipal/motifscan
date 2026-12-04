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
