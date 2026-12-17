"""Shoulder detection: a weaker motif sitting on the slope of a stronger one, found without requiring it to
form its own local maximum.

For a dominant k-mer S, every neighbour differing at one position carries part of S's signal: a site of S
with one mismatch still contributes. The expected enrichment of a neighbour with several substitutions, if
nothing is there but S's slope, is multiplicative in the single-substitution effects,

    E0 * E_ij = E_i * E_j   ->   log E_ij = log E_i + log E_j - log E0,

so a k-mer whose observed enrichment exceeds that expectation by more than sampling noise carries something
of its own. No subtraction of S is performed: the expectation is a prediction from S's own slope, and all
candidates are tested against the original counts."""
import ctypes

import numpy as np

from . import _lib

B = "ACGT"

_F64 = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
_I64 = np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS")
_I32 = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
_lib.tss_shoulders.restype = ctypes.c_int
_lib.tss_shoulders.argtypes = [_F64, _F64, ctypes.c_int, ctypes.c_int64, ctypes.c_double,
                               _I64, _F64, _F64, _F64, _F64, _I32]


def shoulders(sig, bkg, k, dominant, lam=None, alpha=1.0, z_cut=4.0):
    """candidate shoulders among the two-substitution neighbours of `dominant`, computed in C

    Same statistic as shoulders_py below, which stays as the reference the tests compare against. Returns
    the candidates at or above z_cut and the full list, both ranked by z.
    """
    sig = np.ascontiguousarray(sig, dtype=np.float64)
    bkg = np.ascontiguousarray(bkg, dtype=np.float64)
    if lam is None:
        lam = sig.sum() / max(bkg.sum(), 1.0)
    d0 = encode(dominant)
    n = (k * (k - 1) // 2) * 9
    km = np.empty(n, np.int64)
    s_out, b_out, e_out, z_out = (np.empty(n, np.float64) for _ in range(4))
    lm = np.empty(n, np.int32)
    got = _lib.tss_shoulders(sig, bkg, int(k), int(d0), float(lam), km, s_out, b_out, e_out, z_out, lm)
    if got < 0:
        raise ValueError("shoulders: k out of range")
    out = [{"kmer": decode(int(km[i]), k), "signal": float(s_out[i]), "background": float(b_out[i]),
            "expected": float(e_out[i]), "deviation": float(s_out[i] - e_out[i]), "z": float(z_out[i]),
            "local_max": bool(lm[i]), "subs": None} for i in range(got)]
    out.sort(key=lambda r: -r["z"])
    return [r for r in out if r["z"] >= z_cut], out


def encode(s):
    i = 0
    for ch in s:
        i = i * 4 + B.index(ch)
    return i


def decode(i, k):
    s = ""
    for _ in range(k):
        s = B[i % 4] + s
        i //= 4
    return s


def neighbours(idx, k, dist=1):
    """indices differing from idx at exactly `dist` positions"""
    s = decode(idx, k)
    out = []
    if dist == 1:
        for p in range(k):
            for b in B:
                if b != s[p]:
                    out.append((encode(s[:p] + b + s[p + 1:]), (p, b)))
    else:
        for p in range(k):
            for q in range(p + 1, k):
                for b1 in B:
                    if b1 == s[p]:
                        continue
                    for b2 in B:
                        if b2 == s[q]:
                            continue
                        t = s[:p] + b1 + s[p + 1:q] + b2 + s[q + 1:]
                        out.append((encode(t), ((p, b1), (q, b2))))
    return out


def shoulders_py(sig, bkg, k, dominant, lam=None, alpha=1.0, z_cut=4.0):
    """candidate shoulders among the two-substitution neighbours of `dominant`.

    The multiplicative rule applies to the motif-derived excess, not to enrichment. A k-mer two substitutions
    from the consensus still occurs at random, so its enrichment tends to 1 while E_i E_j / E_0 tends to 0;
    using enrichment directly made a single planted motif produce 122 significant "shoulders" out of 252.
    Writing e(x) = signal(x) - lambda background(x) for the part that comes from the dominant motif's sites,
    a PWM gives e(x) = A prod_p f_p(x_p), so for substitutions p->b1 and q->b2

        e_expected = e(S) r_p(b1) r_q(b2),   r_p(b) = e(single substitution p->b) / e(S),

    and the expected signal count is lambda background(x) + e_expected. A shoulder is a positive deviation of
    the observed signal count from that."""
    sig = np.asarray(sig, float); bkg = np.asarray(bkg, float)
    if lam is None:
        lam = sig.sum() / max(bkg.sum(), 1.0)
    d0 = encode(dominant)
    exc = lambda i: sig[i] - lam * bkg[i]
    e0 = max(exc(d0), 1.0)
    ratio = {}
    for i, (p, b) in neighbours(d0, k, 1):
        ratio[(p, b)] = max(exc(i), 0.0) / e0
    out = []
    for i, ((p1, b1), (p2, b2)) in neighbours(d0, k, 2):
        if (p1, b1) not in ratio or (p2, b2) not in ratio:
            continue
        e_exp = e0 * ratio[(p1, b1)] * ratio[(p2, b2)]
        expected = lam * bkg[i] + e_exp
        dev = sig[i] - expected
        sd = float(np.sqrt(max(sig[i], 1.0) + lam * lam * max(bkg[i], 1.0) + max(e_exp, 0.0) + 1.0))
        nb = [j for j, _ in neighbours(i, k, 1)]
        out.append({"kmer": decode(i, k), "signal": float(sig[i]), "background": float(bkg[i]),
                    "expected": float(expected), "deviation": float(dev),
                    "z": float(dev / max(sd, 1e-12)),
                    "local_max": bool(sig[i] >= max(sig[j] for j in nb)) if nb else False,
                    "subs": ((p1, b1), (p2, b2))})
    out.sort(key=lambda r: -r["z"])
    return [r for r in out if r["z"] >= z_cut], out


def find_shoulders(signal, background, dominant, k=None, lam=None, z_cut=4.0, threads=None,
                   non_acgt="split", signal_regions=None, background_regions=None, exclude=None,
                   background_exclude=None, pad=0, summit=None):
    """shoulders of `dominant` in the k-mer counts of these two sequence sets

    Counts the ungapped k-mers of both sets and applies the excess-scale multiplicative rule. Returns the
    candidates at or above z_cut and the full ranked list, as `shoulders` does.
    """
    from . import count_kmers

    if k is None:
        k = len(dominant)
    if len(dominant) != k:
        raise ValueError("dominant k-mer is %d long, k is %d" % (len(dominant), k))
    s = count_kmers(signal, k, threads=threads, non_acgt=non_acgt, regions=signal_regions,
                    exclude=exclude, pad=pad, summit=summit)["counts"]
    b = count_kmers(background, k, threads=threads, non_acgt=non_acgt, regions=background_regions,
                    exclude=background_exclude, pad=pad)["counts"]
    return shoulders(s, b, k, dominant, lam=lam, z_cut=z_cut)


def find_shoulders_many(signal, background, dominants, k=None, lam=None, z_cut=4.0, threads=None,
                        non_acgt="split", signal_regions=None, background_regions=None, exclude=None,
                        background_exclude=None, pad=0, summit=None):
    """shoulders of several dominant k-mers, counting the k-mers once

    Each dominant k-mer needs only its own neighbourhood, so one pair of counts serves them all. Returns a
    list of {"dominant", "candidates"} in the order given.
    """
    from . import count_kmers

    dominants = [d for d in dominants if d]
    if not dominants:
        return []
    if k is None:
        k = len(dominants[0])
    s = count_kmers(signal, k, threads=threads, non_acgt=non_acgt, regions=signal_regions,
                    exclude=exclude, pad=pad, summit=summit)["counts"]
    b = count_kmers(background, k, threads=threads, non_acgt=non_acgt, regions=background_regions,
                    exclude=background_exclude, pad=pad)["counts"]
    out = []
    for d in dominants:
        if len(d) != k:
            continue
        hits, _ = shoulders(s, b, k, d, lam=lam, z_cut=z_cut)
        out.append({"dominant": d, "candidates": hits})
    return out
