"""ADDED: orientation of palindromic motifs, as post-processing of the final matrices of autoseed.

A seed that is its own reverse complement matches both strands at one locus, so the orientation of a site is
latent and the matrix is forced to be self-reverse-complementary ("palindromic"). Orientation lives only in the
joint statistics of the sites, never in the column marginals. This module asks, for each such motif, whether an
oriented model describes the sites better than the palindromic one, and replaces the matrix only if it does.

Counting is done by one C pass over the signal and the background file for all motifs together
(tss_pattern_scan: forward strand, wildcard patterns, rolling 2-bit code). Python only decodes the collected window
codes (vectorised numpy) and runs the EM / bootstrap (matrix operations; no loop over sites).

Models, for the N windows x (seed +- flank, W bases):
  P  palindromic product PWM (P[j] = rc P[W-1-j]); 3 * ceil(W/2) free parameters
  Q  oriented product PWM theta, a 1:1 mixture of theta and its reverse complement (latent strand); 3 * W
  P is nested in Q, so LL_Q >= LL_P always. The background enters as a fixed component:
     L(x) = pi_bg * B(x) + (1 - pi_bg) * M(x)     M = P or Q
  B = strand-symmetrised product PWM of the background windows from the same pass; pi_bg = lambda * b / s
  (lambda = signal bases / background bases, s and b = signal and background window counts) is held fixed,
  also in the bootstrap. Parameters counted: those of P and Q only.
Decision: Q is used only if (1) the parametric bootstrap from the fitted P (seed columns held fixed, as they are
in the data) gives p < alpha AND (2) 2 * (LL_Q - LL_P) > (3 * floor(W/2)) * ln(N)  (BIC).
The arrangement test (counts of A n^g rc(A) against A n^g A, signal minus lambda * background) is reported as a
diagnostic and does not enter the decision.
"""
import ctypes
import math
import numpy as np

from . import _lib, _ERR, _prepare_regions, _REG_ARGS, _cp, _u64, _long

_lib.tss_pattern_scan.restype = ctypes.c_int
_lib.tss_pattern_scan.argtypes = [_cp, ctypes.c_int, _u64, _u64, np.ctypeslib.ndpointer(np.dtype("i4"), flags="C"),
                                  ctypes.c_long, ctypes.c_void_p, _long, _long] + _REG_ARGS

_RC = str.maketrans("ACGTn", "TGCAn")


def _rc(s):
    return s.translate(_RC)[::-1]


def is_self_rc(seed):
    """a seed of A, C, G, T and n (wildcard) that equals its own reverse complement"""
    return len(seed) > 1 and set(seed) <= set("ACGTn") and seed == _rc(seed)


def _encode(pattern):
    """-> (value, mask) of a pattern over A C G T n (first base in the highest bits)"""
    val = mask = 0
    for c in pattern:
        val <<= 2
        mask <<= 2
        if c != "n":
            val |= "ACGT".index(c)
            mask |= 3
    return val, mask


def scan_patterns(path, patterns, max_hits=0, regions=None, exclude=None, pad=0, summit=None):
    """One pass (C) over `path`: matches of each wildcard pattern (A C G T n; <= 32 bases) on the forward strand.
    Returns dict: counts (int64, one per pattern; all matches), hits (list of uint64 arrays with the codes of the
    last len bases of the first max_hits matches of each pattern; empty when max_hits = 0), bases (ACGT bases
    scanned) and records. A pattern that is its own reverse complement counts each locus once (either strand)."""
    import os
    npat = len(patterns)
    if npat < 1:
        raise ValueError("need at least one pattern")
    ln = np.array([len(p) for p in patterns], np.dtype("i4"))
    if ln.min() < 1 or ln.max() > 32:
        raise ValueError("patterns must be 1..32 bases")
    ve = [_encode(p) for p in patterns]
    val = np.array([v for v, _ in ve], np.uint64)
    msk = np.array([m for _, m in ve], np.uint64)
    counts = np.zeros(npat, np.dtype("l"))
    cnt = np.zeros(3, np.dtype("l"))
    hits = np.zeros((npat, max(int(max_hits), 1)), np.uint64)
    rargs, _, _, _keep = _prepare_regions(regions, exclude, pad, summit)
    rc = _lib.tss_pattern_scan(os.fsencode(path), npat, val, msk, ln, int(max_hits),
                               hits.ctypes.data_as(ctypes.c_void_p), counts, cnt, *rargs)
    if rc:
        raise RuntimeError("tss_pattern_scan failed: %s (%s)" % (_ERR.get(rc, rc), path))
    keep = np.minimum(counts, int(max_hits))
    return {"counts": counts.astype(np.int64), "hits": [hits[i, :keep[i]].copy() for i in range(npat)],
            "bases": int(cnt[1]), "records": int(cnt[0])}


def decode_windows(codes, W):
    """uint64 codes of W bases (first base in the highest bits) -> int8 array N x W (A, C, G, T = 0..3)"""
    shifts = (2 * (W - 1 - np.arange(W))).astype(np.uint64)
    return ((np.asarray(codes, np.uint64)[:, None] >> shifts[None, :]) & np.uint64(3)).astype(np.int8)


# ---------------------------------------------------------------- models

def _onehot(X):
    return np.eye(4)[X]                                      # N x W x 4


def _sym(M):
    """strand-symmetrised product PWM (W x 4): 0.5 (M + rc M)"""
    return 0.5 * (M + M[::-1, ::-1])


def _logpwm(M, X):
    """log of the product PWM M (W x 4) at every window (N)"""
    return np.log(M[np.arange(M.shape[0])[None, :], X]).sum(1)


def _bg_pwm(Xb, pseudo=1.0):
    n = np.stack([np.bincount(Xb[:, j], minlength=4) for j in range(Xb.shape[1])], 0) + pseudo
    return _sym(n / n.sum(1, keepdims=True))


def _fit_one(X, Bpwm, pi_bg, restarts, iters, tol, rng, pseudo=1e-3):
    """EM fits of P and Q with the fixed background component. -> (LL_P, LL_Q, theta of the best Q)"""
    N, W = X.shape
    oh = _onehot(X)                                          # N x W x 4
    Xr = (3 - X)[:, ::-1]                                    # reverse complement windows
    ohr = _onehot(Xr)
    lb = _logpwm(Bpwm, X)
    ar = np.arange(W)[None, :]

    def ll_P(P):
        lp = _logpwm(P, X)
        return lp, np.logaddexp(math.log(pi_bg) + lb, math.log1p(-pi_bg) + lp) if pi_bg > 0 else lp

    def ll_Q(T):
        a, b = _logpwm(T, X), _logpwm(T, Xr)
        lq = np.logaddexp(a, b) - math.log(2.0)
        return a, b, lq, np.logaddexp(math.log(pi_bg) + lb, math.log1p(-pi_bg) + lq) if pi_bg > 0 else lq

    def norm(c):
        c = c + pseudo
        return c / c.sum(1, keepdims=True)

    def resp_bg(lm):
        if pi_bg <= 0:
            return np.zeros(N)
        l1 = math.log(pi_bg) + lb
        l0 = math.log1p(-pi_bg) + lm
        return np.exp(l1 - np.logaddexp(l1, l0))

    # P
    P = norm(oh.sum(0))
    P = _sym(P)
    prev = -np.inf
    for _ in range(iters):
        lp, L = ll_P(P)
        w = 1.0 - resp_bg(lp)
        P = _sym(norm((oh * w[:, None, None]).sum(0)))
        cur = L.sum()
        if cur - prev < tol * abs(cur):
            break
        prev = cur
    LLP = ll_P(P)[1].sum()

    best_ll, best_T = -np.inf, None
    for r in range(restarts + 1):
        T = P.copy() if r == 0 else norm(P * rng.dirichlet(np.ones(4), (W,)) * 4.0 + 0.0)
        prev = -np.inf
        for _ in range(iters):
            a, b, lq, L = ll_Q(T)
            wq = 1.0 - resp_bg(lq)
            wp = np.exp(a - np.logaddexp(a, b))             # P(strand + | x, model)
            c = (oh * (wq * wp)[:, None, None]).sum(0) + (ohr * (wq * (1.0 - wp))[:, None, None]).sum(0)
            T = norm(c)
            cur = L.sum()
            if cur - prev < tol * abs(cur):
                break
            prev = cur
        ll = ll_Q(T)[3].sum()
        if ll > best_ll:
            best_ll, best_T = ll, T
    return LLP, max(best_ll, LLP), best_T, P


def _simulate(P, N, rng, Bpwm, pi_bg, fixed):
    """N windows from  pi_bg * B + (1 - pi_bg) * P, with the columns in `fixed` {column: base} forced (before the
    strand flip, so a self-rc seed stays one), on a random strand for the P part"""
    W = P.shape[0]
    X = np.empty((N, W), np.int8)
    isbg = rng.random(N) < pi_bg
    for M, sel in ((Bpwm, isbg), (P, ~isbg)):
        n = int(sel.sum())
        if n:
            cum = M.cumsum(1)
            u = rng.random((n, W, 1))
            X[sel] = np.minimum((u > cum[None, :, :]).sum(2), 3).astype(np.int8)
    for j, b in fixed.items():
        X[:, j] = b
    flip = rng.random(N) < 0.5
    X[flip] = (3 - X[flip])[:, ::-1]
    return X


def orientation_test(Xs, Xb, lam, seed_fixed, B=50, restarts=3, iters=300, tol=1e-9, rng_seed=1, max_n=6000, alpha=0.05):
    """windows of the signal (Xs, N x W int8) and of the background (Xb) around one self-rc seed.
    lam = signal bases / background bases; seed_fixed {column: base}. -> dict(stat, p, bic_threshold,
    oriented, theta (W x 4, the oriented PWM), P, pi_bg, n)"""
    rng = np.random.default_rng(rng_seed)
    s_all = len(Xs)
    if len(Xs) > max_n:
        Xs = Xs[rng.choice(len(Xs), max_n, replace=False)]
    N, W = Xs.shape
    pi_bg = float(min(0.95, lam * len(Xb) / s_all)) if len(Xb) else 0.0
    Bp = _bg_pwm(Xb) if len(Xb) else np.full((W, 4), 0.25)
    LLP, LLQ, T, P = _fit_one(Xs, Bp, pi_bg, restarts, iters, tol, rng)
    stat = 2.0 * (LLQ - LLP)
    ddf = 3 * (W // 2)
    thr = ddf * math.log(N)
    out = {"stat": float(stat), "bic_threshold": float(thr), "n": int(N), "windows": int(s_all), "width": int(W),
           "pi_bg": pi_bg, "theta": T, "P": P, "p": None, "oriented": False, "bootstrap": int(B)}
    if stat > thr:                                           # BIC is necessary: the bootstrap only for candidates
        ge, done = 0, 0
        for _ in range(B):
            Xn = _simulate(P, N, rng, Bp, pi_bg, seed_fixed)
            a, b, _, _ = _fit_one(Xn, Bp, pi_bg, restarts, iters, tol, rng)
            ge += 2.0 * (b - a) >= stat
            done += 1
            if (ge + 1.0) / (B + 1.0) >= alpha:             # cannot get below alpha any more: stop (p is then a lower bound)
                break
        out["p"] = (ge + 1.0) / (B + 1.0)
        out["p_lower_bound"] = done < B
        out["oriented"] = bool(out["p"] < alpha)
    return out


# ---------------------------------------------------------------- arrangement diagnostic

def _arrangements(seed, spacers):
    """the half-site A (fixed bases of the left half) and the pattern families at each spacer"""
    half = seed[:len(seed) // 2].strip("n")
    ra = _rc(half)
    fams = {}
    for g in spacers:
        n = "n" * g
        fams[g] = {"IR1": [half + n + ra], "IR2": [ra + n + half],
                   "DR": [half + n + half] if half + n + half == _rc(half + n + half) else [half + n + half, ra + n + ra]}
    return half, fams


def arrangement(seed, signal_counts, background_counts, patterns, lam, zmin=5.0):
    """f_tandem = E_DR / (E_DR + E_IR1), each family at its own best spacer; E = s - lam * b, var = s + lam^2 b + 1"""
    ex = {}
    for (g, fam), (s, b) in zip(patterns, zip(signal_counts, background_counts)):
        ex.setdefault((g, fam), [0.0, 0.0])
        ex[(g, fam)][0] += s
        ex[(g, fam)][1] += b
    best = {}
    for (g, fam), (s, b) in ex.items():
        e = s - lam * b
        z = e / math.sqrt(s + lam * lam * b + 1.0)
        if fam not in best or e > best[fam][0]:
            best[fam] = (e, z, g)
    E_inv, z_inv, g_inv = best["IR1"]
    E_dr, z_dr, g_dr = best["DR"]
    if max(z_inv, z_dr) < zmin:
        verdict, f = "no_signal", None
    else:
        f = max(E_dr, 0.0) / max(max(E_dr, 0.0) + max(E_inv, 0.0), 1e-12)
        verdict = "oriented_tandem" if f >= 0.8 else "palindromic_inverted" if f <= 0.4 else "mixed"   # f <= 1/3 for a pure inverted repeat whose half-site ends in a self-rc core (leakage <= 0.5)
    return {"verdict": verdict, "f_tandem": f, "E_inv": float(E_inv), "E_tandem": float(E_dr), "z_inv": float(z_inv),
            "z_tandem": float(z_dr), "spacer": (g_inv, g_dr)}


# ---------------------------------------------------------------- driver for a list of motifs

def orient_seeds(seeds, signal, background, flank=3, spacers=range(0, 9), max_hits=50000, B=50, restarts=3,
                 reg_signal=None, reg_background=None, rng_seed=1):
    """seeds: list of self-reverse-complement seed strings. One C pass over each file for all of them.
    reg_*: dict(regions=, exclude=, pad=, summit=) of that file. -> list of dicts (see orientation_test, plus
    "arrangement", "flank") in the order of `seeds`, with Xs/Xb dropped."""
    reg_signal, reg_background = reg_signal or {}, reg_background or {}
    pats, tags = [], []                                      # (seed index, kind, ...) per pattern
    for i, sd in enumerate(seeds):
        if not is_self_rc(sd):
            raise ValueError("seed %r is not its own reverse complement" % sd)
        W = len(sd) + 2 * flank
        if W > 32:
            raise ValueError("seed %r + flanks is longer than 32 bases" % sd)
        pats.append("n" * flank + sd + "n" * flank)
        tags.append((i, "win", None))
        _, fams = _arrangements(sd, spacers)
        for g, d in fams.items():
            for fam, plist in d.items():
                for p in plist:
                    pats.append(p)
                    tags.append((i, fam, g))
    ss = scan_patterns(signal, pats, max_hits, **reg_signal)
    bb = scan_patterns(background, pats, max_hits, **reg_background)
    lam = ss["bases"] / max(bb["bases"], 1)
    res = []
    for i, sd in enumerate(seeds):
        k = [j for j, t in enumerate(tags) if t[0] == i]
        wj = k[0]
        W = len(sd) + 2 * flank
        Xs, Xb = decode_windows(ss["hits"][wj], W), decode_windows(bb["hits"][wj], W)
        fixed = {flank + j: "ACGT".index(c) for j, c in enumerate(sd) if c != "n"}
        if len(Xs) < 30:
            r = {"oriented": False, "p": None, "stat": None, "reason": "fewer than 30 windows", "windows": int(ss["counts"][wj])}
        else:
            r = orientation_test(Xs, Xb, lam, fixed, B=B, restarts=restarts, rng_seed=rng_seed)
        arr_idx = k[1:]
        r["arrangement"] = arrangement(sd, [int(ss["counts"][j]) for j in arr_idx],
                                       [int(bb["counts"][j]) for j in arr_idx],
                                       [(tags[j][2], tags[j][1]) for j in arr_idx], lam)
        r["flank"] = flank
        r["lambda"] = lam
        res.append(r)
    return res
