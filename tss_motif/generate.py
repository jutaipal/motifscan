"""Generative model, version 1 (rudimentary): Markov background + motif sites, and real-vs-generated checks.

fit_generative_model()  measures, from real sequences: an order-m Markov background (m = 0..3; low order so
                        that motifs are not absorbed into the background), and for each motif the sites
                        (best non-overlapping windows scoring >= site_frac of the motif's score range):
                        per-sequence site-count vectors (joint over motifs, so co-occurrence is kept),
                        start positions and strands.
generate_sequences()    samples sequences: lengths, site-count vector of a random real sequence (thinned by the
                        fraction of sites in excess of the Markov background's chance rate), positions and
                        strands from the measured distributions, site bases from the motif's column
                        frequencies; background bases are then sampled from the Markov chain conditioned on
                        all site bases (forward-backward / bridge sampling, exact for the chain).
compare_sequences()     k-mer spectra (both strands), base composition and motif site statistics of real vs
                        generated sequences, so that models (or an AI) can be judged by what they fail to match.
Seeded (numpy Generator); nothing is written to files.
"""
import gzip
import numpy as np

_CODE = np.full(256, 4, np.uint8)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i
    _CODE[ord(_c.lower())] = _i


def read_sequences(path, max_sequences=None):
    """Sequences from FASTA or one-per-line text (.gz ok) as a list of str (FASTA records joined)."""
    op = gzip.open if str(path).endswith(".gz") else open
    out, cur, fasta = [], [], None
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if fasta is None and line:
                fasta = line.startswith(">")
            if fasta:
                if line.startswith(">"):
                    if cur:
                        out.append("".join(cur)); cur = []
                        if max_sequences and len(out) >= max_sequences:
                            return out
                elif line:
                    cur.append(line)
            elif line:
                out.append(line)
                if max_sequences and len(out) >= max_sequences:
                    return out
    if cur:
        out.append("".join(cur))
    return out


def encode(seqs):
    """list of str -> list of uint8 arrays (A C G T = 0..3, anything else = 4)"""
    return [_CODE[np.frombuffer(s.encode(), np.uint8)] for s in seqs]


def decode(codes):
    """uint8 arrays -> list of str"""
    lut = np.frombuffer(b"ACGTN", np.uint8)
    return [lut[np.minimum(c, 4)].tobytes().decode() for c in codes]


def _as_codes(seqs, max_sequences=None):
    if isinstance(seqs, (str, bytes)) or hasattr(seqs, "__fspath__"):
        seqs = read_sequences(seqs, max_sequences)
    seqs = list(seqs)
    if seqs and isinstance(seqs[0], str):
        return encode(seqs)
    return [np.asarray(s, np.uint8) for s in seqs]


# ---------------------------------------------------------------- background
def markov_fit(codes, order=2, both_strands=True):
    """order-m Markov chain from encoded sequences (k-mers with non-ACGT bases are not counted).
    Returns (pi over m-mer states, T states x 4); state = last m bases, first base highest."""
    if not 0 <= int(order) <= 3:
        raise ValueError("markov order must be within 0..3")
    m = int(order)
    cnt = np.zeros(4 ** (m + 1))
    for c in codes:
        for s in ((c, 3 - c[::-1]) if both_strands else (c,)):
            s = np.where(s > 3, 4, s)
            if len(s) < m + 1:
                continue
            w = np.lib.stride_tricks.sliding_window_view(s, m + 1)
            ok = (w < 4).all(axis=1)
            code = (w[ok].astype(np.int64) * (4 ** np.arange(m, -1, -1))).sum(axis=1)
            cnt += np.bincount(code, minlength=4 ** (m + 1))
    ctx = cnt.reshape(-1, 4)
    rows = ctx.sum(axis=1, keepdims=True)
    T = np.divide(ctx, rows, out=np.full_like(ctx, 0.25), where=rows > 0)
    pi = ctx.sum(axis=1)
    pi = pi / pi.sum() if pi.sum() > 0 else np.full(len(pi), 1.0 / len(pi))
    return pi, T


# ---------------------------------------------------------------- motifs
def _probs(counts):
    c = np.asarray(counts, float)
    if c.ndim != 2 or c.shape[0] != 4:
        raise ValueError("motif must be a 4 x width matrix (rows A C G T)")
    tot = c.sum(axis=0)
    return np.where(tot > 0, c / np.where(tot > 0, tot, 1), 0.25)


def _site_scan(codes, logp, cutoff):
    """best non-overlapping windows >= cutoff per sequence, either strand: list of (start, strand, score)"""
    w = logp.shape[1]
    rc = logp[::-1, ::-1]                                     # rc matrix: base b at column j of the site
    ext = np.vstack([logp, np.full((1, w), -np.inf)])       # code 4 (non-ACGT) never matches
    extr = np.vstack([rc, np.full((1, w), -np.inf)])
    out = []
    for c in codes:
        L = len(c)
        if L < w:
            out.append([]); continue
        win = np.lib.stride_tricks.sliding_window_view(c, w)
        cols = np.arange(w)
        f = ext[win, cols].sum(axis=1); r = extr[win, cols].sum(axis=1)
        best = np.maximum(f, r); strand = (r > f).astype(np.int8)
        idx = np.flatnonzero(best >= cutoff)
        idx = idx[np.argsort(-best[idx], kind="stable")]
        taken, sites = np.zeros(L, bool), []
        for i in idx:
            if not taken[i:i + w].any():
                taken[i:i + w] = True
                sites.append((int(i), int(strand[i]), float(best[i])))
        out.append(sorted(sites))
    return out


def fit_generative_model(signal, motifs, markov_order=2, background=None, site_frac=0.8, max_sequences=200000,
                         pseudocount=0.01, null_sequences=20000):
    """Measure a v1 generative model from real sequences.

    signal      sequences (file path, or list of str) to model
    motifs      list of 4 x width count matrices (e.g. [m["counts"] for m in autoseed(...)["motifs"]]) or dicts
                with "counts" (and optional "name")
    background  sequences for the Markov chain (default: signal itself)
    site_frac   site threshold: fraction of each motif's log-odds score range (min..max)
    null_sequences  Markov-only sequences scanned to estimate the chance site rate (sites at that rate are not
                inserted, so generated sequences match the real site rate instead of exceeding it)
    Returns dict (pass to generate_sequences / compare_sequences)."""
    codes = _as_codes(signal, max_sequences)
    if not codes:
        raise ValueError("no sequences")
    names, mats = [], []
    for i, m in enumerate(motifs):
        if isinstance(m, dict):
            names.append(m.get("name", "motif%d" % (i + 1))); mats.append(np.asarray(m["counts"], float))
        else:
            names.append("motif%d" % (i + 1)); mats.append(np.asarray(m, float))
    bgc = codes if background is None else _as_codes(background, max_sequences)
    pi, T = markov_fit(bgc, markov_order)
    base = np.bincount(np.concatenate([c[c < 4] for c in bgc] + [3 - c[c < 4] for c in bgc]), minlength=4)
    base = base / base.sum()
    lengths = np.array([len(c) for c in codes])
    model = {"markov_order": int(markov_order), "pi": pi, "T": T, "base_freq": base, "lengths": lengths,
             "names": names, "probs": [], "logodds": [], "cutoffs": [], "site_frac": site_frac}
    counts = np.zeros((len(codes), len(mats)), np.int32)
    pos, strand = [], []
    for j, mat in enumerate(mats):
        p = _probs(mat)
        lp = np.log2((p + pseudocount) / (1 + 4 * pseudocount) / base[:, None])
        lo, hi = lp.min(axis=0).sum(), lp.max(axis=0).sum()
        cut = lo + site_frac * (hi - lo)
        sites = _site_scan(codes, lp, cut)
        counts[:, j] = [len(s) for s in sites]
        pos.append(np.array([st / max(1, len(codes[k]) - mat.shape[1]) for k, s in enumerate(sites)
                             for st, _, _ in s]))
        strand.append(np.array([sd for s in sites for _, sd, _ in s], np.int8))
        model["probs"].append(p); model["logodds"].append(lp); model["cutoffs"].append(cut)
    # sites expected by chance in the Markov background are not inserted: each measured site is kept with
    # probability (real - background rate) / real (excess by subtraction)
    rng = np.random.default_rng(12345)
    nn = min(len(codes), int(null_sequences))
    nl = rng.choice(lengths, nn)
    null = []
    for L in np.unique(nl):
        k = int((nl == L).sum())
        for a in range(0, k, 2000):
            null.extend(_bridge(rng, int(L), np.full((min(2000, k - a), int(L)), 4, np.uint8), pi, T))
    model["null_rate"] = np.array([np.mean([len(s) for s in _site_scan(null, lp, c)])
                                   for lp, c in zip(model["logodds"], model["cutoffs"])])
    model["real_rate"] = counts.mean(axis=0) if len(mats) else np.zeros(0)
    model["keep"] = np.divide(np.maximum(model["real_rate"] - model["null_rate"], 0), model["real_rate"],
                              out=np.zeros(len(mats)), where=model["real_rate"] > 0)
    model["site_counts"] = counts             # per real sequence (rows) x motif: joint count vectors
    model["site_positions"] = pos             # relative start (0 = first possible, 1 = last possible)
    model["site_strands"] = strand            # 0 = +, 1 = -
    return model


# ---------------------------------------------------------------- sampling
def _bridge(rng, L_seq, fixed, pi, T):
    """sample sequences of length L (all equal) from the Markov chain conditioned on fixed bases
    (fixed: n x L, 0..3 fixed, 4 free). Exact forward-backward over the m-mer state space."""
    n, L = fixed.shape
    T = np.maximum(T, 1e-12); T = T / T.sum(axis=1, keepdims=True)   # unseen transitions: tiny, not impossible
    S = T.shape[0]
    m = int(round(np.log(S) / np.log(4)))
    nxt = (np.arange(S)[:, None] * 4 + np.arange(4)[None, :]) % S          # state x base -> state
    out = np.empty((n, L), np.uint8)
    if L <= m:                                     # too short for transitions: sample from pi of the first L
        for i in range(n):
            out[i] = rng.integers(0, 4, L) if L else out[i]
            f = fixed[i] < 4; out[i, f] = fixed[i, f]
        return out
    beta = np.ones((L + 1, n, S))
    for t in range(L - 1, m - 1, -1):              # beta[t][s] = P(fixed bases t.. | state s = bases t-m..t-1)
        nb = beta[t + 1][:, nxt]                   # n x S x 4
        w = T[None, :, :] * nb
        f = fixed[:, t]
        mask = np.ones((n, 4))
        fx = f < 4
        mask[fx] = 0; mask[fx, f[fx]] = 1
        b = (w * mask[:, None, :]).sum(axis=2)
        b /= np.maximum(b.max(axis=1, keepdims=True), 1e-300)
        beta[t] = b
    # first m bases jointly: pi(state) x consistency with fixed bases x beta[m]
    st_bases = np.array([[(s >> (2 * (m - 1 - j))) & 3 for j in range(m)] for s in range(S)])   # S x m
    w0 = pi[None, :] * beta[m]
    for j in range(m):
        f = fixed[:, j]
        bad = (f[:, None] < 4) & (st_bases[None, :, j] != f[:, None])
        w0[bad] = 0
    w0 /= w0.sum(axis=1, keepdims=True)
    state = (w0.cumsum(axis=1) > rng.random((n, 1))).argmax(axis=1)
    out[:, :m] = st_bases[state]
    for t in range(m, L):
        w = T[state] * beta[t + 1][np.arange(n)[:, None], nxt[state]]
        f = fixed[:, t]
        fx = f < 4
        w[fx] = 0; w[fx, f[fx]] = 1
        w /= w.sum(axis=1, keepdims=True)
        b = (w.cumsum(axis=1) > rng.random((n, 1))).argmax(axis=1)
        out[:, t] = b
        state = nxt[state, b]
    return out


def generate_sequences(model, n, seed=0, length=None, with_motifs=True, chunk=2000):
    """Sample n sequences from a fit_generative_model() model.

    length      fixed length (default: lengths of the real sequences, resampled)
    with_motifs False: background (Markov chain) only, as a null set
    Returns dict: sequences (list of str), codes (list of uint8 arrays), sites (list per sequence of
    (motif index, start, strand)), seed."""
    rng = np.random.default_rng(seed)
    lengths = np.full(n, int(length)) if length is not None else rng.choice(model["lengths"], n)
    nm = len(model["probs"])
    sites = [[] for _ in range(n)]
    fixed_rows = []
    for i in range(n):
        L = int(lengths[i])
        fx = np.full(L, 4, np.uint8)
        if with_motifs and nm:
            cv = model["site_counts"][rng.integers(0, len(model["site_counts"]))]
            taken = np.zeros(L, bool)
            for j in rng.permutation(nm):
                p = model["probs"][j]; w = p.shape[1]
                if L < w or len(model["site_positions"][j]) == 0:
                    continue
                for _ in range(int(rng.binomial(int(cv[j]), model["keep"][j]))):
                    for _try in range(50):
                        k = rng.integers(0, len(model["site_positions"][j]))
                        st = int(round(model["site_positions"][j][k] * (L - w)))
                        if not taken[st:st + w].any():
                            break
                    else:
                        continue
                    sd = int(model["site_strands"][j][rng.integers(0, len(model["site_strands"][j]))])
                    b = (p.cumsum(axis=0) > rng.random(w)[None, :]).argmax(axis=0).astype(np.uint8)
                    if sd:
                        b = (3 - b[::-1]).astype(np.uint8)
                    fx[st:st + w] = b; taken[st:st + w] = True
                    sites[i].append((int(j), st, sd))
        fixed_rows.append(fx)
    codes = [None] * n
    for L in np.unique(lengths):
        idx = np.flatnonzero(lengths == L)
        for a in range(0, len(idx), chunk):
            part = idx[a:a + chunk]
            fx = np.stack([fixed_rows[i] for i in part]) if L else np.zeros((len(part), 0), np.uint8)
            g = _bridge(rng, int(L), fx, model["pi"], model["T"])
            for r, i in enumerate(part):
                codes[i] = g[r]
    return {"sequences": decode(codes), "codes": codes, "sites": [sorted(s, key=lambda x: x[1]) for s in sites],
            "seed": seed}


# ---------------------------------------------------------------- comparison
def _kmer_freq(codes, k):
    cnt = np.zeros(4 ** k)
    for c in codes:
        for s in (c, 3 - c[::-1]):
            s = np.where(s > 3, 4, s)
            if len(s) < k:
                continue
            w = np.lib.stride_tricks.sliding_window_view(s, k)
            ok = (w < 4).all(axis=1)
            cnt += np.bincount((w[ok].astype(np.int64) * (4 ** np.arange(k - 1, -1, -1))).sum(axis=1),
                               minlength=4 ** k)
    return cnt / max(cnt.sum(), 1)


def compare_sequences(real, generated, model=None, k_values=(1, 2, 3, 4, 5, 6), max_sequences=200000):
    """Statistics of real vs generated sequences (each: file path, list of str, or generate_sequences result).

    Returns dict: kmers (per k: pearson r of log frequencies, max |log2 ratio|, most over- and
    under-represented k-mers in generated), gc (real, generated), and with a model: sites (per motif: sites per
    sequence real / generated, fraction on + strand, position histograms (10 bins) real / generated)."""
    if isinstance(generated, dict):
        generated = generated["codes"]
    R, G = _as_codes(real, max_sequences), _as_codes(generated, max_sequences)
    res = {"kmers": {}}
    for k in k_values:
        fr, fg = _kmer_freq(R, k), _kmer_freq(G, k)
        eps = 0.5 / max(1, sum(len(c) for c in R + G))
        lr = np.log2((fg + eps) / (fr + eps))
        names = ["".join("ACGT"[(i >> (2 * (k - 1 - j))) & 3] for j in range(k)) for i in range(4 ** k)]
        o = np.argsort(lr)
        res["kmers"][k] = {"r": float(np.corrcoef(np.log(fr + eps), np.log(fg + eps))[0, 1]),
                           "max_abs_log2_ratio": float(np.abs(lr).max()),
                           "over": [(names[i], float(lr[i])) for i in o[::-1][:5]],
                           "under": [(names[i], float(lr[i])) for i in o[:5]]}
    gc = lambda cs: float(np.mean(np.concatenate([np.isin(c[c < 4], (1, 2)) for c in cs])))
    res["gc"] = {"real": gc(R), "generated": gc(G)}
    if model is not None:
        res["sites"] = {}
        for j, name in enumerate(model["names"]):
            lp, cut, w = model["logodds"][j], model["cutoffs"][j], model["logodds"][j].shape[1]
            st = {}
            for lab, cs in (("real", R), ("generated", G)):
                s = _site_scan(cs, lp, cut)
                pos = [a / max(1, len(cs[k]) - w) for k, x in enumerate(s) for a, _, _ in x]
                strands = [d for x in s for _, d, _ in x]
                st[lab] = {"per_sequence": float(np.mean([len(x) for x in s])),
                           "plus_fraction": float(1 - np.mean(strands)) if strands else float("nan"),
                           "positions": np.histogram(pos, bins=10, range=(0, 1))[0]}
            res["sites"][name] = st
    return res


# ---------------------------------------------------------------- keep features (ADDED)
def read_pfm(path):
    """4-row matrix file (rows A C G T; tab/space separated; non-numeric tokens such as 'A' or '[' ignored),
    e.g. genint's background PFM -> 4 x L array"""
    rows = []
    for line in open(path):
        v = []
        for tok in line.replace("[", " ").replace("]", " ").split():
            try:
                v.append(float(tok))
            except ValueError:
                pass
        if v:
            rows.append(v)
    if len(rows) != 4 or len({len(r) for r in rows}) != 1:
        raise ValueError("%s: expected 4 rows of equal length" % path)
    return np.array(rows)


def read_adm(path):
    """Adjacent dinucleotide model (.adm, MODER2 format; Toivonen et al. 2020): 16 rows 'p ... ADM_DI XY' =
    P(Y at position j+1 | X at j) for j = 0..k-2, then 4 rows 'p ... ADM_MONO_X' = base frequencies at each of
    the k positions. -> {"mono": 4 x k, "trans": 16 x (k-1)} (rows of trans: XY = AA AC .. TT)"""
    di, mono = {}, {}
    for line in open(path):
        f = line.split()
        if len(f) >= 3 and f[-2] == "ADM_DI":
            di[f[-1]] = [float(x) for x in f[:-2]]
        elif len(f) >= 2 and f[-1].startswith("ADM_MONO_"):
            mono[f[-1][-1]] = [float(x) for x in f[:-1]]
    keys = [a + b for a in "ACGT" for b in "ACGT"]
    if sorted(di) != sorted(keys) or sorted(mono) != list("ACGT"):
        raise ValueError("%s: not an .adm file (16 ADM_DI rows and 4 ADM_MONO rows expected)" % path)
    t = np.array([di[k] for k in keys]); m = np.array([mono[b] for b in "ACGT"])
    if t.shape[1] != m.shape[1] - 1:
        raise ValueError("%s: ADM_DI rows need one column fewer than ADM_MONO rows" % path)
    return {"mono": m, "trans": t}


def write_adm(path, adm):
    """write {"mono": 4 x k, "trans": 16 x (k-1)} as an .adm file (MODER2 format, 3 decimals as MODER2)"""
    keys = [a + b for a in "ACGT" for b in "ACGT"]
    with open(path, "w") as f:
        for i, k in enumerate(keys):
            f.write("\t".join("%.3f" % x for x in adm["trans"][i]) + "\tADM_DI\t%s\n" % k)
        for i, b in enumerate("ACGT"):
            f.write("\t".join("%.3f" % x for x in adm["mono"][i]) + "\tADM_MONO_%s\n" % b)


def _kf_lib():
    import ctypes
    from . import _lib
    f = _lib.tss_keep_features
    if f.argtypes is None:
        P = ctypes.c_void_p
        f.argtypes = [P, P, ctypes.c_int, P, P, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_int,
                      ctypes.c_int, ctypes.c_int, ctypes.c_int, P, P, ctypes.c_int,
                      ctypes.c_int, ctypes.c_int, ctypes.c_uint64, ctypes.c_int,
                      P, P, P, P, P, P, ctypes.c_long]
        f.restype = ctypes.c_long
    return f


def keep_features(sequences, motifs, pvalue=3.5, threshold="random", protect_flanks=0, randomize="model",
                  background=None, order=1, position_specific=False, rescan=True, max_attempts=10000, seed=0,
                  threads=None):
    """genint-PWM -keepfeatures, in C: keep every motif match in each read and redraw all other bases.

    sequences   file (FASTA or one per line) or list of str
    motifs      list of 4 x w count/frequency matrices, autoseed motif dicts ("counts"), or a
                fit_generative_model model (its motifs)
    pvalue      -log10 p of a match (genint's 4th argument; 3.5 = p 10^-3.5)
    threshold   "random" (genint default: probabilistic match, Scaled_probability) or "fixed" (genint -threshold)
    protect_flanks  also keep this many bases on each side of each match (genint -protect_flanks=N)
    randomize   how the other bases are redrawn:
                "model"    from a background model (below)
                "shuffle"  mononucleotide shuffle of the read's other bases (exact base counts per read)
                "dinucleotide_shuffle"  dinucleotide shuffle of each stretch of other bases with the kept base on
                           each side fixed (exact dinucleotide counts per read; a stretch at the read start keeps
                           its first base)
    background  for "model": None = estimated from the reads' bases outside matches (Laplace +1), with `order`
                (0 = base frequencies, 1 = dinucleotide Markov chain) and `position_specific` (all reads of equal
                length); or a .adm file / read_adm() dict (position-specific, order 1); a PFM file (4 rows, e.g.
                genint's 80bak.pfm) or 4 x L array (position-specific, order 0; the read length must equal L);
                4 base frequencies (order 0) or a 4 x 4 dinucleotide count/frequency table (order 1) for all
                positions. Order 1 is sampled exactly conditional on the kept bases on both sides.
    rescan      as genint (default on): redraw a read until no window containing a redrawn base matches
                (fresh thresholds), up to max_attempts (genint -nofilter = rescan=False)
    Non-ACGT bases are kept and never part of a match. Results depend only on seed (not on threads).
    Returns dict: sequences (list of str), kept (per read uint8 array: 0 redrawn, 1 kept feature/flank, 2 kept
    non-ACGT), features (per read list of (motif index, start, strand 0 = +, 1 = -)), attempts, limit_reached
    (per read), background (the model used, for "model": {"mono", "trans"} or None)."""
    import os
    codes = _as_codes(sequences)
    n = len(codes)
    if isinstance(motifs, dict) and "probs" in motifs:
        mats = list(motifs["probs"])
    else:
        mats = [np.asarray(m["counts"] if isinstance(m, dict) else m, float) for m in motifs]
    pw, flat = [], []
    for m in mats:
        m = np.asarray(m, float)
        if m.ndim != 2 or m.shape[0] != 4 or m.shape[1] < 1:
            raise ValueError("motif must be a 4 x width matrix (rows A C G T)")
        m = np.maximum(m, 0)
        tot = m.sum(axis=0)
        if (tot <= 0).any():
            raise ValueError("motif has an all-zero column")
        flat.append((m / tot).ravel()); pw.append(m.shape[1])
    if threshold not in ("random", "fixed"):
        raise ValueError('threshold must be "random" or "fixed"')
    modes = {"model": 0, "shuffle": 1, "dinucleotide_shuffle": 2}
    if randomize not in modes:
        raise ValueError('randomize must be "model", "shuffle" or "dinucleotide_shuffle"')
    mode = modes[randomize]
    lengths = np.array([len(c) for c in codes], np.int64)
    est, Lm, ordr = 0, 0, int(order)
    mono = trans = None
    if mode == 0:
        bg = background
        if isinstance(bg, (str, bytes, os.PathLike)):
            bg = read_adm(bg) if str(bg).endswith(".adm") else read_pfm(bg)
        if bg is None:
            est = 1
            if ordr not in (0, 1):
                raise ValueError("order must be 0 or 1")
            if position_specific:
                if len(set(lengths.tolist())) != 1:
                    raise ValueError("position_specific needs reads of equal length")
                Lm = int(lengths[0])
                if ordr == 1 and Lm < 2:
                    raise ValueError("position-specific order 1 needs reads of length >= 2")
            mono = np.zeros(4 * max(Lm, 1)); trans = np.zeros(16 * max(Lm - 1, 1))
        elif isinstance(bg, dict):
            m, t = np.asarray(bg["mono"], float), np.asarray(bg["trans"], float)
            if m.shape[0] != 4 or t.shape != (16, m.shape[1] - 1) or m.shape[1] < 2:
                raise ValueError("ADM: mono 4 x k and trans 16 x (k-1), k >= 2")
            ordr, Lm, mono, trans = 1, m.shape[1], m.ravel().copy(), t.ravel().copy()
        else:
            a = np.asarray(bg, float)
            if a.shape == (4,):
                ordr, Lm, mono, trans = 0, 0, a / a.sum(), np.full(16, 0.25)
            elif a.shape == (4, 4):
                ordr, Lm = 1, 0
                mono = a.sum(axis=1) / a.sum()
                trans = (a / np.maximum(a.sum(axis=1, keepdims=True), 1e-300)).ravel()
            elif a.ndim == 2 and a.shape[0] == 4:
                ordr, Lm = 0, a.shape[1]
                mono = (a / np.maximum(a.sum(axis=0), 1e-300)).ravel(); trans = np.full(16, 0.25)
            else:
                raise ValueError("background: 4 values, 4 x 4 table, 4 x L matrix, .adm/.pfm file or ADM dict")
        if Lm and (lengths != Lm).any():
            raise ValueError("position-specific background of length %d: all reads must have that length" % Lm)
    if mono is None:
        mono, trans = np.full(4, 0.25), np.full(16, 0.25)
    mono = np.ascontiguousarray(mono, float); trans = np.ascontiguousarray(trans, float)
    off = np.zeros(n + 1, np.int64); off[1:] = np.cumsum(lengths)
    seq = np.ascontiguousarray(np.concatenate(codes) if n else np.zeros(0, np.uint8), np.uint8)
    seq = np.minimum(seq, 4).astype(np.uint8)
    pwm = np.ascontiguousarray(np.concatenate(flat) if flat else np.zeros(1), float)
    pwa = np.ascontiguousarray(pw if pw else [1], np.int32)
    out = np.zeros(max(len(seq), 1), np.uint8); mask = np.zeros(max(len(seq), 1), np.uint8)
    att = np.zeros(max(n, 1), np.int32); lim = np.zeros(max(n, 1), np.uint8); nfe = np.zeros(max(n, 1), np.int32)
    nthreads = threads or os.cpu_count() or 1
    f = _kf_lib()
    cap = max(1024, 4 * n)
    while True:
        feat = np.zeros(4 * cap, np.int32)
        P = lambda a: a.ctypes.data
        rc = f(P(seq), P(off), n, P(pwm), P(pwa), len(pw), 10.0 ** (-float(pvalue)), int(threshold == "fixed"),
               int(protect_flanks), mode, ordr, Lm, P(mono), P(trans), est, int(bool(rescan)), int(max_attempts),
               int(seed) & 0xFFFFFFFFFFFFFFFF, int(nthreads), P(out), P(mask), P(att), P(lim), P(nfe), P(feat), cap)
        if rc < 0:
            raise RuntimeError("tss_keep_features failed (%d)" % rc)
        if rc <= cap:
            break
        cap = int(rc)                                  # rerun with room for all features (same seed: same result)
    feat = feat[:4 * rc].reshape(-1, 4)
    feats = [[] for _ in range(n)]
    for r, m, st, sd in feat:
        feats[r].append((int(m), int(st), int(sd)))
    oc = [out[off[i]:off[i + 1]].copy() for i in range(n)]
    used = None
    if mode == 0:
        if ordr == 1:
            T = max(Lm - 1, 1)
            used = {"mono": mono.reshape(4, -1), "trans": trans.reshape(16, T)}
        else:
            used = {"mono": mono.reshape(4, -1), "trans": None}
    return {"sequences": decode(oc), "kept": [mask[off[i]:off[i + 1]].copy() for i in range(n)], "features": feats,
            "attempts": att[:n].copy(), "limit_reached": lim[:n].astype(bool), "background": used}
