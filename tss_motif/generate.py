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
