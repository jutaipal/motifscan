"""De novo motifs from model attributions (DeepLIFT / DeepSHAP / in silico mutagenesis), without seqlet
clustering or alignment (as TF-MoDISco does): the bases a model relies on (high attribution, padded by flanks)
are the signal, the rest of the same sequences the background, and autoseed (k-mer seeds, extension,
multinomial PWMs from all sites within `mismatches` of the seed) runs on them. Counts stay integers, so
autoseed's enrichment statistics hold. sign="negative" mines motifs with negative attribution (repressors).
"""
import ctypes
import itertools
import os
import re

import numpy as np

from . import _lib
from .autoseed import autoseed, merged_svg
from .similarity import motif_similarity, similarity_as_autoseed

__all__ = ["attribution_motifs", "attribution_regions", "load_attributions"]

_lib.tss_mem_register.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_long]
_lib.tss_mem_register.restype = ctypes.c_int
_lib.tss_mem_unregister.argtypes = [ctypes.c_char_p]
_lib.tss_mem_unregister.restype = None

_ACGT = np.frombuffer(b"ACGT", np.uint8)
_ACGT_SET = frozenset("ACGT")
_ACGT_RUN = re.compile(r"[ACGT]+")


def _onehot_to_str(x):
    """N x L x 4 one-hot -> list of strings (all-zero columns -> N)"""
    x = np.asarray(x)
    idx = x.argmax(axis=2)
    out = np.where(x.max(axis=2) > 0, _ACGT[idx], ord("N")).astype(np.uint8)
    return [r.tobytes().decode() for r in out]


def _as_nl4(x, n, length):
    """N x L x 4 or N x 4 x L -> N x L x 4"""
    x = np.asarray(x, np.float64)
    if x.ndim == 3 and x.shape[1] == 4 and x.shape[2] != 4:
        x = x.transpose(0, 2, 1)
    if x.shape != (n, length, 4):
        raise ValueError("expected %d x %d x 4 (or x 4 x L), got %s" % (n, length, x.shape))
    return x


def _project(sequences, scores):
    """-> (list of sequence strings, N x L contribution of the observed base)"""
    if isinstance(sequences, np.ndarray) and sequences.ndim == 3:
        oh = sequences.transpose(0, 2, 1) if sequences.shape[1] == 4 and sequences.shape[2] != 4 else sequences
        seqs = _onehot_to_str(oh)
    else:
        seqs = [(s.decode() if isinstance(s, bytes) else str(s)).upper() for s in sequences]
    n = len(seqs)
    length = max(len(s) for s in seqs)
    sc = np.asarray(scores, np.float64)
    if sc.ndim == 2:                                   # already the observed base's contribution
        if sc.shape[0] != n or any(len(s) > sc.shape[1] for s in seqs):
            raise ValueError("scores %s do not match %d sequences of length <= %d" % (sc.shape, n, length))
        return seqs, sc
    if any(len(s) != length for s in seqs):
        raise ValueError("N x L x 4 scores need sequences of equal length")
    sc = _as_nl4(sc, n, length)                        # hypothetical (or projected) scores: take the observed base
    codes = np.frombuffer("".join(seqs).encode(), np.uint8).reshape(n, length)
    lut = np.full(256, -1, np.int64)
    lut[_ACGT] = np.arange(4)
    b = lut[codes]
    proj = np.take_along_axis(sc, np.maximum(b, 0)[..., None], axis=2)[..., 0]
    proj[b < 0] = 0.0
    return seqs, proj


def load_attributions(path, scores_key=None, seq_key=None):
    """Read attributions: chromBPNet / BPNet / TF-MoDISco .h5 ('raw/seq' one-hot and 'shap/seq' hypothetical
    scores, N x 4 x L) or .npz / .npy pairs (keys given). -> (one-hot N x L x 4, scores N x L x 4)."""
    if str(path).endswith((".h5", ".hdf5")):
        import h5py
        with h5py.File(path, "r") as f:
            x = np.asarray(f[seq_key or "raw/seq"])
            s = np.asarray(f[scores_key or "shap/seq"])
    else:
        d = np.load(path)
        x, s = np.asarray(d[seq_key or "seq"]), np.asarray(d[scores_key or "scores"])
    if x.ndim == 3 and x.shape[1] == 4 and x.shape[2] != 4:
        x, s = x.transpose(0, 2, 1), s.transpose(0, 2, 1)
    return x, s


def attribution_regions(contrib, sign=1, top_fraction=0.05, window=5, flank=10, threshold=None):
    """Signal intervals from per-base contributions (N x L, observed base): sign * contribution summed over
    `window` bases must reach `threshold` (default: the top `top_fraction` of all positions, and > 0); each
    such window is kept, padded by `flank` bases each side (motif flanks), overlapping intervals merged.
    -> (list of (seq index, start, end), threshold used)."""
    c = np.nan_to_num(np.asarray(contrib, np.float64)) * (1.0 if sign >= 0 else -1.0)
    w = int(window)
    if w < 1:
        raise ValueError("window must be >= 1")
    n, length = c.shape
    cs = np.concatenate([np.zeros((n, 1)), np.cumsum(c, axis=1)], axis=1)
    if length < w:
        return [], threshold
    sm = cs[:, w:] - cs[:, :-w]                        # sm[i, j] = sum of c[i, j:j+w]
    if threshold is None:
        threshold = float(np.quantile(sm, 1.0 - float(top_fraction)))
    threshold = max(float(threshold), np.finfo(float).tiny)
    out = []
    for i in range(n):
        hit = np.flatnonzero(sm[i] >= threshold)
        if hit.size == 0:
            continue
        st = np.maximum(hit - int(flank), 0)
        en = np.minimum(hit + w + int(flank), length)
        a, b = st[0], en[0]
        for s, e in zip(st[1:], en[1:]):
            if s <= b:
                b = max(b, e)
            else:
                out.append((i, int(a), int(b)))
                a, b = s, e
        out.append((i, int(a), int(b)))
    return out, threshold


def _run(seqs, intervals, coords, genome, kw, mem_path):
    if genome is not None:
        names = [str(c[0]) for c in coords]
        off = [int(c[1]) for c in coords]
    else:
        names = ["s%d" % i for i in range(len(seqs))]
        off = [0] * len(seqs)
    reg = {}
    for i, a, b in intervals:
        r = reg.setdefault(names[i], ([], []))
        r[0].append(off[i] + a); r[1].append(off[i] + b)
    if not reg:
        return None
    reg = {k: (np.array(a, np.int64), np.array(b, np.int64)) for k, (a, b) in reg.items()}
    if genome is not None:
        bg_reg = {}
        for i, s in enumerate(seqs):
            r = bg_reg.setdefault(names[i], ([], []))
            r[0].append(off[i]); r[1].append(off[i] + len(s))
        bg_reg = {k: (np.array(a, np.int64), np.array(b, np.int64)) for k, (a, b) in bg_reg.items()}
        return autoseed(genome, genome, signal_regions=reg, background_regions=bg_reg, background_exclude=reg,
                        **kw)
    return autoseed(mem_path, mem_path, signal_regions=reg, background_exclude=reg, **kw)


_MEM_NAME = b"tss_attribution"                     # tests register their own buffer under this name
_MEM_PATH = "mem:tss_attribution"
_mem_counter = itertools.count()


def attribution_motifs(sequences, scores, sign="positive", top_fraction=0.05, window=5, flank=10, threshold=None,
                       genome=None, coords=None, model=None, n_test=500, rng_seed=0, min_fold_per_bp=1.2,
                       **autoseed_options):
    """De novo motifs from attributions.

    sequences: list of strings, or one-hot N x L x 4 (or N x 4 x L); scores: N x L contribution of the observed
    base, or N x L x 4 (N x 4 x L) hypothetical / projected scores (the observed base is taken).
    sign: "positive" (activators), "negative" (attribution sign inverted: repressors), or "both".
    Signal = bases in windows of `window` bases whose sign-oriented summed attribution reaches `threshold`
    (default: top `top_fraction` of positions), padded by `flank` bases; background = the rest of the same
    sequences (so model-learned composition such as GC is matched). autoseed (all options accepted, e.g.
    min_k, max_k, top_n, threads, dinucleotide_correction) then finds seeds, extends them and builds PWMs from
    all sites within `mismatches` of each seed.
    genome + coords (one (chrom, start) per sequence): count on the genome file instead of in memory
    (sequences must match the genome there).
    Defaults differing from autoseed: count_threshold scaled to the signal size, 100 x sqrt(signal bp / 4 Mb)
    within 20..100 (autoseed's 100 is for 4 Mb); min_fold 2. min_fold_per_bp: a motif's sites per bp in the
    signal over sites per bp in the background must reach this (default 1.2; motif["fold_per_bp"]). autoseed's
    fold uses lambda, the background share of the signal, which is low when one motif dominates the windows;
    then motifs not enriched (or depleted) per bp could pass. Rejected ones are in result["rejected"].
    model: optional function, one-hot array (n, 4, L) -> model output (n,), e.g.
    lambda x: net(torch.tensor(x)).detach().numpy(). Each motif's consensus (most frequent base per column) is
    planted in the middle of n_test dinucleotide-shuffled input sequences and every motif and flank position
    (5 each side) mutated to each base: motif["model_effect"] = mean output change from planting (negative for
    a repressor), motif["model_effect_se"], motif["model_pwm"] (4 x (w + 10), softmax of the mean output over
    the four bases at each position, flanks included; of minus the output in the negative pass),
    motif["sign_conflict"] = True if the effect has the opposite sign to the pass (e.g. a repressor that also
    occurs in high-attribution windows).
    The model matrix is compared with the reads' matrix (wide_counts: same columns, motif + 5 flanks each side):
    it is rescaled (model_pwm ** beta, one beta for all columns) to the reads' mean information content over the
    motif columns -> motif["model_pwm_scaled"], motif["model_similarity"] (motifsimilarity, motif columns),
    motif["model_differs_columns"] (motif columns where reads and model prefer different bases, each preferring
    its base >= 2-fold over the other's), motif["model_flank_columns"] (flank columns informative in the model,
    >= 0.3 bits, but not in the reads, < 0.15 bits; 0-based in wide_counts) and motif["model_differs"] (any
    differing column, or model_similarity below similarity_cutoff). Meaningful only for motifs with a clear
    model_effect: the model learned a related but different motif, or the reads' sites are suboptimal.
    Returns {"positive": result, "negative": result} (autoseed results, None if no signal interval), each with
    "intervals" and "threshold"; with sign="both", a negative motif whose similarity to a positive motif exceeds
    similarity_cutoff, or whose seed differs from a positive motif's seed by <= 1 base (either strand; >= 7 specific
    positions compared, so short or degenerate seeds are not flagged by chance), gets
    motif["similar_to_positive"] (likely mismatched activator sites, not a repressor); otherwise None."""
    if sign not in ("positive", "negative", "both"):
        raise ValueError('sign must be "positive", "negative" or "both"')
    if genome is not None and (coords is None or len(coords) != len(sequences)):
        raise ValueError("genome needs coords: one (chrom, start) per sequence")
    seqs, contrib = _project(sequences, scores)
    kw = dict(autoseed_options)
    if genome is None:
        kw.setdefault("dinucleotide_correction", False)   # background = same sequences (see GUIDE)
    kw.setdefault("min_fold", 2.0)                        # ADDED: removes composition-level seeds (poly-G etc.)
    kw.setdefault("suppress_microsatellites", False)      # ADDED: this run counts on regions, where
    #                                                       masking cannot apply; asking for it would
    #                                                       only warn. Pass it explicitly to override.
    auto_ct = "count_threshold" not in kw
    buf = None
    mem_name = ("att%d_%d" % (os.getpid(), next(_mem_counter))).encode()
    if genome is None:
        buf = "".join(">s%d\n%s\n" % (i, s) for i, s in enumerate(seqs)).encode()
        if _lib.tss_mem_register(mem_name, buf, len(buf)):
            raise RuntimeError("could not register in-memory sequences")
    out = {}
    try:
        for name, sg in (("positive", 1), ("negative", -1)):
            if sign not in (name, "both"):
                continue
            iv, t = attribution_regions(contrib, sg, top_fraction, window, flank, threshold)
            if auto_ct:                                   # ADDED: scaled to the signal size (100 at 4 Mb)
                bp = sum(b - a for _, a, b in iv)
                kw["count_threshold"] = int(min(100, max(20, round(100 * (bp / 4e6) ** 0.5))))
            r = _run(seqs, iv, coords, genome, kw, "mem:" + mem_name.decode())
            if r is not None:
                r["intervals"], r["threshold"] = iv, t
                sbp = sum(b - a for _, a, b in iv)        # ADDED: per-bp enrichment (see min_fold_per_bp)
                ratio = (sum(len(s) for s in seqs) - sbp) / max(sbp, 1)
                keep = []
                for m in r["motifs"]:
                    rc = m["refined_counts"]
                    m["fold_per_bp"] = float(rc["signal"] * ratio / rc["background"]) if rc["background"] else float("inf")
                    if min_fold_per_bp is None or m["fold_per_bp"] >= min_fold_per_bp:
                        keep.append(m)
                    else:
                        r["rejected"].append({"original_seed": m["original_seed"], "reason": "low enrichment per bp",
                                              "fold_per_bp": m["fold_per_bp"]})
                if len(keep) != len(r["motifs"]) and r.get("merged_svg") is not None:
                    r["merged_svg"] = merged_svg(keep) if keep else None
                r["motifs"] = keep
                r["count_threshold"] = kw["count_threshold"]
                if model is not None:
                    for m in r["motifs"]:
                        m.update(_model_effect(model, m["counts"], seqs, n_test, rng_seed, sg))
                        e = m["model_effect"]          # ADDED: effect opposite to the pass (e.g. a repressor
                        m["sign_conflict"] = None if e is None else bool(e * sg < 0)   # in the positive pass)
                        if m["model_pwm"] is not None:  # ADDED: motif in the reads vs motif learned by the model
                            m.update(_compare_model(m, kw.get("similarity_cutoff", 0.20)))
            out[name] = r
    finally:
        if buf is not None:
            _lib.tss_mem_unregister(mem_name)
    for m in (out.get("negative") or {}).get("motifs", []):
        m["similar_to_positive"] = None
    if sign == "both" and out.get("positive") and out.get("negative"):
        cut = kw.get("similarity_cutoff", 0.20)
        for m in out["negative"]["motifs"]:
            m["similar_to_positive"] = None
            for j, p in enumerate(out["positive"]["motifs"]):
                sim = float(similarity_as_autoseed(motif_similarity(p["counts"], m["counts"], gapped=6)["gapped"]))
                mm, nc = _seed_mismatches(p["refined_seed"], m["refined_seed"])
                if sim > cut or (mm <= 1 and nc >= 7):
                    m["similar_to_positive"] = {"index": j, "seed": p["refined_seed"], "similarity": sim,
                                                "seed_mismatches": mm, "positions_compared": nc}
                    break
    return out


_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT",
          "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def _seed_mismatches(a, b):
    """-> (fewest mismatches, specific positions compared) between seeds a and b over both strands and all
    offsets that overlap all but at most one base of the shorter seed; mismatch = disjoint IUPAC codes, an
    unoverlapped base counts as a mismatch; specific = both codes at most 2-fold (N, B, D, H, V never count)"""
    comp = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
    best = (len(min(a, b, key=len)), 0)
    for s in (b, b.translate(comp)[::-1]):
        short = len(min(a, s, key=len))
        for off in range(-len(s) + 1, len(a)):
            ov = [(a[i], s[i - off]) for i in range(max(0, off), min(len(a), off + len(s)))]
            if len(ov) < short - 1:
                continue
            mm = sum(not set(_IUPAC.get(x, "ACGT")) & set(_IUPAC.get(y, "ACGT")) for x, y in ov) + short - len(ov)
            nc = sum(len(_IUPAC.get(x, "ACGT")) <= 2 and len(_IUPAC.get(y, "ACGT")) <= 2 for x, y in ov)
            if (mm, -nc) < (best[0], -best[1]):
                best = (mm, nc)
    return best


def _dinuc_shuffle_acgt(s, rng):
    """Exact Altschul & Erickson (1985) dinucleotide shuffle on a pure uppercase ACGT string."""
    if len(s) < 3:
        return s
    while True:
        ed = {c: [] for c in "ACGT"}
        for a, b in zip(s, s[1:]):
            ed[a].append(b)
        last = s[-1]
        for c in ed:
            rng.shuffle(ed[c])
        ok = True                                   # last exits must form a tree rooted at the last base
        for c in "ACGT":
            if c == last or not ed[c]:
                continue
            seen, x = set(), c
            while x != last:
                if x in seen or not ed[x]:
                    ok = False
                    break
                seen.add(x)
                x = ed[x][-1]
            if not ok:
                break
        if ok:
            break
    out, it = [s[0]], {c: iter(v) for c, v in ed.items()}
    for _ in range(len(s) - 1):
        out.append(next(it[out[-1]]))
    return "".join(out)


def _dinuc_shuffle(s, rng):
    """Random sequence with the same dinucleotide counts as s (Eulerian path; Altschul & Erickson 1985).
    Non-ACGT characters (e.g. N from microsatellite masking or lowercase soft-masked repeats) stay in place
    and each contiguous ACGT stretch is dinucleotide-shuffled independently, preserving both the stretch
    length distribution and exact dinucleotide counts of every unmasked segment."""
    if len(s) < 3:
        return s
    if not (set(s) - _ACGT_SET):
        return _dinuc_shuffle_acgt(s, rng)
    return _ACGT_RUN.sub(lambda m: _dinuc_shuffle_acgt(m.group(0), rng), s)


def _model_effect(model, counts, seqs, n_test, seed, sign=1, fl=5):
    rng = np.random.default_rng(seed)
    length = min(len(s) for s in seqs)
    cons = np.asarray(counts).argmax(axis=0)
    w = len(cons)
    if w + 2 * fl > length:
        return {"model_effect": None, "model_effect_se": None, "model_pwm": None}
    pick = rng.choice(len(seqs), size=min(int(n_test), len(seqs)), replace=False)
    bg = [_dinuc_shuffle(seqs[i][:length], rng) for i in pick]
    lut = np.full(256, 0, np.int64)
    lut[_ACGT] = np.arange(4)
    x = np.eye(4, dtype=np.float32)[lut[np.frombuffer("".join(bg).encode(), np.uint8)].reshape(len(bg), length)]
    x = x.transpose(0, 2, 1).copy()                 # n x 4 x L
    st = (length - w - 2 * fl) // 2
    f_bg = _model_output(model, x)
    x[:, :, st + fl:st + fl + w] = np.eye(4, dtype=np.float32)[cons].T[None]
    f_pl = _model_output(model, x)
    eff = f_pl - f_bg
    d = np.zeros((4, w + 2 * fl))
    for j in range(w + 2 * fl):
        for b in range(4):
            y = x.copy()
            y[:, :, st + j] = 0.0
            y[:, b, st + j] = 1.0
            d[b, j] = float(np.mean(_model_output(model, y)))
    d = d * sign                                    # ADDED: negative pass: lower output = preferred base
    pwm = np.exp(d - d.max(axis=0))
    pwm /= pwm.sum(axis=0)
    return {"model_effect": float(eff.mean()), "model_effect_se": float(eff.std(ddof=1) / np.sqrt(len(eff))),
            "model_pwm": pwm}


def _ic(f):
    f = np.clip(f, 1e-12, 1.0)
    return 2.0 + (f * np.log2(f)).sum(axis=0)


def _model_output(model, x):
    """ADDED: the model's output for a batch, as one finite scalar per sequence. A model with several heads
    used to be flattened and averaged silently, which mixed its outputs into one effect size."""
    out = np.asarray(model(x), np.float64)
    if out.shape not in ((len(x),), (len(x), 1)):       # checked before any reshape, so (n, 3) cannot pass
        raise ValueError("model must return one value per sequence: expected shape (%d,) or (%d, 1), got %s"
                         % (len(x), len(x), (tuple(out.shape),)))
    v = out.reshape(len(x))
    if not np.isfinite(v).all():
        raise ValueError("model returned non-finite values")
    return v


def _compare_model(m, similarity_cutoff, fl=5):
    """ADDED: reads' matrix (wide_counts) vs model matrix (model_pwm), same columns; see attribution_motifs"""
    w = m["counts"].shape[1]
    if np.shape(m["wide_counts"]) != (4, w + 2 * fl) or np.shape(m["model_pwm"]) != (4, w + 2 * fl):
        return {"model_pwm_scaled": None, "model_beta": None, "model_similarity": None,
                "model_differs_columns": None, "model_flank_columns": None, "model_differs": None}
    dw = np.asarray(m["wide_counts"], np.float64) + 0.5
    dw /= dw.sum(axis=0)
    dc = dw[:, fl:fl + w]
    lp = np.log(np.clip(np.asarray(m["model_pwm"], np.float64), 1e-300, None))
    lp -= lp.max(axis=0)

    def power(b, cols):
        q = np.exp(b * lp[:, cols])
        return q / q.sum(axis=0)
    target = _ic(dc).mean()
    lo, hi = np.log(1e-3), np.log(1e3)                 # IC of pm ** b rises with b: bisection on log b
    for _ in range(60):
        b = np.exp((lo + hi) / 2)
        if _ic(power(b, slice(fl, fl + w))).mean() < target:
            lo = np.log(b)
        else:
            hi = np.log(b)
    Q = power(b, slice(None))
    qc = Q[:, fl:fl + w]
    sim = float(similarity_as_autoseed(motif_similarity(dc * 1000, qc * 1000)["gapped"]))
    cols = []
    for j in range(w):
        a, c = int(dc[:, j].argmax()), int(qc[:, j].argmax())
        if a != c and dc[a, j] >= 2 * dc[c, j] and qc[c, j] >= 2 * qc[a, j]:
            cols.append(j)
    icd, icq = _ic(dw), _ic(Q)
    flank = [j for j in list(range(fl)) + list(range(fl + w, 2 * fl + w)) if icq[j] >= 0.3 and icd[j] < 0.15]
    return {"model_pwm_scaled": Q, "model_beta": float(b), "model_similarity": sim, "model_differs_columns": cols,
            "model_flank_columns": flank, "model_differs": bool(cols) or sim < similarity_cutoff}
