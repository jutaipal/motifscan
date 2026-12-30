"""Syntax-aware biophysical generative model (genint-syntax, v2).

Extends the v1 Markov+PWM generator in generate.py to preserve:
  1. Individual motif occurrence AND calibrated affinity distributions (PFM, Boltzmann tilt,
     or Fermi-Dirac saturation deconvolved against exact Markov-background score DP).
  2. Motif co-occurrence — both empirical joint count-vector resampling AND a regularized
     parametric Ising / log-linear co-occurrence model with explicit pairwise weights J_AB.
  3. Pairwise motif spacing and 4-way relative orientation (++, +-, -+, --), with exact
     reverse-complement symmetry (stranded=False) or strand-specific syntax (stranded=True).
  4. Anchor-relative positioning (e.g. TSS, peak center, or per-sequence coordinates) via a
     two-scale Empirical-Bayes model (smooth envelope + 1-bp sharp excess for TATA/Inr/DPE).
  5. Weak-match hierarchical smoothing for sparse pairs: posterior-weighted strong-strong,
     strong-anchor+weak-partner, and weak-weak pooling with analytical null subtraction and
     two-scale Gamma-Poisson Empirical-Bayes shrinkage (plus posterior variance tracking for
     downstream optimal experimental design).
  6. Motif overlaps (negative spacing d < 0) via Boltzmann energy summation over overlapping
     PWM/ADM columns, and optional 3D structural priors from TFin3D .pfmc2/.admc2 records
     (steric clash exclusion + grazing-contact cooperativity).

Pure NumPy (zero PyTorch/SciPy dependency). Seeded and deterministic.
"""
from __future__ import annotations

import math
import os
from pathlib import Path

import numpy as np

from .generate import _as_codes, _bridge, decode, markov_fit, read_adm, read_pfm

# --------------------------------------------------------------------------- motif parsing & scoring

_DEFAULT_B_RISE = 3.38
_DEFAULT_B_TWIST = 34.3
_DEFAULT_RG_A = 11.0


def parse_pfmc2(path_or_obj, name=None):
    """Parse a TFin3D .pfmc2 / .admc2 (or .pfmc3 / .admc3) file into a motif dict.

    Works standalone without importing TFin3D (pure NumPy), and also accepts an already-loaded
    TFin3D Pfmc2Record object. Returns a dict with keys:
      name, kind ('pwm' or 'adm'), counts (4xW), probs (4xW), optional adm ({mono, trans}),
      and optional struct3d ({pfm_position, phi_deg, r_A, z_A, rg_A}).
    """
    if hasattr(path_or_obj, "counts") and hasattr(path_or_obj, "pfm_position"):
        rec = path_or_obj
        counts = np.asarray(rec.counts, dtype=float)
        out = {
            "name": name or getattr(rec, "name", "motif"),
            "counts": counts,
            "struct3d": {
                "pfm_position": float(rec.pfm_position),
                "phi_deg": float(rec.phi_deg),
                "r_A": float(rec.r_A),
                "z_A": float(rec.z_A),
                "rg_A": float(getattr(rec, "rg_A", _DEFAULT_RG_A)),
            },
        }
        dinuc = getattr(rec, "dinuc", None)
        if dinuc is not None and hasattr(dinuc, "joint"):
            # Convert TFin3D Admc2DinucBlock joint (16, W-1) into conditional P(b|a)
            joint = np.asarray(dinuc.joint, dtype=float)
            W = counts.shape[1]
            mono = _normalize_cols(counts)
            trans = _joint_to_cond_trans(joint)
            out["adm"] = {"mono": mono, "trans": trans}
            out["kind"] = "adm"
        else:
            out["kind"] = "pwm"
        return out

    p = Path(path_or_obj)
    lines = [ln.rstrip("\n") for ln in open(p) if ln.strip()]
    if len(lines) < 4:
        raise ValueError(f"{p}: too few rows for pfmc2/admc2")

    def _floats(row_str):
        vals = []
        for tok in row_str.split("\t"):
            tok = tok.strip()
            if tok == "" or tok.upper() == "ND":
                vals.append(float("nan"))
            else:
                try:
                    vals.append(float(tok))
                except ValueError:
                    vals.append(float("nan"))
        return vals

    counts = np.array([_floats(lines[i]) for i in range(4)], dtype=float)
    W = counts.shape[1]
    out = {"name": name or p.stem, "counts": counts, "kind": "pwm"}

    # Detect format by row count (v0.1=21, v0.2=23, v0.3=25 or 27, admc2=44, pfmc3=29, admc3=45)
    n_rows = len(lines)
    geom_row = None
    if n_rows in (21, 23, 25, 27, 44):
        geom_row = 16  # 0-indexed Row 17
    elif n_rows in (29, 45):
        geom_row = 20  # 0-indexed Row 21
    if geom_row is not None and geom_row < n_rows:
        g = _floats(lines[geom_row])
        if len(g) >= 4 and all(np.isfinite(g[:4])):
            out["struct3d"] = {
                "pfm_position": float(g[0]),
                "phi_deg": float(g[1]),
                "r_A": float(g[2]),
                "z_A": float(g[3]),
                "rg_A": _DEFAULT_RG_A,
            }
    # ADMC2 (44 rows: rows 29..44 are 16 x (W-1) joint dinucleotides, 0-indexed 28..43)
    # ADMC3 (45 rows: rows 30..45 are 16 x (W-1), 0-indexed 29..44)
    dinuc_start = 28 if n_rows == 44 else (29 if n_rows == 45 else None)
    if dinuc_start is not None and W >= 2:
        joint = np.array([_floats(lines[dinuc_start + k]) for k in range(16)], dtype=float)
        if joint.shape == (16, W - 1) and np.all(np.isfinite(joint)):
            mono = _normalize_cols(counts)
            trans = _joint_to_cond_trans(joint)
            out["adm"] = {"mono": mono, "trans": trans}
            out["kind"] = "adm"
    return out


def _normalize_cols(mat, pseudocount=0.01):
    m = np.maximum(np.asarray(mat, dtype=float), 0.0)
    tot = m.sum(axis=0, keepdims=True)
    p = np.divide(m, tot, out=np.full_like(m, 0.25), where=tot > 0)
    p = (p + pseudocount) / (1.0 + 4.0 * pseudocount)
    return p


def _joint_to_cond_trans(joint, pseudocount=1e-4):
    """16 x (W-1) joint P(a at j, b at j+1) -> 16 x (W-1) conditional P(b at j+1 | a at j)."""
    j = np.maximum(np.asarray(joint, dtype=float), 0.0)
    W1 = j.shape[1]
    j4 = j.reshape(4, 4, W1) + pseudocount
    denom = j4.sum(axis=1, keepdims=True)
    cond = np.divide(j4, denom, out=np.full_like(j4, 0.25), where=denom > 0)
    return cond.reshape(16, W1)


def _prepare_motif(m, idx, base_freq, bg_trans, pseudocount=0.01):
    """Standardize any motif input (array, autoseed dict, ADM dict, file path, Pfmc2Record)."""
    if isinstance(m, (str, bytes, os.PathLike)):
        s = str(m)
        if s.endswith(".adm"):
            adm = read_adm(s)
            m = {"name": Path(s).stem, "adm": adm, "counts": adm["mono"]}
        elif s.endswith((".pfmc2", ".admc2", ".pfmc3", ".admc3")):
            m = parse_pfmc2(s)
        else:
            m = {"name": Path(s).stem, "counts": read_pfm(s)}
    elif hasattr(m, "counts") and hasattr(m, "pfm_position"):
        m = parse_pfmc2(m)

    if isinstance(m, dict):
        name = m.get("name", f"motif{idx + 1}")
        struct3d = m.get("struct3d", None)
        if "adm" in m and m["adm"] is not None:
            adm = m["adm"]
            mono = _normalize_cols(adm["mono"], pseudocount=pseudocount)
            trans_raw = np.maximum(np.asarray(adm["trans"], dtype=float), 0.0)
            W = mono.shape[1]
            if trans_raw.shape != (16, W - 1):
                raise ValueError(f"ADM {name}: trans shape {trans_raw.shape} != (16, {W - 1})")
            t4 = trans_raw.reshape(4, 4, W - 1) + pseudocount
            t4 /= t4.sum(axis=1, keepdims=True)
            trans = t4.reshape(16, W - 1)
            # Order-1 log-odds relative to background (natural log)
            bg0 = np.maximum(base_freq, 1e-6)
            bg1 = np.maximum(bg_trans, 1e-6)  # 4 x 4: P_bg(b | a)
            llr_init = np.log(mono[:, 0] / bg0)  # (4,)
            llr_step = np.log(t4 / bg1[:, :, None])  # (4, 4, W-1)
            llr_mono = np.log(mono / bg0[:, None])  # (4, W) fallback / diagnostic
            return {
                "name": name,
                "kind": "adm",
                "width": W,
                "probs": mono,
                "trans": trans,
                "llr_mono": llr_mono,
                "llr_init": llr_init,
                "llr_step": llr_step,
                "struct3d": struct3d,
            }
        elif "mono" in m and "trans" in m:
            return _prepare_motif({"name": name, "adm": m, "struct3d": struct3d}, idx, base_freq, bg_trans, pseudocount)
        else:
            counts = np.asarray(m["counts"], dtype=float)
    else:
        name = f"motif{idx + 1}"
        counts = np.asarray(m, dtype=float)
        struct3d = None

    if counts.ndim != 2 or counts.shape[0] != 4 or counts.shape[1] < 1:
        raise ValueError(f"motif {name} must be 4 x W")
    probs = _normalize_cols(counts, pseudocount=pseudocount)
    bg0 = np.maximum(base_freq, 1e-6)
    llr_mono = np.log(probs / bg0[:, None])  # natural log-odds
    return {
        "name": name,
        "kind": "pwm",
        "width": probs.shape[1],
        "probs": probs,
        "trans": None,
        "llr_mono": llr_mono,
        "llr_init": None,
        "llr_step": None,
        "struct3d": struct3d,
    }


def _motif_bg_dinuc(codes):
    """Estimate symmetric order-1 background base_freq (4,) and bg_trans (4, 4) P(b|a)."""
    mono = np.ones(4, dtype=float)
    di = np.ones((4, 4), dtype=float)
    for c in codes:
        for s in (c, 3 - c[::-1]):
            s = np.where((s > 3) | (s < 0), 4, s)
            valid = s < 4
            mono += np.bincount(s[valid], minlength=4)
            if len(s) >= 2:
                ok = (s[:-1] < 4) & (s[1:] < 4)
                if ok.any():
                    idx = s[:-1][ok].astype(np.int64) * 4 + s[1:][ok].astype(np.int64)
                    di += np.bincount(idx, minlength=16).reshape(4, 4)
    base_freq = mono / mono.sum()
    bg_trans = di / di.sum(axis=1, keepdims=True)
    return base_freq, bg_trans


def _score_windows_1seq(seq, motif):
    """Return (fwd_scores, rev_scores) arrays of length L - W + 1; -inf for windows with non-ACGT."""
    L = len(seq)
    W = motif["width"]
    if L < W:
        empty = np.empty(0, dtype=float)
        return empty, empty
    win = np.lib.stride_tricks.sliding_window_view(seq, W)  # (N_win, W)
    ok = (win < 4).all(axis=1)
    fwd = np.full(len(win), -np.inf, dtype=float)
    rev = np.full(len(win), -np.inf, dtype=float)
    if not ok.any():
        return fwd, rev
    w_ok = win[ok]
    w_rc = 3 - w_ok[:, ::-1]
    if motif["kind"] == "pwm":
        llr = motif["llr_mono"]
        cols = np.arange(W)
        fwd[ok] = llr[w_ok, cols].sum(axis=1)
        rev[ok] = llr[w_rc, cols].sum(axis=1)
    else:
        li = motif["llr_init"]
        ls = motif["llr_step"]
        steps = np.arange(W - 1)
        fwd[ok] = li[w_ok[:, 0]] + ls[w_ok[:, :-1], w_ok[:, 1:], steps].sum(axis=1)
        rev[ok] = li[w_rc[:, 0]] + ls[w_rc[:, :-1], w_rc[:, 1:], steps].sum(axis=1)
    return fwd, rev


# --------------------------------------------------------------------------- exact Markov-background score DP

def _exact_bg_score_dist(motif, base_freq, bg_trans, n_bins=320):
    """Exact score distribution P_bg(S) under the order-1 Markov background via DP.

    Returns (bin_centers, bin_probs, bin_edges, score_min, score_max).
    Fast: O(W * 16 * n_bins) ~ < 1 ms per motif.
    """
    W = motif["width"]
    if motif["kind"] == "pwm":
        llr = motif["llr_mono"]
        s_min = float(llr.min(axis=0).sum()) - 0.05
        s_max = float(llr.max(axis=0).sum()) + 0.05
    else:
        li = motif["llr_init"]
        ls = motif["llr_step"]
        s_min = float(li.min() + ls.min(axis=(0, 1)).sum()) - 0.05
        s_max = float(li.max() + ls.max(axis=(0, 1)).sum()) + 0.05
    if s_max <= s_min + 1e-6:
        s_max = s_min + 1.0
    step = (s_max - s_min) / n_bins
    edges = np.linspace(s_min, s_max, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])

    # dp[b, k] = P(base at pos j is b, cumulative score in bin k)
    dp = np.zeros((4, n_bins), dtype=float)
    init_scores = motif["llr_mono"][:, 0] if motif["kind"] == "pwm" else motif["llr_init"]
    for b in range(4):
        k = int(np.clip((init_scores[b] - s_min) / step, 0, n_bins - 1))
        dp[b, k] += base_freq[b]

    for j in range(1, W):
        nxt = np.zeros((4, n_bins), dtype=float)
        for a in range(4):
            row = dp[a]
            if row.sum() <= 0:
                continue
            for b in range(4):
                tr_p = bg_trans[a, b]
                if tr_p <= 0:
                    continue
                delta = motif["llr_mono"][b, j] if motif["kind"] == "pwm" else motif["llr_step"][a, b, j - 1]
                shift = int(round(delta / step))
                if shift == 0:
                    nxt[b] += tr_p * row
                elif shift > 0:
                    if shift < n_bins:
                        nxt[b, shift:] += tr_p * row[: n_bins - shift]
                    nxt[b, -1] += tr_p * row[max(0, n_bins - shift) :].sum()
                else:
                    sh = -shift
                    if sh < n_bins:
                        nxt[b, : n_bins - sh] += tr_p * row[sh:]
                    nxt[b, 0] += tr_p * row[: min(n_bins, sh)].sum()
        dp = nxt

    probs = dp.sum(axis=0)
    tot = probs.sum()
    if tot > 0:
        probs /= tot
    return centers, probs, edges, s_min, s_max


def _score_threshold_for_pvalue(centers, probs, pvalue):
    """Return score threshold S such that P_bg(score >= S) <= 10**(-pvalue)."""
    target = 10.0 ** (-float(pvalue))
    tail = np.cumsum(probs[::-1])[::-1]
    idx = np.flatnonzero(tail <= target)
    if len(idx) == 0:
        return float(centers[-1])
    return float(centers[idx[0]])


# --------------------------------------------------------------------------- scanning & affinity deconvolution

def _scan_motif_hits(codes, motif, weak_thr):
    """Non-overlapping best hits >= weak_thr per sequence for a single motif.

    Returns list (per seq) of (start, strand, score), sorted by start.
    """
    W = motif["width"]
    out = []
    for c in codes:
        L = len(c)
        if L < W:
            out.append([])
            continue
        fwd, rev = _score_windows_1seq(c, motif)
        best = np.maximum(fwd, rev)
        strand = (rev > fwd).astype(np.int8)
        idx = np.flatnonzero(best >= weak_thr)
        if len(idx) == 0:
            out.append([])
            continue
        order = idx[np.argsort(-best[idx], kind="stable")]
        taken = np.zeros(L, dtype=bool)
        hits = []
        for i in order:
            if not taken[i : i + W].any():
                taken[i : i + W] = True
                hits.append((int(i), int(strand[i]), float(best[i])))
        hits.sort(key=lambda x: x[0])
        out.append(hits)
    return out


def _sigmoid(x):
    x = np.clip(x, -40.0, 40.0)
    return 1.0 / (1.0 + np.exp(-x))


def _fit_affinity_deconv(
    hit_scores,
    total_windows_2strand,
    bg_centers,
    bg_probs,
    weak_thr,
    strong_thr,
    affinity_mode="boltzmann",
    beta_prior_sd=0.6,
    mu_prior_sd=3.0,
):
    """Fit deconvolved affinity curve E[N_obs(S)] = N_bg(S) * (1 + gamma * g(S; beta, mu)).

    Deconvolves the full score tail S >= weak_thr against the exact Markov-background DP
    distribution P_bg(S) via regularized Poisson MLE.

    Returns dict with mode, beta, mu, gamma, s_ref, weak_thr, strong_thr, excess_rate_per_win,
    and helper parameters for posterior q(S) and sequence sampling.
    """
    mask = bg_centers >= weak_thr
    if not mask.any():
        mask[-1] = True
    sc = bg_centers[mask]
    bp = bg_probs[mask]
    # Coarsen into up to 32 bins for smooth Poisson MLE
    n_sub = min(32, len(sc))
    edges = np.linspace(float(sc[0]) - 1e-6, float(sc[-1]) + 1e-6, n_sub + 1)
    bin_centers = 0.5 * (edges[:-1] + edges[1:])
    # Aggregate exact bg prob into these bins
    bg_bin_p = np.zeros(n_sub, dtype=float)
    bidx = np.clip(np.searchsorted(edges, sc, side="right") - 1, 0, n_sub - 1)
    np.add.at(bg_bin_p, bidx, bp)
    # Expected background counts in each bin across both strands of all sequences
    n_bg = np.maximum(total_windows_2strand * bg_bin_p, 1e-12)
    # Observed hit counts (note: non-overlapping scan caps at ~1 per window, negligible at tail)
    if len(hit_scores) > 0:
        obs_scores = np.asarray(hit_scores, dtype=float)
        obs_scores = obs_scores[obs_scores >= weak_thr]
        n_obs, _ = np.histogram(obs_scores, bins=edges)
        n_obs = n_obs.astype(float)
    else:
        n_obs = np.zeros(n_sub, dtype=float)

    s_ref = float(strong_thr)
    # Only use bins where background has non-trivial support or observations exist
    valid = (bg_bin_p > 1e-15) | (n_obs > 0)
    xc = bin_centers[valid] - s_ref
    nb = n_bg[valid]
    no = n_obs[valid]

    def _g_fn(dx, mode, beta, mu):
        if mode == "fermi_dirac":
            # Normalized so g(0) = 1 at s_ref
            denom = max(float(_sigmoid(mu)), 1e-8)
            return _sigmoid(beta * dx + mu) / denom
        return np.exp(np.clip(beta * dx, -30.0, 30.0))

    def _neg_log_post(params, mode):
        if mode == "pfm":
            log_gamma = params[0]
            beta = 1.0
            mu = -10.0
        elif mode == "boltzmann":
            log_gamma, log_beta = params
            beta = float(np.exp(np.clip(log_beta, -2.0, 1.5)))
            mu = -10.0
        else:
            log_gamma, log_beta, mu = params
            beta = float(np.exp(np.clip(log_beta, -2.0, 1.5)))
            mu = float(np.clip(mu, -12.0, 12.0))
        gamma = float(np.exp(np.clip(log_gamma, -20.0, 20.0)))
        g = _g_fn(xc, mode, beta, mu)
        lam = np.maximum(nb * (1.0 + gamma * g), 1e-15)
        nll = float(np.sum(lam - no * np.log(lam)))
        # Weakly informative biophysical priors to prevent undersampling overfitting
        pen = 0.0
        if mode in ("boltzmann", "fermi_dirac"):
            pen += 0.5 * (math.log(beta) / beta_prior_sd) ** 2
        if mode == "fermi_dirac":
            pen += 0.5 * ((mu + 2.0) / mu_prior_sd) ** 2
        # Mild shrinkage on extreme gamma when total excess is near zero
        pen += 0.005 * (log_gamma ** 2)
        return nll + pen

    # Quick grid + Nelder-Mead / coordinate search (pure NumPy, deterministic, fast)
    obs_strong = float(np.sum(no[xc >= 0]))
    bg_strong = float(np.sum(nb[xc >= 0]))
    init_gamma = max((obs_strong - bg_strong) / max(bg_strong, 1.0), 1e-4)
    init_lg = math.log(init_gamma)

    if affinity_mode == "pfm":
        grid = np.linspace(max(-12.0, init_lg - 5.0), min(12.0, init_lg + 5.0), 61)
        vals = [_neg_log_post([lg], "pfm") for lg in grid]
        best_lg = float(grid[int(np.argmin(vals))])
        # Refine
        for step in (0.2, 0.05, 0.01):
            cand = [best_lg - step, best_lg, best_lg + step]
            best_lg = float(cand[int(np.argmin([_neg_log_post([c], "pfm") for c in cand]))])
        gamma, beta, mu = math.exp(best_lg), 1.0, -10.0
    elif affinity_mode == "boltzmann":
        best_p = (init_lg, 0.0)
        best_v = _neg_log_post(best_p, "boltzmann")
        for lb in np.linspace(-1.0, 0.8, 13):
            for lg in np.linspace(init_lg - 3.0, init_lg + 3.0, 13):
                v = _neg_log_post((lg, lb), "boltzmann")
                if v < best_v:
                    best_v, best_p = v, (lg, lb)
        lg, lb = best_p
        for step in (0.25, 0.08, 0.02, 0.005):
            improved = True
            while improved:
                improved = False
                for dlg, dlb in ((step, 0), (-step, 0), (0, step), (0, -step), (step, -step), (-step, step)):
                    cand = (lg + dlg, lb + dlb)
                    v = _neg_log_post(cand, "boltzmann")
                    if v < best_v - 1e-9:
                        best_v, lg, lb = v, cand[0], cand[1]
                        improved = True
        gamma = math.exp(np.clip(lg, -20.0, 20.0))
        beta = math.exp(np.clip(lb, -2.0, 1.5))
        mu = -10.0
    elif affinity_mode == "fermi_dirac":
        best_p = (init_lg, 0.0, -2.0)
        best_v = _neg_log_post(best_p, "fermi_dirac")
        for mu0 in (-4.0, -1.5, 0.5, 2.5, 5.0):
            for lb in (-0.6, 0.0, 0.4, 0.8):
                for lg in np.linspace(init_lg - 2.5, init_lg + 2.5, 9):
                    v = _neg_log_post((lg, lb, mu0), "fermi_dirac")
                    if v < best_v:
                        best_v, best_p = v, (lg, lb, mu0)
        lg, lb, mu = best_p
        for step in (0.3, 0.1, 0.03, 0.01):
            improved = True
            iters = 0
            while improved and iters < 30:
                improved = False
                iters += 1
                for dlg, dlb, dmu in (
                    (step, 0, 0), (-step, 0, 0),
                    (0, step, 0), (0, -step, 0),
                    (0, 0, step * 2), (0, 0, -step * 2),
                ):
                    cand = (lg + dlg, lb + dlb, mu + dmu)
                    v = _neg_log_post(cand, "fermi_dirac")
                    if v < best_v - 1e-9:
                        best_v, lg, lb, mu = v, cand[0], cand[1], cand[2]
                        improved = True
        gamma = math.exp(np.clip(lg, -20.0, 20.0))
        beta = math.exp(np.clip(lb, -2.0, 1.5))
        mu = float(np.clip(mu, -12.0, 12.0))
    else:
        raise ValueError(f"Unknown affinity_mode: {affinity_mode}")

    # Excess score PDF over bg_centers >= weak_thr (for diagnostics & sampling checks)
    g_full = _g_fn(sc - s_ref, affinity_mode, beta, mu)
    excess_w = bp * gamma * g_full
    excess_tot = float(excess_w.sum())
    excess_pdf = excess_w / excess_tot if excess_tot > 0 else np.ones_like(excess_w) / len(excess_w)

    return {
        "mode": affinity_mode,
        "gamma": float(gamma),
        "beta": float(beta),
        "mu": float(mu),
        "s_ref": float(s_ref),
        "weak_thr": float(weak_thr),
        "strong_thr": float(strong_thr),
        "excess_rate_per_win": excess_tot,
        "score_grid": sc,
        "bg_pdf_tail": bp / max(float(bp.sum()), 1e-15),
        "excess_pdf_tail": excess_pdf,
    }


def _hit_posterior(scores, aff):
    """Calibrated local signal posterior q(S) = P(signal | S) in [0, 1]."""
    s = np.asarray(scores, dtype=float)
    dx = s - aff["s_ref"]
    if aff["mode"] == "fermi_dirac":
        denom = max(float(_sigmoid(aff["mu"])), 1e-8)
        g = _sigmoid(aff["beta"] * dx + aff["mu"]) / denom
    else:
        g = np.exp(np.clip(aff["beta"] * dx, -30.0, 30.0))
    ratio = aff["gamma"] * g
    return ratio / (1.0 + ratio)


# --------------------------------------------------------------------------- 3D structural prior (PFMC2/ADMC2)

def _compute_3d_steric_prior(motifs, max_overlap, max_spacing, rg_scale=1.5, j_clash=6.0, j_coop=1.2):
    """Compute pairwise 3D steric clash & grazing-contact prior psi0[A, B, d_idx, o].

    Uses cylindrical B-DNA helical coordinates (pfm_position, phi_deg, r_A, rg_A) from any motifs
    carrying `struct3d` metadata (matching TFin3D/pfmc2/steric_kernel.py geometry).
    Returns (psi0, has_struct_mask) where psi0 has shape (M, M, n_d, 4).
    """
    M = len(motifs)
    d_vals = np.arange(-max_overlap, max_spacing + 1, dtype=int)
    n_d = len(d_vals)
    psi0 = np.zeros((M, M, n_d, 4), dtype=float)
    has_s = np.array([m.get("struct3d") is not None for m in motifs], dtype=bool)
    if not has_s.any():
        return psi0, has_s

    def _com_xyz(m, start, strand):
        s3 = m["struct3d"]
        W = m["width"]
        # Continuous DNA bp coordinate of protein COM in global sequence coordinates
        pos_local = s3["pfm_position"]
        phi_local = s3["phi_deg"]
        r_A = s3["r_A"]
        if strand == 0:
            pos_g = start + pos_local
            phi_g = (pos_g * _DEFAULT_B_TWIST + phi_local) % 360.0
        else:
            # Reverse strand flips motif coordinate and rotates by 180 deg around dyad
            pos_g = start + (W - 1.0 - pos_local)
            phi_g = (pos_g * _DEFAULT_B_TWIST - phi_local) % 360.0
        rad = math.radians(phi_g)
        x = r_A * math.cos(rad)
        y = r_A * math.sin(rad)
        z = pos_g * _DEFAULT_B_RISE
        return x, y, z, s3.get("rg_A", _DEFAULT_RG_A) * rg_scale

    for a in range(M):
        if not has_s[a]:
            continue
        Wa = motifs[a]["width"]
        for b in range(M):
            if not has_s[b]:
                continue
            for o1 in (0, 1):
                xa, ya, za, rga = _com_xyz(motifs[a], 0, o1)
                for o2 in (0, 1):
                    o = 2 * o1 + o2
                    for di, d in enumerate(d_vals):
                        st2 = Wa + int(d)
                        xb, yb, zb, rgb = _com_xyz(motifs[b], st2, o2)
                        dist = math.sqrt((xa - xb) ** 2 + (ya - yb) ** 2 + (za - zb) ** 2)
                        r_sum = rga + rgb
                        clearance = dist - r_sum
                        # Smooth clash probability & grazing contact window (matching steric_kernel)
                        clash = float(_sigmoid(-clearance / 2.0))
                        grazing = float(math.exp(-0.5 * ((clearance - 2.5) / 3.0) ** 2)) * (1.0 - clash)
                        psi0[a, b, di, o] = -j_clash * clash + j_coop * grazing
    return psi0, has_s


# --------------------------------------------------------------------------- anchor / TSS positional potential

def _gaussian_smooth_1d(arr, sigma):
    if sigma is None or sigma <= 0.0 or len(arr) <= 1:
        return arr.copy()
    rad = int(math.ceil(3.5 * sigma))
    kx = np.arange(-rad, rad + 1, dtype=float)
    kern = np.exp(-0.5 * (kx / sigma) ** 2)
    kern /= kern.sum()
    # Edge-normalized convolution so boundaries don't sag
    ones = np.ones_like(arr)
    num = np.convolve(arr, kern, mode="same")
    den = np.convolve(ones, kern, mode="same")
    return num / np.maximum(den, 1e-12)


def _resolve_anchors(lengths, anchor):
    """Return per-sequence float anchor positions (in 0..L coordinates)."""
    N = len(lengths)
    if anchor is None or (isinstance(anchor, str) and anchor == "center"):
        return 0.5 * lengths.astype(float)
    if isinstance(anchor, str) and anchor == "start":
        return np.zeros(N, dtype=float)
    if isinstance(anchor, (int, float, np.integer, np.floating)):
        return np.full(N, float(anchor), dtype=float)
    arr = np.asarray(anchor, dtype=float)
    if arr.shape != (N,):
        raise ValueError(f"anchor array length {arr.shape} != number of sequences {N}")
    return arr


def _fit_anchor_potentials(
    hits_by_motif,
    post_by_motif,
    motifs,
    lengths,
    anchors,
    stranded=False,
    anchor_smooth_sigma=5.0,
    anchor_prior=5.0,
    anchor_sharp_z=2.5,
):
    """Fit two-scale Empirical-Bayes 1-body anchor-relative positional potential phi_m(dx, o).

    dx = round(site_center - anchor) for stranded=False (so RC maps (dx, o) <-> (-dx, 1-o)),
    or dx = round(site_start - anchor) for stranded=True (exact TSS-relative coordinates like -30).
    Returns list of dicts per motif with dx_min, dx_max, phi (2 x n_dx), smooth_rate, sharp_bins,
    and post_var (2 x n_dx).
    """
    M = len(motifs)
    N = len(lengths)
    results = []
    for m in range(M):
        W = motifs[m]["width"]
        # Determine valid dx range across all sequences
        if stranded:
            lo = int(math.floor(np.min(0.0 - anchors)))
            hi = int(math.ceil(np.max((lengths - W) - anchors)))
        else:
            half_w = 0.5 * (W - 1.0)
            lo = int(math.floor(np.min(half_w - anchors)))
            hi = int(math.ceil(np.max((lengths - W + half_w) - anchors)))
        if hi < lo:
            lo, hi = 0, 0
        n_dx = hi - lo + 1
        # Availability: how many sequences allow offset dx
        avail = np.zeros(n_dx, dtype=float)
        for r in range(N):
            L = int(lengths[r])
            if L < W:
                continue
            if stranded:
                a0 = int(round(0.0 - anchors[r]))
                a1 = int(round((L - W) - anchors[r]))
            else:
                half_w = 0.5 * (W - 1.0)
                a0 = int(round(half_w - anchors[r]))
                a1 = int(round((L - W + half_w) - anchors[r]))
            i0 = max(0, a0 - lo)
            i1 = min(n_dx - 1, a1 - lo)
            if i1 >= i0:
                avail[i0 : i1 + 1] += 1.0

        obs = np.zeros((2, n_dx), dtype=float)
        for r in range(N):
            hs = hits_by_motif[m][r]
            ps = post_by_motif[m][r]
            if not hs:
                continue
            a_r = anchors[r]
            for (st, sd, _), q in zip(hs, ps):
                if q <= 0:
                    continue
                coord = (st - a_r) if stranded else (st + 0.5 * (W - 1.0) - a_r)
                idx = int(round(coord)) - lo
                if 0 <= idx < n_dx:
                    obs[sd, idx] += q

        if not stranded:
            # Exact RC symmetry around dx = 0: (dx, 0) <-> (-dx, 1)
            obs_sym = obs.copy()
            for idx in range(n_dx):
                dx = lo + idx
                mirror = (-dx) - lo
                if 0 <= mirror < n_dx:
                    avg = 0.5 * (obs[0, idx] + obs[1, mirror])
                    obs_sym[0, idx] = avg
                    obs_sym[1, mirror] = avg
            obs = obs_sym

        tot_obs = float(obs.sum())
        tot_avail = float(2.0 * avail.sum())
        avail_prob = avail / max(float(avail.sum()), 1.0)
        mean_rate = tot_obs / max(tot_avail, 1.0)
        phi = np.zeros((2, n_dx), dtype=float)
        post_var = np.ones((2, n_dx), dtype=float)
        sharp_bins = []

        if tot_obs > 0 and tot_avail > 0:
            # Distribute total prior mass `anchor_prior` across all valid (strand, dx) cells
            prior_per_cell = 0.5 * float(anchor_prior) * avail_prob
            prior_avail_per_cell = prior_per_cell / max(mean_rate, 1e-6)
            for sd in (0, 1):
                # Pass 1: initial smooth envelope to detect sharp 1-bp peaks (e.g. TATA at -30, Inr at 0)
                sm_obs0 = _gaussian_smooth_1d(obs[sd], anchor_smooth_sigma)
                sm_avail = _gaussian_smooth_1d(avail, anchor_smooth_sigma)
                sm_rate0 = (sm_obs0 + prior_per_cell) / np.maximum(sm_avail + prior_avail_per_cell, 1e-12)
                exp0 = np.maximum(avail * sm_rate0, 1e-12)
                z0 = (obs[sd] - exp0) / np.sqrt(exp0 + 0.5)

                # Pass 2: peak-masked smooth envelope (exclude detected sharp peaks completely from smooth
                # baseline estimation so sharp 1-bp peaks never bleed a Gaussian halo into neighbors)
                is_peak = z0 > anchor_sharp_z
                obs_bg = np.where(is_peak, 0.0, obs[sd])
                avail_bg = np.where(is_peak, 0.0, avail)
                sm_obs = _gaussian_smooth_1d(obs_bg, anchor_smooth_sigma)
                sm_avail_bg = _gaussian_smooth_1d(avail_bg, anchor_smooth_sigma)
                sm_rate = (sm_obs + prior_per_cell) / np.maximum(sm_avail_bg + prior_avail_per_cell, 1e-12)
                exp_1bp = np.maximum(avail * sm_rate, 1e-12)

                # Sharp 1-bp excess / depletion test against the clean peak-masked smooth baseline
                z = (obs[sd] - exp_1bp) / np.sqrt(exp_1bp + 0.5)
                shrink = np.maximum(0.0, np.abs(z) - anchor_sharp_z)
                shrink = shrink / (shrink + 0.25)
                k_sharp = np.maximum(prior_per_cell, 0.02)
                raw_sharp = np.log((obs[sd] + k_sharp) / (exp_1bp + k_sharp))
                sharp_delta = shrink * raw_sharp

                log_rate = np.log(np.maximum(sm_rate, 1e-12) / max(mean_rate, 1e-12)) + sharp_delta
                log_rate = np.where(avail > 0, np.clip(log_rate, -12.0, 12.0), -50.0)
                phi[sd] = log_rate
                post_var[sd] = 1.0 / (obs[sd] + np.maximum(prior_per_cell, 0.1))
                for idx in np.flatnonzero(shrink > 0.25):
                    sharp_bins.append((int(lo + idx), int(sd), float(z[idx]), float(sharp_delta[idx])))

            # Normalize phi so weighted mean over valid positions is ~0
            valid_mask = avail > 0
            if valid_mask.any():
                shift = float(np.mean(phi[:, valid_mask]))
                phi[:, valid_mask] -= shift

        results.append({
            "dx_min": lo,
            "dx_max": hi,
            "phi": phi,
            "obs": obs,
            "avail": avail,
            "post_var": post_var,
            "sharp_bins": sharp_bins,
        })
    return results


# --------------------------------------------------------------------------- co-occurrence (empirical + Ising)

def _fit_cooccurrence_ising(soft_counts, presence_probs, l2=1.5, max_iter=60):
    """Fit L2-regularized pairwise Ising model on binary motif presence + zero-truncated multiplicity.

    For M <= 12, optimizes the EXACT L2-regularized joint Ising log-likelihood via exact 2^M
    partition function gradient ascent with momentum, guaranteeing exact marginal preservation
    even when motifs co-occur deterministically (no pseudolikelihood symmetrization collapse!).
    For M > 12, uses clipped symmetrized pseudolikelihood followed by Gibbs marginal calibration.

    soft_counts: (N, M) expected site count sum_i q_i per sequence/motif.
    presence_probs: (N, M) exact presence probability 1 - prod_i (1 - q_i) per sequence/motif.
    Returns dict: h (M,), J (M, M) symmetric with 0 diag, p_extra (M,) geometric extra-copy prob,
    and presence_prob (M,).
    """
    N, M = soft_counts.shape
    Z = np.clip(presence_probs, 0.0, 1.0)
    h = np.zeros(M, dtype=float)
    J = np.zeros((M, M), dtype=float)

    if M == 0 or N == 0:
        return {"h": h, "J": J, "p_extra": np.zeros(M), "presence_prob": np.zeros(M)}

    # Regularized empirical 1st and 2nd moments (slight Laplace smoothing prevents infinite logits)
    p_emp = (Z.sum(axis=0) + 0.5) / (N + 1.0)
    p_emp = np.clip(p_emp, 1e-4, 1.0 - 1e-4)
    h = np.log(p_emp / (1.0 - p_emp))

    if M == 1:
        pres_sum = Z.sum(axis=0)
        extra_sum = np.maximum(soft_counts.sum(axis=0) - pres_sum, 0.0)
        mean_extra = extra_sum / (pres_sum + 5.0)
        p_extra = np.clip(mean_extra / (1.0 + mean_extra), 0.0, 0.75)
        return {"h": h, "J": J, "p_extra": p_extra, "presence_prob": Z.mean(axis=0)}

    if M <= 12:
        # Exact joint Ising MLE over all 2^M binary states!
        C_emp = (Z.T @ Z) / float(N)
        np.fill_diagonal(C_emp, p_emp)
        n_states = 1 << M
        states = ((np.arange(n_states)[:, None] >> np.arange(M)[None, :]) & 1).astype(float)  # (S, M)
        # Scale L2 penalty cleanly as l2 / N on J so regularization shrinks as N grows
        reg_j = float(l2) / max(float(N), 1.0)
        reg_h = 1e-3 / max(float(N), 1.0)
        vh = np.zeros_like(h)
        vJ = np.zeros_like(J)
        lr = 0.8
        for _ in range(max(max_iter, 80)):
            energy = states @ h + 0.5 * np.sum((states @ J) * states, axis=1)
            energy -= energy.max()
            w = np.exp(energy)
            w /= w.sum()
            p_mod = w @ states  # (M,)
            C_mod = (states.T * w) @ states  # (M, M)
            gh = (p_emp - p_mod) - reg_h * h
            gJ = (C_emp - C_mod) - reg_j * J
            np.fill_diagonal(gJ, 0.0)
            # Nesterov/heavy-ball momentum + mild adaptive step damping
            vh = 0.75 * vh + lr * gh
            vJ = 0.75 * vJ + lr * gJ
            h = np.clip(h + vh, -10.0, 10.0)
            J = np.clip(J + vJ, -6.0, 6.0)
            J = 0.5 * (J + J.T)
            np.fill_diagonal(J, 0.0)
            if max(float(np.max(np.abs(gh))), float(np.max(np.abs(gJ)))) < 1e-4:
                break
    else:
        # M > 12: L2-regularized pseudolikelihood with clipped J + Gibbs marginal calibration
        for m in range(M):
            y = Z[:, m]
            mean_y = float(np.clip(y.mean(), 1e-5, 1.0 - 1e-5))
            other = [k for k in range(M) if k != m]
            X = np.hstack([np.ones((N, 1), dtype=float), Z[:, other]])
            w = np.zeros(M, dtype=float)
            w[0] = math.log(mean_y / (1.0 - mean_y))
            reg = np.full(M, float(l2), dtype=float)
            reg[0] = 1e-3
            for _ in range(25):
                eta = np.clip(X @ w, -20.0, 20.0)
                p = _sigmoid(eta)
                W_diag = np.maximum(p * (1.0 - p), 1e-6)
                grad = X.T @ (y - p) - reg * w
                H = (X.T * W_diag) @ X + np.diag(reg)
                try:
                    step = np.linalg.solve(H, grad)
                except np.linalg.LinAlgError:
                    break
                w += step
                if float(np.max(np.abs(step))) < 1e-5:
                    break
            h[m] = float(np.clip(w[0], -8.0, 8.0))
            for idx_o, k in enumerate(other):
                J[m, k] = float(np.clip(w[1 + idx_o], -4.0, 4.0))
        J = 0.5 * (J + J.T)
        np.fill_diagonal(J, 0.0)
        # Gibbs marginal calibration on h so marginals match p_emp exactly
        rng_cal = np.random.default_rng(0)
        n_cal = 1500
        Zs = (rng_cal.random((n_cal, M)) < p_emp[None, :]).astype(float)
        for _ in range(18):
            for m in range(M):
                logit = h[m] + Zs @ J[:, m]
                Zs[:, m] = (rng_cal.random(n_cal) < _sigmoid(logit)).astype(float)
            p_s = np.clip(Zs.mean(axis=0), 1e-4, 1.0 - 1e-4)
            h = np.clip(h + 0.5 * (np.log(p_emp / (1.0 - p_emp)) - np.log(p_s / (1.0 - p_s))), -10.0, 10.0)

    # Extra-copy geometric probability P(k = 1 + g | k >= 1) from true multi-hit excess (sum q_i - presence)
    pres_sum = Z.sum(axis=0)
    extra_sum = np.maximum(soft_counts.sum(axis=0) - pres_sum, 0.0)
    mean_extra = extra_sum / (pres_sum + 5.0)
    p_extra = np.clip(mean_extra / (1.0 + mean_extra), 0.0, 0.75)

    return {
        "h": h,
        "J": J,
        "p_extra": p_extra,
        "presence_prob": Z.mean(axis=0),
    }


def _sample_ising_counts(rng, ising, n, gibbs_sweeps=15):
    """Sample (n, M) integer motif count vectors from the fitted pairwise Ising + multiplicity model."""
    h, J, p_extra = ising["h"], ising["J"], ising["p_extra"]
    M = len(h)
    if M == 0:
        return np.zeros((n, 0), dtype=np.int32)
    if M <= 12:
        # Exact enumeration over all 2^M binary states!
        n_states = 1 << M
        states = ((np.arange(n_states)[:, None] >> np.arange(M)[None, :]) & 1).astype(float)
        energy = states @ h + 0.5 * np.sum((states @ J) * states, axis=1)
        energy -= energy.max()
        probs = np.exp(energy)
        probs /= probs.sum()
        chosen = rng.choice(n_states, size=n, p=probs)
        Z = states[chosen].astype(np.int32)
    else:
        # Vectorized Gibbs sampling
        p0 = _sigmoid(h)
        Z = (rng.random((n, M)) < p0[None, :]).astype(np.int32)
        for _ in range(gibbs_sweeps):
            for m in rng.permutation(M):
                logit = h[m] + Z @ J[:, m]
                Z[:, m] = (rng.random(n) < _sigmoid(logit)).astype(np.int32)

    # Add extra copies (geometric) where Z == 1
    counts = Z.copy()
    for m in range(M):
        pe = float(p_extra[m])
        if pe > 1e-4:
            present = counts[:, m] > 0
            n_pres = int(present.sum())
            if n_pres > 0:
                # Geometric with mean pe / (1 - pe), capped at 5 extra copies
                extra = np.minimum(rng.geometric(1.0 - pe, size=n_pres) - 1, 5)
                counts[present, m] += extra
    return counts


# --------------------------------------------------------------------------- pairwise spacing & orientation

def _fit_spacing_orientation(
    hits_by_motif,
    post_by_motif,
    motifs,
    lengths,
    anchors,
    anchor_potentials,
    strong_thrs,
    max_overlap=4,
    max_spacing=50,
    stranded=False,
    min_pair_counts=60.0,
    weak_weight_exponent=0.75,
    weak_tier_decay=0.7,
    weak_shrinkage=3.0,
    short_range_bp=20,
    spacing_smooth_sigma=3.0,
    orientation_prior=4.0,
    steric_prior_weight=1.0,
):
    """Estimate pairwise spacing & 4-way orientation potentials psi[A, B, d_idx, o].

    Uses hierarchical weak-match smoothing (SS -> SW -> WW) with analytical 1-body-conditioned
    null subtraction, two-scale Empirical-Bayes Gamma-Poisson shrinkage, and optional 3D
    PFMC2/ADMC2 steric/grazing prior.
    """
    M = len(motifs)
    N = len(lengths)
    d_min = -int(max_overlap)
    d_max = int(max_spacing)
    n_d = d_max - d_min + 1
    d_vals = np.arange(d_min, d_max + 1, dtype=int)

    # 3D structural prior (zero if no struct3d metadata)
    psi0, has_struct = _compute_3d_steric_prior(motifs, max_overlap, max_spacing)
    psi0 = float(steric_prior_weight) * psi0

    # Accumulate observed pair counts by tier: SS, SW, WW (plus out-of-range d > d_max!)
    obs_ss = np.zeros((M, M, n_d, 4), dtype=float)
    obs_sw = np.zeros((M, M, n_d, 4), dtype=float)
    obs_ww = np.zeros((M, M, n_d, 4), dtype=float)
    obs_far_ss = np.zeros((M, M), dtype=float)
    obs_far_sw = np.zeros((M, M), dtype=float)
    obs_far_ww = np.zeros((M, M), dtype=float)

    # Per-motif per-tier positional counts (for exact 1-body-conditioned null cross-correlation!)
    # Use common length L_max for exact spatial cross-correlation
    L_max = int(lengths.max()) if N > 0 else 0
    pos_s = np.zeros((M, 2, L_max), dtype=float)
    pos_w = np.zeros((M, 2, L_max), dtype=float)
    len_hist = np.bincount(lengths, minlength=L_max + 1).astype(float)

    eta = float(weak_weight_exponent)
    for r in range(N):
        # Gather all hits in sequence r across motifs
        seq_hits = []
        for m in range(M):
            hs = hits_by_motif[m][r]
            ps = post_by_motif[m][r]
            sthr = strong_thrs[m]
            for (st, sd, sc), q in zip(hs, ps):
                if q <= 1e-6:
                    continue
                is_s = sc >= sthr
                w = float(q) if is_s else float(q ** eta)
                seq_hits.append((st, m, sd, is_s, w))
                if st < L_max:
                    if is_s:
                        pos_s[m, sd, st] += w
                    else:
                        pos_w[m, sd, st] += w
        if len(seq_hits) < 2:
            continue
        seq_hits.sort(key=lambda x: (x[0], x[1], x[2]))
        n_h = len(seq_hits)
        for i in range(n_h):
            st1, m1, sd1, is_s1, w1 = seq_hits[i]
            W1 = motifs[m1]["width"]
            for j in range(i + 1, n_h):
                st2, m2, sd2, is_s2, w2 = seq_hits[j]
                d = st2 - (st1 + W1)
                if d < d_min:
                    continue
                if d > d_max:
                    pw = w1 * w2
                    if is_s1 and is_s2:
                        obs_far_ss[m1, m2] += pw
                    elif is_s1 or is_s2:
                        obs_far_sw[m1, m2] += pw
                    else:
                        obs_far_ww[m1, m2] += pw
                    continue
                # Prevent exact-duplicate self-overlap
                if m1 == m2 and st2 < st1 + W1 - max_overlap:
                    continue
                if d < -min(W1, motifs[m2]["width"]) + 1:
                    continue
                di = d - d_min
                o = 2 * sd1 + sd2
                pw = w1 * w2
                if is_s1 and is_s2:
                    obs_ss[m1, m2, di, o] += pw
                elif is_s1 or is_s2:
                    obs_sw[m1, m2, di, o] += pw
                else:
                    obs_ww[m1, m2, di, o] += pw

    # RC-symmetrize observed counts if stranded=False:
    # (m1, m2, d, o1, o2) <-> (m2, m1, d, 1-o2, 1-o1)
    # Mapping on o = 2*o1 + o2:
    # 0(++) <-> 3(--), 1(+-) <-> 1(+-), 2(-+) <-> 2(-+), 3(--) <-> 0(++)
    rc_ori_map = np.array([3, 1, 2, 0], dtype=int)
    if not stranded:
        for arr in (obs_ss, obs_sw, obs_ww):
            sym = 0.5 * (arr + arr.transpose(1, 0, 2, 3)[:, :, :, rc_ori_map])
            arr[:] = sym
        for far_arr in (obs_far_ss, obs_far_sw, obs_far_ww):
            far_arr[:] = 0.5 * (far_arr + far_arr.T)

    # Compute exact analytical null expectation E[m1, m2, d, o] (and E_far for d > d_max) under independent 1-body placement!
    def _null_shape(p1_arr, p2_arr, W1, W2):
        valid1 = np.zeros(L_max, dtype=float)
        valid2 = np.zeros(L_max, dtype=float)
        for L in range(1, L_max + 1):
            cnt_L = len_hist[L]
            if cnt_L <= 0:
                continue
            if L >= W1:
                valid1[: L - W1 + 1] += cnt_L
            if L >= W2:
                valid2[: L - W2 + 1] += cnt_L
        out = np.zeros((n_d, 4), dtype=float)
        far_mass = 0.0
        for sd1 in (0, 1):
            a = _gaussian_smooth_1d(p1_arr[sd1], 4.0) + 0.05 * valid1 / max(valid1.sum(), 1.0) * max(p1_arr[sd1].sum(), 1.0)
            a_tot = a.sum()
            if a_tot <= 0:
                a = valid1.copy()
                a_tot = max(a.sum(), 1.0)
            a = a / a_tot
            for sd2 in (0, 1):
                b = _gaussian_smooth_1d(p2_arr[sd2], 4.0) + 0.05 * valid2 / max(valid2.sum(), 1.0) * max(p2_arr[sd2].sum(), 1.0)
                b_tot = b.sum()
                if b_tot <= 0:
                    b = valid2.copy()
                    b_tot = max(b.sum(), 1.0)
                b = b / b_tot
                o = 2 * sd1 + sd2
                for di, d in enumerate(d_vals):
                    shift = W1 + int(d)
                    if shift < 0:
                        lo1 = -shift
                        hi1 = L_max
                        if lo1 < hi1:
                            out[di, o] = float(np.dot(a[lo1:hi1], b[: hi1 - lo1]))
                    elif shift < L_max:
                        out[di, o] = float(np.dot(a[: L_max - shift], b[shift:]))
                # Out-of-range far mass: d > d_max -> shift > W1 + d_max
                far_shift0 = W1 + d_max + 1
                if far_shift0 < L_max:
                    # sum_{x1} a[x1] * sum_{x2 >= x1 + far_shift0} b[x2]
                    b_suf = np.cumsum(b[::-1])[::-1]
                    far_mass += float(np.dot(a[: L_max - far_shift0], b_suf[far_shift0:]))
        return out, far_mass

    exp_ss = np.zeros_like(obs_ss)
    exp_sw = np.zeros_like(obs_sw)
    exp_ww = np.zeros_like(obs_ww)
    exp_far_ss = np.zeros((M, M), dtype=float)
    exp_far_sw = np.zeros((M, M), dtype=float)
    exp_far_ww = np.zeros((M, M), dtype=float)
    pos_all = pos_s + pos_w

    for m1 in range(M):
        W1 = motifs[m1]["width"]
        for m2 in range(M):
            W2 = motifs[m2]["width"]
            shape_ss, fm_ss = _null_shape(pos_s[m1], pos_s[m2], W1, W2)
            shape_sw, fm_sw = _null_shape(pos_all[m1], pos_all[m2], W1, W2)
            shape_ww, fm_ww = _null_shape(pos_w[m1], pos_w[m2], W1, W2)
            for shape, fm, obs_m, obs_fm, exp_m, exp_fm_arr in (
                (shape_ss, fm_ss, obs_ss[m1, m2], obs_far_ss[m1, m2], exp_ss[m1, m2], exp_far_ss),
                (shape_sw, fm_sw, obs_sw[m1, m2], obs_far_sw[m1, m2], exp_sw[m1, m2], exp_far_sw),
                (shape_ww, fm_ww, obs_ww[m1, m2], obs_far_ww[m1, m2], exp_ww[m1, m2], exp_far_ww),
            ):
                s_tot = shape.sum() + fm
                o_tot = obs_m.sum() + obs_fm
                if s_tot > 0 and o_tot > 0:
                    scale = o_tot / s_tot
                    exp_m[:] = shape * scale
                    exp_fm_arr[m1, m2] = fm * scale

    if not stranded:
        for arr in (exp_ss, exp_sw, exp_ww):
            arr[:] = 0.5 * (arr + arr.transpose(1, 0, 2, 3)[:, :, :, rc_ori_map])
        for far_arr in (exp_far_ss, exp_far_sw, exp_far_ww):
            far_arr[:] = 0.5 * (far_arr + far_arr.T)

    # Hierarchical tier blending (SS -> SW -> WW) + two-scale EB shrinkage
    psi = np.zeros((M, M, n_d, 4), dtype=float)
    psi_far = np.zeros((M, M), dtype=float)
    post_var = np.ones((M, M, n_d, 4), dtype=float)
    tier_weights = np.zeros((M, M, 3), dtype=float)  # (N_ss, lam_sw, lam_ww)
    ori_log_pref = np.zeros((M, M, 4), dtype=float)

    kappa = float(weak_shrinkage)
    short_mask = np.abs(d_vals) <= int(short_range_bp)

    for m1 in range(M):
        W1 = motifs[m1]["width"]
        for m2 in range(M):
            W2 = motifs[m2]["width"]
            n_ss = float(obs_ss[m1, m2].sum() + obs_far_ss[m1, m2])
            n_sw = float(obs_sw[m1, m2].sum() + obs_far_sw[m1, m2])
            n_ww = float(obs_ww[m1, m2].sum() + obs_far_ww[m1, m2])
            if n_ss >= min_pair_counts:
                lam_sw, lam_ww = 0.0, 0.0
            else:
                def1 = min_pair_counts - n_ss
                lam_sw = float(weak_tier_decay) * min(1.0, def1 / max(n_sw, 1e-9)) if n_sw > 0 else 0.0
                def2 = max(0.0, def1 - lam_sw * n_sw)
                lam_ww = float(weak_tier_decay ** 2) * min(1.0, def2 / max(n_ww, 1e-9)) if n_ww > 0 else 0.0
            tier_weights[m1, m2] = [n_ss, lam_sw, lam_ww]

            o_eff = obs_ss[m1, m2] + lam_sw * obs_sw[m1, m2] + lam_ww * obs_ww[m1, m2]
            e_eff = exp_ss[m1, m2] + lam_sw * exp_sw[m1, m2] + lam_ww * exp_ww[m1, m2]
            o_far = float(obs_far_ss[m1, m2] + lam_sw * obs_far_sw[m1, m2] + lam_ww * obs_far_ww[m1, m2])
            e_far = float(exp_far_ss[m1, m2] + lam_sw * exp_far_sw[m1, m2] + lam_ww * exp_far_ww[m1, m2])

            # Global orientation preference across the window (Dirichlet-shrunk toward null orientation mix)
            o_ori = o_eff.sum(axis=0)
            e_ori = e_eff.sum(axis=0)
            e_ori_tot = e_ori.sum()
            if e_ori_tot > 0:
                ori_ratio = (o_ori + orientation_prior * (e_ori / e_ori_tot + 1e-6)) / (
                    e_ori + orientation_prior * (e_ori / e_ori_tot + 1e-6)
                )
                ori_log_pref[m1, m2] = np.log(np.maximum(ori_ratio, 1e-6))
                ori_log_pref[m1, m2] -= np.mean(ori_log_pref[m1, m2])

            # Two-scale spatial smoothing: 1-bp sharp for |d| <= short_range_bp, Gaussian beyond
            o_use = o_eff.copy()
            e_use = e_eff.copy()
            if spacing_smooth_sigma > 0 and (~short_mask).any():
                for o in range(4):
                    sm_o = _gaussian_smooth_1d(o_eff[:, o], spacing_smooth_sigma)
                    sm_e = _gaussian_smooth_1d(e_eff[:, o], spacing_smooth_sigma)
                    o_use[~short_mask, o] = sm_o[~short_mask]
                    e_use[~short_mask, o] = sm_e[~short_mask]

            # Total-mass Gamma-Poisson / Dirichlet-Multinomial Empirical Bayes shrinkage
            # Includes the out-of-range bin (d > d_max) so far spacings never get a spurious bonus!
            min_allowed_d = -min(max_overlap, min(W1, W2) - 1)
            if m1 == m2:
                min_allowed_d = max(min_allowed_d, -(W1 // 2))
            ok_d = d_vals >= min_allowed_d

            e_tot = float(e_use[ok_d].sum()) + e_far
            e0 = np.zeros_like(e_use)
            if e_tot > 0:
                e0[ok_d] = e_use[ok_d] / e_tot
                e0_far = e_far / e_tot
            else:
                e0[ok_d] = 1.0 / max(int(ok_d.sum()) * 4, 1)
                e0_far = 0.0

            base_prior_log = psi0[m1, m2] + 0.35 * ori_log_pref[m1, m2][None, :]
            r0 = np.exp(np.clip(base_prior_log, -12.0, 12.0))
            p0 = np.zeros_like(e_use)
            p0_raw = r0 * e0
            p0_sum = float(p0_raw[ok_d].sum()) + e0_far
            if p0_sum > 0:
                p0[ok_d] = p0_raw[ok_d] / p0_sum
                p0_far = e0_far / p0_sum
            else:
                p0[ok_d] = e0[ok_d]
                p0_far = e0_far

            r_eb = (o_use + kappa * p0) / np.maximum(e_use + kappa * e0, 1e-12)
            r_eb_far = (o_far + kappa * p0_far) / max(e_far + kappa * e0_far, 1e-12) if e0_far > 0 else 1.0
            psi_ab = np.log(np.maximum(r_eb, 1e-8))
            pf = float(math.log(max(r_eb_far, 1e-8)))

            for di, d in enumerate(d_vals):
                if d < min_allowed_d:
                    psi_ab[di, :] = -50.0

            # Center (psi_ab, pf) together so far-range vs near-range stays exact
            if ok_d.any():
                w_sum = float(e0[ok_d].sum()) + e0_far + 1e-9
                center_val = float((np.sum(psi_ab[ok_d] * e0[ok_d]) + pf * e0_far) / w_sum)
                psi_ab[ok_d] -= center_val
                psi_ab[ok_d] = np.clip(psi_ab[ok_d], -12.0, 12.0)
                pf = float(np.clip(pf - center_val, -12.0, 12.0))

            psi[m1, m2] = psi_ab
            psi_far[m1, m2] = pf
            post_var[m1, m2] = 1.0 / (o_use + np.maximum(kappa * p0, 0.05))

    if not stranded:
        psi = 0.5 * (psi + psi.transpose(1, 0, 2, 3)[:, :, :, rc_ori_map])
        psi_far = 0.5 * (psi_far + psi_far.T)
        post_var = 0.5 * (post_var + post_var.transpose(1, 0, 2, 3)[:, :, :, rc_ori_map])

    return {
        "d_min": d_min,
        "d_max": d_max,
        "d_vals": d_vals,
        "psi": psi,
        "psi_far": psi_far,
        "psi0_struct": psi0,
        "has_struct": has_struct,
        "post_var": post_var,
        "obs_ss": obs_ss,
        "obs_sw": obs_sw,
        "obs_ww": obs_ww,
        "exp_ss": exp_ss,
        "tier_weights": tier_weights,
        "ori_log_pref": ori_log_pref,
    }


# --------------------------------------------------------------------------- public fit API

def fit_syntax_model(
    signal,
    motifs,
    markov_order=2,
    background=None,
    anchor=None,
    stranded=False,
    strong_pvalue=3.5,
    weak_pvalue=2.0,
    affinity_mode="boltzmann",
    cooccurrence="parametric",
    cooc_l2=1.5,
    max_overlap=4,
    max_spacing=50,
    min_pair_counts=60.0,
    weak_weight_exponent=0.75,
    weak_tier_decay=0.7,
    weak_shrinkage=3.0,
    short_range_bp=20,
    spacing_smooth_sigma=3.0,
    orientation_prior=4.0,
    anchor_smooth_sigma=5.0,
    anchor_prior=5.0,
    anchor_sharp_z=2.5,
    steric_prior_weight=1.0,
    pseudocount=0.01,
    max_sequences=200000,
):
    """Fit a syntax-aware biophysical generative model (v2) from real sequences.

    Preserves:
      - Markov background (order 0..3)
      - Per-motif occurrence & deconvolved affinity distribution (pfm / boltzmann / fermi_dirac)
      - Motif co-occurrence (empirical count vectors OR parametric Ising J_AB)
      - Anchor/TSS-relative 1-body positioning (smooth + sharp 1-bp peaks)
      - Pairwise spacing & 4-way orientation with weak-match hierarchical smoothing & 3D priors
      - Motif overlaps (negative spacing up to max_overlap)

    Returns a model dict compatible with generate_syntax_sequences() / generate_sequences()
    and compare_syntax_sequences() / compare_sequences().
    """
    codes = _as_codes(signal, max_sequences)
    if not codes:
        raise ValueError("no sequences")
    bgc = codes if background is None else _as_codes(background, max_sequences)
    pi, T = markov_fit(bgc, markov_order, both_strands=(not stranded))
    base_freq, bg_trans = _motif_bg_dinuc(bgc)
    lengths = np.array([len(c) for c in codes], dtype=np.int32)
    anchors = _resolve_anchors(lengths, anchor)

    prepared = [_prepare_motif(m, i, base_freq, bg_trans, pseudocount=pseudocount) for i, m in enumerate(motifs)]
    M = len(prepared)
    N = len(codes)

    hits_by_motif = []
    post_by_motif = []
    affinities = []
    strong_thrs = np.zeros(M, dtype=float)
    weak_thrs = np.zeros(M, dtype=float)
    soft_counts = np.zeros((N, M), dtype=float)
    presence_probs = np.zeros((N, M), dtype=float)
    emp_counts = np.zeros((N, M), dtype=np.int32)

    for m_idx, mot in enumerate(prepared):
        W = mot["width"]
        centers, probs, _, _, _ = _exact_bg_score_dist(mot, base_freq, bg_trans)
        sthr = _score_threshold_for_pvalue(centers, probs, strong_pvalue)
        wthr = _score_threshold_for_pvalue(centers, probs, weak_pvalue)
        if wthr > sthr:
            wthr = sthr
        strong_thrs[m_idx] = sthr
        weak_thrs[m_idx] = wthr

        hits = _scan_motif_hits(codes, mot, wthr)
        all_scores = [sc for hs in hits for (_, _, sc) in hs]
        tot_win_2s = float(2.0 * np.sum(np.maximum(lengths - W + 1, 0)))

        aff = _fit_affinity_deconv(
            all_scores,
            tot_win_2s,
            centers,
            probs,
            weak_thr=wthr,
            strong_thr=sthr,
            affinity_mode=affinity_mode,
        )
        affinities.append(aff)
        hits_by_motif.append(hits)

        posts_m = []
        for r in range(N):
            hs = hits[r]
            if not hs:
                posts_m.append(np.zeros(0, dtype=float))
                continue
            sc_arr = np.array([h[2] for h in hs], dtype=float)
            q_arr = _hit_posterior(sc_arr, aff)
            posts_m.append(q_arr)
            soft_counts[r, m_idx] = float(q_arr.sum())
            presence_probs[r, m_idx] = float(1.0 - np.prod(1.0 - np.clip(q_arr, 0.0, 1.0)))
            emp_counts[r, m_idx] = int(np.sum(q_arr >= 0.5))
        post_by_motif.append(posts_m)

    # Calibrate empirical integer counts so mean matches total posterior excess rate
    real_excess_rate = soft_counts.mean(axis=0) if M else np.zeros(0)

    # Anchor / TSS 1-body positional potentials
    anchor_pots = _fit_anchor_potentials(
        hits_by_motif,
        post_by_motif,
        prepared,
        lengths,
        anchors,
        stranded=stranded,
        anchor_smooth_sigma=anchor_smooth_sigma,
        anchor_prior=anchor_prior,
        anchor_sharp_z=anchor_sharp_z,
    )

    # Co-occurrence model (always fit Ising J for interpretability; store both empirical & Ising)
    ising = _fit_cooccurrence_ising(soft_counts, presence_probs, l2=cooc_l2)

    # Pairwise spacing & 4-way orientation potentials
    spacing = _fit_spacing_orientation(
        hits_by_motif,
        post_by_motif,
        prepared,
        lengths,
        anchors,
        anchor_pots,
        strong_thrs,
        max_overlap=max_overlap,
        max_spacing=max_spacing,
        stranded=stranded,
        min_pair_counts=min_pair_counts,
        weak_weight_exponent=weak_weight_exponent,
        weak_tier_decay=weak_tier_decay,
        weak_shrinkage=weak_shrinkage,
        short_range_bp=short_range_bp,
        spacing_smooth_sigma=spacing_smooth_sigma,
        orientation_prior=orientation_prior,
        steric_prior_weight=steric_prior_weight,
    )

    return {
        "version": 2,
        "markov_order": int(markov_order),
        "pi": pi,
        "T": T,
        "base_freq": base_freq,
        "bg_trans": bg_trans,
        "lengths": lengths,
        "anchors": anchors,
        "anchor_spec": anchor if isinstance(anchor, (str, int, float, type(None))) else "custom",
        "stranded": bool(stranded),
        "names": [m["name"] for m in prepared],
        "motifs": prepared,
        "probs": [m["probs"] for m in prepared],  # v1 compatibility
        "affinities": affinities,
        "strong_thrs": strong_thrs,
        "weak_thrs": weak_thrs,
        "real_excess_rate": real_excess_rate,
        "soft_counts": soft_counts,
        "emp_counts": emp_counts,
        "cooccurrence_mode": cooccurrence,
        "ising": ising,
        "cooccurrence_J": ising["J"],
        "anchor_potentials": anchor_pots,
        "spacing": spacing,
        "params": {
            "strong_pvalue": strong_pvalue,
            "weak_pvalue": weak_pvalue,
            "affinity_mode": affinity_mode,
            "cooccurrence": cooccurrence,
            "cooc_l2": cooc_l2,
            "max_overlap": max_overlap,
            "max_spacing": max_spacing,
            "min_pair_counts": min_pair_counts,
            "weak_weight_exponent": weak_weight_exponent,
            "weak_tier_decay": weak_tier_decay,
            "weak_shrinkage": weak_shrinkage,
            "short_range_bp": short_range_bp,
            "spacing_smooth_sigma": spacing_smooth_sigma,
            "orientation_prior": orientation_prior,
            "anchor_smooth_sigma": anchor_smooth_sigma,
            "anchor_prior": anchor_prior,
            "anchor_sharp_z": anchor_sharp_z,
            "steric_prior_weight": steric_prior_weight,
        },
    }


# --------------------------------------------------------------------------- site & overlap sequence synthesis

def _sample_single_site_bases(rng, motif, aff, base_freq, bg_trans, coop_mu_boost=0.0):
    """Sample a length-W uint8 sequence for one motif on + strand honoring affinity (beta, mu) & ADM."""
    W = motif["width"]
    mode = aff["mode"]
    beta = float(aff["beta"])
    mu = float(aff["mu"]) + float(coop_mu_boost)
    s_ref = float(aff["s_ref"])
    wthr = float(aff["weak_thr"])

    # Effective tilt for proposal sampling: for fermi_dirac, choose gentle tilt to cover the plateau
    if mode == "pfm":
        beta_prop = 1.0
    elif mode == "boltzmann":
        beta_prop = beta
    else:
        # Fermi-Dirac: interpolate tilt based on saturation level at s_ref
        beta_prop = max(0.35, beta * (1.0 - 0.5 * float(_sigmoid(mu))))

    def _draw_tilted(b_tilt):
        if motif["kind"] == "pwm":
            logp = np.log(np.maximum(base_freq[:, None], 1e-9)) + b_tilt * motif["llr_mono"]
            logp -= logp.max(axis=0, keepdims=True)
            p = np.exp(logp)
            p /= p.sum(axis=0, keepdims=True)
            seq = (p.cumsum(axis=0) > rng.random(W)[None, :]).argmax(axis=0).astype(np.uint8)
            score = float(motif["llr_mono"][seq, np.arange(W)].sum())
            return seq, score
        # Exact forward-backward sampling on tilted order-1 ADM chain
        log_init = np.log(np.maximum(base_freq, 1e-9)) + b_tilt * motif["llr_init"]
        log_step = np.log(np.maximum(bg_trans[:, :, None], 1e-9)) + b_tilt * motif["llr_step"]
        # Backward messages in log space: beta_msg[j, a] = log Z(j..W-1 | x_j = a)
        bmsg = np.zeros((W, 4), dtype=float)
        for j in range(W - 2, -1, -1):
            m_ab = log_step[:, :, j] + bmsg[j + 1][None, :]
            mx = m_ab.max(axis=1)
            bmsg[j] = mx + np.log(np.sum(np.exp(m_ab - mx[:, None]), axis=1))
        seq = np.empty(W, dtype=np.uint8)
        lp0 = log_init + bmsg[0]
        lp0 -= lp0.max()
        p0 = np.exp(lp0)
        p0 /= p0.sum()
        seq[0] = int((p0.cumsum() > rng.random()).argmax())
        for j in range(1, W):
            lp = log_step[seq[j - 1], :, j - 1] + bmsg[j]
            lp -= lp.max()
            pj = np.exp(lp)
            pj /= pj.sum()
            seq[j] = int((pj.cumsum() > rng.random()).argmax())
        score = float(motif["llr_init"][seq[0]] + motif["llr_step"][seq[:-1], seq[1:], np.arange(W - 1)].sum())
        return seq, score

    # Importance/rejection refinement so score >= weak_thr and Fermi-Dirac saturation is exact
    best_seq, best_sc = None, -np.inf
    if mode == "fermi_dirac":
        # Compute envelope max ratio over score grid
        sc_g = aff["score_grid"]
        log_target = np.log(np.maximum(_sigmoid(beta * (sc_g - s_ref) + mu), 1e-12))
        log_prop = beta_prop * (sc_g - s_ref)
        log_env = float(np.max(log_target - log_prop))
        for _ in range(32):
            seq, sc = _draw_tilted(beta_prop)
            if sc > best_sc:
                best_seq, best_sc = seq, sc
            if sc < wthr:
                continue
            log_r = math.log(max(float(_sigmoid(beta * (sc - s_ref) + mu)), 1e-12)) - beta_prop * (sc - s_ref) - log_env
            if math.log(max(rng.random(), 1e-15)) <= log_r:
                return seq
        return best_seq
    else:
        for _ in range(16):
            seq, sc = _draw_tilted(beta_prop)
            if sc > best_sc:
                best_seq, best_sc = seq, sc
            if sc >= wthr:
                return seq
        return best_seq


def _sample_overlapping_cluster(rng, cluster_sites, motifs, affinities, base_freq, bg_trans):
    """Exact Boltzmann energy-sum forward-backward sampling for a cluster of overlapping sites.

    cluster_sites: list of (m_idx, start, strand) covering [c_start, c_end).
    Returns (c_start, uint8 array of length c_end - c_start).
    """
    c_start = min(st for _, st, _ in cluster_sites)
    c_end = max(st + motifs[m]["width"] for m, st, _ in cluster_sites)
    L_c = c_end - c_start

    # Accumulate additive 1-body (4, L_c) and 2-body (4, 4, L_c - 1) log-energies
    e1 = np.zeros((4, L_c), dtype=float)
    e1[:, 0] = np.log(np.maximum(base_freq, 1e-9))
    e2 = np.zeros((4, 4, max(L_c - 1, 0)), dtype=float)
    if L_c > 1:
        e2[:, :, :] = np.log(np.maximum(bg_trans, 1e-9))[:, :, None]

    for m, st, sd in cluster_sites:
        mot = motifs[m]
        W = mot["width"]
        aff = affinities[m]
        beta = 1.0 if aff["mode"] == "pfm" else float(aff["beta"])
        off = st - c_start
        if mot["kind"] == "pwm":
            llr = mot["llr_mono"]
            if sd == 1:
                llr = llr[::-1, ::-1]
            e1[:, off : off + W] += beta * llr
        else:
            li = mot["llr_init"]
            ls = mot["llr_step"]
            if sd == 0:
                e1[:, off] += beta * li
                e2[:, :, off : off + W - 1] += beta * ls
            else:
                # Reverse-complement ADM: last position in forward coords corresponds to pos 0 of motif RC
                e1[:, off + W - 1] += beta * li[::-1]
                # Step (b_j, b_{j+1}) on + strand corresponds to RC step (3 - b_{j+1}, 3 - b_j) at motif step W-2-j
                for j in range(W - 1):
                    # ls[a_rc, b_rc, step] -> forward (b_j, b_{j+1}) = (3 - b_rc, 3 - a_rc)
                    step = W - 2 - j
                    rc_mat = ls[:, :, step][::-1, ::-1].T
                    e2[:, :, off + j] += beta * rc_mat

    # Exact forward-backward over the chain of length L_c
    bmsg = np.zeros((L_c, 4), dtype=float)
    for j in range(L_c - 2, -1, -1):
        m_ab = e2[:, :, j] + (e1[:, j + 1] + bmsg[j + 1])[None, :]
        mx = m_ab.max(axis=1)
        bmsg[j] = mx + np.log(np.sum(np.exp(m_ab - mx[:, None]), axis=1))
    seq = np.empty(L_c, dtype=np.uint8)
    lp0 = e1[:, 0] + bmsg[0]
    lp0 -= lp0.max()
    p0 = np.exp(lp0)
    p0 /= p0.sum()
    seq[0] = int((p0.cumsum() > rng.random()).argmax())
    for j in range(1, L_c):
        lp = e2[seq[j - 1], :, j - 1] + e1[:, j] + bmsg[j]
        lp -= lp.max()
        pj = np.exp(lp)
        pj /= pj.sum()
        seq[j] = int((pj.cumsum() > rng.random()).argmax())
    return c_start, seq


# --------------------------------------------------------------------------- joint Gibbs placement & generation

def _site_phi_vector(L, anchor_val, mot, apot, stranded):
    """Return (2, n_pos) array of 1-body log-potentials for motif at positions 0..L-W."""
    W = mot["width"]
    n_pos = L - W + 1
    if n_pos <= 0:
        return np.zeros((2, 0), dtype=float)
    phi_tab = apot["phi"]
    dx_min = apot["dx_min"]
    n_dx = phi_tab.shape[1]
    pos = np.arange(n_pos, dtype=float)
    coords = (pos - anchor_val) if stranded else (pos + 0.5 * (W - 1.0) - anchor_val)
    idx = np.clip(np.rint(coords).astype(int) - dx_min, 0, n_dx - 1)
    return phi_tab[:, idx].copy()


def _gibbs_place_sites(rng, L, anchor_val, motif_list, model, gibbs_sweeps=4):
    """Place motif_list = [m_0, m_1, ...] jointly via exact conditional Gibbs sweeps.

    Returns list of (m_idx, start, strand) sorted by start.
    """
    K = len(motif_list)
    if K == 0:
        return []
    motifs = model["motifs"]
    apots = model["anchor_potentials"]
    stranded = model["stranded"]
    sp = model["spacing"]
    psi = sp["psi"]
    psi_far = sp.get("psi_far", np.zeros((len(motifs), len(motifs)), dtype=float))
    d_min = sp["d_min"]
    d_max = sp["d_max"]

    # Filter out motifs wider than L
    m_list = [m for m in motif_list if motifs[m]["width"] <= L]
    K = len(m_list)
    if K == 0:
        return []

    phi_cache = [_site_phi_vector(L, anchor_val, motifs[m], apots[m], stranded) for m in m_list]
    widths = [motifs[m]["width"] for m in m_list]
    n_pos_list = [L - w + 1 for w in widths]

    def _cond_logp(k, placed):
        """Log-probability (2, n_pos) for site k given already-placed sites (list of (j, st, sd))."""
        m_k = m_list[k]
        W_k = widths[k]
        n_pos = n_pos_list[k]
        lp = phi_cache[k].copy()  # (2, n_pos)
        pos_arr = np.arange(n_pos, dtype=int)
        for j, st_j, sd_j in placed:
            m_j = m_list[j]
            W_j = widths[j]
            # Split candidate positions into left of j (pos <= st_j) vs right of j (pos > st_j)
            # Case 1: k is on the left of j -> d = st_j - (pos + W_k)
            left = pos_arr <= st_j
            if left.any():
                d_left = st_j - (pos_arr[left] + W_k)
                bad = d_left < d_min
                if bad.any():
                    lp[:, pos_arr[left][bad]] = -np.inf
                in_rng = (d_left >= d_min) & (d_left <= d_max)
                if in_rng.any():
                    p_in = pos_arr[left][in_rng]
                    di = d_left[in_rng] - d_min
                    # Orientation o = 2*sd_k + sd_j
                    lp[0, p_in] += psi[m_k, m_j, di, sd_j]
                    lp[1, p_in] += psi[m_k, m_j, di, 2 + sd_j]
                far_l = d_left > d_max
                if far_l.any():
                    lp[:, pos_arr[left][far_l]] += psi_far[m_k, m_j]
            # Case 2: k is on the right of j -> d = pos - (st_j + W_j)
            right = pos_arr > st_j
            if right.any():
                d_right = pos_arr[right] - (st_j + W_j)
                bad = d_right < d_min
                if bad.any():
                    lp[:, pos_arr[right][bad]] = -np.inf
                in_rng = (d_right >= d_min) & (d_right <= d_max)
                if in_rng.any():
                    p_in = pos_arr[right][in_rng]
                    di = d_right[in_rng] - d_min
                    # Orientation o = 2*sd_j + sd_k
                    lp[0, p_in] += psi[m_j, m_k, di, 2 * sd_j]
                    lp[1, p_in] += psi[m_j, m_k, di, 2 * sd_j + 1]
                far_r = d_right > d_max
                if far_r.any():
                    lp[:, pos_arr[right][far_r]] += psi_far[m_j, m_k]
            # For same motif, disallow exact same position or strong self-overlap
            if m_k == m_j:
                min_sep = max(1, W_k - min(W_k // 2, -d_min))
                too_close = np.abs(pos_arr - st_j) < min_sep
                lp[:, too_close] = -np.inf
        return lp

    def _sample_from_lp(lp):
        flat = lp.ravel()
        mx = float(np.max(flat))
        if not np.isfinite(mx):
            return None
        w = np.exp(np.clip(flat - mx, -50.0, 0.0))
        tot = float(w.sum())
        if tot <= 0 or not np.isfinite(tot):
            return None
        w /= tot
        idx = int((w.cumsum() > rng.random()).argmax())
        n_pos = lp.shape[1]
        return int(idx % n_pos), int(idx // n_pos)

    # Sequential initialization in random order
    order = rng.permutation(K).tolist()
    pos_st = [None] * K
    pos_sd = [0] * K
    placed = []
    for k in order:
        lp = _cond_logp(k, placed)
        draw = _sample_from_lp(lp)
        if draw is not None:
            st, sd = draw
            pos_st[k] = st
            pos_sd[k] = sd
            placed.append((k, st, sd))

    active = [k for k in range(K) if pos_st[k] is not None]
    if len(active) >= 2 and gibbs_sweeps > 0:
        for _ in range(int(gibbs_sweeps)):
            for k in rng.permutation(active):
                others = [(j, pos_st[j], pos_sd[j]) for j in active if j != k]
                lp = _cond_logp(k, others)
                draw = _sample_from_lp(lp)
                if draw is not None:
                    pos_st[k], pos_sd[k] = draw

    out = [(m_list[k], int(pos_st[k]), int(pos_sd[k])) for k in active]
    out.sort(key=lambda x: x[1])
    return out


def generate_syntax_sequences(
    model,
    n,
    seed=0,
    length=None,
    anchor=None,
    with_motifs=True,
    cooccurrence=None,
    gibbs_sweeps=4,
    chunk=2000,
):
    """Sample n sequences from a fit_syntax_model() model.

    cooccurrence: override model's default ("empirical" or "parametric").
    Returns dict: sequences (list of str), codes (list of uint8 arrays),
    sites (list per seq of (motif_idx, start, strand)), anchors, seed.
    """
    rng = np.random.default_rng(seed)
    n = int(n)
    if length is not None:
        lengths = np.full(n, int(length), dtype=np.int32)
        if anchor is not None:
            anchors = _resolve_anchors(lengths, anchor)
        elif model["anchor_spec"] == "custom":
            src_idx = rng.integers(0, len(model["anchors"]), size=n)
            anchors = model["anchors"][src_idx].astype(float)
        else:
            anchors = _resolve_anchors(lengths, model["anchor_spec"])
    else:
        src_idx = rng.integers(0, len(model["lengths"]), size=n)
        lengths = model["lengths"][src_idx].astype(np.int32)
        if anchor is not None:
            anchors = _resolve_anchors(lengths, anchor)
        else:
            anchors = model["anchors"][src_idx].astype(float)

    motifs = model["motifs"]
    affinities = model["affinities"]
    M = len(motifs)
    base_freq = model["base_freq"]
    bg_trans = model["bg_trans"]
    cooc_mode = cooccurrence or model.get("cooccurrence_mode", "parametric")

    # Sample count vectors
    if with_motifs and M > 0:
        if cooc_mode == "parametric":
            count_vecs = _sample_ising_counts(rng, model["ising"], n)
        elif cooc_mode == "empirical":
            # Sample from soft posterior counts per real sequence using Poisson/Bernoulli thinning
            src_c = rng.integers(0, len(model["soft_counts"]), size=n)
            sc = model["soft_counts"][src_c]
            # Integer part + Bernoulli(fractional part) preserves exact mean AND joint co-occurrence!
            base_k = np.floor(sc).astype(np.int32)
            frac = sc - base_k
            count_vecs = base_k + (rng.random(sc.shape) < frac).astype(np.int32)
        else:
            raise ValueError(f"cooccurrence must be 'parametric' or 'empirical', got {cooc_mode}")
    else:
        count_vecs = np.zeros((n, M), dtype=np.int32)

    sp = model["spacing"]
    psi = sp["psi"]
    d_min, d_max = sp["d_min"], sp["d_max"]

    sites_all = []
    fixed_rows = []
    for i in range(n):
        L = int(lengths[i])
        fx = np.full(L, 4, dtype=np.uint8)
        if with_motifs and M > 0:
            cv = count_vecs[i]
            m_list = []
            for m in range(M):
                m_list.extend([m] * int(cv[m]))
            placed = _gibbs_place_sites(rng, L, float(anchors[i]), m_list, model, gibbs_sweeps=gibbs_sweeps)
        else:
            placed = []

        # Group overlapping sites into connected components for Boltzmann overlap synthesis
        if placed:
            clusters = []
            cur = [placed[0]]
            cur_end = placed[0][1] + motifs[placed[0][0]]["width"]
            for s in placed[1:]:
                st_s = s[1]
                en_s = st_s + motifs[s[0]]["width"]
                if st_s < cur_end:
                    cur.append(s)
                    cur_end = max(cur_end, en_s)
                else:
                    clusters.append(cur)
                    cur = [s]
                    cur_end = en_s
            clusters.append(cur)

            # Compute cooperative energy boost per site for cooperative affinity lowering
            coop_boost = [0.0] * len(placed)
            for a_i in range(len(placed)):
                ma, sta, sda = placed[a_i]
                Wa = motifs[ma]["width"]
                for b_i in range(a_i + 1, len(placed)):
                    mb, stb, sdb = placed[b_i]
                    d = stb - (sta + Wa)
                    if d_min <= d <= d_max:
                        val = float(psi[ma, mb, d - d_min, 2 * sda + sdb])
                        if val > 0:
                            coop_boost[a_i] += 0.5 * val
                            coop_boost[b_i] += 0.5 * val
            boost_map = {placed[idx]: coop_boost[idx] for idx in range(len(placed))}

            for cl in clusters:
                if len(cl) == 1:
                    m, st, sd = cl[0]
                    b = _sample_single_site_bases(
                        rng, motifs[m], affinities[m], base_freq, bg_trans, coop_mu_boost=boost_map[cl[0]]
                    )
                    if sd == 1:
                        b = (3 - b[::-1]).astype(np.uint8)
                    fx[st : st + len(b)] = b
                else:
                    c_st, c_seq = _sample_overlapping_cluster(rng, cl, motifs, affinities, base_freq, bg_trans)
                    fx[c_st : c_st + len(c_seq)] = c_seq

        sites_all.append(placed)
        fixed_rows.append(fx)

    # Exact Markov bridge sampling for all non-site bases
    codes = [None] * n
    for L in np.unique(lengths):
        idx = np.flatnonzero(lengths == L)
        for a in range(0, len(idx), chunk):
            part = idx[a : a + chunk]
            fx = np.stack([fixed_rows[i] for i in part]) if L > 0 else np.zeros((len(part), 0), dtype=np.uint8)
            g = _bridge(rng, int(L), fx, model["pi"], model["T"])
            for r_i, orig_i in enumerate(part):
                codes[orig_i] = g[r_i]

    return {
        "sequences": decode(codes),
        "codes": codes,
        "sites": sites_all,
        "anchors": anchors,
        "seed": seed,
    }


# --------------------------------------------------------------------------- syntax-aware diagnostics & comparison

def _js_divergence(p, q):
    p = np.asarray(p, dtype=float)
    q = np.asarray(q, dtype=float)
    ps, qs = p.sum(), q.sum()
    if ps <= 0 or qs <= 0:
        return float("nan")
    p = p / ps
    q = q / qs
    m = 0.5 * (p + q)
    mask_p = p > 0
    mask_q = q > 0
    kl_p = float(np.sum(p[mask_p] * np.log2(p[mask_p] / np.maximum(m[mask_p], 1e-300))))
    kl_q = float(np.sum(q[mask_q] * np.log2(q[mask_q] / np.maximum(m[mask_q], 1e-300))))
    return 0.5 * (kl_p + kl_q)


def _ks_distance(x, y):
    if len(x) == 0 or len(y) == 0:
        return float("nan")
    x = np.sort(np.asarray(x, dtype=float))
    y = np.sort(np.asarray(y, dtype=float))
    pts = np.concatenate([x, y])
    cdf_x = np.searchsorted(x, pts, side="right") / len(x)
    cdf_y = np.searchsorted(y, pts, side="right") / len(y)
    return float(np.max(np.abs(cdf_x - cdf_y)))


def _extract_syntax_summary(codes, model, anchors=None):
    """Scan a sequence set with the model's motifs to measure rates, affinities, co-occurrence,
    anchor positions, and pairwise spacing-orientation distributions."""
    motifs = model["motifs"]
    M = len(motifs)
    N = len(codes)
    lengths = np.array([len(c) for c in codes], dtype=np.int32)
    if anchors is None:
        anchors = _resolve_anchors(lengths, model["anchor_spec"] if model["anchor_spec"] != "custom" else "center")
    else:
        anchors = _resolve_anchors(lengths, anchors)

    strong_thrs = model["strong_thrs"]
    weak_thrs = model["weak_thrs"]
    stranded = model["stranded"]
    sp = model["spacing"]
    d_min, d_max = sp["d_min"], sp["d_max"]
    n_d = d_max - d_min + 1
    rc_ori_map = np.array([3, 1, 2, 0], dtype=int)

    counts_strong = np.zeros((N, M), dtype=np.int32)
    scores_by_m = [[] for _ in range(M)]
    anchor_hists = []
    hits_strong = []

    for m in range(M):
        mot = motifs[m]
        W = mot["width"]
        hs = _scan_motif_hits(codes, mot, weak_thrs[m])
        hs_str = []
        apot = model["anchor_potentials"][m]
        lo, n_dx = apot["dx_min"], apot["phi"].shape[1]
        ah = np.zeros((2, n_dx), dtype=float)
        for r in range(N):
            s_hits = []
            for st, sd, sc in hs[r]:
                # Track full affinity spectrum down to weak_thr so weak/moderate affinity preservation is measured
                scores_by_m[m].append(sc)
                if sc >= strong_thrs[m]:
                    s_hits.append((st, sd, sc))
                    coord = (st - anchors[r]) if stranded else (st + 0.5 * (W - 1.0) - anchors[r])
                    idx = int(round(coord)) - lo
                    if 0 <= idx < n_dx:
                        ah[sd, idx] += 1.0
            counts_strong[r, m] = len(s_hits)
            hs_str.append(s_hits)
        hits_strong.append(hs_str)
        anchor_hists.append(ah)

    pair_hist = np.zeros((M, M, n_d, 4), dtype=float)
    for r in range(N):
        seq_h = []
        for m in range(M):
            for st, sd, sc in hits_strong[m][r]:
                seq_h.append((st, m, sd))
        if len(seq_h) < 2:
            continue
        seq_h.sort(key=lambda x: (x[0], x[1], x[2]))
        for i in range(len(seq_h)):
            st1, m1, sd1 = seq_h[i]
            W1 = motifs[m1]["width"]
            for j in range(i + 1, len(seq_h)):
                st2, m2, sd2 = seq_h[j]
                d = st2 - (st1 + W1)
                if d > d_max:
                    break
                if d < d_min:
                    continue
                pair_hist[m1, m2, d - d_min, 2 * sd1 + sd2] += 1.0

    if not stranded:
        pair_hist = 0.5 * (pair_hist + pair_hist.transpose(1, 0, 2, 3)[:, :, :, rc_ori_map])

    pres = (counts_strong > 0).astype(float)
    if M >= 2 and N > 1:
        # Pairwise presence correlation
        std = pres.std(axis=0)
        cooc_corr = np.zeros((M, M), dtype=float)
        for a in range(M):
            for b in range(M):
                if std[a] > 0 and std[b] > 0:
                    cooc_corr[a, b] = float(np.corrcoef(pres[:, a], pres[:, b])[0, 1])
    else:
        cooc_corr = np.zeros((M, M), dtype=float)

    return {
        "counts_strong": counts_strong,
        "rates": counts_strong.mean(axis=0) if M else np.zeros(0),
        "scores": [np.array(s, dtype=float) for s in scores_by_m],
        "anchor_hists": anchor_hists,
        "pair_hist": pair_hist,
        "cooc_corr": cooc_corr,
    }


def compare_syntax_sequences(real, generated, model, real_anchors=None, gen_anchors=None, k_values=(1, 2, 3, 4, 5, 6), max_sequences=200000):
    """Compare real vs generated sequences across k-mers, rates, affinities, co-occurrence,
    anchor positioning, and pairwise spacing + orientation distributions."""
    from .generate import compare_sequences as _base_compare

    gen_codes = generated["codes"] if isinstance(generated, dict) else generated
    if gen_anchors is None and isinstance(generated, dict) and "anchors" in generated:
        gen_anchors = generated["anchors"]
    R = _as_codes(real, max_sequences)
    G = _as_codes(gen_codes, max_sequences)

    # Base k-mer + GC comparison (pass model=None so we add our richer v2 site/syntax stats)
    res = _base_compare(R, G, model=None, k_values=k_values, max_sequences=max_sequences)

    sr = _extract_syntax_summary(R, model, anchors=real_anchors)
    sg = _extract_syntax_summary(G, model, anchors=gen_anchors)
    M = len(model["motifs"])
    names = model["names"]

    # Per-motif rates, affinities (KS + mean diff), and anchor-position JS divergence
    sites_cmp = {}
    for m in range(M):
        ks = _ks_distance(sr["scores"][m], sg["scores"][m])
        anc_js = _js_divergence(sr["anchor_hists"][m].ravel(), sg["anchor_hists"][m].ravel())
        r_mean_sc = float(sr["scores"][m].mean()) if len(sr["scores"][m]) else float("nan")
        g_mean_sc = float(sg["scores"][m].mean()) if len(sg["scores"][m]) else float("nan")
        sites_cmp[names[m]] = {
            "real_per_seq": float(sr["rates"][m]),
            "gen_per_seq": float(sg["rates"][m]),
            "affinity_ks": ks,
            "real_mean_score": r_mean_sc,
            "gen_mean_score": g_mean_sc,
            "anchor_js": anc_js,
        }
    res["sites"] = sites_cmp

    # Co-occurrence comparison (off-diagonal pairwise correlation MAE & Pearson r)
    if M >= 2:
        iu = np.triu_indices(M, k=1)
        cr, cg = sr["cooc_corr"][iu], sg["cooc_corr"][iu]
        cooc_mae = float(np.mean(np.abs(cr - cg)))
        cooc_r = float(np.corrcoef(cr, cg)[0, 1]) if np.std(cr) > 1e-8 and np.std(cg) > 1e-8 else float("nan")
    else:
        cooc_mae, cooc_r = 0.0, float("nan")
    res["cooccurrence"] = {"corr_mae": cooc_mae, "corr_r": cooc_r, "real_corr": sr["cooc_corr"], "gen_corr": sg["cooc_corr"]}

    # Pairwise spacing & orientation comparison
    pair_js_list = []
    ori_js_list = []
    pair_details = {}
    for a in range(M):
        for b in range(a if not model["stranded"] else 0, M):
            hr = sr["pair_hist"][a, b]
            hg = sg["pair_hist"][a, b]
            if hr.sum() < 10 and hg.sum() < 10:
                continue
            pjs = _js_divergence(hr.ravel(), hg.ravel())
            ojs = _js_divergence(hr.sum(axis=0), hg.sum(axis=0))
            pair_js_list.append(pjs)
            ori_js_list.append(ojs)
            pair_details[f"{names[a]}__{names[b]}"] = {
                "real_pairs": float(hr.sum()),
                "gen_pairs": float(hg.sum()),
                "spacing_ori_js": pjs,
                "orientation_js": ojs,
            }
    res["syntax"] = {
        "mean_spacing_ori_js": float(np.nanmean(pair_js_list)) if pair_js_list else float("nan"),
        "mean_orientation_js": float(np.nanmean(ori_js_list)) if ori_js_list else float("nan"),
        "pairs": pair_details,
    }
    return res
