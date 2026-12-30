"""Intentional undersampling diagnostic benchmark for genint-syntax (v2 vs v1 vs naive).

Constructs a synthetic biophysical ground truth combining:
  - Co-occurring sharp dimer (A, B) at exact spacing d=4, orientation +-
  - Strong-anchor + weak-partner dimer (A, C) at exact spacing d=2, orientation ++ (C mostly weak)
  - TSS-anchored motif (TATA at TSS - 30 bp, + strand)
  - Soft / saturated affinity motif (D, Fermi-Dirac / lower effective stringency beta=0.55)
  - Adjacent-dinucleotide coupled motif (E, ADM coupling at step 2->3)
  - 3D steric pair (F, G) with helical clash exclusion and grazing-contact preference

Intentionally subsamples training sets N in {200, 500, 1500, 5000} and evaluates generated
sequences against a locked held-out test set (N_test = 4000) across:
  - Co-occurrence correlation MAE
  - Spacing + orientation JS divergence (overall & sparse weak-partner pair)
  - TSS anchor positional JS divergence
  - Affinity score KS distance (especially on soft/saturated motif D)
  - 6-mer log-frequency correlation
  - 3D steric clash violation rate under undersampling

Run: PYTHONPATH=. python3 examples/benchmark_undersampling.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

import tss_motif as tm
from tss_motif.genint_syntax import _compute_3d_steric_prior, _sample_single_site_bases, _score_windows_1seq


def _pwm(cons, strength=0.94):
    bases = "ACGT"
    W = len(cons)
    m = np.full((4, W), (1.0 - strength) / 3.0)
    for j, ch in enumerate(cons):
        m[bases.index(ch), j] = strength
    return m


def _sample_pwm(rng, mat, beta=1.0):
    p = np.power(np.maximum(mat, 1e-6), beta)
    p /= p.sum(axis=0, keepdims=True)
    return (p.cumsum(axis=0) > rng.random(mat.shape[1])[None, :]).argmax(axis=0).astype(np.uint8)


def _rc(a):
    return (3 - a[::-1]).astype(np.uint8)


def _decode(arrs):
    lut = np.frombuffer(b"ACGT", np.uint8)
    return [lut[a].tobytes().decode() for a in arrs]


def build_ground_truth():
    """Define 7 motifs covering PWMs, ADM, soft/saturated affinity, TSS anchor, and 3D sterics."""
    mA = _pwm("GATAAGAT", 0.95)
    mB = _pwm("CAGCTGTC", 0.95)
    mC = _pwm("GGAAGTCC", 0.95)
    mTATA = _pwm("TATAAAAG", 0.94)
    mD = _pwm("TGACTCAG", 0.95)  # planted with soft affinity (beta=0.55)
    mF = _pwm("AGGTCAAG", 0.94)
    mG = _pwm("CCAATCAG", 0.94)

    # ADM motif E with strong step 2->3 coupling (CG or TA)
    monoE = _pwm("ACGATGCG", 0.92)
    monoE[:, 2] = [0.04, 0.46, 0.04, 0.46]
    monoE[:, 3] = [0.46, 0.04, 0.46, 0.04]
    transE = np.zeros((16, 7), dtype=float)
    for j in range(7):
        for a in range(4):
            for b in range(4):
                transE[a * 4 + b, j] = monoE[b, j + 1]
    transE[1 * 4 + 2, 2] = 0.94; transE[1 * 4 + 0, 2] = 0.02; transE[1 * 4 + 1, 2] = 0.02; transE[1 * 4 + 3, 2] = 0.02
    transE[3 * 4 + 0, 2] = 0.94; transE[3 * 4 + 2, 2] = 0.02; transE[3 * 4 + 1, 2] = 0.02; transE[3 * 4 + 3, 2] = 0.02

    motifs = [
        {"name": "A_anchor", "counts": mA},
        {"name": "B_dimer", "counts": mB},
        {"name": "C_weakpartner", "counts": mC},
        {"name": "TATA_tss", "counts": mTATA},
        {"name": "D_softaff", "counts": mD},
        {"name": "E_adm", "adm": {"mono": monoE, "trans": transE}, "counts": monoE},
        {
            "name": "F_3d",
            "counts": mF,
            "struct3d": {"pfm_position": 4.0, "phi_deg": 45.0, "r_A": 15.0, "z_A": 0.0, "rg_A": 12.0},
        },
        {
            "name": "G_3d",
            "counts": mG,
            "struct3d": {"pfm_position": 4.0, "phi_deg": 225.0, "r_A": 15.0, "z_A": 0.0, "rg_A": 12.0},
        },
    ]
    return motifs, monoE


def sample_ground_truth_dataset(motifs, monoE, n, seed=0, L=110, tss=75.0):
    rng = np.random.default_rng(seed)
    # Precompute 3D steric energy for F (idx 6) and G (idx 7) so ground truth obeys 3D sterics
    fg_prep = [
        {"width": 8, "struct3d": motifs[6]["struct3d"]},
        {"width": 8, "struct3d": motifs[7]["struct3d"]},
    ]
    psi_fg, _ = _compute_3d_steric_prior(fg_prep, max_overlap=0, max_spacing=25, rg_scale=1.5, j_clash=8.0, j_coop=1.8)
    # Normalize sampling weights over (d in 0..25, o in 0..3) for F+G pairs
    w_fg = np.exp(psi_fg[0, 1])
    w_fg = w_fg / w_fg.sum()
    flat_w_fg = w_fg.ravel()

    mA, mB, mC = motifs[0]["counts"], motifs[1]["counts"], motifs[2]["counts"]
    mTATA, mD = motifs[3]["counts"], motifs[4]["counts"]
    mF, mG = motifs[6]["counts"], motifs[7]["counts"]

    seqs = []
    for _ in range(n):
        s = rng.integers(0, 4, size=L, dtype=np.uint8)
        taken = np.zeros(L, dtype=bool)

        def _place(st, seq_m):
            if st < 0 or st + len(seq_m) > L or taken[st : st + len(seq_m)].any():
                return False
            s[st : st + len(seq_m)] = seq_m
            taken[st : st + len(seq_m)] = True
            return True

        # 1) TSS-anchored TATA at TSS - 30 (+ strand, sharp +/- 1 bp)
        if rng.random() < 0.38:
            pos_t = int(tss) - 30 + int(rng.choice([-1, 0, 0, 0, 0, 1]))
            _place(pos_t, _sample_pwm(rng, mTATA, beta=1.0))

        # 2) Sharp dimer A + B at d=4, orientation +- (co-occurring)
        u = rng.random()
        if u < 0.30:
            st1 = int(rng.integers(5, 30))
            if _place(st1, _sample_pwm(rng, mA, beta=1.0)):
                _place(st1 + 8 + 4, _rc(_sample_pwm(rng, mB, beta=1.0)))
        elif u < 0.52:
            # 3) Strong-anchor A + WEAK partner C at d=2, orientation ++
            st1 = int(rng.integers(5, 30))
            if _place(st1, _sample_pwm(rng, mA, beta=1.0)):
                # Only 12% strong C, 88% weak C (beta=0.45)
                beta_c = 1.0 if rng.random() < 0.12 else 0.45
                _place(st1 + 8 + 2, _sample_pwm(rng, mC, beta=beta_c))

        # 4) Soft-affinity motif D (beta=0.55 -> broad moderate-affinity spectrum!)
        if rng.random() < 0.40:
            for _t in range(10):
                st = int(rng.integers(5, L - 13))
                if not taken[st : st + 8].any():
                    inst = _sample_pwm(rng, mD, beta=0.55)
                    if rng.random() < 0.5:
                        inst = _rc(inst)
                    _place(st, inst)
                    break

        # 5) ADM-coupled motif E
        if rng.random() < 0.28:
            for _t in range(10):
                st = int(rng.integers(5, L - 13))
                if not taken[st : st + 8].any():
                    inst = _sample_pwm(rng, monoE, beta=0.95)
                    if rng.random() < 0.5:
                        inst[2], inst[3] = 1, 2  # CG
                    else:
                        inst[2], inst[3] = 3, 0  # TA
                    _place(st, inst)
                    break

        # 6) 3D-steric pair (F, G) following helical clash exclusion + grazing preference
        if rng.random() < 0.20:
            idx = int(rng.choice(len(flat_w_fg), p=flat_w_fg))
            d_fg, o_fg = idx // 4, idx % 4
            sd1, sd2 = o_fg // 2, o_fg % 2
            st1 = int(rng.integers(5, L - 20 - d_fg))
            st2 = st1 + 8 + d_fg
            if st2 + 8 <= L and not taken[st1 : st1 + 8].any() and not taken[st2 : st2 + 8].any():
                b1 = _sample_pwm(rng, mF, beta=0.95)
                b2 = _sample_pwm(rng, mG, beta=0.95)
                if sd1:
                    b1 = _rc(b1)
                if sd2:
                    b2 = _rc(b2)
                _place(st1, b1)
                _place(st2, b2)

        seqs.append(s)

    return _decode(seqs), np.full(n, tss, dtype=float), psi_fg


def run_benchmark():
    motifs, monoE = build_ground_truth()
    motifs_pwm_only = [{"name": m["name"], "counts": m["counts"]} for m in motifs]
    test_seqs, test_tss, psi_fg_true = sample_ground_truth_dataset(motifs, monoE, 4000, seed=999)
    # Reference model fitted on large dataset purely to provide consistent scanning thresholds for comparison
    ref_model = tm.fit_syntax_model(test_seqs, motifs, markov_order=1, anchor=test_tss, stranded=True)

    # Identify true 3D clashing (d, o) cells for F-G (psi_fg_true < -2.0)
    clash_mask_fg = psi_fg_true[0, 1] < -2.0  # shape (26, 4) for d=0..25

    sample_sizes = [200, 500, 1500, 5000]
    rows = []
    print(f"{'N':>5} | {'Variant':<16} | {'6mer_r':>6} | {'CoocMAE':>7} | {'AB_JS':>6} | {'AC_peak':>7} | {'TATA_JS':>7} | {'D_affKS':>7} | {'FG_clash%':>9}")
    print("-" * 92)

    for N in sample_sizes:
        tr_seqs, tr_tss, _ = sample_ground_truth_dataset(motifs, monoE, N, seed=100 + N)

        configs = [
            ("v1_indep", "v1"),
            ("v2_naive", "naive"),
            ("v2_full_emp", "full_emp"),
            ("v2_full_param", "full_param"),
        ]
        for label, kind in configs:
            t0 = time.perf_counter()
            if kind == "v1":
                mod = tm.fit_generative_model(tr_seqs, motifs_pwm_only, markov_order=1, null_sequences=3000)
                gen = tm.generate_sequences(mod, 3000, seed=42)
                ac_peak_ok = 0.0
            elif kind == "naive":
                # No weak fallback, raw PFM affinity, tiny shrinkage (overfits noise!), no 3D prior
                mod = tm.fit_syntax_model(
                    tr_seqs, motifs_pwm_only, markov_order=1, anchor=tr_tss, stranded=True,
                    strong_pvalue=3.5, weak_pvalue=3.5, affinity_mode="pfm",
                    cooccurrence="empirical", weak_shrinkage=0.2, spacing_smooth_sigma=0.0,
                    anchor_smooth_sigma=0.0, anchor_prior=0.2, steric_prior_weight=0.0,
                )
                gen = tm.generate_sequences(mod, 3000, seed=42)
                sp = mod["spacing"]
                di2 = 2 - sp["d_min"]
                bdi, bo = np.unravel_index(np.argmax(sp["psi"][0, 2]), sp["psi"][0, 2].shape)
                ac_peak_ok = float(bdi == di2 and bo == 0)
            else:
                cooc = "empirical" if kind == "full_emp" else "parametric"
                mod = tm.fit_syntax_model(
                    tr_seqs, motifs, markov_order=1, anchor=tr_tss, stranded=True,
                    strong_pvalue=3.5, weak_pvalue=1.8, affinity_mode="fermi_dirac",
                    cooccurrence=cooc, min_pair_counts=60.0, weak_weight_exponent=0.7,
                    weak_tier_decay=0.75, weak_shrinkage=3.0, spacing_smooth_sigma=3.0,
                    anchor_smooth_sigma=5.0, anchor_prior=5.0, steric_prior_weight=1.0,
                )
                gen = tm.generate_sequences(mod, 3000, seed=42)
                sp = mod["spacing"]
                di2 = 2 - sp["d_min"]
                bdi, bo = np.unravel_index(np.argmax(sp["psi"][0, 2]), sp["psi"][0, 2].shape)
                ac_peak_ok = float(bdi == di2 and bo == 0)

            dt = time.perf_counter() - t0
            cmp = tm.compare_syntax_sequences(
                test_seqs, gen, ref_model,
                real_anchors=test_tss, gen_anchors=np.full(3000, 75.0),
            )
            ab_js = cmp["syntax"]["pairs"].get("A_anchor__B_dimer", {}).get("spacing_ori_js", float("nan"))
            tata_js = cmp["sites"]["TATA_tss"]["anchor_js"]
            d_ks = cmp["sites"]["D_softaff"]["affinity_ks"]
            cooc_mae = cmp["cooccurrence"]["corr_mae"]
            k6_r = cmp["kmers"][6]["r"]

            # Measure F-G 3D clash violation rate in generated sequences
            from tss_motif.genint_syntax import _extract_syntax_summary
            sg = _extract_syntax_summary(gen["codes"], ref_model, anchors=np.full(3000, 75.0))
            d0 = 0 - ref_model["spacing"]["d_min"]
            fg_hist = sg["pair_hist"][6, 7, d0 : d0 + 26, :]
            fg_tot = fg_hist.sum()
            fg_clash_pct = 100.0 * float(fg_hist[clash_mask_fg].sum() / max(fg_tot, 1.0))

            row = {
                "N": N, "variant": label, "time_s": round(dt, 2),
                "kmer6_r": round(k6_r, 4), "cooc_mae": round(cooc_mae, 4),
                "ab_js": round(ab_js, 4), "ac_weak_peak_found": ac_peak_ok,
                "tata_js": round(tata_js, 4), "d_aff_ks": round(d_ks, 4),
                "fg_clash_pct": round(fg_clash_pct, 2),
            }
            rows.append(row)
            print(f"{N:>5} | {label:<16} | {k6_r:6.3f} | {cooc_mae:7.4f} | {ab_js:6.3f} | {ac_peak_ok:7.1f} | {tata_js:7.3f} | {d_ks:7.3f} | {fg_clash_pct:8.2f}%")

    # Also measure test ground-truth F-G clash rate
    from tss_motif.genint_syntax import _extract_syntax_summary
    st = _extract_syntax_summary(tm.generate._as_codes(test_seqs), ref_model, anchors=test_tss)
    d0 = 0 - ref_model["spacing"]["d_min"]
    fg_t = st["pair_hist"][6, 7, d0 : d0 + 26, :]
    print(f"\nGround-truth test F-G clash rate: {100.0 * fg_t[clash_mask_fg].sum() / max(fg_t.sum(), 1.0):.2f}%")
    return rows


if __name__ == "__main__":
    out_rows = run_benchmark()
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(out_rows, indent=2) + "\n")
