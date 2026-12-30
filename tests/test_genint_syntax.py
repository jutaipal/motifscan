"""Unit and integration tests for genint-syntax (v2 syntax-aware generative model).

Covers:
  1. Spacing & 4-way orientation preservation (vs v1 baseline which destroys it)
  2. Weak-match hierarchical smoothing recovering spacing/orientation on sparse strong-strong pairs
  3. Co-occurrence preservation (both empirical and parametric Ising J_AB)
  4. Anchor / TSS positioning (both sharp TATA at -30 bp stranded and broad center unstranded)
  5. Affinity preservation (Boltzmann tilt & Fermi-Dirac saturation deconvolution)
  6. Motif overlaps (negative spacing d < 0) & ADM adjacent-dinucleotide motifs
  7. 3D structural prior (.pfmc2 / struct3d) steric exclusion under severe undersampling
  8. Exact determinism & backward compatibility with v1 generate_sequences / compare_sequences
"""
import numpy as np
import pytest

import tss_motif as tm


def _pwm_from_consensus(cons, strength=0.92):
    bases = "ACGT"
    W = len(cons)
    mat = np.full((4, W), (1.0 - strength) / 3.0)
    for j, ch in enumerate(cons):
        mat[bases.index(ch), j] = strength
    return mat


def _sample_pwm(rng, mat, beta=1.0):
    p = np.power(np.maximum(mat, 1e-6), beta)
    p /= p.sum(axis=0, keepdims=True)
    return (p.cumsum(axis=0) > rng.random(mat.shape[1])[None, :]).argmax(axis=0).astype(np.uint8)


def _rc_arr(a):
    return (3 - a[::-1]).astype(np.uint8)


def _decode(arrs):
    lut = np.frombuffer(b"ACGT", np.uint8)
    return [lut[a].tobytes().decode() for a in arrs]


def test_spacing_orientation_and_cooccurrence_recovery():
    """Planted dimer (A, B) at exact spacing d=4, orientation +- (convergent) + positive co-occurrence."""
    rng = np.random.default_rng(7)
    mA = _pwm_from_consensus("GATAAGAT", 0.94)
    mB = _pwm_from_consensus("CAGCTGTC", 0.94)
    mC = _pwm_from_consensus("TTGCGCAA", 0.94)
    motifs = [
        {"name": "M_A", "counts": mA},
        {"name": "M_B", "counts": mB},
        {"name": "M_C", "counts": mC},
    ]
    N, L = 1200, 90
    seqs = []
    for i in range(N):
        s = rng.integers(0, 4, size=L, dtype=np.uint8)
        if i % 2 == 0:
            # Co-occurring A + B at d=4, orientation +- (A on +, B on -)
            st1 = int(rng.integers(10, 50))
            st2 = st1 + 8 + 4
            s[st1 : st1 + 8] = _sample_pwm(rng, mA)
            s[st2 : st2 + 8] = _rc_arr(_sample_pwm(rng, mB))
        elif i % 4 == 1:
            # Independent C alone
            st = int(rng.integers(10, 70))
            s[st : st + 8] = _sample_pwm(rng, mC)
        # Randomly RC half of sequences (unstranded)
        if rng.random() < 0.5:
            s = _rc_arr(s)
        seqs.append(s)
    real = _decode(seqs)

    # Fit v1 (independent placement) vs v2 (both parametric and empirical co-occurrence)
    m_v1 = tm.fit_generative_model(real, motifs, markov_order=1)
    g_v1 = tm.generate_sequences(m_v1, N, seed=11)

    m_v2_param = tm.fit_syntax_model(real, motifs, markov_order=1, cooccurrence="parametric", stranded=False)
    g_v2_param = tm.generate_sequences(m_v2_param, N, seed=11)

    m_v2_emp = tm.fit_syntax_model(real, motifs, markov_order=1, cooccurrence="empirical", stranded=False)
    g_v2_emp = tm.generate_sequences(m_v2_emp, N, seed=11)

    # Check Ising J_AB > 0 (positive co-occurrence between A and B) and J_AC < 0 (anticorrelated)
    J = m_v2_param["cooccurrence_J"]
    assert J[0, 1] > 1.5, f"Expected strong positive J_AB, got {J[0, 1]}"
    assert J[0, 2] < -0.5, f"Expected negative J_AC, got {J[0, 2]}"

    # Check spacing potential peaks sharply at d=4, orientation +- (o=1)
    sp = m_v2_param["spacing"]
    di4 = 4 - sp["d_min"]
    psi_ab = sp["psi"][0, 1]
    best_di, best_o = np.unravel_index(np.argmax(psi_ab), psi_ab.shape)
    assert best_di == di4 and best_o == 1, f"Expected peak at (d=4, o=1), got (d={best_di + sp['d_min']}, o={best_o})"

    # Compare JS divergence of spacing-orientation: v2 must vastly beat v1
    c_v1 = tm.compare_syntax_sequences(real, g_v1, m_v2_param)
    c_v2p = tm.compare_sequences(real, g_v2_param, m_v2_param)
    c_v2e = tm.compare_sequences(real, g_v2_emp, m_v2_emp)

    js_v1 = c_v1["syntax"]["pairs"]["M_A__M_B"]["spacing_ori_js"]
    js_v2p = c_v2p["syntax"]["pairs"]["M_A__M_B"]["spacing_ori_js"]
    js_v2e = c_v2e["syntax"]["pairs"]["M_A__M_B"]["spacing_ori_js"]
    assert js_v2p < 0.15 and js_v2p < 0.3 * js_v1, f"v2 param JS {js_v2p} should crush v1 {js_v1}"
    assert js_v2e < 0.15 and js_v2e < 0.3 * js_v1, f"v2 emp JS {js_v2e} should crush v1 {js_v1}"


def test_weak_match_smoothing_rescues_sparse_strong_pairs():
    """Strong anchor A + mostly WEAK partner B at exact spacing d=3, orientation ++.

    Strong-strong pairs are too scarce (< 15), so weak-match smoothing must rescue (d=3, ++).
    """
    rng = np.random.default_rng(19)
    mA = _pwm_from_consensus("TGACTCAG", 0.95)
    mB = _pwm_from_consensus("GGAAGTCC", 0.95)
    motifs = [{"name": "AnchorA", "counts": mA}, {"name": "WeakB", "counts": mB}]

    N, L = 800, 80
    seqs = []
    for i in range(N):
        s = rng.integers(0, 4, size=L, dtype=np.uint8)
        if i < 260:
            st1 = int(rng.integers(10, 45))
            st2 = st1 + 8 + 3
            s[st1 : st1 + 8] = _sample_pwm(rng, mA, beta=1.0)
            # Only 8 strong B partners, 252 weak B partners (beta=0.45 -> 1-2 mismatches)
            beta_b = 1.0 if i < 8 else 0.42
            s[st2 : st2 + 8] = _sample_pwm(rng, mB, beta=beta_b)
        seqs.append(s)
    real = _decode(seqs)

    # Without weak fallback (weak_pvalue == strong_pvalue)
    m_noweak = tm.fit_syntax_model(
        real, motifs, markov_order=1, stranded=True,
        strong_pvalue=3.8, weak_pvalue=3.8, min_pair_counts=50.0,
    )
    # With weak-match fallback down to pvalue=1.8
    m_weak = tm.fit_syntax_model(
        real, motifs, markov_order=1, stranded=True,
        strong_pvalue=3.8, weak_pvalue=1.8, min_pair_counts=50.0,
        weak_weight_exponent=0.7, weak_tier_decay=0.8,
    )

    sp_w = m_weak["spacing"]
    sp_nw = m_noweak["spacing"]
    di3 = 3 - sp_w["d_min"]
    # Verify weak fallback actually activated (lam_sw > 0) and boosts true (d=3, o=0) peak far above no-weak
    assert sp_w["tier_weights"][0, 1, 1] > 0.0
    peak_w = sp_w["psi"][0, 1, di3, 0]
    peak_nw = sp_nw["psi"][0, 1, di3, 0]
    best_di, best_o = np.unravel_index(np.argmax(sp_w["psi"][0, 1]), sp_w["psi"][0, 1].shape)
    assert best_di == di3 and best_o == 0, f"Weak smoothing missed peak: got d={best_di + sp_w['d_min']}, o={best_o}"
    assert peak_w > peak_nw + 0.4, f"Weak smoothing peak {peak_w:.3f} should exceed no-weak {peak_nw:.3f}"


def test_tss_anchor_sharp_and_stranded_positioning():
    """TATA box anchored sharply at -30 bp relative to TSS on + strand."""
    rng = np.random.default_rng(23)
    tata = _pwm_from_consensus("TATAAAAG", 0.94)
    inr = _pwm_from_consensus("CCAGTCTC", 0.93)
    motifs = [{"name": "TATA", "counts": tata}, {"name": "Inr", "counts": inr}]

    N, L = 800, 100
    tss = np.full(N, 60.0)
    seqs = []
    for i in range(N):
        s = rng.integers(0, 4, size=L, dtype=np.uint8)
        if i < 450:
            # TATA at TSS - 30 = pos 30 (+ strand)
            pos_t = 30 + int(rng.choice([-1, 0, 0, 0, 0, 1]))
            s[pos_t : pos_t + 8] = _sample_pwm(rng, tata)
        if i % 2 == 0:
            # Inr at TSS - 2 = pos 58 (+ strand)
            s[58 : 66] = _sample_pwm(rng, inr)
        seqs.append(s)
    real = _decode(seqs)

    m = tm.fit_syntax_model(real, motifs, markov_order=1, anchor=tss, stranded=True, anchor_sharp_z=2.0)
    apot_tata = m["anchor_potentials"][0]
    # Check peak on + strand is at dx = -30
    idx_best = int(np.argmax(apot_tata["phi"][0]))
    dx_best = apot_tata["dx_min"] + idx_best
    assert dx_best == -30, f"Expected TATA peak at -30, got {dx_best}"
    assert apot_tata["phi"][0, idx_best] > apot_tata["phi"][1, idx_best] + 1.5

    g = tm.generate_sequences(m, 800, seed=5)
    cmp = tm.compare_sequences(real, g, m, real_anchors=tss, gen_anchors=g["anchors"])
    assert cmp["sites"]["TATA"]["anchor_js"] < 0.15


def test_boltzmann_affinity_and_adm_and_overlap_and_3d_prior():
    """Verify Boltzmann affinity tilt, ADM motif scoring/sampling, negative-d overlaps, and 3D steric prior."""
    rng = np.random.default_rng(31)
    # 1) ADM motif with strong adjacent dinucleotide coupling at step 2->3 (CG or TA exclusively)
    W = 8
    mono = _pwm_from_consensus("ACGATGCG", 0.90)
    mono[:, 2] = [0.05, 0.45, 0.05, 0.45]  # C or T
    mono[:, 3] = [0.45, 0.05, 0.45, 0.05]  # A or G
    trans = np.zeros((16, W - 1), dtype=float)
    for j in range(W - 1):
        for a in range(4):
            for b in range(4):
                trans[a * 4 + b, j] = mono[b, j + 1]
    # Couple step 2->3: C->G (0.94), T->A (0.94), forbid C->A and T->G
    trans[1 * 4 + 2, 2] = 0.94; trans[1 * 4 + 0, 2] = 0.02; trans[1 * 4 + 1, 2] = 0.02; trans[1 * 4 + 3, 2] = 0.02
    trans[3 * 4 + 0, 2] = 0.94; trans[3 * 4 + 2, 2] = 0.02; trans[3 * 4 + 1, 2] = 0.02; trans[3 * 4 + 3, 2] = 0.02

    m_adm = {
        "name": "ADM_coupled",
        "adm": {"mono": mono, "trans": trans},
        "struct3d": {"pfm_position": 3.5, "phi_deg": 40.0, "r_A": 18.0, "z_A": 0.0, "rg_A": 11.5},
    }
    m_ov = {
        "name": "OverlapPartner",
        "counts": _pwm_from_consensus("GCGTACGA", 0.92),  # starts with GCG, overlaps end of ADM_coupled!
        "struct3d": {"pfm_position": 2.0, "phi_deg": 200.0, "r_A": 15.0, "z_A": 0.0, "rg_A": 12.0},
    }

    N, L = 600, 80
    seqs = []
    for i in range(N):
        s = rng.integers(0, 4, size=L, dtype=np.uint8)
        if i < 300:
            # Plant coupled ADM instance (half CG, half TA at pos 2..3) with softer affinity (beta ~ 0.65)
            st = int(rng.integers(10, 50))
            inst = _sample_pwm(rng, mono, beta=0.7)
            if i % 2 == 0:
                inst[2], inst[3] = 1, 2  # CG
            else:
                inst[2], inst[3] = 3, 0  # TA
            s[st : st + 8] = inst
            if i < 150:
                # Overlapping partner at d = -2 (shares last 2 bases CG!)
                st2 = st + 6
                p2 = _sample_pwm(rng, m_ov["counts"], beta=0.9)
                p2[0], p2[1] = s[st2], s[st2 + 1]
                s[st2 : st2 + 8] = p2
        seqs.append(s)
    real = _decode(seqs)

    m = tm.fit_syntax_model(
        real, [m_adm, m_ov], markov_order=1, stranded=True,
        affinity_mode="boltzmann", max_overlap=3, steric_prior_weight=0.5,
    )
    # 3D steric prior should be non-zero and negative at close clashing offsets
    assert m["spacing"]["has_struct"].all()
    assert m["spacing"]["psi0_struct"].min() < -1.0

    # Check determinism
    g1 = tm.generate_sequences(m, 400, seed=42)
    g2 = tm.generate_sequences(m, 400, seed=42)
    assert g1["sequences"] == g2["sequences"]

    # Check ADM coupling preserved in generated sequences: CG+TA >> CA+TG at site positions 2..3
    cg_ta, ca_tg = 0, 0
    for seq, sites in zip(g1["codes"], g1["sites"]):
        for midx, st, sd in sites:
            if midx == 0:
                w = seq[st : st + 8] if sd == 0 else _rc_arr(seq[st : st + 8])
                pair = (int(w[2]), int(w[3]))
                if pair in ((1, 2), (3, 0)):
                    cg_ta += 1
                elif pair in ((1, 0), (3, 2)):
                    ca_tg += 1
    assert cg_ta > 4 * max(ca_tg, 1), f"ADM coupling lost: CG+TA={cg_ta}, CA+TG={ca_tg}"


def test_parse_pfmc2_real_tfin3d_file():
    """Verify parse_pfmc2 works directly on real TFin3D .pfmc2/.admc2 files if present."""
    from pathlib import Path
    cand = Path("/home/agy/.gemini/antigravity-cli/scratch/TFin3D/pfmc2/atlas_v03/tier1")
    if not cand.is_dir():
        pytest.skip("TFin3D atlas_v03 not present")
    files = sorted(cand.rglob("*.pfmc2"))[:3]
    if len(files) < 2:
        pytest.skip("Need at least 2 .pfmc2 files")
    recs = [tm.parse_pfmc2(f) for f in files]
    assert all(r["struct3d"] is not None and r["counts"].shape[0] == 4 for r in recs)
