"""Quick tests (pytest): synthetic data only, no reference programs, about a minute. Run with
    cd tests && python -m pytest -q test_quick.py      (after pip install .; run from tests/ so that the
                                                        installed package, not the source folder, is imported)
They check that the package builds, loads and gives correct answers on small cases with known results. The
exactness tests against the original programs (localmax-motif, seedextender, autoseed, bestmotif,
motifsimilarity, the CLI) are the other scripts in tests/ (see docs/GUIDE.md, section 14)."""
import random

import numpy as np
import pytest

import tss_motif as tm

ETS = "ACCGGAAGT"


def _write_lines(path, seqs):
    path.write_text("".join(s + "\n" for s in seqs))
    return str(path)


def _write_fasta(path, recs):
    path.write_text("".join(">%s\n%s\n" % (h, s) for h, s in recs))
    return str(path)


@pytest.fixture(scope="module")
def reads(tmp_path_factory):
    """5,000 random 80-bp signal reads, 40 % with an ETS site; 5,000 random background reads"""
    d = tmp_path_factory.mktemp("reads")
    rnd = random.Random(1)
    sig, bg = [], []
    for _ in range(5000):
        s = "".join(rnd.choice("ACGT") for _ in range(80))
        if rnd.random() < 0.4:
            p = rnd.randrange(0, 80 - len(ETS))
            s = s[:p] + ETS + s[p + len(ETS):]
        sig.append(s)
        bg.append("".join(rnd.choice("ACGT") for _ in range(80)))
    return _write_lines(d / "sig.seq", sig), _write_lines(d / "bg.seq", bg), sig


def test_database_loads():
    names, widths = tm.motif_names(), tm.motif_widths()
    assert len(names) == len(widths) == 1987          # 2026 representative set (1.7.0)
    assert "MA0079.5_SP1" in names


def test_consensus_found_at_frac_1(tmp_path):
    """threshold is >= : the consensus of every motif is a hit at frac=1.0"""
    names = tm.motif_names()[:200]
    recs = []
    for i, n in enumerate(names):
        m = np.asarray(tm.motif_db_matrix(n))
        recs.append(("r%d" % i, "T" * 20 + "".join("ACGT"[j] for j in m.argmax(0)) + "T" * 20))
    g = tm.scan_genome(_write_fasta(tmp_path / "c.fa", recs), motifs=names, frac=1.0)
    h, chroms = g["hits"], list(g["chroms"])
    found = {(str(chroms[c]) if isinstance(c, (int, np.integer)) else str(c), names[m] if isinstance(m, (int, np.integer)) else str(m))
             for c, m in zip(h["chrom"], h["motif"])}
    missing = [n for i, n in enumerate(names) if ("r%d" % i, n) not in found]
    assert not missing, missing[:5]


def test_count_kmers_brute_force(tmp_path):
    rnd = random.Random(2)
    recs = [("s%d" % i, "".join(rnd.choice("ACGT") for _ in range(rnd.randint(5, 300)))) for i in range(50)]
    recs.append(("n", "ACGTNNACGTACG"))
    k = 4
    r = tm.count_kmers(_write_fasta(tmp_path / "k.fa", recs), k=k, both_strands=True)
    exp = np.zeros(4 ** k, np.int64)
    comp = str.maketrans("ACGT", "TGCA")
    for _, s in recs:
        for q in (s, s.translate(comp)[::-1]):
            for part in q.split("N"):
                for i in range(len(part) - k + 1):
                    exp[int("".join("0123"["ACGT".index(c)] for c in part[i:i + k]), 4)] += 1
    assert np.array_equal(np.asarray(r["counts"], np.int64), exp)


def test_find_seeds_finds_planted_site(reads):
    sig, bg, _ = reads
    s = tm.find_seeds(sig, bg, min_k=6, max_k=8, count_threshold=100, top=5)["seeds"]
    rc = ETS.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert any(k.replace("n", "") in ETS or k.replace("n", "") in rc for k in s["kmer"][:3])


def test_build_motifs_recovers_consensus(reads):
    sig, bg, _ = reads
    m = tm.build_motifs(sig, bg, ["CCGGAAGT"], mismatches=1)["motifs"][0]
    cons = "".join("ACGT"[j] for j in np.asarray(m["counts"]).argmax(0))
    assert "CCGGAAGT" in cons or "ACTTCCGG" in cons
    assert tm.motif_similarity(m["counts"], m["counts"])["gapped"] == pytest.approx(1.0)


def test_autoseed_and_best_match(reads):
    sig, bg, _ = reads
    a = tm.autoseed(sig, bg, min_k=6, max_k=8, top_n=10, count_threshold=100, threads=2)
    assert a["motifs"], a["rejected"][:3]
    bm = a["motifs"][0]["best_match"]
    assert not bm["no_match"] and bm["score"] > 0.3
    assert "<svg" in a["merged_svg"]


def test_autoseed_dinucleotide_shuffle_background(reads):
    sig, _, _ = reads
    a = tm.autoseed(sig, "dinucleotide_shuffle", min_k=6, max_k=8, top_n=10, count_threshold=100, threads=2)
    assert a["motifs"], a["rejected"][:3]
    bm = a["motifs"][0]["best_match"]
    assert not bm["no_match"] and bm["score"] > 0.3
    with pytest.raises(ValueError):
        tm.autoseed("genome.fa", "dinucleotide_shuffle", signal_regions="peaks.bed")


def test_best_motif_finds_itself():
    m = np.asarray(tm.motif_db_matrix("MA0079.5_SP1"), float)
    r = tm.best_motif(m * 100)
    assert r["score"] > 0.9


def test_gc_matched_background(tmp_path):
    rnd = random.Random(3)
    genome = _write_fasta(tmp_path / "g.fa", [("chr1", "".join(rnd.choice("ACGT") for _ in range(200000)))])
    peaks = tmp_path / "p.bed"
    peaks.write_text("".join("chr1\t%d\t%d\n" % (a, a + 200) for a in range(1000, 190000, 10000)))
    r = tm.gc_matched_background(genome, str(peaks), per_region=2, seed=1)
    n = sum(len(v[0]) for v in r["regions"].values())
    assert n > 0


def test_generative_model(reads):
    sig, bg, _ = reads
    a = tm.autoseed(sig, bg, min_k=6, max_k=8, top_n=5, count_threshold=100, threads=2, best_match=False)
    M = tm.fit_generative_model(sig, a["motifs"], markov_order=2, null_sequences=500)
    G = tm.generate_sequences(M, 500, seed=1)
    assert len(G["sequences"]) == 500 and all(set(s) <= set("ACGT") for s in G["sequences"])


def test_attribution_motifs_synthetic():
    """activator with positive attribution, repressor with negative, decoy without; toy model"""
    rng = np.random.default_rng(3)
    N, L = 2000, 100
    seq = rng.choice(np.frombuffer(b"ACGT", np.uint8), size=(N, L))
    contrib = rng.normal(0, 0.05, size=(N, L))
    for core, frac, value in ((b"ACCGGAAGT", 0.4, 1.0), (b"TTGCGCAA", 0.3, -1.0), (b"TAATTAAT", 0.3, 0.0)):
        for i in np.flatnonzero(rng.random(N) < frac):
            q = rng.integers(10, L - 20)
            seq[i, q:q + len(core)] = np.frombuffer(core, np.uint8)
            contrib[i, q:q + len(core)] += value
    seqs = [r.tobytes().decode() for r in seq]

    def toy(x):
        s = ["".join("ACGT"[j] for j in r.argmax(0)) for r in x]
        return np.array([v.count("ACCGGAAGT") + v.count("ACTTCCGGT") - v.count("TTGCGCAA") for v in s], float)

    r = tm.attribution_motifs(seqs, contrib, sign="both", min_k=6, max_k=8, top_n=20, model=toy, best_match=False)
    pos = [m for m in r["positive"]["motifs"] if not m["sign_conflict"]]
    neg = r["negative"]["motifs"]
    assert any("CCGGAAG" in m["refined_seed"] or "CTTCCGG" in m["refined_seed"] for m in pos)
    assert all(m["model_effect"] > 0 for m in pos)
    assert any("GCGCAA" in m["refined_seed"] or "TTGCGC" in m["refined_seed"] for m in neg)
    assert all("TAATTA" not in m["refined_seed"] for m in pos + neg)
    assert all(m["fold_per_bp"] >= 1.2 for m in r["positive"]["motifs"])


def test_attribution_one_hot_and_projection():
    """one-hot input + hypothetical scores N x 4 x L give the same contributions as strings + N x L"""
    from tss_motif.attribution import _project
    rng = np.random.default_rng(4)
    x = np.eye(4, dtype=np.float32)[rng.integers(0, 4, (5, 30))].transpose(0, 2, 1)
    h = rng.normal(size=(5, 4, 30))
    seqs, c = _project(x, h)
    assert np.allclose(c, (h * x).sum(1))
    seqs2, c2 = _project(seqs, (h * x).sum(1))
    assert seqs2 == seqs and np.allclose(c2, c)


# ---------------------------------------------------------------- keep_features (genint -keepfeatures)
def _mat(s, hi=9.0, lo=0.1):
    m = np.full((4, len(s)), lo)
    for j, c in enumerate(s):
        m["ACGT".index(c), j] = hi
    return m


def _random_reads(n, L, seed, plant=None, frac=0.5):
    rnd = random.Random(seed)
    out = []
    for _ in range(n):
        s = "".join(rnd.choice("ACGT") for _ in range(L))
        if plant and rnd.random() < frac:
            p = rnd.randrange(0, L - len(plant) + 1)
            s = s[:p] + plant + s[p + len(plant):]
        out.append(s)
    return out


def _score(m, s):
    f = m / m.sum(axis=0)
    return float(np.prod([f["ACGT".index(c), j] for j, c in enumerate(s)]))


def test_keep_features_detection_brute_force():
    """fixed threshold: features = every window (both strands) with score > scale/(1+scale), genint's rule"""
    m = _mat("ACCGGAAGT", 5, 1)
    reads = _random_reads(300, 40, 7, "ACCGGAAGT")
    pv = 3.0
    scale = np.exp(np.log(0.25) * m.shape[1] - np.log(10 ** -pv))
    thr = scale / (1 + scale)
    comp = str.maketrans("ACGT", "TGCA")
    exp = []
    for s in reads:
        fs = []
        for st in range(len(s) - 8):
            for sd, w in ((0, s[st:st + 9]), (1, s[st:st + 9].translate(comp)[::-1])):
                if thr < _score(m, w):
                    fs.append((0, st, sd))
        exp.append(fs)
    r = tm.keep_features(reads, [m], pvalue=pv, threshold="fixed", rescan=False)
    assert r["features"] == exp and sum(map(len, exp)) > 50
    for s, o, k in zip(reads, r["sequences"], r["kept"]):
        assert all(o[i] == s[i] for i in range(len(s)) if k[i])


def test_keep_features_random_threshold_rate():
    """random threshold (genint default): a window of score s matches with p = s / (s + (1 - s) * scale)"""
    m = _mat("ACGTAC", 3, 1)
    s = "ACGTAC"
    sc = np.exp(np.log(0.25) * 6 - np.log(10 ** -2.0))
    sx = _score(m, s)
    p_exp = sx / (sx + (1 - sx) * sc)
    rc = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    p_rc = _score(m, rc) / (_score(m, rc) + (1 - _score(m, rc)) * sc)
    r = tm.keep_features([s] * 20000, [m], pvalue=2.0, rescan=False, randomize="shuffle", seed=3)
    fw = np.mean([any(f[2] == 0 for f in x) for x in r["features"]])
    rv = np.mean([any(f[2] == 1 for f in x) for x in r["features"]])
    assert abs(fw - p_exp) < 0.02 and abs(rv - p_rc) < 0.02, (fw, p_exp, rv, p_rc)


def test_keep_features_shuffles_keep_composition():
    m = _mat("ACCGGAAGT")
    reads = _random_reads(500, 60, 8, "ACCGGAAGT")
    r1 = tm.keep_features(reads, [m], threshold="fixed", randomize="shuffle", seed=1)
    r2 = tm.keep_features(reads, [m], threshold="fixed", randomize="dinucleotide_shuffle", seed=1)
    for s, a, b, k1, k2 in zip(reads, r1["sequences"], r2["sequences"], r1["kept"], r2["kept"]):
        assert sorted(c for c, k in zip(s, k1) if not k) == sorted(c for c, k in zip(a, k1) if not k)
        assert all(a[i] == s[i] for i in range(len(s)) if k1[i]) and all(b[i] == s[i] for i in range(len(s)) if k2[i])
        din = lambda x: sorted(x[i:i + 2] for i in range(len(x) - 1))
        assert din(s) == din(b)
    assert sum(a != s for a, s in zip(r2["sequences"], reads)) > 400      # actually shuffled


def test_keep_features_adm_and_pfm_models(tmp_path):
    rng = np.random.default_rng(0)
    k = 6
    tr = rng.dirichlet(np.ones(4), size=(4, k - 1))                         # a, j -> P(b)
    adm = {"mono": rng.dirichlet(np.ones(4), size=k).T, "trans": tr.transpose(0, 2, 1).reshape(16, k - 1)}
    tm.write_adm(str(tmp_path / "m.adm"), adm)
    back = tm.read_adm(str(tmp_path / "m.adm"))
    assert np.allclose(back["trans"], adm["trans"], atol=6e-4) and np.allclose(back["mono"], adm["mono"], atol=6e-4)
    reads = ["A" * k] * 40000
    r = tm.keep_features(reads, [], randomize="model", background=adm, seed=2)
    X = np.array([[("ACGT".index(c)) for c in s] for s in r["sequences"]])
    assert np.allclose(np.bincount(X[:, 0], minlength=4) / len(X), adm["mono"][:, 0], atol=0.01)
    for j in range(k - 1):
        for a in range(4):
            sel = X[:, j] == a
            if sel.sum() > 2000:
                emp = np.bincount(X[sel, j + 1], minlength=4) / sel.sum()
                assert np.allclose(emp, tr[a, j], atol=0.03), (j, a, emp, tr[a, j])
    pfm = rng.dirichlet(np.ones(4), size=8).T * 100
    r = tm.keep_features(["C" * 8] * 20000, [], randomize="model", background=pfm, seed=4)
    X = np.array([[("ACGT".index(c)) for c in s] for s in r["sequences"]])
    for j in range(8):
        assert np.allclose(np.bincount(X[:, j], minlength=4) / len(X), pfm[:, j] / pfm[:, j].sum(), atol=0.012)


def test_keep_features_markov_bridge_is_exact():
    """one free base between kept bases a and c: P(b) proportional to T(a, b) T(b, c) (global 4 x 4 model)"""
    D = np.array([[8, 1, 3, 2], [2, 1, 1, 6], [5, 2, 1, 1], [1, 4, 2, 3]], float)   # dinucleotide counts
    T = D / D.sum(axis=1, keepdims=True)
    m = _mat("GATTACA")
    reads = ["GATTACA" + "A" + "TGTAATC"] * 30000                               # second copy = reverse complement
    r = tm.keep_features(reads, [m], threshold="fixed", background=D, seed=5)
    assert all(k[7] == 0 and k[:7].all() and k[8:].all() for k in r["kept"])
    emp = np.bincount(["ACGT".index(s[7]) for s in r["sequences"]], minlength=4) / len(reads)
    a, c = "ACGT".index("A"), "ACGT".index("T")
    p = T[a] * T[:, c]
    assert np.allclose(emp, p / p.sum(), atol=0.012), (emp, p / p.sum())


def test_keep_features_estimated_model_and_threads():
    m = _mat("ACCGGAAGT")
    reads = _random_reads(400, 50, 9, "ACCGGAAGT")
    a = tm.keep_features(reads, [m], threshold="fixed", background=None, order=1, threads=1, seed=11)
    b = tm.keep_features(reads, [m], threshold="fixed", background=None, order=1, threads=4, seed=11)
    assert a["sequences"] == b["sequences"] and a["features"] == b["features"]
    cnt = np.ones((4, 4))
    for s, k in zip(reads, a["kept"]):
        for i in range(1, len(s)):
            if k[i] == 0 and k[i - 1] == 0:
                cnt["ACGT".index(s[i - 1]), "ACGT".index(s[i])] += 1
    assert np.allclose(a["background"]["trans"].reshape(4, 4), cnt / cnt.sum(axis=1, keepdims=True))


# ---------------------------------------------------------------- ADM track (adjacent dinucleotide models)
def _adm_data(tmp_path, coupled, n=6000):
    rnd = random.Random(1)
    r = lambda: "".join(rnd.choice("ACGT") for _ in range(50))
    sig = []
    for _ in range(n):
        s = r()
        if rnd.random() < 0.5:
            mid = rnd.choice(["AA", "TT"]) if coupled else rnd.choice("AT") + rnd.choice("AT")
            p = rnd.randrange(0, 38)
            s = s[:p] + "GACGT" + mid + "ACGTC" + s[p + 12:]
        sig.append(s)
    return _write_lines(tmp_path / "s.seq", sig), _write_lines(tmp_path / "b.seq", [r() for _ in range(n)])


@pytest.mark.parametrize("coupled", [True, False])
def test_adm_detects_planted_dependency(tmp_path, coupled):
    sig, bg = _adm_data(tmp_path, coupled)
    a = tm.autoseed(sig, bg, min_k=6, max_k=8, top_n=5, threads=2, best_match=False)
    m = [x for x in a["adm_motifs"] if "ACGT" in x["refined_seed"]][0]
    assert m["adm_better"] == coupled, m["adm_note"]
    if coupled:
        assert "AA" in m["adm_note"] or "TT" in m["adm_note"]
    assert a["adm_svg"].startswith("<svg")
    files = tm.write_results(a, str(tmp_path / "out" / "x"))
    assert any(f.endswith(".adm") for f in files) and any(f.endswith("_summary.tsv") for f in files)
    back = tm.read_adm([f for f in files if f.endswith(".adm")][0])
    assert back["trans"].shape[0] == 16


def test_adm_counts_rule(tmp_path):
    """brute force: dinucleotide at seed pair j counted from sites (<= 2 mismatches, both strands) with no mismatch
    outside the pair; a mismatch = base not allowed by the IUPAC letter (N allows any)"""
    IU = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "W": "AT", "N": "ACGT"}
    comp = str.maketrans("ACGT", "TGCA")
    reads = _random_reads(400, 30, 12, "ACGTAACGT", 0.6)
    sig = _write_lines(tmp_path / "s.seq", reads)
    bg = _write_lines(tmp_path / "b.seq", _random_reads(50, 30, 13))
    for seed, out in (("ACGNACGT", 0), ("RCGTW", 0), ("ACGNACGT", 1)):
        W, F = len(seed), 5
        exp = np.zeros((W + 2 * F - 1, 16))                 # pairs over the site and 5 flank bases each side
        for s in reads:
            for o in (s, s.translate(comp)[::-1]):
                for st in range(len(o) - W + 1):
                    w = o[st:st + W]
                    mis = [c not in IU[q] for c, q in zip(w, seed)]
                    if sum(mis) > 2 + out:
                        continue
                    for j in range(-F, W + F - 1):
                        if st + j < 0 or st + j + 1 >= len(o):
                            continue
                        inside = sum(mis[k] for k in (j, j + 1) if 0 <= k < W)
                        if sum(mis) - inside <= out:
                            exp[j + F, "ACGT".index(o[st + j]) * 4 + "ACGT".index(o[st + j + 1])] += 1
        with tm.MotifSource(sig, bg) as src:
            c = src.adm_counts([seed], outside=out)[0]
        assert np.array_equal(c["signal_wide"], exp), seed
        assert np.array_equal(c["signal"], exp[F:F + W - 1]), seed


def test_pwm_counts_diagonal_rule_with_read_edges(tmp_path):
    """build_motifs (mismatches=1) == Jolma 2013 Fig. 1B rule by brute force, sites at read edges included:
    exact sites add every column, one-mismatch sites only the mismatched column; 5 flank bases each side"""
    rnd = random.Random(5)
    comp = str.maketrans("ACGT", "TGCA")
    seed, w, F = "GATAAG", 6, 5
    reads = []
    for _ in range(1500):
        s = "".join(rnd.choice("ACGT") for _ in range(rnd.randint(8, 30)))
        if rnd.random() < 0.7:
            site = list(seed)
            if rnd.random() < 0.5:
                site[rnd.randrange(w)] = rnd.choice("ACGT")
            site = "".join(site)
            if rnd.random() < 0.5:
                site = site.translate(comp)[::-1]
            p = rnd.choice([0, len(s) - w, rnd.randrange(0, len(s) - w + 1)])
            s = s[:p] + site + s[p + w:]
        reads.append(s)
    exp = np.zeros((4, w + 2 * F))
    for s in reads:
        for o in (s, s.translate(comp)[::-1]):
            for st in range(len(o) - w + 1):
                mm = [o[st + j] != seed[j] for j in range(w)]
                if sum(mm) > 1:
                    continue
                for k in range(-F, w + F):
                    if 0 <= st + k < len(o) and not (0 <= k < w and sum(mm) == 1 and not mm[k]):
                        exp["ACGT".index(o[st + k]), k + F] += 1
    got = tm.build_motifs(_write_lines(tmp_path / "s.seq", reads), _write_lines(tmp_path / "b.seq", ["ACGTACGTACGT"]),
                          [seed], mismatches=1, background_correction=False)["motifs"][0]["counts"]
    assert np.array_equal(np.asarray(got), exp)


def test_random_sequences_give_no_motifs(tmp_path):
    """random signal vs random background: no PWM, no ADM; random pair tables do not test as dependent"""
    from tss_motif.autoseed import MotifSource, _adm_test
    rr = lambda n, sd: _random_reads(n, 60, sd)
    sig, bg = _write_lines(tmp_path / "s.seq", rr(6000, 21)), _write_lines(tmp_path / "b.seq", rr(6000, 22))
    a = tm.autoseed(sig, bg, min_k=6, max_k=8, top_n=20, threads=2, best_match=False)
    assert not a["motifs"] and not a["adm_motifs"]
    with MotifSource(sig, bg) as src:
        for s in ("GATAAG", "CACGTG", "ACGTNNCG"):
            t, better, _ = _adm_test(src.adm_counts([s])[0], 200, 0.01, np.random.default_rng(1))
            assert not better


def test_random_sequences_give_no_motifs_all_refinements(tmp_path):
    """random data: no PWM with any extension rule x refine_loop combination"""
    rr = lambda n, sd: _random_reads(n, 60, sd)
    sig, bg = _write_lines(tmp_path / "s.seq", rr(6000, 23)), _write_lines(tmp_path / "b.seq", rr(6000, 24))
    for cond in ("shard", True):
        for rl in ("single", "full"):
            a = tm.autoseed(sig, bg, min_k=6, max_k=8, top_n=20, threads=2, best_match=False, adm=False,
                            conditional=cond, refine_loop=rl)
            assert not a["motifs"], (cond, rl, [m["refined_seed"] for m in a["motifs"]])


def test_shard_extension_rule_brute_force(tmp_path):
    """shard extension: High flags of all 1-base flank extensions == the rule recomputed from the records
    (smoothing as seedextender: (count + top-10 Hamming-1 neighbour mean at added positions) / 2, integer
    arithmetic), score = smoothed signal - lambda x smoothed background - seed excess / 4 > z x Poisson sd;
    the planted site is recovered; random seeds are not extended"""
    rnd = random.Random(5)
    site = "CATTGCGATA"
    sig = ["".join(rnd.choice("ACGT") for _ in range(60)) for _ in range(6000)]
    sig = [s[:p] + site + s[p + 10:] if rnd.random() < 0.3 else s for s, p in ((s, rnd.randrange(50)) for s in sig)]
    bg = ["".join(rnd.choice("ACGT") for _ in range(60)) for _ in range(6000)]
    fs, fb = _write_lines(tmp_path / "s.seq", sig), _write_lines(tmp_path / "b.seq", bg)
    lam, z, seed = 1.1, 4.0, "TTGCGA"
    r = tm.extend_seeds(fs, fb, [seed, "GTACCA"], 2, 0, 0.35, conditional="shard", shard_lambda=lam, z=z, threads=2)
    E, best = r["extensions"], dict(zip(r["best"]["seed"], r["best"]["kmer"]))
    S0, B0 = r["summary"]["seed_occurrences_signal"][0], r["summary"]["seed_occurrences_background"][0]
    assert site[1:-1] in best[seed].upper() or best[seed].upper() in site, best[seed]
    assert best["GTACCA"].upper() == "GTACCA"                 # random seed: no extension beyond noise
    rec = {(E["pattern"][i].strip("ACGT"), E["kmer"][i]): i for i in range(len(E["kmer"]))   # pattern: dots only
           if E["seed"][i] == seed and E["added_length"][i] == 1}
    n = 0
    for (pat, k), i in rec.items():
        j = 0 if k[1:] == seed else len(k) - 1                # added position
        nb = [rec.get((pat, k[:j] + b + k[j + 1:])) for b in "ACGT" if b != k[j]]
        if any(x is None for x in nb):
            continue                                          # a neighbour with 0 signal: not in the records
        sm = lambda f: (int(E[f][i]) + sum(int(E[f][x]) for x in nb) // 3) // 2
        score = sm("signal") - lam * sm("background") - (S0 - lam * B0) / 4
        hi = score > z * np.sqrt(E["signal"][i] + lam * lam * E["background"][i] + 1.0)
        assert bool(E["high"][i]) == bool(hi), (k, score)
        n += 1
    assert n >= 6


def test_keep_features_genome_windows(tmp_path):
    """randomize="genome": kept bases unchanged; every redrawn stretch = one window of the read's chromosome (either
    strand) outside the read's own region and `exclude`; GC matched; independent of threads"""
    rnd = random.Random(9)
    chroms = {c: "".join(rnd.choice("ACGT") for _ in range(L)) for c, L in (("chrA", 6000), ("chrB", 4000))}
    g = _write_fasta(tmp_path / "g.fa", list(chroms.items()))
    ets = _mat(ETS)
    reads, regs = [], []
    for i in range(60):
        c = "chrA" if i % 2 else "chrB"
        s0 = rnd.randrange(0, len(chroms[c]) - 60)
        w = chroms[c][s0:s0 + 60]
        if i % 3 == 0:
            p = rnd.randrange(0, 50); w = w[:p] + ETS + w[p + 9:]
        reads.append(w); regs.append((c, s0, s0 + 60))
    exclude = {"chrA": ([0], [3000])}
    k = tm.keep_features(reads, [ets], randomize="genome", genome=g, regions=regs, exclude=exclude, seed=3, threads=2)
    rc = lambda x: x[::-1].translate(str.maketrans("ACGT", "TGCA"))
    for w, o, m, (c, s0, e0) in zip(reads, k["sequences"], k["kept"], regs):
        assert all(a == b for a, b, f in zip(w, o, m) if f)
        free = [i for i in range(60) if m[i] == 0]
        hits = [(st, sd) for sd, gs in ((0, chroms[c]), (1, rc(chroms[c]))) for st in range(len(gs) - 59)
                if all(gs[st + i] == o[i] for i in free)]
        assert hits, "redrawn bases are not one window of the read's chromosome"
        st, sd = hits[0]
        pos = st if sd == 0 else len(chroms[c]) - 60 - st
        assert not (pos < e0 and pos + 60 > s0)                     # not the read's own region
        if c == "chrA" and len(hits) == 1:
            assert pos >= 3000                                       # not in the excluded part
    assert k["sequences"] == tm.keep_features(reads, [ets], randomize="genome", genome=g, regions=regs,
                                              exclude=exclude, seed=3, threads=1)["sequences"]
    with pytest.raises(ValueError):
        tm.keep_features(reads, [ets], randomize="genome", genome=g)   # same_chromosome needs regions


def test_keep_features_genome_sample_from(tmp_path):
    """sample_from: every genome window lies entirely inside the given regions (e.g. the training split)"""
    rnd = random.Random(11)
    chroms = {c: "".join(rnd.choice("ACGT") for _ in range(L)) for c, L in (("chrA", 6000), ("chrB", 4000))}
    g = _write_fasta(tmp_path / "g.fa", list(chroms.items()))
    reads, regs = [], []
    for i in range(40):
        c = "chrA" if i % 2 else "chrB"
        s0 = rnd.randrange(0, len(chroms[c]) - 50)
        reads.append(chroms[c][s0:s0 + 50]); regs.append((c, s0, s0 + 50))
    allow = {"chrA": ([3500], [5000]), "chrB": ([200], [400])}
    rc = lambda x: x[::-1].translate(str.maketrans("ACGT", "TGCA"))
    for same in (True, False):
        k = tm.keep_features(reads, [_mat(ETS)], randomize="genome", genome=g, regions=regs, same_chromosome=same,
                             sample_from=allow, match_gc=False, seed=2)
        for o, m, (c, _, _) in zip(k["sequences"], k["kept"], regs):
            free = [i for i in range(50) if m[i] == 0]
            ok = False
            for cc, (ss, ee) in allow.items():
                for sd, gs in ((0, chroms[cc]), (1, rc(chroms[cc]))):
                    for st in range(len(gs) - 49):
                        pos = st if sd == 0 else len(chroms[cc]) - 50 - st
                        if ss[0] <= pos and pos + 50 <= ee[0] and (cc == c or not same) and \
                                all(gs[st + i] == o[i] for i in free):
                            ok = True; break
                    if ok: break
                if ok: break
            assert ok, "window outside sample_from"


def test_pwm_filters_and_log_odds():
    """pwm_filters: centred, zero-padded (neutral in log-odds space), reverse complement appended"""
    lo = tm.log_odds(_mat(ETS))
    assert lo.shape == (4, len(ETS))
    assert lo[2, 3] > 1 and lo[0, 3] < -1
    f = tm.pwm_filters([_mat(ETS)], width=15, strands=2, scale=1.)
    assert f.shape == (2, 4, 15)
    assert np.allclose(f[0, :, :3], 0) and np.allclose(f[0, :, -3:], 0)
    assert np.allclose(f[1], f[0, ::-1, ::-1])
    assert np.isclose(tm.max_scores(f)[0], lo.max(0).sum())          # padding adds nothing
    assert np.isclose(tm.pwm_filters([_mat(ETS)], scale=.1)[0].max(), .1 * lo.max())
    with pytest.raises(ValueError):
        tm.pwm_filters([])


def test_known_motifs_finds_the_planted_motif(tmp_path):
    """known_motifs: the planted motif is enriched, a decoy is not; database and own-matrix paths agree"""
    rnd = random.Random(21)
    sig = []
    for i in range(3000):
        s = "".join(rnd.choice("ACGT") for _ in range(60))
        if i % 2 == 0:
            p = rnd.randrange(0, 50); s = s[:p] + ETS + s[p + len(ETS):]
        sig.append(s)
    bg = ["".join(rnd.choice("ACGT") for _ in range(60)) for _ in range(3000)]
    fs, fb = _write_lines(tmp_path / "s.seq", sig), _write_lines(tmp_path / "b.seq", bg)
    own = tm.known_motifs(fs, fb, motifs=[("planted", _mat(ETS)), ("decoy", _mat("CACACA"))], threads=2)
    t = {r["name"]: r for r in own["table"]}
    assert t["planted"]["fold"] > 5 and t["planted"]["z"] > 10
    assert t["decoy"]["fold"] < 2
    assert own["table"]["z"][0] >= own["table"]["z"][-1]             # sorted by z
    db = tm.known_motifs(fs, fb, top=20, threads=2)
    assert db["summary"]["motifs"] > 100                             # whole database scanned
    assert any("EHF" in n or "ELK" in n or "ELF" in n or "ETV" in n or "FLI" in n or "ERG" in n
               for n in db["table"]["name"][:10])                    # an ETS factor among the top hits
    assert all(np.isfinite(db["table"]["z"]))


def test_register_motifs_uses_the_c_scanner(tmp_path):
    """own matrices registered with register_motifs are scanned exactly as database motifs are: known_motifs'
    counts equal scan_genome's on the same sequences, names and widths come back, and the table is cleared"""
    rnd = random.Random(31)
    seqs = ["".join(rnd.choice("ACGT") for _ in range(60)) for _ in range(200)]
    seqs[0] = seqs[0][:10] + ETS + seqs[0][10 + len(ETS):]
    fa = tmp_path / "s.fa"
    fa.write_text("".join(">r%d\n%s\n" % (i, s) for i, s in enumerate(seqs)))
    M = _mat(ETS)
    before = len(tm.motif_names())
    idx = tm.register_motifs([("mine", M)])
    assert idx == [before]
    g = tm.scan_genome(str(fa), motifs=idx, frac=0.8, threads=1)
    assert g["motifs"]["name"] == ["mine"] and int(g["motifs"]["width"][0]) == M.shape[1]
    tm.clear_motifs()
    k = tm.known_motifs(str(fa), str(fa), motifs=[("mine", M)], frac=0.8, threads=1)
    assert int(k["table"]["signal"][0]) == len(g["hits"]) > 0        # same scanner, same counts
    assert k["table"]["fold"][0] == pytest.approx(1.0)               # same file as signal and background
    assert len(tm.motif_names()) == before                           # registration removed again
    with pytest.raises(ValueError):
        tm.register_motifs([np.ones((3, 5))])                        # not 4 rows
    with pytest.raises(ValueError):
        tm.scan_genome(str(fa), motifs=[10 ** 6])                    # index out of range


def test_autoseed_mode_known_and_both(tmp_path):
    """mode="known" skips discovery; mode="both" reports the known table beside the de novo motifs"""
    rnd = random.Random(22)
    sig = []
    for i in range(3000):
        s = "".join(rnd.choice("ACGT") for _ in range(60))
        if i % 2 == 0:
            p = rnd.randrange(0, 50); s = s[:p] + ETS + s[p + len(ETS):]
        sig.append(s)
    bg = ["".join(rnd.choice("ACGT") for _ in range(60)) for _ in range(3000)]
    fs, fb = _write_lines(tmp_path / "s.seq", sig), _write_lines(tmp_path / "b.seq", bg)
    kw = dict(min_k=6, max_k=8, top_n=20, threads=2, adm=False, svg=False)
    k = tm.autoseed(fs, fb, mode="known", known_top=10, **kw)
    assert k["motifs"] == [] and k["known"]["summary"]["reported"] <= 10
    b = tm.autoseed(fs, fb, mode="both", known=[("planted", _mat(ETS))], **kw)
    assert b["motifs"] and "known" in b and b["summary"]["known_motifs"] == 1
    assert b["known"]["table"]["fold"][0] > 5
    assert len(b["known"]["denovo_match"]) == 1                      # which de novo motif matched it
    d = tm.autoseed(fs, fb, **kw)
    assert "known" not in d                                         # default stays discovery only
    with pytest.raises(ValueError):
        tm.autoseed(fs, fb, mode="nonsense", **kw)


def test_column_difference_noise_and_real_change():
    """the column statistic: identical and resampled replicates are the same motif at any depth, a single
    changed base makes them different, and it reports where"""
    M = _mat(ETS)
    same = tm.column_difference(M, M)
    assert not same["differs"] and same["columns"] == 0 and same["offset"] == 0 and same["strand"] == 1
    rng = np.random.default_rng(7)
    f = M / M.sum(0, keepdims=True)
    for n in (200, 5000):
        r1 = np.array([rng.multinomial(n, f[:, j]) for j in range(f.shape[1])]).T.astype(float)
        r2 = np.array([rng.multinomial(n, f[:, j]) for j in range(f.shape[1])]).T.astype(float)
        d = tm.column_difference(r1, r2)
        assert not d["differs"], (n, d["columns"], max(d["shift"]))
    alt = M.copy(); alt[:, 0] = [1, 90, 1, 5]                   # one base swapped at the first position
    d = tm.column_difference(alt, M)
    assert d["differs"] and d["columns"] == 1 and max(d["z"]) > 4 and max(d["shift"]) > 0.5
    assert not tm.column_difference(alt, M, shift=0.99)["differs"]      # effect size gate works
    assert tm.column_difference(alt, M, z=1e9) is not None and not tm.column_difference(alt, M, z=1e9)["differs"]
    rc = M[::-1, ::-1]
    assert tm.column_difference(rc, M)["strand"] == -1 and not tm.column_difference(rc, M)["differs"]


def test_compare_program(tmp_path, capsys):
    """python -m tss_motif.compare: table and tsv output for a pair that the gapped cosine calls identical"""
    from tss_motif import compare as cmp_mod
    M = _mat(ETS); alt = M.copy(); alt[:, 0] = [2, 180, 2, 10]
    for p, m, n in ((tmp_path / "a.pfm", M, "ETS_I"), (tmp_path / "b.pfm", alt, "ETS_II")):
        p.write_text(">%s\n" % n + "".join("\t".join("%g" % v for v in row) + "\n" for row in m))
    assert cmp_mod.main([str(tmp_path / "a.pfm"), str(tmp_path / "b.pfm"), "--gapped", "6"]) == 0
    out = capsys.readouterr().out
    assert "DIFFERENT motifs" in out and "ETS_I" in out and "gapped 6 cosine" in out
    assert cmp_mod.main([str(tmp_path / "a.pfm"), str(tmp_path / "b.pfm"), "--tsv"]) == 0
    tsv = capsys.readouterr().out.strip().split("\n")
    assert tsv[0].startswith("query\ttarget\tdiffers") and tsv[1].split("\t")[2] == "yes"


def test_match_factors_and_report(tmp_path):
    """database names resolve to their factors (both, for a dimer experiment) and the report is one html file
    with a card per family"""
    from tss_motif.report import match_factors
    assert match_factors("POU1F1_FLI1_TCGAGC40NAAT_YYIII_NMGGAARTGCATTAN_1_3") == ["POU1F1", "FLI1"]
    assert match_factors("EHF_HT-SELEX_TGAGCA20NGA_AC_x") == ["EHF"]
    assert match_factors("MA0060.4_NFYA") == ["NFYA"]
    rnd = random.Random(12)
    sig = []
    for i in range(2500):
        s = "".join(rnd.choice("ACGT") for _ in range(60))
        if i % 2 == 0:
            p = rnd.randrange(0, 50); s = s[:p] + ETS + s[p + len(ETS):]
        sig.append(s)
    bg = ["".join(rnd.choice("ACGT") for _ in range(60)) for _ in range(2500)]
    fs, fb = _write_lines(tmp_path / "s.seq", sig), _write_lines(tmp_path / "b.seq", bg)
    a = tm.autoseed(fs, fb, min_k=6, max_k=8, top_n=15, threads=2, adm=False)
    assert a["motifs"] and all("label" in m and "family" in m and "variant" in m for m in a["motifs"])
    assert a["summary"]["families"] >= 1
    labels = [m["label"] for m in a["motifs"]]            # acceptance order, not label order
    assert all("%s%s" % (f, "a") in labels for f in sorted({m["family"] for m in a["motifs"]}))
    h = tm.html_report(a, title="t")
    assert h.startswith("<!DOCTYPE html>") and "</html>" in h
    assert h.count("class='card'") == a["summary"]["families"]
    assert "viewBox" in h                                        # logos scale instead of being clipped
    files = tm.write_results(a, str(tmp_path / "out" / "run"))
    assert any(f.endswith("_report.html") for f in files)


def test_report_width_ic():
    """report_width="ic" adds flanking columns only while they carry information against the background"""
    from tss_motif.autoseed import _extend_by_ic
    w = np.full((4, 21), 250.0)
    w[:, 5:13] = np.array([[900, 10, 10, 10, 10, 900, 900, 10], [10, 900, 900, 10, 10, 10, 10, 10],
                           [10, 10, 10, 950, 950, 10, 10, 950], [80, 80, 80, 30, 30, 80, 80, 30]], float)
    w[:, 4] = [700, 100, 100, 100]                               # one informative base on the left
    q = np.full(4, 0.25)
    m, la, ra = _extend_by_ic(w, 8, q, 16.27, 0.40)
    assert m.shape[1] == 9 and la == -1 and ra == 0
    m2, la2, ra2 = _extend_by_ic(w, 8, q, 16.27, 1.9)            # a stricter bits cutoff adds nothing
    assert m2.shape[1] == 8 and la2 == 0 and ra2 == 0
    big = w * 1000                                               # counts grow: the bits do not, so the width holds
    m3, _, _ = _extend_by_ic(big, 8, q, 16.27, 0.40)
    assert m3.shape[1] == 9


def test_auto_count_threshold_scales_with_the_signal_set(tmp_path):
    """count_threshold="auto" scales with signal size, and finds a motif too rare for the fixed default"""
    from tss_motif.autoseed import _auto_count_threshold
    rnd = random.Random(31)
    base = lambda n: "".join(rnd.choice("ACGT") for _ in range(n))
    sig, bg = [], []
    for i in range(800):                                  # 800 x 200 bp = 160 kb -> auto threshold 5, not 100
        s = base(200)
        if i % 3 == 0:                                    # motif in a third of the sequences: ~266 copies
            p = rnd.randrange(20, 160)
            s = s[:p] + "AGATAAGG" + s[p + 8:]
        sig.append(s)
        bg.append(base(200))
    sp = tmp_path / "s.seq"; bp = tmp_path / "b.seq"
    sp.write_text("\n".join(sig) + "\n"); bp.write_text("\n".join(bg) + "\n")
    assert _auto_count_threshold(str(sp), None, None, 0, None) == 5
    assert _auto_count_threshold(str(sp), None, None, 0, None, per_bp=1e3) == 100      # clamped to the ceiling
    r = tm.autoseed(str(sp), str(bp), min_k=6, max_k=8, top_n=20, threads=2, adm=False, svg=False)
    found = [m["refined_seed"].upper() for m in r["motifs"]]
    assert any("GATAAG" in s or "CTTATC" in s for s in found), found


def test_width_consistent_match_prefers_the_monomer():
    """a one-block query takes the best single-block entry when a dimer entry scores only a fraction higher"""
    import numpy as np
    from tss_motif.autoseed import _ic_blocks, _width_consistent_match
    from tss_motif.bestmatch import motif_db_matrix
    spi1 = [n for n in tm.motif_names() if n.startswith("SPI1_monomeric")][0]
    q = np.ascontiguousarray(np.asarray(motif_db_matrix(spi1), float))
    assert _ic_blocks(q)[0] == 1                               # the monomer entry has one informative block
    bm = tm.best_motif(q, gapped=8, top=8)
    pick = _width_consistent_match(q, bm["top"])
    assert pick is not None
    assert _ic_blocks(motif_db_matrix(pick[0]))[0] == 1        # picked entry is single-block
    assert pick[1] >= 0.9 * bm["score"]                        # and not materially worse
    two = np.ascontiguousarray(np.concatenate([q, np.full((4, 6), 0.25), q], axis=1))
    assert _ic_blocks(two)[0] == 2                             # two blocks separated by background


def test_written_svg_carries_version_and_similarity_stats(tmp_path):
    """written .svg files start with a provenance comment: version, UTC date, settings, per-motif stats"""
    import xml.etree.ElementTree as ET
    rnd = random.Random(5)
    sig, bg = [], []
    for i in range(2000):
        s = "".join(rnd.choice("ACGT") for _ in range(60))
        sig.append(s[:20] + ETS + s[20 + len(ETS):] if i % 2 == 0 else s)
        bg.append("".join(rnd.choice("ACGT") for _ in range(60)))
    fs, fb = _write_lines(tmp_path / "s.seq", sig), _write_lines(tmp_path / "b.seq", bg)
    r = tm.autoseed(fs, fb, min_k=6, max_k=8, top_n=10, threads=2, adm=False)
    files = tm.write_results(r, str(tmp_path / "run"))
    svg = [f for f in files if f.endswith("_pwm.svg")]
    assert svg, files
    txt = open(svg[0]).read()
    ET.fromstring(txt)                                       # the comment must not break the XML
    head = txt[:txt.index("-->")]
    assert tm.__version__ in head and "written " in head
    assert "similarity: rule=" in head and "column_z=" in head
    assert "database=" in head
    assert any(m["refined_seed"] in head for m in r["motifs"])    # per-motif similarity stats


def test_motif_classes_group_paralogs_and_keep_distinct_motifs_apart():
    """every entry has a class; ETS paralogs share one, SPI1 and GATA keep their own"""
    from tss_motif.bestmatch import motif_class, motif_classes
    tab = motif_classes()
    names = tm.motif_names()
    assert len(tab) == len(names)
    assert all(motif_class(n) in tab for n in names)
    elk = [n for n in names if n.startswith(("ELK1_monomeric", "ELK3_monomeric"))]
    assert len(elk) >= 2 and len({motif_class(n) for n in elk}) == 1, [(n, motif_class(n)) for n in elk]
    spi1 = [n for n in names if n.startswith("SPI1_monomeric")][0]
    assert motif_class(spi1) == spi1                       # a distinct motif stays its own class
    assert motif_class(spi1) not in {motif_class(n) for n in elk}


def test_prominence_is_height_above_the_col_to_a_higher_peak():
    """Two peaks joined over a col: the lower one's prominence is its drop to that col, not its height."""
    import numpy as np
    from tss_motif.prominence import prominence, encode, climb, _layers

    k = 3
    layers, index, adj = _layers(["ACG"], k, 4)          # one ungapped layer
    H = np.zeros((len(layers), 1 << (2 * k)))
    H[0, encode("AAA")] = 10.0                            # the higher summit
    H[0, encode("TTT")] = 5.0                             # a lower summit
    H[0, encode("TTA")] = 2.0                             # the col on the path between them
    H[0, encode("TAA")] = 2.0
    prom, boss, h, summit = prominence(H, k, adj)
    assert prom[encode("TTT")] == 3.0                     # 5 above a col at 2
    assert encode("AAA") not in prom                      # the global maximum is never closed
    assert summit == encode("AAA")
    assert boss[encode("TTT")] == encode("AAA")
    nk = 1 << (2 * k)
    assert climb(encode("TTA"), h, k, nk, adj) != encode("TTA")   # a col is not a maximum


def test_shoulders_find_a_planted_excess_on_a_multiplicative_slope():
    """A slope that is exactly multiplicative yields no shoulders; one k-mer given extra counts does."""
    import numpy as np
    from tss_motif.shoulder import shoulders, encode, neighbours

    k, dom = 4, "ACGT"
    n = 4 ** k
    bkg = np.full(n, 100.0)
    sig = np.full(n, 100.0)                                  # excess zero everywhere
    d0 = encode(dom)
    sig[d0] = 1100.0                                         # excess 1000 at the dominant k-mer
    for i, _ in neighbours(d0, k, 1):
        sig[i] = 200.0                                       # single substitutions keep a tenth of it
    for i, _ in neighbours(d0, k, 2):
        sig[i] = 110.0                                       # a hundredth, as the product predicts
    hits, allrec = shoulders(sig, bkg, k, dom, lam=1.0, z_cut=4.0)
    assert hits == []                                        # a pure multiplicative slope is not a shoulder
    assert len(allrec) == 4 ** 2 * (k * (k - 1) // 2 * 1) or len(allrec) > 0

    planted = neighbours(d0, k, 2)[0][0]
    sig[planted] += 200.0
    hits, _ = shoulders(sig, bkg, k, dom, lam=1.0, z_cut=4.0)
    assert [h["kmer"] for h in hits] == [__import__("tss_motif.shoulder", fromlist=["decode"]).decode(planted, k)]
    assert hits[0]["z"] > 8.0


def test_prominence_breaks_ties_consistently():
    """Two maxima of equal height: the later index is closed by the earlier, never left undefined."""
    import numpy as np
    from tss_motif.prominence import prominence, encode, _layers

    k = 3
    layers, index, adj = _layers(["ACG"], k, 4)
    H = np.zeros((len(layers), 1 << (2 * k)))
    H[0, encode("AAA")] = 7.0
    H[0, encode("TTT")] = 7.0                             # exactly as high
    H[0, encode("TTA")] = 2.0
    H[0, encode("TAA")] = 2.0
    prom, boss, h, summit = prominence(H, k, adj)
    assert summit == min(encode("AAA"), encode("TTT"))    # ties resolve by index
    assert prom[max(encode("AAA"), encode("TTT"))] == 5.0


def _lm_harness():
    """drive the real local-maximum routine on a counts table we write, rather than on sequences"""
    import ctypes
    import numpy as np
    import tss_motif as tm

    L = tm._lib
    K = 3
    N = 1 << (2 * K)

    def rc(i, k=K):
        out = 0
        for _ in range(k):
            out = (out << 2) | (3 - (i & 3)); i >>= 2
        return out

    def subs(i, k=K):
        out = []
        for p in range(k):
            sh = 2 * (k - 1 - p); cur = (i >> sh) & 3
            out += [(i & ~(3 << sh)) | (b << sh) for b in range(4) if b != cur]
        return out

    def verdicts(sig, threshold=3.0):
        h = L.tss_seeds_new(K, K)
        assert h, "could not allocate the count tables"
        try:
            conf = np.zeros(3, np.int32)
            for f in (0, 1):
                for i in range(L.tss_seeds_nconfigs(h)):
                    L.tss_seeds_config(h, i, conf)
                    k, gp, gl = (int(x) for x in conf)
                    a = np.ctypeslib.as_array(L.tss_seeds_array(h, f, k, gp, gl),
                                              shape=((1 << (2 * k)) + 1,))
                    a[:] = 0
            a = np.ctypeslib.as_array(L.tss_seeds_array(h, 1, K, 0, 0), shape=(N + 1,))
            a[:N] = sig
            a[N] = int(sig.sum())
            op, on = ctypes.c_void_p(), ctypes.c_size_t()
            assert L.tss_seeds_collect(h, threshold, 0.35, 0, 1, ctypes.byref(op), ctypes.byref(on)) == 0
            rec = tm._take_array(op, on.value * tm._SEED_REC.itemsize, tm._SEED_REC)
            return {int(r["kmer"]) for r in rec
                    if int(r["k"]) == K and int(r["gap_length"]) == 0 and int(r["localmax"]) == 1}
        finally:
            L.tss_seeds_free(h)

    return K, N, rc, subs, verdicts


def test_local_maximum_routine_satisfies_its_properties():
    """Properties any neighbourhood maximum must satisfy, whatever its tie and boundary conventions.

    The exact rule is not stated independently anywhere - recovering it by probing gives "at least as high as
    every substitution neighbour" on only a third of tables and "strictly higher" on a sixteenth, because ties
    and the length rule decide the rest. These properties need no such statement. Locality is deliberately not
    among them: the length and shard rules compare fractions of totals, so a distant cell can change a verdict.
    """
    import numpy as np

    K, N, rc, subs, verdicts = _lm_harness()
    RC = [rc(i) for i in range(N)]
    NB = [subs(i) for i in range(N)]
    rng = np.random.default_rng(3)

    for _ in range(6):
        sig = rng.integers(0, 12, size=N).astype(np.uint64)
        for i in range(N):                                   # real counting is strand-symmetric
            sig[i] = sig[min(i, RC[i])]
        v = verdicts(sig)

        assert {RC[i] for i in v} == v, "verdicts are not closed under reverse complement"
        assert verdicts(sig) == v, "a repeated call disagrees: state is left between calls"

        i = int(rng.integers(0, N))
        if i not in v:                                       # raised far above its neighbours
            s2 = sig.copy(); s2[i] = 60; s2[RC[i]] = 60
            assert i in verdicts(s2), "raising a cell far above its neighbours did not make it a maximum"
        if v:                                                # a neighbour raised above a maximum
            m = sorted(v)[0]; j = NB[m][0]
            s2 = sig.copy(); s2[j] = 60; s2[RC[j]] = 60
            assert m not in verdicts(s2), "a maximum survived a neighbour being raised above it"


def test_prominence_rejects_patterns_with_two_gap_blocks():
    """A two-block pattern has no node in the landscape, so it must not be keyed to a one-block layer."""
    from tss_motif.prominence import gap_block

    assert gap_block("CCGGnnnnnnCCGG") == ("CCGGCCGG", 4, 6)
    assert gap_block("ACGTACGT") == ("ACGTACGT", 0, 0)
    assert gap_block("ACnnGTnnACGT") is None


def test_c_prominence_matches_the_python_reference():
    """The C flood carries the work; the Python one stays as the reference and the two must agree exactly."""
    import numpy as np
    from tss_motif.prominence import prominence, prominence_c, _layers

    k = 4
    layers, index, adj = _layers(["A" * k] + ["AA" + "n" * g + "AA" for g in (1, 2, 3)], k, 6)
    rng = np.random.default_rng(17)
    for _ in range(3):
        H = rng.integers(0, 15, size=(len(layers), 1 << (2 * k))).astype(float)
        prom, boss, h, summit = prominence(H, k, adj)
        pv, c_summit = prominence_c(H, k, adj)
        assert c_summit == summit
        ref = np.full(H.size, np.nan)
        for i, v in prom.items():
            ref[i] = v
        assert np.array_equal(np.isnan(ref), np.isnan(pv)), "the two disagree on which nodes are peaks"
        assert np.allclose(ref[~np.isnan(ref)], pv[~np.isnan(ref)]), "the two disagree on prominence"


def test_c_shoulders_match_the_python_reference():
    """The C statistic carries the work; the Python one stays as the reference and must agree exactly."""
    import numpy as np
    from tss_motif.shoulder import shoulders, shoulders_py, encode, neighbours

    k, dom = 4, "ACGT"
    n = 4 ** k
    rng = np.random.default_rng(23)
    for _ in range(3):
        bkg = rng.integers(5, 40, size=n).astype(float)
        sig = bkg + rng.integers(0, 15, size=n)
        sig[encode(dom)] += 500                              # a dominant k-mer with a slope around it
        for i, _ in neighbours(encode(dom), k, 1):
            sig[i] += 40
        a = shoulders_py(sig, bkg, k, dom, lam=1.0, z_cut=4.0)[1]
        b = shoulders(sig, bkg, k, dom, lam=1.0, z_cut=4.0)[1]
        assert len(a) == len(b) == (k * (k - 1) // 2) * 9
        for x, y in zip(a, b):
            assert x["kmer"] == y["kmer"]
            assert abs(x["z"] - y["z"]) < 1e-9
            assert x["local_max"] == y["local_max"]
            assert abs(x["expected"] - y["expected"]) < 1e-9


def test_replication_seed_matching_allows_strand_shift_and_one_mismatch():
    """Matching between runs is on the seed: the column statistic calls too many real pairs different."""
    from tss_motif.replicate import same_motif

    assert same_motif("TCTCGCGA", "TCTCGCGA")
    assert same_motif("GAGATAAG", "TCTTATCT")           # the same GATA motif on the other strand
    assert same_motif("TTCTnGGAA", "TTCCnGGAA")         # one mismatch, same spacing
    assert not same_motif("TTCCGGAA", "TTCCnGGAA")      # ETS monomer against a spaced ETS dimer
    assert not same_motif("GTCAnnTGAC", "GTCAnnnTGAC")  # two spacings of a dimer are two motifs
    assert not same_motif("TGAGTCAT", "CCGGAAGT")       # AP-1 is not ETS
    assert not same_motif("GGGGCGGGGC", "TTTTATTTTA")


def test_pfme_block_carries_its_uncertainty_and_recovers_the_raw_counts():
    """.pfme: eight rows plus a stats row, and the raw counts come back from the corrected counts and errors."""
    import numpy as np
    from tss_motif.pfme import block, corrected, errors, raw_from

    rng = np.random.default_rng(31)
    sig = rng.integers(0, 400, size=(4, 6)).astype(float)
    bkg = rng.integers(0, 900, size=(4, 6)).astype(float)
    f, lam = 4.0, 0.9894
    stats = [("format", "pfme1"), ("lambda", lam), ("sizefactor", f), ("tier", None),
             ("seed", "GTCA nnn TGAC")]
    text = block("my motif", sig, bkg, f, lam, stats)
    lines = text.rstrip("\n").split("\n")

    assert len(lines) == 10 and lines[0] == ">my_motif"          # spaces become underscores
    assert all(" " not in L for L in lines), "a .pfme line must not contain a space"
    fields = lines[9].split("\t")
    assert all(L.count("=") == 1 for L in fields), "each stats field carries exactly one ="
    d = dict(f.split("=") for f in fields)
    assert d["tier"] == "ND"                                     # not determined, written as ND
    assert d["seed"] == "GTCA_nnn_TGAC"

    c = np.array([[float(x) for x in L.split("\t")] for L in lines[1:5]])
    e = np.array([[float(x) for x in L.split("\t")] for L in lines[5:9]])
    assert np.allclose(c, corrected(sig, bkg, f, lam), atol=1e-4)
    assert np.allclose(e, errors(sig, bkg, f, lam), rtol=1e-5)
    assert (c < 0).any(), "negative cells are kept, not clamped"

    fs, lb = raw_from(c, e, f, lam)
    assert np.allclose(np.round(fs / f), sig) and np.allclose(np.round(lb / lam), bkg)


def test_reported_fold_is_an_enrichment_not_the_ratio_of_site_counts(tmp_path):
    """With signal and background sets of different sizes the two differ by that ratio.

    sites_signal / sites_background is not an enrichment: the two counts have different denominators. The
    reported fold must be signal sites over the expectation from the background, which is what min_fold
    filters on. The module's own reads fixture has 5,000 of each, where the two agree, so this builds sets of
    1,500 and 6,000 instead.
    """
    import random

    rnd = random.Random(7)
    site = "ACCGGAAG"
    sig = tmp_path / "s.seq"
    bg = tmp_path / "b.seq"
    with open(sig, "w") as f:
        for _ in range(1500):
            s = "".join(rnd.choice("ACGT") for _ in range(60))
            if rnd.random() < 0.4:
                p = rnd.randrange(60 - len(site))
                s = s[:p] + site + s[p + len(site):]
            f.write(s + "\n")
    with open(bg, "w") as f:
        for _ in range(6000):
            f.write("".join(rnd.choice("ACGT") for _ in range(60)) + "\n")

    a = tm.autoseed(str(sig), str(bg), min_k=6, max_k=8, top_n=5, threads=2, best_match=False, fast=True,
                    suppress_microsatellites=False)   # build_motifs below reads the files unmasked
    assert a["motifs"], a["rejected"][:3]
    m = a["motifs"][0]
    rc = m["refined_counts"]
    from tss_motif.autoseed import build_motifs, _site_fold

    ratio = rc["signal"] / rc["background"]                  # the old, wrong column
    built = build_motifs(str(sig), str(bg), [m["refined_seed"]], mismatches=1, threads=2)["motifs"][0]
    assert m["fold"] is not None
    assert m["fold"] > 2.0, "a 40 % planted site should be strongly enriched"
    assert abs(m["fold"] - _site_fold(built)) < 1e-6, "fold must be signal sites over the background's expectation"
    assert m["fold"] > 2 * ratio, "fold must not be the ratio of raw site counts"
    # the rate ratio is close but not equal: lambda comes from counted bases, not from the read counts
    percent = rc["signal_percent"] / rc["background_percent"]
    assert 0.5 < m["fold"] / percent < 2.0
