"""ADDED: tss_pattern_scan (C) and tss_motif.orient: palindromic-vs-oriented matrices. All data are planted
in iid reads from fixed seeds (no database, no network)."""
import re
import numpy as np
import pytest

import tss_motif as tm
from tss_motif import orient as O

SEED = "CCGGAnnTCCGG"
FL = 3
W = len(SEED) + 2 * FL
RC = str.maketrans("ACGT", "TGCA")


def _write(path, X):
    with open(path, "w") as f:
        for r in X:
            f.write("".join("ACGT"[i] for i in r) + "\n")


def _reads(rng, n_reads=20000, L=50):
    return rng.integers(0, 4, (n_reads, L)).astype(np.int8)


def _plant(X, theta, n_sites, rng, flip=True):
    """sites drawn from the W x 4 product PWM theta, on a random strand, at random positions of random reads"""
    n_reads, L = X.shape
    rows = rng.choice(n_reads, n_sites, replace=False)
    pos = rng.integers(0, L - W + 1, n_sites)
    cum = theta.cumsum(1)
    s = np.minimum((rng.random((n_sites, W, 1)) > cum[None]).sum(2), 3).astype(np.int8)
    if flip:
        f = rng.random(n_sites) < 0.5
        s[f] = (3 - s[f])[:, ::-1]
    for r, p, x in zip(rows, pos, s):
        X[r, p:p + W] = x


def _core():
    th = np.full((W, 4), 0.25)
    for j, c in enumerate(SEED):
        if c != "n":
            th[FL + j] = np.eye(4)[("ACGT").index(c)] * 0.97 + 0.01
    return th


def _palindromic(rng):
    th = _core()
    free = [j for j in range(W) if th[j].max() < 0.5]
    for j in free:
        th[j] = rng.dirichlet(np.ones(4) * 3)
    th = 0.5 * (th + th[::-1, ::-1])
    return th


def _oriented():
    th = _core()
    th[FL + 5] = [0.85, 0.05, 0.05, 0.05]      # the two n columns: A A (or, on the other strand, T T)
    th[FL + 6] = [0.85, 0.05, 0.05, 0.05]
    th[FL - 1] = [0.05, 0.05, 0.05, 0.85]
    return th


def test_scan_matches_python_reference(tmp_path):
    rng = np.random.default_rng(5)
    X = _reads(rng, 300, 60)
    seqs = ["".join("ACGT"[i] for i in r) for r in X]
    seqs[3] = seqs[3][:20] + "N" + seqs[3][21:]
    seqs[4] = seqs[4][:10] + "CCGGAGGTCCGG" + seqs[4][22:]
    p = tmp_path / "r.txt"
    p.write_text("\n".join(seqs) + "\n")
    pats = ["CCGGAnnTCCGG", "ACGn", "GGAAnnnGGAA", "nnnnACGTnnnn"]
    res = O.scan_patterns(str(p), pats, max_hits=100000)
    for i, pat in enumerate(pats):
        rx = "(?=%s)" % pat.replace("n", "[ACGT]")
        ref = sum(len(re.findall(rx, s)) for s in seqs)
        assert res["counts"][i] == ref, pat
        assert len(res["hits"][i]) == ref
    assert res["bases"] == sum(len(s) for s in seqs) - 1          # the N is not an ACGT base
    # decoded windows are the matched text
    w = O.decode_windows(res["hits"][0], 12)
    txt = ["".join("ACGT"[b] for b in r) for r in w]
    assert all(re.fullmatch("CCGGA[ACGT]{2}TCCGG", t) for t in txt)
    # max_hits only limits the collected codes, not the counts
    r2 = O.scan_patterns(str(p), ["ACGn"], max_hits=5)
    assert r2["counts"][0] == res["counts"][1] and len(r2["hits"][0]) == 5


def test_scan_bad_arguments(tmp_path):
    with pytest.raises(ValueError):
        O.scan_patterns(str(tmp_path / "x"), ["A" * 33])
    with pytest.raises(RuntimeError):
        O.scan_patterns(str(tmp_path / "missing.txt"), ["ACGT"])
    with pytest.raises(ValueError):
        O.orient_seeds(["CCGGAnnTCCGA"], "a", "b")             # not self-reverse-complementary


def _run(tmp_path, theta, seed, n_sites=3000, bg_theta=None, bg_sites=0, B=20):
    rng = np.random.default_rng(seed)
    S = _reads(rng)
    _plant(S, theta, n_sites, rng)
    G = _reads(rng)
    if bg_theta is not None and bg_sites:
        _plant(G, bg_theta, bg_sites, rng)
    _write(tmp_path / "s.txt", S)
    _write(tmp_path / "b.txt", G)
    return O.orient_seeds([SEED], str(tmp_path / "s.txt"), str(tmp_path / "b.txt"), flank=FL, B=B, rng_seed=1)[0]


def test_oriented_site_is_oriented(tmp_path):
    r = _run(tmp_path, _oriented(), 11)
    assert r["oriented"] and r["p"] < 0.05 and r["stat"] > r["bic_threshold"]
    th = r["theta"]                                              # the fitted theta is oriented: AA or TT, not both
    a = th[FL + 5, 0] * th[FL + 6, 0]
    t = th[FL + 5, 3] * th[FL + 6, 3]
    assert max(a, t) > 0.6 and min(a, t) < 0.05
    assert r["arrangement"]["verdict"] in ("palindromic_inverted", "mixed", "oriented_tandem")


def test_palindromic_site_stays_palindromic(tmp_path):
    """null: a symmetric product PWM must not be called oriented (10 seeds; p resolution 1/21)"""
    called = 0
    for s in range(10):
        th = _palindromic(np.random.default_rng(100 + s))
        r = _run(tmp_path, th, 200 + s, n_sites=2500)
        called += bool(r["oriented"])
        assert r["stat"] is not None
    assert called <= 1, "%d of 10 palindromic planted sites were called oriented" % called


def test_background_component(tmp_path):
    """background reads that contain the same palindromic sites: pi_bg > 0 and the call does not change"""
    th = _palindromic(np.random.default_rng(7))
    r = _run(tmp_path, th, 31, n_sites=2000, bg_theta=th, bg_sites=1000)
    assert r["pi_bg"] > 0.2
    assert not r["oriented"]


def test_reproducible(tmp_path):
    th = _oriented()
    a = _run(tmp_path, th, 11)
    b = _run(tmp_path, th, 11)
    assert a["stat"] == b["stat"] and a["p"] == b["p"]


@pytest.mark.parametrize("kind,verdict", [("HH", "palindromic_inverted"), ("HT", "oriented_tandem"), ("MIX", "mixed")])
def test_arrangement_families(tmp_path, kind, verdict):
    rng = np.random.default_rng(3)
    half = "CCGGA"
    rcn = half.translate(RC)[::-1]
    def site(k):
        g = "TT" if False else "AC"
        return (half + g + rcn) if k == "HH" else (half + g + half)
    S, G = _reads(rng, 20000, 50), _reads(rng, 20000, 50)
    n = 2000
    rows = rng.choice(len(S), n, replace=False)
    for i, r in enumerate(rows):
        k = kind if kind != "MIX" else ("HH" if i % 2 else "HT")
        s = np.array(["ACGT".index(c) for c in site(k)], np.int8)
        if rng.random() < 0.5:
            s = (3 - s)[::-1]
        S[r, 5:5 + len(s)] = s
    _write(tmp_path / "s.txt", S)
    _write(tmp_path / "b.txt", G)
    out = O.orient_seeds([SEED], str(tmp_path / "s.txt"), str(tmp_path / "b.txt"), flank=FL, B=5)[0]["arrangement"]
    assert out["verdict"] == verdict, out


def _autoseed(tmp_path, theta, seed, n_sites, **kw):
    rng = np.random.default_rng(seed)
    S, G = _reads(rng), _reads(rng)
    _plant(S, theta, n_sites, rng)
    _write(tmp_path / "s.txt", S)
    _write(tmp_path / "b.txt", G)
    return tm.autoseed(str(tmp_path / "s.txt"), str(tmp_path / "b.txt"), top_n=10, svg=False, adm=False,
                       prominence=False, best_match=False, fast=True, **kw)


def test_autoseed_orients_by_default_and_keeps_palindromic_matrix(tmp_path):
    on = _autoseed(tmp_path, _oriented(), 21, 5000)
    off = _autoseed(tmp_path, _oriented(), 21, 5000, orient_palindromes=False)
    m = [x for x in on["motifs"] if x["refined_seed"] == SEED][0]
    m0 = [x for x in off["motifs"] if x["refined_seed"] == SEED][0]
    assert "orientation" not in m0
    assert m["orientation"]["decision"] == "oriented" and m["orientation"]["p"] < 0.05
    pc = np.asarray(m["palindromic_counts"])
    assert np.allclose(pc, np.asarray(m0["counts"]))                       # the palindromic matrix is what was
    assert np.allclose(pc, pc[::-1, ::-1])                                 # and it is self-reverse-complementary
    c = np.asarray(m["counts"])
    assert np.allclose(c.sum(0), pc.sum(0))                                # same column totals
    assert np.abs(c - c[::-1, ::-1]).max() > 0.2 * c.max()                 # the new one is not
    assert np.asarray(m["wide_counts"]).shape == np.asarray(m0["wide_counts"]).shape
    assert on["summary"]["orient_palindromes"]["oriented"] >= 1
    assert "orient_palindromes" not in off["summary"]


def test_autoseed_keeps_palindromic_matrix_when_data_do_not_support_orientation(tmp_path):
    out = _autoseed(tmp_path, _palindromic(np.random.default_rng(9)), 22, 5000)
    for m in out["motifs"]:
        if "orientation" in m:
            assert m["orientation"]["decision"] != "oriented", m["orientation"]
            assert "palindromic_counts" not in m
