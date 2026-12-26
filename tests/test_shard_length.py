"""ADDED: default length rule "shard" with conditional noise, and the seed_min_z filter before the top_n cut.
All data are planted in iid reads from fixed seeds (no database, no network)."""
import numpy as np
import pytest

import tss_motif as tm

SEED = "CAGCTTA"
RC = str.maketrans("ACGT", "TGCA")


def _write(path, X):
    with open(path, "w") as f:
        for r in X:
            f.write("".join("ACGT"[i] for i in r) + "\n")


def _data(tmp_path, n_sites, rng_seed, n_reads=20000, L=50):
    rng = np.random.default_rng(rng_seed)
    bg = rng.integers(0, 4, (n_reads, L)).astype(np.int8)
    sig = rng.integers(0, 4, (n_reads, L)).astype(np.int8)
    code = np.array(["ACGT".index(c) for c in SEED], np.int8)
    P = np.full((len(code), 4), 0.1 / 3)
    P[np.arange(len(code)), code] = 0.9
    cum = P.cumsum(1)
    rows = rng.choice(n_reads, n_sites, replace=False)
    pos = rng.integers(0, L - len(code) + 1, n_sites)
    s = np.minimum((rng.random((n_sites, len(code), 1)) > cum[None]).sum(2), 3).astype(np.int8)
    flip = rng.random(n_sites) < 0.5
    s[flip] = (3 - s[flip])[:, ::-1]
    for r, p, x in zip(rows, pos, s):
        sig[r, p:p + len(code)] = x
    _write(str(tmp_path / "sig.txt"), sig)
    _write(str(tmp_path / "bg.txt"), bg)
    return str(tmp_path / "sig.txt"), str(tmp_path / "bg.txt")


def _seeds(r):
    return [m["refined_seed"] for m in r["motifs"]]


def _is_planted(seed):
    return seed in (SEED, SEED.translate(RC)[::-1])


def test_defaults_are_shard_with_filter_and_ratio_without(tmp_path):
    sig, bg = _data(tmp_path, 2400, 11)
    kw = dict(min_k=5, max_k=8, top_n=20, threads=1, svg=False, adm=False, suppress_microsatellites=False)
    r = tm.autoseed(sig, bg, **kw)
    assert r["summary"]["settings"]["length_rule"] == "shard"
    assert r["summary"]["settings"]["seed_min_z"] == 5.0
    r = tm.autoseed(sig, bg, length_rule="ratio", **kw)
    assert r["summary"]["settings"]["length_rule"] == "ratio"
    assert r["summary"]["settings"]["seed_min_z"] is None
    r = tm.autoseed(sig, bg, seed_min_z=None, **kw)
    assert r["summary"]["settings"]["seed_min_z"] is None
    r = tm.autoseed(sig, bg, legacy=True, min_k=5, max_k=8, top_n=20, threads=1, svg=False, adm=False,
                    suppress_microsatellites=False)
    assert r["summary"]["settings"]["length_rule"] == "ratio"


def test_bad_seed_min_z_is_refused(tmp_path):
    sig, bg = _data(tmp_path, 600, 3)
    for bad in (-1.0, "high", float("nan")):
        with pytest.raises((ValueError, TypeError)):
            tm.autoseed(sig, bg, seed_min_z=bad, min_k=5, max_k=8, top_n=5, threads=1, svg=False, adm=False)


def test_default_recovers_planted_seed_without_overextension(tmp_path):
    sig, bg = _data(tmp_path, 2400, 21)
    r = tm.autoseed(sig, bg, min_k=5, max_k=10, top_n=20, threads=1, svg=False, adm=False,
                    suppress_microsatellites=False)
    seeds = _seeds(r)
    assert seeds and _is_planted(seeds[0]), seeds


def test_filter_keeps_planted_seed_in_top_n_among_noise(tmp_path):
    """the planted 7-mer has the fixed excess; with a small top_n it survives only because the abundant noise
    5-mers (excess a few sd) are dropped before the cut"""
    sig, bg = _data(tmp_path, 1500, 5)
    kw = dict(min_k=5, max_k=10, top_n=20, threads=1, svg=False, adm=False, suppress_microsatellites=False)
    on = tm.autoseed(sig, bg, **kw)
    assert any(_is_planted(s) for s in _seeds(on)), _seeds(on)


def test_noise_gives_no_motif(tmp_path):
    rng = np.random.default_rng(7)
    _write(str(tmp_path / "sig.txt"), rng.integers(0, 4, (20000, 50)).astype(np.int8))
    _write(str(tmp_path / "bg.txt"), rng.integers(0, 4, (20000, 50)).astype(np.int8))
    r = tm.autoseed(str(tmp_path / "sig.txt"), str(tmp_path / "bg.txt"), min_k=5, max_k=8, top_n=20, threads=1,
                    svg=False, adm=False, suppress_microsatellites=False)
    assert r["motifs"] == []
