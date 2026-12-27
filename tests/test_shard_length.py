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
    kw = dict(min_k=5, max_k=8, top_n=20, threads=1, fast=True, svg=False, adm=False, suppress_microsatellites=False)
    r = tm.autoseed(sig, bg, **kw)
    assert r["summary"]["settings"]["length_rule"] == "shard"
    assert r["summary"]["settings"]["seed_min_z"] == 5.0
    assert r["summary"]["settings"]["exact_z"] == 6.0
    r = tm.autoseed(sig, bg, length_rule="ratio", **kw)
    assert r["summary"]["settings"]["length_rule"] == "ratio"
    assert r["summary"]["settings"]["seed_min_z"] is None
    assert r["summary"]["settings"]["exact_z"] is None
    r = tm.autoseed(sig, bg, seed_min_z=None, exact_z=None, **kw)
    assert r["summary"]["settings"]["seed_min_z"] is None
    assert r["summary"]["settings"]["exact_z"] is None
    r = tm.autoseed(sig, bg, legacy=True, min_k=5, max_k=8, top_n=20, threads=1, fast=True, svg=False, adm=False,
                    suppress_microsatellites=False)
    assert r["summary"]["settings"]["length_rule"] == "ratio"
    assert r["summary"]["settings"]["exact_z"] is None


def test_bad_seed_min_z_and_exact_z_are_refused(tmp_path):
    sig, bg = _data(tmp_path, 600, 3)
    for bad in (-1.0, "high", float("nan"), True):
        with pytest.raises((ValueError, TypeError)):
            tm.autoseed(sig, bg, seed_min_z=bad, min_k=5, max_k=8, top_n=5, threads=1, svg=False, adm=False)
        with pytest.raises((ValueError, TypeError)):
            tm.autoseed(sig, bg, exact_z=bad, min_k=5, max_k=8, top_n=5, threads=1, svg=False, adm=False)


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


def _plant_exact(tmp_path, consensus, n_sites, rng_seed, n_reads=20000, L=50, per_read=1):
    """Plant exact copies of consensus (no mismatch dispersion) so mismatches=1 neighbours are unenriched."""
    rng = np.random.default_rng(rng_seed)
    bg = rng.integers(0, 4, (n_reads, L)).astype(np.int8)
    sig = rng.integers(0, 4, (n_reads, L)).astype(np.int8)
    code = np.array(["ACGT".index(c) for c in consensus], np.int8)
    rc_code = (3 - code)[::-1]
    w = len(code)
    n_target_reads = n_sites // per_read
    rows = rng.choice(n_reads, n_target_reads, replace=False)
    for r in rows:
        if per_read == 1:
            p = int(rng.integers(0, L - w + 1))
            sig[r, p:p + w] = rc_code if rng.random() < 0.5 else code
        else:
            step = max(w + 1, (L - w) // per_read)
            for j in range(per_read):
                p = j * step
                if p + w <= L:
                    sig[r, p:p + w] = code
    sf, bf = str(tmp_path / f"sig_{consensus}_{rng_seed}.txt"), str(tmp_path / f"bg_{consensus}_{rng_seed}.txt")
    _write(sf, sig)
    _write(bf, bg)
    return sf, bf


def test_exact_z_recovers_sharp_motif_as_copper_with_tier_halves(tmp_path):
    """A sharp 6-mer fails mismatches=1 enrichment because its 18 single-mismatch neighbours dilute it,
    but exact_z=6.0 rescues it as tier='copper' with accepted_by='exact' and tier_halves preserved."""
    from tss_motif.replicate import tiered_autoseed

    seed = "ACGTCA"
    sig, bg = _plant_exact(tmp_path, seed, n_sites=500, rng_seed=41)
    kw = dict(min_k=5, max_k=8, top_n=20, threads=2, svg=False, adm=False, best_match=False,
              suppress_microsatellites=False)

    off = tm.autoseed(sig, bg, exact_z=None, fast=True, **kw)
    assert not any(m["refined_seed"] in (seed, seed.translate(RC)[::-1]) for m in off["motifs"])

    on_fast = tm.autoseed(sig, bg, fast=True, **kw)
    hit_fast = [m for m in on_fast["motifs"] if m["refined_seed"] in (seed, seed.translate(RC)[::-1])]
    assert len(hit_fast) == 1
    assert hit_fast[0]["accepted_by"] == "exact"
    assert hit_fast[0]["tier"] == "copper"
    assert hit_fast[0]["exact_z"] >= 6.0
    assert hit_fast[0]["reported_flanks"] == (0, 0)

    on_full = tm.autoseed(sig, bg, fast=False, **kw)
    hit_full = [m for m in on_full["motifs"] if m["refined_seed"] in (seed, seed.translate(RC)[::-1])]
    assert len(hit_full) == 1
    assert hit_full[0]["tier"] == "copper"
    assert hit_full[0]["tier_halves"] in ("gold", "silver")

    tiered = tiered_autoseed(sig, bg, fast=True, **kw)
    hit_t = [m for m in tiered["motifs"] if m["refined_seed"] in (seed, seed.translate(RC)[::-1])]
    assert hit_t and hit_t[0]["tier"] == "copper" and hit_t[0]["tier_halves"] in ("gold", "silver")
    assert tiered["tiers"]["copper"] >= 1


def test_sequence_level_variance_suppresses_clustered_artifact(tmp_path):
    """5 exact copies packed into each of 20 reads (100 sites) has high Poisson z but low sequence-level z,
    whereas 100 sites dispersed across 100 reads has matched_signal_var == matched_signal."""
    from tss_motif.autoseed import MotifSource, _site_z, _site_z_seq

    seed = "CGTACGTA"
    sig_c, bg_c = _plant_exact(tmp_path, seed, n_sites=100, rng_seed=51, n_reads=10000, L=60, per_read=5)
    sig_d, bg_d = _plant_exact(tmp_path, seed, n_sites=100, rng_seed=52, n_reads=10000, L=60, per_read=1)
    with MotifSource(sig_c, bg_c, 8, "split") as src:
        rc = src.build([seed], mismatches=0, dinucleotide_correction=False, threads=2)[0]
    with MotifSource(sig_d, bg_d, 8, "split") as src:
        rd = src.build([seed], mismatches=0, dinucleotide_correction=False, threads=2)[0]
    assert rc["matched_signal_var"] > 4.0 * rc["matched_signal"]
    assert _site_z(rc) > 8.0 and _site_z_seq(rc) < 5.0
    assert _site_z_seq(rd) > 8.0


def test_rc_dedup_before_top_n(tmp_path):
    """Non-palindromic seeds should not occupy two slots (forward + reverse complement) before top_n."""
    sig, bg = _data(tmp_path, 2400, 61)
    r = tm.autoseed(sig, bg, min_k=5, max_k=8, top_n=20, threads=2, fast=True, svg=False, adm=False,
                    best_match=False, suppress_microsatellites=False)
    kmers = r["seeds"]["kmer"]
    canons = [min(k, k.translate(str.maketrans("ACGTn", "TGCAn"))[::-1]) for k in kmers]
    assert len(canons) == len(set(canons))
