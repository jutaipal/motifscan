"""Regression tests for the 1.10.4 correctness and type-safety pass (pytest, synthetic data only, no
reference programs). Each test in the first group fails on 1.10.3; the rest check that wrong argument
types are refused and that Python and NumPy types agree.
    cd tests && python -m pytest -q test_validation.py
"""
import os
import warnings

import numpy as np
import pytest

import tss_motif as tm
from tss_motif.generate import markov_fit, _kmer_freq

A = ["ACGT", "A", "C", "G", "T"]


def _reads(tmp_path, n=4000, length=60, motif="CACGTGAC", seed=0):
    """Reads written to a .seq file: `motif` planted in half of them (None: none, for a background set),
    plus a (GT)8 microsatellite tract in a fifth of them so that suppression has something to act on."""
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        s = "".join(rng.choice(list("ACGT"), length))
        if motif and i % 2 == 0:
            s = s[:20] + motif + s[20 + len(motif):]
        if i % 5 == 0:
            s = s[:40] + "GT" * 8 + s[56:]
        out.append(s[:length])
    p = tmp_path / ("reads_%d.seq" % seed)
    p.write_text("\n".join(out) + "\n")
    return p


# ---------------------------------------------------------------- confirmed bugs
def test_path_and_str_background_agree(tmp_path):
    """A pathlib.Path background used to escape microsatellite suppression, so only the signal was masked."""
    import pathlib
    sig, bg = _reads(tmp_path, seed=1), _reads(tmp_path, seed=2, motif=None)
    kw = dict(min_k=5, max_k=8, top_n=10, threads=2, fast=True, svg=False)
    a = tm.autoseed(str(sig), str(bg), **kw)
    b = tm.autoseed(str(sig), pathlib.Path(bg), **kw)
    assert a["motifs"], "the fixture must yield motifs or the comparison is vacuous"
    assert [m["refined_seed"] for m in a["motifs"]] == [m["refined_seed"] for m in b["motifs"]]


def test_region_run_is_not_broken_by_the_default(tmp_path):
    """The default suppression cannot apply to a region run; it must warn and go on, not raise."""
    fa = tmp_path / "mini.fa"
    rng = np.random.default_rng(3)
    s = list("".join(rng.choice(list("ACGT"), 120000)))
    for i in range(0, 60000, 500):
        s[i + 60:i + 68] = list("CACGTGAC")
    fa.write_text(">chr1\n" + "".join(s) + "\n")
    peaks, bgr = tmp_path / "p.bed", tmp_path / "b.bed"
    peaks.write_text("".join("chr1\t%d\t%d\tp\t0\t+\n" % (i + 20, i + 120) for i in range(0, 60000, 500)))
    bgr.write_text("".join("chr1\t%d\t%d\tb\t0\t+\n" % (i + 20, i + 120) for i in range(60000, 120000, 500)))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = tm.autoseed(str(fa), str(fa), signal_regions=str(peaks), background_regions=str(bgr),
                        min_k=5, max_k=8, top_n=10, threads=2, fast=True, svg=False)
    assert any("suppress_microsatellites" in str(x.message) for x in w)
    assert any("CACGTGAC" in m["refined_seed"] for m in r["motifs"])


def test_attribution_motifs_runs_without_a_masking_warning():
    """attribution_motifs always counts on regions, so it must not ask for masking it cannot use."""
    rng = np.random.default_rng(4)
    n, length = 300, 120
    seqs, sc = [], np.zeros((n, length))
    for i in range(n):
        s = "".join(rng.choice(list("ACGT"), length))
        seqs.append(s[:50] + "CACGTGAC" + s[58:])
        sc[i, 50:58] = 2.0
    sc += rng.normal(0, 0.1, (n, length))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = tm.attribution_motifs(seqs, sc, top_n=3, threads=2, svg=False)
    assert not [x for x in w if "suppress_microsatellites" in str(x.message)]
    assert any("CACGTGAC" in m["refined_seed"] for m in r["positive"]["motifs"])


def test_motif_db_matrix_rejects_bad_indices():
    """-1 used to return an all-zero matrix, a NumPy int was looked up as a name, True meant index 1."""
    n = len(tm.motif_database())
    with pytest.raises(IndexError):
        tm.motif_db_matrix(-1)
    with pytest.raises(IndexError):
        tm.motif_db_matrix(n)
    with pytest.raises(TypeError):
        tm.motif_db_matrix(True)
    with pytest.raises(TypeError):
        tm.motif_db_matrix(1.0)
    assert np.array_equal(tm.motif_db_matrix(np.int64(0)), tm.motif_db_matrix(0))
    assert tm.motif_db_matrix(0).sum() > 0
    name = tm.motif_database()[0][0]
    assert np.array_equal(tm.motif_db_matrix(name), tm.motif_db_matrix(0))


def test_write_results_summary_has_one_schema(tmp_path):
    """The ADM row carried 8 fields against a 15-field header, so values sat under the wrong headings."""
    sig, bg = _reads(tmp_path, seed=5), _reads(tmp_path, seed=6, motif=None)
    a = tm.autoseed(str(sig), str(bg), min_k=5, max_k=8, top_n=6, threads=2, fast=True, svg=False,
                    adm=True, best_match=False)
    os.chdir(tmp_path)
    tm.write_results(a, "out")
    rows = (tmp_path / "out_summary.tsv").read_text().rstrip("\n").split("\n")
    widths = {len(r.split("\t")) for r in rows}
    assert widths == {15}, widths
    head = rows[0].split("\t")
    for r in rows[1:]:
        f = dict(zip(head, r.split("\t")))
        assert f["type"] in ("PWM", "ADM")
        if f["type"] == "ADM":
            assert f["name"].endswith(".adm") and f["label"] == ""


def test_markov_fit_agrees_for_signed_and_unsigned_codes():
    """3 - code made unknown bases negative, which the > 3 mask missed on signed arrays."""
    ref = None
    for dt in (np.uint8, np.int8, np.int32, np.int64):
        codes = [np.array([0, 1, 2, 3, 4, 0, 1, 2, 3, 4, 1], dtype=dt)]
        pi, T = markov_fit(codes, 2)
        f = _kmer_freq(codes, 3)
        cur = (np.round(pi, 12).tolist(), np.round(T, 12).tolist(), np.round(f, 12).tolist())
        if ref is None:
            ref = cur
        assert cur == ref, dt


def _trinucleotide_reads(tmp_path, n=6000, seed=11):
    """Reads built from a skewed trinucleotide pool, so that an order-2 background leaves composition-level
    seeds behind that an order-3 background explains: the ladder then has something to drop."""
    rng = np.random.default_rng(seed)
    tri = ["GGA", "CCT", "GAG", "CTC", "ACG", "TGC", "AAT", "TTA"]
    w = np.array([.30, .28, .12, .10, .06, .06, .04, .04])
    out = []
    for i in range(n):
        s = "".join(rng.choice(tri, 20, p=w / w.sum()))
        if i % 2 == 0:
            s = s[:20] + "CACGTGAC" + s[28:]
        out.append(s[:60])
    q = tmp_path / "tri.seq"
    q.write_text("\n".join(out) + "\n")
    return q


def test_markov_ladder_output_is_self_consistent(tmp_path):
    """Filtering used to leave the summary counts, logos, pfme and ADM list describing the unfiltered run."""
    sig = _trinucleotide_reads(tmp_path)
    r = tm.autoseed(str(sig), background="markov_ladder", markov_orders=(2, 3), min_k=5, max_k=8,
                    top_n=40, threads=2, svg=True, pfme=True, suppress_microsatellites=False)
    kept = r["motifs"]
    assert 0 < len(kept) < r["ladder"][2], "the fixture must make the ladder drop something"
    assert r["summary"]["motifs"] == len(kept)
    assert set(r["pfme"]) <= {m["name"] for m in kept}
    assert r["adm_motifs"], "the ADM track is independent of the PWM ladder and is not filtered"
    if kept:
        assert r["merged_svg"].count("Sequence Logo") == len(kept)
    assert r["summary"]["rejected"] == len(r["rejected"])


# ---------------------------------------------------------------- argument types
@pytest.mark.parametrize("kw", [dict(svg="False"), dict(fast="True"), dict(orient="no")])
def test_string_booleans_are_refused(tmp_path, kw):
    sig, bg = _reads(tmp_path, n=800, seed=8), _reads(tmp_path, n=800, seed=9, motif=None)
    with pytest.raises(TypeError):
        tm.autoseed(str(sig), str(bg), top_n=2, threads=1, **kw)


@pytest.mark.parametrize("kw", [dict(min_k=5.5), dict(top_n=True), dict(max_extension=2.5),
                                dict(threads=1.5)])
def test_non_integers_are_refused(tmp_path, kw):
    sig, bg = _reads(tmp_path, n=800, seed=10), _reads(tmp_path, n=800, seed=11, motif=None)
    args = dict(max_k=7, threads=1, top_n=2)
    args.update(kw)                       # the case under test replaces the default, never duplicates it
    with pytest.raises(TypeError):
        tm.autoseed(str(sig), str(bg), **args)


@pytest.mark.parametrize("kw", [dict(length_cutoff=float("nan")), dict(z=float("inf")),
                                dict(similarity_cutoff=float("-inf"))])
def test_non_finite_numbers_are_refused(tmp_path, kw):
    sig, bg = _reads(tmp_path, n=800, seed=12), _reads(tmp_path, n=800, seed=13, motif=None)
    with pytest.raises(ValueError):
        tm.autoseed(str(sig), str(bg), top_n=2, threads=1, **kw)


@pytest.mark.parametrize("kw", [dict(report_width="IC"), dict(report_width="full"),
                                dict(non_acgt="none")])
def test_unknown_options_are_refused(tmp_path, kw):
    sig, bg = _reads(tmp_path, n=800, seed=14), _reads(tmp_path, n=800, seed=15, motif=None)
    with pytest.raises(ValueError):
        tm.autoseed(str(sig), str(bg), top_n=2, threads=1, **kw)


def test_numpy_scalar_types_are_accepted_and_agree(tmp_path):
    sig, bg = _reads(tmp_path, seed=1), _reads(tmp_path, seed=2, motif=None)
    a = tm.autoseed(str(sig), str(bg), min_k=5, max_k=8, top_n=5, threads=2, fast=True, svg=False)
    b = tm.autoseed(str(sig), str(bg), min_k=np.int64(5), max_k=np.int32(8), top_n=np.int16(5),
                    threads=np.int64(2), fast=np.bool_(True), svg=np.bool_(False),
                    z=np.float64(4.0))
    assert [m["refined_seed"] for m in a["motifs"]] == [m["refined_seed"] for m in b["motifs"]]
    assert a["motifs"], "the fixture must yield motifs for this comparison to mean anything"
    for x, y in zip(a["motifs"], b["motifs"]):
        assert np.array_equal(x["counts"], y["counts"])


def test_find_seeds_rejects_an_unknown_sort(tmp_path):
    sig, bg = _reads(tmp_path, n=800, seed=18), _reads(tmp_path, n=800, seed=19, motif=None)
    with pytest.raises(ValueError):
        tm.find_seeds(str(sig), str(bg), 5, 7, sort="Signal")
    assert tm.find_seeds(str(sig), str(bg), 5, 7, sort="signal", top=3)["seeds"] is not None


@pytest.mark.parametrize("bad", ["nan", "shape", "transposed"])
def test_matrices_with_bad_shape_or_values_are_refused(bad):
    m = np.asarray(tm.motif_db_matrix(0), float)
    if bad == "nan":
        m = m.copy(); m[1, 0] = np.nan
    elif bad == "shape":
        m = m[:3]
    else:
        m = m.T
    with pytest.raises(ValueError):
        tm.best_motif(m, threads=1)
    with pytest.raises(ValueError):
        tm.svg_logo(m)


def test_model_must_return_one_value_per_sequence():
    rng = np.random.default_rng(20)
    n, length = 300, 120
    seqs, sc = [], np.zeros((n, length))
    for i in range(n):
        s = "".join(rng.choice(list("ACGT"), length))
        seqs.append(s[:50] + "CACGTGAC" + s[58:])
        sc[i, 50:58] = 2.0
    sc += rng.normal(0, 0.1, (n, length))
    with pytest.raises(ValueError):
        tm.attribution_motifs(seqs, sc, model=lambda x: np.ones((len(x), 3)), n_test=20, top_n=2,
                              threads=2, svg=False)
    r = tm.attribution_motifs(seqs, sc, model=lambda x: np.ones(len(x)), n_test=20, top_n=2,
                              threads=2, svg=False)
    assert r["positive"]["motifs"][0]["model_effect"] == 0.0


def test_dinuc_shuffle_preserves_masked_stretches_and_dinucleotides():
    """Non-ACGT characters (N from microsatellite masking or lowercase soft-masked repeats) used to trigger a
    plain whole-read shuffle that scattered N/lowercase bases across the read and broke dinucleotide counts."""
    import random
    import re
    from tss_motif.attribution import _dinuc_shuffle

    cases = [
        "ACGTACGTACGTCGATNNNNNNNNNNGCTAGCTAGCATGC",
        "acgtacgtACGTTCGATCGTACGTCGATCGTatcgatcgATGCGCTACG",
        "NNNNACGTACGTACGTNNNN",
        "ACGTACGTACGTTCGATCGATCGT",
    ]
    for rng in (random.Random(7), np.random.default_rng(7)):
        for s in cases:
            out = _dinuc_shuffle(s, rng)
            assert len(out) == len(s)
            # Non-ACGT positions stay fixed in place
            for i, ch in enumerate(s):
                if ch not in "ACGT":
                    assert out[i] == ch
                else:
                    assert out[i] in "ACGT"
            # Each contiguous uppercase ACGT run keeps its first/last base and exact dinucleotide counts
            orig_runs = [m.group(0) for m in re.finditer(r"[ACGT]+", s)]
            out_runs = [m.group(0) for m in re.finditer(r"[ACGT]+", out)]
            assert [len(x) for x in orig_runs] == [len(x) for x in out_runs]
            for a, b in zip(orig_runs, out_runs):
                assert a[0] == b[0] and a[-1] == b[-1]
                assert sorted(a[j:j + 2] for j in range(len(a) - 1)) == sorted(b[j:j + 2] for j in range(len(b) - 1))


def test_dinuc_shuffle_background_with_microsatellite_masking_gives_no_fp(tmp_path):
    """Random reads containing a microsatellite tract masked to N must not produce false positives or distort
    background k-mer totals when background='dinucleotide_shuffle'."""
    sig = _reads(tmp_path, n=4000, length=60, motif=None, seed=99)
    r = tm.autoseed(str(sig), "dinucleotide_shuffle", min_k=5, max_k=8, top_n=20, threads=2,
                    fast=True, svg=False, adm=False, best_match=False, suppress_microsatellites=(1, 2, 3, 4))
    assert r["motifs"] == []
    fs_sum = r["summary"].get("find_seeds", r["summary"])
    assert fs_sum["signal"]["acgt_bases_counted"] == fs_sum["background"]["acgt_bases_counted"]

    sig_m = _reads(tmp_path, n=4000, length=60, motif="CACGTGAC", seed=100)
    rm = tm.autoseed(str(sig_m), "dinucleotide_shuffle", min_k=5, max_k=8, top_n=20, threads=2,
                     fast=True, svg=False, adm=False, best_match=False, suppress_microsatellites=(1, 2, 3, 4))
    assert any(s in m["refined_seed"] for m in rm["motifs"] for s in ("CACGTGAC", "GTCACGTG"))
    fs_m = rm["summary"]["find_seeds"]
    assert fs_m["signal"]["acgt_bases_counted"] == fs_m["background"]["acgt_bases_counted"]
