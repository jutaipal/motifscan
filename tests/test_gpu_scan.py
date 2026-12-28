"""Exact C-vs-GPU parity tests for optional PyTorch conv1d scanning (`gpu=True` / `'cuda'` / `'cpu'` / `'auto'`)."""
import gzip
import numpy as np
import pytest

import tss_motif as tm

torch = pytest.importorskip("torch")
DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


def _rand_seq(rng, length):
    return "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=length)])


def _sort_tss_hits(h):
    if len(h) == 0:
        return h
    o = np.lexsort((h["score"], h["pos"], h["ms"], h["rid"]))
    return h[o]


@pytest.mark.parametrize("dev", DEVICES)
def test_scan_tss_exact_parity_headers_skips_hits_and_softmask(tmp_path, dev):
    rng = np.random.default_rng(123)
    motifs = tm.motif_names()[:40]
    # Build varied FASTA exercising every C skip rule, varying lengths, pos_N parsing, and lowercase bases
    fa = tmp_path / "tss.fa.gz"
    lines = []
    for i in range(60):
        L = int(rng.integers(60, 140))
        s = _rand_seq(rng, L)
        if i % 7 == 0:
            s = s[:10].lower() + s[10:]          # lowercase bases (kept if softmask=False, skipped if True)
        p = int(rng.integers(15, L - 15))
        lines.append(f">read{i}_pos_999_pos_{p}  \n{s[:40]}\n{s[40:]}\n")
    # Edge/skip cases: empty, no pos, tss outside read, N base
    lines.append(">empty_pos_5\n\n")
    lines.append(">nopos_header\n" + _rand_seq(rng, 80) + "\n")
    lines.append(">outside_pos_99\n" + _rand_seq(rng, 50) + "\n")
    lines.append(">hasN_pos_20\n" + _rand_seq(rng, 30) + "N" + _rand_seq(rng, 30) + "\n")
    with gzip.open(fa, "wt") as fh:
        fh.writelines(lines)

    for softmask in (False, True):
        tm.set_soft_mask(softmask)
        try:
            for posbase in (0, 1):
                for hits in (False, True):
                    c_res = tm.scan_tss(str(fa), posbase, motifs=motifs, frac=0.75,
                                        window=40, threads=2, hits=hits, gpu=False)
                    g_res = tm.scan_tss(str(fa), posbase, motifs=motifs, frac=0.75,
                                        window=40, threads=2, hits=hits, gpu=dev)

                    np.testing.assert_array_equal(g_res["positions"], c_res["positions"])
                    assert g_res["rows"] == c_res["rows"]
                    np.testing.assert_array_equal(g_res["raw"], c_res["raw"])
                    np.testing.assert_array_equal(g_res["potential"], c_res["potential"])
                    np.testing.assert_allclose(g_res["site"], c_res["site"], rtol=0, atol=1e-12, equal_nan=True)
                    np.testing.assert_allclose(g_res["row"], c_res["row"], rtol=0, atol=1e-12, equal_nan=True)
                    np.testing.assert_allclose(g_res["total"], c_res["total"], rtol=0, atol=1e-12, equal_nan=True)
                    np.testing.assert_array_equal(g_res["motifs"]["hits_plus"], c_res["motifs"]["hits_plus"])
                    np.testing.assert_array_equal(g_res["motifs"]["hits_minus"], c_res["motifs"]["hits_minus"])
                    np.testing.assert_allclose(g_res["motifs"]["cutoff"], c_res["motifs"]["cutoff"], rtol=0, atol=1e-12)
                    for k in ("reads_total", "reads_kept", "skipped_empty", "skipped_no_pos",
                              "skipped_too_long", "skipped_tss_outside_read", "skipped_non_ACGT",
                              "first_position", "last_position", "motifs"):
                        assert g_res["summary"][k] == c_res["summary"][k], f"summary mismatch on {k}"
                    if hits:
                        assert g_res["reads"]["name"] == c_res["reads"]["name"]
                        np.testing.assert_array_equal(g_res["reads"]["rid"], c_res["reads"]["rid"])
                        np.testing.assert_array_equal(g_res["reads"]["length"], c_res["reads"]["length"])
                        np.testing.assert_array_equal(g_res["reads"]["tss0"], c_res["reads"]["tss0"])
                        ch = _sort_tss_hits(c_res["hits"])
                        gh = _sort_tss_hits(g_res["hits"])
                        assert len(gh) == len(ch)
                        np.testing.assert_array_equal(gh["rid"], ch["rid"])
                        np.testing.assert_array_equal(gh["ms"], ch["ms"])
                        np.testing.assert_array_equal(gh["pos"], ch["pos"])
                        np.testing.assert_allclose(gh["score"], ch["score"], rtol=0, atol=1e-5)
        finally:
            tm.set_soft_mask(False)


@pytest.mark.parametrize("dev", DEVICES)
def test_scan_tss_boundary_consensus_and_per_motif_cutoffs(tmp_path, dev):
    # Plant exact consensus sites so frac=1.0 tests the exact >= cutoff - 1e-9 boundary!
    mnames = tm.motif_names()[:12]
    rng = np.random.default_rng(7)
    fa = tmp_path / "cons.fa"
    with open(fa, "w") as fh:
        for i, nm in enumerate(mnames):
            mat = tm.motif_db_matrix(nm)
            cons = "".join("ACGT"[int(b)] for b in np.argmax(mat, axis=0))
            seq = _rand_seq(rng, 25) + cons + _rand_seq(rng, 25)
            fh.write(f">c{i}\n{seq}\n")
    fc = {mnames[0]: 0.9, mnames[1]: 1.0}
    sc = {mnames[2]: 0.0}
    c_res = tm.scan_tss(str(fa), 0, motifs=mnames, frac=1.0, frac_cutoffs=fc, score_cutoffs=sc,
                        pos=25, hits=True, threads=2, gpu=False)
    g_res = tm.scan_tss(str(fa), 0, motifs=mnames, frac=1.0, frac_cutoffs=fc, score_cutoffs=sc,
                        pos=25, hits=True, threads=2, gpu=dev)
    np.testing.assert_array_equal(g_res["raw"], c_res["raw"])
    assert g_res["raw"].sum() >= len(mnames)
    ch, gh = _sort_tss_hits(c_res["hits"]), _sort_tss_hits(g_res["hits"])
    np.testing.assert_array_equal(gh["rid"], ch["rid"])
    np.testing.assert_array_equal(gh["ms"], ch["ms"])
    np.testing.assert_array_equal(gh["pos"], ch["pos"])


@pytest.mark.parametrize("dev", DEVICES)
def test_scan_genome_exact_parity_tiles_N_softmask_and_regions(tmp_path, dev):
    rng = np.random.default_rng(2026)
    motifs = tm.motif_names()[:60]
    # Include N tracts, lowercase repeats, IUPAC codes, and multi-chromosomes
    fa = tmp_path / "genome.fa"
    s1 = _rand_seq(rng, 120) + "NNNNN" + _rand_seq(rng, 90).lower() + "R" + _rand_seq(rng, 140)
    s2 = _rand_seq(rng, 80) + "acgtacgt" + _rand_seq(rng, 110)
    s3 = _rand_seq(rng, 60)
    fa.write_text(f">chr1 desc here\n{s1}\n>chr2\n{s2}\n>chr3\n{s3}\n")

    reg = tmp_path / "peaks.narrowPeak"
    reg.write_text("chr1\t20\t220\tp1\t0\t.\t1\t1\t1\t100\nchr2\t10\t180\tp2\t0\t.\t1\t1\t1\t80\nchrX\t0\t50\tp3\t0\t.\t1\t1\t1\t25\n")
    exc = tmp_path / "exc.bed"
    exc.write_text("chr1\t100\t150\nchr2\t50\t70\n")

    for softmask in (False, True):
        tm.set_soft_mask(softmask)
        try:
            # Small tile=35 forces tile seams across hits
            for kw in (
                dict(tile=35, frac=0.78),
                dict(tile=40, frac=0.78, regions=str(reg), pad=5),
                dict(tile=40, frac=0.78, regions=str(reg), exclude=str(exc), summit=40),
                dict(tile=40, frac=0.78, exclude=str(exc)),
                dict(tile=40, frac=0.78, regions={"chr1": (np.array([10, 180]), np.array([130, 340]))}),
            ):
                c_res = tm.scan_genome(str(fa), motifs=motifs, threads=2, sort=True, gpu=False, **kw)
                g_res = tm.scan_genome(str(fa), motifs=motifs, threads=2, sort=True, gpu=dev, **kw)
                assert g_res["chroms"] == c_res["chroms"]
                assert len(g_res["hits"]) == len(c_res["hits"])
                for field in ("chrom", "start", "motif", "strand"):
                    np.testing.assert_array_equal(g_res["hits"][field], c_res["hits"][field])
                np.testing.assert_allclose(g_res["hits"]["score"], c_res["hits"]["score"], rtol=0, atol=1e-5)
                for k in ("records", "bases", "acgt_bases_scanned", "tiles", "hits"):
                    assert g_res["summary"][k] == c_res["summary"][k], f"summary mismatch on {k}"
        finally:
            tm.set_soft_mask(False)


@pytest.mark.parametrize("dev", DEVICES)
def test_scan_genome_plain_seq_and_registered_motifs(tmp_path, dev):
    rng = np.random.default_rng(99)
    seqf = tmp_path / "reads.seq"
    # Plain one-sequence-per-line file with blank lines (seqio mode 2)
    seqf.write_text("\n" + _rand_seq(rng, 100) + "\n\n" + _rand_seq(rng, 95) + "\n")
    custom = np.array([
        [90, 2, 2, 2, 90, 2, 2, 2],
        [4, 90, 2, 2, 4, 90, 2, 2],
        [3, 4, 90, 2, 3, 4, 90, 2],
        [3, 4, 6, 94, 3, 4, 6, 94],
    ], dtype=float)
    try:
        idx = tm.register_motifs([("custom_acgt", custom)])
        sel = list(range(10)) + idx
        c_res = tm.scan_genome(str(seqf), motifs=sel, frac=0.75, threads=2, gpu=False)
        g_res = tm.scan_genome(str(seqf), motifs=sel, frac=0.75, threads=2, gpu=dev)
        assert g_res["chroms"] == c_res["chroms"]
        assert len(g_res["hits"]) == len(c_res["hits"])
        for field in ("chrom", "start", "motif", "strand"):
            np.testing.assert_array_equal(g_res["hits"][field], c_res["hits"][field])
    finally:
        tm.clear_motifs()


@pytest.mark.parametrize("dev", DEVICES)
def test_known_motifs_exact_parity(tmp_path, dev):
    rng = np.random.default_rng(55)
    motifs = tm.motif_names()[:50]
    m0 = tm.motif_db_matrix(motifs[0])
    cons = "".join("ACGT"[int(b)] for b in np.argmax(m0, axis=0))
    sig = tmp_path / "sig.fa"
    bg = tmp_path / "bg.fa"
    with open(sig, "w") as fs, open(bg, "w") as fb:
        for i in range(150):
            s = _rand_seq(rng, 40) + (cons if i < 60 else _rand_seq(rng, len(cons))) + _rand_seq(rng, 40)
            fs.write(f">s{i}\n{s}\n")
            fb.write(f">b{i}\n{_rand_seq(rng, len(s))}\n")
    c_km = tm.known_motifs(str(sig), str(bg), motifs=motifs, frac=0.85, threads=2, gpu=False)
    g_km = tm.known_motifs(str(sig), str(bg), motifs=motifs, frac=0.85, threads=2, gpu=dev)
    assert list(g_km["table"]["name"]) == list(c_km["table"]["name"])
    np.testing.assert_array_equal(g_km["table"]["signal"], c_km["table"]["signal"])
    np.testing.assert_array_equal(g_km["table"]["background"], c_km["table"]["background"])
    np.testing.assert_allclose(g_km["table"]["z"], c_km["table"]["z"], rtol=0, atol=1e-12)
    assert g_km["summary"] == c_km["summary"]


def test_gpu_auto_and_invalid_args(tmp_path):
    fa = tmp_path / "tiny.fa"
    fa.write_text(">r0\n" + "ACGT" * 20 + "\n")
    res = tm.scan_genome(str(fa), motifs=tm.motif_names()[:5], gpu="auto")
    assert "hits" in res
    with pytest.raises(ValueError):
        tm.scan_genome(str(fa), motifs=tm.motif_names()[:5], gpu=123)


def test_gpu_nonfragile_fallback_vs_exit(tmp_path, monkeypatch):
    """gpu=True must probe non-fragilely, fall back to C with a warning on modest tasks,
    and raise a clear RuntimeError when the estimated workload would be extremely slow on CPU."""
    from tss_motif import gpu_scan as gs

    fa = tmp_path / "small.fa"
    fa.write_text(">r0_pos_20\n" + ("ACGT" * 20) + "\n")
    motifs = tm.motif_names()[:10]
    c_gen = tm.scan_genome(str(fa), motifs=motifs, gpu=False)
    c_tss = tm.scan_tss(str(fa), 0, motifs=motifs, gpu=False)

    # 1) Simulate unavailable / broken GPU probe on a small workload -> warns & runs cleanly on C
    monkeypatch.setattr(gs, "_probe_torch_device", lambda _torch, _dev: (False, "simulated driver error"))
    with pytest.warns(UserWarning, match="falling back to C CPU scanner"):
        g_gen = tm.scan_genome(str(fa), motifs=motifs, gpu=True)
    np.testing.assert_array_equal(g_gen["hits"], c_gen["hits"])

    with pytest.warns(UserWarning, match="falling back to C CPU scanner"):
        g_tss = tm.scan_tss(str(fa), 0, motifs=motifs, gpu=True)
    np.testing.assert_array_equal(g_tss["raw"], c_tss["raw"])

    # 2) Simulate unavailable GPU on an extremely large workload -> clean RuntimeError (no CPU stall)
    with pytest.raises(RuntimeError, match="very slow on CPU"):
        gs.resolve_gpu_device(True, est_motif_bases=gs.CPU_FALLBACK_MAX_MOTIF_BASES + 1)

    # 3) gpu='auto' still falls back silently to C even on a huge workload
    assert gs.resolve_gpu_device("auto", est_motif_bases=gs.CPU_FALLBACK_MAX_MOTIF_BASES * 10) is None

    # 4) Explicit device string (e.g. 'cuda:0') fails strictly on broken probe
    with pytest.raises(RuntimeError, match="failed readiness check"):
        gs.resolve_gpu_device("cuda:0", est_motif_bases=100)


def test_gpu_midscan_oom_fallback_on_small_task(tmp_path, monkeypatch):
    """A mid-scan RuntimeError/OOM under gpu=True falls back cleanly to C on modest workloads."""
    from tss_motif import gpu_scan as gs

    fa = tmp_path / "small.fa"
    fa.write_text(">r0\n" + ("ACGT" * 20) + "\n")
    motifs = tm.motif_names()[:5]
    c_gen = tm.scan_genome(str(fa), motifs=motifs, gpu=False)

    monkeypatch.setattr(gs, "resolve_gpu_device", lambda gpu, est_motif_bases=None: torch.device("cpu"))
    def _boom(*args, **kwargs):
        raise RuntimeError("CUDA out of memory")
    monkeypatch.setattr(gs, "scan_genome_gpu", _boom)

    with pytest.warns(UserWarning, match="falling back to C CPU scanner"):
        g_gen = tm.scan_genome(str(fa), motifs=motifs, gpu=True)
    np.testing.assert_array_equal(g_gen["hits"], c_gen["hits"])


def test_version_1_11_0_consistent():
    import pathlib, re
    root = pathlib.Path(tm.__file__).resolve().parent.parent
    m = re.search(r'^version\s*=\s*"([^"]+)"', (root / "pyproject.toml").read_text(), re.M)
    assert m and m.group(1) == "1.11.0"
    assert tm.__version__ == "1.11.0"
    assert "Version 1.11.0." in (root / "README.md").read_text()

