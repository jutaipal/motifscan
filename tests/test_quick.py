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
    assert len(names) == len(widths) == 1260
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
