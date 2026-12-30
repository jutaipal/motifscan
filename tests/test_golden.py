"""Golden test: verifies that default autoseed recovers both planted motifs (ETS + AP-1)
as gold-tier hits, keeps spurious non-planted silver discoveries bounded (<= 1), and matches
the locked golden.json snapshot.

After an INTENDED change, regenerate golden.json and commit it with the reason in CHANGES.md:
    cd tests && UPDATE_GOLDEN=1 python -m pytest -q test_golden.py
"""
import json
import os
import random
from pathlib import Path

import pytest

import tss_motif as tm

GOLDEN = Path(__file__).with_name("golden.json")
PLANTED_GOLD = {"ACCGGAAGT", "TGAGTCA"}  # ETS (fwd) and AP-1 (rc of TGACTCA)


def _reads(d):
    """5,000 random 60-bp reads; in the signal 25 % carry an ETS site and 15 % an AP-1 site"""
    rnd = random.Random(7)
    sig, bg = [], []
    for _ in range(5000):
        s = "".join(rnd.choice("ACGT") for _ in range(60))
        u = rnd.random()
        site = "ACCGGAAGT" if u < 0.25 else "TGACTCA" if u < 0.40 else ""
        if site:
            p = rnd.randrange(0, 60 - len(site))
            s = s[:p] + site + s[p + len(site):]
        sig.append(s)
        bg.append("".join(rnd.choice("ACGT") for _ in range(60)))
    (d / "sig.seq").write_text("\n".join(sig) + "\n")
    (d / "bg.seq").write_text("\n".join(bg) + "\n")
    return str(d / "sig.seq"), str(d / "bg.seq")


def test_default_autoseed_output_is_unchanged(tmp_path):
    result = tm.autoseed(*_reads(tmp_path), svg=False)
    got = [{"seed": m["original_seed"], "refined": m["refined_seed"], "tier": m["tier"],
            "label": m["label"], "fold": float(m["fold"]), "counts": m["counts"].tolist()}
           for m in result["motifs"]]

    # 1. Scientific invariants: both planted motifs recovered as gold, spurious discoveries bounded
    gold_seeds = {m["seed"] for m in got if m["tier"] == "gold"}
    assert PLANTED_GOLD.issubset(gold_seeds), f"Missing planted gold motifs: {PLANTED_GOLD - gold_seeds}"
    for m in got:
        if m["seed"] in PLANTED_GOLD:
            assert m["refined"] == m["seed"], f"Planted motif drifted during refinement: {m}"
            assert m["fold"] > 3.0, f"Planted motif fold too low: {m['seed']} ({m['fold']})"
    spurious = [m for m in got if m["seed"] not in PLANTED_GOLD]
    assert len(spurious) <= 1, f"Too many spurious non-planted discoveries ({len(spurious)}): {[m['seed'] for m in spurious]}"

    # 2. Exact regression snapshot check (gold + bounded silver)
    if os.environ.get("UPDATE_GOLDEN"):
        GOLDEN.write_text(json.dumps(got, indent=1) + "\n")
    want = json.loads(GOLDEN.read_text())
    assert [(m["seed"], m["refined"], m["tier"], m["label"]) for m in got] == \
           [(m["seed"], m["refined"], m["tier"], m["label"]) for m in want]
    for g, w in zip(got, want):          # floats: allow only platform rounding
        assert g["fold"] == pytest.approx(w["fold"], rel=1e-6), g["seed"]
        for row_g, row_w in zip(g["counts"], w["counts"]):
            assert row_g == pytest.approx(row_w, rel=1e-6, abs=1e-6), g["seed"]
