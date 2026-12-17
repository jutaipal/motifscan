"""Regression checks for the five fixes of 2026-12 (registry, best_motif database, gzip in known_motifs,
registered motif names, 0/0 fold). Self-contained: writes its own small files.
usage: python test_fixes_2026_12.py WORKDIR"""
import gzip
import os
import random
import sys

import numpy as np
import tss_motif as tm
from tss_motif.known import _table

wd = sys.argv[1]
os.makedirs(wd, exist_ok=True)
ok_all = True


def check(name, ok):
    global ok_all
    ok_all &= bool(ok)
    print("%-66s %s" % (name, "PASS" if ok else "FAIL"))


r = random.Random(3)
seq = "".join(r.choice("ACGT") for _ in range(20000))
with open(wd + "/g.fa", "w") as f:
    f.write(">chr1\n" + seq + "\n")
reads = ["".join(r.choice("ACGT") for _ in range(40)) for _ in range(3000)]
for nm in ("sig", "bg"):
    with open(wd + "/%s.seq" % nm, "w") as f:
        f.write("\n".join(reads) + "\n")
    with gzip.open(wd + "/%s.seq.gz" % nm, "wt") as f:
        f.write("\n".join(reads) + "\n")
    with gzip.open(wd + "/%s.fa.gz" % nm, "wt") as f:
        f.write("".join(">r%d\n%s\n" % (i, s) for i, s in enumerate(reads)))

mine = tm.motif_db_matrix(5) * 100
ndb = len(tm.motif_names())

# 1. internal helpers no longer wipe the user's registration
idx = tm.register_motifs([("mine", mine)])
tm.column_difference(tm.motif_db_matrix(1) * 100, tm.motif_db_matrix(2) * 100)
tm.align_offset(tm.motif_db_matrix(1) * 100, tm.motif_db_matrix(2) * 100)
tm.known_motifs(wd + "/sig.seq", wd + "/bg.seq", motifs=[("own", tm.motif_db_matrix(3) * 100)], threads=2)
check("registration survives column_difference/align_offset/known_motifs",
      len(tm.motif_database()) == ndb + 1 and tm.motif_database()[idx[0]][0] == "mine")
h1 = tm.scan_genome(wd + "/g.fa", motifs=idx, frac=0.7)["hits"]
check("scan_genome with the user's index still works", len(h1) > 0)
tm.clear_motifs()
check("with nothing registered, helpers leave nothing registered",
      tm.column_difference(tm.motif_db_matrix(1) * 100, tm.motif_db_matrix(2) * 100) is not None
      and len(tm.motif_database()) == ndb)

# 2. best_motif "all" / "bestmotif" search the inlined database only
tm.register_motifs([("mine", mine)])
for db in ("all", "bestmotif"):
    res = tm.best_motif(mine, align=False, contamination=False, database=db)
    check("best_motif(database=%r) ignores registered matrices" % db, all(n != "mine" for n, _ in res["top"]))
res = tm.best_motif(mine, align=False, contamination=False, database=["mine"])
check("best_motif(database=['mine']) can still name a registered matrix", res["best"] == "mine")

# 4. registered motifs selectable by name, with per-motif cutoffs
h2 = tm.scan_genome(wd + "/g.fa", motifs=["mine"], frac=0.7)["hits"]
check("registered motif selected by name == by index", np.array_equal(h1, h2))
h3 = tm.scan_genome(wd + "/g.fa", motifs=["mine"], frac=0.7, frac_cutoffs={"mine": 0.95})["hits"]
check("frac_cutoffs for a registered motif applied", len(h3) < len(h2))
tm.clear_motifs()

# 3. known_motifs reads gzipped plain reads and gzipped FASTA
k0 = tm.known_motifs(wd + "/sig.seq", wd + "/bg.seq", motifs=list(range(20)), threads=2)
for ext in ("seq.gz", "fa.gz"):
    k = tm.known_motifs(wd + "/sig." + ext, wd + "/bg." + ext, motifs=list(range(20)), threads=2)
    check("known_motifs on .%s == plain file" % ext,
          k["summary"]["signal_hits"] == k0["summary"]["signal_hits"]
          and np.array_equal(k["table"]["signal"], k0["table"]["signal"]))

# 5. fold for 0 signal / 0 background is nan, not inf
t = _table(["a", "b", "c"], [5, 5, 5], np.array([0, 3, 4]), np.array([0, 0, 2]), 1000, 1000, .85, None, 0.0,
           None, None)["table"]
d = {n: f for n, f in zip(t["name"], t["fold"])}
check("fold 0/0 = nan, 3/0 = inf, 4/2 = 2", np.isnan(d["a"]) and np.isinf(d["b"]) and d["c"] == 2)
t = _table(["a", "b"], [5, 5], np.array([0, 3]), np.array([0, 0]), 1000, 1000, .85, None, 1.0, None, None)["table"]
check("min_fold=1 drops the 0/0 motif, keeps 3/0", list(t["name"]) == ["b"])

print("ALL OK" if ok_all else "SOME FAILED")
sys.exit(0 if ok_all else 1)
