"""Compare motif_similarity with the motifsimilarity program on random count matrices (as printed, %g).
usage: python test_similarity_vs_cli.py MOTIFSIMILARITY [N]"""
import os, subprocess, sys, tempfile
import numpy as np
import tss_motif as tm
cli = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 30
rng = np.random.default_rng(1)
d = tempfile.mkdtemp()
fa, fb = os.path.join(d, "a.pfm"), os.path.join(d, "b.pfm")
bad = 0
for t in range(n):
    mats = [rng.integers(0, 1000, (4, int(w))) for w in rng.integers(4, 16, 2)]
    if t % 5 == 0: mats[1] = mats[0][::-1, ::-1] + rng.integers(0, 50, mats[0].shape)   # near reverse complement
    for f, m in ((fa, mats[0]), (fb, mats[1])):
        open(f, "w").write("\n".join("\t".join(str(v) for v in r) for r in m) + "\n")
    if t % 2 == 0:
        args, kw = ["gapped", "6"], dict(gapped=6)
    else:
        k1, k2 = int(rng.integers(3, 7)), int(rng.integers(3, 8))
        args, kw = [str(k1), str(k2)], dict(kmer_length=k1, second_length=k2, gapped=None)
    out = subprocess.run([cli, fa, fb] + args, capture_output=True, text=True).stdout
    ref = [l.split("\t")[1] for l in out.splitlines() if "\t" in l and "mer)" in l]
    r = tm.motif_similarity(mats[0], mats[1], fix_zero_columns=False, **kw)
    mine = ["%g" % r["first"], "%g" % r["second"]] + (["%g" % r["gapped"]] if r["gapped"] is not None else [])
    bad += ref != mine
    if ref != mine: print(args, ref, mine)
print("ALL IDENTICAL (%d pairs)" % n if bad == 0 else "%d DIFFERENT" % bad)
sys.exit(bad != 0)
