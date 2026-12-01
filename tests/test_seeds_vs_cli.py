"""Compare find_seeds() with the localmax-motif program (every printed field).
usage: python test_seeds_vs_cli.py LOCALMAX_BINARY BACKGROUND SIGNAL MIN_K MAX_K THRESHOLD CUTOFF [legacy]"""
import subprocess, sys, math
import tss_motif as tm
cli, bg, sig, mink, maxk, thr, cut = sys.argv[1:8]
legacy = len(sys.argv) > 8
out = subprocess.run([cli, bg, sig, mink, maxk, thr, cut], capture_output=True, text=True).stdout
ref = []
for l in out.splitlines():
    if "Localmax" not in l or "gap position" in l: continue
    f = l.split("\t")
    ref.append((f[0], int(f[1]), int(f[2]), int(f[3]), int(f[4]), f[6], f[7], f[8], f[9]))
r = tm.find_seeds(sig, bg, int(mink), int(maxk), float(thr), float(cut), non_acgt="skip", sort=None,
                  _legacy_scale=legacy)["seeds"]
fmt = lambda x, d: "NA" if isinstance(x, float) and math.isnan(x) else "%.*f" % (d, x)
mine = [(r["kmer"][i], int(r["gap_position"][i]), int(r["gap_length"][i]), int(r["background"][i]), int(r["signal"][i]),
         fmt(r["shift_ratio"][i], 3), fmt(r["ic"][i], 3), fmt(r["avg_var"][i], 2) + "%", fmt(r["exp_var"][i], 2) + "%")
        for i in range(len(r["kmer"]))]
print("CLI %d local maxima, find_seeds %d" % (len(ref), len(mine)))
same = ref == mine
if not same:
    a, b = set(ref), set(mine)
    print("only CLI:", sorted(a - b)[:10]); print("only find_seeds:", sorted(b - a)[:10])
    if a == b: print("same set, different order")
print("PASS: identical (all fields, same order)" if same else "FAIL")
sys.exit(0 if same else 1)
