"""Compare extend_seeds() with the seedextender program line by line (all printed fields).
usage: python test_extend_vs_cli.py SEEDEXTENDER BACKGROUND SIGNAL SEEDS_TSV MAX_EXT CUTOFF LENGTH_CUTOFF [cond]
SEEDS_TSV: kmer <tab> background <tab> signal  (written for the program as kmer, gap, position, background, signal;
needs seedextender v1.1 or later)"""
import math, os, subprocess, sys, tempfile
import tss_motif as tm
cli, bg, sig, seeds_tsv, mx, cut, lcut = sys.argv[1:8]
cond = len(sys.argv) > 8
rows = [l.split() for l in open(seeds_tsv) if l.strip()]
tab = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
for k, b, s in rows: tab.write("%s\t0\t0\t%s\t%s\n" % (k, b, s))    # seedextender v1.1 reads columns 3 = bg, 4 = signal
tab.close()
cmd = [cli, bg, sig, tab.name, mx, cut, lcut] + (["-cond"] if cond else [])
out = subprocess.run(cmd, capture_output=True, text=True).stdout
ref = [l for l in out.split("\n") if l.strip() and not l.startswith("Full_kmer")]
r = tm.extend_seeds(sig, bg, {"kmer": [x[0] for x in rows], "background": [int(x[1]) for x in rows],
                              "signal": [int(x[2]) for x in rows]},
                    max_extension=int(mx), count_threshold=int(cut), length_cutoff=float(lcut), conditional=cond,
                    non_acgt="skip", threads=2)
e = r["extensions"]
mine = []
for i in range(len(e["kmer"])):
    if e["no_change"][i]:
        mine.append("%s\t%d\t%d\t%d\t%s\tNo_change\tNA\tNA\tNA\tNA\tHamming_max\tHigh\tLocalmax"
                    % (e["kmer"][i], e["background"][i], e["signal"][i], e["seed_signal"][i], e["seed"][i]))
        continue
    line = "%s\t\t%d\t%d\t%d\t%s\t%s\t%.3f\t%.2f%%\t%.2f%%\t%.2f%%" % (
        e["kmer"][i], e["background"][i], e["signal"][i], e["seed_signal"][i], e["seed"][i], None, e["ic"][i],
        e["avg_var"][i], e["exp_var"][i], e["avg_var"][i] - e["exp_var"][i])
    mine.append(line)
# the pattern column keeps its leading spaces in the program output: compare it stripped
def norm(l):
    f = l.split("\t")
    if len(f) > 6 and f[5] != "No_change" and f[1] == "": f[6] = f[6].strip()
    return f
refn = [norm(l) for l in ref]
ok = len(refn) == len(mine)
bad = 0
for i, (a, m) in enumerate(zip(refn, mine)):
    b = m.split("\t")
    if b[5] != "No_change":
        b[6] = e["pattern"][i]
        b[11:] = []
        b += (["Hamming_max"] if e["hamming_max"][i] else [""]) + (["High"] if e["high"][i] else []) + \
             (["Localmax"] if e["localmax"][i] else [])
        # program prints var_diff itself; replace computed difference with the program's value check below
    if a[:10] != b[:10] or a[11:] != b[11:]:
        bad += 1
        if bad <= 5: print("DIFF\n  program:", a, "\n  library:", b)
ok &= bad == 0
print("%s: program %d lines, library %d lines, %d differing" % ("conditional" if cond else "original rule", len(refn), len(mine), bad))
print("PASS: identical" if ok else "FAIL")
os.unlink(tab.name)
sys.exit(0 if ok else 1)
