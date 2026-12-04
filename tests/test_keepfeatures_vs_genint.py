"""keep_features feature detection == genint-PWM -keepfeatures (fixed threshold, so deterministic).
usage: python test_keepfeatures_vs_genint.py GENINT background.pfm reads.seq pvalue pfm1 [pfm2 ...]
(genint from github.com/jutaipal/genint, newmain: gcc -O2 -fopenmp -o genint genint.c -lm). Reads with non-ACGT
bases are skipped (genint reads N as A). Also checks: kept bases unchanged, no new match in the output."""
import os
import subprocess
import sys
import tempfile

import numpy as np

import tss_motif as tm

genint, bgpfm, reads, pv = sys.argv[1:5]
pfms = sys.argv[5:]
d = tempfile.mkdtemp()
lst = os.path.join(d, "list.txt")
open(lst, "w").write("".join("%s\t1\n" % p for p in pfms))
seqs = [s for s in tm.read_sequences(reads) if set(s) <= set("ACGT")]
open(os.path.join(d, "r.seq"), "w").write("".join(s + "\n" for s in seqs))
out = subprocess.run([genint, bgpfm, lst, str(len(seqs)), pv, "-file", os.path.join(d, "r.seq"), "-keepfeatures",
                      "-threshold", "-nofilter"], capture_output=True, text=True).stdout
gfeat = []
for line in out.splitlines():
    f = line.split("\t")
    if len(f) >= 3 and set(f[0]) <= set("ACGT") and len(f[0]) == len(seqs[0]):
        fs = [] if f[2] == "No features" else [(pfms.index(f[k]), int(f[k + 1][:-1]), "FR".index(f[k + 1][-1]))
                                               for k in range(2, len(f) - 1, 2) if f[k] in pfms]
        gfeat.append(fs)
mats = [tm.read_pfm(p) for p in pfms]
r = tm.keep_features(seqs, mats, pvalue=float(pv), threshold="fixed", background=bgpfm, rescan=True)
bad = 0
same = len(gfeat) == len(seqs) and all(sorted(a) == sorted(b) for a, b in zip(gfeat, r["features"]))
nf = sum(len(x) for x in gfeat)
print("reads %d, genint features %d, keep_features %d: identical %s" % (len(seqs), nf, sum(len(x) for x in r["features"]), same))
bad += not same
kept_ok = all(all(o[i] == s[i] for i in range(len(s)) if k[i]) for s, o, k in zip(seqs, r["sequences"], r["kept"]))
print("kept bases unchanged:", kept_ok)
bad += not kept_ok
# no new match in output (fixed threshold): rerun detection on the output, features must equal the kept ones
r2 = tm.keep_features(r["sequences"], mats, pvalue=float(pv), threshold="fixed", background=bgpfm, rescan=False)
lim = r["limit_reached"]
nonew = all(sorted(a) == sorted(b) for a, b, l in zip(r["features"], r2["features"], lim) if not l)
print("no new match in output (reads within attempt limit, %d at limit):" % lim.sum(), nonew)
bad += not nonew
print("ALL OK" if bad == 0 else "%d FAILED" % bad)
