"""Self-tests (no programs needed): tiling of long sequences, lookahead, reproducibility, bridge sampling.
usage: python test_motifs.py BACKGROUND SIGNAL   (one-sequence-per-line or FASTA files of short reads)"""
import os, sys, tempfile
import numpy as np
import tss_motif as tm
from tss_motif.generate import _bridge
bg, sig = sys.argv[1:3]
seeds = ["CACGTG", "GGAAnTTCC", "TGACTCA", "NNCCGGAAGTNN"]
d = tempfile.mkdtemp()
def joined(path, out):      # reads joined by N into 3 long chromosomes: same sites, tiles of 30 kb
    L = tm.read_sequences(path); n = len(L) // 3
    with open(out, "w") as f:
        for c in range(3): f.write(">c%d\n%s\n" % (c, "N".join(L[c * n:(c + 1) * n] if c < 2 else L[2 * n:])))
    return out
lb, ls = joined(bg, os.path.join(d, "b.fa")), joined(sig, os.path.join(d, "s.fa"))
a = tm.build_motifs(sig, bg, seeds, 1, non_acgt="skip", threads=2)["motifs"]
b = tm.build_motifs(ls, lb, seeds, 1, non_acgt="split", threads=2)["motifs"]
ok1 = all(np.array_equal(x["signal_counts"], y["signal_counts"]) and x["matched_signal"] == y["matched_signal"]
          and abs(x["lambda"] - y["lambda"]) < 1e-12 for x, y in zip(a, b))
print("reads vs long chromosomes (tiling):", ok1)
tm._lib.tss_set_lookahead(0)
c = tm.build_motifs(sig, bg, seeds, 1, non_acgt="skip", threads=2)["motifs"]
tm._lib.tss_set_lookahead(1)
ok2 = all(np.array_equal(x["signal_counts"], y["signal_counts"]) and np.array_equal(x["background_counts"], y["background_counts"])
          for x, y in zip(a, c))
print("lookahead on vs off:", ok2)
rng = np.random.default_rng(0)
pi = np.array([.3, .2, .2, .3]); T = np.array([[.1, .2, .3, .4], [.4, .3, .2, .1], [.25] * 4, [.5, .1, .1, .3]])
fx = np.full((200000, 8), 4, np.uint8); fx[:, 5] = 2
g = _bridge(rng, 8, fx, pi, T)
p = pi.copy()
for _ in range(4): p = p @ T
post = p * T[:, 2]; post /= post.sum()
emp = np.bincount(g[:, 4], minlength=4) / len(g)
ok3 = bool((g[:, 5] == 2).all() and np.abs(emp - post).max() < 0.005)
print("bridge sampling posterior:", ok3, np.round(post, 3), np.round(emp, 3))
M = tm.fit_generative_model(sig, [x["counts"] for x in a], markov_order=2, max_sequences=5000, null_sequences=2000)
g1 = tm.generate_sequences(M, 500, seed=7)["sequences"]; g2 = tm.generate_sequences(M, 500, seed=7)["sequences"]
ok4 = g1 == g2
print("seeded generation reproducible:", ok4)
ok = ok1 and ok2 and ok3 and ok4
print("ALL OK" if ok else "FAILED")
sys.exit(not ok)
