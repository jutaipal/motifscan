"""Check count_kmers() against a brute-force NumPy count: gapped/ungapped, strands, split/skip, tiles, threads.
usage: python test_kmers.py WORKDIR"""
import os, sys, random
import numpy as np
import tss_motif as tm

wd = sys.argv[1]; os.makedirs(wd, exist_ok=True)
rnd = random.Random(12)
recs = []
s = list("".join(rnd.choice("ACGT") for _ in range(60000)))
for a in (0, 500, 20000, 59990):
    for i in range(a, min(a + rnd.randint(1, 900), len(s))): s[i] = "N"
for i in rnd.sample(range(len(s)), 150): s[i] = rnd.choice("RYKMSWN")
s = "".join(s); recs.append(("chrA", s[:30000] + s[30000:35000].lower() + s[35000:]))
for L in (1, 2, 5, 31, 32, 33, 40, 64, 65, 97, 150, 150, 1000):          # read-like records, all ACGT
    recs.append(("read%d" % L, "".join(rnd.choice("ACGT") for _ in range(L))))
recs.append(("readN", "ACGTACGTNACGTACGTACGT")); recs.append(("allN", "N" * 50)); recs.append(("empty", ""))
fa = os.path.join(wd, "k.fa")
with open(fa, "w") as f:
    for h, q in recs:
        f.write(">%s\n" % h)
        for j in range(0, len(q), 61): f.write(q[j:j + 61] + "\n")

enc = np.full(256, -1, np.int64)
for i, c in enumerate("ACGT"): enc[ord(c)] = i
def brute(k, gp, gl, strands, skip):
    cnt = np.zeros(4 ** k, np.uint64); span = k + gl
    keep = [j for j in range(span) if not (gl and gp <= j < gp + gl)]
    for h, q in recs:
        x = enc[np.frombuffer(q.upper().encode(), np.uint8)] if q else np.zeros(0, np.int64)
        if skip and (x < 0).any(): continue
        seqs = [x] + ([np.where(x >= 0, 3 - x, -1)[::-1]] if strands == 2 else [])
        for y in seqs:
            ok = np.concatenate([[0], (y >= 0).astype(np.int8), [0]])
            for a, b in zip(np.where(np.diff(ok) == 1)[0], np.where(np.diff(ok) == -1)[0]):
                r = y[a:b]; n = len(r) - span + 1
                if n <= 0: continue
                code = np.zeros(n, np.int64)
                for j in keep: code = code * 4 + r[j:j + n]
                np.add.at(cnt, code, 1)
    return cnt

configs = [(1, 0, 0), (2, 0, 0), (4, 0, 0), (6, 0, 0), (8, 0, 0), (10, 0, 0), (12, 0, 0), (2, 1, 1), (4, 2, 1),
           (5, 2, 3), (6, 3, 10), (8, 4, 5), (8, 1, 20), (10, 5, 2), (9, 4, 16), (6, 3, 26), (11, 10, 7)]
ok_all = True; n = 0
for (k, gp, gl) in configs:
    for strands in (1, 2):
        for skip in (False, True):
            exp = brute(k, gp, gl, strands, skip)
            for tile, th in ((100000, 2), (1, 3), (7, 1), (50, 2)) if k <= 10 else ((100000, 2), (13, 3)):
                r = tm.count_kmers(fa, k, gp, gl, both_strands=strands == 2, non_acgt="skip" if skip else "split",
                                   tile=tile, threads=th)
                ok = np.array_equal(r["counts"], exp) and r["total"] == int(exp.sum())
                n += 1; ok_all &= ok
                if not ok: print("FAIL k=%d gap_pos=%d gap_len=%d strands=%d skip=%s tile=%d threads=%d" % (k, gp, gl, strands, skip, tile, th))
print("count_kmers: %d configurations compared, %s" % (n, "all identical to brute force -> PASS" if ok_all else "FAIL"))
sys.exit(0 if ok_all else 1)
