"""Check scan_genome() against a brute-force NumPy scan, for several tile sizes and thread counts.
usage: python test_genome.py WORKDIR"""
import os, sys, random, re
import numpy as np
import tss_motif as tm

wd = sys.argv[1]; os.makedirs(wd, exist_ok=True)
fa = os.path.join(wd, "genome.fa")
rnd = random.Random(3)
recs = []
s = list("".join(rnd.choice("ACGT") for _ in range(400000)))
for a in (0, 1000, 77777, 150000, 399990):            # N-runs incl. at start/end
    for i in range(a, min(a + rnd.randint(1, 3000), len(s))): s[i] = "N"
for i in rnd.sample(range(len(s)), 300): s[i] = rnd.choice("RYKMSWN")   # isolated IUPAC/N
s = "".join(s); s = s[:200000] + s[200000:250000].lower() + s[250000:]
recs.append(("chr1 test record", s))
recs.append(("chr2", "".join(rnd.choice("ACGT") for _ in range(50))))
recs.append(("chrN", "N" * 500))
recs.append(("chr3", "".join(rnd.choice("ACGT") for _ in range(32001))))
with open(fa, "w") as f:
    for h, q in recs:
        f.write(">%s\n" % h)
        for j in range(0, len(q), 70): f.write(q[j:j + 70] + "\n")
    f.write(">empty\n")

names, widths = tm.motif_names(), tm.motif_widths()
pick = sorted(set([int(np.argmin(widths)), int(np.argmax(widths))] + rnd.sample(range(len(names)), 23)))
mots = [names[k] for k in pick]
print("motif widths:", sorted(widths[pick].tolist()))

# brute-force PWMs from the C source table (same normalisation/log-ratio formula)
src = open(os.path.join(os.path.dirname(__file__), "..", "src", "tss_motif_heatmap_v2.c")).read()
src = re.split(r"const InlinedMotif INLINED_MOTIFS\[\d+\] =", src, maxsplit=1)[1]   # FIX: any table size
tab = {n: (int(w), r) for n, w, *r in re.findall(
    r'\{\s*"([^"]+)",\s*(\d+),\s*\{\s*\{([^}]*)\},\s*\{([^}]*)\},\s*\{([^}]*)\},\s*\{([^}]*)\},?\s*\}\s*\}', src)}
def lr(n):
    w, rows = tab[n]
    m = np.array([[float(x) for x in r.split(",") if x.strip()][:w] for r in rows])
    m = m / np.where(m > 0, m, 0).sum(0); m = np.maximum(m, 0); pc = 0.0001
    return np.log10((m + pc) / (pc + 1 - m))

def brute(cut):
    exp, border = set(), set()
    enc = np.full(256, -1, np.int64)
    for i, c in enumerate("ACGT"): enc[ord(c)] = i
    for ci, (h, q) in enumerate(recs):
        x = enc[np.frombuffer(q.upper().encode(), np.uint8)]
        ok = np.concatenate([[False], x >= 0, [False]]).astype(np.int8)
        starts, ends = np.where(np.diff(ok) == 1)[0], np.where(np.diff(ok) == -1)[0]
        for a, b in zip(starts, ends):
            r = x[a:b]
            for mi, n in enumerate(mots):
                L = lr(n); w = L.shape[1]
                if len(r) < w: continue
                for st, M in ((0, L), (1, L[::-1, ::-1])):
                    sc = np.zeros(len(r) - w + 1)
                    for j in range(w): sc += M[r[j:len(r) - w + 1 + j], j]
                    for p in np.where(sc >= cut[mi] - 1e-9)[0]:
                        k = (ci, a + int(p), mi, st)
                        (border if abs(sc[p] - cut[mi]) < 1e-6 else exp).add(k)
    return exp, border

ref = None; ok = True
for tile, th in ((40, 2), (10000, 1), (10000, 3), (32000, 2), (1, 2)):
    r = tm.scan_genome(fa, motifs=mots, frac=0.75, tile=tile, threads=th)
    got = {(int(a), int(b), int(c), int(d)) for a, b, c, d in zip(r["hits"]["chrom"], r["hits"]["start"], r["hits"]["motif"], r["hits"]["strand"])}
    if ref is None:
        exp, border = brute(r["motifs"]["cutoff"])
        ref = r
        print("chroms:", r["chroms"], "summary:", r["summary"])
    same = np.array_equal(r["hits"], ref["hits"])
    miss, extra = len(exp - got), len(got - exp - border)
    dup = len(got) != len(r["hits"])
    t_ok = same and miss == 0 and extra == 0 and not dup
    ok &= t_ok
    print("tile=%-5d threads=%d hits=%d missing=%d extra=%d duplicates=%s same_as_tile40=%s borderline=%d -> %s"
          % (tile, th, len(r["hits"]), miss, extra, dup, same, len(border), "PASS" if t_ok else "FAIL"))
# per-motif cutoff in genome mode
r2 = tm.scan_genome(fa, motifs=mots[:2], frac=0.75, score_cutoffs={mots[1]: 2.0})
r3 = tm.scan_genome(fa, motifs=[mots[1]], score=2.0)
h2 = r2["hits"][r2["hits"]["motif"] == 1]
pm = len(h2) == len(r3["hits"]) and np.array_equal(h2["start"], r3["hits"]["start"]) and np.array_equal(h2["score"], r3["hits"]["score"])
print("per-motif cutoff", "PASS" if pm else "FAIL")
sys.exit(0 if ok and pm else 1)
