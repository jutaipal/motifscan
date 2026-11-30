"""Check region masks (regions / exclude / pad / summit) in count_kmers() and scan_genome() against a
brute-force base-level mask. usage: python test_regions.py WORKDIR"""
import os, sys, gzip, random
import numpy as np
import tss_motif as tm

wd = sys.argv[1]; os.makedirs(wd, exist_ok=True)
rnd = random.Random(21)
recs = []
for name, L in (("chr1", 80000), ("chr2", 30000), ("chrM", 500), ("scaffold_x", 40)):
    s = list("".join(rnd.choice("ACGT") for _ in range(L)))
    for _ in range(L // 20000 + 1):
        a = rnd.randrange(L); s[a:a + rnd.randint(1, 300)] = "N" * len(s[a:a + rnd.randint(1, 300)])
    for i in rnd.sample(range(L), min(L, 30)): s[i] = rnd.choice("NRY")
    recs.append((name, "".join(s)[:L]))
fa = os.path.join(wd, "g.fa")
with open(fa, "w") as f:
    for h, q in recs:
        f.write(">%s some description\n" % h)
        for j in range(0, len(q), 60): f.write(q[j:j + 60] + "\n")
lens = {h: len(q) for h, q in recs}

def bed(path, n, narrow=False, gz=False):
    rows = []
    for _ in range(n):
        ch = rnd.choice(["chr1", "chr1", "chr2", "chrM", "chrUn_missing"])
        L = lens.get(ch, 10000); a = rnd.randrange(-50 if rnd.random() < 0.05 else 0, L)
        b = a + rnd.choice([1, 5, 50, 300, 2000, 20000])
        if rnd.random() < 0.1 and rows: a = rows[-1][2]; b = a + 100           # touching previous region
        a = max(a, 0); pk = rnd.choice([-1, rnd.randrange(b - a)])
        rows.append((ch, a, b, pk))
    op = gzip.open if gz else open
    with op(path, "wt") as f:
        f.write("track name=test\n# comment\n")
        for ch, a, b, pk in rows:
            f.write("%s\t%d\t%d" % (ch, a, b) + ("\tpeak\t0\t.\t5.0\t3.0\t2.0\t%d" % pk if narrow else "") + "\n")
    return rows

peaks = bed(os.path.join(wd, "peaks.narrowPeak.gz"), 60, narrow=True, gz=True)
excl = bed(os.path.join(wd, "exclude.bed"), 25)

def mask(regions, exclude, pad, summit):
    m = {}
    for h in lens:
        m[h] = np.zeros(lens[h], bool) if regions is not None else np.ones(lens[h], bool)
    if regions is not None:
        for ch, a, b, pk in regions:
            if ch not in m: continue
            if summit is not None:
                c = a + (pk if pk >= 0 else (b - a) // 2); a, b = c - summit, c + summit + 1
            a, b = max(a - pad, 0), b + pad
            m[ch][a:b] = True
    if exclude is not None:
        for ch, a, b, pk in exclude:
            if ch in m: m[ch][max(a, 0):b] = False
    return m

enc = np.full(256, -1, np.int64)
for i, c in enumerate("ACGT"): enc[ord(c)] = i
def brute_kmers(m, k, skip):
    cnt = np.zeros(4 ** k, np.uint64)
    for h, q in recs:
        x = enc[np.frombuffer(q.upper().encode(), np.uint8)]
        ok = np.concatenate([[0], m[h].astype(np.int8), [0]])
        for a, b in zip(np.where(np.diff(ok) == 1)[0], np.where(np.diff(ok) == -1)[0]):   # allowed segments
            seg = x[a:b]
            if skip and (seg < 0).any(): continue
            for y in (seg, np.where(seg >= 0, 3 - seg, -1)[::-1]):
                good = np.concatenate([[0], (y >= 0).astype(np.int8), [0]])
                for c, d in zip(np.where(np.diff(good) == 1)[0], np.where(np.diff(good) == -1)[0]):
                    r = y[c:d]; n = len(r) - k + 1
                    if n <= 0: continue
                    code = np.zeros(n, np.int64)
                    for j in range(k): code = code * 4 + r[j:j + n]
                    np.add.at(cnt, code, 1)
    return cnt

P = os.path.join(wd, "peaks.narrowPeak.gz"); E = os.path.join(wd, "exclude.bed")
cases = [(P, None, 0, None), (P, None, 100, None), (P, None, 0, 50), (P, E, 0, None), (P, E, 30, 20),
         (None, E, 0, None), ([P, E], None, 0, None)]
mots = [tm.motif_names()[i] for i in (3, 300, 700, 1100)]
full = tm.scan_genome(fa, motifs=mots, frac=0.7)
ok_all = True
for regions, exclude, pad, summit in cases:
    rows = None if regions is None else (peaks + excl if isinstance(regions, list) else peaks)
    m = mask(rows, None if exclude is None else excl, pad, summit)
    for k, skip in ((5, False), (8, False), (5, True)):
        r = tm.count_kmers(fa, k, regions=regions, exclude=exclude, pad=pad, summit=summit,
                           non_acgt="skip" if skip else "split", tile=rnd.choice([1, 37, 100000]), threads=2)
        e = brute_kmers(m, k, skip)
        ok = np.array_equal(r["counts"], e); ok_all &= ok
        if not ok: print("FAIL count_kmers", regions is not None, exclude is not None, pad, summit, k, skip)
    g = tm.scan_genome(fa, motifs=mots, frac=0.7, regions=regions, exclude=exclude, pad=pad, summit=summit, tile=97)
    h = full["hits"]; w = tm.motif_widths()[[tm.motif_names().index(n) for n in mots]][h["motif"]]
    chrom = np.array(full["chroms"])[h["chrom"]]
    keep = np.array([m[c][s:s + ww].all() for c, s, ww in zip(chrom, h["start"], w)], bool)
    exp = h[keep]
    ok = np.array_equal(g["hits"], exp); ok_all &= ok
    print("regions=%-5s exclude=%-5s pad=%-3d summit=%-4s: k-mer counts and %5d motif hits %s | %s" % (
        regions is not None, exclude is not None, pad, summit, len(exp), "OK" if ok else "FAIL",
        {k: v for k, v in g["summary"].items() if k.startswith(("mask_bp", "mask_chrom"))}))
print("regions:", "PASS" if ok_all else "FAIL")
sys.exit(0 if ok_all else 1)
