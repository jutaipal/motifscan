"""find_seeds checks: input formats, counts vs count_kmers, Markov expectations vs brute force and simulation.
usage: python test_seeds.py SIGNAL_SEQ BACKGROUND_SEQ WORKDIR"""
import gzip, itertools, os, random, sys
import numpy as np
import tss_motif as tm
sig, bg, wd = sys.argv[1:4]; os.makedirs(wd, exist_ok=True)
ok_all = True
def check(name, ok):
    global ok_all
    ok_all &= bool(ok); print("%-62s %s" % (name, "PASS" if ok else "FAIL"))

# 1. formats: one per line / FASTA / gzipped FASTA give identical seeds
lines = [l.strip() for l in open(sig) if l.strip()]
with open(wd + "/sig.fa", "w") as f:
    for i, s in enumerate(lines): f.write(">s%d\n%s\n%s\n" % (i, s[:37], s[37:]))
with gzip.open(wd + "/sig.fa.gz", "wt") as f: f.write(open(wd + "/sig.fa").read())
res = [tm.find_seeds(p, bg, 5, 7, 100, 0.35, non_acgt="skip")["seeds"] for p in (sig, wd + "/sig.fa", wd + "/sig.fa.gz")]
check("one-per-line, FASTA and gzipped FASTA give identical seeds",
      all(r["kmer"] == res[0]["kmer"] and np.array_equal(r["signal"], res[0]["signal"]) for r in res))

# 2. signal and background counts of every reported seed == count_kmers for that configuration
r = tm.find_seeds(sig, bg, 5, 8, 50, 0.35, non_acgt="skip")["seeds"]
confs = sorted(set(zip(r["k"].tolist(), r["gap_position"].tolist(), r["gap_length"].tolist())))
ok = True
for k, gp, gl in confs:
    cs = tm.count_kmers(sig, k, gp, gl, non_acgt="skip")["counts"]
    cb = tm.count_kmers(bg, k, gp, gl, non_acgt="skip")["counts"]
    for i in np.flatnonzero((r["k"] == k) & (r["gap_position"] == gp) & (r["gap_length"] == gl)):
        s = r["kmer"][i].replace("n", ""); code = 0
        for c in s: code = code * 4 + "ACGT".index(c)
        ok &= cs[code] == r["signal"][i] and cb[code] == r["background"][i]
check("counts of %d seeds (%d configurations) == count_kmers" % (len(r["kmer"]), len(confs)), ok)

# 3. markov_expected == brute-force enumeration (definition: m preceding bases ~ pi, then transitions)
rnd = np.random.default_rng(1); ok = True
for m in (0, 1, 2):
    S = 4 ** m
    pi = rnd.random(S); pi /= pi.sum(); T = rnd.random((S, 4)); T /= T.sum(1, keepdims=True)
    for k, gp, gl in ((1, 0, 0), (3, 0, 0), (4, 0, 0), (4, 2, 1), (5, 2, 2), (4, 1, 3), (5, 3, 1)):
        e = tm.markov_expected(k, gp, gl, pi, T)
        bf = np.zeros(4 ** k)
        for full in itertools.product(range(4), repeat=k + gl):
            for pre in range(S):
                p, st = pi[pre], pre
                for b in full:
                    p *= T[st, b]; st = (st * 4 + b) % S if S > 1 else 0
                bases = full[:gp] + full[gp + gl:] if gl else full
                code = 0
                for b in bases: code = code * 4 + b
                bf[code] += p
        ok &= np.allclose(e, bf, rtol=1e-12, atol=1e-15) and abs(e.sum() - 1) < 1e-12
check("markov_expected == brute force (orders 0-2, gapped and ungapped)", ok)
ok = True                                              # both-strand version: gapped rc has gap at k - gp
for k, gp, gl in ((4, 0, 0), (5, 2, 2), (6, 2, 3), (5, 3, 1)):
    e = tm.markov_expected_both_strands(k, gp, gl, pi, T)
    rcp = gl and k - gp or 0
    f = tm.markov_expected(k, gp, gl, pi, T); r = tm.markov_expected(k, rcp, gl, pi, T)
    for code in range(4 ** k):
        bases = [(code >> (2 * (k - 1 - i))) & 3 for i in range(k)]
        rc = 0
        for b in reversed(bases): rc = rc * 4 + (3 - b)
        ok &= abs(e[code] - (f[code] + r[rc]) / 2) < 1e-15
    ok &= abs(e.sum() - 1) < 1e-12
check("markov_expected_both_strands == (P(x) + P(rc x)) / 2, sums to 1", ok)

# 4. simulation: sequences from an order-2 Markov chain, with and without a planted motif
rng = random.Random(5); S = 16
Tm = np.array([[rng.random() ** 2 + 0.05 for _ in range(4)] for _ in range(S)]); Tm /= Tm.sum(1, keepdims=True)
def chain(n):
    st = rng.randrange(S); out = []
    for _ in range(n):
        b = rng.choices(range(4), weights=Tm[st])[0]; out.append("ACGT"[b]); st = (st * 4 + b) % S
    return "".join(out)
motif = "GGTCACGTGACC"
for label, planted in (("no motif", 0), ("planted motif", 0.3)):
    seqs = []
    for _ in range(8000):
        s = chain(150)
        if rng.random() < planted:
            p = rng.randrange(150 - len(motif)); s = s[:p] + motif + s[p + len(motif):]
        seqs.append(s)
    path = "%s/markov_%s.seq" % (wd, label.replace(" ", "_")); open(path, "w").write("\n".join(seqs) + "\n")
    m2 = tm.find_seeds(path, None, 6, 8, 50, 0.35, markov_order=2)["seeds"]
    m0 = tm.find_seeds(path, None, 6, 8, 50, 0.35, markov_order=0)["seeds"]
    ex2 = np.array(m2["excess"]); ex0 = np.array(m0["excess"])
    if planted:
        top = m2["kmer"][int(np.argmax(ex2))].replace("n", "")
        check("planted motif: top excess seed (order 2) is part of the motif: %s" % top,
              top in motif or top in motif[::-1].translate(str.maketrans("ACGT", "TGCA")))
    else:
        print("   no motif: max excess order 2 = %.0f, order 0 (composition not modelled) = %.0f" % (ex2.max(), ex0.max()))
        check("no motif: order-2 background removes most composition signal", ex2.max() < 0.5 * ex0.max())
c = tm.count_kmers(wd + "/markov_no_motif.seq", 6)
up = tm.count_kmers(wd + "/markov_no_motif.seq", 3, both_strands=False)["counts"].astype(float).reshape(-1, 4)
pi = up.sum(1) / up.sum(); T = up / up.sum(1, keepdims=True)
e = c["total"] * tm.markov_expected_both_strands(6, 0, 0, pi, T)
check("order-2 expected 6-mer counts match observed (r = %.3f)" % np.corrcoef(e, c["counts"])[0, 1],
      np.corrcoef(e, c["counts"])[0, 1] > 0.95)
print("find_seeds:", "PASS" if ok_all else "FAIL"); sys.exit(0 if ok_all else 1)
