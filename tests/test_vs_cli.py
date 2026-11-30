"""Compare scan_tss() against the tss_motif_heatmap CLI built from the same source.
usage: python test_vs_cli.py CLI_BINARY WORKDIR"""
import os, subprocess, sys, random
import numpy as np
import tss_motif as tm

cli, wd = sys.argv[1], sys.argv[2]
os.makedirs(wd, exist_ok=True)
fa = os.path.join(wd, "reads.fa")
rnd = random.Random(7)
with open(fa, "w") as f:
    for i in range(3000):
        L = rnd.choice([1, 2, 5, 31, 32, 33, 64, 65, rnd.randint(1, 1000), rnd.randint(1, 1000), 1000, 1001, 1200])
        s = "".join(rnd.choice("ACGT") for _ in range(L))
        if rnd.random() < 0.02: s = s[:L // 2] + "N" + s[L // 2 + 1:]
        if rnd.random() < 0.05: s = s.lower()
        hdr = "r%d_pos_%d" % (i, rnd.randrange(L + 2)) if rnd.random() > 0.02 else "r%d" % i
        f.write(">%s\n" % hdr)
        for j in range(0, L, 60): f.write(s[j:j + 60] + "\n")

def read_tsv(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path)]
    head, body = rows[0], rows[1:]
    names = [r[0] for r in body]
    vals = np.array([[np.nan if x == "NA" else float(x) for x in r[1:]] for r in body])
    return [int(h) for h in head[1:]], names, vals

def compare(tag, cli_args, py_kwargs):
    pre = os.path.join(wd, tag)
    subprocess.run([cli] + cli_args + ["-hits", "-o=" + pre, fa], check=True, stderr=subprocess.DEVNULL)
    r = tm.scan_tss(fa, hits=True, **py_kwargs)
    nm = len(r["motifs"]["name"])
    ok = True
    for k in ["raw", "potential", "site", "row", "total"]:
        cols, names, v = read_tsv(pre + "_%s.tsv" % k)
        a = r[k].reshape(nm * 2, -1)
        same_cols = cols == list(r["positions"]) and names == r["rows"]
        if k in ("raw", "potential"):
            eq = same_cols and np.array_equal(v, a.astype(float))
        else:  # CLI prints %.6g
            eq = same_cols and np.array_equal(np.isnan(v), np.isnan(a)) and np.allclose(v[~np.isnan(v)], a[~np.isnan(a)], rtol=1e-5, atol=0)
        ok &= eq
        print("  %-9s %s" % (k, "identical" if eq else "DIFFERENT"))
    m = [l.rstrip("\n").split("\t") for l in open(pre + "_motifs.tsv")][1:]
    t = r["motifs"]
    eq = ([x[0] for x in m] == t["name"] and
          np.array_equal([int(x[5]) for x in m], t["hits_plus"]) and np.array_equal([int(x[6]) for x in m], t["hits_minus"]) and
          np.allclose([float(x[4]) for x in m], t["cutoff"], atol=5e-7, rtol=0))
    ok &= eq; print("  motifs    %s" % ("identical" if eq else "DIFFERENT"))
    s = dict(l.rstrip("\n").split("\t") for l in open(pre + "_summary.txt"))
    eq = all(int(s[k]) == r["summary"][k] for k in ["reads_total", "reads_kept", "skipped_empty", "skipped_no_pos",
             "skipped_too_long", "skipped_tss_outside_read", "skipped_non_ACGT", "first_position", "last_position"])
    ok &= eq; print("  summary   %s" % ("identical" if eq else "DIFFERENT"))
    hb = np.fromfile(pre + "_hits.bin", dtype=tm.HIT_DTYPE)
    key = lambda h: np.sort(h, order=["rid", "ms", "pos", "score"])
    eq = len(hb) == len(r["hits"]) and np.array_equal(key(hb), key(r["hits"]))
    ok &= eq; print("  hits      %s (%d)" % ("identical" if eq else "DIFFERENT", len(hb)))
    rt = [l.rstrip("\n").split("\t") for l in open(pre + "_reads.tsv")][1:]
    eq = [x[1] for x in rt] == r["reads"]["name"] and np.array_equal([int(x[3]) for x in rt], r["reads"]["tss0"])
    ok &= eq; print("  reads     %s" % ("identical" if eq else "DIFFERENT"))
    print(tag, "PASS" if ok else "FAIL")
    return ok

names = tm.motif_names()
sub = [names[i] for i in (0, 5, 100, 500, 900, 1259)] + ["MA0079.5_SP1"]
res = [
    compare("all_frac08", ["-posbase=0", "-t=2"], dict(posbase=0, threads=2)),
    compare("all_frac07_pb1", ["-posbase=1", "-frac=0.7", "-t=3"], dict(posbase=1, frac=0.7, threads=3)),
    compare("sub_score_win", ["-posbase=0", "-score=3", "-win=100", "-tf=" + ",".join(sub)],
            dict(posbase=0, score=3, window=100, motifs=sub)),
    compare("sub_forcepos", ["-posbase=1", "-pos=300", "-frac=0.7", "-tf=" + ",".join(sub)],
            dict(posbase=1, pos=300, frac=0.7, motifs=sub, threads=1)),
]
# per-motif cutoffs: each motif must equal a single-motif CLI run at that cutoff
pm = {sub[0]: ("frac", 0.6), sub[1]: ("score", 4.0), sub[2]: ("frac", 0.9)}
r = tm.scan_tss(fa, posbase=0, motifs=sub[:3], frac_cutoffs={k: v for k, (t, v) in pm.items() if t == "frac"},
                score_cutoffs={k: v for k, (t, v) in pm.items() if t == "score"})
ok = True
for i, (n, (t, v)) in enumerate(pm.items()):
    pre = os.path.join(wd, "pm%d" % i)
    subprocess.run([cli, "-posbase=0", "-tf=" + n, "-%s=%g" % (t, v), "-o=" + pre, fa], check=True, stderr=subprocess.DEVNULL)
    cols, _, v_ = read_tsv(pre + "_raw.tsv")
    pc = list(r["positions"])
    got = r["raw"][i][:, [pc.index(c) for c in cols]] if set(cols) <= set(pc) else None
    ok &= got is not None and np.array_equal(got.astype(float), v_)
print("per-motif cutoffs", "PASS" if ok else "FAIL")
sys.exit(0 if all(res) and ok else 1)
