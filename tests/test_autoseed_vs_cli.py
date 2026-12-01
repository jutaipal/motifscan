"""Compare autoseed(legacy=True) with the files written by the original autoseed_v2.2.py run.
usage: python test_autoseed_vs_cli.py RUN_DIR BACKGROUND SIGNAL [min_k max_k top_n max_ext count length mm sim]
RUN_DIR: folder where `autoseed_v2.2.py BACKGROUND SIGNAL ...` was run with the same arguments
(it holds refined_model_*.pfm, *_wide.pfm, *.svg and merged_logos_1.svg)."""
import glob, os, sys
import tss_motif as tm
d, bg, sig = sys.argv[1:4]
a = sys.argv[4:] or ["5", "8", "100", "4", "100", "0.35", "1", "0.20"]
r = tm.autoseed(sig, bg, int(a[0]), int(a[1]), int(a[2]), int(a[3]), int(a[4]), float(a[5]), int(a[6]),
                float(a[7]), legacy=True, threads=2)
fmt = lambda m: "".join("\t".join("%.0f" % v for v in row) + "\n" for row in m)
names = sorted(os.path.basename(f) for f in glob.glob(os.path.join(d, "refined_model_*.pfm")) if "_wide" not in f)
mine = sorted(m["name"] for m in r["motifs"])
bad = int(names != mine)
print("models: program %d, port %d, same names: %s" % (len(names), len(mine), names == mine))
for m in r["motifs"]:
    p = os.path.join(d, m["name"])
    if not os.path.exists(p): continue
    ok = (open(p).read() == fmt(m["counts"]) and open(p.replace(".pfm", "_wide.pfm")).read() == fmt(m["wide_counts"])
          and open(p.replace(".pfm", ".svg")).read() == m["svg"])
    bad += not ok
    print("%-50s %s" % (m["name"], "identical" if ok else "DIFFERENT"))
ms = os.path.join(d, "merged_logos_1.svg")
if os.path.exists(ms):
    ok = open(ms).read() == r["merged_svg"]; bad += not ok
    print("merged_logos_1.svg", "identical" if ok else "DIFFERENT")
print("ALL IDENTICAL" if bad == 0 else "%d DIFFERENT" % bad)
sys.exit(bad != 0)
