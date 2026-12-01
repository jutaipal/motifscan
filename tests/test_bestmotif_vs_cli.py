"""Compare best_motif with the bestmotif program: best match, score, alpha (-a), contamination report and the
alignment SVG. usage: python test_bestmotif_vs_cli.py BESTMOTIF Q1.pfm [Q2.pfm ...]
(bestmotif's allocation bug aborts on Linux: build it with sizeof(T) * (maximum_width + 5) allocations)
Gapped mode: exact=True must be identical to the program; the default (fast) mode the same best motif with all
scores within 1e-12."""
import glob, os, re, subprocess, sys
import numpy as np
import tss_motif as tm
cli, files = sys.argv[1], sys.argv[2:]
modes = [(["6", "6"], dict(kmer=(6, 6), gapped=None)), (["5", "7"], dict(kmer=(5, 7), gapped=None)),
         (["gapped", "6"], dict(gapped=6, exact=True)), (["-a", "5", "5"], dict(kmer=(5, 5), gapped=None, adjust=True))]
bad = 0
for f in files:
    q = np.loadtxt(f, ndmin=2)
    for args, kw in modes:
        d = os.path.dirname(os.path.abspath(f)) or "."
        for old in glob.glob(os.path.join(d, os.path.basename(f) + "_*.svg")):
            os.remove(old)
        a = [x for x in args if x.startswith("-")]; rest = [x for x in args if not x.startswith("-")]
        cmd = [cli] + a + [f] + rest
        out = subprocess.run(cmd, capture_output=True, text=True, cwd=d).stdout
        name = re.search(r"Best match:\n(\S+)\nscore=(\S+)", out)
        r = tm.best_motif(q, database="bestmotif", threads=2, name=os.path.basename(f), prefilter=None, **kw)
        ok = name is not None and name.group(1) == r["best"] and name.group(2) == "%g" % r["score"]
        if kw.get("adjust"):
            m = re.search(r"best_alpha (\S+) best_obj", out)
            ok &= m is not None and m.group(1) == "%g" % r["alpha"]
        c = r["contamination"]
        if c["windows_above_best_match"]:
            ok &= "contamination window(s) score >= best TF match" in out
        elif c["warning"]:
            ok &= ("best contamination window %s seq=%s" % (c["best_window"], c["best_window_sequence"])) in out
        else:
            ok &= ("Best contamination window: %s seq=%s score=%.4g" % (c["best_window"], c["best_window_sequence"],
                                                                         c["best_window_score"])) in out
        svgs = glob.glob(os.path.join(d, os.path.basename(f) + "_*.svg"))
        if svgs:
            prog = open(svgs[0]).read()
            body = lambda s: [l for l in s.splitlines() if not l.startswith("<!--") and not l.startswith("<title>")]
            ok &= body(prog) == body(r["svg"])          # comment and title hold the command line
        else:
            ok = False
        if kw.get("exact"):              # default (fast) gapped mode: same best motif, scores within rounding
            fast = tm.best_motif(q, database="bestmotif", threads=2, contamination=False, align=False, top=2000, prefilter=None,
                                 **{k: v for k, v in kw.items() if k != "exact"})
            ex = dict(tm.best_motif(q, database="bestmotif", threads=2, contamination=False, align=False, top=2000,
                                    prefilter=None, **kw)["top"])
            ok &= fast["best"] == r["best"] and max(abs(ex[n] - s) for n, s in fast["top"]) < 1e-12
        bad += not ok
        print("%-10s %-14s %-60s %s %s" % (os.path.basename(f), " ".join(args), r["best"][:60], "%g" % r["score"],
                                           "identical" if ok else "DIFFERENT (program: %s)" % (name.groups() if name else None,)))
print("ALL IDENTICAL" if bad == 0 else "%d DIFFERENT" % bad)
sys.exit(bad != 0)
