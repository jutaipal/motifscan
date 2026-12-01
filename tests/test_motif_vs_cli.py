"""Compare build_motifs (legacy mode) with localmax-motif motif mode (printed matrix and match statistics).
usage: python test_motif_vs_cli.py LOCALMAX_MOTIF BACKGROUND SIGNAL SEED [SEED ...]   (mismatches 0, 1, 2)
Needs localmax-motif v0.21 or later (earlier versions used an uninitialised lambda)."""
import subprocess, sys
import tss_motif as tm
cli, bg, sig, seeds = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
src = tm.MotifSource(sig, bg, non_acgt="skip", _legacy=True)
bad = 0
for mm in (0, 1, 2):
    res = src.build(seeds, mm, threads=2)
    for s, r in zip(seeds, res):
        out = subprocess.run([cli, bg, sig, s, str(mm)], capture_output=True, text=True).stdout
        ref = [l for l in out.splitlines() if l.strip() and not l.startswith("Total")]
        W = r["counts"].shape[1]
        mine = ["Motif from all matches to seed in signal file (background corrected using lambda=%.4f)" % r["lambda"]]
        mine += ["".join("\t%d" % i for i in range(1, W + 1))]
        mine += ["".join("\t%.0f" % v for v in row) for row in r["counts"]]
        mine += ["Match statistics:",
                 "Background: %d matched / %d total (%.4f%%)" % (r["matched_background"], src.reads["background"],
                                                                100.0 * r["matched_background"] / src.reads["background"]),
                 "Signal: %d matched / %d total (%.4f%%)" % (r["matched_signal"], src.reads["signal"],
                                                            100.0 * r["matched_signal"] / src.reads["signal"])]
        ok = ref == mine
        bad += not ok
        print("%-14s mm %d %s" % (s, mm, "identical" if ok else "DIFFERENT"))
src.close()
print("ALL IDENTICAL" if bad == 0 else "%d DIFFERENT" % bad)
sys.exit(bad != 0)
