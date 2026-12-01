"""gc_matched_background: C implementation == pure Python reference (tests/bg_reference.py), both matching modes,
random and region-set candidates, soft mask on and off.
usage: python test_background.py GENOME.fa[.gz] PEAKS.narrowPeak [CANDIDATES.bed]   (a small genome, e.g. 2 chromosomes)"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tss_motif as tm
from bg_reference import ref_stats, ref_match
G, P = sys.argv[1], sys.argv[2]
C = sys.argv[3] if len(sys.argv) > 3 else None
bad = 0
for match in ("gc_cpg", "dinucleotide"):
    for cand in ([None, C] if C else [None]):
        for sm in (False, True):
            kw = dict(summit=100, per_region=5, match=match, candidate_regions=cand, soft_mask=sm, seed=3,
                      candidates_per_mb=300, pool_per_bin=50)
            t = time.time(); a = tm.gc_matched_background(G, P, **kw); tc = time.time() - t
            t = time.time(); b = tm.gc_matched_background(G, P, _impl=(ref_stats, ref_match), **kw); tp = time.time() - t
            ok = np.array_equal(a["chosen"], b["chosen"]) and a["summary"] == b["summary"]
            bad += not ok
            print("%-12s candidates=%-5s soft_mask=%-5s windows %5d widened %4d  C %.1f s, Python %.1f s  %s" % (
                  match, "set" if cand else "genome", sm, a["summary"]["background_windows"], a["summary"]["widened"],
                  tc, tp, "identical" if ok else "DIFFERENT"))
print("ALL IDENTICAL" if bad == 0 else "%d DIFFERENT" % bad)
sys.exit(bad != 0)
