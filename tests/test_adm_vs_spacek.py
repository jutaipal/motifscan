"""ADM counting == spacek40 (--f ... -dinuc): the printed ADM (uncorrected, Generate_ADM) and the background-
corrected ADM (bc_adm, with spacek's lambda read from its SVG) agree to the printed 3 decimals.
usage: python test_adm_vs_spacek.py SPACEK bg.seq sig.seq NLENGTH seed1 [seed2 ...]   (reads of length NLENGTH,
14/20/30/40; non-palindromic seeds without N: spacek alternates strands for palindromic sites, and for a
pair next to an N column it also counts sites with a mismatch elsewhere, which adm_counts does not)"""
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

import tss_motif as tm
from tss_motif.autoseed import MotifSource, adm_from_counts


def parse(text, tag):
    di, mono = {}, {}
    for line in text.splitlines():
        f = line.split("\t")
        if len(f) >= 3 and f[-2] == tag + "_DI":
            di[f[-1]] = [float(x) if "nan" not in x else 0.0 for x in f[:-2]]
        elif len(f) >= 2 and f[-1].startswith(tag + "_MONO_"):
            mono[f[-1][-1]] = [float(x) if "nan" not in x else 0.0 for x in f[:-1]]
    keys = [a + b for a in "ACGT" for b in "ACGT"]
    return {"trans": np.array([di[k] for k in keys]), "mono": np.array([mono[b] for b in "ACGT"])}


spacek, bg, sig, nl = sys.argv[1:5]
bad = 0
with MotifSource(sig, bg) as src:
    for seed in sys.argv[5:]:
        d = tempfile.mkdtemp()
        out = subprocess.run([spacek, "--f", "-%sN" % nl, "-dinuc", "-m=1", "-o=%s/x" % d, bg, sig, seed, "10"],
                             capture_output=True, text=True, cwd=d).stdout
        ref, refbc = parse(out, "ADM"), parse(out, "bc_adm")
        lam = None
        for fn in os.listdir(d):
            if fn.endswith(".svg") or fn == "x":
                mm = re.search(r"lambda=([0-9.]+)", open(os.path.join(d, fn)).read())
                if mm:
                    lam = float(mm.group(1))
        c = src.adm_counts([seed], one_per_read=True)[0]
        a = adm_from_counts(c["signal"])
        b = adm_from_counts(c["signal"], c["background"], lambda_=lam)
        ok1 = np.abs(np.round(a["trans"], 3) - ref["trans"]).max() < 1.5e-3 and np.abs(np.round(a["mono"], 3) - ref["mono"]).max() < 1.5e-3
        e2 = max(np.abs(b["trans"] - refbc["trans"]).max(), np.abs(b["mono"] - refbc["mono"]).max())
        ok2 = e2 < 0.01                    # lambda is printed with 3 decimals
        print("%-12s sites %d / %d: ADM identical %s; background-corrected ADM max difference %.4f (lambda %.3f)"
              % (seed, c["matched_signal"], c["matched_background"], ok1, e2, lam))
        bad += (not ok1) + (not ok2)
print("ALL OK" if bad == 0 else "%d FAILED" % bad)
