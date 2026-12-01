"""attribution_motifs: (1) in-memory input ("mem:") gives exactly the file results; (2) synthetic attributions:
an activator motif (positive attribution), a repressor motif (negative) and a decoy motif (planted, no
attribution) -> positive pass finds the activator, negative pass the repressor, neither the decoy; mismatched
activator sites with negative attribution are flagged similar_to_positive.
usage: python test_attribution.py BACKGROUND SIGNAL   (any two short-read files, e.g. 80bpshuffled.seq STARRseq...)"""
import sys

import numpy as np

import tss_motif as tm
from tss_motif import _lib
from tss_motif.attribution import _MEM_NAME, _MEM_PATH

bad = 0

# (1) mem: == file
bg, sig = sys.argv[1:3]
lines = [ln.strip() for ln in open(sig) if ln.strip()][:20000]
buf = "".join(ln + "\n" for ln in lines).encode()
with open("/tmp/_att_sig.seq", "w") as f:
    f.write(buf.decode())
_lib.tss_mem_register(_MEM_NAME, buf, len(buf))
a = tm.build_motifs(_MEM_PATH, bg, ["CACGTG", "GGAAnTTCC"], mismatches=1)["motifs"]
b = tm.build_motifs("/tmp/_att_sig.seq", bg, ["CACGTG", "GGAAnTTCC"], mismatches=1)["motifs"]
s1 = tm.find_seeds(_MEM_PATH, bg, top=50)
s2 = tm.find_seeds("/tmp/_att_sig.seq", bg, top=50)
_lib.tss_mem_unregister(_MEM_NAME)
same = all(np.array_equal(x["counts"], y["counts"]) for x, y in zip(a, b)) and str(s1) == str(s2)
print("mem: input == file input:", same)
bad += not same

# (2) synthetic
rng = np.random.default_rng(1)
N, L = 4000, 200
seq = rng.choice(np.frombuffer(b"ACGT", np.uint8), size=(N, L))
contrib = rng.normal(0, 0.05, size=(N, L))
COMP = bytes.maketrans(b"ACGT", b"TGCA")


def plant(core, frac, value, mism=0.1):
    for i in np.flatnonzero(rng.random(N) < frac):
        site = bytearray(core)
        for j in range(len(site)):
            if rng.random() < mism:
                site[j] = rng.choice(list(b"ACGT"))
        if rng.random() < 0.5:
            site = bytearray(bytes(site).translate(COMP)[::-1])
        p = rng.integers(20, L - 20 - len(site))
        seq[i, p:p + len(site)] = np.frombuffer(bytes(site), np.uint8)
        contrib[i, p:p + len(site)] += value / len(site) * 8


plant(b"ACCGGAAGTG", 0.3, 1.0)       # activator (ETS-like)
plant(b"TTGCGCAA", 0.3, -1.0)        # repressor
plant(b"TAATTAAT", 0.3, 0.0)         # decoy: planted, model ignores it
plant(b"ACCGTAAGTG", 0.15, -0.5, 0)  # activator with a mismatch in the core, negative attribution
seqs = [r.tobytes().decode() for r in seq]
r = tm.attribution_motifs(seqs, contrib, sign="both", min_k=6, max_k=8, top_n=30, threads=4, best_match=False)
for side in ("positive", "negative"):
    ms = r[side]["motifs"]
    print(side, "intervals %d, threshold %.3f" % (len(r[side]["intervals"]), r[side]["threshold"]))
    for m in ms:
        print("   %-22s %s" % (m["refined_seed"], m.get("similar_to_positive")))
pos = [m["refined_seed"] for m in r["positive"]["motifs"]]
neg = [m for m in r["negative"]["motifs"]]


def has(names, core):
    rc = core.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return any(core in n or rc in n for n in names)


ok_pos = has(pos, "CGGAAG") and not has(pos, "TAATTA") and not has(pos, "GCGCAA")
negn = [m["refined_seed"] for m in neg if not m.get("similar_to_positive")]
ok_neg = has(negn, "TGCGCA") and not has(negn, "TAATTA")
flag = [m["refined_seed"] for m in neg if m.get("similar_to_positive")]
ok_flag = has(flag, "CCGTAAG") and not has(flag, "TGCGCA")
print("positive pass: activator only:", ok_pos)
print("mismatched activator flagged, repressor not:", ok_flag)
bad += not ok_flag
print("negative pass: repressor, no decoy:", ok_neg)
bad += (not ok_pos) + (not ok_neg)
print("ALL OK" if bad == 0 else "%d FAILED" % bad)
