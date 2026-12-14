"""Regenerate INLINED_MOTIFS in src/tss_motif_heatmap_v2.c from the reclustered representative set."""
import pickle, numpy as np

SRC = "/home/claude/tss_motif/src/tss_motif_heatmap_v2.c"
S = pickle.load(open("/tmp/repset_human.pkl", "rb"))
mot = pickle.load(open("/tmp/tableS1.pkl", "rb"))
keep = pickle.load(open("/tmp/keep_profiles.pkl", "rb"))                # 28 utility profiles already in the table
jkeep = [nm for nm, _s, _b in pickle.load(open("/tmp/jaspar_final.pkl", "rb"))["keep"]]
from pyjaspar import jaspardb
js = {("%s_%s" % (m.matrix_id, m.name)): m for m in
      jaspardb(release="JASPAR2026").fetch_motifs(collection="CORE", tax_group=["vertebrates"])}

entries = []
for i in S["rep"]:                                                      # Table S1 representatives
    d = S["meta"][i]
    name = "%s%s_%s_%s_%s" % (d["TF1"], ("_" + d["TF2"]) if d["TF2"] else "", d["type"].replace(" ", "-"),
                              d["experiment"], d["motif_ID"])
    entries.append((name, np.asarray(mot[i][1], float)))
for nm in jkeep:                                                        # JASPAR additions
    j = js[nm]
    entries.append((nm, np.array([list(map(float, j.counts[b])) for b in "ACGT"])))
have = {n for n, _ in entries}
for n, m in sorted(keep.items()):                                       # utility / consensus profiles
    if n not in have:
        entries.append((n, np.asarray(m, float)))

wide = [n for n, m in entries if m.shape[1] > 32]                       # the scanner supports widths 1..32
entries = [(n, m) for n, m in entries if m.shape[1] <= 32]
print("dropped %d entries wider than 32: %s" % (len(wide), wide[:4]))
assert all(1 <= m.shape[1] <= 32 for _, m in entries), "width out of range"
assert len({n for n, _ in entries}) == len(entries), "duplicate names"
print("%d entries (%d Table S1, %d JASPAR, %d utility)" % (len(entries), len(S["rep"]), len(jkeep),
                                                           len(entries) - len(S["rep"]) - len(jkeep)))

num = lambda x: ("%d" % round(x)) if abs(x - round(x)) < 1e-9 else ("%.6g" % x)
out = ["const InlinedMotif INLINED_MOTIFS[%d] =" % len(entries), "{"]
for name, m in entries:
    out += ["{", '"%s",' % name.replace('"', ""), "%d," % m.shape[1], "{"]
    for b in range(4):
        out.append("{" + ", ".join(num(x) for x in m[b]) + "},")
    out += ["}", "},"]
out[-1] = "}"                                                           # last entry without a trailing comma
out += ["};", "", "const int INLINED_MOTIFS_COUNT = %d;" % len(entries)]

src = open(SRC).read().split("\n")
start = next(i for i, l in enumerate(src) if l.startswith("const InlinedMotif INLINED_MOTIFS["))
end = next(i for i, l in enumerate(src) if l.startswith("const int INLINED_MOTIFS_COUNT = "))
print("replacing lines %d..%d of %d" % (start + 1, end + 1, len(src)))
open(SRC, "w").write("\n".join(src[:start] + out + src[end + 1:]))
pickle.dump([n for n, _ in entries], open("/tmp/new_table_names.pkl", "wb"))
print("written")
