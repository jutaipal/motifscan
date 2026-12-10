"""Runnable examples for tss_motif. Creates a small synthetic data set in ./example_data (if missing) and
runs every function on it.

    python examples/run_examples.py

Example files (all synthetic, random sequence):
    genome.fa            2 chromosomes (chr1 300 kb, chr2 100 kb) with N-runs
    reads.fa             5,000 reads of 150-400 bp, TSS position in the header as ..._pos_N (0-based)
    peaks.narrowPeak     500 ATAC-like peaks (ENCODE narrowPeak, summit offset in column 10)
    repeats.bed          200 "repeat" regions to exclude
    background_reads.txt 5,000 random reads, one per line (background for motif mining)
"""
import os
import random
import time

import numpy as np
import tss_motif as tm

D = "example_data"


def make_data():
    os.makedirs(D, exist_ok=True)
    rnd = random.Random(1)
    sp1 = "GGGGCGGGG"                                # planted SP1-like sites, so there is something to find
    with open(os.path.join(D, "genome.fa"), "w") as f:
        for name, L in (("chr1", 300_000), ("chr2", 100_000)):
            s = list("".join(rnd.choice("ACGT") for _ in range(L)))
            for _ in range(300):
                p = rnd.randrange(L - 10); s[p:p + 9] = sp1
            a = rnd.randrange(L - 5000); s[a:a + 5000] = "N" * 5000
            s = "".join(s)
            f.write(">%s\n" % name)
            for i in range(0, L, 60):
                f.write(s[i:i + 60] + "\n")
    with open(os.path.join(D, "reads.fa"), "w") as f:
        for i in range(5000):
            L = rnd.randint(150, 400); tss = L // 2
            s = list("".join(rnd.choice("ACGT") for _ in range(L)))
            if rnd.random() < 0.3:                   # SP1 sites enriched just upstream of the TSS
                p = tss - rnd.randint(20, 60); s[p:p + 9] = sp1
            f.write(">read%d_pos_%d\n%s\n" % (i, tss, "".join(s)))
    with open(os.path.join(D, "peaks.narrowPeak"), "w") as f:
        for i in range(500):
            ch, L = rnd.choice([("chr1", 300_000), ("chr2", 100_000)])
            a = rnd.randrange(L - 2000); w = rnd.randint(150, 1500)
            f.write("%s\t%d\t%d\tpeak%d\t100\t.\t5.0\t10.0\t8.0\t%d\n" % (ch, a, a + w, i, rnd.randrange(w)))
    with open(os.path.join(D, "repeats.bed"), "w") as f:
        for i in range(200):
            ch, L = rnd.choice([("chr1", 300_000), ("chr2", 100_000)])
            a = rnd.randrange(L - 1000)
            f.write("%s\t%d\t%d\trepeat%d\n" % (ch, a, a + rnd.randint(50, 800), i))


def p(path):
    return os.path.join(D, path)


if not os.path.exists(p("genome.fa")):
    make_data()
if not os.path.exists(p("background_reads.txt")):
    rb = random.Random(2)
    with open(p("background_reads.txt"), "w") as f:
        for i in range(5000):
            f.write("".join(rb.choice("ACGT") for _ in range(rb.randint(150, 400))) + "\n")

SP1 = "MA0079.5_SP1"
print("tss_motif: %d motifs, e.g. %s" % (len(tm.motif_names()), tm.motif_names()[:2]))

# ---------------------------------------------------------------------------- 1. TSS-aligned motif matrices
print("\n1. scan_tss: SP1 and two other motifs around the TSS of 5,000 reads")
t = time.time()
r = tm.scan_tss(p("reads.fa"), posbase=0, motifs=[SP1, "MA0090.4_TEAD1", "MA0039.5_KLF4"], frac=0.85,
                window=100, hits=True)
print("   %.2f s; matrices %s (motifs x strands x positions), positions %d..%d"
      % (time.time() - t, r["raw"].shape, r["positions"][0], r["positions"][-1]))
row = r["raw"][0, 0]                                  # SP1, + strand
best = r["positions"][np.argsort(row)[::-1][:5]]
print("   SP1 + strand: %d hits, most hits at positions %s (planted at -60..-20)"
      % (row.sum(), sorted(int(x) for x in best)))
for i, name in enumerate(r["motifs"]["name"]):
    print("   %-16s cutoff %6.3f  hits + %5d  - %5d" % (name, r["motifs"]["cutoff"][i], r["motifs"]["hits_plus"][i],
                                                       r["motifs"]["hits_minus"][i]))
print("   summary:", {k: r["summary"][k] for k in ("reads_total", "reads_kept", "skipped_non_ACGT")})
print("   first hit records:", r["hits"][:3])

# per-motif cutoffs: fraction for one motif, absolute log10 score for another
r2 = tm.scan_tss(p("reads.fa"), posbase=0, motifs=[SP1, "MA0090.4_TEAD1"], frac=0.85,
                 frac_cutoffs={"MA0090.4_TEAD1": 0.95}, score_cutoffs={SP1: 8.0})
print("   per-motif cutoffs:", {n: round(float(c), 3) for n, c in zip(r2["motifs"]["name"], r2["motifs"]["cutoff"])})

# ---------------------------------------------------------------------------- 2. genome-wide motif hits
print("\n2. scan_genome: SP1 hits in the whole genome, then only in peaks, then peaks minus repeats")
for label, kw in (("whole genome", {}),
                  ("peaks", dict(regions=p("peaks.narrowPeak"))),
                  ("peak summits +-100", dict(regions=p("peaks.narrowPeak"), summit=100)),
                  ("peaks minus repeats", dict(regions=p("peaks.narrowPeak"), exclude=p("repeats.bed"))),
                  ("genome minus repeats", dict(exclude=p("repeats.bed")))):
    g = tm.scan_genome(p("genome.fa"), motifs=[SP1], frac=0.9, **kw)
    print("   %-22s %5d hits in %7d ACGT bases scanned" % (label, len(g["hits"]), g["summary"]["acgt_bases_scanned"]))
h = g["hits"][:3]
print("   hit records (chrom index, 0-based start, motif index, strand, score):", h.tolist())
print("   as BED lines:", ["%s\t%d\t%d\t%s\t%.2f\t%s" % (g["chroms"][x["chrom"]], x["start"],
                         x["start"] + tm.motif_widths()[tm.motif_names().index(SP1)], SP1, x["score"],
                         "+-"[x["strand"]]) for x in h])

# ---------------------------------------------------------------------------- 3. k-mer counts
print("\n3. count_kmers: 9-mers genome-wide vs in peaks, gapped k-mers")
c_all = tm.count_kmers(p("genome.fa"), k=9)
c_pk = tm.count_kmers(p("genome.fa"), k=9, regions=p("peaks.narrowPeak"), exclude=p("repeats.bed"))
for name, c in (("genome", c_all), ("peaks-repeats", c_pk)):
    top = np.argsort(c["counts"])[::-1][:3]
    print("   %-14s total %8d k-mers, top: %s" % (name, c["total"],
          list(zip(tm.kmer_strings(top, 9), c["counts"][top].tolist()))))
i = int(np.flatnonzero(np.array(tm.kmer_strings(np.arange(4 ** 9), 9)) == "GGGGCGGGG")[0])
print("   GGGGCGGGG frequency: genome %.2e, peaks %.2e" % (c_all["counts"][i] / c_all["total"],
                                                         c_pk["counts"][i] / c_pk["total"]))
g8 = tm.count_kmers(p("reads.fa"), k=8, gap_position=4, gap_length=3, non_acgt="skip")
top = np.argsort(g8["counts"])[::-1][:3]
print("   gapped 8-mers in reads (4 bases, 3-base gap, 4 bases):",
      list(zip(tm.kmer_strings(top, 8, 4, 3), g8["counts"][top].tolist())))
print("   summary:", {k: c_pk["summary"][k] for k in ("mask", "mask_intervals", "mask_bp", "acgt_bases_counted")})

# ---------------------------------------------------------------------------- 4. seeds for motif mining
print("\n4. find_seeds: local maximum k-mers in peaks vs the rest of the genome, and vs a trinucleotide model")
for label, kw in (("peaks vs rest of genome", dict(background=p("genome.fa"), background_exclude=p("peaks.narrowPeak"))),
                  ("peaks vs order-2 Markov", dict(background=None, markov_order=2))):
    r = tm.find_seeds(p("genome.fa"), min_k=6, max_k=9, count_threshold=20, signal_regions=p("peaks.narrowPeak"),
                      top=5, **kw)
    s = r["seeds"]
    print("   %-24s %s" % (label, [(s["kmer"][i], int(s["signal"][i]), round(float(s["excess"][i])))
                                   for i in range(len(s["kmer"]))]))
# ---------------------------------------------------------------------------- 5. de novo motifs
print("\n5. autoseed: de novo motifs in the reads (SP1 sites planted in 30 %) vs random background reads")
t0 = time.time()
a = tm.autoseed(p("reads.fa"), p("background_reads.txt"), min_k=5, max_k=8, top_n=10, count_threshold=20)
for m in a["motifs"]:
    print("   %-28s seed %-12s -> %-14s TF class guess %s, sites signal %d / background %d" % (
          m["name"], m["original_seed"], m["refined_seed"], m["tf"]["tf_name"],
          m["refined_counts"]["signal"], m["refined_counts"]["background"]))
print("   %d motifs, %d seeds rejected, %.1f s; first motif counts (rows A C G T):" % (
      len(a["motifs"]), len(a["rejected"]), time.time() - t0))
if a["motifs"]:
    print("\n".join("      " + " ".join("%5.0f" % v for v in row) for row in a["motifs"][0]["counts"]))
    s = tm.motif_similarity(a["motifs"][0]["counts"], a["motifs"][0]["counts"][::-1, ::-1])["gapped"]
    print("   similarity of motif 1 to its reverse complement: %.3f" % s)
    bm = a["motifs"][0]["best_match"]                 # bestmotif-type annotation (gapped 8-mers), also in the SVG
    print("   best database match of motif 1: %s (similarity %.2f)" % (
          "NO MATCH" if bm["no_match"] else bm["best"], bm["score"]))
    # a["merged_svg"] is the logo figure as text; write it yourself if you want a file

# ---------------------------------------------------------------------------- 6. generative model v1
print("\n6. generative model: fit on the reads, generate 5,000 sequences, compare with the real reads")
if a["motifs"]:
    M = tm.fit_generative_model(p("reads.fa"), a["motifs"], markov_order=2, null_sequences=2000)
    G = tm.generate_sequences(M, 5000, seed=1)
    c = tm.compare_sequences(p("reads.fa"), G, M, k_values=(2, 4, 6))
    print("   k-mer spectrum correlation (log freq):", {k: round(v["r"], 3) for k, v in c["kmers"].items()})
    for name, st in c["sites"].items():
        print("   %-28s sites per sequence: real %.3f, generated %.3f" % (
              name, st["real"]["per_sequence"], st["generated"]["per_sequence"]))
    print("   first generated sequence:", G["sequences"][0][:60], "... sites:", G["sites"][0])

# ---------------------------------------------------------------------------- 7. GC/CpG-matched background
print("\n7. gc_matched_background: genome windows matched to the peaks in GC and CpG")
bg = tm.gc_matched_background(p("genome.fa"), p("peaks.narrowPeak"), per_region=2, seed=1)
print("   %d background windows for %d peaks" % (sum(len(v[0]) for v in bg["regions"].values()), 500))

# ---------------------------------------------------------------------------- 8. motifs from model attributions
print("\n8. attribution_motifs: motifs from model attributions (here synthetic, with a toy model)")
rng = np.random.default_rng(3)
N, L = 2000, 100
seq = rng.choice(np.frombuffer(b"ACGT", np.uint8), size=(N, L))
contrib = rng.normal(0, 0.05, size=(N, L))        # per-base attribution of the observed base (DeepLIFT, ISM, ...)
for core, frac, value in ((b"ACCGGAAGT", 0.4, 1.0), (b"TTGCGCAA", 0.3, -1.0)):   # activator, repressor
    for i in np.flatnonzero(rng.random(N) < frac):
        q = rng.integers(10, L - 20)
        seq[i, q:q + len(core)] = np.frombuffer(core, np.uint8)
        contrib[i, q:q + len(core)] += value
seqs = [r.tobytes().decode() for r in seq]


def toy_model(x):
    """one-hot (n, 4, L) -> output: +1 per ACCGGAAGT, -1 per TTGCGCAA (a stand-in for a trained network,
    e.g. lambda x: net(torch.tensor(x)).detach().numpy())"""
    s = ["".join("ACGT"[j] for j in r.argmax(0)) for r in x]
    return np.array([v.count("ACCGGAAGT") + v.count("ACTTCCGGT") - v.count("TTGCGCAA") for v in s], float)


t0 = time.time()
r = tm.attribution_motifs(seqs, contrib, sign="both", min_k=6, max_k=8, top_n=20, model=toy_model)
for side in ("positive", "negative"):
    for m in r[side]["motifs"]:
        print("   %-8s %-14s model effect %+.2f%s, reads vs model motif similarity %.2f%s  best match %s" % (
              side, m["refined_seed"], m["model_effect"], "  (opposite sign: not an activator)" if m["sign_conflict"] else "",
              m["model_similarity"], " (DIFFERENT)" if m["model_differs"] else "",
              "NO MATCH" if m["best_match"]["no_match"] else m["best_match"]["best"][:30]))
print("   %.1f s; with real data: x, s = tm.load_attributions('shap.h5'); tm.attribution_motifs(x, s, ...)"
      % (time.time() - t0))

# ---------------------------------------------------------------------------- 9. keep features, randomize the rest
print("\n9. keep_features: keep motif matches, redraw the other bases (genint -keepfeatures)")
K = tm.keep_features(seqs, [r["positive"]["motifs"][0]["counts"]], threshold="fixed", randomize="dinucleotide_shuffle")
print("   %d of %d reads with a kept match; read 1 before / after:\n   %s\n   %s" % (
      sum(1 for f in K["features"] if f), len(seqs), seqs[0][:60], K["sequences"][0][:60]))
# ---------------------------------------------------------------------------- 10. known motifs, same sequences
print("\n10. known motifs on the same sequences (mode='both'), and motifs as convolution filters")
A = tm.autoseed(p("reads.fa"), p("background_reads.txt"), min_k=5, max_k=8, top_n=10, count_threshold=20,
                threads=2, adm=False, svg=False, mode="both", known_top=5)
print("   de novo %d motifs; known table, top by z:" % len(A["motifs"]))
for row, dn in zip(A["known"]["table"], A["known"]["denovo_match"]):
    print("   %-38s fold %5.2f  z %7.1f  sites %5d/%-5d  de novo %s" % (
          row["name"][:38], row["fold"], row["z"], row["signal"], row["background"], dn or "-"))
K2 = tm.known_motifs(p("reads.fa"), p("background_reads.txt"),
                     motifs=[("my_motif", A["motifs"][0]["counts"])], threads=2)
print("   own matrix: fold %.2f, z %.1f" % (K2["table"]["fold"][0], K2["table"]["z"][0]))
F = tm.pwm_filters([m["counts"] for m in A["motifs"]] or [tm.motif_db_matrix(SP1)], width=15, strands=2, scale=0.1)
print("   pwm_filters -> %s log-odds filters (both strands) for a model's first layer" % (F.shape,))

print("\nAll examples ran.")
