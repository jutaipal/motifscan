# tss_motif

**Documentation: [docs/GUIDE.md](docs/GUIDE.md)** — installation, all functions and parameters, region masks
(peaks / promoters / repeats), examples. Runnable examples: `python examples/run_examples.py`.

TF motif scanning (inlined HT-/CAP-SELEX + JASPAR PWM database, 1,987 motifs), k-mer counting, de novo motif
mining (localmax-motif, seedextender, motifsimilarity and autoseed in one library, nothing written to disk) and a
first generative sequence model. C core, NumPy interface. Version 1.10.0; changes in [CHANGES.md](CHANGES.md).
Lab-internal; licensing to be decided. JASPAR profile references are listed in the C source above the motif table.

## Theoretical basis

Motif mining follows three principles. Each one is a statement about how binding sites are distributed in sequence space.

**Local maxima (seeds).** A binding mode gives an enrichment peak in k-mer space. k-mers that partly overlap the optimal
site, or carry a mismatch, are also enriched, but less. A k-mer whose excess count (signal − scaled background) is higher
than that of every neighbour is a *local maximum*. Neighbours are k-mers one substitution away, shifted by one base, or one
base longer or shorter (compared at a length cutoff). Each independent binding mode (a monomer, a dimer with a given
spacing, a secondary specificity) gives its own local maximum. Seeds therefore represent distinct modes rather than
variants of the strongest one. This is the Autoseed approach of Nitta et al. (2015), which uses the Huddinge distance:
substitutions plus shifts.

**Multinomial PWM counting.** A PWM assumes that positions contribute independently. Under that assumption, the
distribution of bases at one position can be measured without bias from sites that match the seed at all *other*
positions (Jolma et al. 2013, Fig. 1B):
- An exact match adds to every column.
- A site with one mismatch adds only to its mismatched column.

Selecting sites by the seed then does not bias the column being measured, because that column is the only free one.
Random sequence gives background frequencies, not a motif.

The simpler approach fails: collect all sites within one mismatch of the seed, align them and count bases per
column. Each column is then counted from sites that were selected *because* they match the seed there, so the seed
comes back by construction.

In random sequence, take an 8-base seed. For every exact match there are 24 one-mismatch sites (8 positions × 3
bases). A given column is mismatched in only 3 of these 25, so it shows the seed base at 22/25 = 88 %. The flanks
come out at background. The result is a clean, specific-looking 8-base motif from sequence that contains none.

The multinomial rule counts the same column only from the exact match and the 3 sites mismatched at that column. That
gives 1 : 1 : 1 : 1, i.e. 25 % per base: no motif. The same bias inflates real motifs, making them look more specific
than the data support. An ADM is built the same way for adjacent pairs: a pair is
counted only when every other position matches (`adm_outside=0`).

**Shard extension: signal is low-dimensional, noise is not.** In experimental data, noise affects every measured
dimension. Here, sampling noise changes the count of every k-mer, so from any point in sequence space it spreads equally
in all directions: every base at every position. Noise therefore fills a high-dimensional sphere.

A PWM describes a much lower-dimensional object. Binding energy is roughly additive, so affinity falls
multiplicatively with each mismatch. Enriched sequences form a thin, elongated region along the consensus (a
"shard"), with only a few tolerated directions at each position. We therefore look for shards, not hyperspheres.

Long k-mers have low counts and so high sampling noise. Instead of smoothing over a sphere, which would mix noise into
the signal, we subtract: the count expected for a filled sphere (noise) is subtracted from the best shard (a candidate
local-maximum seed).

When a seed with excess E0 is extended by n bases, two outcomes are possible:
- If the added positions carry no information, the excess splits evenly: each extension keeps E0 / 4^n (the "sphere"
  share).
- If they carry information, one extension keeps more.

The score is therefore excess − E0 / 4^n. It is a subtraction in count units, so it can be compared directly with
Poisson noise: an extension must exceed it by z standard deviations.

**Why subtraction rather than division.** Enrichment is naturally a ratio (signal / background, or a k-mer's count
relative to its parent's), and for perfectly measured data division is the correct choice. In that case it also finds
the same local maxima as subtraction. With sampling noise the two behave very differently:
- A ratio of small counts is dominated by noise: 3 vs 0 counts is an "infinite" enrichment. Ratios therefore favour
  rare, long, noisy k-mers.
- A difference is in count units. Its noise grows only as the square root of the counts, so it can be tested directly
  against Poisson error, and a few chance counts cannot produce a large value.

Excess counts are used throughout (seeds, extension, refinement) for this reason. The chosen extension is the local maximum of this
score on the graph of k-mers that contain the seed. This is the same local-maximum principle as above, applied along
the seed's own extensions: the longest extension that still carries information. It is one pass with no iteration, so
the seed's core cannot drift to another binding mode. The PWM is then built once from it with the multinomial rule.

Nitta KR, Jolma A, Yin Y, et al. (2015) Conservation of transcription factor binding specificities across 600 million
years of bilateria evolution. *eLife* 4:e04837.
Jolma A, Yan J, Whitington T, et al. (2013) DNA-binding specificities of human transcription factors. *Cell*
152:327–339.

## Install
    pip install .                                   # from this folder (needs gcc)
    pip install git+https://github.com/USER/tss_motif.git

The CLI is unchanged: `gcc -O3 -march=native -pthread -o tss_motif_heatmap src/tss_motif_heatmap_v2.c -lm`

## Use
```python
import tss_motif as tm

# TSS-aligned matrices (same results as the CLI, nothing written to disk)
r = tm.scan_tss("reads.fa", posbase=0, motifs=None, frac=0.8, hits=True,
                frac_cutoffs={"NAME_A": 0.9}, score_cutoffs={"NAME_B": 6.0})
r["raw"], r["potential"], r["site"], r["row"], r["total"]   # motifs x 2 strands x positions (NaN = NA)
r["positions"], r["rows"], r["motifs"], r["summary"], r["hits"], r["reads"]

# whole chromosomes / genomes (split at non-ACGT, 10 kb tiles; results independent of tile size)
g = tm.scan_genome("hg38.fa", motifs=["NAME_A", "NAME_B"], frac=0.9)
g["hits"]   # chrom, start (0-based, + strand coords), motif, strand (0 +, 1 -), score (log10 ratio)
g["chroms"], g["motifs"], g["summary"]

# gapped / ungapped k-mer counts (localmax-motif count_kmers), reads or whole genomes
c = tm.count_kmers("hg38.fa", k=12)                                  # both strands, split at N
c = tm.count_kmers("reads.fa", k=8, gap_position=4, gap_length=5)    # AAAAnnnnnAAAA-type gapped 8-mers
c["counts"], c["total"], c["summary"]; tm.kmer_strings(indices, 8, 4, 5)

# seeds for motif mining: local maximum k-mers, signal vs background or vs a di/trinucleotide Markov model
tm.find_seeds("peaks.fa.gz", "background.fa.gz", min_k=5, max_k=8, count_threshold=100)
tm.find_seeds("promoters.fa", None, 6, 8, markov_order=2)

# extend seeds, build PWMs, compare motifs, or run the whole autoseed pipeline
e = tm.extend_seeds("peaks.fa", "background.fa", tm.find_seeds("peaks.fa", "background.fa", top=100))
m = tm.build_motifs("peaks.fa", "background.fa", ["CACGTG", "GGAAnTTCC"], mismatches=1)["motifs"]
tm.motif_similarity(m[0]["counts"], m[1]["counts"])["gapped"]
tm.best_motif(m[0]["counts"])["best"]                     # best database match (bestmotif)
a = tm.autoseed("peaks.fa", "background.fa", 5, 8, top_n=100, max_extension=4, threads=8)
a["motifs"][0]["counts"], a["motifs"][0]["tf"], a["merged_svg"]       # legacy=True: exactly as the programs
bg = tm.gc_matched_background("hg38.fa.gz", "promoters.bed", per_region=10)  # GC/CpG-matched windows (dict)
tm.autoseed("hg38.fa.gz", "hg38.fa.gz", signal_regions="promoters.bed", background_regions=bg["regions"])
#   seeds ranked by excess and count_threshold="auto" by default; CpG correction "local" for genomic regions
#   dinucleotide_correction=False / "site" / "local", dinucleotide_table=4x4 counts, local_prior=200

# prominence: height of each motif's k-mer maximum above the col joining it to a higher one (off by default)
a = tm.autoseed("peaks.fa", "background.fa", shoulder=3)       # prominence is on by default, shoulder is not
a["motifs"][0]["prominence"], a["shoulders"][0]["candidates"]   # a flank scores 0; shoulders listed separately
#   prominence="sort" orders the motifs by it, prominence=False skips it; both statistics are computed in C

# gold / silver / bronze: every motif is tiered by whether both halves of the data find it too
a = tm.autoseed("peaks.fa", "background.fa")
a["motifs"][0]["tier"]                    # gold: both halves agree, silver: only the whole run, bronze: shoulder
a = tm.autoseed("peaks.fa", "background.fa", fast=True)        # skip the two half runs, about twice as fast
#   matrices always come from the whole run; the halves only vote, and need enough peaks to be informative

# .pfme: the same matrix carrying its own uncertainty (counts, per-cell error, one stats row)
a = tm.autoseed("peaks.fa", "background.fa", pfme=True)
a["pfme"]                                 # name -> ten-line block; written beside each .pfm by write_results
#   corrected counts keep negatives; error = sqrt(sizefactor^2*signal + lambda^2*background) per cell
#   with lambda and sizefactor in the stats row the raw counts are exactly recoverable (tss_motif.pfme.raw_from)
#   prominence separates planted motifs from chance maxima in simulation, but on real peaks it orders no
#   better than the pipeline and drops distinct matched motifs, so it is a diagnostic, not a filter
#   shoulder candidates are weaker motifs on the slope of the strongest, found without their own local maximum

# motifs from model attributions (DeepLIFT/DeepSHAP, chromBPNet .h5): activators and repressors, no seqlets
x, s = tm.load_attributions("shap.h5"); r = tm.attribution_motifs(x, s, sign="both", threads=8)
#   ISM scores worked better than DeepLIFT; model=f (one-hot -> output) adds each motif's in silico effect

# generative model v1: Markov background + measured motif sites; compare real vs generated
M = tm.fit_generative_model("peaks.fa", a["motifs"], markov_order=2)
G = tm.generate_sequences(M, 50000, seed=1)
tm.compare_sequences("peaks.fa", G, M)["kmers"][6]["r"]
# ADMs (adjacent dinucleotide models) in a separate autoseed track; is the ADM better than the PWM?
[(m["refined_seed"], m["adm_better"], m["adm_note"]) for m in a["adm_motifs"]]; tm.write_results(a, "out/run1")
# genint -keepfeatures: keep motif matches, redraw the rest (model / ADM / PFM / per-read shuffles / genome windows)
K = tm.keep_features("sig.seq", [m["counts"] for m in a["motifs"]], background="bg.adm")

# restrict genome scans / k-mer counts to BED regions (peaks, promoters) and/or exclude regions (repeats)
tm.count_kmers("hg38.fa", k=10, regions="peaks.narrowPeak", exclude="repeats.bed", summit=100)
tm.scan_genome("hg38.fa", motifs=["MA0079.5_SP1"], regions="promoters.bed", pad=200)
```
Cutoffs: global `frac` (min + frac*(max-min), default 0.8) or `score`; per-motif overrides with
`frac_cutoffs` / `score_cutoffs`. Low cutoffs over many motifs can give billions of hits (memory).

## Tests
    cd tests && python -m pytest -q test_quick.py              # quick checks, synthetic data, ~10 s (also on GitHub)
    python tests/test_vs_cli.py ./tss_motif_heatmap /tmp/tw   # scan_tss == CLI (matrices, hits, summary)
    python tests/test_genome.py /tmp/gw                        # scan_genome == brute force, all tile sizes
    python tests/test_kmers.py /tmp/kw                         # count_kmers == brute force (gaps, strands, tiles)
    python tests/test_regions.py /tmp/rw                       # region masks == brute-force base mask
    python tests/test_seeds_vs_cli.py LOCALMAX bg.seq sig.seq 5 8 100 0.35   # find_seeds == localmax-motif
    python tests/test_seeds.py sig.seq bg.seq /tmp/sw          # formats, counts, Markov background
    python tests/test_extend_vs_cli.py SEEDEXTENDER bg.seq sig.seq seeds.tsv 4 100 0.35   # == seedextender
    python tests/test_motif_vs_cli.py LOCALMAX bg.seq sig.seq CACGTG GGAAnTTCC  # build_motifs == localmax-motif
    python tests/test_similarity_vs_cli.py MOTIFSIMILARITY         # motif_similarity == motifsimilarity
    python tests/test_autoseed_vs_cli.py RUN_DIR bg.seq sig.seq   # autoseed(legacy=True) == autoseed_v2.2.py
    python tests/test_motifs.py bg.seq sig.seq                     # tiling, lookahead, generative sampler
    python tests/test_background.py genome.fa peaks.narrowPeak dhs.bed   # C background builder == reference
    python tests/test_bestmotif_vs_cli.py BESTMOTIF query.pfm db_dir   # best_motif == bestmotif program
    python tests/test_attribution.py bg.seq sig.seq                # attribution_motifs (synthetic attributions)
    python tests/test_adm_vs_spacek.py SPACEK bg40.seq sig40.seq 40 CCGGAAGT   # ADMs == spacek40
    python tests/test_keepfeatures_vs_genint.py GENINT bg.pfm reads.seq 3.5 m1.pfm ...   # == genint -keepfeatures
    python tests/test_bestmotif_vs_cli.py BESTMOTIF q1.pfm q2.pfm          # best_motif == bestmotif
