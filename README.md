# tss_motif

**Documentation: [docs/GUIDE.md](docs/GUIDE.md)** — installation, all functions and parameters, region masks
(peaks / promoters / repeats), examples. Runnable examples: `python examples/run_examples.py`.

TF motif scanning (inlined HT-/CAP-SELEX + JASPAR PWM database, 1,260 motifs), k-mer counting, de novo motif
mining (localmax-motif, seedextender, motifsimilarity and autoseed in one library, nothing written to disk) and a
first generative sequence model. C core, NumPy interface. Version 1.0.1; changes in [CHANGES.md](CHANGES.md).
Lab-internal; licensing to be decided. JASPAR profile references are listed in the C source above the motif table.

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
tm.autoseed("hg38.fa.gz", "hg38.fa.gz", signal_regions="promoters.bed", background_regions=bg["regions"],
            seed_sort="excess")                  # genomic regions: CpG correction "local" by default
#   dinucleotide_correction=False / "site" / "local", dinucleotide_table=4x4 counts, local_prior=200

# motifs from model attributions (DeepLIFT/DeepSHAP, chromBPNet .h5): activators and repressors, no seqlets
x, s = tm.load_attributions("shap.h5"); r = tm.attribution_motifs(x, s, sign="both", threads=8)
#   ISM scores worked better than DeepLIFT; model=f (one-hot -> output) adds each motif's in silico effect

# generative model v1: Markov background + measured motif sites; compare real vs generated
M = tm.fit_generative_model("peaks.fa", a["motifs"], markov_order=2)
G = tm.generate_sequences(M, 50000, seed=1)
tm.compare_sequences("peaks.fa", G, M)["kmers"][6]["r"]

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
    python tests/test_bestmotif_vs_cli.py BESTMOTIF q1.pfm q2.pfm          # best_motif == bestmotif
