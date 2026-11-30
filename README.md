# tss_motif

**Documentation: [docs/GUIDE.md](docs/GUIDE.md)** — installation, all functions and parameters, region masks
(peaks / promoters / repeats), examples. Runnable examples: `python examples/run_examples.py`.

TF motif scanning (inlined HT-/CAP-SELEX + JASPAR PWM database, 1,260 motifs). C core, NumPy interface.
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

# restrict genome scans / k-mer counts to BED regions (peaks, promoters) and/or exclude regions (repeats)
tm.count_kmers("hg38.fa", k=10, regions="peaks.narrowPeak", exclude="repeats.bed", summit=100)
tm.scan_genome("hg38.fa", motifs=["MA0079.5_SP1"], regions="promoters.bed", pad=200)
```
Cutoffs: global `frac` (min + frac*(max-min), default 0.8) or `score`; per-motif overrides with
`frac_cutoffs` / `score_cutoffs`. Low cutoffs over many motifs can give billions of hits (memory).

## Tests
    python tests/test_vs_cli.py ./tss_motif_heatmap /tmp/tw   # scan_tss == CLI (matrices, hits, summary)
    python tests/test_genome.py /tmp/gw                        # scan_genome == brute force, all tile sizes
    python tests/test_kmers.py /tmp/kw                         # count_kmers == brute force (gaps, strands, tiles)
    python tests/test_regions.py /tmp/rw                       # region masks == brute-force base mask
