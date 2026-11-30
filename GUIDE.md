# tss_motif user guide

TF motif scanning and k-mer counting for sequencing reads and whole genomes. The scanning engine is the C code
from localmax-motif / bestmotif (2-bit bitstream encoding, log-ratio PWMs) with 1,260 inlined HT-SELEX,
CAP-SELEX, Methyl-HT-SELEX and JASPAR motifs. Everything is driven from Python and returns NumPy arrays;
nothing is written to disk unless you do it yourself.

| Function | What it does | Typical input |
|---|---|---|
| `scan_tss` | motif hits as position x motif matrices aligned on the TSS of each read | reads with `pos_N` in the header |
| `scan_genome` | every motif hit in genome coordinates | chromosomes, contigs, any long sequence |
| `count_kmers` | gapped or ungapped k-mer counts | reads or genomes |
| region masks | restrict `scan_genome` / `count_kmers` to BED regions (peaks, promoters) and/or exclude regions (repeats, blacklist) | BED / narrowPeak files |

---

## 1. Installation

Needs Python 3.8+, NumPy and a C compiler (gcc or clang; on macOS run `xcode-select --install` once).

```bash
python3 -m venv ~/venvs/tss && source ~/venvs/tss/bin/activate     # recommended: a separate environment
pip install "git+https://github.com/jutaipal/motifscan.git"        # from GitHub
# or, from a downloaded/unzipped copy of the repository:
pip install ./motifscan
```

Check:
```bash
python -c "import tss_motif as tm; print(len(tm.motif_names()), 'motifs')"     # 1260 motifs
```

The original command-line program is still available (same results as `scan_tss`):
```bash
gcc -O3 -march=native -pthread -o tss_motif_heatmap src/tss_motif_heatmap_v2.c -lm   # Apple Silicon: omit -march=native
./tss_motif_heatmap -h
```

## 2. Quick start: run the examples

```bash
cd motifscan
python examples/run_examples.py
```
This creates a small synthetic data set in `example_data/` (a 400 kb genome, 5,000 reads, 500 narrowPeak
peaks, 200 repeat regions) and runs every function on it in about one second. Read the script alongside this
guide; every call below appears there.

---

## 3. Concepts

**Motifs.** `tm.motif_names()` lists the 1,260 motif names (database order), `tm.motif_widths()` their widths
(6-31 bp). Motifs are selected by exact name. Count matrices are normalised and converted to log10 ratios
`log10((f + 0.0001) / (1.0001 - f))`; the score of a site is the sum over its columns.

**Cutoffs.** For each motif, `min` and `max` are the lowest and highest possible scores.
- `frac=F` (default 0.8): cutoff = `min + F * (max - min)`; F = 1 accepts only the best possible sequence.
- `score=S`: a fixed log10-ratio cutoff for all motifs.
- Per motif: `frac_cutoffs={"NAME": 0.9}` and/or `score_cutoffs={"NAME": 7.5}` override the global value.
A site is a hit when `score >= cutoff`. The cutoff actually used is reported in the result's `motifs` table.

**Strands.** Both strands are always scanned; the minus strand uses the reverse complement of the PWM on the
same sequence, so minus-strand hits have the same coordinates as plus-strand hits.

**Coordinates.** Genome positions are 0-based; intervals are half-open `[start, end)` as in BED. A
`scan_genome` hit at `start` covers `start .. start + width - 1`.

**Sequence handling.** FASTA records may be multi-line; lowercase is treated as uppercase. Any base other than
A/C/G/T (N, IUPAC codes) breaks the sequence: no motif or k-mer is counted across it.

**Exactness.** The early-exit speed-up skips a position only when the best possible remaining score cannot reach
the cutoff; all reported scores are computed by the original code. Results are identical with and without it
(see `tests/`).

---

## 4. `scan_tss`: motif matrices around transcription start sites

```python
import tss_motif as tm
r = tm.scan_tss("reads.fa", posbase=0, motifs=["MA0079.5_SP1", "MA0090.4_TEAD1"], frac=0.85,
                window=100, hits=True)
```

**Input FASTA.** One read per record; the TSS (+1 base) is given by the last `pos_N` in the header, e.g.
`>read17_pos_250`. `posbase=0` if N is a 0-based index into the read, `posbase=1` if 1-based. Reads are skipped
(and counted in the summary) if they contain a non-ACGT base, have no `pos_N`, are longer than 1,000 bp, or the
TSS lies outside the read. `pos=N` forces the same TSS position for all reads.

| Parameter | Default | Meaning |
|---|---|---|
| `fasta` | | path to reads |
| `posbase` | required | 0 or 1, see above |
| `motifs` | all 1,260 | list of exact motif names |
| `frac` / `score` | frac 0.8 | global cutoff (use one) |
| `frac_cutoffs` / `score_cutoffs` | none | per-motif cutoffs, `{name: value}` |
| `pos` | none | force TSS position for all reads |
| `window` | all positions | keep positions -N..+N only |
| `threads` | all CPUs | |
| `hits` | False | also return every individual hit (can be very large) |

**Result** (a dict). Matrices have shape `(motifs, 2 strands, positions)`; strand 0 = +, 1 = -.

| Key | Content |
|---|---|
| `positions` | column labels: position of the motif centre relative to the TSS (-1, +1, ... there is no 0) |
| `rows` | row names `NAME_+`, `NAME_-` (rows of the matrices reshaped to `motifs*2`) |
| `raw` | number of hits whose motif centre is at that position |
| `potential` | number of reads in which a full motif fits at that position |
| `site` | `raw / potential` (NaN where potential is 0) |
| `row` | `site` divided by the mean of its row |
| `total` | `site` divided by the mean over all rows |
| `motifs` | table: name, width, min_score, max_score, cutoff, hits_plus, hits_minus |
| `summary` | read counts (total, kept, skipped by reason), first/last position, ... |
| `hits` | (if `hits=True`) structured array: `rid` read index, `ms` = motif index*2 + strand, `pos` centre position label, `score` |
| `reads` | (if `hits=True`) rid, FASTA header, length, 0-based TSS of every kept read |

Example: plot SP1 hits on the + strand
```python
import matplotlib.pyplot as plt
plt.plot(r["positions"], r["site"][0, 0]); plt.xlabel("position relative to TSS"); plt.ylabel("hits per read")
```
Save as tables (same layout as the CLI output):
```python
import pandas as pd
pd.DataFrame(r["raw"].reshape(len(r["rows"]), -1), index=r["rows"], columns=r["positions"]).to_csv("raw.tsv", sep="\t")
```

## 5. `scan_genome`: motif hits in chromosomes

```python
g = tm.scan_genome("hg38.fa", motifs=["MA0079.5_SP1"], frac=0.9, threads=16)
g = tm.scan_genome("hg38.fa", motifs=["MA0079.5_SP1"], frac=0.9, regions="atac_peaks.narrowPeak")
```

| Parameter | Default | Meaning |
|---|---|---|
| `fasta` | | genome FASTA (any number of records) |
| `motifs`, `frac`, `score`, `frac_cutoffs`, `score_cutoffs` | | as in `scan_tss` |
| `regions`, `exclude`, `pad`, `summit` | none | region mask, see section 7 |
| `tile` | 10,000 | internal work unit (1-32,000); does not change results |
| `threads` | all CPUs | |
| `sort` | True | sort hits by chromosome, start, motif, strand |

**Result**

| Key | Content |
|---|---|
| `hits` | structured array: `chrom` (index into `chroms`), `start` (0-based), `motif` (index into `motifs` table), `strand` (0 +, 1 -), `score` |
| `chroms` | chromosome names (first word of each FASTA header) |
| `motifs` | table: name, width, min_score, max_score, cutoff |
| `summary` | records, bases, ACGT bases scanned, tiles, hit count, region-mask information |

Write hits as a BED file:
```python
import numpy as np
w = np.array(g["motifs"]["width"])[g["hits"]["motif"]]
with open("hits.bed", "w") as f:
    for h, wi in zip(g["hits"], w):
        f.write("%s\t%d\t%d\t%s\t%.3f\t%s\n" % (g["chroms"][h["chrom"]], h["start"], h["start"] + wi,
                g["motifs"]["name"][h["motif"]], h["score"], "+-"[h["strand"]]))
```
Hit numbers grow quickly with lower cutoffs and more motifs (all motifs at `frac=0.8` give roughly 4 hits per
bp, i.e. billions genome-wide). For whole genomes, select motifs or use strict cutoffs.

## 6. `count_kmers`: gapped and ungapped k-mers

```python
c = tm.count_kmers("hg38.fa", k=12)                                     # ungapped 12-mers, both strands
c = tm.count_kmers("reads.fa", k=8, gap_position=4, gap_length=5)       # NNNNnnnnnNNNN
```
Uses `count_kmers()` from localmax-motif unchanged.

| Parameter | Default | Meaning |
|---|---|---|
| `k` | | number of counted bases; table has 4^k entries |
| `gap_position` | 0 | bases before the gap (1..k-1) for gapped k-mers |
| `gap_length` | 0 | skipped bases; `k + gap_length <= 32` |
| `both_strands` | True | also count the reverse complement (as localmax-motif) |
| `non_acgt` | "split" | "split": count within ACGT stretches; "skip": drop any record (or region) containing a non-ACGT base, as localmax-motif does for reads |
| `regions`, `exclude`, `pad`, `summit` | none | region mask, see section 7 |
| `threads`, `tile`, `max_memory_gb` | | each thread keeps its own table (8 bytes x 4^k); threads are reduced to fit `max_memory_gb` (default 8) |

**Result**: `counts` (uint64 array of length 4^k), `total` (number of k-mers counted), `summary`.
The index of a k-mer is its 2-bit code (A=0, C=1, G=2, T=3, first base in the highest bits).
`tm.kmer_strings(indices, k, gap_position, gap_length)` converts indices to strings, with `n` for gap bases:
```python
import numpy as np
top = np.argsort(c["counts"])[::-1][:10]
for s, n in zip(tm.kmer_strings(top, 8, 4, 5), c["counts"][top]): print(s, n)   # e.g. GGGGnnnnnCCCC 1234
freq = c["counts"] / c["total"]
```
Memory: k = 12 needs 128 MB per table, k = 13 512 MB, k = 14 2 GB; k > 14 is impractical with direct tables.

## 7. Region masks: peaks, promoters, repeats

`scan_genome` and `count_kmers` accept:

| Parameter | Meaning |
|---|---|
| `regions` | BED file(s) of regions to use. Only motif sites / k-mers lying **entirely** inside a region are counted. |
| `exclude` | BED file(s) of regions to remove. With `regions`: regions minus exclude. Alone: whole genome minus exclude. |
| `pad=N` | extend every region by N bases on both sides (applied before `exclude`) |
| `summit=N` | use the window `summit - N .. summit + N` (2N+1 bases) instead of the whole region; summit = narrowPeak column 10 (offset from start). Lines without a summit (missing or -1) use the region midpoint. |

Rules
- **File format:** BED (tab-separated `chrom start end ...`, 0-based, end exclusive). BED3, BED6, ENCODE
  `narrowPeak` and `broadPeak` all work; extra columns are ignored (except column 10 with `summit`). Gzipped
  files (`.gz`) are read directly. Lines starting with `#`, `track` or `browser` are skipped. A list of files
  is combined.
- **Overlaps:** overlapping or touching regions are merged, so no base is counted twice. Strand is ignored
  (both strands are always scanned/counted).
- **Chromosome names** must match the first word of the FASTA headers (`chr1` vs `1`!). The summary lists
  `mask_chromosomes_not_in_fasta`; check it is empty, or only contains contigs you do not care about.
- **Summary keys:** `mask` ("regions" or "exclude only"), `regions_read`, `exclude_read`, `mask_intervals`,
  `mask_bp` (bases in the final mask, before clipping to chromosome ends) or `excluded_bp`,
  `fasta_records_not_in_mask`, and `acgt_bases_scanned` / `acgt_bases_counted` (bases actually used).

Examples
```python
peaks, rep = "atac_peaks.narrowPeak.gz", "rmsk.bed.gz"
tm.count_kmers("hg38.fa", k=10, regions=peaks)                          # k-mers in open chromatin
tm.count_kmers("hg38.fa", k=10, regions=peaks, summit=100)              # +-100 bp around summits
tm.count_kmers("hg38.fa", k=10, regions=peaks, exclude=rep)             # peaks without repeats
tm.count_kmers("hg38.fa", k=10, exclude=[rep, "blacklist.bed"])         # genome background without repeats
tm.count_kmers("hg38.fa", k=10, regions="promoters.bed", pad=200)       # promoters, widened
tm.scan_genome("hg38.fa", motifs=["MA0079.5_SP1"], regions=peaks, exclude="blacklist.bed")
```

Comparing a test set with a background:
```python
fg = tm.count_kmers("hg38.fa", k=8, regions=peaks, exclude=rep)
bg = tm.count_kmers("hg38.fa", k=8, exclude=rep)
ratio = (fg["counts"] + 1) / fg["total"] / ((bg["counts"] + 1) / bg["total"])
best = np.argsort(ratio)[::-1][:20]; print(list(zip(tm.kmer_strings(best, 8), ratio[best].round(2))))
```

### Making the BED files

Region files usually come from standard tools; BAM files hold reads, not regions, so call peaks first.

```bash
# ATAC-seq / ChIP-seq peaks from a BAM file (MACS3; paired-end ATAC shown) -> NAME_peaks.narrowPeak
macs3 callpeak -t sample.bam -f BAMPE -g hs -n sample --keep-dup all -q 0.01

# promoters (TSS -500..+500) from a GENCODE GTF
zcat gencode.annotation.gtf.gz | awk -F'\t' '$3=="gene"{t=($7=="+")?$4-1:$5-1; s=t-500; if(s<0)s=0;
    print $1"\t"s"\t"t+500}' > promoters.bed

# repeats from the UCSC RepeatMasker table (rmsk.txt.gz from the UCSC download site)
zcat rmsk.txt.gz | cut -f6-8 > repeats.bed

# ENCODE blacklist: hg38-blacklist.v2.bed.gz from github.com/Boyle-Lab/Blacklist (used as-is)
```
Equivalent without masks: `bedtools getfasta -fi hg38.fa -bed regions.bed > regions.fa` and then
`count_kmers("regions.fa", ...)` (merge overlapping regions first with `bedtools merge`).

---

## 8. Performance

Measured on one 2.3 GHz Xeon core, all 1,260 motifs, `frac=0.9`:

| Task | Time |
|---|---|
| `scan_tss`, 100,000 reads x 150 bp | 90 s per thread (45 s on 2 threads); scales with threads |
| `scan_genome`, 2 Mb | 13 s per thread (about 5.5 h CPU for 3.1 Gb; use many threads or fewer motifs) |
| `count_kmers`, 20 Mb, k = 12, both strands | 0.45 s (whole human genome about 1-2 min) |

Lower cutoffs are slower (more positions pass the early exit) and give many more hits. A single motif takes
about 1.5 min per human genome on one thread, most of it reading and encoding the FASTA.

## 9. Tests

```bash
gcc -O3 -march=native -pthread -o /tmp/tss_cli src/tss_motif_heatmap_v2.c -lm
python tests/test_vs_cli.py /tmp/tss_cli /tmp/t1   # scan_tss == command-line program (all outputs)
python tests/test_genome.py /tmp/t2                # scan_genome == brute force, all tile sizes / threads
python tests/test_kmers.py /tmp/t3                 # count_kmers == brute force (gaps, strands, tiles)
python tests/test_regions.py /tmp/t4               # region masks == brute-force base mask
```
Each prints PASS/FAIL. `tests/asan_harness.c` runs the C functions under AddressSanitizer.

## 10. Troubleshooting

| Problem | Cause / fix |
|---|---|
| `ImportError: compiled library _core not found` | the C part did not build: install a compiler, reinstall with `pip install -v ...` to see the error |
| `motif name not found` | names must match exactly; search with `[n for n in tm.motif_names() if "SP1" in n]` |
| region mask gives no hits/k-mers | chromosome names differ between BED and FASTA (`chr1` vs `1`); see `mask_chromosomes_not_in_fasta` |
| `MemoryError` in `count_kmers` | 4^k table too large; lower k or raise `max_memory_gb` |
| process killed / out of memory in scans | too many hits (`hits=True`, low cutoffs, many motifs); select motifs or raise the cutoff |
| reads missing in `scan_tss` | see `summary`: non-ACGT bases, no `pos_N`, > 1,000 bp, TSS outside read |

## 11. Data sources

20 motifs (names starting `MA`) are from JASPAR (CC BY 4.0); their original references are listed in
`src/tss_motif_heatmap_v2.c` above the motif table. The other motifs are HT-SELEX, CAP-SELEX and
Methyl-HT-SELEX models.
