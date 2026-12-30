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
| `find_seeds` | local maximum k-mers enriched in signal over a background or a Markov model (localmax-motif) | reads, regions, genomes |
| `extend_seeds` | seeds extended to longer k-mers / gapped patterns (seedextender) | seeds + the same sequences |
| `build_motifs` | PWM count matrices from IUPAC seeds, background corrected (localmax-motif motif mode) | seeds + sequences |
| `motif_similarity` | cosine similarity of two PWMs over all (gapped) k-mers (motifsimilarity) | two matrices |
| `autoseed` | the whole de novo motif pipeline (autoseed): seeds -> extension -> refined motifs, logos, TF guess | signal + background sequences |
| `gc_matched_background` | genomic background windows matched to the GC and CpG content of signal regions | genome + regions |
| `fit_generative_model`, `generate_sequences`, `compare_sequences` | generative model v1: Markov background + motif sites; real vs generated statistics | sequences + motifs |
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
python -c "import tss_motif as tm; print(len(tm.motif_names()), 'motifs')"     # 1987 motifs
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
peaks, 200 repeat regions, 5,000 background reads) and runs every function on it in about 20 seconds. Read the script alongside this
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

**Sequence files.** FASTA (multi-line records) or one sequence per line (as localmax-motif / autoseed `.seq`
files), plain or gzipped (`.gz`); the format is detected from the first character. `scan_tss` needs FASTA
(the TSS is read from the header). Lowercase is treated as uppercase. Any base other than A/C/G/T (N, IUPAC
codes) breaks the sequence: no motif or k-mer containing it is ever counted.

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
| `regions`, `exclude`, `pad`, `summit` | none | region mask, see section 12 |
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
| `regions`, `exclude`, `pad`, `summit` | none | region mask, see section 12 |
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

## 7. `find_seeds`: local maximum k-mers (seeds for motif mining)

```python
r = tm.find_seeds("peaks.fa", "background.fa", min_k=5, max_k=8, count_threshold=100)
r = tm.find_seeds("hg38.fa.gz", "hg38.fa.gz", 6, 8, signal_regions="peaks.narrowPeak",
                  background_exclude="peaks.narrowPeak")                       # peaks vs rest of genome
r = tm.find_seeds("promoters.fa", None, 6, 8, markov_order=2)                    # vs trinucleotide model
s = r["seeds"]          # columns: kmer, k, gap_position, gap_length, background, signal, excess, ...
```
This is localmax-motif's k-mer mode (Nitta et al. eLife 2015, Fig. S1) without the text output. Ungapped k-mers
of length `min_k..max_k` and gapped k-mers (gaps of 1-10 bases at the centre) are counted on both strands in
the signal and the background. A k-mer is a **local maximum** if its **excess** count
`signal - background x (signal total / background total)` is higher than that of every k-mer within one
substitution, shift or gap change, and, against k-mers one base longer or shorter, the longer one needs at least
`length_cutoff` (default 0.35) of the shorter one's excess. Subtraction, not a ratio, is used throughout: ratios
are unstable for k-mers with small background counts.

| Parameter | Default | Meaning |
|---|---|---|
| `signal`, `background` | | sequence files (FASTA or one per line, .gz ok); `background=None` needs `markov_order` |
| `min_k`, `max_k` | 5, 8 | k-mer lengths (`max_k + 10 <= 32`; memory 2 x 41 tables of 4^k counts per k) |
| `count_threshold` | 100 | minimum signal count |
| `length_cutoff` | 0.35 | see above |
| `markov_order` | none | 0, 1, 2: background = expected counts of a mono-, di- or trinucleotide Markov model, fitted on `background` if given, otherwise on the signal. Low orders model composition (GC, CpG depletion) without absorbing motifs. |
| `signal_regions`, `background_regions`, `exclude`, `background_exclude`, `pad`, `summit` | none | region masks (section 12); `exclude` applies to both sets, `background_exclude` to the background only |
| `non_acgt` | "split" | "split": count within ACGT stretches; "skip": drop sequences with any non-ACGT base (localmax-motif) |
| `smooth` | False | smooth counts with their Hamming neighbours (localmax-motif mode `s`) |
| `sort`, `top` | "signal", none | sort by signal count (as autoseed) or keep localmax-motif's order; keep the first N |

Result: `seeds` (kmer with `n` for gap bases, k, gap_position, gap_length, background, signal, excess,
shift_ratio, ic, avg_var, exp_var, as printed by localmax-motif) and `summary`.

Markov background: the model is fitted on one strand; the expected both-strand count of a k-mer x is
`positions/2 x (P(x) + P(reverse complement of x))` (a gapped k-mer's reverse complement has its gap after
k - gap_position bases). Expected counts are computed exactly (gap bases are summed over), not simulated.

Differences from the localmax-motif program: results are identical with `non_acgt="skip"` when signal and
background have the same total, and identical in all cases with the original arithmetic (tests). The original
multiplied the background by the scale factor truncated to an integer (e.g. 1.69 -> 1), which changes the local
maxima when the two sets differ in size; this is fixed. Short sequences (shorter than k) no longer hang.

## 8. `extend_seeds`: longer seeds (seedextender)

```python
s = tm.find_seeds("peaks.fa", "background.fa", 5, 8, top=100)
e = tm.extend_seeds("peaks.fa", "background.fa", s, max_extension=4)
e["best"]["kmer"]           # per seed: the extended k-mer with the most signal among local maxima (autoseed's pick)
e["extensions"]             # every reported extension (kmer, added_length, background, signal, pattern, ...)
```
Each seed is extended by up to `max_extension` bases (flanks and gap filling; seedextender's move-gaps
patterns), counting only the k-mers that contain the seed. An extension by n bases is reported if its signal
count exceeds `count_threshold` and seed count x `length_cutoff`^n.

`conditional=True` (default, new): an extension is accepted only if the added bases explain sites beyond what is
carried over passively from the shorter k-mer: incremental excess `D = s_long - p0 x s_short`, where
`p0 = (b_long + prior x 0.25^n) / (b_short + prior)` is the background frequency of the added bases (shrunk
towards 0.25 per base with `prior` = 20 pseudo-observations), must reach `z` (4) standard deviations. This stops
extension along repeat consensus sequences, where the background (genomic) has the same extension.
`conditional=False` is the original rule (signal counts only).

`conditional="shard"` (new in v1.3.0; the autoseed default): one-pass local maximum on the graph of k-mers that
contain the seed, subtraction only. Score of an extension by n bases = smoothed excess (signal - `shard_lambda` x
background, each smoothed as seedextender: (count + mean of the top-10 Hamming-1 neighbours at the added
positions) / 2) - seed excess / 4^n (the share a non-informative position would keep: motif excess is a thin
"shard" in k-mer space, noise is isotropic). The seed scores 0; an extension counts only if its score exceeds
`z` x Poisson sd (`sqrt(s + lambda^2 b + 1)`, raw counts); local maximum = no Hamming-1 neighbour, shorter or
longer k-mer containing the seed scores higher; `best` = the local maximum with the highest score. Use
`count_threshold=0` (long local maxima often have < 100 counts; autoseed does this).

`shard_mt` (default on from v1.5.0) widens the z gate to `sqrt(z^2 + 2a ln4)` for a candidate with `a` added
bases: the gate tests one candidate while the local-max search looks at 4^a of them, so without it selection
is under-corrected, more so at longer extensions. On the Sahu et al. data and K562 / GM12878 / HepG2 ATAC
peaks it adds one database-matching motif on three of the four sets (ELF2, YY1, IRF2) at unchanged mean match
score, and random sequence still yields nothing.

Four further variants exist for experiments, all off by default and none an improvement on those four
datasets; they are kept because each is defensible in theory and may suit other data. `shard_parent` anchors
the null at the parent k-mer's excess / 4 instead of the seed's E0 / 4^a: right in theory, since the
seed-anchored null inherits what the earlier positions gained, but the local-max rule already rejects the
mis-ranked candidates, so in practice it extends further and admits weaker motifs. `shard_null="composition"`
replaces 1/4 per added base with the flank base composition, which is inert with a composition-matched
background because the excess has already subtracted it. `shard_smooth="mean"` or `"none"` change
seedextender's top-10 neighbour smoothing. `shard_ic` and `shard_col` require a minimum information content,
or a G test, per added position; the score already encodes this, and a fixed G cutoff is passed trivially
because G scales with the counts. Also tested and rejected: masked-PWM site selection (leave one column out of
the scoring, bits budget below the best achievable score - better than IUPAC on Sahu at 1 bit, worse on all
three ATAC sets), ratio and surprisal corrections in place of subtraction, a per-column lambda, and a local
background from the flanks of the same peaks (the flanks carry real sites, lambda falls from 0.99 to 0.85, so
they subtract away part of the motif). Use a genomic (not shuffled) background when repeats matter. Same region options and `non_acgt` as `find_seeds`.

Differences from the seedextender program (identical results otherwise, tests): k-mers containing N are not
counted (the program counted N as A); an alignment read past the end of the sequence (garbage in the program)
returns no match.

## 9. `build_motifs` and `motif_similarity`: PWMs from seeds

```python
r = tm.build_motifs("peaks.fa", "background.fa", ["CACGTG", "GGAAnTTCC"], mismatches=1)
m = r["motifs"][0]
m["counts"]          # 4 x (seed + 10) corrected counts, rows A C G T (5 flank columns each side)
m["matched_signal"], m["matched_background"], m["lambda"], m["sizefactor"]

with tm.MotifSource("peaks.fa", "background.fa") as src:      # load and encode once, then many seeds
    for rnd in range(3):
        res = src.build(seeds, mismatches=1, threads=8)        # seeds run in parallel

tm.motif_similarity(m1["counts"], m2["counts"])["gapped"]      # 0..1
```
This is localmax-motif's motif mode (multinomial method, Jolma et al. Cell 2013): every site within `mismatches`
substitutions of the IUPAC seed (each strand once) adds its bases and 5 flanking bases. The background is
removed by **subtraction**: `counts = signal x sizefactor - lambda x background` (negative -> 0), sizefactor =
background / signal 8-mer totals, lambda = ratio of the middle-quartile 8-mer fractions (or `lambda_`);
`background_correction=False` gives raw signal counts. Seeds: 1-20 IUPAC characters (`n`/`N` = any base).
Long sequences (chromosomes) are tiled internally; results are independent of tiling.

`motif_similarity(a, b)` is motifsimilarity `a b gapped 6` (as used by autoseed): cosine similarity of 10^score
over all gapped 6-mers (3 + gap + 3, every gap that fits), where score is each k-mer's best log-ratio score on
either strand. `kmer_length=k1, second_length=k2, gapped=None` gives the ungapped comparison (`a b k1 k2`).

Differences from the programs: localmax-motif counted, for reads with a match on the first-scanned strand, that
strand twice and the other strand not at all (a reverse-complement scratch buffer was overwritten); both strands
are now scanned once (still present in localmax-motif v0.21). Its lambda was read from uninitialised memory
before v0.21 (fixed in the program and here). motifsimilarity returned nan for a matrix with an all-zero
column; such a column is now 0.25 per base (`fix_zero_columns`).

## 10. `autoseed`: de novo motifs

```python
r = tm.autoseed("peaks.fa", "background.fa", min_k=5, max_k=8, top_n=100, max_extension=4,
                count_threshold=100, length_cutoff=0.35, mismatches=1, similarity_cutoff=0.20, threads=8)
for m in r["motifs"]:
    print(m["original_seed"], m["refined_seed"], m["tf"]["tf_name"], m["counts"].shape)
open("logos.svg", "w").write(r["merged_svg"])        # your choice to write; autoseed() itself writes nothing
```
The autoseed pipeline (autoseed_v2.2.py) in memory: (1) `find_seeds`, top `top_n` local maxima by signal;
(2) `extend_seeds`, the best extension of each; (3) refinement: PWM from the seed (`build_motifs`) -> IUPAC
consensus with 8-20 bits of information -> new seed, until the seed repeats (at most `max_iterations` + 1
rounds); (4) the seed-width matrix (5 flank columns removed each side) is accepted unless its gapped 6-mer
similarity to an already accepted motif (or to one of `existing` matrices, autoseed's `-newonly`) exceeds
`similarity_cutoff`.

Result: `motifs` (name, original_seed, refined_seed, counts, wide_counts, tf = best match of autoseed's
TF-class 6-mers, original_counts / refined_counts = matched sites and %, iterations = seed path, svg logo),
`rejected` (seed, reason: similar / empty seed / failed to converge), `merged_svg` (autoseed's summary figure),
`seeds`, `extensions`, `summary`.

`seed_sort="excess"` (the default since 1.6.1) ranks seeds by excess (signal - scaled background) instead of
signal count, so that abundant compositional k-mers do not fill the top `top_n`: on genomic data a fixed
`"signal"` ranking loses motifs such as GATA, whose best k-mer is only rank 31 by excess but far down by raw
count. `seed_sort="signal"` restores the autoseed ordering, and is the default with `legacy=True`.

`count_threshold="auto"` (the default since 1.6.1) scales the minimum k-mer count with the size of the signal
set, one count per 40 kb, between 5 and 100 (100 with `legacy=True`). A fixed threshold silently discards real
motifs in small sets: in 1000 peaks of 200 bp a motif present in a third of them has about 35 exact k-mer
matches, below the old fixed 100, so it never reaches seed finding at all.

GC/CpG-matched background for genomic regions (no files written; regions are passed as a dict):
```python
bg = tm.gc_matched_background("hg38.fa.gz", "promoters.bed", per_region=10, seed=1)
bg["summary"]               # signal vs background mean GC and CpG, windows, matched in the same bin
r = tm.autoseed("hg38.fa.gz", "hg38.fa.gz", 6, 8, top_n=60, signal_regions="promoters.bed",
                background_regions=bg["regions"], seed_sort="excess")
```
For every signal region, `per_region` random genomic windows of the same length and the same GC fraction and
CpG density (bins of 0.025 and 0.005; nearest free window otherwise) are chosen, not overlapping the signal
regions or `exclude`. `match="dinucleotide"` matches the whole dinucleotide composition (10 strand-collapsed
dinucleotide frequencies; nearest unused windows within the neighbouring GC/CpG bins). `candidate_regions`
takes the windows from a region set (centred on each region, e.g. DHS of other cell types) instead of random
genomic positions; the composition can then only be matched as far as the set contains such regions (see
`summary`: GC, CpG, `dinucleotide_max_abs_diff`). If a region's own and neighbouring bins have no unused
window left, the search widens to bins at distance 2, 3, ... and takes the nearest windows (`summary["widened"]`).
The genome pass and the matching run in C: whole human genome, 10,000-20,000 regions x 5 windows in 21-25 s and
~1 GB of memory.

Soft mask: `tm.set_soft_mask(True)` makes every function read lowercase bases (repeats in soft-masked genomes
such as UCSC/Ensembl hg38) as N, so k-mers in repeats are not counted (also used by `gc_matched_background`). Any region option (`signal_regions`, `background_regions`, `exclude`, ...) also accepts
such a dict `{chrom: (starts, ends)}`.

Genomic data (tested on 714 chr21/22 promoters): a pooled di- or trinucleotide Markov background does not
remove GC/CpG-island composition (heterogeneous sequences); the GC/CpG-matched background reduces it, and the
remaining top k-mers (GGGCGGGG GC-box, GCGGnnGCGG) are promoter features, not composition. With the
GC/CpG-matched background, `seed_sort="excess"` and the default refinement, TSS +-100 bp of the 714 promoters
give SP1 (GGGGCGGGGC), NRF1 (GCGCATGCGC), ETS (ANCCGGAAGTNNNG) and NFY (KCKSATTGGYBGVB), plus GC repeats.
Use large region sets (all promoters of a genome) for stable motifs.

Refinement (`refine`): autoseed's consensus judged every column against 25 % per base (right for SELEX
libraries). In genomic regions the flanks of the excess sites keep the local composition (e.g. 58 % GC), so they
became S/V/B letters, the next seed was degenerate and the motif was lost. The default `refine="expectation"`
(i) tests each column against the composition expected from the background matches' flanks (G-test, 3 df,
`refine_g` = 16.27, p = 0.001; columns that do not differ become N, others are scored observed / expected),
(ii) drops a consensus longer than 20 letters (localmax-motif would truncate it), and (iii) accepts a new seed
only if its excess (signal sites - lambda x background sites / size factor) is at least
`length_cutoff`^(information gain / 2 bits) x the current one (the local-maximum rule: one base more specific
needs 0.35 x the excess, one base less specific 1 / 0.35 x); otherwise refinement stops at the current seed; (iv) the final seed must have excess >= `motif_z` (4)
standard deviations (sd^2 = signal sites + (lambda / size factor)^2 x background sites), else "not enriched";
(v) and at least `min_fold` (1.2) fold enrichment (signal sites / expected sites), else "low enrichment". (v)
removes short degenerate seeds (e.g. CAGnCTG, 0.99 fold in HepG2 ATAC peaks) whose excess is significant only
because of very large counts; low-information motifs that are enriched (e.g. AT-hook, CXXC) are kept.
`refine="autoseed"` keeps the original consensus (used by `legacy=True`). On the 80 bp promoter example the
default gives 15 motifs (autoseed: 8).

`legacy=True` reproduces localmax-motif v0.21, seedextender v1.1 and autoseed_v2.2.py exactly, remaining bugs
included (tests compare every file autoseed writes). The default differs where the programs still have bugs:
both strands counted once (section 9); the convergence history was shared by all seeds, so a seed stopped as soon as it reached any earlier seed's
consensus (now per seed, and seeds are refined in parallel); extension uses the conditional rule. Example
(50,787 promoter fragments vs shuffled, similarity cutoff 0.25): programs 8 motifs in 306 s; `legacy=True` the
same 8 (identical files and merged SVG); default 15 motifs (with the expectation refinement below), 2 threads.

### Best database match (bestmotif)

```python
b = tm.best_motif(m["counts"])                 # default: gapped 8, 50 candidates by alignment, then all scores
b["best"], b["score"], b["top"]                # best database motif, cosine similarity, top 5
b["contamination"]                             # constant sequences (Widom 601, primers, contaminants=[...])
open("alignment.svg", "w").write(b["svg"])    # query aligned to the best motif (bestmotif's alignment SVG)
tm.best_motif(m["counts"], kmer=(6, 6), gapped=None, prefilter=None)   # bestmotif `query 6 6`, all motifs
```
bestmotif (J. Taipale) in C (src/bestmatch.c): similarity = cosine over all (gapped) k-mers of 10^(best
log-ratio k-mer score, either strand); database = the 1,959 collection and JASPAR motifs plus 28 profiles
(`database="bestmotif"` for bestmotif's set only).
- default `gapped=8` (4 + gap + 4): fewer composite (CAP-SELEX heterodimer) hits than 6-mers, e.g. ETS ->
  ELF2/EHF, GATA -> GATA5, RUNX -> RUNX2, FOX -> FOXA1, NRF1 -> NRF1. Long, highly specific motifs (CTCF) score
  low with 8-mers (similarity < 0.1): the cosine of 10^score is dominated by a few top k-mers, so stringency
  differences dominate (bestmotif -a, `adjust=True`, fits a stringency alpha; slow with gapped 8).
- `prefilter=50` (default), `prefilter_by="align"`: all motifs are ranked by bestmotif's Align_pwm score (sum
  over aligned query columns of max information content x (1 - Manhattan distance), best offset and strand;
  2 ms for the database) and only the 50 best are scored with gapped 8-mers (~1 s per query; all 1,260: ~15 s).
  The best gapped-8 match of every TF motif tested was within the top 9 by alignment. `prefilter=None` = all.
- gapped mode uses half-k-mer window sums (same definition, rounding differences ~1e-16, same best motif);
  `exact=True` runs bestmotif's own loop and is identical to the program (tests/test_bestmotif_vs_cli.py: best
  motif, score, alpha, contamination report, alignment SVG).
- a query column without positive counts is set to 0.25 per base (`fix_zero_columns`; bestmotif: nan, no match).
`autoseed` annotates every motif with it (`best_match=True`; a dict passes other options; `False` = off) and the
merged SVG shows the best match under each motif's table (a warning if a constant sequence scores higher);
similarity below `min_similarity` (0.1) is shown as NO MATCH (genome-wide test: correct matches such as RUNX2,
NRF1 and HNF4A scored 0.10-0.19, wrong ones such as CTCF -> ZIC1 0.02-0.07).

### Dinucleotide (CpG) correction for genomic data

```python
tm.autoseed(G, G, signal_regions="peaks.narrowPeak", summit=100, background_regions=bg["regions"])   # "local"
tm.autoseed(..., dinucleotide_correction=False)            # off
tm.autoseed(..., dinucleotide_correction="site")           # one model (the background) for all sites
tm.autoseed(..., dinucleotide_table=counts_4x4)            # your own dinucleotide counts as the model
```
Each site counted into a motif is weighted by prod P(x) P(y) / P(xy) over its adjacent bases, so genomic
dinucleotide bias (CpG depletion: CG 2-5x rarer than C x G predicts) does not shape the matrix, which is then on a
mononucleotide background like SELEX data. Default: "local" when regions on a genome are used (signal_regions,
background_regions, exclude, background_exclude, summit); off for sequence files (random SELEX / STARR-seq
libraries need none).
- "local" (default): P from the region (peak, or read; long sequences: 30 kb tiles) the site is in, blended with
  the model: P = (n + `local_prior` x P_model) / (N + `local_prior`), local_prior = 200 dinucleotides. Sites in CpG
  islands (CpG not depleted) are not over-corrected.
- "site": one model for all sites (the background sequences, or `dinucleotide_table`).
- "flanks": as "site", also weighting the 5 flanking bases each side (noisier: a site with three CpGs counts ~90x).
- `dinucleotide_table`: 4 x 4 dinucleotide counts or frequencies (rows first base A C G T) instead of the
  background sequences, e.g. from bulk genome or from CpG islands.
Tests: weighted counts identical to a brute-force count (synthetic data); `dinucleotide_table` = the background's
own counts gives the default result exactly; "local" with a very large prior equals "site". Genome-wide test (4
ENCODE ATAC sets, top 10,000 peaks; mean best-match similarity to the database): off 0.50 / 0.34 / 0.36 / 0.48,
"site" 0.53 / 0.35 / 0.38 / 0.30, "local" 0.47 / 0.48 / 0.41 / 0.35 (K562, HepG2, keratinocyte vs genome;
GM12878 vs other cell types). "local" keeps NFY (0.85-0.86, "site": 0.28-0.63), improves CG-containing motifs
(NRF1, CTCF 0.42 in HepG2, ATF7, ETS) and finds HNF1A in HepG2; for a background of other cell types' peaks
(GM12878) no correction was better.

### Motifs from model attributions (`attribution_motifs`)

```python
x, s = tm.load_attributions("chrombpnet_shap.h5")       # 'raw/seq' one-hot, 'shap/seq' hypothetical, N x 4 x L
r = tm.attribution_motifs(x, s, sign="both", min_k=5, max_k=8, top_n=100, threads=8)
r["positive"]["motifs"], r["negative"]["motifs"]          # autoseed results (activators, repressors)
tm.attribution_motifs(seqs, contrib, genome="hg38.fa", coords=[("chr1", 10234), ...])  # count on the genome
f = lambda x: net(torch.tensor(x)).detach().numpy()     # any model: one-hot (n, 4, L) -> output (n,)
r = tm.attribution_motifs(x, s, sign="both", model=f)   # + model_effect, model_pwm, sign_conflict per motif
```
Runnable example with a toy model: `examples/run_examples.py`, section 8.
Attributions (DeepLIFT / DeepSHAP / in silico mutagenesis) of any sequence model. No seqlets, clustering or
alignment (as TF-MoDISco): the contribution of each observed base (N x L; or N x L x 4 hypothetical scores, the
observed base taken) is summed over `window` (5) bases; windows in the top `top_fraction` (5 %, or `threshold`)
are the signal, padded by `flank` (10) bases so motif flanks are real sequence; the rest of the same sequences
is the background (model-learned composition such as GC is matched, so `dinucleotide_correction` defaults to
False in memory). autoseed then runs unchanged (all its options accepted): seeds, extension, PWMs from all sites
within `mismatches` of each seed, enrichment z and fold tests (counts stay integers).
- sign="negative": attribution sign inverted, mining repressor motifs; "both": both passes, and a negative motif
  whose seed differs from a positive motif's seed by <= 1 base (either strand) or whose similarity exceeds
  `similarity_cutoff` gets `similar_to_positive` (likely a mismatched activator site scored below the model's
  reference, not a repressor). Negative attributions also depend on the attribution reference (e.g. shuffled
  sequence); repressors are clearest when low-signal regions are included, not only peaks.
- Defaults differing from autoseed: `count_threshold` scaled to the signal size (100 x sqrt(signal bp / 4 Mb),
  20..100; autoseed's 100 is for 4 Mb and found only 4 motifs here), `min_fold` 2 (removes poly-G-like
  composition seeds).
- `model=` (optional; a function one-hot (n, 4, L) -> output (n,)): each motif's consensus is planted in
  `n_test` (500) dinucleotide-shuffled input sequences: `model_effect` (mean output change, +- `model_effect_se`;
  negative = repressor) and `model_pwm` (every motif and flank position mutated; reliable only for motifs with a
  large effect, weak ones come out nearly flat), `sign_conflict` (effect opposite to the pass, e.g. a repressor
  that also occurs in high-attribution windows). This is the in silico mutation approach of Sahu et al. 2022.
- Reads' motif vs model's motif (with `model=`): the model matrix is rescaled to the reads' information content
  (same columns, motif + 5 flanks) and compared: `model_similarity`, `model_differs_columns` (different preferred
  base, each >= 2-fold), `model_flank_columns`, `model_differs`. In K562, AP-1, SP, ETS, GATA, NFY agreed
  (0.76-0.96); CTCF differed (0.15): reads TGCCCTCTGGTGG, model CGCCCCCTAGTGG (the canonical CTCF core), i.e. the
  model learned the canonical site while the high-attribution reads carry a variant (or weaker sites). Flags on
  motifs with small `model_effect` (< 1) only mean the model learned nothing there.
- Tested and not adopted: matrices from reads resampled in proportion to attribution (multinomial unchanged) were
  not better (mean best match 0.44 -> 0.34-0.41 and 0.38 -> 0.38-0.40 on the two models below).
- ISM (in silico mutagenesis) scores gave better motifs than DeepLIFT on both test models.
- Comparison (2 CPUs; motifs matching the database at >= 0.3 / all): Sahu et al. STARR-seq 80 bp CNN (AUROC 0.78):
  TF-MoDISco 3 / 3-4, attribution_motifs 8 / 10 (adds E-box, BANP, GMEB, AP-1, NRF1); K562 ATAC CNN (AUROC 0.94,
  GC-matched background): TF-MoDISco 4 / 5-7, attribution_motifs 8 / 17-19 (adds ATF7, THAP11, NFY, CEBP-ATF4;
  CTCF found by both but matches the database poorly). Weak extra motifs have small `model_effect` (< 1).
  Motifs the model did not learn (STAT5, IRF, YY1 found by autoseed on the sequences) are not found.
- Sequences are passed to the C code in memory (no files written).
Tests (`tests/test_attribution.py`): in-memory input == file input; genome + coords == in memory; synthetic data
(activator, repressor, planted decoy without attribution, mismatched activator with negative attribution): the
positive pass finds only the activator, the negative pass the repressor, the mismatched activator is flagged and
the decoy is not found.

## 11. Generative model (v1)

```python
mods = tm.autoseed("peaks.fa", "background.fa")["motifs"]
M = tm.fit_generative_model("peaks.fa", mods, markov_order=2)       # measure
G = tm.generate_sequences(M, 50000, seed=1)                           # sample (G["sequences"], G["sites"])
N = tm.generate_sequences(M, 50000, seed=1, with_motifs=False)        # Markov-only null set
c = tm.compare_sequences("peaks.fa", G, M)                            # what the model fails to reproduce
c["kmers"][6]["r"], c["kmers"][6]["over"], c["sites"]
```
A rudimentary first version, meant to be compared with real data (by you or by an AI) and improved:
- background: order-m Markov chain (m = 0..3; default 2 = trinucleotide), fitted on both strands. Low orders
  model composition and CpG depletion without absorbing motifs;
- sites: each motif's sites in the real sequences (best non-overlapping windows scoring at least `site_frac` of
  the score range) give per-sequence site-count vectors (taken jointly, so co-occurrence is kept), positions and
  strands. Sites expected by chance in the Markov background are subtracted: a measured site is inserted with
  probability (real rate - chance rate) / real rate;
- sampling: site bases from the motif's column frequencies, then the background from the Markov chain
  conditioned on all site bases (forward-backward sampling: exact for the chain, no seams at site edges);
- seeded (`seed`), in memory, sequences of the real length distribution or a fixed `length`.

`compare_sequences` reports, real vs generated: k-mer spectra (both strands; correlation of log frequencies,
most over/under-represented k-mers), GC, and per motif sites per sequence, strand and position histograms.
Example above (10 motifs, 80 bp promoter fragments): site rates within 20 % of real (most within 10 %), 2-mer r = 0.99, 6-mer
r = 0.77 (Markov-only: 0.69) - the missing 6-mer structure is what the next version should model.

### Syntax-aware generative model (`fit_syntax_model`, genint-syntax v2)

```python
M = tm.fit_syntax_model("peaks.fa", mods, markov_order=2,
                        anchor="center", stranded=False,           # or anchor=tss_positions, stranded=True
                        strong_pvalue=3.5, weak_pvalue=2.0,        # weak-match smoothing floor
                        affinity_mode="fermi_dirac",               # "pfm", "boltzmann", or "fermi_dirac"
                        cooccurrence="parametric",                 # "parametric" (Ising J_AB) or "empirical"
                        min_pair_counts=60.0, max_overlap=3, max_spacing=50)
G = tm.generate_sequences(M, 50000, seed=1)                        # dispatches automatically to v2
c = tm.compare_sequences("peaks.fa", G, M)                         # k-mers + affinity KS + co-occ + spacing/ori JS
```
Upgrades v1 with an explicit biophysical factor-graph model over site placements and affinities:
- **Motif formats**: PWMs (`4 x W`), ADMs (`.adm` files / dicts), and `TFin3D` `.pfmc2`/`.admc2` records
  (`tm.parse_pfmc2(path)`) providing 3D B-DNA steric clash & grazing-contact priors (`steric_prior_weight`).
- **Deconvolved affinities**: exact order-1 Markov score DP gives zero-noise $P_{\text{bg}}(S)$ across the upper
  tail; fits regularized Boltzmann ($\beta$) or Fermi-Dirac ($\beta, \mu$) occupancy curves to calibrate local
  site posteriors $q_i = P(\text{signal} \mid S_i)$ and preserve weak-to-strong site affinity spectra.
- **Co-occurrence**: both `"empirical"` (excess-calibrated joint count resampling) and `"parametric"` (exact
  L2-regularized joint Ising MLE for $M \le 12$ / calibrated pseudolikelihood for $M > 12$, exposing explicit
  pairwise log-odds weights `M["cooccurrence_J"]`).
- **Anchor / TSS positioning**: two-scale Empirical-Bayes 1-body potential (`anchor_smooth_sigma`, `anchor_prior`,
  `anchor_sharp_z`) with peak-masked smooth baseline so sharp elements (TATA at $-30$ bp, Inr at $0$) keep 1-bp
  precision without Gaussian halo bleed, while sparse motifs shrink smoothly.
- **Pairwise spacing, 4-way orientation, overlaps & weak-match smoothing**: hierarchical SS $\to$ SW $\to$ WW
  tier blending (`min_pair_counts`, `weak_weight_exponent`, `weak_tier_decay`), analytical 1-body-conditioned
  null subtraction (including explicit out-of-range $d > d_{\max}$ mass `psi_far`), two-scale total-mass
  Dirichlet-Multinomial shrinkage (`weak_shrinkage`, `short_range_bp`, `spacing_smooth_sigma`, `orientation_prior`),
  exact conditional Gibbs placement, and Boltzmann energy-sum forward-backward synthesis on overlapping sites ($d < 0$).
- **Posterior variance tracking**: `M["spacing"]["post_var"]` and `M["anchor_potentials"][m]["post_var"]` expose
  per-cell parameter uncertainty for downstream optimal experimental design.

### Shard extension and single build (defaults from v1.3.0)

autoseed now extends each seed with `conditional="shard"` (section 8; lambda = the seeds' scale, signal total /
background total) and builds the PWM once from the extended seed (`refine_loop="single"`): the seed is not
changed by the PWM consensus, so a seed cannot jump to another binding mode, and `rescue_jumps` is not needed.
`refine_loop="full"` is the refinement loop below (with jump rescue). Tested on random 80-bp reads, random
genomic windows vs a dinucleotide-matched genome (no motifs with any combination), the Sahu et al. STARR-seq
data and top-10k ATAC peaks vs dinucleotide-matched genome (database matches >= 0.3 / mean best-match score /
accepted motifs whose final seed no longer contains the start seed's core):

| | old default (incremental excess, full loop) | shard, full loop | shard, single (default) |
|---|---|---|---|
| Sahu et al. STARR-seq | 10 / 0.36 / 6 | 12 / 0.40 / 7 | 11 / 0.49 / 0 |
| K562 ATAC | 11 / 0.44 / 2 | 11 / 0.46 / 7 | 10 / 0.56 / 0 |
| GM12878 ATAC | 7 / 0.34 / 3 | 7 / 0.38 / 3 | 8 / 0.53 / 0 |
| HepG2 ATAC | 8 / 0.49 / 3 | 10 / 0.53 / 3 | 8 / 0.48 / 0 |

The single build gives fewer but more specific motifs (mean best-match score 0.52 vs 0.41) and no jumps; NRF1
is kept on the Sahu data. The full loop finds a few more (e.g. CTCF in HepG2, HNF1A); use
`refine_loop="full"` to recover them. Also tested and dropped: adding only IC-bearing flank letters of the
consensus to a fixed core (fewer matches than either; on random data it fitted noise until the z gate above was
added). `conditional=True, refine_loop="full"` reproduces v1.2.0.

### Acceptance order (`accept_order="fold"`, default)

All seeds are refined first; the refined motifs are then accepted best first, so the similarity filter keeps the
best representative of each binding mode: "fold" (default) by enrichment (signal sites / expected), "z" by
enrichment z (favours abundant motifs, which then absorb rarer ones), "seed" in seed order (autoseed_v2.2.py:
by signal count). Sahu et al. data (PWM track; database matches >= 0.3): "seed" 17 PWMs (9), "z" 16 (7),
"fold" 20 (10: adds the CACGTG E-box (ARNT2 0.58), ELF2 0.73, HOXC10 0.72 and a STAT-like motif 0.75; NRF1
is lost). Same in the ADM track.

### Jump rescue (`rescue_jumps=True`, default; only with `refine_loop="full"`)

Refinement can make a seed jump to another, often more common motif, which the similarity filter then removes
(Sahu et al. data: of 75 seeds rejected as similar, 67 were duplicates already at the start, 8 became similar
only during refinement, e.g. NRF1 CGCATGCG and TGCCCGGGCA -> the p53 dimer, gapped ACGT half-site seeds -> CREB-like).
Such a seed is refined again from its start; a step that makes it similar to an accepted motif has its
extension (left and / or right of the current seed) forbidden and is redone from the current seed; it stops
at the current seed when nothing is left to forbid. The result is kept if it is distinct and passes the
enrichment tests (`motif["rescued"]`: path, forbidden side). Seeds lying within an accepted motif's seed
(either strand, >= 6 identical bases) are duplicates, not jumps, and are not rescued. Sahu et al.: PWMs 13 -> 17
(NRF1 0.75 database match, TGCCCGGGCA, ATCAnnnnnCGAC, TCATnnnGTCG); in all four, both extensions led to the jump,
so the rescued motif is the unrefined seed. Same in the ADM track (`rescue_jumps=False`: off).

### Leash (`leash`, default off)

`leash=k`: a refinement step is kept only if the original seed lies within the new seed (either strand) with at
most k of its single bases changed or made degenerate. Sahu et al. data (PWM track; database matches >= 0.3):

| | PWMs | matched | mean | families matched |
|---|---|---|---|---|
| no leash, jump rescue (default) | 20 | 10 | 0.36 | adds the E-box (ARNT2) and ELF2 |
| leash=1, rescue | 18 | 8 | 0.38 | |
| leash=1, no rescue | 16 | 8 | 0.42 | |
| leash=2, rescue | 18 | 8 | 0.36 | |

The leash blocks real changes (half-site to full p53 dimer; the shifts that give the E-box and ELF2) and does
not keep NRF1: with fold ordering NRF1 (GCGCATGCGC) is removed by the similarity filter against an accepted
p53 half-site motif (shared CATG core, similarity 0.23 > 0.2), not by a jump. Kept as an option.

### Adjacent dinucleotide models (ADMs) in autoseed

```python
a = tm.autoseed("sig.seq", "bg.seq")                       # adm=True, adm_loop="refine" (default)
a["adm_motifs"], a["adm_rejected"], a["adm_svg"]           # ADM track; a["motifs"], a["merged_svg"]: PWM track
[(m["refined_seed"], m["adm_better"], m["adm_note"]) for m in a["adm_motifs"]]
tm.write_results(a, "out/run1")      # run1_pwm.svg, run1_adm.svg, .pfm per PWM, .adm per ADM, run1_summary.tsv
```
ADMs (P(base | previous base) at each step of the motif, MODER2 / spacek40 format) are built in a track separate
from the PWMs, from the same extended seeds, so a PWM rejection never removes an ADM and vice versa:
- counting (`MotifSource.adm_counts`, C, as spacek40 -dinuc): sites within 2 mismatches of the seed (a mismatch =
  a base the IUPAC letter does not allow; N allows any); the dinucleotide at seed positions j, j+1 is counted
  only from sites with no mismatch outside that pair, so the pair's two bases are free. All sites on both
  strands (default), or `adm_one_per_read=True`: only reads with exactly one site, as spacek. `adm_outside=1`
  (multinomial 3) also counts sites with one mismatch outside the pair. Tested on the Sahu et al. data and a
  planted coupling; the default stays 0 (multinomial 2):

  | | multinomial 2 (default) | multinomial 3 |
  |---|---|---|
  | signal sites per seed (median, PWM-track seeds) | 5,834 | 31,764 |
  | split-half correlation of ADM tables | 0.41 | 0.63 |
  | ADMs / marginals matching the database (>= 0.3; mean) | 12 / 6 (0.38) | 8 / 3 (0.31) |
  | "ADM better" calls | 1 (CGnnnnCGT) | 2 (ETS, CGCCATCTT) |
  | planted AA/TT coupling | +45 sd | +5 sd |
  | random data, pairs with p < 0.01 | 0 % | 1.4 % |

  More sites make multinomial-3 tables more reproducible, but they are weaker and random matches dilute the
  motif's preferences: a planted coupling is 9 x weaker (a mixture of sites of different strength can also look
  dependent);
- background correction (`adm_from_counts`): as spacek's Generate_background_corrected_ADM, per pair (signal x
  background / signal dinucleotides - lambda x background, negatives 0), lambda of the data;
- `adm_loop="refine"` (default): the PWM track's own refinement loop (same consensus rule, excess rule,
  iterations, enrichment tests and similarity rule) run on the ADM's column counts; the pairs are counted over
  the site and 5 flank bases each side, so the seed can grow as in the PWM track. `adm_loop="dedup"`: the PWM
  track's final seed. Duplicates are removed among ADMs only (own list), so the two tracks never remove each
  other's motifs; `motif["adm"]`: seed-width ADM (spacek40 format), `motif["adm_wide"]`: with the flanks;
- ADM vs PWM: at each adjacent pair, G of the corrected 4 x 4 table against independence (the PWM), null from
  `adm_sims` (200) parametric bootstrap draws of signal and background counts (a scaled chi-square fitted to the
  draws beyond them). A pair is dependent if p < `adm_alpha` (0.01) / pairs and one dinucleotide deviates by
  >= 4 sd; `adm_better` only if 1..max(1, pairs / 3) pairs are dependent and in each the two most deviating
  dinucleotides carry at least half of the deviation (specific nucleotides; many small deviations = noise);
  `adm_note` names the pairs and dinucleotides. `adm_svg`: per ADM the base-frequency logo and per pair a 4 x 4
  grid of log2(observed / independent), dependent pairs outlined.
Tests: counts identical to spacek40 (`tests/test_adm_vs_spacek.py`; CCGGAAGT, GGAAGTGA, CCAATCAG, GGGGCGGG on 40 bp
reads: printed ADM identical, background-corrected within 0.0008 from spacek's 3-decimal lambda; spacek differs
for seeds with N, where it also counts sites with a mismatch outside the pair, and alternates strands for
palindromic sites); brute-force counts (`tests/test_quick.py`); a planted AA/TT coupling is found (+45 sd) and an
independent control is not. Sahu et al. STARR-seq (80 bp): 13 PWMs, 12 ADMs (the same families: ETS, AP-1, p53,
CREB/ATF-like, CGCCATCTT, TTTCG, TCTCGCGAGA ...), one ADM better than its PWM (CGnnnnCGT, positions 1-2: GT
+4.4 sd); autoseed time about 1.5 x with the ADM track (`adm=False` to skip).

### Keep features, randomize the rest (`keep_features`; genint-PWM -keepfeatures)

```python
mods = [m["counts"] for m in tm.autoseed("sig.seq", "bg.seq")["motifs"]]     # or PFM files: tm.read_pfm(path)
K = tm.keep_features("sig.seq", mods, pvalue=3.5)                  # rest from a model estimated from the reads
K = tm.keep_features("sig.seq", mods, background="80bak.pfm")      # genint: position-specific base frequencies
K = tm.keep_features("sig.seq", mods, background="bg.adm")         # position-specific dinucleotide model (ADM)
K = tm.keep_features("sig.seq", mods, background=dinuc_4x4)        # one dinucleotide model for all positions
K = tm.keep_features("sig.seq", mods, randomize="dinucleotide_shuffle")   # or "shuffle" (per read)
K = tm.keep_features(reads, mods, randomize="genome", genome="hg38.fa", regions="reads.bed",
                     exclude="all_peaks.bed")                      # rest from random genomic windows
K = tm.keep_features(train_reads, mods, randomize="genome", genome="hg38.fa", regions="train_reads.bed",
                     exclude="all_peaks.bed", sample_from="train.bed")   # windows only from the training split
K["sequences"], K["kept"], K["features"], K["attempts"], K["limit_reached"]
```
Every match of every motif (both strands) in each read is kept at its position; all other bases are redrawn.
Matching is genint's: window score = product of the motif's column frequencies; the read matches with a random
threshold (genint default, probability score / (score + (1 - score) x scale)) or a fixed one (`threshold="fixed"`,
genint -threshold), scale from `pvalue` (-log10, genint's 4th argument); `protect_flanks` also keeps bases next to
each match. Redrawing (`randomize`):
- "model": from `background` - None: estimated from the reads' bases outside matches (`order` 0 = bases, 1 =
  dinucleotides; `position_specific`); a PFM (genint's 80bak.pfm: base frequencies per read position); an .adm file
  (adjacent dinucleotide model, MODER2 format: 16 `ADM_DI` rows P(next | previous base) per position step, 4
  `ADM_MONO` rows; `read_adm` / `write_adm`); 4 base frequencies or a 4 x 4 dinucleotide table for all positions.
  Dinucleotide models are sampled exactly conditional on the kept bases on both sides of each stretch;
- "shuffle": the read's other bases permuted (exact base counts per read);
- "dinucleotide_shuffle": each stretch of other bases shuffled with the kept base on each side fixed (exact
  dinucleotide counts per read, junctions included; a stretch at the read start keeps its first base);
- "genome" (v1.4.0): the other bases are taken from a random genomic window of the read's length, at the same
  positions, so the redrawn sequence has real genome structure (repeats, k-mer correlations, local GC) but carries
  nothing from the reads. `regions`: one (chrom, start, end) per read (BED path in read order, or a list); with
  `same_chromosome=True` (default) each window comes from the read's own chromosome, so train / test splits by
  chromosome stay valid. Windows never overlap the reads' regions or `exclude` (BED path(s) or regions dict, e.g.
  all peaks of the experiment, so no signal leaks in), contain no N (soft-masked bases are used as bases) and are
  taken from a random strand; `match_gc` (default True): window GC within `gc_tolerance` (0.02, doubled after every
  10 failed rounds) of the read's GC. `sample_from` (BED path(s) or regions dict): windows lie entirely inside
  these regions, for train / validation / test splits by region: run `keep_features` once per split with that
  split's BED, so no filler sequence comes from another split (from a BAM: `bedtools bamtobed -i train.bam |
  bedtools merge > train.bed`). `genome_windows` (20) windows are drawn per read and tried in turn by
  `rescan`. 339 K562 ATAC peaks (200 bp) on hg38: 13 s (mostly reading the genome), GC 0.556 -> 0.555.

**The approach.** Feature keeping builds a version of the data in which a chosen set of features (motif matches)
is exactly as in the real sequences, at the same positions and in the same reads, while everything else is
replaced by sequence that carries no information about the experiment. Any difference between the real and the
feature-kept data can then only come from what was not kept. This makes it a direct test of a hypothesis of the
form "these features explain the data".

Two main uses:

- **Are all features detected?** Keep only the motifs that were found (by autoseed, from model attributions, or
  from a database), redraw the rest, and compare the kept data with the real data: in the measured readout
  (e.g. activity predicted by a trained model, or a reporter library synthesized from the kept sequences), or by
  mining motifs again from real vs kept sequences. If the kept data reproduce the real data, the motif set is
  complete; the remaining difference measures, and can be mined for, the features that were missed.
- **Does a model use correlated features?** In real sequences, binding sites come with correlated sequence
  features: GC and CpG content, flanking composition, repeats, co-occurring motifs. A model can predict well by
  learning these correlates instead of the sites themselves, and it then fails when the correlation changes
  (another cell type, synthetic sequences, variants). Train the model on feature-kept data, where only the kept
  motifs carry information, and test it on real held-out data: performance close to a model trained on real data
  means the kept motifs are sufficient and the model did not need the correlates. Conversely, a model trained on
  real data that loses much of its performance on feature-kept data relied on something other than the kept
  motifs (missed motifs or correlates; mining its attributions, `attribution_motifs`, tells which). Motifs other
  than the kept ones in the attributions of a model trained on kept data are overfitting to the redrawn sequence.

Practical points: keep features in positives and negatives alike, or the model can learn "redrawn vs real" instead
of the biology. Compare redraw modes: "shuffle" and "dinucleotide_shuffle" keep each read's composition exactly,
"model" keeps it on average, and "genome" keeps real genome structure (repeats, k-mer correlations, local GC) that is
not associated with the experiment; a model that separates model- or shuffle-redrawn sequence from real sequence
has learned the background model's flaws, which "genome" does not offer.

Test (K562 top-10k ATAC peaks, 200 bp, 14 autoseed motifs kept; autoseed on real peaks vs their kept version):
with "genome" filler 4 residual motifs remain (an SPI1 variant, a THAP11 variant, GC-rich, RUNX-like); when the
GATA motif is left out of the kept set, GATA is recovered (database match 0.61). With "dinucleotide_shuffle" the
residual is 16-17 motifs dominated by genome structure the shuffle destroys (poly-T, TG repeats, low-complexity
k-mers), and the left-out GATA is not among them. A 6-mer logistic regression (peaks vs dinucleotide-matched
genome, trained on even, tested on odd chromosomes) has AUC 0.85 on real data and 0.63 on feature-kept data: the
14 kept motifs at p 10^-3.5 explain about a third of what the model uses. With "genome", use `same_chromosome`
(chromosome splits) or `sample_from` (region splits), so that no filler sequence comes from the test or validation
data.
`rescan` (default on, as genint; genint -nofilter = False): a read is redrawn until no window containing a
redrawn base matches, up to `max_attempts`. Non-ACGT bases are kept and never match (genint reads them as A).
In C, threaded; results depend only on `seed`. 50,787 80-bp reads, 10 motifs: 0.8-1.7 s on 2 CPUs (genint 2.7 s).
Tests: features identical to genint-PWM -keepfeatures -threshold (`tests/test_keepfeatures_vs_genint.py`: 149 and
1,023 features at p 10^-3.5 and 10^-2.5); random-threshold match rate, ADM / PFM sampling frequencies, the exact
conditioning, shuffle compositions, genome windows (same chromosome, outside the read's region and `exclude`)
and thread independence in `tests/test_quick.py`.

### Telling two motifs apart (v1.6.0, the default)

The duplicate filter used to be a cosine between gapped k-mer score vectors: a global shape correlation with
no error model and no idea how many sites back each matrix. It merged motifs that differ at a few bases -
SPI1, SPIB, EHF and ELF1 all collapse into one (pairwise cosine 0.59-0.93) - and at low counts it failed the
opposite way, scoring two resampled replicates of one motif at 0.04.

`similarity_rule="columns"` (default) aligns the two matrices and tests each aligned column:

    z_j     = max_b |f1_jb - f2_jb| / sd,  sd = sqrt(f(1-f) (1/N1 + 1/N2)),  f pooled, N the column counts
    shift_j = max_b |f1_jb - f2_jb|

A column differs when `z_j >= column_z` (4.0) and `shift_j >= column_shift` (0.15); the motifs differ when
`column_cols` (1) columns do. Subtraction against its own error, as for seeds and extension: noise cancels,
so replicates merge at any depth, while a real difference at one base keeps two motifs apart.
`similarity_rule="gapped"` restores the old rule.

`tm.column_difference(a, b)` exposes it (counts, not frequencies: each column's sum is its site count), and
there is a program for it:

```
python -m tss_motif.compare a.pfm b.pfm --gapped 6     # per-column table, and the old cosine for comparison
python -m tss_motif.compare motifs.pfm --all --tsv     # one line per pair
```

### Families (v1.6.0)

Keeping the variants would lengthen the list, so they are grouped: motifs that the gapped filter would have
merged form one family, labelled `1a`, `1b`, ... Each motif carries `family`, `variant` and `label`, variants
are ordered by database match so `a` is the family's own model, and `summary["families"]` counts them. The
family count stays close to the old motif count (Sahu 17-18, K562 15, GM12878 13, HepG2 11), so the top-level
list is as short as before while the variants are reported instead of discarded. Clustering is by leader, not
transitive, or everything chains into one family.

### The report (v1.6.0)

`write_results` writes `<prefix>_report.html` beside the SVG and the matrices, and `tm.html_report(result)`
returns it: one self-contained file, a front page of family head motifs linking to collapsible sections, each
variant with its logo, seed, match and site count, then a sortable table of every motif. Family names resolve
database names to their factors, both of them for a dimer experiment (`POU1F1_FLI1_...` reads POU1F1/FLI1),
with the predicted TF class as a tag. The merged SVG is family-aware too, and `<prefix>_summary.tsv` now
carries family, variant, label, site counts and fold.

### Reported width (v1.6.0)

`report_width="ic"` (default) lets the reported matrix run past the refined seed into the flanking columns
build_motifs already counts (5 each side), keeping a flank column while it carries at least `report_ic` bits
(0.40) against the background flank composition and passes the G test used by `refine="expectation"`. The G
test alone is not enough: it grows with the number of sites, so with thousands of sites every flank column
passed and motifs ran to the 20 bp ceiling of the counted flanks. With the bits, extension is selective -
0.1-0.4 bases a side on average, K562's mean database match 0.575 against 0.568 at seed width, and motifs
that are already complete (TGAGTCAT, CCGGAAGT, TGACGTCA) gain nothing. `report_width="seed"` is the old
behaviour; `motif["reported_flanks"]` gives the bases added each side.

### Known motifs on the same sequences (v1.5.0)

`autoseed(..., mode=)` chooses what is reported: `"denovo"` (default) discovery only, `"known"` no discovery
at all, `"both"` discovery plus the known table. Giving `known=` sets `"both"` by itself.

```python
A = tm.autoseed(sig, bg, mode="both")                              # whole database beside the de novo motifs
A = tm.autoseed(sig, bg, known=["MA0106.3_TP53"])                  # chosen database motifs
A = tm.autoseed(sig, bg, known="my_motifs.pfm")                    # or your own matrices / a file of them
K = tm.known_motifs(sig, bg, motifs=None, frac=0.85)               # the table on its own
```

`known_motifs` scans the signal and the background with the same scanner, regions, summit and exclusions that
the discovery run uses, so the two sets of numbers are comparable. The table (`KNOWN_DTYPE`, sorted by z) gives
per motif: hit counts in each set, hits per kb of ACGT actually scanned (so the two sets need not be the same
size), fold = signal rate / background rate, and z = (s - e) / sqrt(e + 1) against the count expected from the
background rate - a subtraction against Poisson error, as for seeds, rather than a ratio of small counts. With
`mode="both"` each row also carries `denovo_match` and `denovo_score`: which de novo motif matched that known
motif best, so it is visible which known motifs the run found by itself and which it missed.

`motifs=` takes database names or indices, or your own matrices: a list of 4 x L arrays or `(name, matrix)`
pairs, or a file of them, read with `motifteach.read_motifs` when that package is installed (pfm, jaspar, MEME,
HOMER, TRANSFAC, CIS-BP) and as a 4-row `.pfm` otherwise. Own matrices are handed to the same C scanner, so
they cost what database motifs cost (2 x 10,000 x 200 bp: 0.03 s for 2 matrices, 20 s for all 1,260).
`known_frac` (0.85) is the match cutoff and `known_top` (50) the number of rows reported.

```python
idx = tm.register_motifs([("mine", counts), ("other", counts2)])    # -> indices after the database
hits = tm.scan_genome("hg38.fa", motifs=idx, regions="peaks.bed")   # scanned like database motifs
tm.clear_motifs()
```

`register_motifs` gives the C scanner your own count matrices (4 x L, rows A C G T, counts or frequencies,
width 1-128) and returns their indices, which `scan_genome`, `scan_tss` and `known_motifs` accept as `motifs=`
alongside database names. The registration is global, replaces any earlier one, and `clear_motifs()` removes
it; `known_motifs` registers and clears by itself. Database indices and names keep their meaning, since the
registered matrices are indexed after the database.

### Motifs as convolution filters (v1.5.0)

```python
filt = tm.pwm_filters([m["counts"] for m in A["motifs"]], width=15, strands=2, scale=0.1)
```

`pwm_filters` returns motifs as log-odds convolution filters (numpy, so any framework): each motif centred and
zero-padded, which is neutral in log-odds space, with reverse complements appended when `strands=2`. `log_odds`
and `max_scores` are exposed for thresholds. This is the handoff to
[motifteach](https://github.com/jutaipal/motifteach), which uses these filters to initialise a network's first
layer and to teach a model the motifs it should be using; nothing here depends on it.

## 12. Region masks: peaks, promoters, repeats

`scan_genome`, `count_kmers` and `find_seeds` accept:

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

## 13. Performance

Measured on one 2.3 GHz Xeon core, all 1,260 motifs, `frac=0.9`:

| Task | Time |
|---|---|
| `scan_tss`, 100,000 reads x 150 bp | 90 s per thread (45 s on 2 threads); scales with threads |
| `scan_genome`, 2 Mb | 13 s per thread (about 5.5 h CPU for 3.1 Gb; use many threads or fewer motifs) |
| `count_kmers`, 20 Mb, k = 12, both strands | 0.45 s (whole human genome about 1-2 min) |
| `find_seeds`, 2 x 50,000 reads x 80 bp, k = 5-8 | 1.7 s on 2 threads (localmax-motif: 12 s) |
| `find_seeds`, promoters vs rest of chr21+22 (79 Mb background), k = 6-8 | 13 s on 2 threads |
| `build_motifs`, 2 x 50,000 reads x 80 bp, 1 seed, 1 mismatch | 0.1 s (localmax-motif: 0.7 s) |
| `autoseed`, same data, defaults | 40 s on 2 threads (autoseed_v2.2.py: 306 s) |
| `generate_sequences`, 50,000 x 80 bp, order 2 | 6.5 s |
| `gc_matched_background`, hg38, 10,000 peaks x 5, dinucleotide | 21 s (previous Python version: 464 s) |
| `known_motifs`, database, 2 x 10,000 x 200 bp | 20 s for all 1,260 motifs |
| `known_motifs`, 2 own matrices (registered with the same C scanner) | 0.03 s |

Lower cutoffs are slower (more positions pass the early exit) and give many more hits. A single motif takes
about 1.5 min per human genome on one thread, most of it reading and encoding the FASTA.

## 14. Tests

```bash
(cd tests && python -m pytest -q test_quick.py)   # quick checks on synthetic data (~10 s); run on GitHub
                                                  # at every push (.github/workflows/tests.yml: Linux + macOS)
gcc -O3 -march=native -pthread -o /tmp/tss_cli src/tss_motif_heatmap_v2.c -lm
python tests/test_vs_cli.py /tmp/tss_cli /tmp/t1   # scan_tss == command-line program (all outputs)
python tests/test_genome.py /tmp/t2                # scan_genome == brute force, all tile sizes / threads
python tests/test_kmers.py /tmp/t3                 # count_kmers == brute force (gaps, strands, tiles)
python tests/test_regions.py /tmp/t4               # region masks == brute-force base mask
gcc -O3 -pthread -o /tmp/localmax localmax-motif.c -lm   # original program (github.com/jutaipal/localmax-motif)
python tests/test_seeds_vs_cli.py /tmp/localmax bg.seq signal.seq 5 8 100 0.35   # find_seeds == localmax-motif
python tests/test_seeds.py signal.seq bg.seq /tmp/t5   # formats, counts, Markov model vs brute force/simulation
gcc -O2 -pthread -o /tmp/seedextender seedextender.c -lm      # original (github.com/jutaipal/seedextender)
python tests/test_extend_vs_cli.py /tmp/seedextender bg.seq signal.seq seeds.tsv 4 100 0.35   # extend_seeds
python tests/test_motif_vs_cli.py /tmp/localmax bg.seq signal.seq CACGTG GGAAnTTCC   # build_motifs (legacy)
gcc -O3 -o /tmp/motifsimilarity motifsimilarity.c -lm
python tests/test_similarity_vs_cli.py /tmp/motifsimilarity   # motif_similarity == motifsimilarity
python tests/test_autoseed_vs_cli.py RUN_DIR bg.seq signal.seq   # autoseed(legacy=True) == autoseed_v2.2.py files
python tests/test_motifs.py bg.seq signal.seq                 # tiling, lookahead, bridge sampling, seeding
python tests/test_background.py genome.fa peaks.narrowPeak dhs.bed   # C background builder == Python reference
python tests/test_bestmotif_vs_cli.py /tmp/bestmotif query.pfm db_dir   # best_motif == bestmotif program
python tests/test_attribution.py bg.seq signal.seq             # attribution_motifs (synthetic attributions)
python tests/test_keepfeatures_vs_genint.py /tmp/genint 80bak.pfm reads.seq 3.5 m1.pfm m2.pfm   # == genint
python tests/test_adm_vs_spacek.py /tmp/spacek bg40.seq sig40.seq 40 CCGGAAGT GGAAGTGA   # ADMs == spacek40
```
Each prints PASS/FAIL. `tests/asan_harness.c` runs the C functions under AddressSanitizer (compile with `-lz`);
`tests/asan_register.c` does the same for the registered-motif table (set, overwrite, bad width, clear twice):
`gcc -fsanitize=address,undefined -pthread -Isrc tests/asan_register.c src/tss_lib.c -lm -lz`.

## 15. Troubleshooting

| Problem | Cause / fix |
|---|---|
| `ImportError: compiled library _core not found` | the C part did not build: install a compiler, reinstall with `pip install -v ...` to see the error |
| `motif name not found` | names must match exactly; search with `[n for n in tm.motif_names() if "SP1" in n]` |
| region mask gives no hits/k-mers | chromosome names differ between BED and FASTA (`chr1` vs `1`); see `mask_chromosomes_not_in_fasta` |
| `MemoryError` in `count_kmers` | 4^k table too large; lower k or raise `max_memory_gb` |
| process killed / out of memory in scans | too many hits (`hits=True`, low cutoffs, many motifs); select motifs or raise the cutoff |
| reads missing in `scan_tss` | see `summary`: non-ACGT bases, no `pos_N`, > 1,000 bp, TSS outside read |

## 16. Data sources

20 motifs (names starting `MA`) are from JASPAR (CC BY 4.0); their original references are listed in
`src/tss_motif_heatmap_v2.c` above the motif table. The other motifs are HT-SELEX, CAP-SELEX and
Methyl-HT-SELEX models.
