# motifscan (tss_motif)

TF motif scanning, positional analysis, de novo motif discovery and sequence modelling
from DNA sequences and AI-model attributions. C core, Python/NumPy interface.
Includes 1,987 HT-SELEX, CAP-SELEX, Methyl-HT-SELEX and JASPAR motifs.

Version 1.11.0. [User guide](docs/GUIDE.md) | [Changes](CHANGES.md)

## Why

Recovering binding specificities from sequence requires distinguishing biological
signal from sampling noise, and the obvious approaches fail in opposite directions.
Aligning sites to a seed and counting bases per column produces specific-looking
motifs from sequence that contains none: in random sequence an 8-base seed comes
back at 88% per column. Ranking k-mers by enrichment ratio instead favours rare,
long, noisy k-mers, because three counts against none is an infinite ratio.
Motifscan therefore works in excess counts, which can be tested directly against
Poisson error.

## What it does

- **Positional analysis:** motif occurrence and enrichment on both strands relative
  to a defined anchor, such as a transcription start site (`scan_tss`).
- **Known motifs:** map and quantify binding sites in reads, genomic regions or
  whole genomes using the integrated database or your own matrices
  (`scan_genome`, `known_motifs`, `register_motifs`).
- **De novo discovery:** recover monomeric, composite and secondary binding
  specificities from sequence data (`autoseed`). Backgrounds can be supplied as
  sequences, genomic regions, Markov models or dinucleotide-shuffled sequences.
- **AI-model interpretation:** discover motifs from model attributions without
  seqlet clustering or alignment, and compare sequence-derived specificities
  with those learned by the model (`attribution_motifs`).
- **Sequence modelling:** generate sequences with measured motif content,
  randomise sequences while preserving features, and convert motifs into
  convolutional filters (`generate_sequences`, `keep_features`, `pwm_filters`).

Additional tools include gapped and ungapped k-mer counting, motif comparison,
database matching, adjacent dinucleotide models (ADMs), motif families and
motif matrices carrying their measurement uncertainty (PFME).

### Separating motifs from composition (new in 1.10.3)

Three options control what counts as background. Two are on by default and change
what earlier versions reported.

- `background="markov_ladder"` runs the discovery once per Markov order
  (`markov_orders=(2, 3, 4)`) and keeps a motif when it survives the highest order
  its own width allows. An order-m chain reproduces every (m+1)-mer, so a motif is
  testable only while its longest informative run w satisfies w > m + 1. Short cores
  such as GC boxes are judged on the low rungs; wide motifs that a higher order
  explains are dropped.
- `suppress_microsatellites=(1, 2, 3, 4)` masks tandem tracts of those periods
  before anything else, so a Markov background is fitted to masked composition.
  A tract is masked once its redundant length (the bases beyond the first copy)
  reaches `min_repeat_length`, default 6. Long tracts inflate the counts of their
  own k-mers and no Markov order removes them, because a chain cannot reproduce
  long runs. Masking needs reads; with `signal_regions` the run warns and proceeds
  unmasked. `False` restores the previous behaviour.
- `orient=True` puts every reported motif in the canonical (Jolma) orientation at
  the end of the run. `motif["orientation_flipped"]` says which were turned, and
  `orient=False` reports them as found.

## Theoretical basis

Motif mining follows four principles.

**Local maxima (seeds).** A binding mode gives an enrichment peak in k-mer space.
k-mers that partly overlap the optimal site, or carry a mismatch, are also enriched,
but less. A k-mer whose excess count (signal − scaled background) is higher than
that of every neighbour is a *local maximum*. Neighbours are k-mers one substitution
away, shifted by one base, or one base longer or shorter. Each independent binding
mode — a monomer, a dimer with a given spacing, a secondary specificity — gives its
own local maximum, so seeds represent distinct modes rather than variants of the
strongest one. This is the Autoseed approach of Nitta et al. (2015), which uses the
Huddinge distance: substitutions plus shifts. Weaker modes that do not form their
own local maxima can be investigated by shoulder detection.

**Multinomial PWM counting.** A PWM assumes that positions contribute independently.
Under that assumption, the distribution of bases at one position can be measured
without bias from sites that match the seed at all *other* positions
(Jolma et al. 2013, Fig. 1B):

- An exact match adds to every column.
- A site with one mismatch adds only to its mismatched column.

Selecting sites by the seed then does not bias the column being measured, because
that column is the only free one. Random sequence gives background frequencies,
not a motif.

The simpler approach fails: collect all sites within one mismatch of the seed,
align them and count bases per column. Each column is then counted from sites that
were selected *because* they match the seed there, so the seed comes back by
construction. In random sequence, take an 8-base seed. For every exact match there
are 24 one-mismatch sites (8 positions × 3 bases). A given column is mismatched in
only 3 of these 25, so it shows the seed base at 22/25 = 88%. The flanks come out
at background: a clean, specific-looking 8-base motif from sequence that contains
none. The multinomial rule counts that column only from the exact match and the
3 sites mismatched at that column, giving 1 : 1 : 1 : 1, i.e. 25% per base. The
same bias inflates real motifs, making them look more specific than the data
support. An ADM is built the same way for adjacent pairs.

**Shard extension: signal is low-dimensional, noise is not.** Sampling noise changes
the count of every k-mer, so from any point in sequence space it spreads equally in
all directions: every base at every position. Noise therefore fills a
high-dimensional sphere. A PWM describes a much lower-dimensional object. Binding
energy is roughly additive, so affinity falls multiplicatively with each mismatch,
and enriched sequences form a thin, elongated region along the consensus — a
*shard* — with only a few tolerated directions at each position. We therefore look
for shards, not hyperspheres.

Long k-mers have low counts and so high sampling noise. Instead of smoothing over
a sphere, which would mix noise into the signal, we subtract. When a seed with
excess E₀ is extended by n bases, two outcomes are possible: if the added positions
carry no information the excess splits evenly, each extension keeping E₀ / 4ⁿ, the
sphere share; if they carry information, one extension keeps more. The score is
therefore excess − E₀ / 4ⁿ. It is a subtraction in count units, so it can be
compared directly with Poisson noise: an extension must exceed it by z standard
deviations.

Why subtraction rather than division. Enrichment is naturally a ratio, and for
perfectly measured data division is the correct choice; it then finds the same
local maxima as subtraction. With sampling noise the two behave very differently.
A ratio of small counts is dominated by noise — 3 counts against 0 is an infinite
enrichment — so ratios favour rare, long, noisy k-mers. A difference is in count
units, its noise grows only as the square root of the counts, and a few chance
counts cannot produce a large value. The chosen extension is the local maximum of
this score on the graph of k-mers containing the seed: the longest extension that
still carries information. It is one pass with no iteration, so the seed's core
cannot drift to another binding mode, and the PWM is then built once from it with
the multinomial rule.

**Distinguishing related specificities.** Overall motif similarity can obscure
biologically important differences at individual positions. Motifs are therefore
also compared using column-level differences, accounting for sampling uncertainty
and differences in selection stringency. Related but distinguishable motifs are
retained as variants within motif families.

Nitta KR, Jolma A, Yin Y, et al. (2015) Conservation of transcription factor binding
specificities across 600 million years of bilateria evolution. *eLife* 4:e04837.

Jolma A, Yan J, Whitington T, et al. (2013) DNA-binding specificities of human
transcription factors. *Cell* 152:327–339.

## Install

Requires Python 3.8+, NumPy and a C compiler.

```bash
pip install .                                            # from this folder
pip install git+https://github.com/jutaipal/motifscan.git
```

The repository is named `motifscan`; the Python package is `tss_motif`. Import it
from outside the source folder, or the uncompiled copy there shadows the installed
one.

The standalone heatmap CLI is unchanged:

```bash
gcc -O3 -march=native -pthread -o tss_motif_heatmap src/tss_motif_heatmap_v2.c -lm
```

## Examples

### Positional motif analysis

FASTA headers contain the anchor position, e.g. `>read17_pos_250`.
Alternatively, `pos` fixes the anchor position for all reads.

```python
import tss_motif as tm

r = tm.scan_tss("reads.fa", posbase=0,
                motifs=["MA0079.5_SP1"], window=100)
```

Results have dimensions motif × strand × position:

- `raw`: observed motif hits.
- `potential`: number of reads in which the motif fits.
- `site`: hits divided by potential sites.
- `row`: site frequency relative to its motif/strand mean.
- `total`: site frequency relative to the overall mean.

### Map known motifs in a genome

```python
g = tm.scan_genome("genome.fa", motifs=["MA0079.5_SP1"], frac=0.9)
print(g["hits"][:5])
```

Hits carry chromosome, position, motif, strand and score.
Custom matrices can be added using `register_motifs`.
For large motif panels (`scan_tss`, `scan_genome`, `known_motifs`), pass `gpu=True` (or `gpu="auto"` / `"cuda:0"` / `"mps"`) to use the optional PyTorch `conv1d` backend (`pip install 'tss_motif[gpu]'`). With `gpu=True`, the scanner runs a live device & free-VRAM smoke check: if no healthy GPU is available, modest workloads fall back to the C CPU scanner with a warning, while very large workloads exit cleanly with an actionable error instead of stalling on CPU.

### Discover motifs from sequence

```python
bg = tm.gc_matched_background("genome.fa", "peaks.bed")
a = tm.autoseed("genome.fa", "genome.fa",
                signal_regions="peaks.bed",
                background_regions=bg["regions"])
tm.write_results(a, "results/peaks")
```

Alternatively, use sequence files with either a measured or a generated background:

```python
a = tm.autoseed("reads.fa", "background.fa")
a = tm.autoseed("reads.fa", "markov_ladder")
```

Results include motif matrices, database matches and sequence logos.

### Discover motifs from model attributions

```python
x, s = tm.load_attributions("shap.h5")
r = tm.attribution_motifs(x, s, sign="both")
```

High-attribution regions form the signal and the remainder of the same
sequences forms the background. Positive and negative attributions can be
analysed separately. An optional model function allows direct measurement
of each discovered motif's effect on the model output.

## Further information

See [the user guide](docs/GUIDE.md) for all functions, parameters, file formats
and tests, and [examples/run_examples.py](examples/run_examples.py) for
examples using synthetic data.
