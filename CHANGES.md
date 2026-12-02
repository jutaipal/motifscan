# Changes

## v1.0.1 (2026-12-02)

Bug fixes, one small addition to `attribution_motifs`, and automatic tests.

### Fixed
- macOS build: `#include <limits.h>` added (INT_MAX in extend.c; glibc includes it indirectly, macOS does not).
  `tests/asan_harness.c` updated to the current `tss_motif_counts` arguments.
- PWM match threshold is >= (as documented), now with a 1e-9 rounding margin: a site scoring exactly the cutoff
  can sum one rounding step below it, so at frac=1.0 the consensus of 480 of the 1,260 motifs was not reported
  (`Findpwmmatch_from_bitstream`, one line). scan_tss / scan_genome / count tests unchanged (PASS); motif building
  (cutoff already has a 0.0001 margin) identical to localmax-motif and autoseed.
- `attribution_motifs` with `model=`: the dinucleotide shuffle looped forever on sequences ending in a non-ACGT
  base (now a plain shuffle for sequences with non-ACGT bases); lower-case (soft-masked) sequences given as text
  were read as non-ACGT (now upper-cased); the negative pass's model matrix is built from minus the output (a
  repressor's preferred base lowers it); concurrent calls no longer share one in-memory buffer name;
  `similar_to_positive` is always present (None) on negative-pass motifs.
- `attribution_motifs`: `min_fold_per_bp` (default 1.2) rejects motifs not enriched per bp in the
  high-attribution windows (a planted decoy without attribution passed autoseed's fold test when one motif
  dominated the windows); results on the two test models unchanged.

### New
- `attribution_motifs` with `model=`: the reads' motif is compared with the model's (rescaled to equal
  information content): `model_similarity`, `model_differs`, `model_differs_columns`, `model_flank_columns`,
  `model_pwm_scaled`.
- `tests/test_quick.py` (pytest, synthetic data, ~10 s) and a GitHub Actions workflow running it on Linux and
  macOS at every push.

## v1.0.0 (2026-12-01)

First complete release: motif scanning, k-mer counting, de novo motif mining and the generative model v1.

### New
- `attribution_motifs`: de novo motifs from model attributions (DeepLIFT / DeepSHAP / ISM; chromBPNet .h5 via
  `load_attributions`) without seqlet clustering: high-attribution windows are the signal, the rest of the same
  sequences the background, autoseed runs unchanged; sign="negative" / "both" for repressor motifs;
  `count_threshold` scaled to the signal size, `min_fold` 2; optional `model=` gives each motif's in silico
  effect (consensus planted in shuffled sequences, as Sahu et al. 2022), a model-derived matrix and
  `sign_conflict`. Examples: `examples/run_examples.py` sections 7 (GC-matched background) and 8 (attributions). C input can
  now be in memory ("mem:" paths, `tss_mem_register`).
- `find_seeds`: local-maximum k-mers, ported from localmax-motif k-mer mode. Seeds are found against a background
  file or a low-order Markov model, which can come from any genome or region set.
- `extend_seeds`: ported from seedextender. A new conditional rule (incremental excess by subtraction, z = 4)
  stops extension along repeat consensus sequences.
- `build_motifs` / `MotifSource`: ported from localmax-motif motif mode (multinomial, background subtraction).
  Seeds run in parallel, and long sequences are tiled.
- `motif_similarity`: ported from motifsimilarity.
- `autoseed`: the autoseed_v2.2.py pipeline, run in memory, with SVG logos and TF-class guesses.
  - New `seed_sort="excess"`.
  - New default `refine="expectation"`:
    - each column is tested against the background composition;
    - a seed may not lose excess, following the local-max rule per 2 bits;
    - a final enrichment test is applied (`motif_z`).
- `gc_matched_background`: GC/CpG-matched genomic background windows. Every region option also accepts these
  in-memory regions as a dict.
- `gc_matched_background(match="dinucleotide", candidate_regions=...)`: whole dinucleotide composition matched,
  windows optionally taken from a region set (e.g. open chromatin of other cell types).
- `autoseed(min_fold=1.2)`: final motifs need at least 1.2-fold enrichment (None = off).
- `gc_matched_background` in C (src/bgmatch.c): whole genome in ~20 s and ~1 GB (Python version: 8-20 min);
  identical to the pure Python reference (tests/bg_reference.py, tests/test_background.py); ties broken by
  random order, search widens ring by ring when a region's bins are exhausted.
- `set_soft_mask(True)`: lowercase (soft-masked repeat) bases are read as N by every function.
- `best_motif` (bestmotif in C, src/bestmatch.c; default gapped 8 with alignment prefilter, ~1 s per motif):
  best database match, contamination check, alignment SVG;
  `autoseed` annotates each motif and the merged SVG with it (`best_match=True`).
- Dinucleotide (CpG) correction of motif counts for genomic data (`dinucleotide_correction`: "local" (default
  for regions on a genome), "site", "flanks", False; `dinucleotide_table` for your own model).
- Generative model v1 (`fit_generative_model`, `generate_sequences`, `compare_sequences`): a Markov background
  plus measured motif sites, sampled with exact forward-backward bridge sampling, compared with real data.
- `legacy=True` reproduces localmax-motif v0.21, seedextender v1.1 and autoseed_v2.2.py exactly. The tests check
  every output file and the merged SVG.

### Bugs found in the original programs

| Program | Bug | Status in the program | tss_motif |
|---|---|---|---|
| localmax-motif | `.enrichment` uninitialised: lambda was garbage (~0), so motifs were not background corrected | fixed in v0.21 | fixed |
| localmax-motif | motif mode: for reads matching on the first-scanned strand, that strand was counted twice and the other not at all (reverse-complement scratch buffer overwritten) | open | fixed (legacy mode reproduces it) |
| localmax-motif | `-lambda` and `-noback` have no effect | open | `lambda_`, `background_correction` work |
| localmax-motif | k-mer mode: background scale truncated to an integer when signal and background sizes differ | open | fixed (exact scale) |
| localmax-motif | ungapped k-mers: reads shorter than k hang (unsigned underflow) | open | fixed |
| localmax-motif | reads longer than ~480 bp overflow a 16-word buffer in motif mode | open | fixed (tiling) |
| localmax-motif | `lowmask_ULL[-1]` read out of bounds in Localmax (value unused) | open | guarded |
| localmax-motif | forward strand k-mers counted twice for lambda (no effect, ratio) | open | fixed |
| localmax-motif | `Iupac_to_pwm` leaks the `canbe` array (37 bytes per seed) | open | fixed |
| seedextender | seed counts read from columns 2-3 instead of 3-4 | fixed in v1.1 | fixed |
| seedextender | N counted as A in k-mers | open | k-mers with N are not counted |
| seedextender | alignment reads past the sequence end (garbage, as A on x86) | open | returns no match |
| autoseed_v2.2.py | convergence history shared by all seeds (a seed stops when it reaches any earlier seed's consensus) | open | per seed (legacy mode reproduces it) |
| autoseed_v2.2.py | consensus judged against 25 % per base: in GC-rich genomic regions flanks become S/V/B and motifs degenerate | design | `refine="expectation"` |
| motifsimilarity | all-zero column gives nan | open | column set to 0.25 (`fix_zero_columns`) |
| bestmotif | `normalized_pwm_init` allocates `sizeof(T) * width + 5` bytes and writes `width + 5` elements: heap overflow (aborts on Linux) | open | fixed |
| genint | `Nlength` used before it is set (line 622) | open | not ported |
| genint | rejected motif instance printed as a random sequence | open | not ported |

Tests: `tests/test_*_vs_cli.py` compare the library with each program; `tests/test_motifs.py`, `test_seeds.py`,
`test_kmers.py`, `test_regions.py` and `test_genome.py` are self-tests; `tests/asan_harness.c` runs the C code
under AddressSanitizer.
