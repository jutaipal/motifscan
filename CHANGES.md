# Changes

## v1.11.0 (2026-12-28)

### New
- Optional PyTorch GPU (`conv1d`) scanning backend (`gpu=False` by default) for `scan_tss`, `scan_genome`,
  and `known_motifs` (`pip install 'tss_motif[gpu]'`; default package stays NumPy-only).
  - Non-fragile device readiness probe: checks PyTorch import, CUDA/MPS availability, free CUDA VRAM
    (>= 160 MiB), and a live `conv1d` smoke test before scanning.
  - Workload-aware fallback on `gpu=True`: if no working GPU is available (or a mid-scan GPU error occurs),
    modest workloads (<= 5e10 estimated motif-bp, accounting for BED `regions` mask size) warn and fall back
    seamlessly to the C CPU scanner; very large workloads (e.g. whole-genome full-DB scans) raise a clear
    `RuntimeError` instead of stalling silently on CPU (`gpu="auto"` always falls back to C).
  - `known_motifs(..., gpu=True)` aggregates motif hit counts directly on GPU (`counts_only=True`).
- Exact-pattern fallback acceptance (`exact_z="auto"`, default `6.0` with `length_rule="shard"`) with
  per-tile sequence-level variance (`tss_motif_counts_var`) and `"copper"` tier in `autoseed` /
  `tier_by_halves` / `tiered_autoseed`, recovering sharp motifs (AP-1, CRE, GATA2, E-box, NRF1) whose
  mismatches=1 neighbours dilute PWM enrichment while keeping 0 FPs on real-sequence matched nulls.
- Reverse-complement seed deduplication before `top_n` in `autoseed` (non-legacy mode), doubling effective
  extender capacity and cutting runtime.

### Changed
- `autoseed` defaults to `length_rule="shard"` (with binomial-thinning conditional noise for `d < 0`) and
  `seed_min_z="auto"` (`5.0` under shard, disabled under `length_rule="ratio"` or `legacy=True`).

### Fixed
- `attribution._dinuc_shuffle` (used by `autoseed(..., background="dinucleotide_shuffle")`) now keeps
  non-ACGT characters (`N` from `suppress_microsatellites` or lowercase soft-masked repeats) fixed in place
  and dinucleotide-shuffles each contiguous uppercase `ACGT` run independently, fixing distorted background
  k-mer totals and dinucleotide counts.

## v1.10.3 – v1.10.4 (2026-12-19 – 2026-12-27)

- Composition/dinucleotide background controls (`dinucleotide_correction="local"`,
  `suppress_microsatellites`, `report_width="ic"`), `keep_features`, `gc_matched_background`, soft-masking,
  and golden/validation test coverage.

## v1.10.2 (2026-12-18)

### New
- `autoseed(signal, "markov", markov_order=2)` runs without a background file: an order-`markov_order` Markov
  chain (1..5, default 2; `generate.markov_fit`, both strands) is fitted on the signal reads and sampled to as
  many reads as the signal, with its length distribution (`generate.generate_sequences`, background only); the
  sampled reads are the background. `shuffle_seed` (default 0) sets the sampling. Lower case is read as bases
  unless soft masking is on. Signal must be a sequence file (regions raise ValueError). Going above order 3
  risks losing sensitivity: an order-m chain reproduces every (m+1)-mer, so short motif cores (6-mers at order
  5) are absorbed into the background; orders 4-5 give a warning. The sampler's batch size is reduced with the
  order so that it holds about 4e7 floats (order 5: 527 MB peak on 3,000 promoter reads). On TSS +-500 bp
  promoter reads, order 2 gives the same background as `fit_generative_model` + `generate_sequences` with the
  same seed at the same batch size. Nothing else in `autoseed` changed.

### Changed
- `generate.markov_fit` accepts orders 0..5 (was 0..3), so `fit_generative_model` does too.

## v1.10.1 (2026-12-18)

### New
- `autoseed(signal, "dinucleotide_shuffle")` runs without a background file: each signal read is
  dinucleotide-shuffled on its own (exact counts, Altschul & Erickson 1985, the existing
  `attribution._dinuc_shuffle`; first and last base kept) and the shuffled reads are the background, for de
  novo discovery when no background set exists. `shuffle_seed` (default 0) sets the shuffle. Reads with
  non-ACGT bases get a plain shuffle (base counts only); lower case is read as bases unless soft masking is on.
  Signal must be a sequence file (regions raise ValueError). Nothing else in `autoseed` changed.

## v1.10.0 (2026-12-17)

### Fixed
- The `fold` column of the autoseed TSV and of the HTML report was `sites_signal / sites_background`, which is
  not an enrichment: the two counts have different denominators whenever the signal and background sets differ
  in size, which is the normal case. On a 1500-read signal set against 6000 background reads it read 2.32
  where the enrichment is 10.44, and on a 5000 against 20000 set 0.75 where it is 3.04 - out by the ratio of
  the two set sizes, and only correct when they are equal. The package's own `_site_fold`, which `min_fold`
  filters on, has always been `signal sites / (lambda * background sites / sizefactor)`, so the report
  disagreed with the filter applied to the same motifs. The reported motif now carries `fold` from that
  computation and both the TSV and the report use it; `.pfme` writes the same value. `known_motifs` was
  already correct and is unchanged.
- Noted for whoever reads the numbers: the rate ratio `signal_percent / background_percent` is close to the
  reported fold but not equal to it, 9.30 against 10.44 in the case above, because lambda is estimated from
  counted bases rather than from the read counts.

### New
- `autoseed(pfme=True)` writes a `.pfme` file beside each `.pfm`: the same matrix carrying its own
  uncertainty. Ten self-contained lines per motif - a name line, four rows of background-corrected counts with
  negatives kept, four rows of the standard error of the cell above, and one row of key=value fields. A
  corrected cell is `c = f*s - lam*b` and its error `e = sqrt(f^2*s + lam^2*b)`, taking the raw signal and
  background counts as independent Poisson. Writing both, with `f` and `lam` in the stats row, loses nothing:
  `f*s = (e^2 + lam*c)/(f + lam)` and `lam*b = (e^2 - f*c)/(f + lam)` recover the raw counts exactly, so the
  format is information-equivalent to carrying four more rows of raw counts. That is why the errors are
  written with six significant digits rather than three - rounding them breaks the recovery, which is accurate
  to 5e-3 of an integer as written.
- Conventions: tabs only and no spaces anywhere, `_` inside any token that would contain one, exactly one `=`
  per stats field, counts `%.4f` and errors and scale factors `%.6g`. A field that was not computed is `ND`,
  for not determined rather than not detected, and `ND` never appears in the eight matrix rows, where a cell
  with no observations is a genuine `0.0000 +/- 0.0000`. Stats fields, in order: `format`, `generator`,
  `version`, `date`, `seed`, `mismatches`, `lambda`, `sizefactor`, `width`, `signal_reads`,
  `background_reads`, `sites_signal`, `sites_background`, `signal_percent`, `background_percent`, `fold`,
  `tier`, `prominence`.
- Two things the format states rather than hides. Negative cells are kept, since `-12.0000 +/- 5.91271` is a
  measurement and clamping it at zero throws that away, so those cells differ from the `.pfm` written beside
  it. And the four cells of a column are treated as independent Poisson while a site contributes to exactly
  one base per column, so the true within-column correlation is negative and these errors are mildly
  conservative there - the safe direction for a similarity test. Per-column depth is not stored because it is
  recoverable and varies hugely within one motif: for a planted spaced dimer the flanks rest on about 950
  sites, the half sites on about 230 and the gap on 106.

## v1.9.0 (2026-12-17)

### New
- Every reported motif now carries the topographical prominence of its k-mer local maximum, computed by
  default. The ordering is unchanged: `prominence="sort"` reorders by it and `prominence=False` skips the
  computation. Prominence is the height above the highest col joining the maximum to any higher one, found by
  flooding the k-mer graph over the gap configurations the motifs use. A chance maximum on the flank of a real
  motif is shallow by construction, so the statistic needs no background model and no threshold. On simulated
  data a planted monomer scores 721 and a planted dimer 58 against 3-11 for six chance maxima built from one
  enriched half beside a flat partner. `tss_motif.prominence.motif_prominence()` is the standalone entry
  point. The counts come from the seed search rather than a second pass: `find_seeds(keep_heights=True)`
  returns the excess per gap configuration while the tables are still allocated, and the flooding is in C
  (`src/prominence.c`, 0.25 s for 852k nodes against 9.0 s in Python). Together these make it free: 109 s with
  it against 110 s without on a 2000-peak ATAC set. The Python implementation stays in the package as the
  reference the tests compare against, node for node.
- `autoseed(shoulder=n)` reports weaker motifs sitting on the slope of the n strongest motifs, which need not
  form local maxima of their own. The multiplicative no-interaction rule is applied to the motif-derived
  excess rather than to enrichment, `e_expected = e(S) r_p(b1) r_q(b2)` with the background added back,
  because on enrichment a single planted motif produced 122 false shoulders out of 252 and on the excess scale
  none. Nothing is subtracted from the counts: the expectation is a prediction from the dominant k-mer's own
  slope. The statistic is in C (`src/shoulder.c`) with the Python version kept as the reference;
  `tss_motif.shoulder.find_shoulders()` is the standalone entry point. It is off by default. The statistic
  itself is sound - no candidate above z = 4 in 2436 tests across two nulls, and it recovers motifs the
  pipeline reports as separate maxima (GATA at z = 11.3, ETV7 at z = 8.7) - but inspecting what it returns
  shows the candidates are overwhelmingly the neighbourhood of the motif they sit beside. Of 78 candidates
  examined across K562, GM12878 and Sahu, most are duplicates of a reported motif, the same TF as one, or a
  variant one or two columns past the redundancy cutoff; in the Sahu set none was a new factor, and its best-
  scoring candidate, `CCGGAAAC` at POU1F1 0.90, is one column from the reported ETS motif `CCGGAAGT` and
  carries the POU1F1 name only because the database match says so. It also costs about a quarter of the run on
  genomic data (87 s to 108 s on a 2000-peak ATAC set) for its own pass of k-mer counting. Worth having to
  inspect a particular motif's neighbourhood, not worth running by default.
- Motifs are now tiered by replication, by default. `autoseed` runs the whole dataset and then each half of
  it, and tags every motif gold when both halves find it too and silver when only the whole run does; shoulder
  candidates are bronze. The motifs and their matrices always come from the whole run, where the counts are
  best - the halves only vote. `fast=True` skips the two half runs and reports no tier: 113 s against 221 s on
  K562 top-10k. `tss_motif.replicate.tiered_autoseed()` remains as a standalone entry point. Unlike every
  single-run proxy tried this separates: on K562 top-10k 93% of gold motifs match the database against 50% of
  silver, gold being the expected set - AP-1, SP, ETS, CREB, SPIB, BANP, GATA - and on the dimer simulation
  gold is exactly the two planted motifs with all six chance maxima silver. A database match tiers nothing by
  itself, since shoulder candidates sit beside well-characterised motifs and match best of the three (76%
  against 55% for gold), and prominence does not either, since two of the most reproducible motifs sit on
  flanks at prominence 0. It needs data to divide: on a 2000-peak set, where each half is 1000 peaks, the
  separation nearly disappears.
- Which replication scheme, measured on K562 top-10k, keratinocyte top-10k, K562-specific 2k and the Sahu
  promoters: two independent halves separate best, and most cheaply. Averaged over the four sets the gold and
  silver match rates are 79% and 38% for halves, against 70/35 for three 80% subsamples all agreeing, 73/38
  for five all agreeing, 67/30 for four of five, and 60/35 for two of three - separations of 41, 35, 35, 36
  and 26 points. Subsampling at 80% keeps more data in each vote but the subsamples overlap by about two
  thirds, so agreeing tells you less; two disjoint halves are the stronger test, and they cost two runs rather
  than three or five. Halves are also stricter, 15 gold against 20-26 on K562, so the choice is purity over
  quantity. Discovery itself is unaffected either way: the reported motifs and their matrices always come from
  the whole dataset, and only the vote is split.
- Matching a motif between runs is on the seed, not the matrix, and the gap structure has to agree. The column
  statistic is the wrong tool for it: on halves of a 10k peak set it calls 5 of 11 identically-seeded pairs
  different, recovering 32% of a half's motifs where the seed rule recovers 60%, and the pairs it misses are
  plain (TCTCGCGA against TCTCGCGA). The seed rule allows either strand, a shift of up to two positions and
  one mismatched letter, but gap columns must line up with gap columns: TTCCGGAA and TTCCnGGAA are an ETS
  monomer and a spaced ETS dimer, and GTCAnnTGAC and GTCAnnnTGAC are two spacings of one dimer, so none of
  these is the same motif.

- How deep the shoulder should look was measured on twelve datasets (Sahu STARR-seq promoters, four ENCODE
  top-10k sets, five cell-type-specific sets, shared peaks, GENCODE promoters) by running each with ten
  dominants and slicing the result. Counting a candidate as a gain when it matches the database at 0.3 or
  better and differs from every reported motif by the column statistic, the yield per dominant is flat with
  depth: 1.83 at the first, then 2.28, 2.27 and 2.25 at depths 3, 5 and 10, and the tenth-ranked motif yields
  as many as the first (27 against 22 over the twelve sets). A process that found new factors would decay with
  depth; a flat yield says the criterion is met by the neighbourhood structure around any strong motif. Depth
  therefore buys a longer advisory list, not a better one - 7.7 candidates per dataset at depth 1, 24 at depth
  3, 70 at depth 10 - so the default stays at three. The threshold stays at z = 4: with ten dominants the
  nulls produced nothing above it in 2436 tests, the highest being 3.16 in random sequence and 3.07 in halved
  genomic windows.

### Measured on eight datasets (Sahu STARR-seq promoters, four ENCODE top-10k sets, two cell-type-specific
### 2k sets, GENCODE promoters)
- Prominence is not an improvement as an ordering: precision at 10 against the motif database is better on
  two sets, worse on two and equal on four. It must not be used as a filter: of the motifs it would drop as
  flanks, every one that matched the database is distinct from all other reported motifs by the package's own
  column statistic, including CREB3L4 at 0.81, FIGLA at 0.84 and IRX1 at 0.47. That is why prominence is
  reported but never reorders the list unless asked and never drops a motif.
- The shoulder does add candidates: of 20 checked, 18 differ from the dominant motif and 17 from every motif
  the run reported, among them POU1F1 at 0.90 in the Sahu set and JDP2 at 0.77 and ATF3 at 0.73 in K562.
  These are matrices the local-maximum search never reaches, so they are reported for inspection rather than
  accepted automatically.

### Fixed
- Internal helpers wiped the user's registered matrices. `column_difference`, `compare_motifs`,
  `align_offset`, `known_motifs` with your own matrices and three helpers in `autoseed` registered temporary
  matrices and then called `clear_motifs()`, deleting whatever the user had registered and leaving their
  indices pointing at nothing. `register_motifs` now records the registration and the new `_temp_motifs`
  context manager puts it back afterwards, on exceptions too.
- `best_motif(database="all")` and `database="bestmotif"` searched the user's registered matrices as well as
  the inlined database, so a registered copy of a database motif tied with the real entry. They now cover the
  inlined database only; naming a registered matrix explicitly still works.
- `known_motifs` raised UnicodeDecodeError on a gzipped input file, although `scan_genome` reads `.gz`
  itself. Gzip is now detected by its magic number and read with `gzip.open`.
- Per-motif `frac_cutoffs` and `score_cutoffs` did not accept the name of a registered motif, though
  selecting one by name has worked since 1.8.0.
- `known_motifs` reported `fold = inf` for a motif with no hits in either the signal or the background, so it
  passed any `min_fold` filter. Such a row now reports `nan` and is kept only when no fold filter is set;
  `fold` stays `inf` when there are signal hits and no background hits.
- The fallback matrix reader used without motifteach dropped numeric tokens such as `1E-3` and `+5`, silently
  shortening a row rather than failing. Every token that parses as a float is now read.
- `tests/test_genome.py` hard-coded `INLINED_MOTIFS[1260]` and failed since the table grew to 1987 entries.
  The README said 1,260 motifs and version 1.6.0.
- `tests/test_fixes_2026_12.py` (new) covers all of the above and prints ALL OK.

- Prominence tie handling, found by checking the flooding against the definition computed independently as a
  widest-path threshold sweep. A node on a plateau was absorbed silently and then reported with its full
  height, putting it at the top of the list, and when two peaks had exactly equal height which one closed the
  other depended on set iteration order, so their prominences could swap. Equal heights now break by index,
  giving a strict total order, and the flooding matches the definition exactly.
- The shoulder chose its dominant motif after the prominence sort, so the two options interacted; it now
  takes it from the pipeline's own order.

## v1.8.0 (2026-12-14)

### New
- The column statistic can remove a stringency difference before testing: `column_difference(normalise=True)`
  fits one sharpening exponent for the pair and applies half of it to each matrix. Selection stringency
  (SELEX cycle, protein concentration, peak strength) scales every log-odds of a motif by a common factor, so
  the same motif measured twice differs in information content without differing in preference. Without this
  the shift floor absorbs a moderate difference and no more: on a 21.5 bit motif resampled at 2000 sites per
  column, an exponent of 1.6 (24.3 bits) still reads as the same motif but 2.0 (25.2 bits) does not; with it
  an exponent of 3.0 still reads as the same, while ETS class I against class II stays different.
  `fit_exponent` and `apply_exponent` are public. Two details decide whether this works: the exponent is
  estimated as the median ratio of the top-two-base log-odds, because a least-squares slope over all four
  bases collapses towards 1 - a cell that is zero in both matrices carries the same pseudocounted value
  whatever the exponent is - and half the exponent is applied to each matrix rather than all of it to one, so
  the test stays symmetric. Applied one-sided and unbounded it let a 0.9 bit initiator profile be sharpened
  into agreement with 165 unrelated entries.
- Motif classes: `motif_class(name)` and `motif_classes()` give, for each of the 1987 database entries, the
  class it belongs to - a group the column statistic cannot tell apart once a stringency difference is
  removed, matched over the informative extent of both motifs. The classes are clustered over the whole
  source (all 3933 Table S1 matrices and all 1019 JASPAR CORE vertebrate profiles, 4961 in total), not only
  over the entries that became database entries, so membership uses every matrix as evidence and every matrix
  is a candidate class centre; each class is then named after its best-named member, preferring a monomeric
  human entry over the greedy centre. 1796 classes over the database entries, 1644 of them a single entry:
  under this criterion most entries are genuinely distinguishable, and only the closest paralogs group
  (ELK1 with ELK3 and FLI1, ELF1 with ETV2, MYOD1 with MYOG), while SPI1, GATA1, GATA2, CTCF and MAFK keep
  their own. Requiring the match to span the informative extent of both motifs is what keeps families apart:
  over a four-column window a CAP-SELEX composite is indistinguishable from several unrelated monomers and
  bridges them into one class - without that requirement one class ran to 131 entries spanning ARNT, BACH1,
  BATF and BARHL2.
- `autoseed` reports both labels: `best_match["best"]` names the individual entry and `best_match["class"]`
  its class, so a motif matched to an awkwardly named composite entry (`gntR_ATF7_spacing_CAP-SELEX_ID-2652`)
  still reports the class JUN. The class is a column in `prefix_summary.tsv` and in the HTML report, and
  `docs/motif_database.tsv` carries it for every entry.

### Changed
- `autoseed(column_normalise=True)` (new, default): deduplication, family grouping and identification remove a
  stringency difference before comparing.
- `autoseed(match_columns=True)` (new, default): among database entries within 2 per cent of the best cosine
  score, the one differing in fewest columns is reported, and the count is kept as
  `best_match["differing_columns"]`. The margin is deliberately tight - at 10 per cent the column count starts
  trading a clearly better match for a marginally cleaner one, which on K562 relabelled an ETS motif from
  ELF5 (0.95) to a HOXB2_ELK1 composite (0.84).
- `python -m tss_motif.compare` reports the plain verdict and the normalised one with the fitted exponent;
  `--normalise` tests only the normalised version.

## v1.7.0 (2026-12-14)

### Changed
- The inlined motif database is rebuilt from the 2026 collection: 1,260 -> 1,987 profiles. 1,510 are
  representatives reclustered from the 3,933 matrices of Supplementary Table S1 with the package's own column
  statistic (align, then per column z >= 4 and shift >= 0.25), as a greedy minimum dominating set of the graph
  of indistinguishable matrices, with ties resolved in favour of monomeric matrices, then human HGNC symbols,
  then information content; 449 are JASPAR CORE vertebrate profiles (JASPAR2026) that no representative
  matched, excluding those within 0.8 gapped cosine of one; the 28 extra TSS, consensus and MA profiles are
  carried over unchanged. Names are `TF1[_TF2]_type_experiment_ID` and `MAxxxx.y_Name`; every matrix keeps its
  original reference in the shipped table. Monomeric coverage rises from 212 to 408 entries, which is what the
  old database lacked: on K562 ATAC peaks the SPI-class ETS motif now matches `SPIB_monomeric` at 0.89 instead
  of the `SPIB_HOXC10` dimer at 0.33, and matched motifs go from 19 to 23 of 31. One JASPAR profile was left
  out because the scanner supports widths 1..32 and it is 33 wide.
- `match_factors` skips the motif-type and `ID-nnnn` tokens of the new names, so `SPIB_monomeric_HT-SELEX_ID-3277`
  reports SPIB while old-style dimer names still report both factors.

### New
- `autoseed(match_width=True)` (default): the reported database match is the best entry whose number of
  informative blocks fits the query, among entries scoring at least 0.9x the best score, so a dimer entry whose
  matching half scores a fraction higher is not reported for a monomer-sized motif; the unconstrained best is
  kept as `best_match["best_any"]`. The cosine itself does pad flanks (max(k1,k2)-2 background columns on both
  matrices) but charges almost nothing for a second informative half: a target containing two copies of the
  query scores 1.000 in the ungapped mode.
- Written `.svg` files carry a provenance comment after the DOCTYPE: package version, UTC timestamp, the run's
  similarity and seed settings, the database size, and one line per motif with label, seed, site counts, fold
  and database match. The comment is placed after the XML declaration and escapes `--`, so the file still
  parses as XML.
- `tss_motif.__version__`.

### Fixed
- `motif_database()` enumerated only the inlined table, so matrices added with `register_motifs` were invisible
  to `best_motif`; it now uses `tss_motifs_total_count()`.

## v1.6.1 (2026-12-14)

### Changed
- `autoseed(seed_sort=)` now defaults to `"excess"` (was `"signal"`); `legacy=True` keeps `"signal"`. Ranking
  the top `top_n` seeds by signal count lets abundant low-enrichment k-mers crowd out real motifs: on K562 ATAC
  peaks GATA's best k-mer (`AGATAAGG`, 899 signal vs 149 background, 6.0-fold) is rank 31 by excess but far
  down by count, so GATA was never among the seeds. Matched database motifs across four datasets (Sahu STARR-seq
  promoters, K562/GM12878/HepG2 ATAC): 45 -> 60. The signal ranking contributed no TF family that the excess
  ranking misses on any of the four.
- `autoseed(count_threshold=)` now defaults to `"auto"`, which scales the minimum k-mer count with the size of
  the signal set (one count per 40 kb, clamped to 5..100); a number still sets it directly and `legacy=True`
  keeps 100. A fixed threshold discards real motifs in small sets: with 1000 peaks of 200 bp only 35 of 5257
  local maxima reach 100 counts, and GATA's best k-mer has 36, so it is dropped before seed finding. On 1000
  peaks the scaled threshold recovers GATA and CTCF (5 -> 8 matched motifs).

### Benchmarks
- Against the state of the art on identical K562 ATAC sequences (10000 peak summits +-100 bp vs 43915
  GC/dinucleotide-matched background, scored as a database match >= 0.3): motifscan 12 matched in 73 s and
  0.3 GB, STREME 5.4.1 8 matched in 784 s and 5.7 GB. On 30000 sequences motifscan 8 matched in 37 s,
  TF-MoDISco-lite 3.0.0 6 in 271 s plus CNN training, STREME 7 in 1696 s. All three fail on CTCF the same way:
  its full consensus needs the seed to relocate, and the result is then rejected as a GC-box duplicate.

## v1.6.0 (2026-12-12)

### Fixed
- Crash: the indices `register_motifs` returns (v1.5.0) made `best_motif`'s C functions read past the end of
  the motif database and segfault - `bestmatch.c` indexed `INLINED_MOTIFS[sel[i]]` unchecked in five places,
  including the public `tss_motif_db_name/width/matrix`, and `tss_best_match_align` rejected any index past
  the database. All now go through a bounds-checked accessor, so out-of-range indices return an error and
  registered matrices work in `best_motif` and the aligner as well as the scanner.

### New
- `similarity_rule="columns"` (default): two motifs are the same unless an aligned column differs by at least
  `column_z` (4.0) standard errors AND `column_shift` (0.15) in base frequency. Replicates merge at any depth
  where the gapped cosine fails below 0.05 at low counts, and ETS factors the cosine merged (SPI1, SPIB, EHF,
  ELF1 at 0.59-0.93) are kept apart. `tm.column_difference`, `tm.align_offset`.
- Families: the variants are grouped and labelled 1a, 1b, ... (`family`, `variant`, `label`,
  `summary["families"]`), so the top-level list stays as short as before. Sahu 42 motifs in 17 families,
  matched 18 against 12 for the old rule; four datasets together 52 matched against 40.
- `python -m tss_motif.compare`: a program for the column statistic, per-column table or `--tsv`, `--all` for
  every pair in a file, `--gapped N` to show the old cosine beside it.
- `tm.html_report(result)`, written by `write_results` as `<prefix>_report.html`: one self-contained file with
  a front page of family head motifs, collapsible families and a sortable table. Family names resolve both
  factors of a dimer experiment and carry the predicted TF class. The merged SVG is family-aware, logos carry
  a viewBox so wide motifs are not clipped, `<prefix>_summary.tsv` gains family, variant, label, sites, fold,
  and each .pfm is named by its label.
- `report_width="ic"` (default, `report_ic=0.40`): the reported matrix extends past the seed while the flank
  columns carry information against the background flank composition - a couple of bases, not the whole
  flank, since the bits do not grow with the site count.
- `similarity_prefilter` (0.3): pairs are ranked by Align_pwm (0.002 ms a pair) before the gapped score
  (3.5 ms); calibrated on 899 pairs, it skipped 78% of them and missed no duplicate.
- Tests: 34.

## v1.5.0 (2026-12-10)

### New
- `autoseed(mode=)`: `"denovo"` (default), `"known"` (no discovery) or `"both"` - known motifs scanned on the
  same sequences, with the same regions, summit and exclusions, so the numbers are comparable. `known=` takes
  the whole database, chosen names / indices, or your own matrices or a file of them (read with
  `motifteach.read_motifs` when installed); `known_frac`, `known_top`. With `"both"` each row carries the de
  novo motif that matches it best, so the found and the missed known motifs are visible.
- `known_motifs(...)`: the same table on its own - hits per kb of ACGT scanned, fold, and z against the count
  expected from the background rate.
- `register_motifs(matrices)` / `clear_motifs()`: hand your own count matrices to the C scanner; the returned
  indices work in `scan_genome`, `scan_tss` and `known_motifs` next to database names, so own matrices cost
  what database motifs cost (2 matrices over 2 x 10,000 x 200 bp: 0.03 s). `known_motifs` registers and clears
  by itself, so no Python scanning loop is left in the package.
- `pwm_filters`, `log_odds`, `max_scores`: motifs as log-odds convolution filters for sequence models (numpy,
  any framework); the handoff to motifteach.
- `extend_seeds(shard_mt=)` now defaults to True and autoseed's shard extension uses it: the z gate widens to
  `sqrt(z^2 + 2a ln4)` for the 4^a candidates of that length. One more matched motif on three of four test
  datasets at unchanged mean match score; random sequence still yields no motifs.
- Experimental shard variants, all off by default: `shard_parent`, `shard_null="composition"`,
  `shard_smooth`, `shard_ic`, `shard_col`. Tested on Sahu et al. and three ATAC sets; none improved on the
  default, and docs/GUIDE.md records what each does and why it did not. Masked-PWM site selection (leave one
  column out, bits budget), ratio and surprisal background corrections, a per-column lambda and a peak-flank
  local background were also tested and are not shipped.
- Tests: 30 (filters, known motifs with the database and with own matrices, registered matrices scanned
  identically by `scan_genome` and `known_motifs`, the three modes).

## v1.4.0 (2026-12-04)

### New
- `keep_features(randomize="genome", genome=, regions=, exclude=, same_chromosome=True, match_gc=True)`: the
  non-kept bases come from random genomic windows of the read's length (same chromosome by default, outside the
  reads' regions and `exclude`, GC-matched, random strand; `sample_from=` BED: only inside these regions, e.g.
  the training split); a control for sequence models with real genome structure in the redrawn sequence.
  Existing modes unchanged.
- docs/GUIDE.md: the feature-keeping approach and its uses (is a motif set complete; does a model rely on
  correlated features rather than the kept motifs).
- Tests: genome-window redraw and `sample_from` (tests/test_quick.py); genome mode in tests/asan_keepfeat.c.

## v1.3.0 (2026-12-03)

### New
- Shard seed extension (`extend_seeds(conditional="shard", shard_lambda=...)`, in C in the seedextender code;
  autoseed default `conditional="shard"`): one-pass local maximum on the graph of k-mers containing the seed,
  score = smoothed excess - seed excess / 4^added bases (subtraction only), an extension must exceed the seed by
  z x Poisson sd. `conditional=True` (incremental excess) and `False` (seedextender) remain.
- `autoseed(refine_loop="single")` (default): the PWM is built once from the extended seed; the seed is not
  changed, so seeds cannot jump between binding modes. `refine_loop="full"`: the previous refinement loop (with
  jump rescue). Random reads and random genomic windows give no motifs with any combination; on the Sahu et al.
  data and K562 / GM12878 / HepG2 ATAC peaks the new defaults give a higher mean database match (0.52 vs 0.41)
  and no jumps (docs/GUIDE.md, "Shard extension and single build"). `conditional=True, refine_loop="full"`
  reproduces v1.2.0; legacy=True is unchanged.
- Tests: brute-force check of the shard extension rule, no motifs from random data with every extension /
  refinement combination (tests/test_quick.py); shard mode in tests/asan_harness.c.

### Thanks
- Tim Kosfeld, for finding the read-edge bug in PWM counting (fixed in v1.2.0).

## v1.2.0 (2026-12-03)

### New
- autoseed ADM track (adjacent dinucleotide models, spacek40 -dinuc counting in C: `MotifSource.adm_counts`,
  `adm_from_counts`), separate from the PWM track (`adm_loop="refine"` default or `"dedup"`): `adm_motifs`,
  `adm_rejected`, `adm_svg`; per ADM a test against the PWM (dependence at specific adjacent pairs beyond
  sampling error): `adm_better`, `adm_note`, `adm_test`. `write_results` writes the PWM and ADM reports, .pfm,
  .adm and a summary. Counts identical to spacek40 for seeds without N (`tests/test_adm_vs_spacek.py`).
  Jump rescue (`rescue_jumps=True`, both tracks): a seed distinct at the start whose refinement ends similar
  to an accepted motif is refined again with the extension that caused the jump forbidden (backtracking); on
  the Sahu et al. data this keeps NRF1 (CGCATGCG, database match 0.75), TGCCCGGGCA and two gapped ACGT-half-site
  seeds that otherwise jump to p53 / CREB-like motifs (PWMs 13 -> 17). Seeds lying within an accepted motif's
  seed (either strand) are not rescued (duplicates from the start).
  Acceptance order (`accept_order`): every seed is refined first, then motifs are accepted by enrichment
  ("fold", default), z ("z") or seed order ("seed", as autoseed), both tracks. Sahu et al. data: "seed" 17 PWMs
  (9 matching the database >= 0.3), "z" 16 (7), "fold" 20 (10; adds the CACGTG E-box (ARNT2 0.58), ELF2 0.73,
  HOXC10 0.72, STAT-like 0.75; loses NRF1). motif_similarity: only_gapped and a per-matrix cache of the gapped
  score vectors (identical results, motifsimilarity test unchanged); autoseed 141 s -> about 100 s.
  `leash` option (default off): refinement keeps the original seed's core; tested, it blocks real changes
  more than jumps (docs/GUIDE.md).
  The ADM refine loop is the PWM track's loop run on the ADM's column counts (pairs counted into 5 flank bases
  each side, so seeds grow as in the PWM track). autoseed takes about 1.5 x longer with the ADM track
  (`adm=False` to skip).
  `adm_outside` (0 = multinomial 2, default; 1 = multinomial 3), compared on the Sahu et al. data (docs/GUIDE.md).

### Fixed
- PWM counting skipped the first base of each oriented read (loop condition `sequence_length > 1`, copied from
  localmax-motif.c line 402): a site starting at a read's first base (or ending at its last base, on the reverse
  strand) lost that column's count. Fixed in normal mode (`Multinomial_add_to_pwm_from_bitstream`, new argument
  `last_base`); legacy=True keeps the program's behaviour. Brute-force test of the Jolma 2013 Fig. 1B rule with
  sites at read edges added to tests/test_quick.py (reported by Tim Kosfeld).
- Tests: random signal vs random background gives no PWM and no ADM; ADM dependence p-values on random data
  are calibrated (69 pairs: 4.3 % below 0.05, none below 0.01).

## v1.1.0 (2026-12-03)

### New
- `keep_features` (genint-PWM -keepfeatures, in C): keep every motif match in each read, redraw the other bases
  from a model (estimated from the reads, a position-specific PFM, an adjacent dinucleotide model (.adm), or one
  base / dinucleotide model for all positions; dinucleotide models sampled exactly conditional on the kept bases)
  or by a per-read mono- or dinucleotide shuffle; genint's random or fixed threshold, protect_flanks and rescan
  filter. Feature detection identical to genint (`tests/test_keepfeatures_vs_genint.py`). `read_adm`,
  `write_adm`, `read_pfm`. Tests added to `tests/test_quick.py`; `tests/asan_keepfeat.c`.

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
