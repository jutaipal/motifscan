# Representative motif set - sources

1,987 position count matrices in motifscan 1.7.0: 1,510 reclustered from the Taipale laboratory collection,
449 added from JASPAR CORE vertebrates and 28 TSS, consensus and earlier-release JASPAR profiles carried over
from previous versions. `docs/motif_database.tsv` gives the original reference of every single matrix in its
`original_ref` column; the collections themselves are cited once each below.

## How the set was built

Matrices were compared with the noise-aware column statistic used by motifscan for deduplication: the two
matrices are aligned, then each aligned column is tested for a base-frequency difference larger than its own
sampling error (z >= 4) and large enough to matter (shift >= 0.25). Pairs that are not distinguishable by that
test form the edges of a graph over all 3,933 matrices of the source collection; the representatives are a
greedy minimum dominating set of that graph, so every matrix is either a representative or indistinguishable
from one. Ties are resolved in favour of monomeric matrices, then human HGNC symbols, then information content.
JASPAR entries were added only when they were distinguishable from every representative by the same test and
had no close match by the gapped k-mer cosine (< 0.8), which removes collection-convention duplicates. One
JASPAR profile was left out because the scanner supports motif widths 1..32 and it is 33 columns wide.

## Collections

- Taipale laboratory motif collection, Supplementary Table S1 (3,933 matrices, HT-SELEX / Methyl-HT-SELEX /
  CAP-SELEX). The original study of each matrix is named in `original_ref`: Jolma2013, Jolma2015, Nitta2015,
  Morgunova2015, Yin2017, Xie2025.
- JASPAR CORE vertebrates, JASPAR2026 release, retrieved with pyjaspar 4.0.0. Matrices taken from JASPAR are
  marked "derived from JASPAR, original ref: PMID ..." in `original_ref`, which names the primary experiment
  each profile was built from; cite those primary works for the individual motifs and JASPAR once for the
  collection.

## Files

- `docs/motif_database.tsv` - name, TF1, TF2, type, width, experiment, original_ref for every entry
- `docs/generate_motif_table.py` - the generator that wrote `INLINED_MOTIFS` in `src/tss_motif_heatmap_v2.c`
- the matrices themselves are the inlined table; `tm.motif_db_matrix(name)` returns any of them
