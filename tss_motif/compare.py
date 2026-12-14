"""motifsimilarity for two or more motifs, reporting the column statistic (and the gapped cosine on request).

    python -m tss_motif.compare a.pfm b.pfm              # one pair, per-column table
    python -m tss_motif.compare motifs.pfm --all         # every pair in one file
    python -m tss_motif.compare a.pfm b.pfm --gapped 6   # also the cosine the old filter used
    python -m tss_motif.compare a.pfm b.pfm --tsv        # one line per pair, for scripts

Matrices are counts (4 rows A C G T), as autoseed writes them; the column statistic needs counts, since each
column's own sum is the number of sites behind it. Files are read with motifteach.read_motifs when that package
is installed (pfm, jaspar, MEME, HOMER, TRANSFAC, CIS-BP), otherwise as a 4-row .pfm."""
import argparse
import itertools
import sys

import numpy as np

from .known import _read_matrices
from .similarity import column_difference, motif_similarity, similarity_as_autoseed

__all__ = ["compare", "main"]


def compare(a, b, z=4.0, shift=0.15, min_columns=1, gapped=None, normalise=False):
    """-> dict from column_difference, plus "gapped" when `gapped` is given and, unless normalise is set,
    "normalised" holding the same statistic with a stringency difference removed"""
    d = column_difference(a, b, z=z, shift=shift, min_columns=min_columns, normalise=normalise)
    if d is not None and not normalise:          # ADDED: report both, as motifsimilarity does
        n = column_difference(a, b, z=z, shift=shift, min_columns=min_columns, normalise=True)
        if n is not None:
            d["normalised"] = {"differs": n["differs"], "columns": n["columns"], "exponent": n["exponent"]}
    if d is not None and gapped:
        d["gapped"] = similarity_as_autoseed(motif_similarity(a, b, gapped=int(gapped),
                                                              only_gapped=True)["gapped"])
    return d


def _consensus(m):
    return "".join("ACGT"[i] for i in np.asarray(m, float).argmax(0))


def _report(na, a, nb, b, d, gapped, out):
    if d is None:
        out.write("%s vs %s: could not be aligned\n" % (na, nb))
        return
    out.write("%s (%d bp, %.0f sites) vs %s (%d bp, %.0f sites)\n" % (
        na, a.shape[1], np.asarray(a, float).sum(0).mean(), nb, b.shape[1], np.asarray(b, float).sum(0).mean()))
    out.write("  %s  %s\n" % (_consensus(a), _consensus(b)))
    out.write("  aligned at offset %d on the %s strand, %d columns overlap\n" % (
        d["offset"], "+" if d["strand"] == 1 else "-", d["overlap"]))
    out.write("  %-6s %-6s %8s %8s %s\n" % ("query", "target", "z", "shift", "differs"))
    for (j, k), zz, ss in zip(d["pairs"], d["z"], d["shift"]):
        mark = "yes" if (zz >= 4.0 and ss >= 0.15) else ""
        out.write("  %-6d %-6d %8.1f %8.3f %s\n" % (j + 1, k + 1, zz, ss, mark))
    out.write("  => %s (%d of %d columns differ%s)%s\n" % (
        "DIFFERENT motifs" if d["differs"] else "the SAME motif", d["columns"], d["overlap"],
        ", too little overlap" if d.get("too_little_overlap") else "",
        "; gapped %d cosine %.3f" % (int(gapped), d["gapped"]) if gapped else ""))
    if d.get("normalised"):                      # ADDED: the same test with a stringency difference removed
        out.write("  => with stringency removed (exponent %.2f): %s (%d columns differ)\n" % (
            d["normalised"]["exponent"],
            "DIFFERENT motifs" if d["normalised"]["differs"] else "the SAME motif",
            d["normalised"]["columns"]))
    out.write("\n")


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m tss_motif.compare", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("files", nargs="+", help="motif files (counts, 4 rows A C G T)")
    p.add_argument("--all", action="store_true", help="compare every pair of motifs read, not file against file")
    p.add_argument("-z", type=float, default=4.0, help="standard errors a column must differ by (4.0)")
    p.add_argument("--shift", type=float, default=0.15, help="base-frequency difference a column must show (0.15)")
    p.add_argument("--columns", type=int, default=1, help="columns that must differ for two motifs to differ (1)")
    p.add_argument("--gapped", type=int, default=None, metavar="N", help="also report the gapped N-mer cosine")
    p.add_argument("--normalise", action="store_true",
                   help="fit and remove one sharpening exponent per pair before testing, instead of reporting "
                        "it alongside the plain result")
    p.add_argument("--tsv", action="store_true", help="one line per pair instead of a table")
    a = p.parse_args(argv)
    mots = []
    for f in a.files:
        mots += [(n, np.asarray(m, float)) for n, m in _read_matrices(f)]
    if len(mots) < 2:
        p.error("give at least two motifs")
    pairs = list(itertools.combinations(range(len(mots)), 2)) if (a.all or len(a.files) == 1) else \
        [(i, j) for i in range(len(_read_matrices(a.files[0]))) for j in range(len(_read_matrices(a.files[0])),
                                                                              len(mots))]
    out = sys.stdout
    if a.tsv:
        cols = ["query", "target", "differs", "columns", "overlap", "offset", "strand", "max_z", "max_shift"]
        if a.gapped:
            cols.append("gapped%d" % a.gapped)
        out.write("\t".join(cols) + "\n")
    for i, j in pairs:
        (na, ma), (nb, mb) = mots[i], mots[j]
        d = compare(ma, mb, z=a.z, shift=a.shift, min_columns=a.columns, gapped=a.gapped)
        if a.tsv:
            if d is None:
                out.write("%s\t%s\tNA\n" % (na, nb)); continue
            row = [na, nb, "yes" if d["differs"] else "no", d["columns"], d["overlap"], d["offset"],
                   "+" if d["strand"] == 1 else "-", "%.1f" % max(d["z"] or [0]), "%.3f" % max(d["shift"] or [0])]
            if a.gapped:
                row.append("%.3f" % d["gapped"])
            out.write("\t".join(str(x) for x in row) + "\n")
        else:
            _report(na, ma, nb, mb, d, a.gapped, out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
