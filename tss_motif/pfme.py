"""The .pfme format: a motif matrix that carries its own uncertainty.

Ten lines per motif, self-contained, tabs only and no spaces anywhere:

    >name
    four rows of background-corrected counts, negatives kept
    four rows of the standard error of the cell above
    one row of key=value fields

A corrected cell is `c = f*s - lam*b`, with f the signal size factor, lam the background scale, and s and b
the raw signal and background counts of that cell. Taking both raw counts as Poisson and independent, the
error is `e = sqrt(f^2*s + lam^2*b)`.

Writing both, together with f and lam in the stats row, loses nothing: from `c = f*s - lam*b` and
`e^2 = f^2*s + lam^2*b` the raw counts come back exactly,

    f*s = (e^2 + lam*c) / (f + lam),    lam*b = (e^2 - f*c) / (f + lam),

so the four extra rows of raw counts a reader might want are already there implicitly. That is why the errors
are written with six significant digits rather than three: rounding them breaks the recovery.

Two things the format states rather than hides. Negative cells are kept, since a cell that reads
-12.0000 +/- 5.91271 is a measurement and clamping it at zero throws that away; the .pfm written beside it
still clamps, so those cells differ between the two files. And the four cells of a column are treated as
independent Poisson, while a site contributes to exactly one base per column, so the true correlation within
a column is negative and these errors are mildly conservative for within-column comparisons.

A field that was not computed is written ND, for not determined - not "not detected", which would imply a
measurement was attempted. ND never appears in the eight matrix rows: a cell with no observations is a
genuine 0.0000 +/- 0.0000.
"""
import datetime

import numpy as np

FORMAT = "pfme1"


def errors(signal, background, sizefactor, lam):
    """standard error of each corrected cell, from the two raw count matrices"""
    s = np.asarray(signal, float)
    b = np.asarray(background, float)
    return np.sqrt(sizefactor * sizefactor * s + lam * lam * b)


def corrected(signal, background, sizefactor, lam):
    """background-corrected counts, negatives kept (the .pfm writer clamps these at zero)"""
    return sizefactor * np.asarray(signal, float) - lam * np.asarray(background, float)


def raw_from(counts, error, sizefactor, lam):
    """the inverse: scaled signal and background per cell, recovered from a corrected count and its error"""
    c = np.asarray(counts, float)
    e2 = np.asarray(error, float) ** 2
    denom = float(sizefactor) + float(lam)
    return (e2 + lam * c) / denom, (e2 - sizefactor * c) / denom


def _field(k, v):
    if v is None or (isinstance(v, float) and v != v):
        return "%s=ND" % k
    if isinstance(v, float):
        return "%s=%.6g" % (k, v)
    return "%s=%s" % (k, str(v).replace(" ", "_"))


def block(name, signal, background, sizefactor, lam, stats):
    """one .pfme block: the name line, eight matrix rows, one stats row"""
    c = corrected(signal, background, sizefactor, lam)
    e = errors(signal, background, sizefactor, lam)
    out = [">" + str(name).replace(" ", "_")]
    for row in c:
        out.append("\t".join("%.4f" % v for v in row))
    for row in e:
        out.append("\t".join("%.6g" % v for v in row))
    out.append("\t".join(_field(k, v) for k, v in stats))
    return "\n".join(out) + "\n"


def stats_row(motif, result, mismatches, sizefactor, lam, generator="motifscan", version=None, fold=None):
    """the key=value fields of the stats row, in a fixed order, ND where a value was not computed"""
    from . import __version__

    rc = motif.get("refined_counts") or {}
    reads = (result.get("summary") or {}).get("reads") or {}
    sp, bp = rc.get("signal_percent"), rc.get("background_percent")
    if fold is None:                                        # the enrichment the package computes, if given;
        fold = motif.get("fold")                            # the percent ratio is a close fallback
    if fold is None:
        fold = (sp / bp) if (sp is not None and bp) else None
    counts = np.asarray(motif["counts"], float)
    return [("format", FORMAT),
            ("generator", generator),
            ("version", version or __version__),
            ("date", datetime.date.today().isoformat()),
            ("seed", motif.get("refined_seed")),
            ("mismatches", mismatches),
            ("lambda", float(lam)),
            ("sizefactor", float(sizefactor)),
            ("width", int(counts.shape[1])),
            ("signal_reads", reads.get("signal")),
            ("background_reads", reads.get("background")),
            ("sites_signal", rc.get("signal")),
            ("sites_background", rc.get("background")),
            ("signal_percent", sp),
            ("background_percent", bp),
            ("fold", fold),
            ("tier", motif.get("tier")),
            ("prominence", motif.get("prominence"))]


def blocks(result, signal, background, mismatches=1, threads=None, **reg):
    """a .pfme block for every reported motif, rebuilding the raw counts for its refined seed

    The reported matrix is a fixed column window of the model built from the refined seed, so rebuilding it
    here reproduces it exactly; the window is checked against the reported counts and the motif is skipped if
    it ever disagrees.
    """
    from .autoseed import build_motifs, _printed, _trim

    motifs = result.get("motifs") or []
    seeds = [m["refined_seed"] for m in motifs]
    if not seeds:
        return {}
    built = build_motifs(signal, background, seeds, mismatches=mismatches, threads=threads, **reg)
    out = {}
    for m, b in zip(motifs, built["motifs"]):
        la, ra = m.get("reported_flanks") or (0, 0)
        start = 5 + int(la)                                   # _trim drops five columns at each end, and the
        width = len(m["refined_seed"]) - int(la) + int(ra)    # report may widen the window by reported_flanks
        sl = slice(start, start + width)
        check = np.array([[float(v) for v in row] for row in _printed(b["counts"])])[:, sl]
        if check.shape != np.asarray(m["counts"]).shape or not np.array_equal(check, np.asarray(m["counts"], float)):
            continue
        sig = np.asarray(b["signal_counts"], float)[:, sl]
        bkg = np.asarray(b["background_counts"], float)[:, sl]
        from .autoseed import _site_fold
        st = stats_row(m, result, mismatches, b["sizefactor"], b["lambda"], fold=_site_fold(b))
        nm = m["name"][:-4] if m["name"].endswith(".pfm") else m["name"]   # the name line carries no extension
        out[m["name"]] = block(nm, sig, bkg, b["sizefactor"], b["lambda"], st)
    return out
