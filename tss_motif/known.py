"""Known motifs on the same sequences as de novo discovery: scan a motif database (or a chosen subset) over
the signal and the background, and report each motif's enrichment. Same sequences, same regions and the same
scanner as `scan_genome`, so the numbers sit next to autoseed's own output rather than beside a separate run."""
import gzip
import os
import tempfile
import numpy as np

__all__ = ["known_motifs"]
KNOWN_DTYPE = [("name", "U128"), ("width", np.int32), ("signal", np.int64), ("background", np.int64),
               ("signal_per_kb", float), ("background_per_kb", float), ("fold", float), ("z", float)]


def _as_fasta(path, tmp):
    """a plain sequence file (one read per line, as SELEX / STARR-seq reads) is written out as FASTA so the
    genome scanner can read it; a FASTA path is used as it is"""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    op = gzip.open if magic == b"\x1f\x8b" else open   # FIX: gzip input, which scan_genome reads itself
    with op(path, "rb") as fh:
        head = fh.read(1)
    if head == b">":
        return path, None
    out = os.path.join(tmp, os.path.basename(path) + ".fa")
    with op(path, "rt") as src, open(out, "w") as dst:
        for i, line in enumerate(src):
            s = line.strip()
            if s:
                dst.write(">r%d\n%s\n" % (i, s))
    return out, out


def _read_matrices(spec):
    """-> [(name, 4 x L)] from a list of matrices, (name, matrix) pairs, or a file of them. Files are read with
    motifteach.read_motifs when it is installed (pfm, jaspar, MEME, HOMER, TRANSFAC, CIS-BP), otherwise a
    4-row .pfm is read here."""
    if isinstance(spec, (str, bytes)) or hasattr(spec, "__fspath__"):
        try:
            from motifteach import read_motifs
            return [(n, np.asarray(m, float)) for n, m in read_motifs(spec)]
        except ImportError:
            rows, out, name = [], [], None
            for line in open(spec):
                if line.startswith(">"):
                    if rows:
                        out.append((name or "motif%d" % (len(out) + 1), np.asarray(rows, float))); rows = []
                    name = line[1:].strip(); continue
                v = []                                  # FIX: the chain of string edits this replaces
                for x in line.replace("[", " ").replace("]", " ").split():   # dropped 1E-3, +5 and the like
                    try:
                        v.append(float(x))
                    except ValueError:
                        pass
                if v:
                    rows.append(v)
                if len(rows) == 4:
                    out.append((name or "motif%d" % (len(out) + 1), np.asarray(rows, float))); rows = []; name = None
            if rows:
                out.append((name or "motif%d" % (len(out) + 1), np.asarray(rows, float)))
            if not out:
                raise ValueError("%s: no 4-row matrix found (install motifteach for other formats)" % spec)
            return out
    out = []
    for i, m in enumerate(spec):
        if isinstance(m, (tuple, list)) and len(m) == 2 and not np.isscalar(m[0]) is False and isinstance(m[0], str):
            out.append((m[0], np.asarray(m[1], float)))
        else:
            out.append(("motif%d" % (i + 1), np.asarray(m, float)))
    return out


def known_motifs(signal, background, motifs=None, frac=0.85, score=None, signal_regions=None,
                 background_regions=None, summit=None, exclude=None, background_exclude=None, pad=0,
                 threads=None, min_fold=0.0, top=None, denovo=None, gpu=False):
    """Enrichment of known motifs, signal against background.

    signal / background   FASTA (a genome with regions, as in autoseed) or a plain sequence file
    motifs                motif names or indices (as `motif_database()`); None = the whole database; or your
                          own matrices: a list of 4 x L arrays or (name, matrix) pairs, or a file of them
                          (read with motifteach.read_motifs when installed: pfm, jaspar, MEME, HOMER,
                          TRANSFAC, CIS-BP; otherwise a 4-row .pfm). Own matrices are handed to the same C
                          scanner with `register_motifs`, so they cost what database motifs cost.
    frac / score          match cutoff, as in scan_genome (default frac 0.85)
    *_regions, summit, exclude, background_exclude, pad   as in autoseed / scan_genome
    min_fold, top         keep only motifs at this fold or above, and at most `top` of them
    denovo                optional autoseed result: adds `denovo_match` (the de novo motif that matches this
                          known motif best) and `denovo_score`, so it is visible which known motifs the de
                          novo run already found
    gpu                   forwarded to scan_genome (False = C engine; True / 'auto' / 'cuda:0' / 'mps')

    Hit counts are per ACGT base actually scanned, so signal and background need not be the same size.
    fold = signal rate / background rate; z = (s - e) / sqrt(e + 1) with e the count expected from the
    background rate (Poisson), which is the same subtraction-not-division logic used for seeds.
    Returns dict: table (KNOWN_DTYPE, sorted by z), summary.
    """
    from . import scan_genome, _temp_motifs
    own = motifs is not None and not isinstance(motifs, (str, bytes)) and \
        not all(isinstance(m, (str, int, np.integer)) for m in motifs)
    if own or (isinstance(motifs, (str, bytes)) or hasattr(motifs, "__fspath__")):
        mats = _read_matrices(motifs)                   # your own matrices: registered with the C scanner,
        temp = _temp_motifs(mats)                       # so they are scanned exactly like database motifs
        motifs = temp.__enter__()                       # FIX: the user's own registration is restored below
        own = True
    tmp = tempfile.mkdtemp(prefix="tss_known_")
    try:
        sig, _ = _as_fasta(signal, tmp)
        bg, _ = _as_fasta(background, tmp)
        dev = None
        est_mb = None
        if gpu:
            from . import _prepare_regions, _resolve
            from .gpu_scan import estimate_motif_bases, resolve_gpu_device, scan_genome_gpu, should_fallback_after_gpu_error
            sel, cut, iss = _resolve(motifs, frac, score, None, None, 0.85)
            bg_exc = background_exclude if background_exclude is not None else exclude
            bg_sum = summit if background_regions is not None else None
            reg_bps = [None, None]
            if signal_regions is not None:
                _, ri_s, _, _ = _prepare_regions(signal_regions, exclude, pad, summit)
                reg_bps[0] = ri_s.get("mask_bp")
            if background_regions is not None:
                _, ri_b, _, _ = _prepare_regions(background_regions, bg_exc, pad, bg_sum)
                reg_bps[1] = ri_b.get("mask_bp")
            est_mb = estimate_motif_bases([sig, bg], len(sel), regions_bp=reg_bps)
            dev = resolve_gpu_device(gpu, est_motif_bases=est_mb)
        if dev is not None:
            try:
                S = scan_genome_gpu(sig, sel, cut, iss, 10000, False, signal_regions, exclude, pad, summit, dev,
                                    counts_only=True)
                B = scan_genome_gpu(bg, sel, cut, iss, 10000, False, background_regions, bg_exc, pad, bg_sum, dev,
                                    counts_only=True)
            except RuntimeError as exc:
                if not should_fallback_after_gpu_error(gpu, exc, est_mb):
                    raise
                dev = None
        if dev is None:
            kw = dict(motifs=motifs, frac=frac, score=score, threads=threads, pad=pad, sort=False)
            S = scan_genome(sig, regions=signal_regions, exclude=exclude, summit=summit, **kw)
            B = scan_genome(bg, regions=background_regions,
                            exclude=background_exclude if background_exclude is not None else exclude,
                            summit=summit if background_regions is not None else None, **kw)
    finally:
        for f in os.listdir(tmp):
            os.unlink(os.path.join(tmp, f))
        os.rmdir(tmp)
        if own:
            temp.__exit__(None, None, None)             # FIX: was clear_motifs(), which wiped the user's own
    tab = S["motifs"]                                   # dict of arrays, or a structured array
    names = [str(x) for x in tab["name"]]
    widths = [int(x) for x in tab["width"]]
    n = len(names)
    cs = S["counts"] if "counts" in S else np.bincount(S["hits"]["motif"], minlength=n).astype(np.int64)
    cb = B["counts"] if "counts" in B else np.bincount(B["hits"]["motif"], minlength=n).astype(np.int64)
    bs = max(int(S["summary"]["acgt_bases_scanned"]), 1)
    bb = max(int(B["summary"]["acgt_bases_scanned"]), 1)
    return _table(names, widths, cs, cb, bs, bb, frac, score, min_fold, top, denovo)


def _table(names, widths, cs, cb, bs, bb, frac, score, min_fold, top, denovo):
    n = len(names)
    rate_b = cb / bb
    exp = rate_b * bs
    rows = np.zeros(n, dtype=KNOWN_DTYPE)
    rows["name"] = names
    rows["width"] = widths
    rows["signal"] = cs
    rows["background"] = cb
    rows["signal_per_kb"] = 1000.0 * cs / bs
    rows["background_per_kb"] = 1000.0 * rate_b
    with np.errstate(divide="ignore", invalid="ignore"):
        rows["fold"] = np.where(exp > 0, cs / np.where(exp > 0, exp, 1),
                                np.where(cs > 0, np.inf, np.nan))       # FIX: no hits either side is not enrichment
    rows["z"] = (cs - exp) / np.sqrt(exp + 1.0)
    keep = (rows["fold"] >= float(min_fold)) | (np.isnan(rows["fold"]) & (float(min_fold) <= 0))   # FIX
    rows = rows[keep]
    rows = rows[np.argsort(-rows["z"], kind="stable")]
    if top:
        rows = rows[:int(top)]
    out = {"table": rows,
           "summary": {"motifs": int(n), "reported": int(len(rows)), "frac": frac, "score": score,
                       "signal_bases": int(bs), "background_bases": int(bb),
                       "signal_hits": int(cs.sum()), "background_hits": int(cb.sum())}}
    if denovo is not None:
        best = {}
        for m in denovo.get("motifs", []):
            bm = m.get("best_match") or {}
            for nm, sc in (bm.get("top") or ([(bm.get("best"), bm.get("score"))] if bm.get("best") else [])):
                if nm and (nm not in best or sc > best[nm][1]):
                    best[nm] = (m.get("refined_seed"), sc)
        out["table"] = rows
        out["denovo_match"] = [best.get(nm, (None, 0.0))[0] for nm in rows["name"]]
        out["denovo_score"] = [best.get(nm, (None, 0.0))[1] for nm in rows["name"]]
    return out
