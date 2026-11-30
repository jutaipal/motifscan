"""tss_motif: Python interface to the tss_motif_heatmap C scanner (HT-/CAP-SELEX PWM database).

scan_tss()    TSS-aligned position x motif matrices, as the tss_motif_heatmap CLI (no files written)
scan_genome() all motif hits in genome coordinates (whole chromosomes, scanned in tiles)
motif_names() names of the inlined motifs
"""
import ctypes
import importlib.machinery
import os

import numpy as np
from numpy.ctypeslib import ndpointer

__all__ = ["scan_tss", "scan_genome", "motif_names", "motif_widths", "HIT_DTYPE", "GENOME_HIT_DTYPE"]


def _load():
    here = os.path.dirname(os.path.abspath(__file__))
    for suf in importlib.machinery.EXTENSION_SUFFIXES:
        p = os.path.join(here, "_core" + suf)
        if os.path.exists(p):
            return ctypes.CDLL(p)
    raise ImportError("tss_motif: compiled library _core not found next to " + here)


_lib = _load()
_vp, _sz, _cp = ctypes.c_void_p, ctypes.c_size_t, ctypes.c_char_p
_i32 = ndpointer(np.int32, flags="C")
_f64 = ndpointer(np.float64, flags="C")
_i64 = ndpointer(np.int64, flags="C")
_u64 = ndpointer(np.uint64, flags="C")
_long = ndpointer(np.dtype("l"), flags="C")

_lib.tss_n_motifs.restype = ctypes.c_int
_lib.tss_motif_name.restype = _cp
_lib.tss_motif_name.argtypes = [ctypes.c_int]
_lib.tss_motif_width.restype = ctypes.c_int
_lib.tss_motif_width.argtypes = [ctypes.c_int]
_lib.tss_constants.argtypes = [_i32]
_lib.tss_free.argtypes = [_vp]
_lib.tss_scan_tss.restype = ctypes.c_int
_lib.tss_scan_tss.argtypes = [_cp, ctypes.c_int, ctypes.c_long, _i32, ctypes.c_int, _f64, _i32,
                              ctypes.c_int, ctypes.c_int, _u64, _i64, _f64, _long,
                              ctypes.POINTER(_vp), ctypes.POINTER(_sz), ctypes.POINTER(_vp), ctypes.POINTER(_sz)]
_lib.tss_scan_genome.restype = ctypes.c_int
_lib.tss_scan_genome.argtypes = [_cp, _i32, ctypes.c_int, _f64, _i32, ctypes.c_int, ctypes.c_int, _f64,
                                 ctypes.POINTER(_vp), ctypes.POINTER(_sz), ctypes.POINTER(_vp), ctypes.POINTER(_sz), _long]

_c = np.zeros(4, np.int32)
_lib.tss_constants(_c)
REL_N, REL_OFF, MAX_READ_LEN, MAX_WIDTH = (int(x) for x in _c)

_NAMES = [_lib.tss_motif_name(k).decode() for k in range(_lib.tss_n_motifs())]
_WIDTHS = np.array([_lib.tss_motif_width(k) for k in range(len(_NAMES))], dtype=np.int64)
_INDEX = {n: k for k, n in enumerate(_NAMES)}

# per-read hit record, identical to the CLI's PREFIX_hits.bin
HIT_DTYPE = np.dtype([("rid", "<u4"), ("ms", "<u2"), ("pos", "<i2"), ("score", "<f4")])
_GHIT_RAW = np.dtype([("chrom", "<u4"), ("start", "<u4"), ("motif", "<u2"), ("strand", "u1"), ("pad", "u1"), ("score", "<f4")])
GENOME_HIT_DTYPE = np.dtype([("chrom", "<u4"), ("start", "<u4"), ("motif", "<u2"), ("strand", "u1"), ("score", "<f4")])

_ERR = {-1: "out of memory", -2: "invalid arguments", -3: "motif index out of range",
        -4: "motif width not supported (1..32)", -5: "motif has non-finite PWM value",
        -6: "FASTA record longer than 4,294,967,295 bases", -10: "cannot open FASTA file"}


def motif_names():
    """Names of all inlined motifs (database order)."""
    return list(_NAMES)


def motif_widths():
    """Widths of all inlined motifs (database order)."""
    return _WIDTHS.copy()


def _rel_label(rel0):
    rel0 = np.asarray(rel0)
    return np.where(rel0 >= 0, rel0 + 1, rel0)


def _resolve(motifs, frac, score, frac_cutoffs, score_cutoffs, default_frac):
    """-> selected indices, per-motif cutoff values, per-motif is_score flags."""
    if motifs is None:
        sel = list(range(len(_NAMES)))
    else:
        if isinstance(motifs, str):
            motifs = [motifs]
        sel = []
        for n in motifs:
            if n not in _INDEX:
                raise ValueError("motif name not found (exact match required): %s" % n)
            if _INDEX[n] in sel:
                raise ValueError("motif listed twice: %s" % n)
            sel.append(_INDEX[n])
    if not sel:
        raise ValueError("no motifs selected")
    if frac is not None and score is not None:
        raise ValueError("use either frac or score, not both")
    if score is not None:
        val, is_score = float(score), 1
    else:
        val, is_score = float(default_frac if frac is None else frac), 0
        if not 0 <= val <= 1:
            raise ValueError("frac must be within 0..1")
    cut = np.full(len(sel), val, np.float64)
    iss = np.full(len(sel), is_score, np.int32)
    pos = {k: i for i, k in enumerate(sel)}
    frac_cutoffs, score_cutoffs = dict(frac_cutoffs or {}), dict(score_cutoffs or {})
    for n in set(frac_cutoffs) & set(score_cutoffs):
        raise ValueError("motif in both frac_cutoffs and score_cutoffs: %s" % n)
    for d, flag in ((frac_cutoffs, 0), (score_cutoffs, 1)):
        for n, v in d.items():
            if n not in _INDEX or _INDEX[n] not in pos:
                raise ValueError("cutoff given for a motif that is not selected: %s" % n)
            v = float(v)
            if flag == 0 and not 0 <= v <= 1:
                raise ValueError("frac cutoff for %s must be within 0..1" % n)
            cut[pos[_INDEX[n]]], iss[pos[_INDEX[n]]] = v, flag
    return np.array(sel, np.int32), cut, iss


def _threads(threads):
    return max(1, int(threads)) if threads else (os.cpu_count() or 1)


def _take(ptr, nbytes):
    """copy a C-allocated buffer into bytes and free it"""
    try:
        return ctypes.string_at(ptr.value, nbytes.value) if ptr.value and nbytes.value else b""
    finally:
        if ptr.value:
            _lib.tss_free(ptr)


def _take_array(ptr, nbytes, dtype):
    """copy a C-allocated buffer straight into a new NumPy array (one copy) and free it"""
    try:
        n = nbytes // dtype.itemsize
        out = np.empty(n, dtype)
        if n:
            ctypes.memmove(out.ctypes.data, ptr.value, n * dtype.itemsize)
        return out
    finally:
        if ptr.value:
            _lib.tss_free(ptr)


def _motif_table(sel, mot):
    return {"name": [_NAMES[k] for k in sel], "width": _WIDTHS[sel].copy(),
            "min_score": mot[:, 0].copy(), "max_score": mot[:, 1].copy(), "cutoff": mot[:, 2].copy()}


def scan_tss(fasta, posbase, motifs=None, frac=None, score=None, frac_cutoffs=None, score_cutoffs=None,
             pos=None, window=None, threads=None, hits=False):
    """TSS-aligned motif scan of reads (same results as the tss_motif_heatmap CLI, nothing written to disk).

    fasta          path to FASTA reads; TSS from the last "pos_N" in each header (or `pos`)
    posbase        0 or 1: pos_N is the 0- or 1-based index of the +1 (TSS) base
    motifs         list of exact motif names (default: all, database order)
    frac / score   global cutoff: min + frac*(max-min) (default frac=0.8), or absolute log10-ratio score
    frac_cutoffs   {name: frac} per-motif overrides;  score_cutoffs  {name: score} per-motif overrides
    pos            force TSS position for all reads (posbase convention)
    window         None = all positions with potential matches, N = positions -N..+N
    threads        default: number of CPUs
    hits           also return every match (CLI -hits): 'hits' (HIT_DTYPE) and 'reads'

    Returns dict: positions (column labels, no 0), rows (motif_+ / motif_-), raw, potential, site, row,
    total (arrays motifs x 2 strands x positions; NaN where the CLI writes NA), motifs (table), summary.
    """
    if posbase not in (0, 1):
        raise ValueError("posbase must be 0 or 1")
    force_pos = -1 if pos is None else int(pos)
    if pos is not None and force_pos < 0:
        raise ValueError("pos must be a non-negative integer")
    if window is not None and (int(window) < 1):
        raise ValueError("window must be None (max) or a positive integer")
    sel, cut, iss = _resolve(motifs, frac, score, frac_cutoffs, score_cutoffs, 0.8)
    nm, nth = len(sel), _threads(threads)

    hitsarr = np.zeros(nm * 2 * REL_N, np.uint64)
    potarr = np.zeros((MAX_WIDTH + 1) * REL_N, np.int64)
    mot = np.zeros(nm * 3, np.float64)
    cnt = np.zeros(7, np.dtype("l"))
    hp, hb, rp, rb = _vp(), _sz(), _vp(), _sz()
    rc = _lib.tss_scan_tss(os.fsencode(fasta), posbase, force_pos, sel, nm, cut, iss, nth, int(bool(hits)),
                           hitsarr, potarr, mot, cnt, ctypes.byref(hp), ctypes.byref(hb), ctypes.byref(rp), ctypes.byref(rb))
    hitrecs = _take_array(hp, hb.value, HIT_DTYPE) if hits else None
    readbytes = _take(rp, rb) if hits else b""
    if rc != 0:
        raise RuntimeError("tss_scan_tss failed: %s (%s)" % (_ERR.get(rc, rc), fasta))

    raw_all = hitsarr.reshape(nm, 2, REL_N)
    pot_w = potarr.reshape(MAX_WIDTH + 1, REL_N)
    widths = _WIDTHS[sel]
    used = np.unique(widths)
    anypot = (pot_w[used] > 0).any(axis=0)
    if not anypot.any():
        raise RuntimeError("No usable reads/positions")
    cmin, cmax = int(np.argmax(anypot)), int(REL_N - 1 - np.argmax(anypot[::-1]))
    if window is not None:
        cmin, cmax = max(cmin, -int(window) + REL_OFF), min(cmax, int(window) - 1 + REL_OFF)
        if cmin > cmax:
            raise RuntimeError("Window contains no positions")

    raw = raw_all[:, :, cmin:cmax + 1].copy()
    potential = np.broadcast_to(pot_w[widths][:, None, cmin:cmax + 1], raw.shape).copy()
    valid = potential > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        site = np.where(valid, raw / np.where(valid, potential, 1), np.nan)
        nvalid = valid.sum(axis=2)
        rowmean = np.where(nvalid > 0, np.nansum(site, axis=2) / np.maximum(nvalid, 1), 0.0)
        row = np.where(valid & (rowmean[:, :, None] > 0), site / rowmean[:, :, None], np.nan)
        tn = int(valid.sum())
        total_mean = float(np.nansum(site) / tn) if tn else 0.0
        total = np.where(valid & (total_mean > 0), site / total_mean, np.nan)

    mot = mot.reshape(nm, 3)
    table = _motif_table(sel, mot)
    table["hits_plus"] = raw[:, 0, :].sum(axis=1)
    table["hits_minus"] = raw[:, 1, :].sum(axis=1)
    keys = ["reads_total", "reads_kept", "skipped_empty", "skipped_no_pos", "skipped_too_long",
            "skipped_tss_outside_read", "skipped_non_ACGT"]
    summary = {k: int(v) for k, v in zip(keys, cnt)}
    summary.update(first_position=int(_rel_label(cmin - REL_OFF)), last_position=int(_rel_label(cmax - REL_OFF)),
                   motifs=nm, total_mean_site=total_mean, posbase=posbase, window=window, forced_pos=pos)
    res = {"positions": _rel_label(np.arange(cmin, cmax + 1) - REL_OFF),
           "rows": [n + s for n in table["name"] for s in ("_+", "_-")],
           "raw": raw, "potential": potential, "site": site, "row": row, "total": total,
           "motifs": table, "summary": summary}
    if hits:
        res["hits"] = hitrecs
        rid, name, length, tss0 = [], [], [], []
        for line in readbytes.decode().split("\n")[1:]:
            if not line:
                continue
            a, rest = line.split("\t", 1)
            nm_, ln, t0 = rest.rsplit("\t", 2)
            rid.append(int(a)); name.append(nm_); length.append(int(ln)); tss0.append(int(t0))
        res["reads"] = {"rid": np.array(rid, np.int64), "name": name,
                        "length": np.array(length, np.int64), "tss0": np.array(tss0, np.int64)}
    return res


def scan_genome(fasta, motifs=None, frac=None, score=None, frac_cutoffs=None, score_cutoffs=None,
                tile=10000, threads=None, sort=True):
    """Scan whole sequences (e.g. chromosomes) for motif matches.

    Sequences are split at non-ACGT bases (N, IUPAC codes; lowercase is uppercased) and scanned in tiles
    of `tile` bases (max 32000) with read-ahead of (max motif width - 1); each start position is scanned
    once, so results do not depend on `tile`. Cutoff arguments as in scan_tss (default frac=0.8).

    Returns dict: hits (GENOME_HIT_DTYPE: chrom = index into chroms, start = 0-based leftmost base of the
    match on the + strand, motif = index into motifs table, strand 0 = +, 1 = -, score = log10 ratio),
    chroms (first word of each FASTA header), motifs (table), summary.
    """
    tile = int(tile)
    if not 1 <= tile <= 32000:
        raise ValueError("tile must be within 1..32000")
    sel, cut, iss = _resolve(motifs, frac, score, frac_cutoffs, score_cutoffs, 0.8)
    nm, nth = len(sel), _threads(threads)
    if nm > 65535:
        raise ValueError("too many motifs")
    mot = np.zeros(nm * 3, np.float64)
    cnt = np.zeros(4, np.dtype("l"))
    hp, hn, np_, nb = _vp(), _sz(), _vp(), _sz()
    rc = _lib.tss_scan_genome(os.fsencode(fasta), sel, nm, cut, iss, nth, tile, mot,
                              ctypes.byref(hp), ctypes.byref(hn), ctypes.byref(np_), ctypes.byref(nb), cnt)
    raw = _take_array(hp, hn.value * _GHIT_RAW.itemsize, _GHIT_RAW)
    namebytes = _take(np_, nb)
    if rc != 0:
        raise RuntimeError("tss_scan_genome failed: %s (%s)" % (_ERR.get(rc, rc), fasta))
    out = np.empty(len(raw), GENOME_HIT_DTYPE)
    for f in GENOME_HIT_DTYPE.names:
        out[f] = raw[f]
    if sort and len(out):
        out = out[np.lexsort((out["strand"], out["motif"], out["start"], out["chrom"]))]
    chroms = [(h.split() or [""])[0] for h in namebytes.decode().split("\n")[:-1]]
    summary = dict(zip(["records", "bases", "acgt_bases", "tiles"], (int(x) for x in cnt)))
    summary.update(tile=tile, hits=len(out))
    return {"hits": out, "chroms": chroms, "motifs": _motif_table(sel, mot.reshape(nm, 3)), "summary": summary}
