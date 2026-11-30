"""tss_motif: Python interface to the tss_motif_heatmap C scanner (HT-/CAP-SELEX PWM database).

scan_tss()    TSS-aligned position x motif matrices, as the tss_motif_heatmap CLI (no files written)
scan_genome() all motif hits in genome coordinates (whole chromosomes, scanned in tiles)
motif_names() names of the inlined motifs
"""
import ctypes
import gzip
import importlib.machinery
import os

import numpy as np
from numpy.ctypeslib import ndpointer

__all__ = ["scan_tss", "scan_genome", "count_kmers", "kmer_strings", "read_regions", "motif_names",
           "motif_widths", "HIT_DTYPE", "GENOME_HIT_DTYPE"]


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
_REG_ARGS = [ctypes.c_char_p, ctypes.c_int, _vp, _vp, _vp, _vp, ctypes.c_int]   # names, n, off, st, en, found, invert
_lib.tss_scan_genome.argtypes = [_cp, _i32, ctypes.c_int, _f64, _i32, ctypes.c_int, ctypes.c_int, _f64,
                                 ctypes.POINTER(_vp), ctypes.POINTER(_sz), ctypes.POINTER(_vp), ctypes.POINTER(_sz),
                                 _long] + _REG_ARGS

_lib.tss_count_kmers.restype = ctypes.c_int
_lib.tss_count_kmers.argtypes = [_cp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                                 ctypes.c_int, ctypes.c_int, _u64, _long] + _REG_ARGS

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


# ---------------------------------------------------------------- region masks (BED)
def _open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_regions(path, summit=None):
    """Read a BED-like file (BED3+, narrowPeak, broadPeak; plain or .gz) -> {chrom: (starts, ends)} int64,
    0-based half-open, unsorted. Lines starting with #, track or browser are ignored.
    summit=N: use [summit - N, summit + N + 1) around the narrowPeak summit (column 10, offset from start);
    lines without a summit (missing or -1) use the midpoint of the region."""
    reg, nomid = {}, 0
    for paths in ([path] if isinstance(path, (str, os.PathLike)) else list(path)):
        with _open_text(paths) as f:
            for ln, line in enumerate(f, 1):
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                c = line.split()
                if len(c) < 3:
                    raise ValueError("%s line %d: needs chrom, start, end" % (paths, ln))
                st, en = int(c[1]), int(c[2])
                if summit is not None:
                    pk = int(c[9]) if len(c) >= 10 else -1
                    if pk < 0:
                        pk, nomid = (en - st) // 2, nomid + 1
                    st, en = st + pk - int(summit), st + pk + int(summit) + 1
                if en > st:
                    reg.setdefault(c[0], ([], []))
                    reg[c[0]][0].append(st); reg[c[0]][1].append(en)
    out = {ch: (np.array(a, np.int64), np.array(b, np.int64)) for ch, (a, b) in reg.items()}
    return out, nomid


def _merge(st, en):
    """sort and merge overlapping or touching intervals"""
    if len(st) == 0:
        return st, en
    o = np.lexsort((en, st)); st, en = st[o], en[o]
    run_end = np.maximum.accumulate(en)
    new = np.ones(len(st), bool); new[1:] = st[1:] > run_end[:-1]
    idx = np.flatnonzero(new)
    return st[idx], np.maximum.reduceat(en, idx)


def _inside(st, en, x):
    """x lies inside one of the merged intervals [st, en)"""
    i = np.searchsorted(st, x, "right") - 1
    return (i >= 0) & (en[np.maximum(i, 0)] > x)


def _subtract(st, en, xs, xe):
    """merged intervals minus merged intervals"""
    if len(xs) == 0 or len(st) == 0:
        return st, en
    pts = np.unique(np.concatenate([st, en, xs, xe]))
    a, b = pts[:-1], pts[1:]
    keep = _inside(st, en, a) & ~_inside(xs, xe, a)
    return _merge(a[keep], b[keep])


def _prepare_regions(regions, exclude, pad, summit):
    """-> (C argument tuple, info dict, chromosome names)"""
    none = (None, -1, None, None, None, None, 0)
    if regions is None and exclude is None:
        if pad or summit is not None:
            raise ValueError("pad and summit need regions")
        return none, {}, None, None
    info = {}
    inc = None
    if regions is not None:
        raw, nomid = read_regions(regions, summit)
        info["regions_read"] = int(sum(len(v[0]) for v in raw.values()))
        if summit is not None:
            info["regions_without_summit_used_midpoint"] = nomid
        inc = {}
        for ch, (st, en) in raw.items():
            if pad:
                st, en = st - int(pad), en + int(pad)
            st = np.maximum(st, 0)
            inc[ch] = _merge(st, en)
    exc = None
    if exclude is not None:
        raw, _ = read_regions(exclude)
        info["exclude_read"] = int(sum(len(v[0]) for v in raw.values()))
        exc = {ch: _merge(np.maximum(st, 0), en) for ch, (st, en) in raw.items()}
    if inc is not None and exc is not None:
        inc = {ch: _subtract(st, en, *exc.get(ch, (np.zeros(0, np.int64),) * 2)) for ch, (st, en) in inc.items()}
    use, invert = (inc, 0) if inc is not None else (exc, 1)
    use = {ch: v for ch, v in use.items() if len(v[0])}
    names = sorted(use, key=lambda x: x.encode())
    off = np.zeros(len(names) + 1, np.int64)
    off[1:] = np.cumsum([len(use[n][0]) for n in names])
    st = np.concatenate([use[n][0] for n in names]) if names else np.zeros(0, np.int64)
    en = np.concatenate([use[n][1] for n in names]) if names else np.zeros(0, np.int64)
    found = np.zeros(max(len(names), 1), np.int32)
    info["mask"] = "exclude only" if invert else "regions"
    info["mask_intervals"] = int(len(st))
    info["excluded_bp" if invert else "mask_bp"] = int((en - st).sum())   # before clipping to sequence ends
    keep = (off, st, en, found)   # must stay alive during the C call
    args = (b"\0".join(n.encode() for n in names) + b"\0", len(names), off.ctypes.data, st.ctypes.data,
            en.ctypes.data, found.ctypes.data, invert)
    return args, info, names, keep


def _region_summary(info, names, keep, not_in_mask):
    if names is None:
        return {}
    found = keep[3][:len(names)]
    out = dict(info)
    missing = [n for n, f in zip(names, found) if not f]
    out["mask_chromosomes_not_in_fasta"] = missing
    if out["mask"] == "regions":
        out["fasta_records_not_in_mask"] = int(not_in_mask)
    return out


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
                tile=10000, threads=None, sort=True, regions=None, exclude=None, pad=0, summit=None):
    """Scan whole sequences (e.g. chromosomes) for motif matches.

    Sequences are split at non-ACGT bases (N, IUPAC codes; lowercase is uppercased) and scanned in tiles
    of `tile` bases (max 32000) with read-ahead of (max motif width - 1); each start position is scanned
    once, so results do not depend on `tile`. Cutoff arguments as in scan_tss (default frac=0.8).

    regions        BED file(s) (BED3+, narrowPeak, .gz ok): only matches lying entirely inside these regions
    exclude        BED file(s) of regions to remove (e.g. repeats, blacklist); alone = whole genome minus these
    pad            extend each region by pad bases on both sides (before exclude is applied)
    summit         use summit +- summit bases (narrowPeak column 10) instead of the whole region
    Overlapping or touching regions are merged, so no position is counted twice.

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
    rargs, rinfo, rnames, rkeep = _prepare_regions(regions, exclude, pad, summit)
    mot = np.zeros(nm * 3, np.float64)
    cnt = np.zeros(5, np.dtype("l"))
    hp, hn, np_, nb = _vp(), _sz(), _vp(), _sz()
    rc = _lib.tss_scan_genome(os.fsencode(fasta), sel, nm, cut, iss, nth, tile, mot,
                              ctypes.byref(hp), ctypes.byref(hn), ctypes.byref(np_), ctypes.byref(nb), cnt, *rargs)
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
    summary = dict(zip(["records", "bases", "acgt_bases_scanned", "tiles"], (int(x) for x in cnt[:4])))
    summary.update(tile=tile, hits=len(out))
    summary.update(_region_summary(rinfo, rnames, rkeep, cnt[4]))
    return {"hits": out, "chroms": chroms, "motifs": _motif_table(sel, mot.reshape(nm, 3)), "summary": summary}


def count_kmers(fasta, k, gap_position=0, gap_length=0, both_strands=True, non_acgt="split", threads=None,
                tile=100000, max_memory_gb=8.0, regions=None, exclude=None, pad=0, summit=None):
    """Count gapped or ungapped k-mers in all FASTA records (reads or whole genomes), with localmax-motif's
    count_kmers().

    k              number of counted bases (k + gap_length <= 32; the table has 4^k entries)
    gap_position   number of bases before the gap (1..k-1) when gap_length > 0, else 0
    gap_length     number of skipped bases (0 = ungapped)
    both_strands   also count the reverse complement of every sequence (as localmax-motif)
    non_acgt       "split": count within ACGT runs (N, IUPAC codes break the sequence);
                   "skip": ignore records containing any non-ACGT base (as localmax-motif)
    tile           k-mer start positions per work unit; results do not depend on it
    max_memory_gb  limit for the count tables (one per thread, 8 bytes x 4^k); threads are reduced to fit
    regions        BED file(s) (BED3+, narrowPeak, .gz ok): count only k-mers lying entirely inside these regions
    exclude        BED file(s) of regions to remove (e.g. repeats, blacklist); alone = whole genome minus these
    pad            extend each region by pad bases on both sides (before exclude is applied)
    summit         use summit +- summit bases (narrowPeak column 10) instead of the whole region
    Overlapping or touching regions are merged, so no position is counted twice. With non_acgt="skip",
    a region (or record, without regions) containing any non-ACGT base is skipped.

    Returns dict: counts (uint64 array, index = 2-bit code, first base in the highest bits; see kmer_strings),
    total (k-mers counted), summary.
    """
    k, gp, gl = int(k), int(gap_position), int(gap_length)
    if k < 1 or gl < 0 or k + gl > 32:
        raise ValueError("need k >= 1, gap_length >= 0 and k + gap_length <= 32")
    if gl == 0 and gp != 0:
        raise ValueError("gap_position must be 0 when gap_length is 0")
    if gl > 0 and not 1 <= gp <= k - 1:
        raise ValueError("gap_position must be within 1..k-1")
    if non_acgt not in ("split", "skip"):
        raise ValueError('non_acgt must be "split" or "skip"')
    tile = int(tile)
    if tile < 1:
        raise ValueError("tile must be >= 1")
    table = ((1 << (2 * k)) + 1) * 8
    if table > max_memory_gb * 2 ** 30:
        raise MemoryError("count table for k=%d needs %.1f GB (> max_memory_gb)" % (k, table / 2 ** 30))
    nth = max(1, min(_threads(threads), int(max_memory_gb * 2 ** 30 // table)))
    rargs, rinfo, rnames, rkeep = _prepare_regions(regions, exclude, pad, summit)
    out = np.zeros((1 << (2 * k)) + 1, np.uint64)
    cnt = np.zeros(7, np.dtype("l"))
    rc = _lib.tss_count_kmers(os.fsencode(fasta), k, gp, gl, 2 if both_strands else 1, int(non_acgt == "skip"),
                              nth, tile, out, cnt, *rargs)
    if rc != 0:
        raise RuntimeError("tss_count_kmers failed: %s (%s)" % (_ERR.get(rc, rc), fasta))
    summary = dict(zip(["records", "bases", "acgt_bases_counted", "tiles", "skipped_non_acgt",
                        "runs_shorter_than_span"], (int(x) for x in cnt[:6])))
    summary.update(k=k, gap_position=gp, gap_length=gl, both_strands=bool(both_strands), non_acgt=non_acgt,
                   threads=nth)
    summary.update(_region_summary(rinfo, rnames, rkeep, cnt[6]))
    return {"counts": out[:-1], "total": int(out[-1]), "summary": summary}


def kmer_strings(indices, k, gap_position=0, gap_length=0):
    """k-mer codes -> strings, as localmax-motif decode_kmer() ('n' for each gap base)."""
    idx = np.atleast_1d(np.asarray(indices, dtype=np.uint64))
    shifts = np.arange(2 * (k - 1), -1, -2, dtype=np.uint64)
    bases = np.array(list("ACGT"))[((idx[:, None] >> shifts[None, :]) & np.uint64(3)).astype(np.int64)]
    out = []
    for row in bases:
        s = "".join(row)
        out.append(s[:gap_position] + "n" * gap_length + s[gap_position:] if gap_length else s)
    return out
