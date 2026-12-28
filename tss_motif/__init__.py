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

from ._validate import as_index, as_int, as_number, one_of   # ADDED: argument checks
from numpy.ctypeslib import ndpointer

__all__ = ["scan_tss", "scan_genome", "count_kmers", "find_seeds", "extend_seeds", "build_motifs", "MotifSource",
           "autoseed", "motif_similarity", "predict_tf", "svg_logo", "merged_svg", "fit_generative_model",
           "generate_sequences", "compare_sequences", "keep_features", "adm_from_counts", "adm_svg", "write_results", "read_adm", "write_adm", "read_pfm", "gc_matched_background", "set_soft_mask", "get_soft_mask", "best_motif", "motif_database", "read_sequences", "markov_fit", "markov_expected",
           "markov_expected_both_strands", "kmer_strings",
           "read_regions", "motif_names", "motif_widths", "HIT_DTYPE", "GENOME_HIT_DTYPE",
           "attribution_motifs", "attribution_regions", "load_attributions",
           "known_motifs", "KNOWN_DTYPE", "log_odds", "pwm_filters", "max_scores",
           "register_motifs", "clear_motifs", "html_report", "compare_motifs", "column_difference", "align_offset"]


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

_lib.tss_seeds_new.restype = _vp
_lib.tss_seeds_new.argtypes = [ctypes.c_int, ctypes.c_int]
_lib.tss_seeds_free.argtypes = [_vp]
_lib.tss_seeds_nconfigs.restype = ctypes.c_int
_lib.tss_seeds_nconfigs.argtypes = [_vp]
_lib.tss_seeds_config.argtypes = [_vp, ctypes.c_int, _i32]
_lib.tss_seeds_array.restype = ctypes.POINTER(ctypes.c_uint64)
_lib.tss_seeds_array.argtypes = [_vp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int]
_lib.tss_seeds_count.restype = ctypes.c_int
_lib.tss_seeds_count.argtypes = [_vp, ctypes.c_int, _cp, ctypes.c_int, ctypes.c_int, _long] + _REG_ARGS
_lib.tss_seeds_collect.restype = ctypes.c_int
_lib.tss_seeds_set_shard_length.argtypes = [ctypes.c_int, ctypes.c_double]
_lib.tss_seeds_set_shard_length.restype = None
_lib.tss_seeds_collect.argtypes = [_vp, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int,
                                   ctypes.POINTER(_vp), ctypes.POINTER(_sz)]
_lib.tss_seeds_set_legacy_scale.argtypes = [ctypes.c_int]
_lib.tss_ext_new.restype = _vp
_lib.tss_ext_new.argtypes = [ctypes.c_char_p, ctypes.c_int, _long, _long, ctypes.c_int]
_lib.tss_ext_free.argtypes = [_vp]
_lib.tss_ext_count.restype = ctypes.c_int
_lib.tss_ext_count.argtypes = [_vp, ctypes.c_int, _cp, ctypes.c_int, ctypes.c_int, _long] + _REG_ARGS
_lib.tss_ext_set_seed_counts.argtypes = [_vp, _long, _long]
_lib.tss_ext_occurrences.argtypes = [_vp, _long, _long]
_lib.tss_ext_collect.restype = ctypes.c_int
_lib.tss_ext_set_shard_lambda.argtypes = [ctypes.c_double]
_lib.tss_ext_set_shard_lambda.restype = None
_lib.tss_ext_set_shard_opts.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
                                        ctypes.POINTER(ctypes.c_double)]
_lib.tss_ext_set_shard_opts.restype = None
_lib.tss_ext_set_shard_ic.argtypes = [ctypes.c_double]
_lib.tss_ext_set_shard_ic.restype = None
_lib.tss_ext_set_shard_parent.argtypes = [ctypes.c_int]
_lib.tss_ext_set_shard_parent.restype = None
_lib.tss_ext_collect.argtypes = [_vp, ctypes.c_long, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_double,
                                 ctypes.c_double, ctypes.POINTER(_vp), ctypes.POINTER(_sz)]

_lib.tss_motifs_set_extra.argtypes = [ctypes.c_int, ndpointer(np.int32, flags="C_CONTIGUOUS"), _cp,
                                      ndpointer(np.float64, flags="C_CONTIGUOUS")]
_lib.tss_motifs_set_extra.restype = ctypes.c_int
_lib.tss_motifs_clear_extra.argtypes = []
_lib.tss_motifs_clear_extra.restype = None
_lib.tss_motifs_total_count.argtypes = []
_lib.tss_motifs_total_count.restype = ctypes.c_int
_lib.tss_motif_data_new.restype = _vp
_lib.tss_motif_data_new.argtypes = ([_cp, _cp, ctypes.c_int, ctypes.c_int, ctypes.c_int, _long,
                                     ctypes.POINTER(ctypes.c_int)] + _REG_ARGS + _REG_ARGS)
_lib.tss_motif_data_free.argtypes = [_vp]
_lib.tss_motif_counts.restype = ctypes.c_int
_lib.tss_motif_counts.argtypes = [_vp, ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
                                  ndpointer(np.float64, flags="C"), ndpointer(np.int32, flags="C"), _long,
                                  ndpointer(np.float64, flags="C"), ctypes.c_int]
_lib.tss_motif_counts_var.restype = ctypes.c_int
_lib.tss_motif_counts_var.argtypes = [_vp, ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_int,
                                      ndpointer(np.float64, flags="C"), ndpointer(np.int32, flags="C"), _long,
                                      ndpointer(np.float64, flags="C"), ndpointer(np.float64, flags="C"), ctypes.c_int]
_lib.tss_motif_dinuc_table.argtypes = [_vp, ndpointer(np.float64, flags="C")]
_lib.tss_motif_adm_counts.argtypes = [_vp, ctypes.c_char_p, ctypes.c_int, ctypes.c_int, ctypes.c_int,   # ADDED
                                      ndpointer(np.float64, flags="C"), ndpointer(np.int32, flags="C"), _long,
                                      ctypes.c_int]
_lib.tss_motif_lambda.argtypes = [_vp, ctypes.c_double, ndpointer(np.float64, flags="C")]
_lib.tss_motif_lambda.restype = None
_lib.tss_motif_set_dinuc.argtypes = [_vp, ctypes.c_void_p, ctypes.c_double]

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


__version__ = "1.11.0"                                 # ADDED: stamped into written .svg files


def motif_names():
    """Names of all inlined motifs (database order)."""
    return list(_NAMES)


def motif_widths():
    """Widths of all inlined motifs (database order)."""
    return _WIDTHS.copy()


def _rel_label(rel0):
    rel0 = np.asarray(rel0)
    return np.where(rel0 >= 0, rel0 + 1, rel0)


def register_motifs(matrices, names=None):
    """Hand your own count matrices to the C scanner, so `scan_genome`, `scan_tss` and `known_motifs` treat
    them like database motifs (same speed, same cutoff rule). -> the indices to pass as `motifs=`.

    matrices  list of 4 x L arrays (rows A C G T; counts or frequencies), or (name, matrix) pairs
    names     optional names, one per matrix

    The registration is global and replaces any earlier one; `clear_motifs()` removes it. Indices start at the
    end of the database, so database indices and names keep their meaning."""
    mats, nms = [], []
    for i, m in enumerate(matrices):
        if isinstance(m, (tuple, list)) and len(m) == 2 and isinstance(m[0], str):
            nms.append(m[0]); m = m[1]
        else:
            nms.append(None)
        a = np.asarray(m, float)
        if a.ndim != 2 or a.shape[0] != 4:
            raise ValueError("matrix %d: expected 4 x L (rows A C G T), got %s" % (i, a.shape))
        if a.shape[1] < 1 or a.shape[1] > 128:
            raise ValueError("matrix %d: width %d outside 1-128" % (i, a.shape[1]))
        if not np.isfinite(a).all() or a.min() < 0:
            raise ValueError("matrix %d: negative or non-finite values" % i)
        mats.append(np.ascontiguousarray(a, float))
    if names is not None:
        if len(names) != len(mats):
            raise ValueError("names: %d for %d matrices" % (len(names), len(mats)))
        nms = list(names)
    nms = [n if n else "registered%d" % (i + 1) for i, n in enumerate(nms)]
    if not mats:
        clear_motifs()
        return []
    widths = np.array([m.shape[1] for m in mats], np.int32)
    blob = b"".join(n.encode() + b"\0" for n in nms)
    flat = np.ascontiguousarray(np.concatenate([m.ravel() for m in mats]), float)
    rc = _lib.tss_motifs_set_extra(len(mats), widths, blob, flat)
    if rc != len(mats):
        _REGISTERED.clear()                             # FIX: the C side cleared itself on failure
        raise RuntimeError("register_motifs failed (%d)" % rc)
    _REGISTERED[:] = list(zip(nms, mats))               # FIX: kept so a temporary registration can restore it
    base = len(_NAMES)
    return list(range(base, base + len(mats)))


def clear_motifs():
    """remove matrices registered with register_motifs"""
    _lib.tss_motifs_clear_extra()
    _REGISTERED.clear()                                 # FIX


_REGISTERED = []                                        # FIX: [(name, matrix)] the user currently has registered


class _temp_motifs:
    """FIX: register matrices for internal use, then put back whatever the user had registered, on errors too.

    The helpers used to call register_motifs() and then clear_motifs(), which deleted the user's own
    registration and left their indices pointing at nothing.
    """

    def __init__(self, pairs):
        self.pairs = pairs
        self.saved = []

    def __enter__(self):
        self.saved = list(_REGISTERED)
        return register_motifs(self.pairs)

    def __exit__(self, *exc):
        if self.saved:
            register_motifs(self.saved)
        else:
            clear_motifs()
        return False


def _extra_index():
    """ADDED: {name -> index} for the matrices registered with register_motifs, so they can be scanned and
    selected by name like database entries."""
    n = _lib.tss_motifs_total_count()
    base = len(_NAMES)
    return {_motif_name(i): i for i in range(base, n)}


def _resolve(motifs, frac, score, frac_cutoffs, score_cutoffs, default_frac):
    """-> selected indices, per-motif cutoff values, per-motif is_score flags."""
    if motifs is None:
        sel = list(range(len(_NAMES)))
    else:
        if isinstance(motifs, str):
            motifs = [motifs]
        sel = []
        for n in motifs:
            if isinstance(n, (int, np.integer)):        # ADDED: index, incl. motifs registered by register_motifs
                i = int(n)
                if not 0 <= i < _lib.tss_motifs_total_count():
                    raise ValueError("motif index out of range: %d" % i)
            elif n in _INDEX:
                i = _INDEX[n]
            else:
                i = _extra_index().get(n, -1)              # ADDED: matrices added by register_motifs
                if i < 0:
                    raise ValueError("motif name not found (exact match required): %s" % n)
            if i in sel:
                raise ValueError("motif listed twice: %s" % (n,))
            sel.append(i)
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
            k = _INDEX.get(n, _extra_index().get(n))    # FIX: registered motif names too
            if k is None or k not in pos:
                raise ValueError("cutoff given for a motif that is not selected: %s" % n)
            v = float(v)
            if flag == 0 and not 0 <= v <= 1:
                raise ValueError("frac cutoff for %s must be within 0..1" % n)
            cut[pos[k]], iss[pos[k]] = v, flag          # FIX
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


def _motif_name(k):
    return _NAMES[k] if k < len(_NAMES) else _lib.tss_motif_name(k).decode()     # ADDED: registered matrices


def _motif_table(sel, mot):
    return {"name": [_motif_name(k) for k in sel],
            "width": np.array([_WIDTHS[k] if k < len(_WIDTHS) else _lib.tss_motif_width(k) for k in sel], np.int32),
            "min_score": mot[:, 0].copy(), "max_score": mot[:, 1].copy(), "cutoff": mot[:, 2].copy()}


# ---------------------------------------------------------------- region masks (BED)
def _open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_regions(path, summit=None):
    """Read a BED-like file (BED3+, narrowPeak, broadPeak; plain or .gz), or a dict {chrom: (starts, ends)},
    -> {chrom: (starts, ends)} int64,
    0-based half-open, unsorted. Lines starting with #, track or browser are ignored.
    summit=N: use [summit - N, summit + N + 1) around the narrowPeak summit (column 10, offset from start);
    lines without a summit (missing or -1) use the midpoint of the region."""
    reg, nomid = {}, 0
    for paths in ([path] if isinstance(path, (str, os.PathLike, dict)) else list(path)):
        if isinstance(paths, dict):   # ADDED: in-memory regions {chrom: (starts, ends)} (e.g. gc_matched_background)
            if summit is not None:
                raise ValueError("summit needs a narrowPeak file")
            for ch, (a, b) in paths.items():
                reg.setdefault(ch, ([], []))
                reg[ch][0].extend(np.asarray(a, np.int64).tolist()); reg[ch][1].extend(np.asarray(b, np.int64).tolist())
            continue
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
             pos=None, window=None, threads=None, hits=False, gpu=False):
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
    gpu            False (default, C engine); True, 'auto', or a PyTorch device string (e.g. 'cuda:0',
                   'mps') to run chunked IEEE float32 GPU conv1d scanning (requires torch)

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
    if gpu:
        from .gpu_scan import estimate_motif_bases, resolve_gpu_device, scan_tss_gpu, should_fallback_after_gpu_error
        est_mb = estimate_motif_bases(fasta, len(sel))
        dev = resolve_gpu_device(gpu, est_motif_bases=est_mb)
        if dev is not None:
            try:
                return scan_tss_gpu(fasta, posbase, force_pos, sel, cut, iss, window, bool(hits), dev)
            except RuntimeError as exc:
                if not should_fallback_after_gpu_error(gpu, exc, est_mb):
                    raise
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
    widths = np.array([_WIDTHS[k] if k < len(_WIDTHS) else _lib.tss_motif_width(k)
                       for k in sel], np.int32)      # ADDED: registered matrices are past the static table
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
                tile=10000, threads=None, sort=True, regions=None, exclude=None, pad=0, summit=None, gpu=False):
    """Scan whole sequences (e.g. chromosomes) for motif matches.

    Sequences are split at non-ACGT bases (N, IUPAC codes; lowercase is uppercased) and scanned in tiles
    of `tile` bases (max 32000) with read-ahead of (max motif width - 1); each start position is scanned
    once, so results do not depend on `tile`. Cutoff arguments as in scan_tss (default frac=0.8).

    regions        BED file(s) (BED3+, narrowPeak, .gz ok): only matches lying entirely inside these regions
    exclude        BED file(s) of regions to remove (e.g. repeats, blacklist); alone = whole genome minus these
    pad            extend each region by pad bases on both sides (before exclude is applied)
    summit         use summit +- summit bases (narrowPeak column 10) instead of the whole region
    gpu            False (default, C engine); True, 'auto', or a PyTorch device string (e.g. 'cuda:0',
                   'mps') to run chunked IEEE float32 GPU conv1d scanning (requires torch)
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
    if gpu:
        from .gpu_scan import estimate_motif_bases, resolve_gpu_device, scan_genome_gpu, should_fallback_after_gpu_error
        reg_bp = None
        if regions is not None:
            _, rinfo_est, _, _ = _prepare_regions(regions, exclude, pad, summit)
            reg_bp = [rinfo_est.get("mask_bp")]
        est_mb = estimate_motif_bases(fasta, nm, regions_bp=reg_bp)
        dev = resolve_gpu_device(gpu, est_motif_bases=est_mb)
        if dev is not None:
            try:
                return scan_genome_gpu(fasta, sel, cut, iss, tile, bool(sort), regions, exclude, pad, summit, dev)
            except RuntimeError as exc:
                if not should_fallback_after_gpu_error(gpu, exc, est_mb):
                    raise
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


# ---------------------------------------------------------------- seed finding (localmax-motif)
_SEED_REC = np.dtype([("kmer", "<u8"), ("k", "<i4"), ("gap_position", "<i4"), ("gap_length", "<i4"),
                      ("localmax", "<i4"), ("background", "<u8"), ("signal", "<u8"), ("scale", "<f8"),
                      ("shift_ratio", "<f8"), ("ic", "<f8"), ("avg_var", "<f8"), ("exp_var", "<f8")])


def _markov_model(fasta, order, rargs_src, non_acgt):
    """(state frequencies, transition matrix S x 4) of an order-m Markov chain fitted on the given strand of
    the sequences (both-strand counts are then expected from the model and its reverse complement)"""
    regions, exclude, pad, summit = rargs_src
    up = count_kmers(fasta, order + 1, both_strands=False, non_acgt=non_acgt, regions=regions, exclude=exclude,
                     pad=pad, summit=summit)["counts"].astype(float)
    if order == 0:
        return np.ones(1), (up / up.sum()).reshape(1, 4)
    ctx = up.reshape(-1, 4)
    pi = ctx.sum(axis=1)
    rows = ctx.sum(axis=1, keepdims=True)
    T = np.divide(ctx, rows, out=np.full_like(ctx, 0.25), where=rows > 0)
    return pi / pi.sum(), T


def _extend(arr, T):
    """arr (codes, states): append one base to every code; state = last m bases"""
    S = T.shape[0]
    if S == 1:
        return (arr[:, None, :] * T[0][None, :, None]).reshape(-1, 1)
    q = S // 4
    a = arr.reshape(arr.shape[0], 4, q)                  # state = (first base, remaining m-1 bases)
    v = np.einsum("chl,hlb->clb", a, T.reshape(4, q, 4))  # sum over the dropped first base
    out = np.zeros((arr.shape[0], 4, S))
    for b in range(4):
        out[:, b, np.arange(q) * 4 + b] = v[:, :, b]
    return out.reshape(-1, S)


def markov_expected(k, gap_position, gap_length, pi, T):
    """Probability of every k-mer (2-bit code, first base highest) with gap_length unconstrained bases after
    gap_position bases, under a Markov chain with state frequencies pi and transitions T (S x 4)."""
    S = T.shape[0]
    left = gap_position if gap_length else k // 2
    right = k - left
    L = np.asarray(pi, float).reshape(1, S)
    for _ in range(left):
        L = _extend(L, T)
    M = np.zeros((S, S))                                 # one-step transitions between states
    for s_ in range(S):
        for b in range(4):
            M[s_, (s_ * 4 + b) % S if S > 1 else 0] += T[s_, b]
    G = np.linalg.matrix_power(M, gap_length)
    R = np.eye(S)
    for _ in range(right):
        R = _extend(R, T)
    R = R.sum(axis=1).reshape(S, 4 ** right)             # P(right bases | start state)
    return ((L @ G) @ R).reshape(-1)


def _rc_codes(k):
    """reverse-complement code of every k-mer code"""
    codes = np.arange(1 << (2 * k), dtype=np.int64)
    out = np.zeros_like(codes)
    for i in range(k):
        out = (out << 2) | (3 - ((codes >> (2 * i)) & 3))
    return out


def markov_expected_both_strands(k, gap_position, gap_length, pi, T):
    """Expected fraction of both-strand k-mer counts: (P(x) + P(reverse complement of x)) / 2, where the
    reverse complement of a k-mer gapped after gap_position bases is gapped after k - gap_position bases."""
    p = markov_expected(k, gap_position, gap_length, pi, T)
    prc = p if (gap_length == 0 or k - gap_position == gap_position) else \
        markov_expected(k, k - gap_position, gap_length, pi, T)
    return (p + prc[_rc_codes(k)]) / 2


def find_seeds(signal, background=None, min_k=5, max_k=8, count_threshold=100, length_cutoff=0.35,
               markov_order=None, signal_regions=None, background_regions=None, exclude=None,
               background_exclude=None, pad=0, summit=None, non_acgt="split", smooth=False, background_correction=True, sort="signal",
               top=None, all_kmers=False, threads=None, max_memory_gb=8.0, _legacy_scale=False,
               length_rule="ratio", z=4.0, keep_heights=False):
    """Local maximum k-mers (seeds) enriched in signal over background, as localmax-motif.

    length_rule   how k-mers of different length are compared in the local-maximum test.
                  "ratio" (default, as localmax-motif): a longer k-mer wins when its excess beats the shorter
                  one's times length_cutoff (0.35).
                  "shard": a longer k-mer wins only when its excess exceeds the shorter one's / 4 - what a
                  non-informative added position would keep - by `z` sampling deviations, the statistic the
                  extension step uses, so a specific long seed is not beaten by the four-fold count drop;
                  length_cutoff is then unused.
                  "both": a k-mer is a local maximum if either rule says so - the two rules are applied to the
                  same count tables, so this costs one counting pass, not two. Keeps the short, high-count
                  seeds of the ratio rule and adds the long, low-count ones the shard rule finds.

    signal, background  sequence files: FASTA or one sequence per line, plain or .gz
    min_k, max_k        k-mer lengths; gapped k-mers (gaps 1-10 at the centre) are included (max_k + 10 <= 32)
    count_threshold     minimum signal count
    length_cutoff       a longer k-mer must have at least this fraction of the shorter one's (excess) count
    markov_order        0, 1 or 2: background = expected counts from a Markov model (mono-, di-, trinucleotide)
                        fitted on `background` if given, otherwise on the signal itself
    signal_regions, background_regions, exclude, pad, summit
                        region masks as in count_kmers (exclude applies to both; pad/summit to signal_regions)
    background_exclude  regions removed from the background only (e.g. the signal regions themselves)
    non_acgt            "split": count within ACGT stretches (k-mers containing N are never counted);
                        "skip": drop any sequence containing a non-ACGT base (as localmax-motif)
    background_correction  local max on excess counts: signal - background x (signal total / background total)
    smooth              smooth counts with Hamming neighbours (localmax-motif mode 's')
    sort                "signal" (descending, as autoseed) or None (localmax-motif output order); top = keep first N

    Returns dict: seeds (columns kmer, k, gap_position, gap_length, background, signal, excess, shift_ratio,
    ic, avg_var, exp_var), summary.
    """
    min_k, max_k = int(min_k), int(max_k)
    if not 1 <= min_k <= max_k or max_k + 10 > 32:
        raise ValueError("need 1 <= min_k <= max_k and max_k + 10 <= 32")
    if background is None and markov_order is None:
        raise ValueError("give a background file and/or markov_order")
    if markov_order is not None and int(markov_order) not in (0, 1, 2):
        raise ValueError("markov_order must be 0, 1 or 2")
    if non_acgt not in ("split", "skip"):
        raise ValueError('non_acgt must be "split" or "skip"')
    one_of(sort, "sort", ("signal", None))               # FIX: an unknown value left the seeds unsorted
    nconf = (max_k - min_k + 1) * 41
    need = 2 * sum(((1 << (2 * k)) + 1) * 8 * 41 for k in range(min_k, max_k + 1))
    if need > max_memory_gb * 2 ** 30:
        raise MemoryError("count tables need %.1f GB (> max_memory_gb); lower max_k" % (need / 2 ** 30))
    h = _lib.tss_seeds_new(min_k, max_k)
    if not h:
        raise MemoryError("could not allocate count tables")
    nth = _threads(threads)
    summary = {}
    try:
        cnt = np.zeros(5, np.dtype("l"))
        keys = ["records", "bases", "acgt_bases_counted", "skipped_non_acgt", "records_not_in_mask"]
        src = {1: (signal, (signal_regions, exclude, pad, summit))}
        if background is not None:
            bex = [x for x in (exclude, background_exclude) if x is not None]
            bex = [y for x in bex for y in ([x] if isinstance(x, (str, os.PathLike, dict)) else list(x))] or None
            src[0] = (background, (background_regions, bex, 0, None))
        for f, (path, (rg, ex, pd, sm)) in src.items():
            rargs, rinfo, rnames, rkeep = _prepare_regions(rg, ex, pd, sm)
            rc = _lib.tss_seeds_count(h, f, os.fsencode(path), int(non_acgt == "skip"), nth, cnt, *rargs)
            if rc != 0:
                raise RuntimeError("seed counting failed: %s (%s)" % (_ERR.get(rc, rc), path))
            part = dict(zip(keys, (int(x) for x in cnt)))
            part.update(_region_summary(rinfo, rnames, rkeep, cnt[4]))
            summary["signal" if f == 1 else "background"] = part
        if markov_order is not None:                       # background = expected counts under the model
            m = int(markov_order)
            path, rg = src[0] if 0 in src else src[1]
            pi, T = _markov_model(path, m, rg, non_acgt)
            conf = np.zeros(3, np.int32)
            for i in range(_lib.tss_seeds_nconfigs(h)):
                _lib.tss_seeds_config(h, i, conf)
                k, gp, gl = (int(x) for x in conf)
                n = 1 << (2 * k)
                sig = np.ctypeslib.as_array(_lib.tss_seeds_array(h, 1, k, gp, gl), shape=(n + 1,))
                bg = np.ctypeslib.as_array(_lib.tss_seeds_array(h, 0, k, gp, gl), shape=(n + 1,))
                bg[:n] = np.rint(float(sig[n]) * markov_expected_both_strands(k, gp, gl, pi, T)).astype(np.uint64)
                bg[n] = sig[n]                             # same total -> scale 1
            summary["background"] = {"markov_order": m, "fitted_on": "background" if 0 in src else "signal"}
        _lib.tss_seeds_set_legacy_scale(int(bool(_legacy_scale)))
        op, on = _vp(), _sz()
        bc = 0 if not background_correction else (2 if smooth else 1)
        if length_rule not in ("ratio", "shard", "both"):
            raise ValueError('length_rule must be "ratio", "shard" or "both"')
        _lib.tss_seeds_set_shard_length({"ratio": 0, "shard": 1, "both": 2}[length_rule], float(z))
        rc = _lib.tss_seeds_collect(h, float(count_threshold), float(length_cutoff), bc, int(not all_kmers),
                                    ctypes.byref(op), ctypes.byref(on))
        _lib.tss_seeds_set_legacy_scale(0)
        if rc != 0:
            raise MemoryError("out of memory collecting seeds")
        rec = _take_array(op, on.value * _SEED_REC.itemsize, _SEED_REC)
        heights = None
        if keep_heights:            # ADDED: excess per gap configuration, while the count tables still exist
            # one float64 array per gap configuration at max_k, about 21 MB at max_k=8 and 16 times that at
            # max_k=10; the copies are made here because the tables are freed when the handle is released
            heights = {}
            conf = np.zeros(3, np.int32)
            for i in range(_lib.tss_seeds_nconfigs(h)):
                _lib.tss_seeds_config(h, i, conf)
                kk, gp, gl = (int(x) for x in conf)
                if kk != max_k:
                    continue
                n = 1 << (2 * kk)
                sig = np.ctypeslib.as_array(_lib.tss_seeds_array(h, 1, kk, gp, gl), shape=(n + 1,))
                bg = np.ctypeslib.as_array(_lib.tss_seeds_array(h, 0, kk, gp, gl), shape=(n + 1,))
                lam = float(sig[n]) / max(float(bg[n]), 1.0)
                heights[(gp, gl)] = sig[:n].astype(np.float64) - lam * bg[:n].astype(np.float64)
    finally:
        _lib.tss_seeds_free(h)
    if sort == "signal":
        rec = rec[np.argsort(-rec["signal"].astype(np.int64), kind="stable")]
    if top is not None:
        rec = rec[:int(top)]
    seeds = {"kmer": [kmer_strings([r["kmer"]], int(r["k"]), int(r["gap_position"]), int(r["gap_length"]))[0]
                      for r in rec]}
    for f in ("k", "gap_position", "gap_length", "background", "signal"):
        seeds[f] = rec[f].copy()
    seeds["excess"] = rec["signal"].astype(float) - rec["background"].astype(float) * rec["scale"]
    seeds["shift_ratio"] = np.where(rec["shift_ratio"] < 0, np.nan, rec["shift_ratio"])
    for f in ("ic", "avg_var", "exp_var"):
        seeds[f] = rec[f].copy()
    if all_kmers:
        seeds["localmax"] = rec["localmax"].astype(bool)
    summary.update(min_k=min_k, max_k=max_k, count_threshold=count_threshold, length_cutoff=length_cutoff,
                   seeds=len(rec))
    return {"seeds": seeds, "heights": heights, "summary": summary}


# ---------------------------------------------------------------- seed extension (seedextender)
_EXT_REC = np.dtype([("seed", "<i4"), ("added_length", "<i4"), ("hamming_max", "<i4"), ("high", "<i4"),
                     ("localmax", "<i4"), ("no_change", "<i4"), ("background", "<i8"), ("signal", "<i8"),
                     ("seed_signal", "<i8"), ("ic", "<f8"), ("avg_var", "<f8"), ("exp_var", "<f8"),
                     ("var_diff", "<f8"), ("kmer", "S80"), ("pattern", "S160")])


def _ext_patterns(gap_length, max_ext):
    """(added_length) of every extension pattern seedextender allocates (as its move_gaps iterator)"""
    out, add, g = [0], 0, [0, 0, 0]
    while True:
        while True:
            if g[2] < add: g[2] += 1
            elif g[1] < add: g[1] += 1; g[2] = g[1]
            elif g[0] < add: g[0] += 1; g[1] = g[2] = g[0]
            elif add >= max_ext: return out
            else: add += 1; g = [0, 0, 0]
            if g[2] - g[0] < gap_length or (g[2] - g[0] == gap_length and g[1] == g[0]): break
        out.append(add)


def _parse_seed(s):
    s = str(s)
    core = s.replace("n", "").replace("N", "")
    if not core or any(c not in "ACGT" for c in core):
        raise ValueError("seed must be ACGT with an optional block of n: %r" % s)
    gaps = [i for i, c in enumerate(s) if c in "nN"]
    if gaps and (gaps[-1] - gaps[0] + 1 != len(gaps) or gaps[0] == 0 or gaps[-1] == len(s) - 1):
        raise ValueError("seed gap must be one internal block of n: %r" % s)
    return s.replace("N", "n"), len(gaps)


def extend_seeds(signal, background, seeds, max_extension=4, count_threshold=100, length_cutoff=0.35,
                 conditional=True, z=4.0, prior=20.0, robust=False, signal_regions=None, background_regions=None,
                 exclude=None, background_exclude=None, pad=0, summit=None, non_acgt="split", threads=None,
                 max_memory_gb=8.0, shard_lambda=1.0, shard_null="uniform", shard_smooth="top10",
                 shard_col=0.0, shard_mt=True, shard_ic=0.0, shard_parent=False):
    """Extend seeds by up to max_extension bases (flanks and gap filling), as seedextender.

    seeds           find_seeds() result, or a list of seed k-mers (ACGT, optional internal block of n)
    signal, background  sequence files (FASTA or one per line, .gz ok); background should be genomic (not
                    shuffled) when repeats matter
    count_threshold extensions with more signal counts than this are reported
    length_cutoff   an extension by n bases needs > seed count x length_cutoff^n (and, among longer/shorter
                    k-mers, the same fraction as in find_seeds)
    conditional     True: accept an extension only if its added bases explain sites beyond passive carry-over
                    from the shorter k-mer (incremental excess >= z x noise; background frequencies shrunk towards
                    0.25 per base with `prior` pseudo-observations). Stops extension along repeat consensus.
                    False: seedextender's original rule (signal counts only).
                    "shard": one-pass local max of score = smoothed excess (signal - shard_lambda x background)
                    - seed excess / 4^added bases; best = the local max with the highest (unsmoothed) score.
                    shard_null  "uniform" (1/4 per added base) or "composition" (the flank base composition,
                                estimated from every seed's single-base extensions)
                    shard_smooth "top10" (seedextender's blend with the top-10 Hamming-1 neighbours), "mean"
                                (blend with the mean of all neighbours) or "none"
                    shard_col   if > 0, every added position's four excesses must reject the composition null
                                by a G test above this cutoff (3 df: 7.8 is p 0.05, 11.3 is p 0.01)
                    shard_ic    if > 0, every added position must carry at least this many bits (the four
                                excesses as a distribution against shard_null): scale-free, unlike shard_col
                    shard_parent anchor the null at the parent (its excess / 4) instead of at the seed
                                (E0 / 4^added): one step at a time, so an informative position no longer
                                inflates the positions after it
                    shard_mt    widen the z gate for the number of candidates of that length (default on:
                                z^2 + 2a ln4, since the local-max search looks at 4^a candidates)
    robust          seedextender's robust option (competitor counts + sqrt(count)); not used when conditional
    region options, non_acgt, threads   as find_seeds (k-mers containing N are never counted)

    Returns dict: extensions (every reported extension: seed, kmer, added_length, background, signal,
    seed_signal, pattern, ic, avg_var, exp_var, hamming_max, high, localmax, no_change), best (per seed: the
    local maximum with the most signal counts, as autoseed picks it), summary.
    """
    if isinstance(seeds, dict):
        t = seeds["seeds"] if "seeds" in seeds else seeds
        names, bgc, sgc = list(t["kmer"]), np.asarray(t["background"], np.int64), np.asarray(t["signal"], np.int64)
        have_counts = True
    else:
        names = [seeds] if isinstance(seeds, str) else list(seeds)
        bgc = sgc = np.zeros(len(names), np.int64)
        have_counts = False
    if not names:
        raise ValueError("no seeds")
    if not 1 <= int(max_extension) <= 12:
        raise ValueError("max_extension must be within 1..12")
    parsed = [_parse_seed(x) for x in names]
    need = 0
    for sname, gl in parsed:
        need += 2 * 8 * sum(4 ** a for a in _ext_patterns(gl, int(max_extension)))
        if len(sname) + int(max_extension) > 40:
            raise ValueError("seed + extension too long: %s" % sname)
    if need > max_memory_gb * 2 ** 30:
        raise MemoryError("extension tables need %.1f GB (> max_memory_gb); use fewer seeds or a shorter max_extension"
                          % (need / 2 ** 30))
    if non_acgt not in ("split", "skip"):
        raise ValueError('non_acgt must be "split" or "skip"')
    blob = b"\0".join(s.encode() for s, _ in parsed) + b"\0"
    h = _lib.tss_ext_new(blob, len(parsed), np.ascontiguousarray(bgc, np.dtype("l")),
                         np.ascontiguousarray(sgc, np.dtype("l")), int(max_extension))
    if not h:
        raise MemoryError("could not allocate extension tables")
    nth = _threads(threads)
    summary = {}
    try:
        cnt = np.zeros(5, np.dtype("l"))
        keys = ["records", "bases", "acgt_bases_counted", "skipped_non_acgt", "records_not_in_mask"]
        bex = [x for x in (exclude, background_exclude) if x is not None]
        bex = [y for x in bex for y in ([x] if isinstance(x, (str, os.PathLike, dict)) else list(x))] or None
        for f, path, rg, ex, pd, sm in ((1, signal, signal_regions, exclude, pad, summit),
                                        (0, background, background_regions, bex, 0, None)):
            rargs, rinfo, rnames, rkeep = _prepare_regions(rg, ex, pd, sm)
            rc = _lib.tss_ext_count(h, f, os.fsencode(path), int(non_acgt == "skip"), nth, cnt, *rargs)
            if rc != 0:
                raise RuntimeError("extension counting failed: %s (%s)" % (_ERR.get(rc, rc), path))
            part = dict(zip(keys, (int(x) for x in cnt)))
            part.update(_region_summary(rinfo, rnames, rkeep, cnt[4]))
            summary["signal" if f == 1 else "background"] = part
        ob = np.zeros(len(parsed), np.dtype("l")); os_ = np.zeros(len(parsed), np.dtype("l"))
        _lib.tss_ext_occurrences(h, ob, os_)
        if not have_counts:
            _lib.tss_ext_set_seed_counts(h, ob, os_)
        op, on = _vp(), _sz()
        if isinstance(conditional, str):                 # FIX: an unknown string silently meant False
            one_of(conditional, "conditional", ("shard",))
        shard = isinstance(conditional, str) and conditional == "shard"
        _lib.tss_ext_set_shard_lambda(float(shard_lambda))
        _nm = {"uniform": 0, "composition": 1}; _sm = {"none": 0, "top10": 1, "mean": 2}
        if shard_null not in _nm or shard_smooth not in _sm:
            raise ValueError('shard_null must be "uniform" or "composition"; shard_smooth "top10", "mean" or "none"')
        _lib.tss_ext_set_shard_opts(_nm[shard_null], _sm[shard_smooth], float(shard_col), int(bool(shard_mt)), None)
        _lib.tss_ext_set_shard_ic(float(shard_ic))
        _lib.tss_ext_set_shard_parent(int(bool(shard_parent)))
        rc = _lib.tss_ext_collect(h, int(count_threshold), float(length_cutoff), int(bool(robust)),
                                  2 if shard else int(bool(conditional)), float(z), float(prior), ctypes.byref(op), ctypes.byref(on))
        if rc != 0:
            raise MemoryError("out of memory collecting extensions")
        rec = _take_array(op, on.value * _EXT_REC.itemsize, _EXT_REC)
    finally:
        _lib.tss_ext_free(h)
    ext = {"seed": [parsed[i][0] for i in rec["seed"]],
           "kmer": [x.decode() for x in rec["kmer"]],
           "pattern": [x.decode().strip() for x in rec["pattern"]]}
    for f in ("added_length", "background", "signal", "seed_signal", "ic", "avg_var", "exp_var"):
        ext[f] = rec[f].copy()
    for f in ("hamming_max", "high", "localmax", "no_change"):
        ext[f] = rec[f].astype(bool)
    best = {"seed": [], "kmer": [], "background": [], "signal": [], "no_change": []}
    for i, (sname, _) in enumerate(parsed):
        idx = np.flatnonzero((rec["seed"] == i) & (rec["localmax"] == 1))
        if len(idx) == 0:
            continue
        if shard:                                                  # shard: highest score among local maxima
            e0 = os_[i] - shard_lambda * ob[i]
            sc = rec["signal"][idx] - shard_lambda * rec["background"][idx] - e0 * 0.25 ** rec["added_length"][idx]
            sc[rec["no_change"][idx] == 1] = 0.0
            j = idx[np.argmax(sc)]
        else:
            j = idx[np.argmax(rec["signal"][idx])]                 # autoseed: highest signal among local maxima
        best["seed"].append(sname); best["kmer"].append(ext["kmer"][j])
        best["background"].append(int(rec["background"][j])); best["signal"].append(int(rec["signal"][j]))
        best["no_change"].append(bool(rec["no_change"][j]))
    summary.update(seeds=len(parsed), max_extension=int(max_extension), conditional=bool(conditional),
                   seed_occurrences_signal=os_.tolist(), seed_occurrences_background=ob.tolist())
    return {"extensions": ext, "best": best, "summary": summary}


_lib.tss_set_softmask.argtypes = [ctypes.c_int]
_SOFT_MASK = [False]


def set_soft_mask(on=True):
    """Soft mask: if on, lowercase bases (repeats in soft-masked genomes such as UCSC/Ensembl hg38) are read as N
    by every function (k-mers containing them are not counted, scans skip them). Off by default."""
    _lib.tss_set_softmask(int(bool(on)))
    _SOFT_MASK[0] = bool(on)


def get_soft_mask():
    return _SOFT_MASK[0]


from .similarity import motif_similarity, column_difference, align_offset   # noqa: E402
from .autoseed import (MotifSource, build_motifs, autoseed, predict_tf, svg_logo, merged_svg,  # noqa: E402
                       adm_from_counts, adm_svg, write_results)
from .generate import (fit_generative_model, generate_sequences, compare_sequences, read_sequences,  # noqa: E402
                       markov_fit, keep_features, read_adm, write_adm, read_pfm)
from .background import gc_matched_background                               # noqa: E402
from .bestmatch import best_motif, motif_database, motif_db_matrix, alignment_svg   # noqa: E402
from .attribution import attribution_motifs, attribution_regions, load_attributions   # noqa: E402
from .known import known_motifs, KNOWN_DTYPE                                # noqa: E402
from .filters import log_odds, pwm_filters, max_scores                      # noqa: E402
from .report import html_report                                             # noqa: E402
from .compare import compare as compare_motifs                              # noqa: E402
