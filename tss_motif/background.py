"""GC/CpG- or dinucleotide-matched genomic background regions (in memory).

gc_matched_background(genome, signal_regions) picks, for every signal region, `per_region` genomic windows of
the same length and the same composition, without replacement, not overlapping the signal regions or `exclude`.
The result is a regions dict that is passed as background_regions (with background=genome) to find_seeds,
extend_seeds, build_motifs, autoseed. Compositional excess (CpG islands, GC-rich promoters) then cancels, so
k-mer excess reflects motifs.

The genome pass (window composition) and the matching run in C (src/bgmatch.c); Python only draws the random
window positions, builds the GC/CpG bins and filters overlaps (vectorised). tests/bg_reference.py is a pure
Python implementation of the same semantics, used to test the C code.
"""
import ctypes
import os
import numpy as np
from numpy.ctypeslib import ndpointer

from . import _lib, read_regions, _merge, get_soft_mask

_i64 = ndpointer(np.int64, flags="C")
_i32 = ndpointer(np.int32, flags="C")
_f64 = ndpointer(np.float64, flags="C")
_lib.tss_get_softmask.restype = ctypes.c_int
_lib.tss_fasta_index.restype = ctypes.c_void_p
_lib.tss_fasta_index.argtypes = [ctypes.c_char_p, ctypes.POINTER(ctypes.c_int)]
_lib.tss_fasta_index_n.restype = ctypes.c_int64
_lib.tss_fasta_index_n.argtypes = [ctypes.c_void_p]
_lib.tss_fasta_index_name.restype = ctypes.c_char_p
_lib.tss_fasta_index_name.argtypes = [ctypes.c_void_p, ctypes.c_int64]
_lib.tss_fasta_index_len.restype = ctypes.c_int64
_lib.tss_fasta_index_len.argtypes = [ctypes.c_void_p, ctypes.c_int64]
_lib.tss_fasta_index_free.argtypes = [ctypes.c_void_p]
_lib.tss_window_stats.restype = ctypes.c_int
_lib.tss_window_stats.argtypes = [ctypes.c_char_p, _i32, _i64, _i64, ctypes.c_int64, ctypes.c_int, _i64, _f64, _f64,
                                  ctypes.c_void_p]
_lib.tss_bg_match.restype = ctypes.c_int64
_lib.tss_bg_match.argtypes = [ctypes.c_int, ctypes.c_int64, ctypes.c_void_p, _f64, ctypes.c_int64, ctypes.c_void_p,
                              _f64, _i64, ctypes.c_int64, _i64, _i64, _i64, _i64, _i64, ctypes.c_double,
                              ctypes.c_double, ctypes.c_int, ctypes.c_int, _i64, _i64]


def _lib_softmask_state():
    """soft mask flag currently set in the C library (set by gc_matched_background around the genome pass)"""
    return bool(_lib.tss_get_softmask())


def fasta_index(path):
    """[(name, length)] of the records of a FASTA file (C, one pass)"""
    err = ctypes.c_int()
    h = _lib.tss_fasta_index(os.fsencode(path), ctypes.byref(err))
    if not h or err.value:
        if h:
            _lib.tss_fasta_index_free(h)
        raise RuntimeError("reading %s failed (%d)" % (path, err.value))
    try:
        return [(_lib.tss_fasta_index_name(h, i).decode(), int(_lib.tss_fasta_index_len(h, i)))
                for i in range(_lib.tss_fasta_index_n(h))]
    finally:
        _lib.tss_fasta_index_free(h)


def _stats_c(genome, wrec, wst, wen, dinuc):
    """window composition: ACGT bases, GC fraction, CpG per ACGT base, 10 dinucleotide frequencies (C)"""
    n = len(wst)
    a = np.zeros(n, np.int64); g = np.zeros(n); p = np.zeros(n)
    di = np.zeros((n, 10)) if dinuc else None
    rc = _lib.tss_window_stats(os.fsencode(genome), np.ascontiguousarray(wrec, np.int32),
                               np.ascontiguousarray(wst, np.int64), np.ascontiguousarray(wen, np.int64), n,
                               int(dinuc), a, g, p, di.ctypes.data if dinuc else None)
    if rc:
        raise RuntimeError("window composition failed (%d)" % rc)
    return a, g, p, di


def _match_c(dinuc, cdi, cg, sdi, sgv, order, bins, scale, per_region, pool_per_bin):
    """greedy matching (C); returns chosen candidate indices, [same-bin regions, unmatched windows, widened]"""
    keys, b0, b1, off, items = bins
    out = np.zeros(len(order) * per_region, np.int64)
    st = np.zeros(3, np.int64)
    cdi_c = np.ascontiguousarray(cdi) if dinuc else None
    sdi_c = np.ascontiguousarray(sdi) if dinuc else None
    n = _lib.tss_bg_match(int(dinuc), len(cg), cdi_c.ctypes.data if dinuc else None, np.ascontiguousarray(cg),
                          len(sgv), sdi_c.ctypes.data if dinuc else None, np.ascontiguousarray(sgv),
                          np.ascontiguousarray(order, np.int64), len(keys), keys, b0, b1, off, items,
                          float(scale[0]), float(scale[1]), int(per_region), int(pool_per_bin), out, st)
    if n < 0:
        raise MemoryError("background matching")
    return out[:n], st


def gc_matched_background(genome, signal_regions, per_region=5, pad=0, summit=None, exclude=None,
                          candidates_per_mb=5000, min_acgt=0.8, gc_bin=0.025, cpg_bin=0.005, seed=0,
                          match="gc_cpg", candidate_regions=None, soft_mask=None, pool_per_bin=1000, _impl=None):
    """GC/CpG- or dinucleotide-matched background windows for signal regions on a genome.

    genome          FASTA (.gz ok); signal_regions BED/narrowPeak path(s) or regions dict (pad/summit as find_seeds)
    per_region      matched windows per signal region
    candidates_per_mb  random candidate windows per Mb of genome (lengths drawn from the signal regions)
    min_acgt        minimum ACGT fraction of a window (signal regions below it are not matched)
    gc_bin, cpg_bin GC/CpG bins (GC fraction, CpG dinucleotides per base)
    match           "gc_cpg": windows from the same GC/CpG bin, in random order; "dinucleotide": among the
                    unused windows of the same and the 8 neighbouring bins, those nearest in the 10
                    strand-collapsed dinucleotide frequencies (Euclidean; ties by random order)
                    If a region's bins run out, the search widens to the bins at distance 2, 3, ... (nearest
                    first in GC/CpG or dinucleotide space).
    candidate_regions  BED path(s) or regions dict: candidate windows are centred on these regions (one per
                    region; e.g. open chromatin of other cell types) instead of random genomic positions
    soft_mask       lowercase (soft-masked repeat) bases count as N (default: set_soft_mask() setting)
    pool_per_bin    at most this many unused windows per bin are compared for one region (random order)
    Returns dict: regions ({chrom: (starts, ends)}, use as background_regions), summary (signal / background mean
    GC and CpG, windows, regions matched without widening, unmatched windows, dinucleotide difference)."""
    if match not in ("gc_cpg", "dinucleotide"):
        raise ValueError('match must be "gc_cpg" or "dinucleotide"')
    dinuc = match == "dinucleotide"
    stats_fn, match_fn = _impl if _impl else (_stats_c, _match_c)
    raw, _ = read_regions(signal_regions, summit)
    sig = {}
    for ch, (st, en) in raw.items():
        st, en = np.maximum(st - int(pad), 0), en + int(pad)
        sig[ch] = _merge(st, en)
    exc = None
    if exclude is not None:
        r, _ = read_regions(exclude)
        exc = {ch: _merge(np.maximum(st, 0), en) for ch, (st, en) in r.items()}
    cand = None
    if candidate_regions is not None:
        r, _ = read_regions(candidate_regions)
        cand = {ch: ((st + en) // 2) for ch, (st, en) in r.items()}
    lengths = np.concatenate([en - st for st, en in sig.values()]) if sig else np.zeros(0, np.int64)
    if len(lengths) == 0:
        raise ValueError("no signal regions")
    rng = np.random.default_rng(seed)
    # windows (record order): signal windows, then candidate windows of each record
    index = fasta_index(genome)
    W_rec, W_st, W_en, W_sig, W_ok = [], [], [], [], []
    for ri, (ch, L) in enumerate(index):
        if ch in sig:
            st, en = sig[ch]
            st, en = np.minimum(st, L), np.minimum(en, L)
            W_rec.append(np.full(len(st), ri, np.int32)); W_st.append(st); W_en.append(en)
            W_sig.append(np.ones(len(st), bool)); W_ok.append(en > st)
        if cand is not None:                             # windows centred on the candidate regions
            ctr = cand.get(ch)
            if ctr is None or len(ctr) == 0:
                continue
            ln = rng.choice(lengths, len(ctr))
            keep = ln < L
            ctr, ln = ctr[keep], ln[keep]
            st = np.clip(ctr - ln // 2, 0, L - ln).astype(np.int64)
        else:
            n = int(candidates_per_mb * L / 1e6)
            if n == 0:
                continue
            ln = rng.choice(lengths, n)
            ln = ln[ln < L]
            st = (rng.random(len(ln)) * (L - ln)).astype(np.int64)
        en = st + ln
        ok = np.ones(len(st), bool)
        for regs in ([sig.get(ch)] + ([exc.get(ch)] if exc else [])):
            if regs is not None and len(regs[0]):          # no overlap with signal regions / exclude
                i = np.searchsorted(regs[0], en, side="left") - 1      # last region starting before en
                ok &= ~((i >= 0) & (regs[1][np.maximum(i, 0)] > st))
        W_rec.append(np.full(len(st), ri, np.int32)); W_st.append(st); W_en.append(en)
        W_sig.append(np.zeros(len(st), bool)); W_ok.append(ok)
    cat = lambda x, d: np.concatenate(x) if x else np.zeros(0, d)
    W_rec, W_st, W_en = cat(W_rec, np.int32), cat(W_st, np.int64), cat(W_en, np.int64)
    W_sig, W_ok = cat(W_sig, bool), cat(W_ok, bool)
    sm = get_soft_mask() if soft_mask is None else bool(soft_mask)
    old = get_soft_mask()
    _lib.tss_set_softmask(int(sm))
    try:
        a, g, p, di = stats_fn(genome, W_rec, W_st, W_en, dinuc)
    finally:
        _lib.tss_set_softmask(int(old))
    W_ok &= a >= min_acgt * (W_en - W_st)
    s = W_sig & W_ok
    c = ~W_sig & W_ok
    if not s.any():
        raise ValueError("no signal region found in the genome (chromosome names?)")
    names = [ch for ch, _ in index]
    s_rec, s_st, s_en = W_rec[s], W_st[s], W_en[s]
    c_rec, c_st, c_en = W_rec[c], W_st[c], W_en[c]
    sgv = np.stack([g[s], p[s]], axis=1); cg = np.stack([g[c], p[c]], axis=1)
    sdi = di[s] if dinuc else None
    cdi = di[c] if dinuc else None
    # GC/CpG bins: candidate indices per bin (sorted keys), each bin in random order
    scale = np.array([gc_bin, cpg_bin])
    cb = np.floor(cg / scale).astype(np.int64)
    key = cb[:, 0] * 1000003 + cb[:, 1]
    o = np.argsort(key, kind="stable")
    keys, starts = np.unique(key[o], return_index=True)
    off = np.append(starts, len(o)).astype(np.int64)
    items = o.astype(np.int64)
    for j in range(len(keys)):
        rng.shuffle(items[off[j]:off[j + 1]])
    first = items[off[:-1]] if len(keys) else np.zeros(0, np.int64)
    bins = (keys.astype(np.int64), cb[first, 0].copy(), cb[first, 1].copy(), off, items)
    order = rng.permutation(len(sgv))
    chosen, st3 = match_fn(dinuc, cdi, cg, sdi, sgv, order, bins, scale, per_region, pool_per_bin)
    regs = {}
    for j, ch in enumerate(names):
        sel = chosen[c_rec[chosen] == j]
        if len(sel):
            regs[ch] = (c_st[sel], c_en[sel])
    bgv = cg[chosen] if len(chosen) else np.zeros((0, 2))
    summary = {"signal_regions": int(s.sum()), "background_windows": len(chosen),
               "signal_gc": float(sgv[:, 0].mean()), "background_gc": float(bgv[:, 0].mean()) if len(bgv) else None,
               "signal_cpg": float(sgv[:, 1].mean()), "background_cpg": float(bgv[:, 1].mean()) if len(bgv) else None,
               "matched_in_same_bin": int(st3[0]), "unmatched_windows": int(st3[1]), "widened": int(st3[2]),
               "candidates": len(cg), "match": match}
    if dinuc:
        summary["dinucleotide_max_abs_diff"] = float(np.abs(sdi.mean(axis=0) - cdi[chosen].mean(axis=0)).max()) \
            if len(chosen) else None
    return {"regions": regs, "summary": summary, "chosen": chosen}
