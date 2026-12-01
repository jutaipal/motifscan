"""GC/CpG- or dinucleotide-matched genomic background regions (in memory).

gc_matched_background(genome, signal_regions) picks, for every signal region, `per_region` random genomic
windows of the same length with the same GC and CpG content (nearest available in GC/CpG space, without
replacement), not overlapping the signal regions or `exclude`. The result is a regions dict that is passed as
background_regions (with background=genome) to find_seeds, extend_seeds, build_motifs, autoseed. Compositional
excess (CpG islands, GC-rich promoters) then cancels, so k-mer excess reflects motifs.
"""
import gzip
import numpy as np

from . import read_regions, _merge, get_soft_mask

_CODE = np.full(256, 4, np.uint8)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i
    _CODE[ord(_c.lower())] = _i
_CODE_MASK = _CODE.copy()                      # soft mask: lowercase bases are N
for _c in "acgt":
    _CODE_MASK[ord(_c)] = 4
# strand-collapsed dinucleotide classes (10): AA/TT, AC/GT, ...
_DI_CLASS = np.full(17, -1, np.int64)
_k = 0
for _d in range(16):
    _rc = (3 - _d % 4) * 4 + (3 - _d // 4)
    if _DI_CLASS[_d] < 0:
        _DI_CLASS[_d] = _DI_CLASS[_rc] = _k
        _k += 1


def _dinuc(c, st, en):
    """strand-collapsed dinucleotide frequencies (10) of windows [st, en); dinucleotides with N not counted"""
    L = len(c)
    d = np.full(max(L - 1, 0), 16, np.int64)
    if L > 1:
        ok = (c[:-1] < 4) & (c[1:] < 4)
        d[ok] = c[:-1][ok].astype(np.int64) * 4 + c[1:][ok]
    cls = _DI_CLASS[d]
    out = np.zeros((len(st), 10))
    e = np.maximum(en - 1, st)                                  # dinucleotide i spans bases i, i + 1
    for k in range(10):
        cum = np.concatenate([[0], np.cumsum(cls == k, dtype=np.int64)])
        out[:, k] = cum[e] - cum[st]
    tot = out.sum(axis=1, keepdims=True)
    return out / np.maximum(tot, 1)


def _iter_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0] if line[1:].split() else "", []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def _stats(cum_acgt, cum_gc, cum_cg, st, en):
    """ACGT bases, GC fraction, CpG dinucleotides per ACGT base of windows [st, en)"""
    a = cum_acgt[en] - cum_acgt[st]
    gc = (cum_gc[en] - cum_gc[st]) / np.maximum(a, 1)
    cg = (cum_cg[np.maximum(en - 1, st)] - cum_cg[st]) / np.maximum(a, 1)
    return a, gc, cg


def gc_matched_background(genome, signal_regions, per_region=5, pad=0, summit=None, exclude=None,
                          candidates_per_mb=5000, min_acgt=0.8, gc_bin=0.025, cpg_bin=0.005, seed=0,
                          match="gc_cpg", candidate_regions=None, soft_mask=None):
    """GC/CpG- or dinucleotide-matched background windows for signal regions on a genome.

    genome          FASTA (.gz ok); signal_regions BED/narrowPeak path(s) or regions dict (pad/summit as find_seeds)
    per_region      matched windows per signal region
    candidates_per_mb  random candidate windows per Mb of genome (lengths drawn from the signal regions)
    min_acgt        minimum ACGT fraction of a window (signal regions below it are not matched)
    gc_bin, cpg_bin matching resolution (GC fraction, CpG dinucleotides per base)
    match           "gc_cpg": random window from the same GC/CpG bin; "dinucleotide": among unused windows in
                    the same and the 8 neighbouring GC/CpG bins, those nearest in the 10 strand-collapsed
                    dinucleotide frequencies (Euclidean), so the whole dinucleotide composition is matched
    candidate_regions  BED path(s) or regions dict: candidate windows are centred on these regions (one per
                    region; e.g. open chromatin of other cell types) instead of random genomic positions
    soft_mask       lowercase (soft-masked repeat) bases count as N (default: set_soft_mask() setting)
    Returns dict: regions ({chrom: (starts, ends)}, use as background_regions), summary (signal / background mean
    GC and CpG, windows, regions matched within the same bin, unmatched)."""
    raw, _ = read_regions(signal_regions, summit)
    sig = {}
    for ch, (st, en) in raw.items():
        st, en = np.maximum(st - int(pad), 0), en + int(pad)
        sig[ch] = _merge(st, en)
    exc = None
    if exclude is not None:
        r, _ = read_regions(exclude)
        exc = {ch: _merge(np.maximum(st, 0), en) for ch, (st, en) in r.items()}
    lengths = np.concatenate([en - st for st, en in sig.values()]) if sig else np.zeros(0, np.int64)
    if len(lengths) == 0:
        raise ValueError("no signal regions")
    if match not in ("gc_cpg", "dinucleotide"):
        raise ValueError('match must be "gc_cpg" or "dinucleotide"')
    dinuc = match == "dinucleotide"
    cand = None
    if candidate_regions is not None:
        r, _ = read_regions(candidate_regions)
        cand = {ch: ((st + en) // 2) for ch, (st, en) in r.items()}
    table = _CODE_MASK if (get_soft_mask() if soft_mask is None else soft_mask) else _CODE
    rng = np.random.default_rng(seed)
    s_stats, s_di = [], []                           # (chrom, st, en, gc, cg), dinucleotide frequencies
    c_ch, c_st, c_en, c_gc, c_cg, c_di, names = [], [], [], [], [], [], []
    for ch, s in _iter_fasta(genome):
        c = table[np.frombuffer(s.encode(), np.uint8)]
        L = len(c)
        acgt = c < 4
        cum_acgt = np.concatenate([[0], np.cumsum(acgt)])
        cum_gc = np.concatenate([[0], np.cumsum((c == 1) | (c == 2))])
        cg = np.zeros(L, np.int64)
        if L > 1:
            cg[:-1] = (c[:-1] == 1) & (c[1:] == 2)
        cum_cg = np.concatenate([[0], np.cumsum(cg)])
        if ch in sig:
            st, en = sig[ch]
            st, en = np.minimum(st, L), np.minimum(en, L)
            a, g, p = _stats(cum_acgt, cum_gc, cum_cg, st, en)
            ok = (en > st) & (a >= min_acgt * (en - st))
            s_stats += [(ch, int(x), int(y), float(u), float(v)) for x, y, u, v in zip(st[ok], en[ok], g[ok], p[ok])]
            if dinuc:
                s_di.append(_dinuc(c, st[ok], en[ok]))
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
        a, g, p = _stats(cum_acgt, cum_gc, cum_cg, st, en)
        ok = a >= min_acgt * ln
        for regs in ([sig.get(ch)] + ([exc.get(ch)] if exc else [])):
            if regs is not None and len(regs[0]):          # no overlap with signal regions / exclude
                i = np.searchsorted(regs[0], en, side="left") - 1      # last region starting before en
                ok &= ~((i >= 0) & (regs[1][np.maximum(i, 0)] > st))
        names.append(ch)
        c_ch.append(np.full(int(ok.sum()), len(names) - 1, np.int32)); c_st.append(st[ok]); c_en.append(en[ok])
        c_gc.append(g[ok]); c_cg.append(p[ok])
        if dinuc:
            c_di.append(_dinuc(c, st[ok], en[ok]))
    if not s_stats:
        raise ValueError("no signal region found in the genome (chromosome names?)")
    cat = lambda x, d: np.concatenate(x) if x else np.zeros(0, d)
    c_ch, c_st, c_en = cat(c_ch, np.int32), cat(c_st, np.int64), cat(c_en, np.int64)
    cg = np.stack([cat(c_gc, float), cat(c_cg, float)], axis=1)
    sgv = np.array([[x[3], x[4]] for x in s_stats])
    if dinuc:
        cdi = np.concatenate(c_di) if c_di else np.zeros((0, 10))
        sdi = np.concatenate(s_di)
    scale = np.array([gc_bin, cpg_bin])
    cb = np.floor(cg / scale).astype(np.int64)
    bins = {}
    key = cb[:, 0] * 1000003 + cb[:, 1]
    o = np.argsort(key, kind="stable")
    ks, starts = np.unique(key[o], return_index=True)
    for kk, a, b in zip(ks, starts, np.append(starts[1:], len(o))):
        bins[int(kk)] = o[a:b].tolist()
    for v in bins.values():
        rng.shuffle(v)
    used = np.zeros(len(cg), bool)
    chosen, same_bin, unmatched = [], 0, 0
    for k in rng.permutation(len(s_stats)):
        b = np.floor(sgv[k] / scale).astype(np.int64)
        take = []
        if dinuc:                                       # nearest dinucleotide composition, neighbouring bins
            pool = [i for dx in (-1, 0, 1) for dy in (-1, 0, 1)
                    for i in bins.get(int((b[0] + dx) * 1000003 + b[1] + dy), []) if not used[i]]
            if pool:
                pool = np.array(pool)
                d = ((cdi[pool] - sdi[k]) ** 2).sum(axis=1)
                take = pool[np.argsort(d, kind="stable")[:per_region]].tolist()
            pool = []
        else:
            pool = bins.get(int(b[0] * 1000003 + b[1]), [])
        while pool and len(take) < per_region:
            i = pool.pop()
            if not used[i]:
                take.append(i)
        same_bin += len(take) == per_region
        if len(take) < per_region:                      # nearest unused candidates in GC/CpG space
            free = np.flatnonzero(~used)
            free = free[~np.isin(free, take)]
            if len(free):
                d = (((cdi[free] - sdi[k]) ** 2).sum(axis=1) if dinuc
                     else (((cg[free] - sgv[k]) / scale) ** 2).sum(axis=1))
                take += free[np.argsort(d)[:per_region - len(take)]].tolist()
        unmatched += per_region - len(take)
        used[take] = True
        chosen += take
    regs = {}
    chosen = np.array(chosen, np.int64)
    for j, ch in enumerate(names):
        sel = chosen[c_ch[chosen] == j]
        if len(sel):
            regs[ch] = (c_st[sel], c_en[sel])
    bgv = cg[chosen] if len(chosen) else np.zeros((0, 2))
    summary = {"signal_regions": len(s_stats), "background_windows": len(chosen),
               "signal_gc": float(sgv[:, 0].mean()), "background_gc": float(bgv[:, 0].mean()) if len(bgv) else None,
               "signal_cpg": float(sgv[:, 1].mean()), "background_cpg": float(bgv[:, 1].mean()) if len(bgv) else None,
               "matched_in_same_bin": same_bin, "unmatched_windows": unmatched, "candidates": len(cg),
               "match": match}
    if dinuc:
        summary["dinucleotide_max_abs_diff"] = float(np.abs(sdi.mean(axis=0) - cdi[chosen].mean(axis=0)).max()) \
            if len(chosen) else None
    return {"regions": regs, "summary": summary}
