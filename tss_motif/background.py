"""GC/CpG-matched genomic background regions (in memory).

gc_matched_background(genome, signal_regions) picks, for every signal region, `per_region` random genomic
windows of the same length with the same GC and CpG content (nearest available in GC/CpG space, without
replacement), not overlapping the signal regions or `exclude`. The result is a regions dict that is passed as
background_regions (with background=genome) to find_seeds, extend_seeds, build_motifs, autoseed. Compositional
excess (CpG islands, GC-rich promoters) then cancels, so k-mer excess reflects motifs.
"""
import gzip
import numpy as np

from . import read_regions, _merge

_CODE = np.full(256, 4, np.uint8)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i
    _CODE[ord(_c.lower())] = _i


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
                          candidates_per_mb=5000, min_acgt=0.8, gc_bin=0.025, cpg_bin=0.005, seed=0):
    """GC/CpG-matched background windows for signal regions on a genome.

    genome          FASTA (.gz ok); signal_regions BED/narrowPeak path(s) or regions dict (pad/summit as find_seeds)
    per_region      matched windows per signal region
    candidates_per_mb  random candidate windows per Mb of genome (lengths drawn from the signal regions)
    min_acgt        minimum ACGT fraction of a window (signal regions below it are not matched)
    gc_bin, cpg_bin matching resolution (GC fraction, CpG dinucleotides per base)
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
    rng = np.random.default_rng(seed)
    s_stats = []                                     # (chrom, st, en, gc, cg)
    c_ch, c_st, c_en, c_gc, c_cg, names = [], [], [], [], [], []
    for ch, s in _iter_fasta(genome):
        c = _CODE[np.frombuffer(s.encode(), np.uint8)]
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
    if not s_stats:
        raise ValueError("no signal region found in the genome (chromosome names?)")
    cat = lambda x, d: np.concatenate(x) if x else np.zeros(0, d)
    c_ch, c_st, c_en = cat(c_ch, np.int32), cat(c_st, np.int64), cat(c_en, np.int64)
    cg = np.stack([cat(c_gc, float), cat(c_cg, float)], axis=1)
    sgv = np.array([[x[3], x[4]] for x in s_stats])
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
        pool = bins.get(int(b[0] * 1000003 + b[1]), [])
        take = []
        while pool and len(take) < per_region:
            i = pool.pop()
            if not used[i]:
                take.append(i)
        same_bin += len(take) == per_region
        if len(take) < per_region:                      # nearest unused candidates in GC/CpG space
            free = np.flatnonzero(~used)
            free = free[~np.isin(free, take)]
            if len(free):
                d = (((cg[free] - sgv[k]) / scale) ** 2).sum(axis=1)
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
               "matched_in_same_bin": same_bin, "unmatched_windows": unmatched, "candidates": len(cg)}
    return {"regions": regs, "summary": summary}
