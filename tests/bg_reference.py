"""Pure Python reference of the background builder (window composition and matching), same semantics as
src/bgmatch.c. Used by test_background.py:  gc_matched_background(..., _impl=(ref_stats, ref_match))."""
import gzip
import numpy as np

_CODE = np.full(256, 4, np.uint8)
for _i, _c in enumerate("ACGT"):
    _CODE[ord(_c)] = _i
_DI = np.full(17, -1, np.int64)
_k = 0
for _d in range(16):
    _rc = (3 - _d % 4) * 4 + (3 - _d // 4)
    if _DI[_d] < 0:
        _DI[_d] = _DI[_rc] = _k
        _k += 1


def _records(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield "".join(buf)
                name, buf = line, []
            else:
                buf.append(line.strip())
    if name is not None:
        yield "".join(buf)


def ref_stats(genome, wrec, wst, wen, dinuc):
    import tss_motif.background as B
    masked = B._lib_softmask_state()       # flag set by gc_matched_background around the genome pass
    n = len(wst)
    a = np.zeros(n, np.int64); g = np.zeros(n); p = np.zeros(n); di = np.zeros((n, 10)) if dinuc else None
    for ri, s in enumerate(_records(genome)):
        sel = np.flatnonzero(wrec == ri)
        if not len(sel):
            continue
        s = "".join("N" if ch.islower() else ch for ch in s) if masked else s.upper()
        c = _CODE[np.frombuffer(s.encode(), np.uint8)]
        for w in sel:
            x = c[wst[w]:wen[w]]
            aa = int((x < 4).sum()); gg = int(((x == 1) | (x == 2)).sum())
            y = c[wst[w]:max(wen[w] - 1, wst[w])]; z = c[wst[w] + 1:max(wen[w], wst[w] + 1)]
            pp = int(((y == 1) & (z == 2)).sum())
            a[w] = aa; g[w] = gg / max(aa, 1); p[w] = pp / max(aa, 1)
            if dinuc:
                ok = (y < 4) & (z < 4)
                cnt = np.bincount(_DI[y[ok].astype(np.int64) * 4 + z[ok]], minlength=10).astype(float)
                di[w] = cnt / max(cnt.sum(), 1)
    return a, g, p, di


def ref_match(dinuc, cdi, cg, sdi, sgv, order, bins, scale, per_region, pool_per_bin):
    keys, b0, b1, off, items = bins
    kidx = {int(k): j for j, k in enumerate(keys)}
    used = np.zeros(len(cg), bool); cur = np.zeros(len(keys), np.int64)
    rmax_b = (b0.min(), b0.max(), b1.min(), b1.max()) if len(keys) else (0, 0, 0, 0)

    def dist(i, k):
        if dinuc:
            d = 0.0
            for t in range(10):
                x = cdi[i, t] - sdi[k, t]; d += x * x
            return d
        x = (cg[i, 0] - sgv[k, 0]) / scale[0]; y = (cg[i, 1] - sgv[k, 1]) / scale[1]
        return x * x + y * y

    def pool_bin(j):
        a, e = off[j], off[j + 1]
        while a + cur[j] < e and used[items[a + cur[j]]]:
            cur[j] += 1
        return [int(i) for i in items[a + cur[j]:min(e, a + cur[j] + pool_per_bin)] if not used[i]]

    chosen, same, unmatched, widened = [], 0, 0, 0
    for k in order:
        kb0 = int(np.floor(sgv[k, 0] / scale[0])); kb1 = int(np.floor(sgv[k, 1] / scale[1]))
        got = 0
        if not dinuc:
            j = kidx.get(kb0 * 1000003 + kb1)
            if j is not None:
                a, e = off[j], off[j + 1]
                while a + cur[j] < e and got < per_region:
                    i = items[a + cur[j]]
                    if not used[i]:
                        used[i] = True; chosen.append(int(i)); got += 1
                    cur[j] += 1
        else:
            pool = []
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    j = kidx.get((kb0 + dx) * 1000003 + kb1 + dy)
                    if j is not None:
                        pool += pool_bin(j)
            for pos in sorted(range(len(pool)), key=lambda q: (dist(pool[q], k), q))[:per_region]:
                used[pool[pos]] = True; chosen.append(pool[pos]); got += 1
        if got == per_region:
            same += 1
            continue
        widened += 1
        rmax = max(kb0 - rmax_b[0], rmax_b[1] - kb0, kb1 - rmax_b[2], rmax_b[3] - kb1, 0)
        pool, need = [], per_region - got
        for r in range(2 if dinuc else 1, rmax + 1):
            for dx in range(-r, r + 1):
                for dy in range(-r, r + 1):
                    if abs(dx) != r and abs(dy) != r:
                        continue
                    j = kidx.get((kb0 + dx) * 1000003 + kb1 + dy)
                    if j is not None:
                        pool += pool_bin(j)
            if len(pool) >= need:
                break
        for pos in sorted(range(len(pool)), key=lambda q: (dist(pool[q], k), q))[:need]:
            used[pool[pos]] = True; chosen.append(pool[pos]); got += 1
        unmatched += per_region - got
    return np.array(chosen, np.int64), np.array([same, unmatched, widened], np.int64)
