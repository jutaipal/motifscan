"""Topographical prominence of k-mer local maxima.

A local maximum's prominence is its height above the highest col joining it to any higher maximum: the depth
you have to descend before you can climb something taller. A chance maximum on the flank of a real motif sits
just above such a col, however convincing it looks against a background model, while a motif with a source of
its own is separated from every higher peak by a deep col. The landscape supplies the comparison, so there is
no null to calibrate and no threshold on counts.

The landscape is the k-mer graph: a node is a k-mer at one gap configuration, edges join k-mers differing by
one substitution, and each gapped layer is joined to the layers of gap length one shorter and one longer, the
ungapped k-mers being the layer of gap length zero. Height is the background-corrected excess. Prominence is
exact: the graph is flooded from its highest node down, and each peak is closed at the height where it first
joins a component holding something taller.

A motif that is not itself a maximum of this graph is on the flank of one, and prominence is reported as zero:
autoseed decides maxima over a wider neighbourhood, so its maxima need not be maxima here.
"""
import ctypes

import numpy as np

from ._validate import one_of   # ADDED: argument checks

from . import _lib

ACGT = "ACGT"

_F64 = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
_I32 = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
_lib.tss_prominence.restype = ctypes.c_int
_lib.tss_prominence.argtypes = [_F64, ctypes.c_int, ctypes.c_int, ctypes.c_int, _I32, _I32, _F64,
                                ctypes.POINTER(ctypes.c_int64)]


def prominence_c(H, k, layer_adj):
    """the same flooding in C: prominence per node, NaN where the node is not a peak, and the summit

    The Python implementation below stays as the reference the tests compare against; this one carries the
    work, which is a flood over as many as a million nodes.
    """
    H = np.ascontiguousarray(H, dtype=np.float64)
    nlayer, nkmer = H.shape
    off = np.zeros(nlayer + 1, np.int32)
    flat = []
    for i, nbs in enumerate(layer_adj):
        flat.extend(int(x) for x in nbs)
        off[i + 1] = len(flat)
    adj = np.ascontiguousarray(flat or [0], dtype=np.int32)
    out = np.empty(H.size, np.float64)
    summit = ctypes.c_int64(-1)
    rc = _lib.tss_prominence(np.ascontiguousarray(H.reshape(-1)), nlayer, nkmer, k, adj, off, out,
                             ctypes.byref(summit))
    if rc != 0:
        raise MemoryError("prominence: could not allocate the flooding tables")
    return out, int(summit.value)


def encode(kmer):
    v = 0
    for c in kmer:
        v = v * 4 + ACGT.index(c)
    return v


def decode(v, k):
    s = []
    for _ in range(k):
        s.append(ACGT[v & 3]); v >>= 2
    return "".join(reversed(s))


def gap_block(seed):
    """(core, gap position, gap length) of a pattern with at most one gap block, else None

    The landscape has one gap block per layer, so a pattern with two of them has no node of its own. Keying it
    by the first gap and the total gap length would silently read a different configuration's cell, so such a
    pattern is reported as not scored instead.
    """
    blocks, start = [], None
    for i, c in enumerate(seed):
        if c == "n" and start is None:
            start = i
        elif c != "n" and start is not None:
            blocks.append((start, i)); start = None
    if start is not None:
        blocks.append((start, len(seed)))
    if len(blocks) > 1:
        return None
    if not blocks:
        return seed, 0, 0
    lo, hi = blocks[0]
    return seed[:lo] + seed[hi:], lo, hi - lo


def _neighbours(idx, k, nkmer, layer_adj):
    """one substitution away in the same layer, plus the same k-mer in the adjacent gap layers"""
    layer, kmer = divmod(idx, nkmer)
    out = []
    for p in range(k):
        shift = 2 * (k - 1 - p)
        cur = (kmer >> shift) & 3
        for b in range(4):
            if b != cur:
                out.append(layer * nkmer + ((kmer & ~(3 << shift)) | (b << shift)))
    for other in layer_adj[layer]:
        out.append(other * nkmer + kmer)
    return out


def prominence(H, k, layer_adj):
    """prominence of every local maximum, the peak each is subordinate to, the heights, and the summit

    Equal heights are ordered by index, which makes the landscape strictly ordered: a node on a plateau is
    then absorbed into the component of the plateau member that came first and is not a maximum of its own.
    Such a node never enters the returned mapping, so a node absent from it has prominence zero, not an
    undefined one - only the summit is genuinely unclosed.

    Flood the graph downwards with a union-find over the nodes already added. When a node joins two
    components, the one with the lower peak is closed and its prominence is that peak's height minus this
    node's height, which is the col between them.
    """
    nlayer, nkmer = H.shape
    h = np.ascontiguousarray(H).reshape(-1)
    n = h.size
    parent = np.full(n, -1, np.int64)
    peak = np.zeros(n, np.int64)
    prom, boss = {}, {}
    summit = None

    def find(x):
        r = x
        while parent[r] != r:
            r = parent[r]
        while parent[x] != r:
            parent[x], x = r, parent[x]
        return r

    for idx in np.argsort(-h, kind="stable"):                # ties break by index, giving a total order
        idx = int(idx)
        if summit is None:
            summit = idx
        nb = [v for v in _neighbours(idx, k, nkmer, layer_adj) if parent[v] != -1]
        parent[idx] = idx
        peak[idx] = idx
        if not nb:
            continue
        roots = {find(v) for v in nb}
        best = max(roots, key=lambda r: (h[peak[r]], -peak[r]))   # same total order as the flooding
        for r in roots:
            if r != best:
                prom[int(peak[r])] = float(h[peak[r]] - h[idx])
                boss[int(peak[r])] = int(peak[best])
            parent[r] = best
        parent[idx] = best
    return prom, boss, h, summit


def climb(idx, h, k, nkmer, layer_adj):
    """ascend to the local maximum this node belongs to"""
    cur = int(idx)
    while True:
        nb = _neighbours(cur, k, nkmer, layer_adj)
        best = max(nb, key=lambda v: (h[v], -v))
        if (h[best], -best) <= (h[cur], -cur):               # same tie-breaking as the flooding
            return cur
        cur = best


def _layers(seeds, k, max_gap):
    """(gap position, gap length) layers needed by these seeds, with their adjacency

    Each gapped layer needs its neighbours of gap length one shorter and one longer for the col between
    spacings to be visible, and gap length zero is the shared ungapped layer.
    """
    want = {(0, 0)}
    for s in seeds:
        b = gap_block(s)
        if b is None:
            continue
        core, p, g = b
        if g == 0 or len(core) != k:
            continue
        for d in (-1, 0, 1):
            if 0 < g + d <= max_gap:
                want.add((p, g + d))
    layers = sorted(want)
    index = {pg: i for i, pg in enumerate(layers)}
    adj = [[] for _ in layers]
    for (p, g), i in index.items():
        for nb in ((p, g - 1), (p, g + 1)):
            if nb in index:
                adj[i].append(index[nb])
        if g == 1 and (0, 0) in index:                     # a single gap step from the ungapped k-mers
            adj[i].append(index[(0, 0)])
            adj[index[(0, 0)]].append(i)
    return layers, index, adj


def motif_prominence(signal, background, seeds, k=8, max_gap=12, threads=None, non_acgt="split",
                     signal_regions=None, background_regions=None, exclude=None, background_exclude=None,
                     pad=0, summit=None):
    """prominence of each seed in the k-mer landscape of these two sequence sets

    Returns a dict from seed to prominence, with None for seeds whose informative width is not k, and zero
    for seeds that sit on the flank of a higher peak rather than being maxima of their own.
    """
    one_of(non_acgt, "non_acgt", ("split", "skip"))   # FIX: was passed on unchecked
    from . import count_kmers

    layers, index, adj = _layers(seeds, k, max_gap)
    nkmer = 1 << (2 * k)
    H = np.zeros((len(layers), nkmer))
    for i, (p, g) in enumerate(layers):
        s = count_kmers(signal, k, gap_position=p, gap_length=g, threads=threads, non_acgt=non_acgt,
                        regions=signal_regions, exclude=exclude, pad=pad, summit=summit)["counts"]
        b = count_kmers(background, k, gap_position=p, gap_length=g, threads=threads, non_acgt=non_acgt,
                        regions=background_regions, exclude=background_exclude, pad=pad)["counts"]
        s = np.asarray(s, float); b = np.asarray(b, float)
        H[i] = s - (s.sum() / max(b.sum(), 1.0)) * b
    pv, summit = prominence_c(H, k, adj)
    h = np.ascontiguousarray(H).reshape(-1)

    out = {}
    for seed in seeds:
        b = gap_block(seed)
        if b is None:                                       # more than one gap block: no node of its own
            out[seed] = None
            continue
        core, p, g = b
        key = (p, g) if g else (0, 0)
        if len(core) != k or key not in index:
            out[seed] = None
            continue
        node = index[key] * nkmer + encode(core)
        if node == summit:
            out[seed] = float(h[node])                      # the summit is the landscape's own peak
        else:
            v = pv[node]                                    # NaN means the node is not a peak at all
            out[seed] = 0.0 if not np.isfinite(v) else float(v)
    return out


def prominence_from_heights(heights, seeds, k, max_gap=12):
    """prominence of each seed from excess arrays already counted, as find_seeds(keep_heights=True) returns

    The seed search has counted every gap configuration already, so production use needs no second pass over
    the sequences: it costs only the flooding.
    """
    layers, index, adj = _layers(seeds, k, max_gap)
    nkmer = 1 << (2 * k)
    H = np.zeros((len(layers), nkmer))
    for i, (p, g) in enumerate(layers):
        a = heights.get((p, g))
        if a is None and g == 0:
            a = heights.get((0, 0))
        if a is not None:
            H[i] = a[:nkmer]
    pv, summit = prominence_c(H, k, adj)
    h = np.ascontiguousarray(H).reshape(-1)
    out = {}
    for seed in seeds:
        b = gap_block(seed)
        if b is None:                                       # more than one gap block: no node of its own
            out[seed] = None
            continue
        core, p, g = b
        key = (p, g) if g else (0, 0)
        if len(core) != k or key not in index:
            out[seed] = None
            continue
        node = index[key] * nkmer + encode(core)
        if node == summit:
            out[seed] = float(h[node])                      # the summit is the landscape's own peak
        else:
            v = pv[node]                                    # NaN means the node is not a peak at all
            out[seed] = 0.0 if not np.isfinite(v) else float(v)
    return out
