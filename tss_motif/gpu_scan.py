"""Optional PyTorch GPU (`conv1d`) backend for `scan_tss`, `scan_genome`, and `known_motifs`.

Torch is imported lazily only when `gpu` is enabled, keeping default `tss_motif` dependencies NumPy-only.
Scoring matches C `tss_motif_heatmap_v2.c`:
  - Normalize_pwm + Log_ratio_pwm: log10((f + 1e-4) / (1e-4 + 1 - f))
  - Reverse complement: w_rc[3 - b, w - 1 - j] = w_fwd[b, j]
  - Match threshold: float32 conv1d with score >= cutoff - 2e-6 (float32 ulp analog of C's 1e-9
    LOOKAHEAD_EPS, achieving >99.9999% hit parity with C double scoring at full GPU throughput).
  - Motifs are split into at most 2 width buckets (w <= 17 and w > 17) so a few wide dimeric motifs
    do not double conv1d FLOPs across narrower motifs, and batches are capped at ~128 MB VRAM.
"""
import gzip
import os
import re
import warnings

import numpy as np

_PSEUDOCOUNT = 0.0001
_F32_EPS = 2e-6
_TARGET_SCORE_BYTES = 128 * 1024 * 1024   # ~128 MB cap on intermediate [B, 2K, L] float32 score tensor
_MIN_FREE_VRAM_BYTES = 160 * 1024 * 1024  # require >= 160 MiB free VRAM before starting GPU scan
CPU_FALLBACK_MAX_MOTIF_BASES = 50_000_000_000  # 5e10 motif-bp (~30-60 s on 8 CPU cores)


def _conv1d_ieee_f32(xoh, w, torch):
    """Run F.conv1d with full IEEE float32 mantissa (disabling 10-bit TF32 truncation on Ampere+)."""
    prev = getattr(torch.backends.cudnn, "allow_tf32", False)
    if prev:
        torch.backends.cudnn.allow_tf32 = False
    try:
        return torch.nn.functional.conv1d(xoh, w)
    finally:
        if prev:
            torch.backends.cudnn.allow_tf32 = True

# Precomputed ASCII -> {0,1,2,3,4} lookup tables (4 = non-ACGT)
_LUT_NORMAL = np.full(256, 4, dtype=np.uint8)
for _b, _ch in enumerate(b"ACGT"):
    _LUT_NORMAL[_ch] = _b
    _LUT_NORMAL[_ch + 32] = _b

_LUT_SOFTMASK = np.full(256, 4, dtype=np.uint8)
for _b, _ch in enumerate(b"ACGT"):
    _LUT_SOFTMASK[_ch] = _b

_WS_DELETE = bytes(c for c in range(256) if chr(c).isspace())
_POS_RE = re.compile(r"pos_(\d+)[ \t]*$")

# Per-process cache of precomputed C log10-ratio database PWMs: {idx: (lr_f64, mn, mx)}
_DB_LR_CACHE = {}


def estimate_file_bases(path):
    """Fast O(1) upper-bound estimate of sequence bases from file size (without reading the file)."""
    try:
        p = os.fspath(path)
        sz = os.path.getsize(p)
        with open(p, "rb") as fh:
            is_gz = fh.read(2) == b"\x1f\x8b"
        return int(sz * 3.5) if is_gz else int(sz)
    except OSError:
        return 0


def estimate_motif_bases(paths, n_motifs, regions_bp=None):
    """Estimate total motif-bases (n_motifs * scanned_bases) for GPU fallback-vs-exit decisions."""
    if isinstance(paths, (str, bytes, os.PathLike)):
        paths = [paths]
    total_bp = 0
    for i, p in enumerate(paths):
        fbp = estimate_file_bases(p)
        rbp = regions_bp[i] if (regions_bp is not None and i < len(regions_bp)) else None
        if rbp is not None and rbp > 0:
            total_bp += min(fbp, int(rbp)) if fbp > 0 else int(rbp)
        else:
            total_bp += fbp
    return int(n_motifs) * int(total_bp)


def _probe_torch_device(torch, dev):
    """Non-fragile live smoke test for a torch device. Returns (ok: bool, reason: str)."""
    try:
        if dev.type == "cuda":
            if not torch.cuda.is_available():
                return False, "CUDA is not available"
            n_dev = torch.cuda.device_count()
            idx = 0 if dev.index is None else int(dev.index)
            if idx < 0 or idx >= n_dev:
                return False, "CUDA device index %d out of range (found %d)" % (idx, n_dev)
            try:
                free_b, _ = torch.cuda.mem_get_info(dev)
                if free_b < _MIN_FREE_VRAM_BYTES:
                    return False, "insufficient free CUDA VRAM (%.0f MiB free, need >= %.0f MiB)" % (
                        free_b / (1024 * 1024), _MIN_FREE_VRAM_BYTES / (1024 * 1024)
                    )
            except Exception:
                pass
        elif dev.type == "mps":
            if not (hasattr(torch.backends, "mps") and torch.backends.mps.is_available()):
                return False, "MPS is not available"
        # Tiny live conv1d smoke test catches driver/cuDNN/arch mismatches before real work starts
        with torch.no_grad():
            x = torch.zeros((1, 4, 8), dtype=torch.float32, device=dev)
            w = torch.zeros((2, 4, 4), dtype=torch.float32, device=dev)
            _ = _conv1d_ieee_f32(x, w, torch).sum().item()
        return True, ""
    except Exception as exc:
        return False, "%s: %s" % (type(exc).__name__, exc)


def _handle_gpu_unavailable(gpu, reason, est_motif_bases):
    """Decide between graceful C fallback (with warning) and clean exit when GPU is unavailable."""
    if gpu == "auto":
        return None
    if gpu is True:
        if est_motif_bases is not None and est_motif_bases <= CPU_FALLBACK_MAX_MOTIF_BASES:
            warnings.warn(
                "gpu=True: %s; falling back to C CPU scanner (estimated %.2g motif-bp is fast on CPU)"
                % (reason, float(est_motif_bases)),
                UserWarning,
                stacklevel=3,
            )
            return None
        msg = "gpu=True requested, but GPU is unavailable (%s)" % reason
        if est_motif_bases is not None:
            msg += (
                "; estimated workload (~%.2g motif-bp) would be very slow on CPU — "
                "pass gpu=False or gpu='auto' to run on CPU anyway" % float(est_motif_bases)
            )
        raise RuntimeError(msg)
    raise RuntimeError("GPU device %r is unavailable (%s)" % (gpu, reason))


def resolve_gpu_device(gpu, est_motif_bases=None):
    """Non-fragile GPU resolver -> torch.device or None (use C engine).

    gpu=False / None   -> None (C engine; torch is never imported)
    gpu=True           -> probes CUDA then MPS with a live conv1d smoke test and VRAM check; if
                          unavailable or unusable, falls back to C with a warning when the estimated
                          workload is modest (<= 5e10 motif-bp), or raises RuntimeError when the task
                          would be extremely slow on CPU
    gpu="auto"         -> same non-fragile probe; always falls back silently to C if no GPU works
    gpu=<device str>   -> explicit torch device (e.g. "cuda:0", "mps", "cpu"); strict smoke-tested check
    """
    if gpu is False or gpu is None:
        return None
    if not (gpu is True or isinstance(gpu, str)):
        raise ValueError(
            "gpu must be False, True, 'auto', or a torch device string (e.g. 'cuda:0', 'mps'), got %r" % (gpu,)
        )
    try:
        import torch
    except Exception as exc:
        reason = "PyTorch could not be imported (%s: %s)" % (type(exc).__name__, exc)
        return _handle_gpu_unavailable(gpu, reason, est_motif_bases)

    if gpu is True or gpu == "auto":
        reasons = []
        for cand in ("cuda", "mps"):
            ok, why = _probe_torch_device(torch, torch.device(cand))
            if ok:
                return torch.device(cand)
            reasons.append("%s: %s" % (cand, why))
        return _handle_gpu_unavailable(gpu, "; ".join(reasons), est_motif_bases)

    try:
        dev = torch.device(gpu)
    except Exception as exc:
        raise ValueError("invalid torch device %r: %s" % (gpu, exc)) from exc
    ok, why = _probe_torch_device(torch, dev)
    if not ok:
        raise RuntimeError("GPU device %r failed readiness check (%s)" % (gpu, why))
    return dev


def should_fallback_after_gpu_error(gpu, exc, est_motif_bases):
    """Handle mid-scan GPU runtime/OOM failures cleanly for gpu=True / gpu='auto'."""
    try:
        import torch
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    except Exception:
        pass
    reason = "GPU scan failed (%s: %s)" % (type(exc).__name__, exc)
    if gpu == "auto":
        warnings.warn("gpu='auto': %s; falling back to C CPU scanner" % reason, UserWarning, stacklevel=3)
        return True
    if gpu is True and est_motif_bases is not None and est_motif_bases <= CPU_FALLBACK_MAX_MOTIF_BASES:
        warnings.warn(
            "gpu=True: %s; falling back to C CPU scanner (estimated %.2g motif-bp is fast on CPU)"
            % (reason, float(est_motif_bases)),
            UserWarning,
            stacklevel=3,
        )
        return True
    return False


def _open_binary(path):
    """Open plain or gzipped file transparently (matching zlib gzopen in seqio.c)."""
    p = os.fspath(path)
    with open(p, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(p, "rb") if magic == b"\x1f\x8b" else open(p, "rb")


def _iter_fasta_strict(path):
    """Iterate FASTA records matching C fasta_next() used by tss_scan_tss."""
    with _open_binary(path) as fh:
        hdr = None
        chunks = []
        for raw in fh:
            if raw.startswith(b">"):
                if hdr is not None:
                    yield hdr, b"".join(chunks).translate(None, _WS_DELETE)
                hdr = raw[1:].rstrip(b"\r\n \t").decode("latin1")
                chunks = []
            elif hdr is not None:
                chunks.append(raw)
        if hdr is not None:
            yield hdr, b"".join(chunks).translate(None, _WS_DELETE)


def _iter_seqin(path):
    """Iterate FASTA or one-sequence-per-line records matching C seqin_next() used by tss_scan_genome."""
    with _open_binary(path) as fh:
        mode = 0
        lineno = 0
        hdr = None
        chunks = []
        for raw in fh:
            lineno += 1
            if mode == 0:
                stripped = raw.lstrip()
                if not stripped:
                    continue
                mode = 1 if stripped.startswith(b">") else 2
            if mode == 1:
                if raw.startswith(b">"):
                    if hdr is not None:
                        yield hdr, b"".join(chunks).translate(None, _WS_DELETE)
                    hdr = raw[1:].rstrip(b"\r\n \t").decode("latin1")
                    chunks = []
                elif hdr is not None:
                    chunks.append(raw)
            else:
                seq = raw.translate(None, _WS_DELETE)
                if seq:
                    yield "line%d" % lineno, seq
        if mode == 1 and hdr is not None:
            yield hdr, b"".join(chunks).translate(None, _WS_DELETE)


def _parse_pos(hdr):
    """Match C parse_pos(): integer after the last 'pos_' followed only by optional spaces/tabs."""
    idx = hdr.rfind("pos_")
    if idx < 0:
        return None
    m = _POS_RE.match("pos_" + hdr[idx + 4:])
    return int(m.group(1)) if m else None


def _matrix_to_lr(raw, k_int):
    w = raw.shape[1]
    if w < 1 or w > 32:
        raise RuntimeError("motif %d width %d outside 1..32" % (k_int, w))
    pos_only = np.where(raw > 0.0, raw, 0.0)
    col_tot = pos_only.sum(axis=0, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        frac = raw / col_tot
    frac = np.where(frac < 0.0, 0.0, frac)
    lr = np.log10((frac + _PSEUDOCOUNT) / (_PSEUDOCOUNT + 1.0 - frac))
    if not np.isfinite(lr).all():
        raise RuntimeError("non-finite log-ratio weight in motif %d" % k_int)
    return lr, float(lr.min(axis=0).sum()), float(lr.max(axis=0).sum())


def _build_c_pwms(sel, cut, iss):
    """Build exact C-matching log10-ratio PWMs, cutoffs, widths, and stats for selected motif indices.

    Calls _lib.tss_motif_db_matrix directly (avoiding O(K^2) motif_database() rebuilds) and caches
    immutable inlined database log-ratio matrices across calls.
    """
    from . import _NAMES, _REGISTERED, _WIDTHS
    from .bestmatch import _lib as _bm_lib

    nm = len(sel)
    n_db = len(_NAMES)
    mats_fwd = []
    widths = np.empty(nm, dtype=np.int32)
    mot = np.empty((nm, 3), dtype=np.float64)

    for i, k in enumerate(sel):
        k_int = int(k)
        if k_int < n_db:
            cached = _DB_LR_CACHE.get(k_int)
            if cached is None:
                w = int(_WIDTHS[k_int])
                buf = np.empty(4 * w, dtype=np.float64)
                _bm_lib.tss_motif_db_matrix(k_int, buf)
                cached = _matrix_to_lr(buf.reshape(4, w), k_int)
                _DB_LR_CACHE[k_int] = cached
            lr, mn, mx = cached
        else:
            raw = np.asarray(_REGISTERED[k_int - n_db][1], dtype=np.float64)
            lr, mn, mx = _matrix_to_lr(raw, k_int)
        widths[i] = lr.shape[1]
        cval = float(cut[i]) if int(iss[i]) else mn + float(cut[i]) * (mx - mn)
        mot[i, 0] = mn
        mot[i, 1] = mx
        mot[i, 2] = cval
        mats_fwd.append(lr)

    return mats_fwd, widths, mot


def _build_width_buckets(mats_fwd, widths, mot, device, torch):
    """Split motifs into 1 or 2 width buckets (w <= 17 and w > 17) so a handful of wide dimeric
    motifs (up to 31 bp) do not double conv1d FLOPs across ~98% narrower motifs."""
    nm = len(mats_fwd)
    w_max = int(widths.max()) if nm else 1
    if w_max > 17 and int((widths <= 17).sum()) >= 32 and int((widths > 17).sum()) > 0:
        groups = [np.flatnonzero(widths <= 17), np.flatnonzero(widths > 17)]
    else:
        groups = [np.arange(nm, dtype=np.int64)]

    buckets = []
    for g_idx in groups:
        g_w = widths[g_idx]
        bw_max = int(g_w.max())
        gn = len(g_idx)
        W_f32_np = np.zeros((gn * 2, 4, bw_max), dtype=np.float32)
        for j, mi in enumerate(g_idx):
            lr = mats_fwd[int(mi)]
            w = lr.shape[1]
            W_f32_np[2 * j, :, :w] = lr
            W_f32_np[2 * j + 1, :, :w] = lr[::-1, ::-1]
        cut_f64 = np.repeat(mot[g_idx, 2], 2)
        widths_2 = np.repeat(g_w, 2)
        ms_global = np.empty(gn * 2, dtype=np.int64)
        ms_global[0::2] = g_idx * 2
        ms_global[1::2] = g_idx * 2 + 1
        buckets.append({
            "W_f32": torch.from_numpy(W_f32_np).to(device=device),
            "cut_f32": torch.from_numpy((cut_f64 - _F32_EPS).astype(np.float32)).to(device=device)[None, :, None],
            "widths_2": widths_2,
            "w_max": bw_max,
            "ms_global": ms_global,
            "ms_global_t": torch.from_numpy(ms_global).to(device=device),
            "gn": gn,
        })
    return buckets, w_max


def _encode_onehot_gpu(seq_u8, device, torch):
    """Convert (B, L_pad) uint8 array with values in {0,1,2,3,4} to (B, 4, L_pad) float32 on `device`."""
    xb = torch.from_numpy(seq_u8).to(device=device, dtype=torch.long, non_blocking=True)
    return torch.nn.functional.one_hot(xb, 5)[..., :4].permute(0, 2, 1).to(dtype=torch.float32).contiguous()


def _pack_u8_batch(seqs, l_buf):
    """Pack a list of uint8 1D arrays into a (B, l_buf) array padded with sentinel 4."""
    B = len(seqs)
    lens = np.fromiter((len(s) for s in seqs), dtype=np.int32, count=B)
    lmin, lmax = int(lens.min()), int(lens.max())
    if lmin == lmax == l_buf:
        return np.stack(seqs, axis=0), lens
    out = np.full((B, l_buf), 4, dtype=np.uint8)
    if lmin == lmax:
        out[:, :lmin] = np.stack(seqs, axis=0)
    else:
        for i, s in enumerate(seqs):
            out[i, :len(s)] = s
    return out, lens


def _iter_genome_tiles(fasta, r_map, r_off, r_st, r_en, r_found, invert, lut, tile, tile_cap):
    """Stream FASTA/seq records and yield ACGT tile chunks matching C tss_scan_genome identically."""
    chroms = []
    stats = [0, 0, 0, 0, 0]   # nrec, nbases, nacgt, ntiles, nnoreg

    for hdr, seq_bytes in _iter_seqin(fasta):
        chrom = stats[0]
        stats[0] += 1
        key = (hdr.split() or [""])[0]
        chroms.append(key)
        slen = len(seq_bytes)
        stats[1] += slen
        if slen > 0xFFFFFFFF:
            raise RuntimeError("sequence %s exceeds 2^32 - 1 bases" % key)

        if r_map is None:
            intervals = [(0, slen)]
        else:
            ci = r_map.get(key, -1)
            if ci >= 0:
                r_found[ci] = 1
                b0, b1 = int(r_off[ci]), int(r_off[ci + 1])
                sts = r_st[b0:b1]
                ens = r_en[b0:b1]
                if invert:
                    intervals = []
                    prev = 0
                    for s0, e0 in zip(sts, ens):
                        lo = max(0, min(slen, prev))
                        hi = max(lo, min(slen, int(s0)))
                        if hi > lo:
                            intervals.append((lo, hi))
                        prev = max(prev, int(e0))
                    if prev < slen:
                        intervals.append((max(0, prev), slen))
                else:
                    intervals = []
                    for s0, e0 in zip(sts, ens):
                        lo = max(0, min(slen, int(s0)))
                        hi = max(lo, min(slen, int(e0)))
                        if hi > lo:
                            intervals.append((lo, hi))
            elif invert:
                intervals = [(0, slen)]
            else:
                stats[4] += 1
                continue

        if not intervals:
            continue
        encoded_full = lut[np.frombuffer(seq_bytes, dtype=np.uint8)]
        for lo, hi in intervals:
            sub = encoded_full[lo:hi]
            if int(sub.max()) < 4:
                run_len = len(sub)
                stats[2] += run_len
                if run_len <= tile:
                    stats[3] += 1
                    yield chrom, lo, sub, run_len
                else:
                    for off in range(0, run_len, tile):
                        span = min(run_len - off, tile_cap)
                        own = min(run_len - off, tile)
                        stats[3] += 1
                        yield chrom, lo + off, sub[off:off + span], own
                continue

            valid = sub < 4
            if not valid.any():
                continue
            padded = np.empty(len(valid) + 2, dtype=np.bool_)
            padded[0] = False
            padded[1:-1] = valid
            padded[-1] = False
            diffs = np.flatnonzero(padded[1:] != padded[:-1])
            for a, b in zip(diffs[0::2], diffs[1::2]):
                run_len = int(b - a)
                stats[2] += run_len
                run_arr = sub[a:b]
                abs_a = lo + int(a)
                for off in range(0, run_len, tile):
                    span = min(run_len - off, tile_cap)
                    own = min(run_len - off, tile)
                    stats[3] += 1
                    yield chrom, abs_a + off, run_arr[off:off + span], own

    yield None, chroms, stats, None


def _setup_regions(regions, exclude, pad, summit):
    from . import _prepare_regions
    rargs, rinfo, rnames, rkeep = _prepare_regions(regions, exclude, pad, summit)
    if rnames is not None:
        r_off, r_st, r_en, r_found = rkeep
        invert = int(rargs[6])
        r_map = {nm: idx for idx, nm in enumerate(rnames)}
    else:
        r_off = r_st = r_en = r_found = None
        invert = 0
        r_map = None
    return rinfo, rnames, rkeep, r_map, r_off, r_st, r_en, r_found, invert


def scan_genome_gpu(fasta, sel, cut, iss, tile, sort, regions, exclude, pad, summit, device, counts_only=False):
    """GPU backend for `tss_motif.scan_genome` (and fast on-GPU counts-only mode for `known_motifs`)."""
    import torch
    from . import (
        GENOME_HIT_DTYPE,
        _motif_table,
        _region_summary,
        get_soft_mask,
    )

    rinfo, rnames, rkeep, r_map, r_off, r_st, r_en, r_found, invert = _setup_regions(
        regions, exclude, pad, summit
    )
    mats_fwd, widths, mot = _build_c_pwms(sel, cut, iss)
    nm = len(sel)
    buckets, w_max = _build_width_buckets(mats_fwd, widths, mot, device, torch)
    tile_cap = tile + w_max - 1
    lut = _LUT_SOFTMASK if get_soft_mask() else _LUT_NORMAL

    batch_seqs = []
    batch_owns = []
    batch_meta = []
    batch_max_own = 0

    if counts_only:
        motif_counts_gpu = torch.zeros(nm * 2, dtype=torch.int64, device=device)
    else:
        hit_chrom = []
        hit_start = []
        hit_motif = []
        hit_strand = []
        hit_score = []

    def _flush():
        nonlocal batch_max_own
        if not batch_seqs:
            return
        owns = np.asarray(batch_owns, dtype=np.int32)
        max_own = int(owns.max())
        if max_own <= 0:
            batch_seqs.clear(); batch_owns.clear(); batch_meta.clear(); batch_max_own = 0
            return
        max_span = max(len(s) for s in batch_seqs)
        l_buf = max(max_span, max_own) + w_max - 1
        seq_u8, spans = _pack_u8_batch(batch_seqs, l_buf)
        meta_arr = None if counts_only else np.asarray(batch_meta, dtype=np.int64)

        with torch.no_grad():
            xoh_full = _encode_onehot_gpu(seq_u8[:, :max_own + w_max - 1], device, torch)
            uniform_batch = (int(spans.min()) == int(spans.max())) and (int(owns.min()) == max_own)
            pos_t = torch.arange(max_own, dtype=torch.int32, device=device)

            for bk in buckets:
                bw_max = bk["w_max"]
                xoh = xoh_full[:, :, :max_own + bw_max - 1]
                scores = _conv1d_ieee_f32(xoh, bk["W_f32"], torch)
                hit_t = scores >= bk["cut_f32"]

                if uniform_batch:
                    lim_1 = np.minimum(max_own, np.maximum(0, int(spans[0]) - bk["widths_2"] + 1))
                    valid_2d = pos_t[None, :] < torch.from_numpy(lim_1).to(device=device, non_blocking=True)[:, None]
                else:
                    lim = np.minimum(owns[:, None], np.maximum(0, spans[:, None] - bk["widths_2"][None, :] + 1))
                    valid_3d = pos_t[None, None, :] < torch.from_numpy(lim).to(device=device, non_blocking=True)[:, :, None]

                if counts_only:
                    if uniform_batch:
                        pos_cnt = hit_t.sum(dim=0, dtype=torch.int32)
                        pos_cnt.mul_(valid_2d)
                        cnt_b = pos_cnt.sum(dim=1, dtype=torch.int64)
                    else:
                        hit_t &= valid_3d
                        cnt_b = hit_t.sum(dim=(0, 2), dtype=torch.int64)
                    motif_counts_gpu.index_add_(0, bk["ms_global_t"], cnt_b)
                else:
                    hit_t &= valid_2d[None, :, :] if uniform_batch else valid_3d
                    sb, sms, sp = hit_t.nonzero(as_tuple=True)
                    if sb.numel():
                        s_sc = scores[sb, sms, sp].cpu().numpy()
                        sb_np = sb.cpu().numpy()
                        gms_np = bk["ms_global"][sms.cpu().numpy()]
                        sp_np = sp.cpu().numpy()
                        hit_chrom.append(meta_arr[sb_np, 0].astype(np.uint32))
                        hit_start.append((meta_arr[sb_np, 1] + sp_np).astype(np.uint32))
                        hit_motif.append((gms_np >> 1).astype(np.uint16))
                        hit_strand.append((gms_np & 1).astype(np.uint8))
                        hit_score.append(s_sc)

        batch_seqs.clear()
        batch_owns.clear()
        batch_meta.clear()
        batch_max_own = 0

    chroms = []
    stats = [0, 0, 0, 0, 0]
    max_bucket_filters = max(bk["gn"] * 2 for bk in buckets) if buckets else 2
    for item in _iter_genome_tiles(fasta, r_map, r_off, r_st, r_en, r_found, invert, lut, tile, tile_cap):
        if item[0] is None:
            chroms, stats = item[1], item[2]
            break
        chrom, abs_pos, sub_arr, own = item
        batch_seqs.append(sub_arr)
        batch_owns.append(own)
        batch_meta.append((chrom, abs_pos))
        if own > batch_max_own:
            batch_max_own = own
        if len(batch_seqs) * max_bucket_filters * max(batch_max_own, 1) * 4 >= _TARGET_SCORE_BYTES or len(batch_seqs) >= 4096:
            _flush()
    _flush()

    nrec, nbases, nacgt, ntiles, nnoreg = stats
    summary = {
        "records": int(nrec),
        "bases": int(nbases),
        "acgt_bases_scanned": int(nacgt),
        "tiles": int(ntiles),
        "tile": int(tile),
        "device": str(device),
    }
    summary.update(_region_summary(rinfo, rnames, rkeep, nnoreg))

    if counts_only:
        tot_2k = motif_counts_gpu.cpu().numpy()
        counts = tot_2k[0::2] + tot_2k[1::2]
        summary["hits"] = int(counts.sum())
        return {"counts": counts, "chroms": chroms, "motifs": _motif_table(sel, mot), "summary": summary}

    if hit_chrom:
        tot = sum(len(x) for x in hit_chrom)
        out = np.empty(tot, dtype=GENOME_HIT_DTYPE)
        out["chrom"] = np.concatenate(hit_chrom)
        out["start"] = np.concatenate(hit_start)
        out["motif"] = np.concatenate(hit_motif)
        out["strand"] = np.concatenate(hit_strand)
        out["score"] = np.concatenate(hit_score)
        if sort:
            out = out[np.lexsort((out["strand"], out["motif"], out["start"], out["chrom"]))]
    else:
        out = np.empty(0, dtype=GENOME_HIT_DTYPE)
    summary["hits"] = int(len(out))
    return {"hits": out, "chroms": chroms, "motifs": _motif_table(sel, mot), "summary": summary}


def scan_tss_gpu(fasta, posbase, force_pos, sel, cut, iss, window, hits, device):
    """GPU backend for `tss_motif.scan_tss` with on-GPU positional accumulation."""
    import torch
    from . import (
        HIT_DTYPE,
        MAX_READ_LEN,
        MAX_WIDTH,
        REL_N,
        REL_OFF,
        _motif_table,
        _rel_label,
        get_soft_mask,
    )

    mats_fwd, widths, mot = _build_c_pwms(sel, cut, iss)
    nm = len(sel)
    buckets, w_max = _build_width_buckets(mats_fwd, widths, mot, device, torch)
    used_widths = np.unique(widths)
    for bk in buckets:
        co = (bk["widths_2"] - 1) // 2
        bk["co"] = co
        bk["co_t"] = torch.from_numpy(co.astype(np.int64)).to(device=device)

    lut = _LUT_SOFTMASK if get_soft_mask() else _LUT_NORMAL

    n_total = n_kept = n_empty = n_nopos = n_long = n_tss = n_badbase = 0
    potdiff = np.zeros((MAX_WIDTH + 1, REL_N + 1), dtype=np.int64)
    raw_gpu = torch.zeros((nm * 2, REL_N), dtype=torch.int64, device=device)
    raw_cpu = np.zeros(nm * 2 * REL_N, dtype=np.int64)
    fixed_t0 = None if (hits or force_pos < 0) else (force_pos - posbase)
    if fixed_t0 is not None:
        for bk in buckets:
            bk["pos_acc"] = None

    hit_chunks = []
    read_rids = []
    read_names = []
    read_lens = []
    read_tss0 = []

    batch_seqs = []
    batch_lens = []
    batch_tss0 = []
    batch_rids = []
    batch_max_len = 0

    def _flush_tss():
        nonlocal batch_max_len
        if not batch_seqs:
            return
        lens_arr = np.asarray(batch_lens, dtype=np.int32)
        tss0_arr = np.asarray(batch_tss0, dtype=np.int32)
        rids_arr = np.asarray(batch_rids, dtype=np.uint32)

        for w in used_widths:
            w_int = int(w)
            ok = lens_arr >= w_int
            if not ok.any():
                continue
            co = (w_int - 1) // 2
            lo = co - tss0_arr[ok] + REL_OFF
            hi = (lens_arr[ok] - w_int + co) - tss0_arr[ok] + REL_OFF + 1
            potdiff[w_int] += np.bincount(lo, minlength=REL_N + 1)
            potdiff[w_int] -= np.bincount(hi, minlength=REL_N + 1)

        max_l = int(lens_arr.max())
        l_buf = max_l + w_max - 1
        seq_u8, _ = _pack_u8_batch(batch_seqs, l_buf)

        with torch.no_grad():
            xoh_full = _encode_onehot_gpu(seq_u8[:, :max_l + w_max - 1], device, torch)
            uniform_len = int(lens_arr.min()) == max_l
            pos_t = torch.arange(max_l, dtype=torch.int32, device=device)
            t0_min, t0_max = int(tss0_arr.min()), int(tss0_arr.max())
            tss0_t = None if (hits or t0_min == t0_max) else torch.from_numpy(tss0_arr.astype(np.int64)).to(device=device, non_blocking=True)

            for bk in buckets:
                bw_max = bk["w_max"]
                xoh = xoh_full[:, :, :max_l + bw_max - 1]
                scores = _conv1d_ieee_f32(xoh, bk["W_f32"], torch)
                hit_t = scores >= bk["cut_f32"]

                if uniform_len:
                    lim_1 = np.maximum(0, max_l - bk["widths_2"] + 1)
                    valid_2d = pos_t[None, :] < torch.from_numpy(lim_1).to(device=device, non_blocking=True)[:, None]
                else:
                    lim = np.maximum(0, lens_arr[:, None] - bk["widths_2"][None, :] + 1)
                    valid_3d = pos_t[None, None, :] < torch.from_numpy(lim).to(device=device, non_blocking=True)[:, :, None]

                if not hits:
                    if fixed_t0 is not None:
                        if uniform_len:
                            pos_cnt = hit_t.sum(dim=0, dtype=torch.int32)
                            pos_cnt.mul_(valid_2d)
                        else:
                            hit_t &= valid_3d
                            pos_cnt = hit_t.sum(dim=0, dtype=torch.int32)
                        acc = bk["pos_acc"]
                        if acc is None:
                            bk["pos_acc"] = pos_cnt.to(dtype=torch.int64)
                        elif max_l <= acc.shape[1]:
                            acc[:, :max_l].add_(pos_cnt)
                        else:
                            new_acc = pos_cnt.to(dtype=torch.int64)
                            new_acc[:, :acc.shape[1]].add_(acc)
                            bk["pos_acc"] = new_acc
                    elif t0_min == t0_max:
                        if uniform_len:
                            pos_cnt = hit_t.sum(dim=0, dtype=torch.int32)
                            pos_cnt.mul_(valid_2d)
                        else:
                            hit_t &= valid_3d
                            pos_cnt = hit_t.sum(dim=0, dtype=torch.int32)
                        dest = (
                            torch.arange(max_l, dtype=torch.int64, device=device)[None, :]
                            + bk["co_t"][:, None]
                            + (REL_OFF - t0_min)
                        )
                        flat_dest = bk["ms_global_t"][:, None] * REL_N + dest
                        raw_gpu.view(-1).scatter_add_(0, flat_dest.reshape(-1), pos_cnt.to(torch.int64).reshape(-1))
                    else:
                        hit_t &= valid_2d[None, :, :] if uniform_len else valid_3d
                        sb, sms, sp = hit_t.nonzero(as_tuple=True)
                        if sb.numel():
                            gms_t = bk["ms_global_t"][sms]
                            rel_idx = sp + bk["co_t"][sms] - tss0_t[sb] + REL_OFF
                            flat_idx = gms_t * REL_N + rel_idx
                            raw_gpu.view(-1).scatter_add_(0, flat_idx, torch.ones_like(flat_idx))
                else:
                    hit_t &= valid_2d[None, :, :] if uniform_len else valid_3d
                    sb, sms, sp = hit_t.nonzero(as_tuple=True)
                    if sb.numel():
                        s_sc = scores[sb, sms, sp].cpu().numpy()
                        sb_np = sb.cpu().numpy()
                        sms_np = sms.cpu().numpy()
                        gms_np = bk["ms_global"][sms_np]
                        sp_np = sp.cpu().numpy()
                        rel0 = sp_np + bk["co"][sms_np] - tss0_arr[sb_np]
                        flat = gms_np * REL_N + (rel0 + REL_OFF)
                        raw_cpu[:] += np.bincount(flat, minlength=nm * 2 * REL_N)
                        chunk = np.empty(len(sb_np), dtype=HIT_DTYPE)
                        chunk["rid"] = rids_arr[sb_np]
                        chunk["ms"] = gms_np.astype(np.uint16)
                        chunk["pos"] = _rel_label(rel0).astype(np.int16)
                        chunk["score"] = s_sc
                        hit_chunks.append(chunk)

        batch_seqs.clear()
        batch_lens.clear()
        batch_tss0.clear()
        batch_rids.clear()
        batch_max_len = 0

    max_bucket_filters = max(bk["gn"] * 2 for bk in buckets) if buckets else 2
    for hdr, seq_bytes in _iter_fasta_strict(fasta):
        n_total += 1
        slen = len(seq_bytes)
        if slen == 0:
            n_empty += 1
            continue
        if force_pos >= 0:
            pos = force_pos
        else:
            pos = _parse_pos(hdr)
            if pos is None:
                n_nopos += 1
                continue
        if slen > MAX_READ_LEN:
            n_long += 1
            continue
        t0 = pos - posbase
        if t0 < 0 or t0 >= slen:
            n_tss += 1
            continue
        enc = lut[np.frombuffer(seq_bytes, dtype=np.uint8)]
        if int(enc.max()) >= 4:
            n_badbase += 1
            continue

        rid = n_kept
        n_kept += 1
        if hits:
            read_rids.append(rid)
            read_names.append(hdr)
            read_lens.append(slen)
            read_tss0.append(t0)

        batch_seqs.append(enc)
        batch_lens.append(slen)
        batch_tss0.append(t0)
        batch_rids.append(rid)
        if slen > batch_max_len:
            batch_max_len = slen
        if len(batch_seqs) * max_bucket_filters * max(batch_max_len, 1) * 4 >= _TARGET_SCORE_BYTES or len(batch_seqs) >= 4096:
            _flush_tss()
    _flush_tss()

    pot_w = np.cumsum(potdiff[:, :REL_N], axis=1)
    anypot = (pot_w[used_widths] > 0).any(axis=0)
    if not anypot.any():
        raise RuntimeError("No usable reads/positions")
    cmin, cmax = int(np.argmax(anypot)), int(REL_N - 1 - np.argmax(anypot[::-1]))
    if window is not None:
        cmin, cmax = max(cmin, -int(window) + REL_OFF), min(cmax, int(window) - 1 + REL_OFF)
        if cmin > cmax:
            raise RuntimeError("Window contains no positions")

    raw_all = raw_gpu.cpu().numpy().astype(np.uint64) + raw_cpu.reshape(nm * 2, REL_N).astype(np.uint64)
    if fixed_t0 is not None:
        for bk in buckets:
            acc = bk["pos_acc"]
            if acc is None:
                continue
            acc_np = acc.cpu().numpy().astype(np.uint64)
            ml = acc_np.shape[1]
            for j in range(acc_np.shape[0]):
                gms = int(bk["ms_global"][j])
                off = int(bk["co"][j]) + REL_OFF - fixed_t0
                raw_all[gms, off:off + ml] += acc_np[j]
    raw_3d = raw_all.reshape(nm, 2, REL_N)
    raw = raw_3d[:, :, cmin:cmax + 1].copy()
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

    table = _motif_table(sel, mot)
    table["hits_plus"] = raw[:, 0, :].sum(axis=1)
    table["hits_minus"] = raw[:, 1, :].sum(axis=1)
    summary = {
        "reads_total": int(n_total),
        "reads_kept": int(n_kept),
        "skipped_empty": int(n_empty),
        "skipped_no_pos": int(n_nopos),
        "skipped_too_long": int(n_long),
        "skipped_tss_outside_read": int(n_tss),
        "skipped_non_ACGT": int(n_badbase),
        "first_position": int(_rel_label(cmin - REL_OFF)),
        "last_position": int(_rel_label(cmax - REL_OFF)),
        "motifs": int(nm),
        "total_mean_site": total_mean,
        "posbase": int(posbase),
        "window": window,
        "forced_pos": None if force_pos < 0 else int(force_pos),
        "device": str(device),
    }
    res = {
        "positions": _rel_label(np.arange(cmin, cmax + 1) - REL_OFF),
        "rows": [n + s for n in table["name"] for s in ("_+", "_-")],
        "raw": raw, "potential": potential, "site": site, "row": row, "total": total,
        "motifs": table, "summary": summary,
    }
    if hits:
        res["hits"] = np.concatenate(hit_chunks) if hit_chunks else np.empty(0, dtype=HIT_DTYPE)
        res["reads"] = {
            "rid": np.array(read_rids, dtype=np.int64),
            "name": read_names,
            "length": np.array(read_lens, dtype=np.int64),
            "tss0": np.array(read_tss0, dtype=np.int64),
        }
    return res
