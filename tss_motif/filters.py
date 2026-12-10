"""Motifs as convolution filters, for sequence models (numpy only, so any framework). The companion package
motifteach (https://github.com/jutaipal/motifteach) uses these to initialise a first layer and to teach a
network the motifs it should be using; nothing here needs it."""
import numpy as np

__all__ = ["log_odds", "pwm_filters", "max_scores"]


def log_odds(matrix, background=(.25, .25, .25, .25), pseudocount=.001, base=2.):
    """4 x L counts or frequencies (rows A C G T) -> 4 x L log-odds against `background`, columns normalised
    first. Counts straight from autoseed (`motif["counts"]`) are fine."""
    a = np.asarray(matrix, float)
    if a.ndim != 2 or a.shape[0] != 4:
        raise ValueError("expected a 4 x L matrix (rows A C G T), got %s" % (a.shape,))
    s = a.sum(0, keepdims=True)
    f = np.divide(a, s, out=np.full_like(a, .25), where=s > 0)
    bg = np.asarray(background, float).reshape(4, 1)
    return np.log(np.clip(f, pseudocount, None) / bg) / np.log(base)


def pwm_filters(motifs, width=None, strands=2, scale=1., background=(.25, .25, .25, .25), pseudocount=.001,
                dtype=np.float32):
    """motifs: list of 4 x L matrices -> (n_filters, 4, width) log-odds, each motif centred and zero-padded
    (zero is neutral in log-odds space, so a padded filter scores like the motif alone), reverse complements
    appended when strands=2 (filter i + len(motifs) is the other strand of motif i). `width` defaults to the
    widest motif, wider motifs are centre-trimmed; `scale` multiplies the array (about 0.1 keeps a network's
    initial activations in the usual range)."""
    mats = [log_odds(m, background, pseudocount) for m in motifs]
    if not mats:
        raise ValueError("no motifs given")
    if strands not in (1, 2):
        raise ValueError("strands must be 1 or 2")
    W = int(width or max(m.shape[1] for m in mats))
    out = np.zeros((len(mats) * strands, 4, W), float)
    for i, m in enumerate(mats):
        if m.shape[1] > W:
            o = (m.shape[1] - W) // 2; m = m[:, o:o + W]
        o = (W - m.shape[1]) // 2
        out[i, :, o:o + m.shape[1]] = m
        if strands == 2:
            out[i + len(mats)] = out[i, ::-1, ::-1]
    return (out * float(scale)).astype(dtype)


def max_scores(filters):
    """highest score each filter can reach (its column maxima summed): the unit for a match threshold"""
    return np.asarray(filters, float).max(1).sum(1)
