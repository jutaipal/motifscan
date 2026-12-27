"""Tier motifs by whether they come back when the data is split in two.

The motifs and their matrices come from the whole dataset, which is where the counts are best. The two
halves only vote: a motif found in both of them is reported as gold, one found only in the whole run as
silver, and a shoulder candidate as bronze, since a shoulder is never a local maximum and has no
independent support at all.

Matching between runs is on the seed, not the matrix. Measured on halves of a 10k peak set, the column
statistic calls 5 of 11 identically-seeded pairs different - two halves differ systematically, not just by
sampling noise - so it recovers 32% of a half's motifs where the seed rule recovers 64%, and the pairs it
misses are plain (TCTCGCGA against TCTCGCGA, TTCCGGAA against TTCCnGGAA). The seed rule allows either
strand, a shift of up to two positions and one mismatch.
"""
import os
import tempfile

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def _rc(s):
    return s.translate(COMP)[::-1]


def same_motif(a, b, max_mismatch=1, max_shift=2, min_overlap=6):
    """do two seeds name the same motif, allowing either strand, a small shift and one mismatch

    Gap structure has to agree. A monomer and a spaced dimer of the same half site, TTCCGGAA and
    TTCCnGGAA, are different motifs, and so are two spacings of one dimer, GTCAnnTGAC and GTCAnnnTGAC, so
    the gap columns must line up with gap columns and the letters with letters. Only the letters may differ,
    by at most one.
    """
    for cand in (b, _rc(b)):
        if abs(len(a) - len(cand)) > max_shift:
            continue
        for off in range(-max_shift, max_shift + 1):
            pairs = [(i, i + off) for i in range(len(a)) if 0 <= i + off < len(cand)]
            if len(pairs) < min_overlap or len(pairs) < min(len(a), len(cand)) - 1:
                continue
            gaps_agree = all((a[i] == "n") == (cand[j] == "n") for i, j in pairs)
            if not gaps_agree:
                continue
            if sum(a[i] != cand[j] for i, j in pairs) <= max_mismatch:
                return True
    return False


def _split_regions(regions):
    """two halves of a region set, taking alternate entries so both keep the same composition"""
    if isinstance(regions, dict):
        a = {c: (v[0][0::2], v[1][0::2]) for c, v in regions.items()}
        b = {c: (v[0][1::2], v[1][1::2]) for c, v in regions.items()}
        return a, b
    lines = [l for l in open(regions) if l.strip() and not l.startswith("#")]
    out = []
    for part in (lines[0::2], lines[1::2]):
        fd, path = tempfile.mkstemp(suffix=os.path.basename(str(regions)))
        with os.fdopen(fd, "w") as f:
            f.writelines(part)
        out.append(path)
    return out[0], out[1]


def _split_sequences(path):
    """two halves of a sequence file, alternating records; fasta and bare sequence both work"""
    recs, cur = [], []
    for line in open(path):
        if line.startswith(">"):
            if cur:
                recs.append(cur)
            cur = [line]
        elif line.strip():
            if cur and cur[0].startswith(">"):
                cur.append(line)
            else:
                recs.append([line])
                cur = []
    if cur:
        recs.append(cur)
    out = []
    for part in (recs[0::2], recs[1::2]):
        fd, p = tempfile.mkstemp(suffix=os.path.basename(str(path)))
        with os.fdopen(fd, "w") as f:
            for r in part:
                f.writelines(r)
        out.append(p)
    return out[0], out[1]


def tier_by_halves(motifs, call):
    """tag each motif gold or silver by repeating the run on each half of the data

    `call` is the argument dictionary of the run that produced these motifs. The halves repeat it with the
    slow extras off and `fast` set, so they do not tier in turn.
    """
    from . import autoseed

    half = dict(call)
    half.update(fast=True, shoulder=False, prominence=False, best_match=False, svg=False)
    tmp = []
    if call.get("signal_regions") is not None:
        parts = _split_regions(call["signal_regions"])
        if isinstance(parts[0], str):
            tmp += list(parts)
        key = "signal_regions"
    else:
        parts = _split_sequences(call["signal"])
        tmp += list(parts)
        key = "signal"
    runs = []
    for part in parts:
        h = dict(half)
        h[key] = part
        sig, bkg = h.pop("signal"), h.pop("background")
        runs.append(autoseed(sig, bkg, **h))
    for p in tmp:
        try:
            os.unlink(p)
        except OSError:
            pass
    halves = [[m["refined_seed"] for m in r["motifs"]] for r in runs]
    for m in motifs:
        seen = sum(any(same_motif(m["refined_seed"], s) for s in h) for h in halves)
        htier = "gold" if seen == 2 else "silver"
        m["tier_halves"] = htier
        m["tier"] = "copper" if m.get("accepted_by") == "exact" else htier
    return motifs


def tiered_autoseed(signal, background, **kw):
    """autoseed on the whole data, with each motif tiered by whether both halves find it too

    Every motif carries `tier`: gold when both halves report it, silver when only the whole run does.
    Shoulder candidates carry bronze. Costs two further runs over half the data each.
    """
    from . import autoseed

    full = autoseed(signal, background, **kw)
    if all(m.get("tier_halves") for m in full["motifs"]):
        return full                                  # autoseed tiered it already unless fast was set
    half_kw = dict(kw)
    half_kw.update(shoulder=False, prominence=False, best_match=False, svg=False)
    tmp = []
    if kw.get("signal_regions") is not None:
        ra, rb = _split_regions(kw["signal_regions"])
        if isinstance(ra, str):
            tmp += [ra, rb]
        runs = []
        for r in (ra, rb):
            half_kw["signal_regions"] = r
            runs.append(autoseed(signal, background, **half_kw))
    else:
        sa, sb = _split_sequences(signal)
        tmp += [sa, sb]
        runs = [autoseed(s, background, **half_kw) for s in (sa, sb)]
    for p in tmp:
        try:
            os.unlink(p)
        except OSError:
            pass

    halves = [[m["refined_seed"] for m in r["motifs"]] for r in runs]
    for m in full["motifs"]:
        seen = sum(any(same_motif(m["refined_seed"], s) for s in half) for half in halves)
        htier = "gold" if seen == 2 else "silver"
        m["tier_halves"] = htier
        m["tier"] = "copper" if m.get("accepted_by") == "exact" else htier
    for blk in full.get("shoulders") or []:
        for h in blk["candidates"]:
            h["tier"] = "bronze"
    full["tiers"] = {t: sum(m["tier"] == t for m in full["motifs"]) for t in ("gold", "silver", "copper")}
    return full
