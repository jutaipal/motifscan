"""Best database match of a motif (bestmotif, J. Taipale 2026): scoring in C (src/bestmatch.c), report here.

best_motif(counts) scores a count matrix against the inlined motif database (1,959 HT-/CAP-SELEX and JASPAR
motifs plus 28 additional profiles) with bestmotif's similarity (cosine over all k-mers of the best log-ratio
k-mer scores, either strand), optionally with bestmotif -a (stringency alpha fitted per candidate), checks
for contamination by constant sequences (Widom 601, sequencing primers, user sequences) and aligns the query
to the best motif (bestmotif's Align_pwm) for an SVG like bestmotif's alignment SVG.
"""
import ctypes
import os
import numpy as np
from numpy.ctypeslib import ndpointer

from . import _lib, _threads

_f64 = ndpointer(np.float64, flags="C")
_i32 = ndpointer(np.int32, flags="C")
_lib.tss_best_match.restype = ctypes.c_int
_lib.tss_best_match.argtypes = [_f64, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, _i32,
                                ctypes.c_int, ctypes.c_int, ctypes.c_int, _f64, _f64, _i32]
_lib.tss_best_match_contam.restype = ctypes.c_int
_lib.tss_best_match_contam.argtypes = [_f64, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_char_p,
                                       ctypes.c_int, _f64, ctypes.c_int, ctypes.c_int]
_lib.tss_best_match_align.restype = ctypes.c_int
_lib.tss_best_match_align.argtypes = [_f64, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int),
                                      ctypes.POINTER(ctypes.c_int), _f64, _f64]
_lib.tss_best_match_alignscores.restype = ctypes.c_int
_lib.tss_best_match_alignscores.argtypes = [_f64, ctypes.c_int, _i32, ctypes.c_int, _f64]
_lib.tss_motif_db_count.restype = ctypes.c_int
_CLASSES = None                                 # ADDED: lazy {entry -> class} table
_lib.tss_motifs_total_count.argtypes = []
_lib.tss_motifs_total_count.restype = ctypes.c_int
_lib.tss_motif_db_name.restype = ctypes.c_char_p
_lib.tss_motif_db_name.argtypes = [ctypes.c_int]
_lib.tss_motif_db_width.restype = ctypes.c_int
_lib.tss_motif_db_width.argtypes = [ctypes.c_int]
_lib.tss_motif_db_matrix.argtypes = [ctypes.c_int, _f64]

# profiles of the package database that are not in bestmotif's database
_NOT_IN_BESTMOTIF = {
    "TSS_Initiator", "TSS_TCAGT_Ini", "TSS_Ini2", "TSS_tatabox", "BANP_Sahu2022", "MA2503.1_Banp", "MA1116.2_RBPJ",
    "MA0137.4_STAT1", "MA0144.3_STAT3", "MA1624.2_Stat5a", "MA0520.2_Stat6", "MA0517.2_STAT1_STAT2", "MA0107.1_RELA",
    "MA0101.1_REL", "MA0060.4_NFYA", "MA0108.3_TBP", "MA0113.4_NR3C1", "MA1106.2_HIF1A", "MA0150.3_Nfe2l2",
    "MA0147.4_MYC", "MA1573.2_Thap11", "MA0106.3_TP53", "MA0079.5_SP1", "MA0039.5_KLF4", "MA0090.4_TEAD1",
    "PSE_HAP1_52426_multinomial", "TCT_consensus_YYCTTTYY", "SpliceDonor_consensus_MAGGTRAGT"}
# bestmotif's built-in contamination sequences
CONTAMINANTS = [
    ("Widom601", "GGCCGCTCAATTGGTCGTAGACAGCTCTAGCACCGCTTAAACGCACGTACGCGCTGTCCCCCGCGTTTTAACCGCCAAGGGGATTACTCCCTAGTCTCCAGGCACGT"),
    ("ForwardPrimer", "CCCTACACGACGCTCTTCCGATCT"),
    ("ReversePrimer", "AGATCGGAAGAGCACACGTCTG")]
BESTMOTIF_VERSION = "spacek40 v0.200 DEC 19 2018"


def motif_classes():
    """ADDED: {entry name -> class name} for the inlined database. A class is a group of entries that the
    noise-aware column statistic cannot tell apart once a stringency difference is removed, matched over the
    informative extent of both motifs; the class is named after its representative, preferring a monomeric
    human entry. ETS paralogs (ELK1, ELK3, ERG, ETV1, ETV4, ETV5, GABPA) share a class; SPI1, GATA1 and CTCF
    are classes of their own. 1503 classes over 1987 entries."""
    global _CLASSES
    if _CLASSES is None:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "motif_classes.tsv")
        d = {}
        try:
            with open(path) as f:
                next(f, None)
                for line in f:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) == 2:
                        d[parts[0]] = parts[1]
        except OSError:
            d = {}
        _CLASSES = d
    return _CLASSES


def motif_class(name):
    """ADDED: the class a database entry belongs to, or the entry itself when it has none."""
    return motif_classes().get(name, name)


def motif_database():
    """[(name, width)] of the inlined motif database (index order)"""
    n = _lib.tss_motifs_total_count()          # ADDED: includes matrices added with register_motifs
    return [(_lib.tss_motif_db_name(i).decode(), _lib.tss_motif_db_width(i)) for i in range(n)]


def motif_db_matrix(name_or_index):
    """count matrix (4 x width, rows A C G T) of a database motif"""
    from ._validate import as_index
    db = motif_database()
    if isinstance(name_or_index, str):                      # FIX: a name stays a name
        i = [n for n, _ in db].index(name_or_index)
    else:                                                   # FIX: -1 used to return an all-zero matrix and a
        i = as_index(name_or_index, "index", len(db))       # NumPy int was looked up as a name
    out = np.zeros(4 * db[i][1])
    _lib.tss_motif_db_matrix(i, out)
    return out.reshape(4, db[i][1])


def _select(database):
    db = motif_database()
    ndb = _lib.tss_motif_db_count()                  # FIX: "all"/"bestmotif" mean the inlined database, not
    if database == "all":                            # matrices the user added with register_motifs
        return [i for i in range(ndb)]
    if database == "bestmotif":
        return [i for i, (n, _) in enumerate(db[:ndb]) if n not in _NOT_IN_BESTMOTIF]
    names = set(database)
    sel = [i for i, (n, _) in enumerate(db) if n in names]
    if len(sel) != len(names):
        raise ValueError("unknown database motif(s): %s" % sorted(names - {db[i][0] for i in sel}))
    return sel


def best_motif(counts, kmer=None, gapped=8, adjust=False, database="all", top=5, contamination=True,
               contaminants=None, align=True, threads=None, name="query", prefilter=50, prefilter_by="align",
               exact=False, fix_zero_columns=True):
    """Best database match of a count (or frequency) matrix, as bestmotif.

    gapped      n (default 8): gapped similarity (bestmotif `query gapped n`; n/2 + gap + n/2, all gaps)
    kmer        (k1, k2) with gapped=None: mean of the k1-mer and k2-mer cosine similarities (`query k1 k2`)
    prefilter   N (default 50): only the N best motifs by `prefilter_by` are scored with the requested mode;
                None = all motifs (gapped 8 against all 1,260 motifs: ~15 s per query on 2 threads)
    prefilter_by  "align" (default): bestmotif's Align_pwm score (best offset and strand, sum over query
                columns of max information content x (1 - Manhattan distance); 2 ms for the whole database);
                "kmer6": bestmotif similarity with 6-mers
    fix_zero_columns  columns without positive counts are set to 0.25 per base (bestmotif: nan, no match)
    exact       gapped mode with bestmotif's own loop (identical to the program, ~10-50x slower); default:
                half-k-mer window sums, same definition, differences in rounding only (~1e-16 relative)
    adjust      bestmotif -a: per candidate, the log-odds of one matrix are scaled by the alpha (0.1-10) that
                maximises the similarity
    database    "all" (1,987 profiles), "bestmotif" (the 1,959 collection and JASPAR motifs, without the 28
                extra profiles below), or list of names
    contamination  score 10-base windows of constant sequences (bestmotif's Widom 601 and primers, plus
                `contaminants` = list of ACGT strings) as bestmotif does
    align       align the query to the best motif (bestmotif Align_pwm) and draw the alignment SVG
    Returns dict: best, score, alpha / adjusted (with adjust), top [(name, score)], contamination, alignment
    (strand, offset, position_score), svg."""
    from ._validate import check_counts
    counts = check_counts(counts, "counts", allow_negative=True)   # ADDED: shape and finiteness before use
    q = np.array(counts, dtype=float)
    if q.ndim != 2 or q.shape[0] != 4 or not 1 <= q.shape[1] <= 128:
        raise ValueError("counts must be 4 x width (1..128)")
    if fix_zero_columns:                 # a column without positive counts would be 0/0 = nan (as bestmotif)
        q[:, np.where(q > 0, q, 0).sum(axis=0) <= 0] = 1.0
    q = np.ascontiguousarray(q)
    w = q.shape[1]
    if gapped is None and kmer is None:
        raise ValueError("give gapped or kmer")
    g = 0 if gapped is None else 1
    k1, k2 = (int(gapped), int(gapped)) if g else (int(kmer[0]), int(kmer[1]))
    if g and not 2 <= k2 <= 12:
        raise ValueError("gapped must be within 2..12")
    sel = np.array(_select(database), np.int32)
    nth = _threads(threads)
    if prefilter and len(sel) > int(prefilter):                 # rank all motifs, score the best N
        n0 = len(sel)
        s0 = np.zeros(n0); a0 = np.ones(n0); d0 = np.zeros(n0, np.int32)
        if prefilter_by == "align":
            rc0 = _lib.tss_best_match_alignscores(q.ravel().copy(), w, sel, n0, s0)
        elif prefilter_by == "kmer6":
            rc0 = _lib.tss_best_match(q.ravel().copy(), w, 0, 6, 6, 0, sel, n0, nth, 1, s0, a0, d0)
        else:
            raise ValueError('prefilter_by must be "align" or "kmer6"')
        if rc0:
            raise RuntimeError("best_motif prefilter failed")
        keep = sorted(range(n0), key=lambda i: (-s0[i] if s0[i] == s0[i] else np.inf, i))[:int(prefilter)]
        sel = np.ascontiguousarray(sel[sorted(keep)])              # database order kept (ties as bestmotif)
    n = len(sel)
    sc = np.zeros(n); al = np.ones(n); ad = np.zeros(n, np.int32)
    rc = _lib.tss_best_match(q.ravel().copy(), w, g, k1, k2, int(bool(adjust)), sel, n, nth, int(not exact),
                             sc, al, ad)
    if rc:
        raise RuntimeError("best_motif failed (%d)" % rc)
    db = motif_database()
    best_i, best_s = -1, -1.0                        # bestmotif: strictly greater -> first maximum
    for i in range(n):
        if sc[i] > best_s:
            best_i, best_s = i, sc[i]
    order = sorted(range(n), key=lambda i: (-sc[i] if sc[i] == sc[i] else np.inf, i))[:top]
    res = {"best": db[sel[best_i]][0] if best_i >= 0 else None, "score": float(best_s),
           "top": [(db[sel[i]][0], float(sc[i])) for i in order], "kmer": None if g else (k1, k2),
           "gapped": k2 if g else None, "scored": n}
    if adjust and best_i >= 0:
        res["alpha"] = float(al[best_i]); res["adjusted"] = {0: "none", 1: "pwm1", 2: "pwm2"}[int(ad[best_i])]
    if contamination:
        seqs = list(CONTAMINANTS) + [("UserSeq_%03d" % (i + 1), s.upper()) for i, s in enumerate(contaminants or [])]
        for nm, s in seqs:
            if not s or any(c not in "ACGT" for c in s):
                raise ValueError("contamination sequence %s must be ACGT" % nm)
        names = ["%s_pos%03d" % (nm, wi) for nm, s in seqs for wi in range(len(s) - 9)]
        cs = np.zeros(len(names))
        blob = b"".join(s.encode() + b"\0" for _, s in seqs)
        nw = _lib.tss_best_match_contam(q.ravel().copy(), w, g, k1, k2, blob, len(seqs), cs, len(cs), int(not exact))
        cs = cs[:nw]
        bi = int(np.argmax(cs)) if nw else -1
        above = [(names[i], float(cs[i])) for i in range(nw) if cs[i] >= best_s]
        res["contamination"] = {
            "best_window": names[bi] if bi >= 0 else None,
            "best_window_sequence": _window_seq(seqs, names[bi]) if bi >= 0 else None,
            "best_window_score": float(cs[bi]) if bi >= 0 else None,
            "windows_above_best_match": above,
            "warning": bool(above) or (bi >= 0 and cs[bi] >= 0.1 * best_s)}
    if align and best_i >= 0:
        res.update(_align(q, int(sel[best_i]), name))
    return res


def _window_seq(seqs, wname):
    nm, pos = wname.rsplit("_pos", 1)
    s = dict(seqs)[nm]
    return s[int(pos):int(pos) + 10]


def _align(q, idx, name):
    w = q.shape[1]
    st, pos = ctypes.c_int(), ctypes.c_int()
    ps = np.zeros(w); orient = np.zeros(4 * w)
    rc = _lib.tss_best_match_align(q.ravel().copy(), w, idx, ctypes.byref(st), ctypes.byref(pos), ps, orient)
    if rc:
        raise RuntimeError("alignment failed (%d)" % rc)
    dbn, dbw = motif_database()[idx]
    m = motif_db_matrix(idx)
    with np.errstate(invalid="ignore", divide="ignore"):
        dbf = m / np.where(m > 0, m, 0).sum(axis=0)
    dbf = np.where(dbf < 0, 0, dbf)
    return {"alignment": {"strand": "+" if st.value == 1 else "-", "query_offset": int(pos.value) - w,
                          "position_score": ps},
            "svg": alignment_svg(orient.reshape(4, w), int(pos.value), ("rc_" if st.value == -1 else "") + name,
                                 ps, dbf, w, dbn)}


def alignment_svg(query_freq, query_position, query_name, position_score, db_freq, db_position, db_name,
                  command="tss_motif.best_motif", version=BESTMOTIF_VERSION):
    """bestmotif's alignment SVG (Svg_logo_align2): oriented query (top) and database motif (bottom), aligned
    columns of the query (position score > 0.25) boxed. Returns the SVG text."""
    def svgsafe(s):
        s = list(s)
        for i in range(len(s) - 1, -1, -1):
            if s[i] == "-" and i + 1 < len(s) and s[i + 1] == "-":
                s[i] = "_"
        return "".join(s)
    colors = ["green", "blue", "orange", "red", "black", "lightgray", "white", "cornflowerblue", "none"]
    ver, cmd = svgsafe(version[:255]), svgsafe(command[:1023])
    out = ['<?xml version="1.0" standalone="no"?>\n<!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1.1//EN"\n'
           '"http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd">\n',
           "<!--%s : command %s -->\n" % (ver, cmd),
           '<svg width="2500" height="200" version="1.1" xmlns="http://www.w3.org/2000/svg">\n',
           "<title>%s %s</title>\n" % (ver, cmd)]
    top_position, rect_cutoff = 20, 0.25
    pwms = [(query_freq, query_position, query_name, position_score), (db_freq, db_position, db_name, None)]
    for current_pwm, (f, position, nm, ps) in enumerate(pwms):
        width = f.shape[1]
        out.append('<g id="group%i" transform="translate(%i,%i)">\n' % (current_pwm, position * 20, current_pwm * 95))
        for p in range(width):
            oidx = [0.0, 1.0, 2.0, 3.0]
            oval = [float(f[k, p]) for k in range(4)]
            for i in range(3):
                for j in range(i + 1, 4):
                    if oval[i] < oval[j]:
                        oval[i], oval[j] = oval[j], oval[i]
                        oidx[i], oidx[j] = oidx[j], oidx[i]
            font_pos = 0.0
            for k in range(4):
                if oval[k] <= 0.0:                   # as the program (nan is drawn)
                    continue
                out.append('<g><title>%.2f</title><text x="%i" y="%f" fill="%s" stroke="%s" font-size="30" '
                           'font-family="%s" transform="scale(1,%f)">%c</text></g>\n' % (
                               oval[k], p * 20, font_pos / (oval[k] * 4.5) + top_position - oval[0] * 0.9,
                               colors[int(oidx[k])], colors[int(oidx[k])], "Courier", oval[k] * 4.5,
                               "ACGT"[int(oidx[k])]))
                font_pos += oval[k] * 90.0
        out.append('<text x="%i" y="%i" fill="black" stroke="black" font-size="20" font-family="%s">%s</text>\n' % (
            width * 20 + 10, top_position + 30, "Courier", nm))
        sc = ps if ps is not None else np.zeros(width)
        start = -1
        rect = ('<rect x="%i" y="%i" width="%i" height="%i" style="fill:cornflowerblue;stroke:none;opacity:0.1"/>\n'
                '<rect x="%i" y="%i" width="%i" height="%i" style="fill:none;stroke:midnightblue;stroke-width:2;opacity:1"/>\n')
        p = 0
        while p < width:
            if sc[p] > rect_cutoff and start == -1:
                start = p
                p += 1
                continue
            if start != -1 and sc[p] < rect_cutoff:
                out.append(rect % (start * 20 - 1, top_position - 18, (p - start) * 20, 187,
                                   start * 20 - 1, top_position - 18, (p - start) * 20, 187))
                start = -1
            p += 1
        if start != -1:
            out.append(rect % (start * 20 - 1, top_position - 18, (width - start) * 20, 187,
                               start * 20 - 1, top_position - 18, (width - start) * 20, 187))
        out.append("</g>\n")
    out.append("</svg>\n")
    return "".join(out)
