"""A self-contained HTML report of an autoseed result: families collapsible, logos inline, a sortable table.

    tm.write_results(result, "out/run")          # writes out/run_report.html among the rest
    open("out/run_report.html", "w").write(tm.html_report(result, title="K562 ATAC"))

One file, no dependencies and no network: the logos are the SVGs already in the result, inlined."""
import html as _html
import re

__all__ = ["html_report"]

_CSS = """
body{font:14px/1.45 -apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;margin:0;color:#111;background:#fff}
header{padding:18px 24px;border-bottom:1px solid #ddd}
h1{font-size:19px;margin:0 0 4px}
.sub{color:#666;font-size:13px}
main{padding:12px 24px 40px}
details{border:1px solid #e2e2e2;border-radius:6px;margin:10px 0;background:#fafafa}
details[open]{background:#fff}
summary{cursor:pointer;padding:9px 12px;font-weight:600;display:flex;gap:10px;align-items:baseline}
summary .n{color:#666;font-weight:400}
summary::-webkit-details-marker{color:#999}
.variant{display:flex;gap:14px;align-items:flex-start;padding:10px 12px;border-top:1px solid #eee}
.variant .lab{font:600 13px ui-monospace,Menlo,Consolas,monospace;min-width:34px;color:#111}
.variant.v .lab{color:#777}
.variant .meta{min-width:230px;font-size:13px}
.variant .seed{font:13px ui-monospace,Menlo,Consolas,monospace}
.variant .logo svg{height:84px;max-width:100%}
.variant .logo{flex:1;min-width:0}
.match{color:#444}
.nomatch{color:#999;font-style:italic}
table{border-collapse:collapse;width:100%;font-size:13px;margin-top:8px}
th,td{text-align:left;padding:5px 8px;border-bottom:1px solid #eee;white-space:nowrap}
th{cursor:pointer;background:#f6f6f6;position:sticky;top:0}
td.num,th.num{text-align:right}
tr:hover{background:#fcfcf7}
.tag{font-size:12px;color:#666;border:1px solid #ddd;border-radius:10px;padding:1px 7px}
.front{display:grid;grid-template-columns:repeat(auto-fill,minmax(250px,1fr));gap:10px;margin:14px 0 22px}
.card{display:block;border:1px solid #e2e2e2;border-radius:6px;padding:9px 10px;text-decoration:none;color:inherit;background:#fff}
.card:hover{border-color:#bbb;background:#fcfcf7}
.card .cl{font-size:13px;margin-bottom:4px}
.card .lg svg{height:66px;width:100%;display:block}
.card .sub{font:12px ui-monospace,Menlo,Consolas,monospace;color:#666;margin-top:2px}
"""

_JS = """
document.querySelectorAll('th').forEach(function(th,i){th.onclick=function(){
  var tb=th.closest('table').tBodies[0], rows=[].slice.call(tb.rows);
  var num=th.classList.contains('num'), dir=th.dataset.d==='1'?-1:1; th.dataset.d=dir===1?'1':'';
  rows.sort(function(a,b){var x=a.cells[i].innerText,y=b.cells[i].innerText;
    return dir*(num?(parseFloat(x)||0)-(parseFloat(y)||0):x.localeCompare(y));});
  rows.forEach(function(r){tb.appendChild(r);});};});
"""


_LIB = re.compile(r"\d+N|^HT-SELEX$|^Methyl|^ChIP|^CAP-SELEX$|^GHT-SELEX$|^SELEX$|^PBM$|^ID-\d+$",
                 re.I)                                           # library / assay tokens, not factor names
_TYPE = re.compile(r"^(monomeric|dimeric|composite|spacing|trimeric|tetrameric|unknown|ssDNA-binding)$",
                  re.I)                                          # motif type token in the 2026 database names
_MA = re.compile(r"^(MA|UN)\d+\.\d+$")                          # a JASPAR id: the factor follows it


def match_factors(name):
    """ADDED: the factor names in a database motif name. "POU1F1_FLI1_TCGAGC40NAAT_YYIII_..." is a heterodimer
    experiment and gives both POU1F1 and FLI1, so a family of ETS motifs is not labelled by the partner alone;
    "EHF_HT-SELEX_..." gives EHF, and "MA0060.4_NFYA" gives NFYA."""
    out = []
    for tok in str(name or "").split("_"):
        if not tok or _LIB.search(tok):
            break
        if _MA.match(tok) or _TYPE.match(tok):
            continue
        if len(tok) <= 12 and re.match(r"^[A-Za-z][A-Za-z0-9.\-]*$", tok):
            out.append(tok)
            if len(out) == 2:
                break
        else:
            break
    return out or ([str(name).split("_")[0]] if name else [])


def _logo(m):
    """the motif's SVG, given a viewBox so it scales inside a card instead of being clipped (svg_logo writes a
    fixed width and height and no viewBox)"""
    s = m.get("svg")
    if not s:
        return ""
    s = re.sub(r"<\?xml.*?\?>", "", s, flags=re.DOTALL)
    s = re.sub(r"<!DOCTYPE.*?>", "", s, flags=re.DOTALL)
    s = s.strip()
    mt = re.search(r"<svg([^>]*)>", s)
    if mt and "viewBox" not in mt.group(1):
        w = re.search(r'width="([\d.]+)"', mt.group(1))
        h = re.search(r'height="([\d.]+)"', mt.group(1))
        if w and h:
            head = re.sub(r'\s(width|height)="[\d.]+"', "", mt.group(1))
            s = s.replace(mt.group(0), '<svg%s viewBox="0 0 %s %s" preserveAspectRatio="xMinYMid meet">'
                          % (head, w.group(1), h.group(1)), 1)
    return s


def _fmt(v, nd=2):
    try:
        return ("%." + str(nd) + "f") % float(v)
    except (TypeError, ValueError):
        return ""


def html_report(result, title="autoseed", subtitle=None):
    """-> the HTML text of a report for an autoseed() result"""
    mots = list(result.get("motifs") or [])
    mots.sort(key=lambda m: (m.get("family", 0), m.get("variant", "a")))
    summ = result.get("summary") or {}
    fams = {}
    for m in mots:
        fams.setdefault(m.get("family", 0), []).append(m)
    matched = [m for m in mots if (m.get("best_match") or {}).get("score", 0) >= 0.3]
    sub = subtitle or "%d motifs in %d families, %d with a database match at 0.3 or better%s" % (
        len(mots), len(fams), len(matched),
        "; %d seeds rejected" % len(result.get("rejected") or []) if result.get("rejected") else "")
    o = ["<!DOCTYPE html>\n<html><head><meta charset='utf-8'>",
         "<meta name='viewport' content='width=device-width,initial-scale=1'>",
         "<title>%s</title><style>%s</style></head><body>" % (_html.escape(title), _CSS),
         "<header><h1>%s</h1><div class='sub'>%s</div></header><main>" % (_html.escape(title), _html.escape(sub))]
    def fam_label(members):
        """the family's name: the factors of its best match (both, for a dimer experiment), and the TF class
        the seeds predict, as a tag"""
        lead = members[0]
        bm = lead.get("best_match") or {}
        nm = bm.get("best") or ""
        fac = "/".join(match_factors(nm)) if nm else ""
        cls = [(m.get("tf") or {}).get("tf_name") for m in members]
        cls = [c for c in cls if c]
        top = max(set(cls), key=cls.count) if cls else ""
        if not nm or bm.get("no_match"):
            return "no database match", top
        return "%s %s" % (fac, _fmt(bm.get("score"), 2)), top

    front = []
    for f, members in fams.items():
        nmlab, cls = fam_label(members)
        front.append((f, members[0], nmlab, cls))
    o.append("<div class='front'>")
    for f, lead, nmlab, cls in front:
        o.append("<a class='card' href='#fam%d'><div class='cl'>%d &nbsp;<b>%s</b>%s</div>"
                 "<div class='lg'>%s</div><div class='sub'>%s</div></a>" % (
                     f, f, _html.escape(nmlab), (" <span class='tag'>%s</span>" % _html.escape(cls)) if cls else "",
                     _logo(lead), _html.escape(lead.get("refined_seed", ""))))
    o.append("</div>")
    for f, members in fams.items():
        lead = members[0]
        bm = lead.get("best_match") or {}
        nmlab, cls = fam_label(members)
        head = "Family %s" % f
        tag = nmlab + ((" \u00b7 %s" % cls) if cls else "")
        o.append("<details id='fam%d'%s><summary>%s <span class='n'>%s</span> <span class='tag'>%d %s</span></summary>" % (
            f, " open" if len(fams) <= 12 else "", _html.escape(head), _html.escape(tag), len(members),
            "variant" if len(members) == 1 else "variants"))
        for i, m in enumerate(members):
            bmm = m.get("best_match") or {}
            rc = m.get("refined_counts") or {}
            sig, bgc = rc.get("signal", 0), rc.get("background", 0)
            fold = m.get("fold")                            # FIX: was sig / bgc, which is not an enrichment
            if fold is None:
                sp, bp = rc.get("signal_percent"), rc.get("background_percent")
                fold = (sp / bp) if (sp is not None and bp) else None
            cls = "variant" if i == 0 else "variant v"
            mt = ("<span class='nomatch'>no match (best %s, %s)</span>" %
                  (_html.escape((bmm.get("best") or "").split("_")[0]), _fmt(bmm.get("score"), 3))) \
                if bmm.get("no_match") else ("<span class='match'>%s &nbsp;%s</span>" %
                                             (_html.escape(bmm.get("best") or ""), _fmt(bmm.get("score"), 3)))
            o.append("<div class='%s'><div class='lab'>%s</div><div class='meta'><div class='seed'>%s</div>"
                     "<div>%s</div><div class='sub'>%s sites, fold %s</div></div><div class='logo'>%s</div></div>"
                     % (cls, _html.escape(m.get("label", "")), _html.escape(m.get("refined_seed", "")), mt,
                        "{:,}".format(int(sig)) if sig else "0", _fmt(fold), _logo(m)))
        o.append("</details>")
    o.append("<h1 style='font-size:15px;margin:22px 0 0'>All motifs</h1><table><thead><tr>"
             "<th>label</th><th>seed</th><th class='num'>width</th><th class='num'>sites</th>"
             "<th class='num'>background</th><th class='num'>fold</th><th>best match</th>"
             "<th>motif class</th><th class='num'>similarity</th></tr></thead><tbody>")
    for m in mots:
        bmm = m.get("best_match") or {}
        rc = m.get("refined_counts") or {}
        sig, bgc = rc.get("signal", 0), rc.get("background", 0)
        cls = "" if bmm.get("no_match") else (bmm.get("class") or "")    # ADDED: class of the matched entry
        cls_f = ", ".join(match_factors(cls)) if cls else ""
        o.append("<tr><td>%s</td><td class='seed'>%s</td><td class='num'>%d</td><td class='num'>%s</td>"
                 "<td class='num'>%s</td><td class='num'>%s</td><td>%s</td><td>%s</td>"
                 "<td class='num'>%s</td></tr>" % (
                     _html.escape(m.get("label", "")), _html.escape(m.get("refined_seed", "")),
                     len(m.get("refined_seed") or ""), sig, bgc, _fmt((sig / bgc) if bgc else None),
                     _html.escape((bmm.get("best") or "") + (" (no match)" if bmm.get("no_match") else "")),
                     _html.escape(cls_f if cls_f and cls != bmm.get("best") else ("own class" if cls else "")),
                     _fmt(bmm.get("score"), 3)))
    o.append("</tbody></table>")
    if summ:
        keys = [k for k in ("families", "seeds", "extended_seeds", "known_motifs") if k in summ]
        if keys:
            o.append("<div class='sub' style='margin-top:14px'>%s</div>" %
                     _html.escape(", ".join("%s: %s" % (k, summ[k]) for k in keys)))
    o.append("</main><script>%s</script></body></html>" % _JS)
    return "\n".join(o)
