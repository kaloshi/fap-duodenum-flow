# AV_81 - build a FlowJo workspace with all NK/T samples and pre-drawn gates per sample (starting point for manual gating).
# Samples: FlowJo copies (AV_75), stained and unstained (half B) per run; one group per run and type.
# Gates per stained sample (own coordinates per sample, freely movable in FlowJo), hierarchy:
#   cells (FSC-A x SSC-A, polygon) -> singlets (FSC-A x FSC-H, band around the H/A ratio) -> CD45+ leukocytes (CD45 x SSC-A, rectangle)
#   →  live (viability x CD45, rectangle)  →  lymphocytes (FSC-A x SSC-A, polygon)
#   - CD45 threshold: 99.5th percentile of CD45 in the paired unstained sample.
#   - Cells: FSC-A from 0.7 x the 0.5th percentile of CD45+ events (debris below), SSC-A from 0.5 x the 0.2nd percentile of CD45+ events.
#   - Singlets: polygon along the H/A ridge (8 size classes, median +/- 3 robust SD of the upper half), below FSC-H saturation.
#   - Live: valley of the arcsinh(viability/6000) distribution of CD45+ singlets to the right of the LEFT main peak; without second peak: peak + 4 robust SD of the left flank.
#   - Lymphocytes: log10 SSC-A below the valley of live CD45+ events, FSC-A 0.5th-99.5th percentile of these cells with a margin.
# Unstained samples: cells and singlets only (same rules with the scatter of the paired stained sample).
# Output: <WSP>, <WSP without extension>_gates.csv (gate coordinates and event counts per sample, Python), preview images <...>_vorschau/<sample>.png
# Usage: python AV_81_build_wsp.py <WSP file> <group name>=<FlowJo folder with gefaerbt/ and ungefaerbt_haelfteB/> [more groups]
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import datetime, glob, os, sys, urllib.parse
import numpy as np, pandas as pd, flowio
from lxml import etree
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.path import Path
import flowkit as fk
# FlowJo connects polygon vertices by straight lines on the display scale -> count membership on the same biexponential scale (as the transformations in the workspace)
BIEX_ST = fk.transforms.WSPBiexTransform(negative=0, width=-10, positive=7.22, max_value=16777216)
def im_polygon(verts, x, y):
    V = np.array(verts, float); bx = lambda v: BIEX_ST.apply(np.asarray(v, float).reshape(-1, 1)).ravel()
    return Path(np.column_stack([bx(V[:, 0]), bx(V[:, 1])])).contains_points(np.column_stack([bx(x), bx(y)]))

KOF = 6000.0
NS = {"gating": "http://www.isac-net.org/std/Gating-ML/v2.0/gating", "data-type": "http://www.isac-net.org/std/Gating-ML/v2.0/datatypes",
      "transforms": "http://www.isac-net.org/std/Gating-ML/v2.0/transformations"}
G, DT, TR = (lambda t: "{%s}%s" % (NS["gating"], t)), (lambda t: "{%s}%s" % (NS["data-type"], t)), (lambda t: "{%s}%s" % (NS["transforms"], t))
CD45, VIA = "BUV395-A", "[LD UV455 ]-A"

def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    return fc.text, pd.DataFrame(np.reshape(np.asarray(fc.events, float), (-1, n)), columns=nm)

def tal_ssc(v):
    h, e = np.histogram(v[(v > 4.0) & (v < 6.6)], bins=120); h = np.convolve(h, np.ones(7) / 7, "same"); m = (e[:-1] + e[1:]) / 2
    g = int(np.argmax(np.where((m >= 4.5) & (m <= 5.8), h, -1))); s = (m > m[g] + 0.1) & (m <= 6.2)
    return float(m[s][np.argmin(h[s])])

def tal_via(a):
    # a = arcsinh(viability/6000) of the CD45+ singlets
    h, e = np.histogram(a, bins=100, range=(-1.5, 8)); h = np.convolve(h, np.ones(5) / 5, "same"); m = (e[:-1] + e[1:]) / 2
    # live = LEFT main peak (>= 25 % of the highest peak), also if the dead peak is higher
    hm = h.max(); gip = [i for i in range(1, len(h) - 1) if h[i] >= h[i - 1] and h[i] >= h[i + 1] and h[i] >= 0.25 * hm]
    g = gip[0] if gip else int(np.argmax(h))
    pk = [i for i in range(g + 4, len(h) - 1) if h[i] >= h[i - 1] and h[i] >= h[i + 1] and h[i] >= 0.08 * hm]
    if pk:
        k = max(pk, key=lambda i: h[i]); j = g + int(np.argmin(h[g:k + 1])); return float(m[j]), "Tal"
    links = a[a <= m[g]]; sd = 1.4826 * np.median(np.abs(links - m[g])) if len(links) > 20 else 0.3
    return float(m[g] + 4 * sd), "Gipfel + 4 SD"

def im_rechteck(D, r):
    # Gating-ML: min <= x < max per dimension (as FlowKit/FlowJo)
    m = np.ones(len(D), bool)
    for d, (lo, hi) in r.items():
        m &= (D[d].values >= lo) & (D[d].values < hi)
    return m

def gates_fuer(D, U, ersatz=None):
    # ersatz: for samples with < 300 leukocytes the viability threshold and the lymphocyte polygon are the median of the other samples of the run
    f, s, fh = D["FSC-A"].values, D["SSC-A"].values, D["FSC-H"].values
    t45 = float(np.quantile(U[CD45], .995)); c45 = D[CD45].values > t45
    # positive lower limits (>= 1000): negative scatter values are clamped to the edge in the biexponential display; edges there are ambiguous between programs
    f_lo = max(0.7 * np.quantile(f[c45], .005), 1000.0); s_lo = max(0.5 * np.quantile(s[c45], .002), 1000.0); f_hi = 1.05 * np.quantile(f, .9995); s_hi = 1.05 * np.quantile(s, .9995)
    zellen = [(f_lo, s_lo), (f_hi, s_lo), (f_hi, s_hi), (f_lo, s_hi)]
    inz = im_polygon(zellen, f, s)
    # H/A depends on size -> polygon along the ridge: 8 classes (log FSC-A, CD45+ within cells), per class median +/- 3 robust SD of the upper half
    #   (doublets lie below); upper limit below FSC-H saturation
    hmax = 0.995 * fh.max(); fa, ra = f[inz & c45], fh[inz & c45] / f[inz & c45]
    kq = np.quantile(np.log10(fa), np.linspace(0, 1, 9)); unten, oben = [], []
    # constant width in log10(H/A): 3 x the median of the upper robust SD over the classes, limited to 0.08-0.30
    kl = []
    for b in range(8):
        mm = (np.log10(fa) >= kq[b]) & (np.log10(fa) <= kq[b + 1]); lr = np.log10(ra[mm]); ml = np.median(lr); kl.append((10 ** ((kq[b] + kq[b + 1]) / 2), ml, np.quantile(lr, .8413) - ml))
    dl = float(np.clip(3 * np.median([k[2] for k in kl]), 0.08, 0.30))
    for x, ml, _ in kl:
        unten.append((x, x * 10 ** (ml - dl))); oben.append((x, min(x * 10 ** (ml + dl), hmax)))
    unten = [(f_lo, f_lo * unten[0][1] / unten[0][0])] + unten + [(f_hi, f_hi * unten[-1][1] / unten[-1][0])]
    oben = [(f_lo, min(f_lo * oben[0][1] / oben[0][0], hmax))] + oben + [(f_hi, hmax)]
    singlets = unten + oben[::-1]
    sing = inz & im_polygon(singlets, f, fh)
    r_lo, r_hi = float(unten[1][1] / unten[1][0]), float(oben[-2][1] / oben[-2][0])
    # upper limit far above the display range (very bright values are clamped at the top)
    c45_hi = 1e9; leuko_rect = {CD45: (t45, c45_hi), "SSC-A": (s_lo, s_hi)}
    leuko = sing & im_rechteck(D, leuko_rect)
    if ersatz:
        v_hi, art = ersatz["v_hi"], "Median Run (zu wenige Zellen)"
    else:
        av = np.arcsinh(D[VIA].values[leuko] / KOF); tv, art = tal_via(av); v_hi = float(KOF * np.sinh(tv))
    # lower limit far below the display range (strongly negative values are clamped to the axis; no artificial cut)
    v_lo = -1e7
    lebend_rect = {VIA: (v_lo, v_hi), CD45: (t45, c45_hi)}; lebend = leuko & im_rechteck(D, lebend_rect)
    ls = np.log10(np.clip(s, 1, None)); t = tal_ssc(ls[lebend]) if lebend.sum() >= 50 else (float(np.quantile(ls[lebend], .7)) if lebend.sum() else 5.5); s_tal = 10 ** t
    unter = lebend & (s <= s_tal)
    # lymphocytes = dense cluster: peak in log FSC-A and log SSC-A (cells below the SSC valley) +/- 4 robust SD of the right flank; upper SSC limit = valley
    def kern(v):
        h, e = np.histogram(v, bins=80); h = np.convolve(h, np.ones(5) / 5, "same"); m = (e[:-1] + e[1:]) / 2; g = m[int(np.argmax(h))]
        r = v[v >= g]; sd = 1.4826 * np.median(r - g) if len(r) > 20 else 0.2
        return g, max(sd, 0.05)
    if ersatz:
        lf_lo, lf_hi, ls_lo, s_ob = ersatz["lymph"]
    elif unter.sum() >= 20:
        gf, sf = kern(np.log10(np.clip(f[unter], 1, None))); gs, ss = kern(ls[unter])
        lf_lo, lf_hi = 10 ** (gf - 4 * sf), 10 ** (gf + 4 * sf); ls_lo = max(s_lo, 10 ** (gs - 4 * ss)); s_ob = min(s_tal, 10 ** (gs + 4 * ss)) if gs + 4 * ss > t else s_tal
    else:
        lf_lo, lf_hi, ls_lo, s_ob = f_lo, f_hi, s_lo, s_tal
    lymph = [(lf_lo, ls_lo), (lf_hi, ls_lo), (lf_hi, s_ob), (lf_lo, s_ob)]
    ly = lebend & im_polygon(lymph, f, s)
    return dict(zellen=zellen, singlets=singlets, leuko=leuko_rect, lebend=lebend_rect, lymph=lymph,
                n=dict(gesamt=len(f), Zellen=int(inz.sum()), Singlets=int(sing.sum()), Leukozyten=int(leuko.sum()), Lebend=int(lebend.sum()), Lymphozyten=int(ly.sum())),
                info=dict(cd45_schwelle=t45, singlet_HA=(r_lo, r_hi), viability_schwelle=v_hi, viability_regel=art, ssc_tal=s_tal)), (inz, sing, leuko, lebend, ly)

def polygon(parent, gid, pid, dims, verts):
    gate = etree.SubElement(parent, "Gate"); gate.set(G("id"), gid)
    if pid:
        gate.set(G("parent_id"), pid)
    p = etree.SubElement(gate, G("PolygonGate")); p.set("quadID", "-1"); p.set("gateResolution", "256"); p.set(G("id"), gid)
    if pid:
        p.set(G("parent_id"), pid)
    for d in dims:
        de = etree.SubElement(p, G("dimension")); fe = etree.SubElement(de, DT("fcs-dimension")); fe.set(DT("name"), d)
    for v in verts:
        ve = etree.SubElement(p, G("vertex"))
        for c in v:
            ce = etree.SubElement(ve, G("coordinate")); ce.set(DT("value"), repr(float(c)))

def rechteck(parent, gid, pid, grenzen):
    gate = etree.SubElement(parent, "Gate"); gate.set(G("id"), gid)
    if pid:
        gate.set(G("parent_id"), pid)
    r = etree.SubElement(gate, G("RectangleGate")); r.set("percentX", "0"); r.set("percentY", "0"); r.set(G("id"), gid)
    if pid:
        r.set(G("parent_id"), pid)
    for d, (lo, hi) in grenzen.items():
        de = etree.SubElement(r, G("dimension")); de.set(G("min"), repr(float(lo))); de.set(G("max"), repr(float(hi)))
        fe = etree.SubElement(de, DT("fcs-dimension")); fe.set(DT("name"), d)

def population(parent, name):
    p = etree.SubElement(parent, "Population"); p.set("name", name); p.set("annotation", ""); p.set("owningGroup", ""); return p

def transformationen(parent, namen):
    # FSC linear (0 to 2,000,000), SSC and fluorescence biexponential (FlowJo default adapted to the ID7000 range)
    for n in namen:
        if n in ("TIME", "AF Index") or n.endswith("-W"):
            t = etree.SubElement(parent, TR("linear")); t.set(TR("minRange"), "0"); t.set(TR("maxRange"), "1800" if n == "TIME" else ("64" if n == "AF Index" else "4096")); t.set("gain", "1")
        else:
            st = n.startswith("FSC") or n.startswith("SSC")
            t = etree.SubElement(parent, TR("biex")); t.set(TR("length"), "256"); t.set(TR("maxRange"), "16777216" if st else "4194304")
            # fluorescence with one negative decade (the viability valley can be negative)
            t.set(TR("neg"), "0" if st else "1"); t.set(TR("width"), str(-10) if st else str(-10 ** 3)); t.set(TR("pos"), "7.22" if st else "6.62")
        pe = etree.SubElement(t, DT("parameter")); pe.set(DT("name"), n)

def vorschau(D, M, g, pfad, titel):
    inz, sing, leuko, lebend, ly = M
    fig, ax = plt.subplots(1, 4, figsize=(16, 4))
    rng = np.random.default_rng(1)
    def pts(a, x, y, maske, lx, ly_):
        i = np.flatnonzero(maske); i = rng.choice(i, min(len(i), 20000), replace=False) if len(i) else i
        a.scatter(lx(D[x].values[i]), ly_(D[y].values[i]), s=0.3, c="k", alpha=0.3, rasterized=True); a.set_xlabel(x); a.set_ylabel(y)
    lg = lambda v: np.log10(np.clip(v, 1, None)); lin = lg; ash = lambda v: np.arcsinh(v / KOF)
    pts(ax[0], "FSC-A", "SSC-A", np.ones(len(D), bool), lin, lg); P = np.array(g["zellen"] + [g["zellen"][0]]); ax[0].plot(np.log10(P[:, 0]), np.log10(P[:, 1]), "r-")
    ax[0].set_title("Cells (log/log)")
    pts(ax[1], "FSC-A", "FSC-H", inz, lin, lin); P = np.array(g["singlets"] + [g["singlets"][0]]); ax[1].plot(np.log10(P[:, 0]), np.log10(P[:, 1]), "r-"); ax[1].set_title("Singlets (log/log)")
    pts(ax[2], CD45, VIA, sing, ash, ash); (c0, c1), (v0, v1) = g["lebend"][CD45], g["lebend"][VIA]
    ax[2].plot(ash(np.array([c0, c1, c1, c0, c0])), ash(np.array([v0, v0, v1, v1, v0])), "r-"); ax[2].set_title("CD45+ and live")
    pts(ax[3], "FSC-A", "SSC-A", lebend, lin, lg); P = np.array(g["lymph"] + [g["lymph"][0]]); ax[3].plot(np.log10(P[:, 0]), np.log10(P[:, 1]), "r-")
    ax[3].set_title(f"Lymphocytes {g['n']['Lymphozyten']}")
    fig.suptitle(titel, fontsize=10); fig.tight_layout(); fig.savefig(pfad, dpi=70); plt.close(fig)

wsp = sys.argv[1]; vor = os.path.splitext(wsp)[0] + "_vorschau"; os.makedirs(vor, exist_ok=True)
root = etree.Element("Workspace", nsmap=NS); root.set("version", "20.0"); root.set("modDate", datetime.datetime.now().astimezone().strftime("%a %b %d %H:%M:%S %Z %Y"))
root.set("flowJoVersion", "10.6.2"); root.set("curGroup", "All Samples")
etree.SubElement(root, "Matrices"); groups = etree.SubElement(root, "Groups"); sl = etree.SubElement(root, "SampleList")
zeilen = []; sid = 0; gruppen = {}
ERSATZ = {}
for arg in sys.argv[2:]:
    # first pass: median gates per run from samples with >= 300 leukocytes
    gname, ordner = arg.split("=", 1); vh, ly4 = [], []
    for f in sorted(glob.glob(os.path.join(ordner, "gefaerbt", "*.fcs"))):
        w = os.path.basename(f)[:3]; D = lese(f)[1]; U = lese(glob.glob(os.path.join(ordner, "ungefaerbt_haelfteB", f"F{w[1:]} *.fcs"))[0])[1]
        g, _ = gates_fuer(D, U)
        if g["n"]["Leukozyten"] >= 300:
            vh.append(g["info"]["viability_schwelle"]); L = np.array(g["lymph"]); ly4.append((L[0, 0], L[1, 0], L[0, 1], L[2, 1]))
    m = np.median(np.log10(np.array(ly4)), axis=0)
    ERSATZ[gname] = dict(v_hi=float(np.median(vh)), lymph=tuple(float(10 ** x) for x in m))
    print("Ersatz", gname, ERSATZ[gname], flush=True)
for arg in sys.argv[2:]:
    gname, ordner = arg.split("=", 1)
    for art, unter in (("gefärbt", "gefaerbt"), ("ungefärbt", "ungefaerbt_haelfteB")):
        gruppen[f"{gname} {art}"] = []
        for f in sorted(glob.glob(os.path.join(ordner, unter, "*.fcs"))):
            w = os.path.basename(f)[:3]; sid += 1; gruppen[f"{gname} {art}"].append(sid)
            txt, D = lese(f)
            if art == "gefärbt":
                U = lese(glob.glob(os.path.join(ordner, "ungefaerbt_haelfteB", f"F{w[1:]} *.fcs"))[0])[1]
                g, M = gates_fuer(D, U)
                if g["n"]["Leukozyten"] < 300:
                    g, M = gates_fuer(D, U, ersatz=ERSATZ[gname])
            else:
                Dg = lese(next(p for p in sorted(glob.glob(os.path.join(ordner, "gefaerbt", "*.fcs"))) if os.path.basename(p)[1:3] == w[1:3]))[1]
                g, _ = gates_fuer(Dg, D)
                f_ = D["FSC-A"].values; s_ = D["SSC-A"].values; fh_ = D["FSC-H"].values
                (f_lo, s_lo), (f_hi, _), (_, s_hi), _ = g["zellen"]
                inz = im_polygon(g["zellen"], f_, s_); sing = inz & im_polygon(g["singlets"], f_, fh_)
                g["n"] = dict(gesamt=len(f_), Zellen=int(inz.sum()), Singlets=int(sing.sum()))
            s_el = etree.SubElement(sl, "Sample")
            ds = etree.SubElement(s_el, "DataSet"); ds.set("uri", "file:" + urllib.parse.quote(os.path.abspath(f))); ds.set("sampleID", str(sid))
            transformationen(etree.SubElement(s_el, "Transformations"), [txt[f"p{i}n"] for i in range(1, int(txt["par"]) + 1)])
            kw = etree.SubElement(s_el, "Keywords")
            # copy all FCS keywords as FlowJo does (CytoML needs e.g. $TOT); standard FCS keywords with $, others in upper case
            STD = {"tot", "par", "date", "btim", "etim", "cyt", "cytsn", "smno", "wellid", "fil", "src", "op", "exp", "sys", "timestep", "cells", "proj", "platename",
                   "datatype", "mode", "byteord", "nextdata", "begindata", "enddata", "beginanalysis", "endanalysis", "beginstext", "endstext"}
            import re as _re
            for k, v in txt.items():
                kk = ("$" + k.upper()) if (k in STD or _re.fullmatch(r"p\d+[a-z]", k)) else k.upper()
                e = etree.SubElement(kw, "Keyword"); e.set("name", kk); e.set("value", str(v))
            sn = etree.SubElement(s_el, "SampleNode"); sn.set("name", os.path.basename(f)); sn.set("annotation", ""); sn.set("owningGroup", ""); sn.set("sampleID", str(sid))
            sub = etree.SubElement(sn, "Subpopulations")
            p1 = population(sub, "Zellen"); polygon(p1, f"ID{sid}01", None, ("FSC-A", "SSC-A"), g["zellen"])
            p2 = population(etree.SubElement(p1, "Subpopulations"), "Singlets"); polygon(p2, f"ID{sid}02", f"ID{sid}01", ("FSC-A", "FSC-H"), g["singlets"])
            if art == "gefärbt":
                p3 = population(etree.SubElement(p2, "Subpopulations"), "Leukozyten CD45+"); rechteck(p3, f"ID{sid}03", f"ID{sid}02", g["leuko"])
                p4 = population(etree.SubElement(p3, "Subpopulations"), "Lebend"); rechteck(p4, f"ID{sid}04", f"ID{sid}03", g["lebend"])
                p5 = population(etree.SubElement(p4, "Subpopulations"), "Lymphozyten"); polygon(p5, f"ID{sid}05", f"ID{sid}04", ("FSC-A", "SSC-A"), g["lymph"])
                vorschau(D, M, g, os.path.join(vor, os.path.basename(f)[:-4] + ".png"), f"{gname} · {os.path.basename(f)} · Viability: {g['info']['viability_regel']}")
            zeilen.append(dict(gruppe=gname, art=art, datei=os.path.basename(f), ordner=os.path.dirname(os.path.abspath(f)), sampleID=sid, **g["n"], **{k: (str(v) if isinstance(v, tuple) else v) for k, v in g["info"].items()},
                               zellen=str(np.round(g["zellen"], 1).tolist()), singlets=str(np.round(g["singlets"], 1).tolist()),
                               leuko=str(g["leuko"]) if art == "gefärbt" else "", lebend=str(g["lebend"]) if art == "gefärbt" else "",
                               lymph=str(np.round(g["lymph"], 1).tolist()) if art == "gefärbt" else ""))
            print(gname, art, os.path.basename(f), g["n"], flush=True)
alle = etree.SubElement(groups, "GroupNode"); alle.set("name", "All Samples"); alle.set("annotation", ""); alle.set("owningGroup", "All Samples")
ag = etree.SubElement(alle, "Group"); ag.set("name", "All Samples"); refs = etree.SubElement(ag, "SampleRefs")
for i in range(1, sid + 1):
    etree.SubElement(refs, "SampleRef").set("sampleID", str(i))
for gn, ids in gruppen.items():
    gnode = etree.SubElement(groups, "GroupNode"); gnode.set("name", gn); gnode.set("annotation", ""); gnode.set("owningGroup", gn)
    gg = etree.SubElement(gnode, "Group"); gg.set("name", gn); r = etree.SubElement(gg, "SampleRefs")
    for i in ids:
        etree.SubElement(r, "SampleRef").set("sampleID", str(i))
etree.ElementTree(root).write(wsp, xml_declaration=True, encoding="UTF-8", pretty_print=True)
pd.DataFrame(zeilen).to_csv(os.path.splitext(wsp)[0] + "_gates.csv", index=False)
print("written:", wsp, sid, "Proben")
