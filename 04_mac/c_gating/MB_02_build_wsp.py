# MB_02 - FlowJo workspace for the manual gating of the MAC panel with pre-drawn gates
# SSC-A limits reach the top of the scale, so that large cells stay in the gates. No gate on Lineage (lineage-positive cells are handled by clustering).
# Hierarchy per stained sample:
#   cells (FSC-A x SSC-A) -> singlets (FSC-A x FSC-H) -> CD45+ leukocytes (CD45 x SSC-A) -> live (viability x SSC-A, polygon with a step at the SSC valley)
#   -> leukocytes FSC-SSC (SSC-A to the top) -> lymphocytes (FSC-A x SSC-A; reference for B-cell markers on the spillover page only)
# No gates on Lineage, CD19, HLA-DR. Unstained samples: cells and singlets only (scatter gates of the paired stained sample).
#   The live threshold above the SSC valley uses the paired unstained sample of the same version, which accounts for the AF shift of viability.
#   Option --bis-cd45 (used in this project): only cells -> singlets -> CD45+ leukocytes; no live, FSC/SSC or lymphocyte gate (dead cells are handled by clustering).
# Usage: python MB_02_build_wsp.py [--bis-cd45] <WSP> "<group>=<FlowJo folder>" [...]
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import datetime, glob, os, sys, urllib.parse, re
import numpy as np, pandas as pd, flowio
from lxml import etree
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.path import Path
import flowkit as fk

BIEX_ST = fk.transforms.WSPBiexTransform(negative=0, width=-10, positive=7.22, max_value=16777216)
def im_polygon(verts, x, y):
    # scatter polygons: membership on the biexponential display scale
    V = np.array(verts, float); bx = lambda v: BIEX_ST.apply(np.asarray(v, float).reshape(-1, 1)).ravel()
    return Path(np.column_stack([bx(V[:, 0]), bx(V[:, 1])])).contains_points(np.column_stack([bx(x), bx(y)]))
def im_treppe(v, s, v_tief, v_hoch, s_tal, s_lo, s_hi, v_lo):
    # live polygon (axis-parallel): below the SSC valley viability < v_tief, above < v_hoch; SSC between s_lo and s_hi
    return (v >= v_lo) & (s >= s_lo) & (s < s_hi) & np.where(s < s_tal, v < v_tief, v < v_hoch)

KOF = 6000.0
NS = {"gating": "http://www.isac-net.org/std/Gating-ML/v2.0/gating", "data-type": "http://www.isac-net.org/std/Gating-ML/v2.0/datatypes",
      "transforms": "http://www.isac-net.org/std/Gating-ML/v2.0/transformations"}
G, DT, TR = (lambda t: "{%s}%s" % (NS["gating"], t)), (lambda t: "{%s}%s" % (NS["data-type"], t)), (lambda t: "{%s}%s" % (NS["transforms"], t))
CD45, VIA = "BUV395-A", "[LD UV455 ]-A"
V_LO = -1.0e6   # lower viability edge (below all data, not at the bottom of the scale)

def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    return fc.text, pd.DataFrame(np.reshape(np.asarray(fc.events, float), (-1, n)), columns=nm)

def tal_ssc(v):
    h, e = np.histogram(v[(v > 4.0) & (v < 6.6)], bins=120); h = np.convolve(h, np.ones(7) / 7, "same"); m = (e[:-1] + e[1:]) / 2
    g = int(np.argmax(np.where((m >= 4.5) & (m <= 5.8), h, -1))); s = (m > m[g] + 0.1) & (m <= 6.2)
    return float(m[s][np.argmin(h[s])])

def tal_via(a):
    h, e = np.histogram(a, bins=100, range=(-1.5, 8)); h = np.convolve(h, np.ones(5) / 5, "same"); m = (e[:-1] + e[1:]) / 2
    hm = h.max(); gip = [i for i in range(1, len(h) - 1) if h[i] >= h[i - 1] and h[i] >= h[i + 1] and h[i] >= 0.25 * hm]
    g = gip[0] if gip else int(np.argmax(h))
    pk = [i for i in range(g + 4, len(h) - 1) if h[i] >= h[i - 1] and h[i] >= h[i + 1] and h[i] >= 0.08 * hm]
    if pk:
        k = max(pk, key=lambda i: h[i]); j = g + int(np.argmin(h[g:k + 1])); return float(m[j]), "Tal"
    links = a[a <= m[g]]; sd = 1.4826 * np.median(np.abs(links - m[g])) if len(links) > 20 else 0.3
    return float(m[g] + 4 * sd), "Gipfel + 4 SD"

def im_rechteck(D, r):
    m = np.ones(len(D), bool)
    for d, (lo, hi) in r.items():
        m &= (D[d].values >= lo) & (D[d].values < hi)
    return m

def streu_gates(D, t45):
    f, s, fh = D["FSC-A"].values, D["SSC-A"].values, D["FSC-H"].values; c45 = D[CD45].values > t45
    f_lo = max(0.7 * np.quantile(f[c45], .005), 1000.0); s_lo = max(0.5 * np.quantile(s[c45], .002), 1000.0); f_hi = 1.05 * np.quantile(f, .9995); s_hi = 1.05 * np.quantile(s, .9995)
    zellen = [(f_lo, s_lo), (f_hi, s_lo), (f_hi, s_hi), (f_lo, s_hi)]; inz = im_polygon(zellen, f, s)
    hmax = 0.995 * fh.max(); fa, ra = f[inz & c45], fh[inz & c45] / f[inz & c45]
    kq = np.quantile(np.log10(fa), np.linspace(0, 1, 9)); kl = []
    for b in range(8):
        mm = (np.log10(fa) >= kq[b]) & (np.log10(fa) <= kq[b + 1]); lr = np.log10(ra[mm]); ml = np.median(lr); kl.append((10 ** ((kq[b] + kq[b + 1]) / 2), ml, np.quantile(lr, .8413) - ml))
    dl = float(np.clip(3 * np.median([k[2] for k in kl]), 0.08, 0.30)); unten, oben = [], []
    for x, ml, _ in kl:
        unten.append((x, x * 10 ** (ml - dl))); oben.append((x, min(x * 10 ** (ml + dl), hmax)))
    unten = [(f_lo, f_lo * unten[0][1] / unten[0][0])] + unten + [(f_hi, f_hi * unten[-1][1] / unten[-1][0])]
    oben = [(f_lo, min(f_lo * oben[0][1] / oben[0][0], hmax))] + oben + [(f_hi, hmax)]
    singlets = unten + oben[::-1]
    return zellen, singlets, (f_lo, s_lo, f_hi, s_hi)

def gates_fuer(D, U, ersatz=None):
    f, s, fh = D["FSC-A"].values, D["SSC-A"].values, D["FSC-H"].values
    t45 = float(np.quantile(U[CD45], .995))
    zellen, singlets, (f_lo, s_lo, f_hi, s_hi) = streu_gates(D, t45)
    inz = im_polygon(zellen, f, s); sing = inz & im_polygon(singlets, f, fh)
    leuko_rect = {CD45: (t45, 1e9), "SSC-A": (s_lo, s_hi)}; leuko = sing & im_rechteck(D, leuko_rect)
    # unstained singlets (same scatter gates) -> AF spread of viability for large cells
    uf, us, ufh = U["FSC-A"].values, U["SSC-A"].values, U["FSC-H"].values; using = im_polygon(zellen, uf, us) & im_polygon(singlets, uf, ufh)
    via = D[VIA].values; ls = np.log10(np.clip(s, 1, None))
    if ersatz:
        s_tal, v_tief, v_hoch = ersatz["s_tal"], ersatz["v_tief"], ersatz["v_hoch"]; regel = "Median Run (< 300 CD45+)"
    elif leuko.sum() < 50:
        # protection for samples with very few CD45+ events; they get the run medians anyway (< 300)
        s_tal, v_tief, v_hoch, regel = 10 ** 5.7, 0.0, 0.0, "zu wenige Zellen (Vorlauf)"
    else:
        s_tal = 10 ** tal_ssc(ls[leuko]) if leuko.sum() >= 50 else 10 ** float(np.quantile(ls[leuko], .7))
        tv, regel = tal_via(np.arcsinh(via[leuko & (s < s_tal)] / KOF)); v_tief = float(KOF * np.sinh(tv))
        uh = using & (us >= s_tal)
        u995 = float(np.quantile(U[VIA].values[uh], .995)) if uh.sum() >= 200 else np.nan
        v_hoch = float(max(v_tief, u995)) if np.isfinite(u995) else v_tief
        regel += "" if np.isfinite(u995) else "; oben = unten (< 200 ungefärbte über SSC-Tal)"
    lebend_poly = [(V_LO, s_lo), (v_tief, s_lo), (v_tief, s_tal), (v_hoch, s_tal), (v_hoch, s_hi), (V_LO, s_hi)]
    lebend = leuko & im_treppe(via, s, v_tief, v_hoch, s_tal, s_lo, s_hi, V_LO)
    unter = lebend & (s < s_tal)
    def kern(v):
        h, e = np.histogram(v, bins=80); h = np.convolve(h, np.ones(5) / 5, "same"); m = (e[:-1] + e[1:]) / 2; g = m[int(np.argmax(h))]
        r = v[v >= g]; sd = 1.4826 * np.median(r - g) if len(r) > 20 else 0.2
        return g, max(sd, 0.05)
    t = np.log10(s_tal)
    if ersatz:
        lf_lo, lf_hi, ls_lo, s_ob = ersatz["lymph"]
    elif unter.sum() >= 20:
        gf, sf = kern(np.log10(np.clip(f[unter], 1, None))); gs, ss = kern(ls[unter])
        lf_lo, lf_hi = 10 ** (gf - 4 * sf), 10 ** (gf + 4 * sf); ls_lo = max(s_lo, 10 ** (gs - 4 * ss)); s_ob = min(s_tal, 10 ** (gs + 4 * ss)) if gs + 4 * ss > t else s_tal
    else:
        lf_lo, lf_hi, ls_lo, s_ob = f_lo, f_hi, s_lo, s_tal
    lymph = [(lf_lo, ls_lo), (lf_hi, ls_lo), (lf_hi, s_ob), (lf_lo, s_ob)]
    hoch = [(lf_lo, ls_lo), (f_hi, ls_lo), (f_hi, s_hi), (lf_lo, s_hi)]
    lh = lebend & im_polygon(hoch, f, s); ly = lh & im_polygon(lymph, f, s)
    n = dict(gesamt=len(f), Zellen=int(inz.sum()), Singlets=int(sing.sum()), Leukozyten_CD45=int(leuko.sum()), Lebend=int(lebend.sum()),
             Leukozyten_FSC_SSC=int(lh.sum()), Lymphozyten=int(ly.sum()), info_LeukoFSCSSC_ueber_SSC_Tal=int((lh & (s >= s_tal)).sum()),
             info_CD45_ueber_SSC_Tal=int((leuko & (s >= s_tal)).sum()))
    info = dict(cd45_schwelle=t45, ssc_tal=s_tal, viability_unten=v_tief, viability_oben=v_hoch, viability_regel=regel)
    return dict(zellen=zellen, singlets=singlets, leuko=leuko_rect, lebend=lebend_poly, hoch=hoch, lymph=lymph, n=n, info=info), (inz, sing, leuko, lebend, lh, ly)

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
    for n in namen:
        if n in ("TIME", "AF Index") or n.endswith("-W"):
            t = etree.SubElement(parent, TR("linear")); t.set(TR("minRange"), "0"); t.set(TR("maxRange"), "1800" if n == "TIME" else ("64" if n == "AF Index" else "4096")); t.set("gain", "1")
        else:
            st = n.startswith("FSC") or n.startswith("SSC")
            t = etree.SubElement(parent, TR("biex")); t.set(TR("length"), "256"); t.set(TR("maxRange"), "16777216" if st else "4194304")
            t.set(TR("neg"), "0" if st else "1"); t.set(TR("width"), str(-10) if st else str(-10 ** 3)); t.set(TR("pos"), "7.22" if st else "6.62")
        pe = etree.SubElement(t, DT("parameter")); pe.set(DT("name"), n)

def vorschau(D, M, g, pfad, titel):
    inz, sing, leuko, lebend, lh, ly = M
    fig, ax = plt.subplots(1, 5, figsize=(21, 4)); rng = np.random.default_rng(1)
    lg = lambda v: np.log10(np.clip(v, 1, None)); ash = lambda v: np.arcsinh(v / KOF)
    def pts(a, x, y, maske, fx, fy):
        i = np.flatnonzero(maske); i = rng.choice(i, min(len(i), 20000), replace=False) if len(i) else i
        a.scatter(fx(D[x].values[i]), fy(D[y].values[i]), s=0.3, c="k", alpha=0.3, rasterized=True); a.set_xlabel(x); a.set_ylabel(y)
    def linie(a, P, fx, fy, c="r"):
        P = np.array(P + [P[0]], float); a.plot(fx(P[:, 0]), fy(P[:, 1]), c + "-")
    pts(ax[0], "FSC-A", "SSC-A", np.ones(len(D), bool), lg, lg); linie(ax[0], g["zellen"], lg, lg); ax[0].set_title("Cells")
    pts(ax[1], "FSC-A", "FSC-H", inz, lg, lg); linie(ax[1], g["singlets"], lg, lg); ax[1].set_title("Singlets")
    pts(ax[2], CD45, "SSC-A", sing, ash, lg); (c0, _), (s0, s1) = g["leuko"][CD45], g["leuko"]["SSC-A"]
    c1 = np.quantile(D[CD45].values, .9999) * 1.5
    linie(ax[2], [(c0, s0), (c1, s0), (c1, s1), (c0, s1)], ash, lg); ax[2].set_title(f"CD45+ {g['n']['Leukozyten_CD45']}")
    pts(ax[3], VIA, "SSC-A", leuko, ash, lg)
    if NUR_CD45:
        ax[3].set_title("CD45+: Viability (LD by clustering)"); pts(ax[4], "FSC-A", "SSC-A", leuko, lg, lg); ax[4].set_title("CD45+ leukocytes (FSC/SSC)")
        fig.suptitle(titel, fontsize=10); fig.tight_layout(); fig.savefig(pfad, dpi=70); plt.close(fig); return
    P = [(max(p[0], -2e5), p[1]) for p in g["lebend"]]; linie(ax[3], P, ash, lg); ax[3].axhline(lg(g["info"]["ssc_tal"]), color="b", lw=0.6, ls=":")
    ax[3].set_title(f"Live {g['n']['Lebend']} (Viability V3_WLS in GATE2)")
    pts(ax[4], "FSC-A", "SSC-A", lebend, lg, lg); linie(ax[4], g["hoch"], lg, lg, "b"); linie(ax[4], g["lymph"], lg, lg, "r")
    ax[4].set_title(f"Leuko FSC/SSC {g['n']['Leukozyten_FSC_SSC']} (blue), Lymph {g['n']['Lymphozyten']} (red)")
    fig.suptitle(titel, fontsize=10); fig.tight_layout(); fig.savefig(pfad, dpi=70); plt.close(fig)

NUR_CD45 = "--bis-cd45" in sys.argv
if NUR_CD45:
    sys.argv.remove("--bis-cd45")

if __name__ == "__main__":
    wsp = sys.argv[1]
    if os.path.exists(wsp):
        raise SystemExit("ABBRUCH: WSP already exists " + wsp)
    vor = os.path.splitext(wsp)[0] + "_vorschau"; os.makedirs(vor, exist_ok=True)
    root = etree.Element("Workspace", nsmap=NS); root.set("version", "20.0"); root.set("modDate", datetime.datetime.now().astimezone().strftime("%a %b %d %H:%M:%S %Z %Y"))
    root.set("flowJoVersion", "10.6.2"); root.set("curGroup", "All Samples")
    etree.SubElement(root, "Matrices"); groups = etree.SubElement(root, "Groups"); sl = etree.SubElement(root, "SampleList")
    zeilen = []; sid = 0; gruppen = {}; ERSATZ = {}
    paar = lambda ordner, w: glob.glob(os.path.join(ordner, "ungefaerbt_haelfteB", f"F{w[1:]} *.fcs"))[0]
    for arg in sys.argv[2:]:
        gname, ordner = arg.split("=", 1); st, vt, vh, ly4 = [], [], [], []
        for f in sorted(glob.glob(os.path.join(ordner, "gefaerbt", "*.fcs"))):
            w = os.path.basename(f)[:3]; D = lese(f)[1]; U = lese(paar(ordner, w))[1]
            g, _ = gates_fuer(D, U)
            if g["n"]["Leukozyten_CD45"] >= 300:
                st.append(np.log10(g["info"]["ssc_tal"])); vt.append(g["info"]["viability_unten"]); vh.append(g["info"]["viability_oben"])
                L = np.array(g["lymph"]); ly4.append((L[0, 0], L[1, 0], L[0, 1], L[2, 1]))
        m = np.median(np.log10(np.array(ly4)), axis=0)
        ERSATZ[gname] = dict(s_tal=float(10 ** np.median(st)), v_tief=float(np.median(vt)), v_hoch=float(np.median(vh)), lymph=tuple(float(10 ** x) for x in m))
        print("Ersatz", gname, ERSATZ[gname], flush=True)
    for arg in sys.argv[2:]:
        gname, ordner = arg.split("=", 1)
        for art, unter in (("gefärbt", "gefaerbt"), ("ungefärbt", "ungefaerbt_haelfteB")):
            gruppen[f"{gname} {art}"] = []
            for f in sorted(glob.glob(os.path.join(ordner, unter, "*.fcs"))):
                w = os.path.basename(f)[:3]; sid += 1; gruppen[f"{gname} {art}"].append(sid)
                txt, D = lese(f)
                if art == "gefärbt":
                    U = lese(paar(ordner, w))[1]; g, M = gates_fuer(D, U)
                    if g["n"]["Leukozyten_CD45"] < 300:
                        g, M = gates_fuer(D, U, ersatz=ERSATZ[gname])
                else:
                    fg = next(p for p in sorted(glob.glob(os.path.join(ordner, "gefaerbt", "*.fcs"))) if os.path.basename(p)[1:3] == w[1:3])
                    Dg = lese(fg)[1]; g, _ = gates_fuer(Dg, D)
                    f_, s_, fh_ = D["FSC-A"].values, D["SSC-A"].values, D["FSC-H"].values
                    inz = im_polygon(g["zellen"], f_, s_); sing = inz & im_polygon(g["singlets"], f_, fh_)
                    g["n"] = dict(gesamt=len(f_), Zellen=int(inz.sum()), Singlets=int(sing.sum()))
                s_el = etree.SubElement(sl, "Sample")
                ds = etree.SubElement(s_el, "DataSet"); ds.set("uri", "file:" + urllib.parse.quote(os.path.abspath(f))); ds.set("sampleID", str(sid))
                transformationen(etree.SubElement(s_el, "Transformations"), [txt[f"p{i}n"] for i in range(1, int(txt["par"]) + 1)])
                kw = etree.SubElement(s_el, "Keywords")
                STD = {"tot", "par", "date", "btim", "etim", "cyt", "cytsn", "smno", "wellid", "fil", "src", "op", "exp", "sys", "timestep", "cells", "proj", "platename",
                       "datatype", "mode", "byteord", "nextdata", "begindata", "enddata", "beginanalysis", "endanalysis", "beginstext", "endstext"}
                for k, v in txt.items():
                    kk = ("$" + k.upper()) if (k in STD or re.fullmatch(r"p\d+[a-z]", k)) else k.upper()
                    e = etree.SubElement(kw, "Keyword"); e.set("name", kk); e.set("value", str(v))
                sn = etree.SubElement(s_el, "SampleNode"); sn.set("name", os.path.basename(f)); sn.set("annotation", ""); sn.set("owningGroup", ""); sn.set("sampleID", str(sid))
                sub = etree.SubElement(sn, "Subpopulations")
                p1 = population(sub, "Zellen"); polygon(p1, f"ID{sid}01", None, ("FSC-A", "SSC-A"), g["zellen"])
                p2 = population(etree.SubElement(p1, "Subpopulations"), "Singlets"); polygon(p2, f"ID{sid}02", f"ID{sid}01", ("FSC-A", "FSC-H"), g["singlets"])
                if art == "gefärbt":
                    p3 = population(etree.SubElement(p2, "Subpopulations"), "Leukozyten CD45+"); rechteck(p3, f"ID{sid}03", f"ID{sid}02", g["leuko"])
                    if not NUR_CD45:
                        p4 = population(etree.SubElement(p3, "Subpopulations"), "Lebend"); polygon(p4, f"ID{sid}04", f"ID{sid}03", (VIA, "SSC-A"), g["lebend"])
                        p5 = population(etree.SubElement(p4, "Subpopulations"), "Leukozyten FSC-SSC"); polygon(p5, f"ID{sid}05", f"ID{sid}04", ("FSC-A", "SSC-A"), g["hoch"])
                        p6 = population(etree.SubElement(p5, "Subpopulations"), "Lymphozyten"); polygon(p6, f"ID{sid}06", f"ID{sid}05", ("FSC-A", "SSC-A"), g["lymph"])
                    else:
                        g["n"] = {k: g["n"][k] for k in ("gesamt", "Zellen", "Singlets", "Leukozyten_CD45", "info_CD45_ueber_SSC_Tal")}
                        g["info"] = {k: g["info"][k] for k in ("cd45_schwelle", "ssc_tal")}
                    vorschau(D, M, g, os.path.join(vor, os.path.basename(f)[:-4] + ".png"), f"{gname} · {os.path.basename(f)}" + ("" if NUR_CD45 else f" · Viability: {g['info']['viability_regel']}"))
                zeilen.append(dict(gruppe=gname, art=art, datei=os.path.basename(f), ordner=os.path.dirname(os.path.abspath(f)), sampleID=sid, **g["n"],
                                   **({k: v for k, v in g["info"].items()} if art == "gefärbt" else {}),
                                   zellen=str(np.round(g["zellen"], 1).tolist()), singlets=str(np.round(g["singlets"], 1).tolist()),
                                   leuko=str(g["leuko"]) if art == "gefärbt" else "", lebend=str(np.round(g["lebend"], 1).tolist()) if art == "gefärbt" else "",
                                   hoch=str(np.round(g["hoch"], 1).tolist()) if art == "gefärbt" else "", lymph=str(np.round(g["lymph"], 1).tolist()) if art == "gefärbt" else ""))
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
