# QM_01 - MAC version of the residual-spillover page (template QX_page_template.html).
# Data: WS_F1, cells = manual CD45 gate per event (MC_01), lymphocyte flag by the SSC valley, unstained half B in the scatter window.
# Usage: python QM_01_build_page.py <page.html> [--n 3000] [--nu 800] [--start <export JSON>]
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import argparse, base64, glob, json, os, re, sys, time
import numpy as np, pandas as pd, flowio
HIER = os.path.dirname(os.path.abspath(__file__))
V = cfg.DATA
p = argparse.ArgumentParser(); p.add_argument("aus"); p.add_argument("--n", type=int, default=3000); p.add_argument("--nu", type=int, default=800); p.add_argument("--start", default="")
p.add_argument("--fassung", default="WS_F1")
# --anonym = without donor codes and paths (sample name = run and well)
p.add_argument("--anonym", action="store_true")
p.add_argument("--vorlage", default="")
# --geraet handy: page marked for small screens; use --n 300 --nu 100
p.add_argument("--geraet", default="pc", choices=["pc", "handy"])
# --runs 3 = page for this run only
# --artefakte = JSON of QM_02 (polygons) [with --hinweise JSON] -> fixed suspicion groups per cell
# --aktuell = K JSON loaded when the page opens (start value stays --start or 0)
p.add_argument("--aktuell", default=""); p.add_argument("--aktuell_text", default="");
p.add_argument("--artefakte", default=""); p.add_argument("--hinweise", default=""); p.add_argument("--art_aus", default="alle", help="alle | keine | A1,A3 …")
p.add_argument("--runs", default="2,3,4,5,6,7"); a = p.parse_args()
KOF = 6000.0; RUNS = [int(x) for x in a.runs.split(",")]
S = pd.read_csv(cfg.ref("MAC_SPECTRA_V3"), index_col=0); MARKER = list(S.index)
FL = pd.read_csv(cfg.ref("MAC_MARKER_FLUOROCHROME")).set_index("marker").fluorochrom
FLUOR = [str(FL[m]) for m in MARKER]
SPN = S.values / S.values.max(1, keepdims=True)
DLAS = [re.match(r"^(DUV|UV|V|B|YG|R)CH", c).group(1) for c in S.columns]
PRIM = [DLAS[int(np.argmax(SPN[i]))] for i in range(len(MARKER))]
Sn = SPN / np.linalg.norm(SPN, axis=1, keepdims=True); COS = Sn @ Sn.T
# the V3 spectra contain negative values of their own, which would trigger the zero-line warning already at the start;
#   for display and zero line they are set to 0 (only new undershoots count); the cosine (red pairs) uses the original spectra
ANZEIGE = ["AF", "FSC-A", "SSC-A"]; SPALTEN = MARKER + ANZEIGE
E = pd.read_parquet(os.path.join(cfg.stage("mac_cd45"), "MC_01_ereignisse.parquet"), columns=["probe", "ev", "cd45_flowjo", "run"])
E = E[E.cd45_flowjo & E.run.isin(RUNS)]

def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(fc.events, float), (-1, n)), columns=nm)
def grenze(ls):   # SSC valley between lymphocytes and large cells
    h, e = np.histogram(ls[(ls > 4.0) & (ls < 6.6)], bins=120); h = np.convolve(h, np.ones(7) / 7, "same"); m = (e[:-1] + e[1:]) / 2
    g = int(np.argmax(np.where((m >= 4.5) & (m <= 5.8), h, -1))); s = (m > m[g] + 0.1) & (m <= 6.2)
    return min(float(m[s][np.argmin(h[s])]), float(m[g]) + 0.3)

rng = np.random.default_rng(20261111)
werte, probe, lymph, ereignis, uwerte, uprobe, proben, qs = [], [], [], [], [], [], [], []
for (r, pr), e in E.groupby(["run", "probe"]):
    w = pr.split("_")[1]
    fs = glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/FCS/{a.fassung}/{w} *.fcs")); fu = glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/FCS_ungefaerbt_B/{a.fassung}/F{w[1:]} *.fcs"))
    if len(fs) != 1 or len(fu) != 1: print("übersprungen:", pr); continue
    D, U = lese(fs[0]), lese(fu[0]); ev = np.sort(e.ev.values)
    if len(ev) < 50: print("skipped (< 50 in the manual gate):", pr); continue
    ls = np.log10(np.clip(D["SSC-A"].values[ev], 1, None)); lyev = ev[ls <= grenze(ls)]
    lyflag = np.zeros(len(D), np.uint8); lyflag[lyev] = 1
    idx = np.sort(rng.choice(ev, min(a.n, len(ev)), replace=False))
    i = len(proben); name = os.path.basename(fs[0])[:-4]
    proben.append(dict(well=w, name=name, ad="", n=int(len(idx)), cd45=int(len(ev)), lymph=int(len(lyev)), ungefaerbt=os.path.basename(fu[0])[:-4], run=int(r), label=f"R{r} {w}",
                       quelle_g=os.path.dirname(fs[0]), quelle_u=os.path.dirname(fu[0]), g2p2=""))
    werte.append(D[SPALTEN].values[idx].astype(np.float32)); probe.append(np.full(len(idx), i, np.uint8)); lymph.append(lyflag[idx]); ereignis.append(idx.astype(np.uint32))
    ub = np.ones(len(U), bool)
    for c in ("FSC-A", "SSC-A"):
        lo, hi = np.quantile(D[c].values[ev], [.01, .99]); ub &= (U[c].values >= lo) & (U[c].values <= hi)
    qs.append({m: float(np.quantile(U[m].values[ub], .995)) for m in MARKER})
    ui = np.sort(rng.choice(np.flatnonzero(ub), min(a.nu, int(ub.sum())), replace=False))
    uwerte.append(U[SPALTEN].values[ui].astype(np.float32)); uprobe.append(np.full(len(ui), i, np.uint8))
    print(f"R{r} {w}: manual CD45⁺ {len(ev)}, lymphocytes {len(lyev)}, selected {len(idx)}, unstained {len(ui)}", flush=True)
SCHWELLEN = {m: float(np.arcsinh(np.median([q[m] for q in qs]) / KOF)) for m in MARKER}
POPS = [dict(name="CD45+ alle", regel="true"), dict(name="Lymphozyten", regel="LY[i] === 1"),
        dict(name="T (Lin+ CD19−)", regel='LY[i] === 1 && posi(i, "Lineage") && !posi(i, "CD19")'),
        dict(name="B (CD19+ Lin−)", regel='LY[i] === 1 && posi(i, "CD19") && !posi(i, "Lineage")'),
        dict(name="Plasmazellen (CD38+ CD27+ Lin−)", regel='posi(i, "CD38") && posi(i, "CD27") && !posi(i, "Lineage")'),
        dict(name="Myeloid (Lin− CD19− HLA-DR+)", regel='!posi(i, "Lineage") && !posi(i, "CD19") && posi(i, "HLA-DR")'),
        dict(name="Makrophagen (Lin− CD64+)", regel='!posi(i, "Lineage") && posi(i, "CD64")'),
        dict(name="CD45+ ohne Lymphozyten", regel="LY[i] === 0")]
POP_KRIT = ["T (Lin+ CD19−)", "B (CD19+ Lin−)", "Myeloid (Lin− CD19− HLA-DR+)", "Makrophagen (Lin− CD64+)"]
b64 = lambda x: base64.b64encode(np.ascontiguousarray(x).tobytes()).decode()
kod = lambda x: b64(np.clip(np.round(np.arcsinh(x.astype(np.float64) / KOF) * 2048), -32767, 32767).astype("<i2"))
X = np.vstack(werte); XU = np.vstack(uwerte)
CLZ_, CL_INFO = None, []
if a.artefakte:   # membership on the page cells: lymphocytes (as drawn), polygon in asinh/6000, correction while drawing in first order (x/y - k source)
    from matplotlib.path import Path
    AJ = json.load(open(a.artefakte, encoding="utf-8")); HW = json.load(open(a.hinweise, encoding="utf-8")) if a.hinweise else {}
    FARBEN = ["#dc2626", "#7c3aed", "#0891b2", "#16a34a", "#db2777", "#ca8a04", "#2563eb", "#ea580c"]
    LYa = np.concatenate(lymph) == 1; PRa = np.concatenate(probe); CLZ_ = np.zeros(len(X), np.uint8); col = {c: k for k, c in enumerate(SPALTEN)}
    aus = set(x.strip() for x in a.art_aus.split(",")) if a.art_aus not in ("alle", "keine") else None
    for k, A in enumerate(AJ["artefakte"]):
        assert A["population"] == "Lymphozyten", A["population"]
        x = X[:, col[A["x"]]].astype(np.float64); y = X[:, col[A["y"]]].astype(np.float64)
        for e_ in A["korrektur_beim_zeichnen"]:
            if e_["ziel"] == A["x"]: x = x - e_["k"] * X[:, col[e_["quelle"]]]
            if e_["ziel"] == A["y"]: y = y - e_["k"] * X[:, col[e_["quelle"]]]
        m = LYa & Path(np.array(A["polygon_asinh"])).contains_points(np.column_stack([np.arcsinh(x / KOF), np.arcsinh(y / KOF)]))
        CLZ_[m] = k + 1
    for k, A in enumerate(AJ["artefakte"]):
        m = CLZ_ == k + 1; n = int(m.sum()); tx = np.arcsinh(X[m].astype(np.float64) / KOF) if n else None; ta = np.arcsinh(X.astype(np.float64) / KOF)
        rel = lambda c: float(np.median(X[m, col[c]]) / np.median(X[:, col[c]])) if n else 0.0
        pos = [mk for mk in MARKER if n and np.median(tx[:, col[mk]]) > SCHWELLEN[mk]]
        bc = np.bincount(PRa[m], minlength=len(proben)) if n else np.zeros(len(proben), int); tp = int(np.argmax(bc))
        CL_INFO.append(dict(cluster=k + 1, n=n, anteil_pct=round(100 * n / len(X), 3), cd45_rel=round(rel("CD45"), 3), af_rel=round(rel("AF"), 2),
            neg3_pct=round(100 * float(((tx[:, :len(MARKER)] < -1).sum(1) >= 3).mean()), 1) if n else 0.0, positiv=pos, artefakt=False, probenspezifisch=False,
            top_probe=proben[tp]["label"] if n else "", top_anteil=round(float(bc[tp] / max(n, 1)), 3), verdacht=True,
            voreinst_aus=(a.art_aus == "alle") or bool(aus and A["id"] in aus), name=f'{A["id"]} · {A["y"]} / {A["x"]} (Lymphozyten)', kurz=A["id"],
            farbe=A.get("farbe") or FARBEN[k % len(FARBEN)], x=A["x"], y=A["y"], poly=A["polygon_asinh"], n_seite_beim_zeichnen=A["n"], n_voll=int(HW.get(A["id"], {}).get("n_voll", 0)), hinweis=HW.get(A["id"], {}).get("hinweis", "")))
        print(f'Verdachtsgruppe {A["id"]}: {n} Seitenzellen (beim Zeichnen {A["n"]}), raus={CL_INFO[-1]["voreinst_aus"]}', flush=True)
K0 = np.zeros((len(MARKER), len(MARKER)))
KA = None
if a.aktuell:
    KA = np.zeros((len(MARKER), len(MARKER)))
    for e_ in json.load(open(a.aktuell, encoding="utf-8"))["eintraege"]:
        KA[MARKER.index(e_["quelle"]), MARKER.index(e_["ziel"])] = float(e_["k"])
if a.start:
    for e_ in json.load(open(a.start, encoding="utf-8"))["eintraege"]:
        K0[MARKER.index(e_["quelle"]), MARKER.index(e_["ziel"])] = float(e_["k"])
DATEN = dict(lauf="FAP MAC Run " + a.runs, fassung=a.fassung, panel="MAC", erstellt=time.strftime("%Y-%m-%d %H:%M"), kofaktor=KOF,
             quelle_gefaerbt=f"MAC_Run_<r>_entmischt/FCS/{a.fassung}", quelle_ungefaerbt=f"MAC_Run_<r>_entmischt/FCS_ungefaerbt_B/{a.fassung}", start=os.path.basename(a.start),
             marker=MARKER, fluor=FLUOR, spektren=np.round(np.clip(SPN, 0, None), 4).tolist(), roh="", roh_ordner=[], spektren_det=list(S.columns), det_laser=DLAS, prim_laser=PRIM, af_regelbar=False,
             anzeige=ANZEIGE, schwellen=SCHWELLEN, schwellen_quelle="median q99.5 of the unstained samples per marker",
             cos=np.round(COS, 3).tolist(), K0=K0.tolist(), proben=proben, n=int(len(X)), ncol=len(SPALTEN), spalten=SPALTEN, kodierung="asinh_i16",
             werte=kod(X), ereignis=b64(np.concatenate(ereignis)), probe=b64(np.concatenate(probe)), lymph=b64(np.concatenate(lymph)),
             nu=int(len(XU)), uwerte=kod(XU), uprobe=b64(np.concatenate(uprobe)), auswahl="nutzergate",
             auswahl_text=" · cells: manual CD45⁺ gate (FlowJo) per event, version " + a.fassung, zellen_text="CD45+ cells (manual gate)", ungef_text="unstained events (half B)",
             ausschluss="", cluster_ordner=os.path.basename(a.artefakte), cluster=(b64(CLZ_) if CLZ_ is not None else ""), cluster_info=CL_INFO, gates="MC_01_ereignisse.parquet (cd45_flowjo)", run=RUNS[0] if len(RUNS) == 1 else 0, runs=RUNS, runs_min=min(4, len(RUNS)), ohne_ad=True,
             geraet=a.geraet, K_aktuell=(KA.tolist() if KA is not None else None), aktuell_text=(a.aktuell_text or os.path.basename(a.aktuell)), pops=POPS, pop_krit=POP_KRIT, start_x="Lineage", start_y="IgD", g2p2="")
if a.anonym:
    for q in DATEN["proben"]:
        q["name"] = q["label"]; q["ungefaerbt"] = "F" + q["well"][1:]; q["quelle_g"] = q["quelle_u"] = ""
    DATEN["quelle_gefaerbt"] = DATEN["quelle_ungefaerbt"] = DATEN["gates"] = ""
# --vorlage: other template (tests)
VORLAGE = a.vorlage or os.path.join(cfg.REPO, "00_unmixing", "qc_tool", "QX_page_template.html")
vorlage = open(VORLAGE, encoding="utf-8").read()
assert vorlage.count("/*__DATEN__*/null") == 1
if os.path.exists(a.aus): raise SystemExit("already exists: " + a.aus)
open(a.aus, "w", encoding="utf-8").write(vorlage.replace("/*__DATEN__*/null", json.dumps(DATEN, ensure_ascii=False)))
print(f"written: {a.aus} ({os.path.getsize(a.aus) / 1e6:.1f} MB), {len(X)} cells, {len(XU)} unstained, {len(proben)} samples")
