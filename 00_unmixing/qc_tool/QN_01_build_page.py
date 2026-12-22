# QN_01 - build the interactive page (HTML) for residual-spillover adjustment of unmixed data.
# Idea: adjust residual spillover between unmixed channels by a matrix K: X_new = X (I + K)^-1, K[source, target] = k.
#   Equivalent on the level of spectra: S_new = (I + K) S.
# Data: per stained sample up to --n CD45+ cells (CD45 > 99.5th percentile of the paired unstained sample), lymphocyte flag (SSC below the valley),
#   per sample up to --nu unstained events in the scatter window (central 95 % FSC/SSC of the lymphocytes), linear values as Float32.
# Usage: python QN_01_build_page.py --gefaerbt <FCS folder> --ungefaerbt <FCS folder> --lauf "<name>" --fassung <name> --aus <page.html>
#   [--n 4000] [--nu 1500] [--start <JSON export of an earlier round>] [--panel NK]
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import argparse, base64, glob, json, os, re, time
import numpy as np, pandas as pd, flowio

HIER = os.path.dirname(os.path.abspath(__file__))
SPEKTREN = os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv")
CY05 = cfg.ref("NKT_THRESHOLDS")
KOF = 6000.0

p = argparse.ArgumentParser()
p.add_argument("--gefaerbt", required=True); p.add_argument("--ungefaerbt", required=True); p.add_argument("--lauf", required=True)
p.add_argument("--fassung", required=True); p.add_argument("--aus", required=True); p.add_argument("--n", type=int, default=3000)
p.add_argument("--nu", type=int, default=800); p.add_argument("--start", default=""); p.add_argument("--panel", default="NK")
# --kompakt = asinh-coded as Int16 (half the size, for many cells)
p.add_argument("--kompakt", action="store_true")
# --anonym = without donor codes and paths (sample name = well and tissue code only)
p.add_argument("--anonym", action="store_true")
# --roh = folder with the raw FCS files of the run (unstained F*.fcs) -> physical AF spectrum (median of the raw detectors); AF becomes adjustable
p.add_argument("--roh", default="")
# --gates = folder with manual gate membership (GS_01_mitglied; last gate = lymphocytes) with --run N; --g2p2 = FCS folder of version G2P2 for the debris rule
#   debris = Lineage bright (asinh > 1) & HLA-DR- (asinh <= 1) & CD45 < 0.25 x median CD45 of the T cells (CD3 asinh > 2), all from version G2P2
p.add_argument("--gates", default=""); p.add_argument("--run", type=int, default=0); p.add_argument("--g2p2", default="")
# --runs 1,2,3 = all runs on ONE page (common correction); paths may then contain {run}
p.add_argument("--runs", default="")
# --ausschluss = folder CL_01_mitglied (per sample Run<r>_<well>.npy: event, cluster, artefact) -> artefact clusters are left out
p.add_argument("--ausschluss", default="")
# --cluster = folder of CL_01 (CL_01_cluster.csv and CL_01_mitglied/) -> cluster per cell on the page, can be switched on and off;
#   marked: artefact (rule of CL_01) and sample-specific (>= 50 % of the sample-normalised cluster share from one sample, n >= 50); default: artefact clusters off
p.add_argument("--cluster", default="")
a = p.parse_args()
RUNS = [int(x) for x in a.runs.split(",")] if a.runs else [a.run]; MEHR = len(RUNS) > 1
fmt = lambda t, r: t.replace("{run}", str(r))

def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(fc.events, float), (-1, n)), columns=nm)

def tal_ssc(v):
    # minimum between the lymphocyte peak and 6.2
    h, e = np.histogram(v[(v > 4.0) & (v < 6.6)], bins=120); h = np.convolve(h, np.ones(7) / 7, "same"); m = (e[:-1] + e[1:]) / 2
    g = int(np.argmax(np.where((m >= 4.5) & (m <= 5.8), h, -1))); s = (m > m[g] + 0.1) & (m <= 6.2)
    return float(m[s][np.argmin(h[s])])

S = pd.read_csv(SPEKTREN, index_col=0); MARKER = list(S.index)
# physical reference spectra (maximum = 1) for the spectrum display with zero line, and laser assignment per detector/marker
SPN = S.values / S.values.max(1, keepdims=True)
DLAS = [re.match(r"^(DUV|UV|V|B|YG|R)CH", c).group(1) for c in S.columns]
PRIM = [DLAS[int(np.argmax(SPN[i]))] for i in range(len(MARKER))]
# AF spectrum from the unstained raw files: per file the median of the raw detectors of events in the central scatter window (25-75 % FSC/SSC), median over files, >= 0, maximum = 1
AFSP = None
if a.roh:
    zs = []
    for fr in [x for r in RUNS for x in sorted(glob.glob(os.path.join(fmt(a.roh, r), "F* Raw.fcs")))]:
        R = lese(fr); f_, s_ = R["FSC-A"].values, R["SSC-A"].values
        m = (f_ >= np.quantile(f_, .25)) & (f_ <= np.quantile(f_, .75)) & (s_ >= np.quantile(s_, .25)) & (s_ <= np.quantile(s_, .75))
        zs.append(np.median(R[list(S.columns)].values[m], axis=0))
    if zs:
        AFSP = np.clip(np.median(np.array(zs), axis=0), 0, None); AFSP = AFSP / AFSP.max()
SPA = np.vstack([SPN, AFSP]) if AFSP is not None else SPN
Sn = SPA / np.linalg.norm(SPA, axis=1, keepdims=True); COS = Sn @ Sn.T
PRIM_A = PRIM + ([DLAS[int(np.argmax(AFSP))]] if AFSP is not None else [])
MA = len(SPA)
# fluorochromes from the header of a template file (same order as MARKER, columns 7-39)
fk = flowio.FlowData(cfg.ref("NKT_TEMPLATE_FCS"), only_text=True).text
FLUOR = [fk[f"p{i}n"].replace("-A", "").strip("[] ") for i in range(7, 40)]
SW = pd.read_csv(CY05).set_index("marker")["schwelle"]
SCHWELLEN = {m: (float(SW[m]) if m in SW.index and np.isfinite(SW[m]) else None) for m in MARKER}
ANZEIGE = ["AF", "FSC-A", "SSC-A"]
SPALTEN = MARKER + ANZEIGE

rng = np.random.default_rng(20261020)
clz = []
werte, probe, lymph, uwerte, uprobe, proben, ereignis = [], [], [], [], [], [], []
for r in RUNS:
    for f in sorted(glob.glob(os.path.join(fmt(a.gefaerbt, r), "*.fcs"))):
        w = os.path.basename(f)[:3]; fu = glob.glob(os.path.join(fmt(a.ungefaerbt, r), f"F{w[1:]} *.fcs"))
        if len(fu) != 1:
            print("skipped (no unique unstained sample):", f); continue
        D, U = lese(f), lese(fu[0])
        ok = (D[MARKER].abs().max(1) < 5e6).values
        if a.gates:
            gm = glob.glob(os.path.join(a.gates, f"Run_{r}_*_gefärbt__{w} *.npy")); assert len(gm) == 1, (w, gm)
            G2 = lese(glob.glob(os.path.join(fmt(a.g2p2, r), f"{w} *.fcs"))[0]); mg = np.load(gm[0]); assert len(mg) == len(D) == len(G2) and np.allclose(G2["FSC-A"], D["FSC-A"])
            asg = lambda m: np.arcsinh(G2[m].values / KOF); tz = mg & (asg("CD3") > 2)
            tru = (asg("Lineage") > 1) & (asg("HLA-DR") <= 1) & (G2.CD45.values < 0.25 * np.median(G2.CD45.values[tz])) if tz.sum() >= 20 else np.zeros(len(D), bool)
            art = np.zeros(len(D), bool)
            if a.ausschluss:
                ca = np.load(os.path.join(a.ausschluss, f"Run{r}_{w}.npy")); assert mg[ca[:, 0]].all(), (r, w)
                art[ca[ca[:, 2] == 1, 0]] = True
            if a.cluster:
                lab = np.full(len(D), 255, np.int64); fz = os.path.join(a.cluster, "CL_01_mitglied", f"Run{r}_{w}.npy")
                if os.path.exists(fz):   # samples with < 50 cells were not clustered and are dropped below anyway
                    cz = np.load(fz); lab[cz[:, 0]] = cz[:, 1]
            c45 = mg & ok & ~tru & ~art; ly = c45.copy(); n_gate, n_tru, n_art = int(mg.sum()), int((mg & tru).sum()), int((mg & art & ~tru).sum())
            if c45.sum() < 50:
                print("skipped (< 50 in the manual gate):", f); continue
        else:
            c45 = (D.CD45 > np.quantile(U.CD45, .995)).values & ok
            ls = np.log10(np.clip(D["SSC-A"].values, 1, None))
            if c45.sum() < 50:
                print("skipped (< 50 CD45+):", f); continue
            ly = c45 & (ls <= tal_ssc(ls[c45]))
        idx = np.flatnonzero(c45); idx = np.sort(rng.choice(idx, min(a.n, len(idx)), replace=False))
        i = len(proben); name = os.path.basename(f)[:-4]; ad = re.search(r"_Ad([01])_", name)
        proben.append(dict(well=w, name=name, ad=("Ad" + ad.group(1)) if ad else "", n=int(len(idx)), cd45=int(c45.sum()), lymph=int(ly.sum()),
                           ungefaerbt=os.path.basename(fu[0])[:-4], run=r, label=(f"R{r} {w}" if MEHR else w),
                           quelle_g=os.path.abspath(os.path.dirname(f)), quelle_u=os.path.abspath(os.path.dirname(fu[0])), g2p2=os.path.abspath(fmt(a.g2p2, r)) if a.g2p2 else "", **(dict(n_gate=n_gate, n_truemmer=n_tru, n_artefakt=n_art) if a.gates else {})))
        if a.cluster:
            assert (lab[idx] != 255).all(), (r, w); clz.append(lab[idx].astype(np.uint8))
        werte.append(D[SPALTEN].values[idx].astype(np.float32)); probe.append(np.full(len(idx), i, np.uint8)); lymph.append(ly[idx].astype(np.uint8)); ereignis.append(idx.astype(np.uint32))
        L = D[ly] if ly.sum() >= 30 else D[c45]
        fl, fh = np.quantile(L["FSC-A"], [.025, .975]); sl, sh = np.quantile(L["SSC-A"], [.025, .975])
        ui = np.flatnonzero(U["FSC-A"].between(fl, fh).values & U["SSC-A"].between(sl, sh).values & (U[MARKER].abs().max(1) < 5e6).values)
        ui = np.sort(rng.choice(ui, min(a.nu, len(ui)), replace=False))
        uwerte.append(U[SPALTEN].values[ui].astype(np.float32)); uprobe.append(np.full(len(ui), i, np.uint8))
        print(f"R{r} {w}: {c45.sum()} CD45+, {ly.sum()} lymphocytes, selected {len(idx)}, unstained {len(ui)}")

b64 = lambda x: base64.b64encode(np.ascontiguousarray(x).tobytes()).decode()
kod = lambda x: b64(np.clip(np.round(np.arcsinh(x.astype(np.float64) / KOF) * 2048), -32767, 32767).astype("<i2")) if a.kompakt else b64(x.astype("<f4"))
X = np.vstack(werte); XU = np.vstack(uwerte)
CL_INFO = []
if a.cluster:
    B = pd.read_csv(os.path.join(a.cluster, "CL_01_cluster.csv"))
    fr = {}
    for f in sorted(glob.glob(os.path.join(a.cluster, "CL_01_mitglied", "Run*_E*.npy"))):
        cz = np.load(f); n = len(cz); lab = os.path.basename(f)[:-4].replace("Run", "R").replace("_", " ")
        for k, c in zip(*np.unique(cz[:, 1], return_counts=True)): fr.setdefault(int(k), {})[lab] = c / n
    for _, b in B.iterrows():   # iterrows: keeps column names with '-' accessible
        f_ = fr.get(int(b['cluster']), {}); tot = sum(f_.values()) or 1; top = max(f_, key=f_.get) if f_ else ""
        pos = [m for m in MARKER if SCHWELLEN.get(m) is not None and b.get("med_" + m, -9) > SCHWELLEN[m]]
        spez = bool(f_ and f_[top] / tot >= 0.5 and b['n'] >= 50)
        CL_INFO.append(dict(cluster=int(b['cluster']), n=int(b['n']), anteil_pct=round(float(b['anteil_pct']), 3), cd45_rel=round(float(b['cd45_rel']), 3), af_rel=round(float(b['af_rel']), 2),
                            neg3_pct=round(float(b['neg3_pct']), 1), top_probe=top, top_anteil=round(f_[top] / tot, 3) if f_ else 0, positiv=pos,
                            artefakt=bool(b['artefakt']), probenspezifisch=spez, voreinst_aus=bool(b['artefakt'])))
K0 = np.zeros((MA, MA)); NAMEN = MARKER + (["AF"] if MA > len(MARKER) else [])
if a.start:
    for e in json.load(open(a.start, encoding="utf-8"))["eintraege"]:
        if e["ziel"] == "AF":   # target AF cannot be adjusted
            continue
        K0[NAMEN.index(e["quelle"]), NAMEN.index(e["ziel"])] = float(e["k"])
DATEN = dict(lauf=a.lauf, fassung=a.fassung, panel=a.panel, erstellt=time.strftime("%Y-%m-%d %H:%M"), kofaktor=KOF,
             quelle_gefaerbt=os.path.abspath(a.gefaerbt), quelle_ungefaerbt=os.path.abspath(a.ungefaerbt), start=os.path.basename(a.start),
             marker=MARKER, fluor=FLUOR, spektren=np.round(SPA, 4).tolist(), roh=os.path.abspath(fmt(a.roh, RUNS[0])) if a.roh else "", roh_ordner=[os.path.abspath(fmt(a.roh, r)) for r in RUNS] if a.roh else [], spektren_det=list(S.columns), det_laser=DLAS, prim_laser=PRIM_A, af_regelbar=bool(MA > len(MARKER)), anzeige=ANZEIGE, schwellen=SCHWELLEN, cos=np.round(COS, 3).tolist(), K0=K0.tolist(), proben=proben,
             n=int(len(X)), ncol=len(SPALTEN), spalten=SPALTEN, kodierung="asinh_i16" if a.kompakt else "f32", werte=kod(X), ereignis=b64(np.concatenate(ereignis)), probe=b64(np.concatenate(probe)), lymph=b64(np.concatenate(lymph)),
             nu=int(len(XU)), uwerte=kod(XU), uprobe=b64(np.concatenate(uprobe)),
             auswahl=("nutzergate" if a.gates else "cd45_ssc"), ausschluss=os.path.abspath(a.ausschluss) if a.ausschluss else "", cluster_ordner=os.path.abspath(a.cluster) if a.cluster else "",
             cluster=b64(np.concatenate(clz)) if clz else "", cluster_info=CL_INFO, gates=os.path.abspath(a.gates) if a.gates else "", run=a.run, runs=RUNS, g2p2=os.path.abspath(a.g2p2) if a.g2p2 else "")
if a.anonym:
    for q in DATEN["proben"]:
        q["name"] = f"{q['label']} {q['ad']}"; q["ungefaerbt"] = "F" + q["well"][1:]
    DATEN["quelle_gefaerbt"] = DATEN["quelle_ungefaerbt"] = DATEN["roh"] = DATEN["gates"] = DATEN["g2p2"] = ""; DATEN["roh_ordner"] = []; DATEN["ausschluss"] = ""; DATEN["cluster_ordner"] = ""
    for c in DATEN["cluster_info"]:
        c["top_probe"] = c["top_probe"]   # run/well only, no donor codes
    for q in DATEN["proben"]:
        q["quelle_g"] = q["quelle_u"] = q["g2p2"] = ""
vorlage = open(os.path.join(HIER, "QN_page_template.html"), encoding="utf-8").read()
assert vorlage.count("/*__DATEN__*/null") == 1
html = vorlage.replace("/*__DATEN__*/null", json.dumps(DATEN, ensure_ascii=False))
os.makedirs(os.path.dirname(os.path.abspath(a.aus)), exist_ok=True)
open(a.aus, "w", encoding="utf-8").write(html)
print(f"written: {a.aus} ({os.path.getsize(a.aus) / 1e6:.1f} MB), {len(X)} cells, {len(XU)} unstained, {len(proben)} samples")
