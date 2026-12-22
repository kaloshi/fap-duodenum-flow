# CL_01 - artefact clusters over all NK/T runs: events in the manual gate (lymphocytes), version FINAL.
# k-means (k = 60, n_init = 4, fixed seed) on a balanced sample (up to 1500 cells per sample); features: asinh(x/6000) of all 33 markers and AF, log10 FSC-A/SSC-A, z-standardised.
# Per cluster (medians of the events): CD45 and AF relative to the T-cell median of the same sample, share of cells with >= 3 markers < -1 (asinh).
# Artefact if  neg3 >= 20 %  OR  (CD45 < 0.35 x T  AND  AF > 3 x T)  OR  CD45 < 0.2 x T.
# Then EVERY event in the manual gate is assigned to the nearest centre -> CL_01_mitglied/Run<r>_<well>.npy (event, cluster, artefact); centres and scaling as CSV for R.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_artefacts"))
for _d in ['CL_01_mitglied']: _os.makedirs(_d, exist_ok=True)
import glob, os, re
import numpy as np, pandas as pd, flowio
from sklearn.cluster import KMeans
H = cfg.stage("nkt_artefacts"); V = cfg.DATA; G = cfg.stage("nkt_gating")
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
FEAT = MK + ["AF", "FSC-A", "SSC-A"]; KCL, NPRO, SEED = 60, 1500, 20261021
P = pd.read_csv(os.path.join(G, "GS_01_zahlen.csv")); P = P[P.gruppe.str.contains(" gefärbt")]
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
def merkmale(F):
    Z = np.column_stack([np.arcsinh(F[m].values / 6000) for m in MK + ["AF"]] + [np.log10(np.clip(F[c].values, 1, None)) for c in ("FSC-A", "SSC-A")])
    return Z
proben = []
for z in P.itertuples():
    run = int(re.search(r"Run (\d)", z.gruppe).group(1)); w = z.datei[:3]
    ms = np.load(os.path.join(G, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", z.gruppe) + "__" + z.datei + ".npy"))
    F = lese(glob.glob(os.path.join(V, f"NK_Run_{run}_entmischt", "FCS", "FINAL", w + " *.fcs"))[0])
    idx = np.flatnonzero(ms)
    if len(idx) < 50: continue
    Fg = F.iloc[idx].reset_index(drop=True); A = np.arcsinh(Fg[MK].values / 6000)
    t = A[:, MK.index("CD3")] > 2
    if t.sum() < 20: t = np.ones(len(Fg), bool)
    proben.append(dict(run=run, well=w, idx=idx, Z=merkmale(Fg), c45=Fg.CD45.values / np.median(Fg.CD45.values[t]),
                       afr=Fg.AF.values / np.median(Fg.AF.values[t]), neg3=(A < -1).sum(1) >= 3))
rng = np.random.default_rng(SEED)
stich = np.vstack([p["Z"][rng.choice(len(p["Z"]), min(NPRO, len(p["Z"])), replace=False)] for p in proben])
mu, sd = stich.mean(0), stich.std(0); sd[sd == 0] = 1
km = KMeans(n_clusters=KCL, n_init=4, random_state=SEED).fit((stich - mu) / sd)
C = km.cluster_centers_
def zuordnen(Z):
    Zs = (Z - mu) / sd; d = (Zs ** 2).sum(1)[:, None] - 2 * Zs @ C.T + (C ** 2).sum(1)[None, :]
    return d.argmin(1)
for p in proben: p["cl"] = zuordnen(p["Z"])
cl = np.concatenate([p["cl"] for p in proben]); c45 = np.concatenate([p["c45"] for p in proben]); afr = np.concatenate([p["afr"] for p in proben])
neg3 = np.concatenate([p["neg3"] for p in proben]); runs = np.concatenate([np.full(len(p["cl"]), p["run"]) for p in proben])
Zall = np.vstack([p["Z"] for p in proben])
B = []
for k in range(KCL):
    m = cl == k
    B.append(dict(cluster=k, n=int(m.sum()), anteil_pct=100 * m.mean(), cd45_rel=float(np.median(c45[m])), af_rel=float(np.median(afr[m])), neg3_pct=100 * float(neg3[m].mean()),
                  **{f"run{r}_pct": 100 * float((m & (runs == r)).sum() / (runs == r).sum()) for r in sorted(set(runs))},
                  **{f"med_{f}": float(np.median(Zall[m, j])) for j, f in enumerate(FEAT)}))
B = pd.DataFrame(B)
# CD45-low clusters (median < 0.2 x T of the same sample) are not lymphocytes
# (small events without AF and markers, CD38-high plasma-cell-like events, HLA-DR+ CD45- epithelial or fragment-like events).
B["grund"] = np.where(B.neg3_pct >= 20, "neg3", np.where((B.cd45_rel < 0.35) & (B.af_rel > 3), "CD45 niedrig + AF hoch", np.where(B.cd45_rel < 0.2, "CD45 < 0,2 × T", "")))
B["artefakt"] = B.grund != ""
B.to_csv(os.path.join(H, "CL_01_cluster.csv"), index=False)
pd.DataFrame(C * sd + mu, columns=FEAT).to_csv(os.path.join(H, "CL_01_zentren_roh.csv"), index_label="cluster")
pd.DataFrame({"merkmal": FEAT, "mu": mu, "sd": sd}).to_csv(os.path.join(H, "CL_01_skalierung.csv"), index=False)
os.makedirs(os.path.join(H, "CL_01_mitglied"), exist_ok=True)
art = set(B.cluster[B.artefakt])
zeilen = []
for p in proben:
    flag = np.zeros(len(p["idx"]) and int(p["idx"].max()) + 1 or 0, bool)
    a = np.isin(p["cl"], list(art))
    np.save(os.path.join(H, "CL_01_mitglied", f"Run{p['run']}_{p['well']}.npy"), np.column_stack([p["idx"], p["cl"], a]).astype(np.int64))
    zeilen.append(dict(run=p["run"], well=p["well"], n_gate=len(p["idx"]), n_artefakt=int(a.sum()), artefakt_pct=100 * a.mean()))
Z = pd.DataFrame(zeilen); Z.to_csv(os.path.join(H, "CL_01_je_probe.csv"), index=False)
pd.set_option("display.width", 220)
print(B[B.artefakt][["cluster", "n", "anteil_pct", "cd45_rel", "af_rel", "neg3_pct"] + [f"run{r}_pct" for r in sorted(set(runs))]].round(2).to_string(index=False))
print(f"\nartefact clusters: {len(art)} of {KCL}; cells: {int(np.isin(cl, list(art)).sum())} of {len(cl)} ({100*np.isin(cl, list(art)).mean():.1f} %)")
print("per run %:", Z.groupby("run").apply(lambda d: 100 * d.n_artefakt.sum() / d.n_gate.sum()).round(2).to_dict())
print(f"captured: cells with >= 3 strongly negative markers {100*(np.isin(cl, list(art)) & neg3).sum()/neg3.sum():.1f} %")
