# AN_01 - cell selection and first clustering of the NK/T panel: version FINAL_K, manual gate (FlowJo, read by GS_01),
# without artefact clusters (CL_01), Lin- only (asinh(Lineage/6000) <= 1). FlowSOM (Python), 10x10, 25 metaclusters, seed 20261021,
# trained on a balanced sample (<= 2000 cells per sample), then all cells assigned. Features: 29 markers (without Lineage, Viability, CD45, NKp80), asinh(x/6000), z-standardised.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
for _d in ['AN_01_zuordnung']: _os.makedirs(_d, exist_ok=True)
import glob, os, re, json
import numpy as np, pandas as pd, anndata as ad, flowio, flowsom as fs
H = cfg.stage("nkt_analysis"); V = cfg.DATA; G = cfg.stage("nkt_gating"); CLD = cfg.stage("nkt_artefacts")
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
OHNE = ["Lineage", "Viability", "CD45", "NKp80"]; FEAT = [m for m in MK if m not in OHNE]
SEED, NPRO, LIN_MAX = 20261021, 2000, 1.0
P = pd.read_csv(os.path.join(G, "GS_01_zahlen.csv")); P = P[P.gruppe.str.contains(" gefärbt")]
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
proben, zellen = [], []
for z in P.itertuples():
    run = int(re.search(r"Run (\d)", z.gruppe).group(1)); w = z.datei[:3]
    fc = os.path.join(CLD, "CL_01_mitglied", f"Run{run}_{w}.npy")
    if not os.path.exists(fc): continue                      # < 50 cells, not clustered
    ca = np.load(fc); idx, art = ca[:, 0], ca[:, 2] == 1
    F = lese(glob.glob(os.path.join(V, f"NK_Run_{run}_entmischt", "FCS", "FINAL_K", w + " *.fcs"))[0])
    ms = np.load(os.path.join(G, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", z.gruppe) + "__" + z.datei + ".npy")); assert ms[idx].all() and ms.sum() == len(idx)
    A = np.arcsinh(F[MK].values[idx] / 6000); lin = A[:, MK.index("Lineage")] > LIN_MAX
    keep = ~art & ~lin; ad_ = re.search(r"_Ad([01])_", z.datei); spender = re.search(r"ID(\d{4})", z.datei)
    proben.append(dict(run=run, well=w, probe=f"R{run}_{w}", ad=("Ad" + ad_.group(1)) if ad_ else "", spender=spender.group(1) if spender else "",
                       n_gate=len(idx), n_artefakt=int(art.sum()), n_lin_pos=int((lin & ~art).sum()), n_analyse=int(keep.sum())))
    zellen.append(dict(probe=f"R{run}_{w}", ev=idx[keep], A=A[keep]))
# tissue and donor assignments from the local cohort file
for p_ in proben:
    p_["ad"] = cfg.tissue(p_["probe"], p_["ad"]); p_["spender"] = cfg.donor(p_["spender"])
Pd = pd.DataFrame(proben); Pd.to_csv(os.path.join(H, "AN_01_proben.csv"), index=False)
rng = np.random.default_rng(SEED); fi = [MK.index(m) for m in FEAT]
stich = np.vstack([c["A"][rng.choice(len(c["A"]), min(NPRO, len(c["A"])), replace=False)][:, fi] for c in zellen])
mu, sd = stich.mean(0), stich.std(0)
var = pd.DataFrame({"channel": FEAT, "marker": FEAT, "pnn": FEAT, "pns": FEAT}, index=FEAT)
fsom = fs.FlowSOM(ad.AnnData((stich - mu) / sd, var=var), n_clusters=25, cols_to_use=FEAT, xdim=10, ydim=10, seed=SEED)
os.makedirs(os.path.join(H, "AN_01_zuordnung"), exist_ok=True); alle = []
for c in zellen:
    g = fsom.new_data(ad.AnnData((c["A"][:, fi] - mu) / sd, var=var)).get_cell_data().obs
    node, meta = g["clustering"].values.astype(int), g["metaclustering"].values.astype(int)
    np.save(os.path.join(H, "AN_01_zuordnung", c["probe"] + ".npy"), np.column_stack([c["ev"], node, meta]).astype(np.int64))
    alle.append(pd.DataFrame(c["A"], columns=MK).assign(probe=c["probe"], meta=meta, node=node))
Z = pd.concat(alle, ignore_index=True)
pd.DataFrame({"merkmal": FEAT, "mu": mu, "sd": sd}).to_csv(os.path.join(H, "AN_01_skalierung.csv"), index=False)
med = Z.groupby("meta")[MK].median(); med["n"] = Z.groupby("meta").size(); med["anteil_pct"] = 100 * med.n / len(Z)
med.to_csv(os.path.join(H, "AN_01_metacluster_median.csv"))
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
pos = Z.groupby("meta").apply(lambda d: pd.Series({m: 100 * (d[m] > CY[m]).mean() for m in MK if m in CY and np.isfinite(CY[m])}))
pos.to_csv(os.path.join(H, "AN_01_metacluster_pos_pct.csv"))
H2 = Z.groupby(["probe", "meta"]).size().unstack(fill_value=0); H2.to_csv(os.path.join(H, "AN_01_anzahl_je_probe.csv"))
print(f"samples {len(Pd)}, cells analysed {len(Z)} (Gate {Pd.n_gate.sum()}, artefacts {Pd.n_artefakt.sum()}, Lin+ {Pd.n_lin_pos.sum()}); Training {len(stich)}")
