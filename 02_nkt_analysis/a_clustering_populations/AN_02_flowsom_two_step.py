# AN_02 - two-level clustering: FINAL_K, manual gate, without artefact clusters, Lin- (as AN_01);
# samples with >= 300 evaluable cells; level T = CD3+ (asinh > threshold), level N = CD3- (NK/ILC/other).
# Features without Lineage, Viability, CD45, NKp80 (unreliable channel), FOXP3, CXCR5, CD223, granzyme B (affected by the FOXP3 artefact) and CD3 (defines the level).
# FlowSOM 10x10, metaclusters T 20 / N 15, seed 20261021, balanced training (T <= 1500, N <= 600 cells per sample), z-standardised; all cells assigned.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
for _d in ['AN_01_zuordnung']: _os.makedirs(_d, exist_ok=True)
import glob, os, re
import numpy as np, pandas as pd, anndata as ad, flowio, flowsom as fs
H = cfg.stage("nkt_analysis"); V = cfg.DATA
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
FOX = ["FOXP3", "CXCR5", "CD223", "GranzymeB"]; OHNE = ["Lineage", "Viability", "CD45", "NKp80", "CD3"] + FOX
FEAT = [m for m in MK if m not in OHNE]; FOX_PROBEN = cfg.artefact_samples(); SEED, NMIN = 20261021, 300
P = pd.read_csv(os.path.join(H, "AN_01_proben.csv")); P = P[P.n_analyse >= NMIN].reset_index(drop=True)
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
Z = []
for p in P.itertuples():
    z = np.load(os.path.join(H, "AN_01_zuordnung", p.probe + ".npy"))
    F = lese(glob.glob(os.path.join(V, f"NK_Run_{p.run}_entmischt", "FCS", "FINAL_K", p.well + " *.fcs"))[0]).iloc[z[:, 0]]
    A = pd.DataFrame(np.arcsinh(F[MK].values / 6000), columns=MK); A["ev"] = z[:, 0]; A["probe"] = p.probe
    A["ebene"] = np.where(A.CD3 > CY["CD3"], "T", "N"); Z.append(A)
Z = pd.concat(Z, ignore_index=True); rng = np.random.default_rng(SEED); var = pd.DataFrame({"channel": FEAT, "marker": FEAT, "pnn": FEAT, "pns": FEAT}, index=FEAT)
Z["meta"] = ""; Z["node"] = -1
for eb, nmax, ncl in (("T", 1500, 20), ("N", 600, 15)):
    S = Z[Z.ebene == eb]
    stich = pd.concat([d.sample(min(nmax, len(d)), random_state=SEED) for _, d in S.groupby("probe")])[FEAT].values
    mu, sd = stich.mean(0), stich.std(0)
    f = fs.FlowSOM(ad.AnnData((stich - mu) / sd, var=var), n_clusters=ncl, cols_to_use=FEAT, xdim=10, ydim=10, seed=SEED)
    o = f.new_data(ad.AnnData((S[FEAT].values - mu) / sd, var=var)).get_cell_data().obs
    Z.loc[S.index, "meta"] = [f"{eb}{int(m):02d}" for m in o["metaclustering"].values]; Z.loc[S.index, "node"] = o["clustering"].values.astype(int)
    pd.DataFrame({"merkmal": FEAT, "mu": mu, "sd": sd}).to_csv(os.path.join(H, f"AN_02_skalierung_{eb}.csv"), index=False)
    print(eb, "Zellen", len(S), "Training", len(stich))
Z[["probe", "ev", "ebene", "node", "meta"]].to_csv(os.path.join(H, "AN_02_zuordnung.csv.gz"), index=False)
sauber = ~Z.probe.isin(FOX_PROBEN)
med = Z.groupby("meta")[MK].median(); med["n"] = Z.groupby("meta").size()
med["anteil_ebene_pct"] = [100 * med.n[m] / (Z.ebene == m[0]).sum() for m in med.index]
pos = pd.DataFrame({m: Z.groupby("meta")[m].apply(lambda v: 100 * (v > CY[m]).mean()) for m in MK if m in CY and np.isfinite(CY[m]) and m not in FOX})
for m in FOX: pos[m + "_sauber"] = Z[sauber].groupby("meta")[m].apply(lambda v: 100 * (v > CY[m]).mean())
konz = Z.groupby("meta").probe.apply(lambda p: (p.value_counts(normalize=True) / Z.probe.value_counts(normalize=True)).pipe(lambda r: r / r.sum()).max())
pos["top_probe_anteil"] = 100 * konz; pos["anteil_ebene_pct"] = med.anteil_ebene_pct
pos.to_csv(os.path.join(H, "AN_02_metacluster_pos_pct.csv")); med.to_csv(os.path.join(H, "AN_02_metacluster_median.csv"))
Z.groupby(["probe", "meta"]).size().unstack(fill_value=0).to_csv(os.path.join(H, "AN_02_anzahl_je_probe.csv"))
P.to_csv(os.path.join(H, "AN_02_proben.csv"), index=False); print("Proben", len(P), "Zellen", len(Z))
