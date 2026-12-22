# AN_03 - metaclusters: FlowSOM nodes of AN_02 are kept and merged by Ward linkage (scipy) of the node medians of the features
# (z-standardised over cells), because the consensus metaclusters of AN_02 can mix CD4 and CD8 nodes.
# Output: AN_03_zuordnung.csv.gz (sample, event, level, node, meta), phenotype tables; k per level as argument (default T 24, N 16).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
import glob, os, sys
import numpy as np, pandas as pd, flowio
from scipy.cluster.hierarchy import linkage, fcluster
H = cfg.stage("nkt_analysis"); V = cfg.DATA
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
KT, KN = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (24, 16)
FOX = ["FOXP3", "CXCR5", "CD223", "GranzymeB"]; FOX_PROBEN = cfg.artefact_samples()
Z = pd.read_csv(os.path.join(H, "AN_02_zuordnung.csv.gz")); P = pd.read_csv(os.path.join(H, "AN_02_proben.csv"))
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
A = []
for p in P.itertuples():
    zz = Z[Z.probe == p.probe]; F = lese(glob.glob(os.path.join(V, f"NK_Run_{p.run}_entmischt", "FCS", "FINAL_K", p.well + " *.fcs"))[0]).iloc[zz.ev.values]
    A.append(pd.DataFrame(np.arcsinh(F[MK].values / 6000), columns=MK, index=zz.index))
A = pd.concat(A).loc[Z.index]
for eb, k in (("T", KT), ("N", KN)):
    feat = pd.read_csv(os.path.join(H, f"AN_02_skalierung_{eb}.csv")); f, sd = list(feat.merkmal), feat.sd.values
    m = Z.ebene == eb; codes = A[m].groupby(Z.node[m])[f].median() / sd
    lab = fcluster(linkage(codes.values, "ward"), k, "maxclust")
    Z.loc[m, "meta"] = [f"{eb}{lab[list(codes.index).index(n)]:02d}" for n in Z.node[m]]
Z.to_csv(os.path.join(H, "AN_03_zuordnung.csv.gz"), index=False)
sauber = ~Z.probe.isin(FOX_PROBEN)
pos = pd.DataFrame({mk: A.groupby(Z.meta)[mk].apply(lambda v: 100 * (v > CY[mk]).mean()) for mk in MK if mk in CY and np.isfinite(CY[mk]) and mk not in FOX})
for mk in FOX: pos[mk + "_sauber"] = A[sauber].groupby(Z.meta[sauber])[mk].apply(lambda v: 100 * (v > CY[mk]).mean())
pos["NKp80_median"] = A.groupby(Z.meta)["NKp80"].median()
n = Z.groupby("meta").size(); pos["anteil_ebene_pct"] = [100 * n[mm] / (Z.ebene == mm[0]).sum() for mm in pos.index]
konz = Z.groupby("meta").probe.apply(lambda p: (p.value_counts(normalize=True) / Z.probe.value_counts(normalize=True)).pipe(lambda r: r / r.sum()).max()); pos["top_probe_anteil"] = 100 * konz
pos.to_csv(os.path.join(H, "AN_03_metacluster_pos_pct.csv")); A.groupby(Z.meta).median().to_csv(os.path.join(H, "AN_03_metacluster_median.csv"))
Z.groupby(["probe", "meta"]).size().unstack(fill_value=0).to_csv(os.path.join(H, "AN_03_anzahl_je_probe.csv"))
cols = ["anteil_ebene_pct", "top_probe_anteil", "TCRgd", "CD4", "CD8a", "CD56", "CD94", "NKp44", "c-kit", "CD127", "CRTH2", "CD25", "FOXP3_sauber", "CD45RA", "CD45RO", "CD69", "CD103", "CD49a", "GranzymeB_sauber", "HLA-DR", "PD-1", "TIM-3", "CD39", "CD38", "CD278", "TIGIT"]
T = pos[cols].round(0).astype(int); T.columns = [c.replace("_sauber", "*").replace("anteil_ebene_pct", "Ant%").replace("top_probe_anteil", "Top%") for c in T.columns]
pd.set_option("display.width", 330); pd.set_option("display.max_columns", 40); print(T.to_string())
