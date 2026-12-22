# NF_06 - composition of "B-like" cells (Lin+ HLA-DR+ CD3-). The lineage cocktail contains B-cell, myeloid and progenitor markers but no CD3,
# so that these cells can include B cells, monocytes and dendritic cells. Descriptive: share of CD4+ among B-like cells per sample.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_final"))
import glob, os, re
import numpy as np, pandas as pd, flowio
H = cfg.stage("nkt_final"); V = cfg.DATA
A_DIR = cfg.stage("nkt_analysis"); G = cfg.stage("nkt_gating"); CLD = cfg.stage("nkt_artefacts")
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
P = pd.read_csv(os.path.join(A_DIR, "AN_02_proben.csv")); GZ = pd.read_csv(os.path.join(G, "GS_01_zahlen.csv"))
P = cfg.drop_excluded(P)
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
rows = []
for q in P.itertuples():
    g = GZ[GZ.gruppe.str.startswith(f"Run {q.run}") & GZ.gruppe.str.contains(" gefärbt") & GZ.datei.str.startswith(q.well)].iloc[0]
    ms = np.load(os.path.join(G, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", g.gruppe) + "__" + g.datei + ".npy"))
    ca = np.load(os.path.join(CLD, "CL_01_mitglied", f"Run{q.run}_{q.well}.npy")); art = np.zeros(len(ms), bool); art[ca[ca[:, 2] == 1, 0]] = True
    F = lese(glob.glob(os.path.join(V, f"NK_Run_{q.run}_entmischt", "FCS", "FINAL_K", q.well + " *.fcs"))[0])
    Z = np.arcsinh(F[["Lineage", "CD3", "HLA-DR", "CD4", "CD45"]][ms & ~art] / 6000)
    b = (Z.Lineage > 1).values & (Z["HLA-DR"] > CY["HLA-DR"]).values & ~(Z.CD3 > CY["CD3"]).values
    t = (Z.Lineage <= 1).values & (Z.CD3 > CY["CD3"]).values
    rows.append(dict(probe=q.probe, n_b=int(b.sum()), cd4pos_pct_b=100 * float((Z.CD4.values[b] > CY["CD4"]).mean()) if b.sum() else np.nan,
                     cd4pos_pct_T=100 * float((Z.CD4.values[t] > CY["CD4"]).mean())))
R = pd.DataFrame(rows); R.to_csv(os.path.join(H, "NF_06_b_aehnlich_cd4.csv"), index=False)
NF = pd.read_csv(os.path.join(H, "NF_01_je_probe.csv")).set_index("probe"); R["follikel"] = R.probe.map(NF.follikel_verdacht)
assert (R.n_b.values == NF.loc[R.probe, "n_b_aehnlich"].values).all()
w = R[R.n_b >= 20]
print("samples with >= 20 B-like cells:", len(w), "| CD4+ among B-like: median %.1f %% (IQR %.1f-%.1f) | follicle-suspect samples: %s | T cells CD4+ median %.1f %%" % (
    w.cd4pos_pct_b.median(), w.cd4pos_pct_b.quantile(.25), w.cd4pos_pct_b.quantile(.75), w[w.follikel].cd4pos_pct_b.round(1).tolist(), R.cd4pos_pct_T.median()))
