# NB_01 - B-like cells, other Lin+ cells and Tfh-like CD4 cells per sample (version FINAL_K, cell selection as AN_05).
# Output NB_01_je_probe.csv.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_bcells"))
import glob, os, re
import numpy as np, pandas as pd, flowio

H = cfg.stage("nkt_bcells"); V = cfg.DATA
A_DIR = cfg.stage("nkt_analysis"); G = cfg.stage("nkt_gating"); CLD = cfg.stage("nkt_artefacts")
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
P = pd.read_csv(os.path.join(A_DIR, "AN_02_proben.csv"), dtype={"spender": str})
GZ = pd.read_csv(os.path.join(G, "GS_01_zahlen.csv"))
FOX = set(open(os.path.join(A_DIR, "AN_01b_foxp3_proben.txt")).read().split())

def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)

rows = []
for q in P.itertuples():
    g = GZ[GZ.gruppe.str.startswith(f"Run {q.run}") & GZ.gruppe.str.contains(" gefärbt") & GZ.datei.str.startswith(q.well)].iloc[0]
    ms = np.load(os.path.join(G, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", g.gruppe) + "__" + g.datei + ".npy"))
    ca = np.load(os.path.join(CLD, "CL_01_mitglied", f"Run{q.run}_{q.well}.npy")); art = np.zeros(len(ms), bool); art[ca[ca[:, 2] == 1, 0]] = True
    F = lese(glob.glob(os.path.join(V, f"NK_Run_{q.run}_entmischt", "FCS", "FINAL_K", q.well + " *.fcs"))[0])
    A = pd.DataFrame(np.arcsinh(F[MK].values / 6000), columns=MK)[ms & ~art].reset_index(drop=True)
    pos = lambda m: (A[m] > CY[m]).values
    lin = (A.Lineage > 1.0).values; cd3 = pos("CD3"); dr = pos("HLA-DR")
    b = lin & dr & ~cd3; lneg = ~lin
    t = lneg & cd3; cd4 = t & pos("CD4") & ~pos("CD8a")
    cd45_t = np.median(A.CD45.values[t]) if t.sum() else np.nan
    r = dict(probe=q.probe, run=q.run, spender=q.spender, ad=q.ad, n_gate_ohne_art=int(len(A)), n_lin_neg=int(lneg.sum()), n_lin_pos=int(lin.sum()),
             n_b_aehnlich=int(b.sum()), n_lin_pos_andere=int((lin & ~b).sum()), n_T=int(t.sum()), n_cd4=int(cd4.sum()),
             cd45_b_zu_T=float(np.median(A.CD45.values[b]) / cd45_t) if b.sum() >= 10 else np.nan,
             cd45_linandere_zu_T=float(np.median(A.CD45.values[lin & ~b]) / cd45_t) if (lin & ~b).sum() >= 10 else np.nan)
    assert r["n_lin_neg"] == q.n_analyse, (q.probe, r["n_lin_neg"], q.n_analyse)
    if q.probe not in FOX and cd4.sum() >= 20:
        r["cxcr5_pct_cd4"] = 100 * (cd4 & pos("CXCR5")).sum() / cd4.sum()
        r["cxcr5_pd1_pct_cd4"] = 100 * (cd4 & pos("CXCR5") & pos("PD-1")).sum() / cd4.sum()
    rows.append(r)
R = pd.DataFrame(rows)
R["L3"] = R.n_lin_neg + R.n_b_aehnlich
R["b_pct_L3"] = 100 * R.n_b_aehnlich / R.L3
R["b_pct_L2"] = 100 * R.n_b_aehnlich / R.n_gate_ohne_art
R["linandere_pct_L2"] = 100 * R.n_lin_pos_andere / R.n_gate_ohne_art
R.to_csv(os.path.join(H, "NB_01_je_probe.csv"), index=False)
pd.set_option("display.width", 220)
print(R[["b_pct_L3", "linandere_pct_L2", "cd45_b_zu_T", "cxcr5_pct_cd4"]].describe().round(2).to_string())
for s in (2, 5, 10):
    print(f"B ≥ {s} % L3: {int((R.b_pct_L3 >= s).sum())} samples")
