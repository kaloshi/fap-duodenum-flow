# AN_05 - populations without clustering, by fixed thresholds (asinh/6000): same cells as AN_01/02 (manual gate, without artefact clusters, Lin-, >= 300 cells);
# T = CD3+, N = CD3-. Percentages per sample; normal vs adenoma paired (pairs of AN_04), Wilcoxon and BH. Second implementation in R: AN_R05.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
import glob, os, re
import numpy as np, pandas as pd, flowio
from scipy.stats import wilcoxon

def wilcox_wie_R(b, a):
    """Paired Wilcoxon test as R wilcox.test(paired = TRUE): exact without zeros/ties (n < 50), otherwise normal approximation with continuity correction."""
    d = np.asarray(b, float) - np.asarray(a, float); dz = d[d != 0]
    if len(dz) == 0: return 1.0
    bindungen = len(np.unique(np.abs(dz))) < len(dz)
    if len(dz) < 50 and not bindungen and len(dz) == len(d): return wilcoxon(b, a, method="exact").pvalue
    return wilcoxon(b, a, zero_method="wilcox", correction=True, method="approx").pvalue
H = cfg.stage("nkt_analysis"); V = cfg.DATA; G = cfg.stage("nkt_gating"); CLD = cfg.stage("nkt_artefacts")
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
P = pd.read_csv(os.path.join(H, "AN_02_proben.csv")); PA = pd.read_csv(os.path.join(H, "AN_04_paare.csv"))
GZ = pd.read_csv(os.path.join(G, "GS_01_zahlen.csv"))
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
POP = {  # (Ebene, Bedingung)
    "T_CD4": ("T", lambda a, p: p("CD4") & ~p("CD8a")), "T_CD8": ("T", lambda a, p: p("CD8a") & ~p("CD4")), "T_gd": ("T", lambda a, p: p("TCRgd")),
    "T_CD8_TRM_CD69_CD103": ("T", lambda a, p: p("CD8a") & ~p("CD4") & p("CD69") & p("CD103")), "T_CD4_TRM_CD69_CD103": ("T", lambda a, p: p("CD4") & ~p("CD8a") & p("CD69") & p("CD103")),
    "T_CD8_CD94": ("T", lambda a, p: p("CD8a") & p("CD94")), "T_CD56": ("T", lambda a, p: p("CD56")),
    "N_CD69_CD103": ("N", lambda a, p: p("CD69") & p("CD103")), "N_NK_CD56_oder_CD94": ("N", lambda a, p: p("CD56") | p("CD94")),
    "N_ILC3_ckit_NKp44": ("N", lambda a, p: p("c-kit") & p("NKp44")), "N_ILC2_CRTH2": ("N", lambda a, p: p("CRTH2"))}
rows = []
for q in P.itertuples():
    g = GZ[GZ.gruppe.str.startswith(f"Run {q.run}") & GZ.gruppe.str.contains(" gefärbt") & GZ.datei.str.startswith(q.well)].iloc[0]
    ms = np.load(os.path.join(G, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", g.gruppe) + "__" + g.datei + ".npy"))
    ca = np.load(os.path.join(CLD, "CL_01_mitglied", f"Run{q.run}_{q.well}.npy")); art = np.zeros(len(ms), bool); art[ca[ca[:, 2] == 1, 0]] = True
    F = lese(glob.glob(os.path.join(V, f"NK_Run_{q.run}_entmischt", "FCS", "FINAL_K", q.well + " *.fcs"))[0])
    A = np.arcsinh(F.iloc[:, 7:41] / 6000); sel = ms & ~art & (A.Lineage.values <= 1.0)
    A = A[sel]; pos = lambda m: (A[m] > CY[m]).values; t = pos("CD3")
    r = dict(probe=q.probe, n=int(sel.sum()), n_T=int(t.sum()), n_N=int((~t).sum()))
    for name, (eb, f) in POP.items():
        m = f(A, pos); basis = t if eb == "T" else ~t; r[name] = 100 * (m & basis).sum() / basis.sum()
    rows.append(r)
R = pd.DataFrame(rows).set_index("probe"); R.to_csv(os.path.join(H, "AN_05_populationen_je_probe.csv"))
st = []
for name in POP:
    a = R.loc[PA.ad0, name].values; b = R.loc[PA.ad1, name].values
    st.append(dict(population=name, n_paare=len(PA), median_ad0=np.median(a), median_ad1=np.median(b), median_diff=np.median(b - a), ad1_hoeher=int((b > a).sum()), p=wilcox_wie_R(b, a)))
S = pd.DataFrame(st); S["q_bh"] = bh(S.p); S.to_csv(os.path.join(H, "AN_05_ad0_ad1_populationen.csv"), index=False)
pd.set_option("display.width", 200); print(S.round(4).to_string(index=False)); print("cells total", R.n.sum())
