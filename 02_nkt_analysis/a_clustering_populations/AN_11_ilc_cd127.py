# AN_11 - ILC defined by CD127 (c-kit is not used).
# ILC = CD3- Lin- CD127+ CD94- CD4-; ILC2 = CRTH2+; ILC3 NKp44+ = CRTH2- NKp44+; rest = CRTH2- NKp44- (ILC1 and NKp44- ILC3 cannot be separated).
# Thresholds per sample and version: 99.5 % of the paired unstained sample (scatter window) for CD127, CD94, CD4, CRTH2, NKp44, CD3; Lin- asinh <= 1.
# Denominator: all Lin- lymphocytes. Versions: FINAL_K and, as sensitivity, V7_187_DT3 and G2P2_187_DT. Paired tests (pairs of AN_04), Wilcoxon, BH per version.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
import glob, os, re
import numpy as np, pandas as pd, flowio
from scipy.stats import wilcoxon
H = cfg.stage("nkt_analysis"); V = cfg.DATA; G = cfg.stage("nkt_gating"); CLD = cfg.stage("nkt_artefacts")
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
P = pd.read_csv(os.path.join(H, "AN_02_proben.csv")); PA = pd.read_csv(os.path.join(H, "AN_04_paare.csv")); GZ = pd.read_csv(os.path.join(G, "GS_01_zahlen.csv"))
FAS = ["FINAL_K", "V7_187_DT3", "G2P2_187_DT"]; UM = ["CD127", "CD94", "CD4", "CRTH2", "NKp44", "CD3"]
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
def wilcox_wie_R(b, a):
    d = np.asarray(b, float) - np.asarray(a, float); dz = d[d != 0]
    if len(dz) == 0: return 1.0
    if len(dz) < 50 and len(np.unique(np.abs(dz))) == len(dz) and len(dz) == len(d): return wilcoxon(b, a, method="exact").pvalue
    return wilcoxon(b, a, zero_method="wilcox", correction=True, method="approx").pvalue
eins = lambda pat: sorted(glob.glob(pat))[0]; rows = []
for q in P.itertuples():
    g = GZ[GZ.gruppe.str.startswith(f"Run {q.run}") & GZ.gruppe.str.contains(" gefärbt") & GZ.datei.str.startswith(q.well)].iloc[0]
    ms = np.load(os.path.join(G, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", g.gruppe) + "__" + g.datei + ".npy"))
    ca = np.load(os.path.join(CLD, "CL_01_mitglied", f"Run{q.run}_{q.well}.npy")); art = np.zeros(len(ms), bool); art[ca[ca[:, 2] == 1, 0]] = True
    E = os.path.join(V, f"NK_Run_{q.run}_entmischt")
    for fa in FAS:
        X = lese(eins(os.path.join(E, "FCS", fa, q.well + " *.fcs")))[ms & ~art]; U = lese(eins(os.path.join(E, "FCS_ungefaerbt_B", fa, "F" + q.well[1:] + " *.fcs")))
        fq = np.quantile(X["FSC-A"], [.025, .975]); sq = np.quantile(X["SSC-A"], [.025, .975]); U = U[U["FSC-A"].between(*fq) & U["SSC-A"].between(*sq)]
        a = lambda df, m: np.arcsinh(df[m].values / 6000); t = {m: np.quantile(a(U, m), .995) for m in UM}; ps = lambda m: a(X, m) > t[m]
        lin = a(X, "Lineage") <= 1; # CD3- by the unstained sample only (no valley threshold)
        ilc = lin & ~ps("CD3") & ps("CD127") & ~ps("CD94") & ~ps("CD4")
        n = lin.sum(); r = dict(probe=q.probe, fassung=fa, n_lin=int(n), n_ilc=int(ilc.sum()))
        r["ILC gesamt"] = 100 * ilc.sum() / n; r["ILC2 (CRTH2+)"] = 100 * (ilc & ps("CRTH2")).sum() / n
        r["ILC3 NKp44+"] = 100 * (ilc & ~ps("CRTH2") & ps("NKp44")).sum() / n; r["ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)"] = 100 * (ilc & ~ps("CRTH2") & ~ps("NKp44")).sum() / n
        r["Anteil NKp44− CRTH2− an ILC"] = 100 * (ilc & ~ps("CRTH2") & ~ps("NKp44")).sum() / ilc.sum() if ilc.sum() >= 20 else np.nan
        rows.append(r)
R = pd.DataFrame(rows); R.to_csv(os.path.join(H, "AN_11_ilc_je_probe.csv"), index=False)
GR = ["ILC gesamt", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)", "Anteil NKp44− CRTH2− an ILC"]; st = []
for fa in FAS:
    Rf = R[R.fassung == fa].set_index("probe")
    for gr in GR:
        ok = [(x, y) for x, y in zip(PA.ad0, PA.ad1) if np.isfinite(Rf.loc[x, gr]) and np.isfinite(Rf.loc[y, gr])]
        a_ = np.array([Rf.loc[x, gr] for x, _ in ok]); b_ = np.array([Rf.loc[y, gr] for _, y in ok])
        st.append(dict(fassung=fa, groesse=gr, n_paare=len(ok), median_alle=Rf[gr].median(), median_ad0=np.median(a_), median_ad1=np.median(b_), ad1_hoeher=int((b_ > a_).sum()), p=wilcox_wie_R(b_, a_)))
S = pd.DataFrame(st); S["q_bh"] = np.concatenate([bh(S[S.fassung == fa].p) for fa in FAS]); S.to_csv(os.path.join(H, "AN_11_ilc_ad0_ad1.csv"), index=False)
pd.set_option("display.width", 220); print(S.round(3).to_string(index=False)); print(R.groupby("fassung").n_ilc.median())
