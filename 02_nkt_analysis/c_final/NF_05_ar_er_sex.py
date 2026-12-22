# NF_05 - AR/ER data check (descriptive): androgen and estrogen receptor per sample in FINAL (without K) and FINAL_K, T cells and CD3- Lin- cells; by sex.
# Cell selection as NB_01/AN_05 (manual gate, without artefact clusters, Lin-).
# Positivity threshold per sample and version: 99.5th percentile of the paired unstained sample (half B, scatter window 2.5-97.5 % of the stained sample) as AN_08.
# Output NF_05_je_probe.csv, NF_05_geschlecht.csv.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_final"))
import glob
import os
import re
import numpy as np
import pandas as pd
import flowio
from scipy.stats import mannwhitneyu, spearmanr

H = cfg.stage("nkt_final")
V = cfg.DATA
A_DIR = cfg.stage("nkt_analysis")
G = cfg.stage("nkt_gating")
CLD = cfg.stage("nkt_artefacts")
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
P = pd.read_csv(os.path.join(A_DIR, "AN_02_proben.csv"), dtype={"spender": str})
P["spender"] = P.spender.str.zfill(4)
P = cfg.drop_excluded(P)
SEX = pd.read_csv(os.path.join(A_DIR, "AN_24_je_probe.csv")).set_index("probe").sex
GZ = pd.read_csv(os.path.join(G, "GS_01_zahlen.csv"))
MK = ["AndrogenR", "EstrogenR"]


def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True)
    n = int(d.text["par"])
    nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)


rows = []
for q in P.itertuples():
    g = GZ[GZ.gruppe.str.startswith(f"Run {q.run}") & GZ.gruppe.str.contains(" gefärbt") & GZ.datei.str.startswith(q.well)].iloc[0]
    ms = np.load(os.path.join(G, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", g.gruppe) + "__" + g.datei + ".npy"))
    ca = np.load(os.path.join(CLD, "CL_01_mitglied", f"Run{q.run}_{q.well}.npy"))
    art = np.zeros(len(ms), bool)
    art[ca[ca[:, 2] == 1, 0]] = True
    E = os.path.join(V, f"NK_Run_{q.run}_entmischt")
    FK = lese(glob.glob(os.path.join(E, "FCS", "FINAL_K", q.well + " *.fcs"))[0])
    sel = ms & ~art & (np.arcsinh(FK.Lineage.values / 6000) <= 1.0)
    t = np.arcsinh(FK.CD3.values / 6000)[sel] > CY["CD3"]
    fq = np.quantile(FK["FSC-A"], [.025, .975])
    sq = np.quantile(FK["SSC-A"], [.025, .975])
    for fs in ["FINAL", "FINAL_K"]:
        F = FK if fs == "FINAL_K" else lese(glob.glob(os.path.join(E, "FCS", fs, q.well + " *.fcs"))[0])
        assert len(F) == len(FK)
        U = lese(glob.glob(os.path.join(E, "FCS_ungefaerbt_B", fs, "F" + q.well[1:] + " *.fcs"))[0])
        U = U[U["FSC-A"].between(*fq) & U["SSC-A"].between(*sq)]
        r = dict(probe=q.probe, run=q.run, ad=q.ad, sex=SEX[q.probe], fassung=fs, n_T=int(t.sum()), n_N=int((~t).sum()))
        Z = {m: np.arcsinh(F[m].values / 6000)[sel] for m in MK}
        for m in MK:
            thr = float(np.quantile(np.arcsinh(U[m].values / 6000), .995))
            r[f"{m}_schwelle_U995"] = thr
            for zn, zm in [("T", t), ("CD3neg", ~t)]:
                r[f"{m}_median_{zn}"] = float(np.median(Z[m][zm]))
                r[f"{m}_pos_{zn}"] = float(100 * (Z[m][zm] > thr).mean())
        r["rho_AR_ER_T"] = float(spearmanr(Z["AndrogenR"][t], Z["EstrogenR"][t])[0])
        rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(os.path.join(H, "NF_05_je_probe.csv"), index=False)
# comparison by sex: normal mucosa, one sample per donor
out = []
for fs in ["FINAL", "FINAL_K"]:
    d = R[(R.fassung == fs) & (R.ad == "Ad0")]
    for c in [c for c in R.columns if c.startswith(("AndrogenR_median", "AndrogenR_pos", "EstrogenR_median", "EstrogenR_pos")) or c == "rho_AR_ER_T"]:
        w, m_ = d[d.sex == "w"][c], d[d.sex == "m"][c]
        out.append(dict(fassung=fs, kennwert=c, n_w=len(w), n_m=len(m_), median_w=w.median(), median_m=m_.median(),
                        p_mw=mannwhitneyu(w, m_, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue))
O = pd.DataFrame(out)
O.to_csv(os.path.join(H, "NF_05_geschlecht.csv"), index=False)
pd.set_option("display.width", 250)
print(O.round(4).to_string(index=False))
print(R.groupby("fassung")[["rho_AR_ER_T", "AndrogenR_pos_T", "EstrogenR_pos_T"]].median().round(3).to_string())
