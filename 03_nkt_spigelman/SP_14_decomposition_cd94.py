# SP_14 - decomposition of IE-TRM by CD94 within the CD8 Trm.
# Mixture thresholds per run from AN_24 (fixed).
# Groups G1 CD94+ CD39+ CD103high (= IE-TRM), G2 CD94- CD39+ CD103high, G3 other CD94+, G4 other CD94-; sums S_DP, S_94; quotients Q1, Q2.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_spigelman"))
import glob
import os
import numpy as np
import pandas as pd
import flowio
from scipy.stats import wilcoxon, spearmanr

H = cfg.stage("nkt_spigelman")
V = cfg.DATA
A = cfg.stage("nkt_spigelman_input")
MIN = 30
GR = ["G1", "G2", "G3", "G4", "S_DP", "S_94"]
NAME = {"G1": "G1 CD94+ CD39+ CD103high (IE-TRM)", "G2": "G2 CD94− CD39+ CD103high", "G3": "G3 CD94+ übrige", "G4": "G4 CD94− übrige",
        "S_DP": "S_DP CD39+ CD103high gesamt", "S_94": "S_94 CD94+ gesamt", "Q1": "Q1 % CD94+ unter CD39+ CD103high", "Q2": "Q2 % CD39+ CD103high unter CD94+"}
PARAM = ["P1_summe", "P5_anzahl_polypen", "P6_groesse_mm"]

Z = pd.read_csv(os.path.join(A, "AN_08_zellen_sublinie.csv.gz"))
IE = pd.read_csv(os.path.join(A, "AN_24_je_probe.csv"), dtype={"spender": str})
IE["spender"] = IE.spender.str.zfill(4)
SW = pd.read_csv(os.path.join(A, "AN_24_gmm_schwellen.csv")).set_index("run")
P2 = pd.read_csv(os.path.join(A, "AN_02_proben.csv")).set_index("probe")
KP = pd.read_csv(os.path.join(H, "SP_01_klinik_je_spender.csv"), dtype={"spender": str})
KP["spender"] = KP.spender.str.zfill(4)
KP = KP.set_index("spender")


def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True)
    n = int(d.text["par"])
    nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)


def wilcox_wie_R(b, a):
    d = np.asarray(b, float) - np.asarray(a, float)
    dz = d[d != 0]
    if len(dz) == 0:
        return 1.0
    if len(dz) < 50 and len(np.unique(np.abs(dz))) == len(dz) and len(dz) == len(d):
        return wilcoxon(b, a, method="exact").pvalue
    return wilcoxon(b, a, zero_method="wilcox", correction=True, method="approx").pvalue


rows = []
for p in IE.itertuples():
    E_ = os.path.join(V, f"NK_Run_{p.run}_entmischt")
    zz = Z[(Z.probe == p.probe) & (Z.sublinie == "CD8 Trm")]
    F = lese(glob.glob(os.path.join(E_, "FCS", "FINAL_K", P2.loc[p.probe, "well"] + " *.fcs"))[0]).iloc[zz.ev.values]
    s = SW.loc[p.run]
    c94 = np.arcsinh(F.CD94.values / 6000) > s.CD94_schwelle
    dp = (np.arcsinh(F.CD39.values / 6000) > s.CD39_schwelle) & (np.arcsinh(F.CD103.values / 6000) > s.CD103_schwelle)
    n = dict(G1=int((c94 & dp).sum()), G2=int((~c94 & dp).sum()), G3=int((c94 & ~dp).sum()), G4=int((~c94 & ~dp).sum()))
    n["S_DP"] = n["G1"] + n["G2"]
    n["S_94"] = n["G1"] + n["G3"]
    ntrm = len(zz)
    L2 = float(P2.loc[p.probe, "n_gate"] - P2.loc[p.probe, "n_artefakt"])
    r = dict(probe=p.probe, run=p.run, spender=p.spender, gewebe=p.gewebe, n_trm=ntrm, L2=L2, ie_pct_trm_AN24=p.ie_pct_trm, **{f"n_{g}": n[g] for g in GR})
    for g in GR:
        r[f"trm_{g}"] = 100 * n[g] / ntrm if ntrm >= MIN else np.nan
        r[f"lym_{g}"] = 100 * n[g] / L2 if ntrm >= MIN else np.nan
    r["quo_Q1"] = 100 * n["G1"] / n["S_DP"] if n["S_DP"] >= MIN else np.nan
    r["quo_Q2"] = 100 * n["G1"] / n["S_94"] if n["S_94"] >= MIN else np.nan
    rows.append(r)
D = pd.DataFrame(rows)
D.to_csv(os.path.join(H, "SP_14_je_probe.csv"), index=False)
ok = D.dropna(subset=["trm_G1"])
print("Kontrolle G1 vs AN_24 ie_pct_trm: max |Δ| =", float(np.nanmax(np.abs(ok.trm_G1 - ok.ie_pct_trm_AN24))), "n =", len(ok))

KW = [("% der CD8 TRM", f"trm_{g}", g) for g in GR] + [("% aller Lymphozyten", f"lym_{g}", g) for g in GR] + [("Quotient", f"quo_{q}", q) for q in ["Q1", "Q2"]]

B = []
for bz, c, g in KW:
    for gw in ["normal", "Adenom"]:
        x = D[D.gewebe == gw][c].dropna()
        B.append(dict(bezug=bz, kennwert=NAME[g], gewebe=gw, n_proben=len(x), median=x.median(), q25=x.quantile(.25), q75=x.quantile(.75)))
pd.DataFrame(B).to_csv(os.path.join(H, "SP_14_beschreibung.csv"), index=False)

PA = pd.read_csv(os.path.join(A, "AN_04_paare.csv"))
RB = []
for bz, c, g in KW:
    v = D.set_index("probe")[c]
    x = pd.DataFrame({"n0": v.reindex(PA.ad0).values, "n1": v.reindex(PA.ad1).values}).dropna()
    if len(x) < 6:
        continue
    RB.append(dict(bezug=bz, kennwert=NAME[g], n_paare=len(x), median_normal=x.n0.median(), median_adenom=x.n1.median(),
                   median_diff=(x.n1 - x.n0).median(), adenom_hoeher=int((x.n1 > x.n0).sum()), p=wilcox_wie_R(x.n1.values, x.n0.values)))
RB = pd.DataFrame(RB)
RB["q_bh"] = np.nan
for _, idx in RB.groupby("bezug").groups.items():
    RB.loc[idx, "q_bh"] = bh(RB.loc[idx, "p"].values)
RB.to_csv(os.path.join(H, "SP_14_B_adenom_vs_normal.csv"), index=False)


def sp(y, x):
    ok_ = np.isfinite(y) & np.isfinite(x)
    y, x = y[ok_], x[ok_]
    if len(y) < 10 or np.ptp(y) == 0:
        return None
    r, pv = spearmanr(x, y)
    return dict(n=len(y), rho=float(r), p=float(pv))


RC, JP = [], []
for bz, c, g in KW:
    t = D.dropna(subset=[c]).pivot_table(index="spender", columns="gewebe", values=c, aggfunc="mean")
    reihen = {}
    if "normal" in t:
        reihen["normal"] = t["normal"].dropna()
    if "Adenom" in t:
        reihen["Adenom"] = t["Adenom"].dropna()
    if {"normal", "Adenom"} <= set(t.columns):
        tt = t.dropna(subset=["normal", "Adenom"])
        reihen["Δ Adenom − normal"] = tt.Adenom - tt.normal
    for gw, s in reihen.items():
        s = s.round(9)
        s = s[s.index.isin(KP.index)]
        for sp_, val in s.items():
            JP.append(dict(spender=sp_, gewebe=gw, bezug=bz, kennwert=NAME[g], wert=val))
        for par in PARAM:
            r = sp(s.values, KP.loc[s.index, par].values.astype(float))
            if r:
                s2 = s[KP.loc[s.index, "P1_summe"].values > 0]
                r2 = sp(s2.values, KP.loc[s2.index, par].values.astype(float))
                RC.append(dict(gewebe=gw, bezug=bz, kennwert=NAME[g], parameter=par, **r, p_ohne_spigelman0=r2["p"] if r2 else np.nan))
RC = pd.DataFrame(RC)
RC["q_bh"] = np.nan
for _, idx in RC.groupby(["gewebe", "parameter", "bezug"]).groups.items():
    RC.loc[idx, "q_bh"] = bh(RC.loc[idx, "p"].values)
RC.to_csv(os.path.join(H, "SP_14_C_spigelman.csv"), index=False)
pd.DataFrame(JP).to_csv(os.path.join(H, "SP_14_C_werte_je_spender.csv"), index=False)

pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 300)
print("\nBeschreibung:")
print(pd.DataFrame(B).round(2).to_string(index=False))
print("\nB Adenom vs normal:")
print(RB.round(4).to_string(index=False))
print("\nC Spigelman:")
print(RC.round(4).to_string(index=False))
