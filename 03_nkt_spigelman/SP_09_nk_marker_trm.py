# SP_09 - NK-cell markers on CD8 Trm (IE-TRM, non-IE, all) and reference populations.
# Inputs from SP_00 (stage nkt_spigelman_input).
# Positive = asinh(x/6000) > 99.5th percentile of the paired unstained sample in the scatter window (as AN_08).
# IE-TRM with the mixture thresholds of AN_24. Analyses A (IE vs non-IE), B (adenoma vs normal), C (Spigelman P1-P7).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_spigelman"))
import glob
import os
import numpy as np
import pandas as pd
import flowio
from scipy.stats import wilcoxon, spearmanr, mannwhitneyu

H = cfg.stage("nkt_spigelman")
V = cfg.DATA
A = cfg.stage("nkt_spigelman_input")
MIN = 30
MK = ["CD56", "CD94", "NKp44", "GranzymeB", "NKp80", "CD49a", "CD39", "CD103"]
NK3 = ["CD56", "NKp44", "GranzymeB"]
TEST_MK = ["CD56", "CD94", "NKp44", "GranzymeB", "CD49a"]
REF = {"CD8 CD69-": "CD8 CD69− (Referenz)", "gd T": "γδ T (Referenz)", "IEL-artige T (CD8dim/CD8-)": "IEL-artige T (Referenz)", "NK": "NK CD3− (Referenz)"}
FOX = [l for l in open(os.path.join(A, "AN_01b_foxp3_proben.txt")).read().split() if l]
PARAM = {"P1_summe": "spearman", "P2_stadium_III_IV": "mw", "P3_summe_papille": "spearman", "P4_max_score": "spearman",
         "P5_anzahl_polypen": "spearman", "P6_groesse_mm": "spearman", "P7_papillenadenom": "mw"}

Z = pd.read_csv(os.path.join(A, "AN_08_zellen_sublinie.csv.gz"))
IE = pd.read_csv(os.path.join(A, "AN_24_je_probe.csv"), dtype={"spender": str})
IE["spender"] = IE.spender.str.zfill(4)
SW = pd.read_csv(os.path.join(A, "AN_24_gmm_schwellen.csv")).set_index("run")
P2 = pd.read_csv(os.path.join(A, "AN_02_proben.csv")).set_index("probe")
KP = pd.read_csv(os.path.join(H, "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")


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


# ---- cell level: thresholds from unstained samples, positivity, IE flag
rows, thr, ie_check = [], [], []
for p in IE.itertuples():
    E_ = os.path.join(V, f"NK_Run_{p.run}_entmischt")
    well = P2.loc[p.probe, "well"]
    zz = Z[Z.probe == p.probe]
    F = lese(glob.glob(os.path.join(E_, "FCS", "FINAL_K", well + " *.fcs"))[0]).iloc[zz.ev.values]
    U = lese(glob.glob(os.path.join(E_, "FCS_ungefaerbt_B", "FINAL_K", "F" + well[1:] + " *.fcs"))[0])
    fq = np.quantile(F["FSC-A"], [.025, .975])
    sq = np.quantile(F["SSC-A"], [.025, .975])
    U = U[U["FSC-A"].between(*fq) & U["SSC-A"].between(*sq)]
    t = {m: float(np.quantile(np.arcsinh(U[m].values / 6000), .995)) for m in MK}
    thr.append(dict(probe=p.probe, n_ungefaerbt_fenster=len(U), **t))
    X = pd.DataFrame(np.arcsinh(F[MK].values / 6000), columns=MK)
    sub = zz.sublinie.values
    trm = sub == "CD8 Trm"
    s = SW.loc[p.run]
    ie = trm & (X.CD94.values > s.CD94_schwelle) & (X.CD39.values > s.CD39_schwelle) & (X.CD103.values > s.CD103_schwelle)
    ie_check.append(dict(probe=p.probe, n_ie_neu=int(ie.sum()), n_ie_AN24=int(p.n_ie), n_trm_neu=int(trm.sum()), n_trm_AN24=int(p.n_trm)))
    pops = {"IE-TRM": ie, "Nicht-IE CD8 TRM": trm & ~ie, "CD8 Trm gesamt": trm}
    for k, lab in REF.items():
        pops[lab] = sub == k
    L2 = float(P2.loc[p.probe, "n_gate"] - P2.loc[p.probe, "n_artefakt"])
    fox = p.probe in FOX
    for pop, msk in pops.items():
        n = int(msk.sum())
        r = dict(probe=p.probe, run=p.run, spender=p.spender, gewebe=p.gewebe, population=pop, n=n, L2=L2, foxp3_artefakt=fox)
        if n >= MIN:
            for m in MK:
                pos = X[m].values[msk] > t[m]
                if m == "GranzymeB" and fox:
                    r[f"pct_{m}"] = np.nan
                    r[f"med_{m}"] = np.nan
                    r[f"npos_{m}"] = np.nan
                    continue
                r[f"pct_{m}"] = 100 * pos.mean()
                r[f"med_{m}"] = float(np.median(X[m].values[msk]))
                r[f"npos_{m}"] = int(pos.sum())
            if not fox:
                b = np.column_stack([X[m].values[msk] > t[m] for m in NK3])
                k_ = b.sum(axis=1)
                r["pct_NK3_ge1"] = 100 * (k_ >= 1).mean()
                r["pct_NK3_ge2"] = 100 * (k_ >= 2).mean()
                for c in range(8):
                    patt = [(c >> j) & 1 for j in range(3)]
                    nm = "".join(f"{NK3[j]}{'+' if patt[j] else '−'}" for j in range(3))
                    r[f"kombi_{nm}"] = 100 * np.all(b == np.array(patt, bool), axis=1).mean()
        rows.append(r)
D = pd.DataFrame(rows)
pd.DataFrame(thr).to_csv(os.path.join(H, "SP_09_schwellen_ungefaerbt.csv"), index=False)
C = pd.DataFrame(ie_check)
C.to_csv(os.path.join(H, "SP_09_ie_abgleich_AN24.csv"), index=False)
print("IE recalculation = AN_24: n_ie equal", int((C.n_ie_neu == C.n_ie_AN24).sum()), "/", len(C), "| n_trm equal", int((C.n_trm_neu == C.n_trm_AN24).sum()))
D.to_csv(os.path.join(H, "SP_09_je_probe.csv"), index=False)

# ---- description: medians per population and tissue
desc = []
for (pop, gw), g in D.groupby(["population", "gewebe"]):
    g = g[g.n >= MIN]
    row = dict(population=pop, gewebe=gw, n_proben=len(g), zellen_median=g.n.median())
    for m in MK:
        row[f"pct_{m}_median"] = g[f"pct_{m}"].median()
        row[f"pct_{m}_q1"] = g[f"pct_{m}"].quantile(.25)
        row[f"pct_{m}_q3"] = g[f"pct_{m}"].quantile(.75)
    for c in ["pct_NK3_ge1", "pct_NK3_ge2"] + [c for c in D.columns if c.startswith("kombi_")]:
        row[f"{c}_median"] = g[c].median()
    desc.append(row)
DE = pd.DataFrame(desc)
DE.to_csv(os.path.join(H, "SP_09_beschreibung.csv"), index=False)

# ---- A: IE vs non-IE within the sample
RA = []
for gw in ["normal", "Adenom"]:
    a = D[(D.population == "IE-TRM") & (D.gewebe == gw)].set_index("probe")
    b = D[(D.population == "Nicht-IE CD8 TRM") & (D.gewebe == gw)].set_index("probe")
    for m in TEST_MK + ["NK3_ge1", "NK3_ge2"]:
        c = f"pct_{m}"
        d = pd.concat([a[c].rename("ie"), b[c].rename("nie")], axis=1).dropna()
        if len(d) < 6:
            continue
        RA.append(dict(gewebe=gw, marker=m, n=len(d), median_ie=d.ie.median(), median_nicht_ie=d.nie.median(),
                       median_diff=(d.ie - d.nie).median(), ie_hoeher=int((d.ie > d.nie).sum()), p=wilcox_wie_R(d.ie.values, d.nie.values),
                       definierend=(m == "CD94")))
RA = pd.DataFrame(RA)
RA["q_bh"] = np.nan
for _, idx in RA.groupby("gewebe").groups.items():
    RA.loc[idx, "q_bh"] = bh(RA.loc[idx, "p"].values)
RA.to_csv(os.path.join(H, "SP_09_A_ie_vs_nichtie.csv"), index=False)

# ---- B: Adenom vs normal gepaart
PA = pd.read_csv(os.path.join(A, "AN_04_paare.csv"))
RB = []
for pop in ["IE-TRM", "Nicht-IE CD8 TRM", "CD8 Trm gesamt"]:
    d0 = D[D.population == pop].set_index("probe")
    for m in TEST_MK + ["NK3_ge1", "NK3_ge2"]:
        c = f"pct_{m}"
        x = pd.DataFrame({"n0": d0[c].reindex(PA.ad0).values, "n1": d0[c].reindex(PA.ad1).values}).dropna()
        if len(x) < 6:
            continue
        RB.append(dict(population=pop, marker=m, n_paare=len(x), median_normal=x.n0.median(), median_adenom=x.n1.median(),
                       median_diff=(x.n1 - x.n0).median(), adenom_hoeher=int((x.n1 > x.n0).sum()), p=wilcox_wie_R(x.n1.values, x.n0.values)))
RB = pd.DataFrame(RB)
RB["q_bh"] = np.nan
for _, idx in RB.groupby("population").groups.items():
    RB.loc[idx, "q_bh"] = bh(RB.loc[idx, "p"].values)
RB.to_csv(os.path.join(H, "SP_09_B_adenom_vs_normal.csv"), index=False)


# ---- C: Spigelman
def test(y, x, art):
    ok = np.isfinite(y) & np.isfinite(x)
    y, x = y[ok], x[ok]
    if art == "spearman":
        if len(y) < 10 or np.ptp(y) == 0:
            return None
        r, p = spearmanr(x, y)
        return dict(n=len(y), effekt=float(r), p=float(p))
    a, b = y[x == 0], y[x == 1]
    if len(a) < 5 or len(b) < 5:
        return None
    p = mannwhitneyu(b, a, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue
    return dict(n=len(y), effekt=float(np.median(b) - np.median(a)), p=float(p))


W = {}
for pop in ["IE-TRM", "Nicht-IE CD8 TRM", "CD8 Trm gesamt"]:
    d0 = D[D.population == pop]
    for m in TEST_MK + ["NK3_ge1"]:
        W[(pop, m, "% der Population")] = d0.set_index("probe")[f"pct_{m}"]
        if m in TEST_MK:
            W[(pop, m, "% aller Lymphozyten")] = (100 * d0[f"npos_{m}"] / d0.L2).set_axis(d0.probe.values)
PR = IE.set_index("probe")[["spender", "gewebe"]]
RC, JP = [], []
for (pop, m, bz), v in W.items():
    d = PR.join(v.rename("v")).dropna(subset=["v"])
    t = d.pivot_table(index="spender", columns="gewebe", values="v", aggfunc="mean")
    reihen = {}
    if "normal" in t:
        reihen["normal"] = t["normal"].dropna()
    if "Adenom" in t:
        reihen["Adenom"] = t["Adenom"].dropna()
    if {"normal", "Adenom"} <= set(t.columns):
        tt = t.dropna(subset=["normal", "Adenom"])
        reihen["Δ Adenom − normal"] = (tt.Adenom - tt.normal).round(9)
    for gw, s in reihen.items():
        s = s.round(9)
        s = s[s.index.isin(KP.index)]
        for sp_, val in s.items():
            JP.append(dict(spender=sp_, gewebe=gw, population=pop, marker=m, bezug=bz, wert=val))
        for par, art in PARAM.items():
            r = test(s.values, KP.loc[s.index, par].values.astype(float), art)
            if r:
                p2 = np.nan
                if art == "spearman":
                    s2 = s[KP.loc[s.index, "P1_summe"].values > 0]
                    r2 = test(s2.values, KP.loc[s2.index, par].values.astype(float), art)
                    p2 = r2["p"] if r2 else np.nan
                RC.append(dict(gewebe=gw, population=pop, marker=m, bezug=bz, parameter=par, test=art, **r, p_ohne_spigelman0=p2))
RC = pd.DataFrame(RC)
RC["q_bh"] = np.nan
for _, idx in RC.groupby(["gewebe", "parameter", "bezug"]).groups.items():
    RC.loc[idx, "q_bh"] = bh(RC.loc[idx, "p"].values)
RC.to_csv(os.path.join(H, "SP_09_C_spigelman.csv"), index=False)
pd.DataFrame(JP).to_csv(os.path.join(H, "SP_09_C_werte_je_spender.csv"), index=False)

pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200)
print("\nBeschreibung (Median % positiv):")
print(DE[["population", "gewebe", "n_proben", "zellen_median"] + [f"pct_{m}_median" for m in MK] + ["pct_NK3_ge1_median", "pct_NK3_ge2_median"]].round(1).to_string(index=False))
print("\nA IE vs Nicht-IE:")
print(RA.round(4).to_string(index=False))
print("\nB Adenom vs normal:")
print(RB.round(4).to_string(index=False))
print("\nC Spigelman, p < 0.05:", int((RC.p < .05).sum()), "of", len(RC), "(Zufall", round(.05 * len(RC)), ")")
print(RC.sort_values("p").head(30).round(4).to_string(index=False))
print("\nC P1 Spigelman sum, % of the population:")
print(RC[(RC.parameter == "P1_summe") & (RC.bezug == "% der Population")].pivot_table(index=["population", "marker"], columns="gewebe", values=["effekt", "p"]).round(3).to_string())
