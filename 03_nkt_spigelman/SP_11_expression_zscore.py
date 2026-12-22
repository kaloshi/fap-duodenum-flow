# SP_11 - expression of all markers as z-score: IE-TRM, non-IE CD8 Trm and all sublineages of AN_15.
# Inputs from SP_00 (stage nkt_spigelman_input).
# Readout = median asinh(x/6000) per sample and population (>= 30 cells), as AN_15.
# Tests/BH only over the functional markers (FUNK); identity markers (IDENT) are descriptive, q empty. NK score S1-S3. Z1 map, Z2 IE vs non-IE paired, Z3 adenoma vs normal paired, Z4 Spigelman (P1, P5), run diagnostics (Kruskal-Wallis).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_spigelman"))
import glob
import os
import numpy as np
import pandas as pd
import flowio
from scipy.stats import wilcoxon, spearmanr, kruskal

H = cfg.stage("nkt_spigelman")
V = cfg.DATA
A = cfg.stage("nkt_spigelman_input")
MIN = 30
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
MARK = [m for m in MK if m not in ("Lineage", "Viability", "NKp80", "CD45")]
FOXM = ["FOXP3", "CXCR5", "CD223", "GranzymeB"]
IDENT = ["CD3", "CD4", "CD8a", "TCRgd", "CD45RA", "CD45RO", "CD69", "CD103", "CD94", "CD39"]
FUNK = [m for m in MARK if m not in IDENT]
SUBL = ["gd T", "CD4 CD45RA+RO-", "CD4 Gedaechtnis", "CD4 Trm CD103+", "Treg", "CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "CD8 Trm",
        "IEL-artige T (CD8dim/CD8-)", "NK", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)"]
POPS = ["IE-TRM", "Nicht-IE CD8 TRM"] + SUBL
TRM3 = ["IE-TRM", "Nicht-IE CD8 TRM", "CD8 Trm"]
FOX = [l for l in open(os.path.join(A, "AN_01b_foxp3_proben.txt")).read().split() if l]
PARAM = ["P1_summe", "P5_anzahl_polypen"]

Z = pd.read_csv(os.path.join(A, "AN_08_zellen_sublinie.csv.gz"))
IE = pd.read_csv(os.path.join(A, "AN_24_je_probe.csv"), dtype={"spender": str})
IE["spender"] = IE.spender.str.zfill(4)
SW = pd.read_csv(os.path.join(A, "AN_24_gmm_schwellen.csv")).set_index("run")
P2 = pd.read_csv(os.path.join(A, "AN_02_proben.csv")).set_index("probe")
KP = pd.read_csv(os.path.join(H, "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
PA = pd.read_csv(os.path.join(A, "AN_04_paare.csv"))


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


def zs(x):
    x = np.asarray(x, float)
    return (x - np.nanmean(x)) / np.nanstd(x, ddof=1)


# ---- readouts per sample and population
rows = []
for p in IE.itertuples():
    E_ = os.path.join(V, f"NK_Run_{p.run}_entmischt")
    well = P2.loc[p.probe, "well"]
    zz = Z[Z.probe == p.probe]
    F = lese(glob.glob(os.path.join(E_, "FCS", "FINAL_K", well + " *.fcs"))[0]).iloc[zz.ev.values]
    X = pd.DataFrame(np.arcsinh(F[MARK].values / 6000), columns=MARK)
    sub = zz.sublinie.values
    trm = sub == "CD8 Trm"
    s = SW.loc[p.run]
    ie = trm & (X.CD94.values > s.CD94_schwelle) & (X.CD39.values > s.CD39_schwelle) & (X.CD103.values > s.CD103_schwelle)
    msk = {"IE-TRM": ie, "Nicht-IE CD8 TRM": trm & ~ie}
    for k in SUBL:
        msk[k] = sub == k
    for pop, m_ in msk.items():
        n = int(m_.sum())
        if n < MIN:
            continue
        r = dict(probe=p.probe, run=p.run, spender=p.spender, gewebe=p.gewebe, population=pop, n=n)
        r.update(X.loc[m_, MARK].median().to_dict())
        rows.append(r)
K = pd.DataFrame(rows)
K.loc[K.probe.isin(FOX), FOXM] = np.nan
K.to_csv(os.path.join(H, "SP_11_kennwerte_je_probe.csv"), index=False)

# ---- consistency with AN_15
A15 = pd.read_csv(os.path.join(A, "AN_15_kennwerte_je_probe.csv"))
M = K.merge(A15, left_on=["probe", "population"], right_on=["probe", "sublinie"], suffixes=("", "_a15"))
dmax = max(np.nanmax(np.abs(M[m] - M[m + "_a15"]).values) for m in MARK)
print(f"Konsistenz AN_15: {len(M)} shared sample x sublineage, n equal {int((M.n == M.n_a15).sum())}, max |Δ Median| {dmax:.2e}")

# ---- Z1 Landkarte
Z1 = []
for gw in ["normal", "Adenom"]:
    g = K[K.gewebe == gw].groupby("population")[MARK].median().reindex(POPS)
    nP = K[K.gewebe == gw].groupby("population").size().reindex(POPS)
    for m in MARK:
        z = zs(g[m].values)
        for i, pop in enumerate(POPS):
            Z1.append(dict(gewebe=gw, population=pop, marker=m, identitaet=m in IDENT, n_proben=0 if pd.isna(nP[pop]) else int(nP[pop]), median=g.loc[pop, m], z=z[i]))
Z1 = pd.DataFrame(Z1)
Z1.to_csv(os.path.join(H, "SP_11_Z1_landkarte.csv"), index=False)

# ---- Z2 IE vs Nicht-IE
Z2 = []
for gw in ["normal", "Adenom"]:
    a = K[(K.population == "IE-TRM") & (K.gewebe == gw)].set_index("probe")
    b = K[(K.population == "Nicht-IE CD8 TRM") & (K.gewebe == gw)].set_index("probe")
    for m in MARK:
        d = pd.concat([a[m].rename("ie"), b[m].rename("nie")], axis=1).dropna()
        mu = np.mean(np.r_[d.ie.values, d.nie.values])
        sd = np.std(np.r_[d.ie.values, d.nie.values], ddof=1)
        dz = ((d.ie - mu) / sd) - ((d.nie - mu) / sd)
        Z2.append(dict(gewebe=gw, marker=m, identitaet=m in IDENT, n=len(d), median_ie=d.ie.median(), median_nicht_ie=d.nie.median(), median_dz=dz.median(),
                       ie_hoeher=int((d.ie > d.nie).sum()), p=wilcox_wie_R(d.ie.values, d.nie.values)))
Z2 = pd.DataFrame(Z2)
Z2["q_bh"] = np.nan
for _, idx in Z2[~Z2.identitaet].groupby("gewebe").groups.items():
    Z2.loc[idx, "q_bh"] = bh(Z2.loc[idx, "p"].values)
Z2.to_csv(os.path.join(H, "SP_11_Z2_ie_vs_nichtie.csv"), index=False)

# ---- Z3 Adenom vs normal
Z3 = []
for pop in TRM3:
    d0 = K[K.population == pop].set_index("probe")
    for m in MARK:
        x = pd.DataFrame({"n0": d0[m].reindex(PA.ad0).values, "n1": d0[m].reindex(PA.ad1).values}).dropna()
        allv = d0[m].dropna().values
        mu, sd = allv.mean(), allv.std(ddof=1)
        dz = (x.n1 - x.n0) / sd
        Z3.append(dict(population=pop, marker=m, identitaet=m in IDENT, n_paare=len(x), median_normal=x.n0.median(), median_adenom=x.n1.median(), median_dz=dz.median(),
                       adenom_hoeher=int((x.n1 > x.n0).sum()), p=wilcox_wie_R(x.n1.values, x.n0.values)))
Z3 = pd.DataFrame(Z3)
Z3["q_bh"] = np.nan
for _, idx in Z3[~Z3.identitaet].groupby("population").groups.items():
    Z3.loc[idx, "q_bh"] = bh(Z3.loc[idx, "p"].values)
Z3.to_csv(os.path.join(H, "SP_11_Z3_adenom_vs_normal.csv"), index=False)

# ---- Z4 Spigelman
Z4, JP = [], []
for pop in TRM3:
    d = K[K.population == pop]
    for m in MARK:
        t = d.dropna(subset=[m]).pivot_table(index="spender", columns="gewebe", values=m, aggfunc="mean")
        reihen = {"normal": t["normal"].dropna(), "Adenom": t["Adenom"].dropna()}
        tt = t.dropna(subset=["normal", "Adenom"])
        reihen["Δ Adenom − normal"] = tt.Adenom - tt.normal
        for gw, s in reihen.items():
            s = s.round(12)
            s = s[s.index.isin(KP.index)]
            for sp_, val in s.items():
                JP.append(dict(spender=sp_, gewebe=gw, population=pop, marker=m, wert=val))
            for par in PARAM:
                x = KP.loc[s.index, par].values.astype(float)
                ok = np.isfinite(x)
                y, x = s.values[ok], x[ok]
                if len(y) < 10 or np.ptp(y) == 0:
                    continue
                r, pv = spearmanr(x, y)
                k0 = KP.loc[s.index[ok], "P1_summe"].values > 0
                r2, p2 = spearmanr(x[k0], y[k0])
                Z4.append(dict(gewebe=gw, population=pop, marker=m, identitaet=m in IDENT, parameter=par, n=len(y), rho=float(r), p=float(pv), p_ohne_spigelman0=float(p2)))
Z4 = pd.DataFrame(Z4)
Z4["q_bh"] = np.nan
for _, idx in Z4[~Z4.identitaet].groupby(["gewebe", "parameter"]).groups.items():
    Z4.loc[idx, "q_bh"] = bh(Z4.loc[idx, "p"].values)
Z4.to_csv(os.path.join(H, "SP_11_Z4_spigelman.csv"), index=False)
pd.DataFrame(JP).to_csv(os.path.join(H, "SP_11_Z4_werte_je_spender.csv"), index=False)

# ---- NK score: mean of the z-scores of CD56, NKp44, granzyme B (variant + CD49a); scale from IE-TRM and non-IE of both tissues
NKS = {"NK-Score": ["CD56", "NKp44", "GranzymeB"], "NK-Score+": ["CD56", "NKp44", "GranzymeB", "CD49a"]}
REFZ = K[K.population.isin(["IE-TRM", "Nicht-IE CD8 TRM"])]
SK = {m: (REFZ[m].dropna().mean(), REFZ[m].dropna().std(ddof=1)) for m in NKS["NK-Score+"]}
S = K[K.population.isin(TRM3)][["probe", "run", "spender", "gewebe", "population", "n"]].copy()
for sc, ms in NKS.items():
    zz = np.column_stack([(K.loc[S.index, m].values - SK[m][0]) / SK[m][1] for m in ms])
    S[sc] = np.where(np.isfinite(zz).all(axis=1), zz.mean(axis=1), np.nan)
S.to_csv(os.path.join(H, "SP_11_nk_score_je_probe.csv"), index=False)
S1 = []
for gw in ["normal", "Adenom"]:
    for sc in NKS:
        a = S[(S.population == "IE-TRM") & (S.gewebe == gw)].set_index("probe")[sc]
        b = S[(S.population == "Nicht-IE CD8 TRM") & (S.gewebe == gw)].set_index("probe")[sc]
        d = pd.concat([a.rename("ie"), b.rename("nie")], axis=1).dropna()
        S1.append(dict(gewebe=gw, score=sc, n=len(d), median_ie=d.ie.median(), median_nicht_ie=d.nie.median(), median_diff=(d.ie - d.nie).median(),
                       ie_hoeher=int((d.ie > d.nie).sum()), p=wilcox_wie_R(d.ie.values, d.nie.values)))
S1 = pd.DataFrame(S1)
S1["q_bh"] = bh(S1.p.values)
S1.to_csv(os.path.join(H, "SP_11_S1_nkscore_ie_vs_nichtie.csv"), index=False)
S2 = []
for pop in TRM3:
    for sc in NKS:
        d0 = S[S.population == pop].set_index("probe")[sc]
        x = pd.DataFrame({"n0": d0.reindex(PA.ad0).values, "n1": d0.reindex(PA.ad1).values}).dropna()
        S2.append(dict(population=pop, score=sc, n_paare=len(x), median_normal=x.n0.median(), median_adenom=x.n1.median(), median_diff=(x.n1 - x.n0).median(),
                       adenom_hoeher=int((x.n1 > x.n0).sum()), p=wilcox_wie_R(x.n1.values, x.n0.values)))
S2 = pd.DataFrame(S2)
S2["q_bh"] = bh(S2.p.values)
S2.to_csv(os.path.join(H, "SP_11_S2_nkscore_adenom_vs_normal.csv"), index=False)
S3, SJ = [], []
for pop in TRM3:
    for sc in NKS:
        t = S[S.population == pop].dropna(subset=[sc]).pivot_table(index="spender", columns="gewebe", values=sc, aggfunc="mean")
        tt = t.dropna(subset=["normal", "Adenom"])
        for gw, s in {"normal": t["normal"].dropna(), "Adenom": t["Adenom"].dropna(), "Δ Adenom − normal": tt.Adenom - tt.normal}.items():
            s = s.round(12)
            s = s[s.index.isin(KP.index)]
            for sp_, val in s.items():
                SJ.append(dict(spender=sp_, gewebe=gw, population=pop, score=sc, wert=val))
            for par in PARAM:
                x = KP.loc[s.index, par].values.astype(float)
                ok = np.isfinite(x)
                y, x = s.values[ok], x[ok]
                if len(y) < 10:
                    continue
                r, pv = spearmanr(x, y)
                k0 = KP.loc[s.index[ok], "P1_summe"].values > 0
                r2, p2 = spearmanr(x[k0], y[k0])
                S3.append(dict(gewebe=gw, population=pop, score=sc, parameter=par, n=len(y), rho=float(r), p=float(pv), p_ohne_spigelman0=float(p2)))
S3 = pd.DataFrame(S3)
S3["q_bh"] = np.nan
for _, idx in S3.groupby(["gewebe", "parameter"]).groups.items():
    S3.loc[idx, "q_bh"] = bh(S3.loc[idx, "p"].values)
S3.to_csv(os.path.join(H, "SP_11_S3_nkscore_spigelman.csv"), index=False)
pd.DataFrame(SJ).to_csv(os.path.join(H, "SP_11_S3_nkscore_je_spender.csv"), index=False)

# ---- run note
RU = []
for (gw, pop), g in K[K.population.isin(TRM3)].groupby(["gewebe", "population"]):
    for m in MARK:
        gg = g.dropna(subset=[m])
        grp = [v[m].values for _, v in gg.groupby("run") if len(v) > 0]
        if len(grp) < 2:
            continue
        RU.append(dict(gewebe=gw, population=pop, marker=m, n=len(gg), runs=len(grp), p_run=float(kruskal(*grp).pvalue)))
RU = pd.DataFrame(RU)
RU.to_csv(os.path.join(H, "SP_11_run_hinweis.csv"), index=False)

pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 300)
print("\nZ2 IE vs Nicht-IE:")
print(Z2.round(4).to_string(index=False))
print("\nZ3 adenoma vs normal, q < 0.10:")
print(Z3[Z3.q_bh < .10].round(4).to_string(index=False))
print("\nZ4 Spigelman: p < 0.05", int((Z4.p < .05).sum()), "of", len(Z4), "(Zufall", round(.05 * len(Z4)), ")")
print(Z4.sort_values("p").head(25).round(4).to_string(index=False))
print("\nrun note p_run < 0.01:", int((RU.p_run < .01).sum()), "of", len(RU))
print(RU[RU.p_run < .01].round(5).to_string(index=False))
print("\nNK-Score S1:"); print(S1.round(4).to_string(index=False))
print("\nNK-Score S2:"); print(S2.round(4).to_string(index=False))
print("\nNK-Score S3:"); print(S3.round(4).to_string(index=False))
