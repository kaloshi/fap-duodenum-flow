# AN_24 - intraepithelial-like CD8 Trm (IE-TRM), with sex as descriptor
# IE-TRM = sublineage CD8 Trm (AN_08: CD8 lineage, CD69+ CD103+) AND CD94+ AND CD39+ AND CD103-high. Thresholds per run and marker from a
# two-component Gaussian mixture (asinh(x/6000), all CD8 Trm cells of the run, fixed seed) = point of equal posterior between the two means;
# CD103-high = upper component within the (already CD103+) CD8 Trm. Thresholds are determined without sex; sex is joined afterwards.
# Sex per donor: local pseudonymised sources (config/clinical_sources.yml), only donor code and sex; several sources are compared; 1 = m, 0 = f.
# Samples with >= 300 analysis cells and >= 30 CD8 Trm. Tests: f vs m (Mann-Whitney, two-sided) per tissue, donor mean and difference;
# adenoma vs normal paired (Wilcoxon). Sensitivity without samples with FOXP3 artefact. R check: AN_R24_ie_trm_sex.R
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
import glob, os
import numpy as np, pandas as pd, flowio
from scipy.stats import mannwhitneyu, wilcoxon
from sklearn.mixture import GaussianMixture
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = cfg.stage("nkt_analysis"); V = cfg.DATA
MIN_TRM = 30
Z = pd.read_csv(os.path.join(H, "AN_08_zellen_sublinie.csv.gz")); P = pd.read_csv(os.path.join(H, "AN_01_proben.csv"), dtype={"spender": str})
P["spender"] = P.spender.str.zfill(4); P = P[P.n_analyse >= 300]
PA = pd.read_csv(os.path.join(H, "AN_04_paare.csv")); FOXP = [l for l in open(os.path.join(H, "AN_01b_foxp3_proben.txt")).read().split() if l]
# ---- sex per donor from the local sources (only donor code and sex; 1 = m, 0 = f)
def quelle(q):
    s = pd.read_excel(q["path"], sheet_name=q.get("sheet") or 0, usecols=q["columns"], dtype=str)
    s = s[list(q["columns"])] if isinstance(q["columns"][0], str) else s
    s.columns = ["Patient_ID", "Sex"]; s["Sex"] = s.Sex.str.strip(); return s
def je_spender(s):
    s = s.dropna(); s = s[s.Sex.isin(["0", "1"])]; s["Patient_ID"] = s.Patient_ID.str.strip().str.zfill(4)
    g = s.groupby("Patient_ID").Sex.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "widerspruechlich"); return g
QS = [je_spender(quelle(q)) for q in cfg.clinical_sources()["sex_sources"]]
SX = pd.DataFrame({"spender": sorted(P.spender.unique())})
for i_q, g in enumerate(QS, 1):
    SX[f"sex_quelle{i_q}"] = SX.spender.map(g)
QC = [c for c in SX.columns if c.startswith("sex_quelle")]
def wahl(r):
    v = {r[c] for c in QC if isinstance(r[c], str) and r[c] in ("0", "1")}
    return {"0": "w", "1": "m"}[v.pop()] if len(v) == 1 else ("Konflikt" if len(v) > 1 else "fehlt")
SX["sex"] = SX.apply(wahl, axis=1)
OV = {str(k).zfill(4): v for k, v in (cfg.cohort().get("sex_overrides") or {}).items()}; SX["sex"] = SX.spender.map(OV).fillna(SX.sex)
SX.to_csv(os.path.join(H, "AN_24_geschlecht_je_spender.csv"), index=False)
print("sex per donor:", SX.sex.value_counts().to_dict(), "| available per source:", {c: int(SX[c].isin(["0", "1"]).sum()) for c in QC})
# ---- CD8 Trm cells with CD94, CD39, CD103
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
MK = ["CD94", "CD39", "CD103"]; T = []
for p in P.itertuples():
    zz = Z[(Z.probe == p.probe)]; F = lese(glob.glob(os.path.join(V, f"NK_Run_{p.run}_entmischt", "FCS", "FINAL_K", p.well + " *.fcs"))[0]).iloc[zz.ev.values]
    A = pd.DataFrame(np.arcsinh(F[MK].values / 6000), columns=MK); A["probe"] = p.probe; A["run"] = p.run; A["sublinie"] = zz.sublinie.values; A["ebene"] = zz.ebene.values
    T.append(A)
T = pd.concat(T, ignore_index=True); TRM = T[T.sublinie == "CD8 Trm"].copy()
def gmm_schwelle(x):
    g = GaussianMixture(2, random_state=20261023, n_init=3).fit(x.reshape(-1, 1)); m = np.sort(g.means_.ravel())
    grid = np.linspace(m[0], m[1], 2001); post = g.predict_proba(grid.reshape(-1, 1))[:, np.argmax(g.means_.ravel())]
    return float(grid[np.argmin(np.abs(post - 0.5))]), float(m[0]), float(m[1])
SW = []
for r, d in TRM.groupby("run"):
    row = dict(run=r, n_trm=len(d))
    for m in MK:
        t, lo, hi = gmm_schwelle(d[m].values); row.update({f"{m}_schwelle": t, f"{m}_mu_lo": lo, f"{m}_mu_hi": hi})
    SW.append(row)
SW = pd.DataFrame(SW); SW.to_csv(os.path.join(H, "AN_24_gmm_schwellen.csv"), index=False)
sw = SW.set_index("run")
TRM["ie"] = np.all([TRM[m].values > sw.loc[TRM.run.values, f"{m}_schwelle"].values for m in MK], axis=0)
# ---- per sample
R = []
for p in P.itertuples():
    t = T[T.probe == p.probe]; m = TRM[TRM.probe == p.probe]; nT = int((t.ebene == "T").sum())
    R.append(dict(probe=p.probe, run=p.run, spender=p.spender, gewebe={"Ad0": "normal", "Ad1": "Adenom"}.get(p.ad, p.ad), n_T=nT, n_trm=len(m), n_ie=int(m.ie.sum()),
                  ie_pct_trm=100 * m.ie.mean() if len(m) >= MIN_TRM else np.nan, ie_pct_T=100 * m.ie.sum() / nT if len(m) >= MIN_TRM else np.nan,
                  trm_pct_T=100 * len(m) / nT if nT else np.nan, foxp3_artefakt=p.probe in FOXP))
R = pd.DataFrame(R).merge(SX[["spender", "sex"]], on="spender", how="left"); R.to_csv(os.path.join(H, "AN_24_je_probe.csv"), index=False)
# ---- Tests
GR = ["ie_pct_trm", "ie_pct_T", "trm_pct_T"]; st = []
def mw(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3: return np.nan, len(a), len(b), np.nan, np.nan
    return mannwhitneyu(a, b, alternative="two-sided").pvalue, len(a), len(b), np.median(a), np.median(b)
for sens, RR in (("alle Proben", R), ("ohne FOXP3-Artefakt", R[~R.foxp3_artefakt])):
    RR = RR[RR.sex.isin(["w", "m"])]
    for g in GR:
        for gew in ("normal", "Adenom"):
            d = RR[RR.gewebe == gew]; p, nw, nm, mw_, mm = mw(d[d.sex == "w"][g], d[d.sex == "m"][g])
            st.append(dict(analyse=sens, groesse=g, vergleich=f"w vs m ({gew})", n_w=nw, n_m=nm, median_w=mw_, median_m=mm, p=p))
        dm = RR.groupby(["spender", "sex"])[g].mean().reset_index(); p, nw, nm, mw_, mm = mw(dm[dm.sex == "w"][g], dm[dm.sex == "m"][g])
        st.append(dict(analyse=sens, groesse=g, vergleich="w vs m (Spendermittel)", n_w=nw, n_m=nm, median_w=mw_, median_m=mm, p=p))
        pv = RR.pivot_table(index=["spender", "sex"], columns="gewebe", values=g).reset_index().dropna(subset=["normal", "Adenom"]) if {"normal", "Adenom"} <= set(RR.gewebe) else pd.DataFrame()
        if len(pv):
            pv["delta"] = pv.Adenom - pv.normal; p, nw, nm, mw_, mm = mw(pv[pv.sex == "w"].delta, pv[pv.sex == "m"].delta)
            st.append(dict(analyse=sens, groesse=g, vergleich="Δ Adenom − normal: w vs m", n_w=nw, n_m=nm, median_w=mw_, median_m=mm, p=p))
            d = pv.Adenom - pv.normal; pw = wilcoxon(pv.Adenom, pv.normal, method="exact").pvalue if (len(np.unique(np.abs(d[d != 0]))) == len(d) and len(d) < 50) else wilcoxon(pv.Adenom, pv.normal, correction=True, method="approx").pvalue
            st.append(dict(analyse=sens, groesse=g, vergleich="Adenom vs normal (gepaart, alle)", n_w=len(pv), n_m=np.nan, median_w=pv.normal.median(), median_m=pv.Adenom.median(), p=pw))
S = pd.DataFrame(st); S.to_csv(os.path.join(H, "AN_24_tests.csv"), index=False)
pd.set_option("display.width", 220); print(SW.round(3).to_string(index=False)); print(S.round(4).to_string(index=False))
print("IE-TRM total: %d of %d CD8 Trm (%.1f %%)" % (TRM.ie.sum(), len(TRM), 100 * TRM.ie.mean()))
# ---- figure
fig, ax = plt.subplots(1, 3, figsize=(13, 4.3))
for a, (g, lab) in zip(ax, [("ie_pct_trm", "IE-TRM, % of CD8 Trm"), ("ie_pct_T", "IE-TRM, % of T cells"), ("trm_pct_T", "CD8 Trm, % of T cells")]):
    for k, gew in enumerate(("normal", "Adenom")):
        for j, (sx, col) in enumerate((("w", "#D55E00"), ("m", "#0072B2"))):
            v = R[(R.gewebe == gew) & (R.sex == sx)][g].dropna().values; x = k * 2.4 + j + np.random.default_rng(1).uniform(-0.15, 0.15, len(v))
            a.scatter(x, v, s=14, color=col, alpha=0.8, label=("female" if sx == "w" else "male") if k == 0 else None)
            if len(v): a.plot([k * 2.4 + j - 0.25, k * 2.4 + j + 0.25], [np.median(v)] * 2, color="#1a1a1a", lw=1.6)
        r_ = S[(S.analyse == "alle Proben") & (S.groesse == g) & (S.vergleich == f"w vs m ({gew})")]
        a.text(k * 2.4 + 0.5, a.get_ylim()[1] if False else np.nanmax(R[g]) * 1.05, f"p = {r_.p.iloc[0]:.2f}", ha="center", fontsize=8)
    a.set_xticks([0.5, 2.9]); a.set_xticklabels(["normal", "adenoma"]); a.set_ylabel(lab, fontsize=8); a.spines[["top", "right"]].set_visible(False)
ax[0].legend(frameon=False, fontsize=8)
fig.suptitle("FAP duodenum: IE-like CD8 TRM (CD8 Trm ∧ CD94+ ∧ CD39+ ∧ CD103high, GMM thresholds per run, sex-blind) by sex; Mann-Whitney", fontsize=10, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(os.path.join(H, "AN_24_ie_trm_geschlecht.png"), dpi=150)
