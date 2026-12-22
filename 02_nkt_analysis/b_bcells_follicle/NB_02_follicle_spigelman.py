# NB_02 - follicle signature, follicle flag, relation to tissue and Spigelman parameters, key readouts with denominator L3 and without follicle-suspect samples.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_bcells"))
for _d in ['Abbildungen']: _os.makedirs(_d, exist_ok=True)
import os
import numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon, mannwhitneyu
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

H = cfg.stage("nkt_bcells"); V = cfg.DATA; os.chdir(H)
A = cfg.stage("nkt_analysis"); SPD = cfg.stage("nkt_spigelman")
SCHWELLE = 5.0

def wilcox_wie_R(b, a):
    d = np.asarray(b, float) - np.asarray(a, float); dz = d[d != 0]
    if len(dz) == 0:
        return 1.0
    if len(dz) < 50 and len(np.unique(np.abs(dz))) == len(dz) and len(dz) == len(d):
        return wilcoxon(b, a, method="exact").pvalue
    return wilcoxon(b, a, zero_method="wilcox", correction=True, method="approx").pvalue

N = pd.read_csv("NB_01_je_probe.csv", dtype={"spender": str}).set_index("probe")
N["spender"] = N.spender.str.zfill(4); N["gewebe"] = N.ad.map({"Ad0": "normal", "Ad1": "Adenom"})
N = N[~N.spender.isin(cfg.excluded_donors())]
S14 = pd.read_csv(os.path.join(A, "AN_14_abundanz_je_probe.csv")).set_index("probe")
P05 = pd.read_csv(os.path.join(A, "AN_05_populationen_je_probe.csv")).set_index("probe")
I24 = pd.read_csv(os.path.join(A, "AN_24_je_probe.csv")).set_index("probe")
I11 = pd.read_csv(os.path.join(A, "AN_11_ilc_je_probe.csv")); I11 = I11[I11.fassung == "FINAL_K"].set_index("probe")
PA = pd.read_csv(os.path.join(A, "AN_04_paare.csv"))
KP = pd.read_csv(os.path.join(SPD, "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
assert (P05.n.reindex(N.index) == N.n_lin_neg).all() and (P05.n_T.reindex(N.index) == N.n_T).all()

tpct = 100 * N.n_T / N.n_lin_neg
X = pd.DataFrame(index=N.index)
X["B-ähnlich % L3"] = N.b_pct_L3
X["naive CD4 % T"] = S14["CD4 CD45RA+RO-"] / tpct * 100
X["naive CD8 % T"] = S14["CD8 CD45RA+RO-"] / tpct * 100
X["Treg % T"] = S14["Treg"] / tpct * 100
X["CD4 % T"] = P05.T_CD4
X["CXCR5+ % CD4"] = N.cxcr5_pct_cd4
X["CXCR5+PD-1+ % CD4"] = N.cxcr5_pd1_pct_cd4
X["CD8 TRM % T"] = P05.T_CD8_TRM_CD69_CD103
X["IE-TRM % T"] = I24.ie_pct_T
X["follikel"] = (N.b_pct_L3 >= SCHWELLE).astype(int)
X = X.join(N[["run", "spender", "gewebe"]])
X.to_csv("NB_02_kennzahlen_je_probe.csv")

# Frage 1: Follikel-Signatur
SIG = ["naive CD4 % T", "naive CD8 % T", "Treg % T", "CD4 % T", "CXCR5+ % CD4", "CXCR5+PD-1+ % CD4", "CD8 TRM % T", "IE-TRM % T"]
f1 = []
for gw, d in [("alle", X), ("normal", X[X.gewebe == "normal"]), ("Adenom", X[X.gewebe == "Adenom"])]:
    rr = []
    for s in SIG:
        e = d[["B-ähnlich % L3", s]].dropna(); r, p = spearmanr(e.iloc[:, 0], e.iloc[:, 1]); rr.append(dict(gewebe=gw, signatur=s, n=len(e), rho=r, p=p))
    rr = pd.DataFrame(rr); rr["q"] = bh(rr.p); f1.append(rr)
F1 = pd.concat(f1); F1.to_csv("NB_02_F1_signatur.csv", index=False)
# medians follicle-suspect vs other samples (descriptive)
F1b = X.groupby("follikel")[["B-ähnlich % L3"] + SIG].median().T; F1b.columns = ["ohne Verdacht", "Follikel-Verdacht"]; F1b.to_csv("NB_02_F1_mediane.csv")

# follicle flag per tissue and run
FV = pd.DataFrame({s: (N.b_pct_L3 >= s) for s in (2, 5, 10)}).join(N[["run", "gewebe"]])
FVt = FV.groupby(["gewebe"])[[2, 5, 10]].sum(); FVr = FV.groupby("run")[[2, 5, 10]].sum()
pd.concat({"je_Gewebe": FVt, "je_Run": FVr}).to_csv("NB_02_follikel_verdacht_anzahl.csv")

# tissue (paired) and Spigelman parameters
pw = PA[PA.ad0.isin(N.index) & PA.ad1.isin(N.index)]
a, b = N.loc[pw.ad0, "b_pct_L3"].values, N.loc[pw.ad1, "b_pct_L3"].values
F2 = [dict(test="Ad1 vs Ad0 gepaart (Wilcoxon)", n=len(pw), effekt=float(np.median(b - a)), p=wilcox_wie_R(b, a))]
V0 = N
def je_spender(v, gw):
    d = pd.DataFrame({"v": v.reindex(V0.index), "sp": V0.spender, "g": V0.gewebe})
    if gw == "Δ Adenom − normal":
        t = d.pivot(index="sp", columns="g", values="v").dropna(); return t.Adenom - t.normal
    d = d[d.g == gw].dropna(); return pd.Series(d.v.values, index=d.sp.values)
for gw in ["normal", "Adenom", "Δ Adenom − normal"]:
    v = je_spender(N.b_pct_L3, gw)
    for par in ["P1_summe", "P5_anzahl_polypen"]:
        k = KP.reindex(v.index)[par]; ok = k.notna() & v.notna(); r, p = spearmanr(k[ok], v[ok])
        F2.append(dict(test=f"B % L3 ~ {par} ({gw})", n=int(ok.sum()), effekt=r, p=p))
    if gw != "Δ Adenom − normal":
        fv = (je_spender(N.b_pct_L3, gw) >= SCHWELLE).astype(int)
        for par in ["P1_summe", "P5_anzahl_polypen"]:
            k = KP.reindex(fv.index)[par]
            F2.append(dict(test=f"{par}: Follikel-Verdacht vs übrige ({gw}), beschreibend", n=int(fv.sum()), effekt=float(k[fv == 1].median() - k[fv == 0].median()) if fv.sum() else np.nan,
                           p=mannwhitneyu(k[fv == 1], k[fv == 0], method="asymptotic", use_continuity=True).pvalue if fv.sum() >= 5 else np.nan))
F2 = pd.DataFrame(F2); F2.to_csv("NB_02_F2_gewebe_spigelman.csv", index=False)

# Neubewertung
L3 = N.L3.astype(float)
E = {}
E[("IE-TRM % T", "a")] = I24.ie_pct_T; E[("IE-TRM % TRM", "a")] = I24.ie_pct_trm; E[("CD8 TRM % T", "a")] = P05.T_CD8_TRM_CD69_CD103
E[("CD3− CD69+CD103+ % CD3−", "a")] = P05.N_CD69_CD103
E[("ILC NKp44− CRTH2− % Lin−", "a")] = I11["ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)"]; E[("Anteil NKp44− an ILC", "a")] = I11["Anteil NKp44− CRTH2− an ILC"]
E[("ILC gesamt % Lin−", "a")] = I11["ILC gesamt"]
E[("T gesamt % L3", "b")] = 100 * N.n_T / L3
E[("CD8 TRM % L3", "b")] = P05.T_CD8_TRM_CD69_CD103 / 100 * N.n_T / L3
E[("IE-TRM % L3", "b")] = 100 * I24.n_ie.reindex(N.index) / L3
E[("CD3− CD69+CD103+ % L3", "b")] = P05.N_CD69_CD103 / 100 * P05.n_N / L3
for c, nm in [("ILC gesamt", "ILC gesamt % L3"), ("ILC3 NKp44+", "ILC3 NKp44+ % L3"), ("ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)", "ILC NKp44− % L3")]:
    E[(nm, "b")] = I11[c] / 100 * N.n_lin_neg / L3
fol = N.b_pct_L3 >= SCHWELLE
rows = []
for (ep, basis), s in E.items():
    for variante, maske in [("alle", pd.Series(True, index=N.index)), ("ohne Follikel-Verdacht", ~fol)]:
        sv = s.reindex(N.index).where(maske)
        for gw in ["normal", "Adenom", "Δ Adenom − normal"]:
            v = je_spender(sv, gw)
            for par in ["P1_summe", "P5_anzahl_polypen"]:
                k = KP.reindex(v.index)[par]; ok = k.notna() & v.notna()
                if ok.sum() < 10:
                    continue
                r, p = spearmanr(k[ok], v[ok])
                rows.append(dict(endpunkt=ep, nenner="bisher" if basis == "a" else "L3", variante=variante, gewebe=gw, parameter=par, n=int(ok.sum()), rho=r, p=p))
NB = pd.DataFrame(rows)
W = NB.pivot_table(index=["endpunkt", "nenner", "gewebe", "parameter"], columns="variante", values=["rho", "p", "n"]).reset_index()
W.columns = [" ".join([c for c in col if c]).strip() for col in W.columns]
W["stabil"] = (np.sign(W["rho alle"]) == np.sign(W["rho ohne Follikel-Verdacht"])) & ((W["rho alle"].abs() - W["rho ohne Follikel-Verdacht"].abs()) <= 0.15)
NB.to_csv("NB_02_neubewertung_lang.csv", index=False); W.to_csv("NB_02_neubewertung.csv", index=False)

# Abbildungen
fig, axs = plt.subplots(2, 4, figsize=(15, 7))
for ax, s in zip(axs.flat, SIG):
    for fv, mk, c in [(0, "o", "#0072B2"), (1, "^", "#D55E00")]:
        d = X[X.follikel == fv]
        for gw, fill in [("normal", c), ("Adenom", "white")]:
            e = d[d.gewebe == gw]; ax.scatter(e["B-ähnlich % L3"], e[s], marker=mk, s=30, facecolors=fill, edgecolors=c, linewidths=1,
                                              label=f"{'follicle-suspect' if fv else 'not suspect'}, {'adenoma' if gw == 'Adenom' else gw}")
    r = F1[(F1.gewebe == "alle") & (F1.signatur == s)].iloc[0]
    ax.set_xscale("symlog", linthresh=0.5); ax.set_xlabel("B-like (% L3)", fontsize=8); ax.set_ylabel(s, fontsize=8)
    ax.set_title(f"{s}: ρ {r.rho:+.2f}, q {r.q:.3f} (all samples)", fontsize=8); ax.tick_params(labelsize=7); ax.grid(alpha=.25, lw=.5)
    ax.axvline(SCHWELLE, color="0.5", lw=.7, ls="--")
h, l = axs.flat[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=4, fontsize=8, frameon=False)
fig.suptitle("B-like fraction per sample against T-cell follicle signature (filled = normal, open = adenoma; triangle = B >= 5 % L3)", fontsize=10)
plt.tight_layout(rect=(0, 0.05, 1, 0.96)); plt.savefig("Abbildungen/NB_02_01_follikel_signatur.png", dpi=140); plt.close()

KR = {"P1_summe": "Spigelman sum", "P5_anzahl_polypen": "Number of polyps"}
fig, axs = plt.subplots(2, 4, figsize=(15, 7))
for i, (ep, basis) in enumerate([("IE-TRM % T", "a"), ("IE-TRM % L3", "b")]):
    s = E[(ep, basis)]
    for j, (gw, par) in enumerate([(g, p) for g in ["normal", "Adenom"] for p in ["P1_summe", "P5_anzahl_polypen"]]):
        ax = axs[i, j]; v = je_spender(s.reindex(N.index), gw); f = je_spender(fol.astype(float), gw).reindex(v.index); k = KP.reindex(v.index)[par]
        ax.scatter(k[f == 0], v[f == 0], marker="o", s=30, c="#0072B2", label="not follicle-suspect")
        ax.scatter(k[f == 1], v[f == 1], marker="^", s=55, facecolors="white", edgecolors="#D55E00", linewidths=1.4, label="follicle-suspect (B ≥ 5 % L3)")
        rr = W[(W.endpunkt == ep) & (W.gewebe == gw) & (W.parameter == par)].iloc[0]
        ax.set_title(f"{ep} · {'adenoma' if gw == 'Adenom' else gw}\nρ all {rr['rho alle']:+.2f} (p {rr['p alle']:.3f}) · without suspects {rr['rho ohne Follikel-Verdacht']:+.2f} (p {rr['p ohne Follikel-Verdacht']:.3f})", fontsize=7.5)
        ax.set_xlabel(KR[par], fontsize=8); ax.set_ylabel(ep, fontsize=8); ax.tick_params(labelsize=7); ax.grid(alpha=.25, lw=.5)
h, l = axs[0, 0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=2, fontsize=8, frameon=False)
fig.suptitle("IE-TRM against polyp burden, follicle-suspect samples marked", fontsize=10)
plt.tight_layout(rect=(0, 0.05, 1, 0.96)); plt.savefig("Abbildungen/NB_02_02_ie_trm_follikel.png", dpi=140); plt.close()

pd.set_option("display.width", 250)
print("follicle-suspect (number of samples):"); print(pd.concat({"je_Gewebe": FVt, "je_Run": FVr}).to_string())
print("\nquestion 1 (all samples):"); print(F1[F1.gewebe == "alle"].round(4).to_string(index=False))
print("\nmedians follicle-suspect vs others:"); print(F1b.round(2).to_string())
print("\nFrage 2:"); print(F2.round(4).to_string(index=False))
print("\nNeubewertung:"); print(W[["endpunkt", "nenner", "gewebe", "parameter", "n alle", "rho alle", "p alle", "n ohne Follikel-Verdacht", "rho ohne Follikel-Verdacht", "p ohne Follikel-Verdacht", "stabil"]].round(3).to_string(index=False))
