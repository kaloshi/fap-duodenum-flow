# ADD_08 - family F7 (additional, formed after the main analysis): main T-cell lineages from clustering (AN_08) as percentage of all T cells, adenoma vs normal.
# Same cell assignment, sample set and pairs as the main analysis; only the denominator differs (all CD3+ cells of a sample instead of L3). The five lineages add up to 100 %.
# Tests as NF_01 (paired Wilcoxon, r_rb with the same bootstrap matrix), BH over the five lineages per variant; second variant without follicle-suspect samples.
# A lineage without cells in a sample is a counted 0 %, because all markers that define the lineages were measured in every run; the share of zeros per run is written for control.
# Outputs: ADD_08_per_sample.csv, ADD_08_tests.csv, ADD_08_zeros_by_run.csv, Fig_T_lineages_pct_of_T_cells, Table_T_lineages_pct_of_T_cells.xlsx (no sample codes).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import wilcoxon, rankdata, norm
from prism_style import RC, AD0, AD1, LINIE, gepaart_prism
A = cfg.stage("nkt_analysis"); NFD = cfg.stage("nkt_final"); OUT = os.path.join(cfg.stage("additional"), "t_lineages_pct_t"); os.makedirs(OUT, exist_ok=True)
LIN = {"CD8": "CD8", "CD4": "CD4", "gd T": "γδ T", "IEL-artige T (CD8dim/CD8-)": "IEL-like T\n(CD8dim/CD8−)", "DP T": "DP T"}
Z = pd.read_csv(os.path.join(A, "AN_08_zellen_sublinie.csv.gz")); P = pd.read_csv(os.path.join(A, "AN_02_proben.csv"), dtype={"spender": str})
PA = pd.read_csv(os.path.join(A, "AN_04_paare.csv"), dtype={"spender": str}); I24 = pd.read_csv(os.path.join(A, "AN_24_je_probe.csv")).set_index("probe")
NF = pd.read_csv(os.path.join(NFD, "NF_01_je_probe.csv"), dtype={"spender": str}); FOL = set(NF.probe[NF.follikel_verdacht]); U = pd.read_csv(os.path.join(NFD, "NF_bootstrap_U.csv")).values
EXCL = cfg.excluded_samples(P); PA = PA[~PA.ad0.isin(EXCL) & ~PA.ad1.isin(EXCL)].reset_index(drop=True)

# ---------------- keys and assignment
assert not Z.duplicated(["probe", "ev"]).any() and P.probe.is_unique and set(Z.probe) == set(P.probe), "cells or samples not unique"
PI = P.set_index("probe")
assert (PI.loc[PA.ad0, "ad"].values == "Ad0").all() and (PI.loc[PA.ad1, "ad"].values == "Ad1").all(), "tissue of a pair"
assert (PI.loc[PA.ad0, "spender"].values == PI.loc[PA.ad1, "spender"].values).all() and (PI.loc[PA.ad0, "run"].values == PI.loc[PA.ad1, "run"].values).all(), "donor or run of a pair"

# ---------------- readouts per sample
T = Z[Z.ebene == "T"]
assert set(T.linie) <= set(LIN), "unknown T-cell lineage"
n = T.groupby(["probe", "linie"]).size().unstack(fill_value=0).reindex(columns=list(LIN), fill_value=0); nT = n.sum(axis=1)
assert (nT == I24.loc[nT.index, "n_T"]).all(), "number of T cells differs from AN_24"
D = 100 * n.div(nT, axis=0); D = D[~D.index.isin(EXCL)]
assert set(D.index) == set(NF.probe), "sample set differs from NF_01"
D.join(PI[["run", "ad"]]).join(nT.rename("n_T")).rename_axis("probe").to_csv(os.path.join(OUT, "ADD_08_per_sample.csv"))
r_ = PI.loc[D.index, "run"]
pd.DataFrame([dict(run=int(r), linie=l, n=len(g), anteil_null=float((g[l] == 0).mean()), median=g[l].median()) for r, g in D.groupby(r_) for l in LIN]
             ).to_csv(os.path.join(OUT, "ADD_08_zeros_by_run.csv"), index=False)


# ---------------- tests
def wil(b, a):
    d = np.asarray(b, float) - np.asarray(a, float); x = d[d != 0]; m = len(x)
    if m == 0: return 1.0
    r = rankdata(np.abs(x))
    if m < 50 and len(np.unique(r)) == m and m == len(d): return float(wilcoxon(b, a, method="exact").pvalue)
    v = r[x > 0].sum(); z = v - m * (m + 1) / 4; _, nt = np.unique(r, return_counts=True)
    sg = np.sqrt(m * (m + 1) * (2 * m + 1) / 24 - (nt ** 3 - nt).sum() / 48); z = (z - np.sign(z) * 0.5) / sg
    return float(2 * min(norm.cdf(z), norm.sf(z)))


def r_rb(d):
    d = d[d != 0]
    if len(d) == 0: return np.nan
    r = rankdata(np.abs(d)); wp, wm = r[d > 0].sum(), r[d < 0].sum(); return (wp - wm) / (wp + wm)


VAR = {f"Hauptanalyse ({len(PA)} Paare)": PA, "Sensitivität: ohne Follikel-Verdacht": PA[~PA.ad0.isin(FOL) & ~PA.ad1.isin(FOL)]}
R = []
for var, pa in VAR.items():
    assert len(pa) <= U.shape[1], "bootstrap_columns in config/settings.yml is smaller than the number of pairs"
    for l in LIN:
        a = D.loc[pa.ad0, l].values; b = D.loc[pa.ad1, l].values; d = b - a; m = len(d)
        boot = np.array([r_rb(d[np.floor(U[i, :m] * m).astype(int)]) for i in range(len(U))], float); ki = np.nanquantile(boot, [.025, .975]) if np.isfinite(boot).any() else [np.nan] * 2
        R.append(dict(variante=var, familie="F7 main T-cell lineages, % of T cells (additional)", linie=l, n_paare=m, median_normal=np.median(a), median_adenom=np.median(b), median_diff=np.median(d),
                      adenom_hoeher=int((d > 0).sum()), r_rb=r_rb(d), ki_unten=ki[0], ki_oben=ki[1], p=wil(b, a)))
R = pd.DataFrame(R); R["q_bh"] = np.nan
for v, g in R.groupby("variante"): R.loc[g.index, "q_bh"] = bh(g.p.values)
R.to_csv(os.path.join(OUT, "ADD_08_tests.csv"), index=False)

# ---------------- figure and table
plt.rcParams.update(RC); plt.rcParams["svg.fonttype"] = "none"
fp = (PA.ad0.isin(FOL) | PA.ad1.isin(FOL)).values; H = R[R.variante == list(VAR)[0]].set_index("linie")
fig, axs = plt.subplots(1, 5, figsize=(7.4, 2.75), facecolor="white")
for ax, (l, lab), bu in zip(axs, LIN.items(), "ABCDE"):
    gepaart_prism(ax, D.loc[PA.ad0, l].values, D.loc[PA.ad1, l].values, lab, "% of T cells" if bu == "A" else "", q=H.loc[l, "q_bh"], fol=fp)
    ax.text(-0.42, 1.13, bu, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom")
fig.legend(handles=[Line2D([], [], marker="o", ls="", color=AD0, markersize=5, label="Ad0 (non-adenoma)"), Line2D([], [], marker="o", ls="", color=AD1, markersize=5, label="Ad1 (adenoma)"),
                    Line2D([], [], marker="^", ls="--", color=LINIE, markersize=5, label="follicle-suspect (NK/T panel)")], loc="lower center", ncol=3, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, -0.02))
plt.tight_layout(rect=(0, 0.07, 1, 1))
for ext in ("png", "pdf", "svg"): fig.savefig(os.path.join(OUT, "Fig_T_lineages_pct_of_T_cells." + ext), dpi=300, facecolor="white", bbox_inches="tight")
plt.close(fig)
EN = {l: x.replace("\n", " ") for l, x in LIN.items()}
W = pd.DataFrame({"pair": [f"P{i:02d}" for i in range(1, len(PA) + 1)], "pair with follicle-suspect sample": fp})
for l in LIN: W[f"{EN[l]} Ad0 (% of T cells)"] = D.loc[PA.ad0, l].values; W[f"{EN[l]} Ad1 (% of T cells)"] = D.loc[PA.ad1, l].values
S = R.drop(columns="familie"); S["linie"] = S.linie.map(EN); S["variante"] = np.where(S.variante == list(VAR)[0], "main analysis", "without follicle-suspect samples")
S.columns = ["analysis", "lineage", "pairs", "median Ad0 (%)", "median Ad1 (%)", "median difference", "pairs with higher value in Ad1", "r_rb", "95% CI lower", "95% CI upper", "p", "q (BH over 5 lineages)"]
with pd.ExcelWriter(os.path.join(OUT, "Table_T_lineages_pct_of_T_cells.xlsx")) as w: S.to_excel(w, sheet_name="statistics", index=False); W.to_excel(w, sheet_name="values_per_pair", index=False)
print(R.round(4).to_string(index=False))
