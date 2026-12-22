# ADD_09 - figure of the follicle criterion (no new test family): (A) B-like cells (Lin+ HLA-DR+ CD3-) as % of lymphocytes, normal vs adenoma, with the fixed threshold,
# (B) B-like cells against CXCR5+ cells among CD4 T cells and (C) against CD8 TRM (gated), per sample, Spearman correlation.
# The criterion uses the NK/T panel only, because B-like cells are part of its lymphocyte denominator (L3); in the MAC panel B cells are a readout themselves.
# Samples without evaluable CXCR5 (staining artefact) are missing in B. Checks: flag = threshold on the stored values; rho and p of B and C = NB_02.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
NFD = cfg.stage("nkt_final"); B = cfg.stage("nkt_bcells"); OUT = os.path.join(cfg.stage("additional"), "follicle_criterion"); os.makedirs(OUT, exist_ok=True)
SCHWELLE = 5.0; Y = "B-ähnlich (% L3)"
NF = pd.read_csv(os.path.join(NFD, "NF_01_je_probe.csv"), dtype={"spender": str}).set_index("probe"); R1 = pd.read_csv(os.path.join(NFD, "NF_01_ad0_ad1.csv"))
PA = pd.read_csv(os.path.join(cfg.stage("nkt_analysis"), "AN_04_paare.csv")); PA = PA[PA.ad0.isin(NF.index) & PA.ad1.isin(NF.index)].reset_index(drop=True)
NB = pd.read_csv(os.path.join(B, "NB_02_kennzahlen_je_probe.csv")); F1 = pd.read_csv(os.path.join(B, "NB_02_F1_signatur.csv")); F1 = F1[F1.gewebe == "alle"].set_index("signatur")
FOL = set(NF.index[NF.follikel_verdacht]); q = R1[R1.variante.str.startswith("Haupt") & (R1.kennwert == Y)].q_bh.item()
assert ((NF[Y] >= SCHWELLE) == NF.follikel_verdacht).all(), "flag differs from the threshold"
assert set(NB.probe) == set(NF.index) and NB.probe.is_unique, "sample sets differ"
B0, B1, OR, TI, GR, HE, PB = "#1f2d73", "#9b1c1c", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df", "#2a78d6"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.edgecolor": GR, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .6})
fig, ax = plt.subplots(1, 3, figsize=(7.2, 3.0), gridspec_kw=dict(wspace=.62, width_ratios=[.8, 1, 1])); fig.subplots_adjust(left=.09, right=.99, top=.80, bottom=.30)
punkte = lambda a, x, y, c: a.scatter(x, y, s=14, color=c, edgecolor="white", linewidth=.4, zorder=3)
dreieck = lambda a, x, y: a.scatter(x, y, s=26, marker="^", facecolor="white", edgecolor=OR, linewidth=1, zorder=4)
a = ax[0]
for r in PA.itertuples():
    f = r.ad0 in FOL or r.ad1 in FOL
    a.plot([0, 1], [NF.loc[r.ad0, Y], NF.loc[r.ad1, Y]], color=GR if f else "#9a9a9a", lw=.8 if f else .6, ls="--" if f else "-", zorder=1)
for x, ad, c in ((0, "Ad0", B0), (1, "Ad1", B1)):   # all samples, also those without partner
    d = NF[NF.ad == ad]; v = d[Y].values; f = d.follikel_verdacht.values.astype(bool)
    punkte(a, np.full((~f).sum(), x), v[~f], c); dreieck(a, np.full(f.sum(), x), v[f]); a.plot([x - .22, x + .22], [np.median(v)] * 2, color=TI, lw=1.3, zorder=5)
a.axhline(SCHWELLE, color=OR, lw=.8, ls="--", zorder=0); a.set_xticks([0, 1], ["Ad0", "Ad1"]); a.set_xlim(-.5, 1.5); a.set_ylabel("% of lymphocytes")
a.set_title(f"B-like cells\n(Lin$^+$HLA-DR$^+$CD3$^-$)\nq = {q:.3f} ({len(PA)} pairs)", fontsize=7.5, pad=6)
rows = []
for b, (c, yl, ti) in zip(ax[1:], [("CXCR5+ % CD4", "CXCR5$^+$ (% of CD4 T cells)", "B-like vs CXCR5$^+$ CD4 T cells"), ("CD8 TRM % T", "CD8 TRM, gated (% of T cells)", "B-like vs CD8 TRM (gated)")]):
    g = NB.dropna(subset=[c]); f = g.probe.isin(FOL).values; x, y = g["B-ähnlich % L3"].values, g[c].values; rho, p = spearmanr(x, y)
    assert len(g) == F1.loc[c, "n"] and abs(rho - F1.loc[c, "rho"]) < 1e-9 and abs(p - F1.loc[c, "p"]) < 1e-9, "correlation differs from NB_02"
    rows.append(dict(readout=c, n=len(g), rho=rho, p=p, n_follicle_suspect=int(f.sum())))
    punkte(b, x[~f], y[~f], PB); dreieck(b, x[f], y[f]); b.set_xscale("symlog", linthresh=1); b.set_xlim(-.05, max(25, 1.2 * x.max())); b.set_xticks([0, 1, 5, 10, 20], ["0", "1", "5", "10", "20"]); b.minorticks_off()
    b.axvline(SCHWELLE, color=OR, lw=.8, ls="--", zorder=0); b.set_xlabel("B-like cells (% of lymphocytes)"); b.set_ylabel(yl); b.grid(axis="y", color=HE, lw=.5); b.set_axisbelow(True)
    b.set_title(f"{ti}\nρ = {rho:.2f}, {'p < 0.001' if p < .001 else f'p = {p:.3f}'}, n = {len(g)}".replace("= -", "= −"), fontsize=7.5, pad=6)
for a_, l, x in zip(ax, "ABC", (-.42, -.36, -.36)): a_.text(x, 1.18, l, transform=a_.transAxes, fontsize=10, fontweight="bold")
P_ = lambda c, l: Line2D([], [], marker="o", ls="", color=c, markeredgecolor="white", markersize=4.5, label=l)
fig.legend(handles=[P_(B0, "Ad0 (non-adenoma)"), P_(B1, "Ad1 (adenoma)"), P_(PB, "Sample (B, C)"), Line2D([], [], marker="^", ls="", markerfacecolor="white", markeredgecolor=OR, markersize=5.5, label="Follicle-suspect sample"),
                    Line2D([], [], color=GR, ls="--", lw=.8, label="Pair with a follicle-suspect sample (A)"), Line2D([], [], color=OR, ls="--", lw=.8, label=f"Threshold: {SCHWELLE:.0f}% B-like cells")],
           loc="lower center", ncol=3, frameon=False, fontsize=7)
for e in ("pdf", "svg", "png"): fig.savefig(os.path.join(OUT, "Fig_follicle_criterion." + e), dpi=400)
pd.DataFrame(rows).to_csv(os.path.join(OUT, "ADD_09_correlations.csv"), index=False); print(pd.DataFrame(rows).round(4).to_string(index=False))
