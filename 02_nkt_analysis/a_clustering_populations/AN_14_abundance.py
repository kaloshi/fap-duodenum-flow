# AN_14 - abundance per sublineage: share of all Lin- lymphocytes per sample (sublineages of AN_08), adenoma vs normal paired (pairs of AN_04),
# Wilcoxon, BH over all sublineages; figure with paired lines per sublineage.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
for _d in ['AN_08_Figures']: _os.makedirs(_d, exist_ok=True)
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import wilcoxon
H = cfg.stage("nkt_analysis")
LF = {"gd T": "#9467bd", "CD4": "#2ca02c", "CD8": "#d62728", "IEL-artige T (CD8dim/CD8-)": "#ff7f0e", "NK": "#17becf", "ILC": "#e377c2", "DP T": "#bcbd22", "nicht zuordenbar": "#b3b3b3"}
REIHE = ["gd T", "CD4 CD45RA+RO-", "CD4 Gedaechtnis", "CD4 Trm CD103+", "Treg", "CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "CD8 Trm", "IEL-artige T (CD8dim/CD8-)", "DP T",
         "NK", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)", "nicht zuordenbar"]
EN = {"gd T": "γδ T", "CD4 CD45RA+RO-": "CD4 CD45RA+RO−", "CD4 Gedaechtnis": "CD4 memory", "CD4 Trm CD103+": "CD4 Trm CD103+", "Treg": "Treg*",
      "CD8 CD45RA+RO-": "CD8 CD45RA+RO−", "CD8 CD69-": "CD8 CD69−", "CD8 CD69+ CD103-": "CD8 CD69+CD103−", "CD8 Trm": "CD8 Trm", "IEL-artige T (CD8dim/CD8-)": "IEL-like T (CD8dim/CD8−)", "DP T": "DP T",
      "NK": "NK", "ILC2 (CRTH2+)": "ILC2 (CRTH2+)", "ILC3 NKp44+": "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)": "ILC NKp44− (ILC1/ILC3 NKp44−)", "nicht zuordenbar": "unassigned"}
lin = lambda e: "CD4" if e.startswith("CD4") or e == "Treg" else "CD8" if e.startswith("CD8 ") else "ILC" if e.startswith("ILC") else e
def wilcox_wie_R(b, a):
    d = np.asarray(b, float) - np.asarray(a, float); dz = d[d != 0]
    if len(dz) == 0: return 1.0
    if len(dz) < 50 and len(np.unique(np.abs(dz))) == len(dz) and len(dz) == len(d): return wilcoxon(b, a, method="exact").pvalue
    return wilcoxon(b, a, zero_method="wilcox", correction=True, method="approx").pvalue
Z = pd.read_csv(os.path.join(H, "AN_08_zellen_sublinie.csv.gz")); PA = pd.read_csv(os.path.join(H, "AN_04_paare.csv"))
F = Z.groupby(["probe", "sublinie"]).size().unstack(fill_value=0); F = F.div(F.sum(1), axis=0) * 100; F = F.reindex(columns=REIHE, fill_value=0)
if cfg.settings()["treg_artefact_as_na"]:
    F.loc[F.index.isin(cfg.artefact_samples()), "Treg"] = np.nan
F.to_csv(os.path.join(H, "AN_14_abundanz_je_probe.csv"))
st = []
for s_ in REIHE:
    a = F.loc[PA.ad0, s_].values; b = F.loc[PA.ad1, s_].values; ok_ = np.isfinite(a) & np.isfinite(b); a, b = a[ok_], b[ok_]
    st.append(dict(sublinie=s_, n_paare=len(a), median_ad0=np.median(a), median_ad1=np.median(b), ad1_hoeher=int((b > a).sum()), p=wilcox_wie_R(b, a)))
S = pd.DataFrame(st); S["q_bh"] = bh(S.p); S.to_csv(os.path.join(H, "AN_14_abundanz_ad0_ad1.csv"), index=False)
pd.set_option("display.width", 200); print(S.round(3).to_string(index=False))
fig, ax = plt.subplots(2, 8, figsize=(19, 7.4)); ax = ax.ravel()
for k, s_ in enumerate(REIHE):
    g = ax[k]; a = F.loc[PA.ad0, s_].values; b = F.loc[PA.ad1, s_].values; ok_ = np.isfinite(a) & np.isfinite(b); a, b = a[ok_], b[ok_]; c = LF[lin(s_)]; r = S.iloc[k]
    for x0, x1 in zip(a, b): g.plot([0, 1], [x0, x1], color="#c8c8c8", lw=0.6, zorder=1)
    g.scatter(np.zeros(len(a)), a, s=12, color=c, zorder=2, edgecolor="white", lw=0.3); g.scatter(np.ones(len(b)), b, s=12, color=c, zorder=2, edgecolor="white", lw=0.3)
    for x, v in ((0, a), (1, b)): g.plot([x - 0.18, x + 0.18], [np.median(v)] * 2, color="#1a1a1a", lw=1.6, zorder=3)
    g.set_xticks([0, 1]); g.set_xticklabels(["normal", "adenoma"], fontsize=7.5); g.set_xlim(-0.4, 1.4); g.tick_params(axis="y", labelsize=7)
    sig = r.q_bh < 0.05; g.set_title(f"{EN[s_]}\nq = {r.q_bh:.3f}" if r.q_bh >= 0.001 else f"{EN[s_]}\nq < 0.001", fontsize=7.6, fontweight="bold" if sig else "normal", color="#1a1a1a" if sig else "#595959")
    for sp in ("top", "right"): g.spines[sp].set_visible(False)
    if k % 8 == 0: g.set_ylabel("% of Lin− lymphocytes", fontsize=7.5)
fig.suptitle(f"Sublineage abundance – FAP duodenum, normal vs adenoma ({len(PA)} paired donors, FINAL_K); Wilcoxon signed-rank, BH-FDR across sublineages; bold = q < 0.05", x=0.01, ha="left", fontsize=10.5, fontweight="bold")
fig.text(0.01, 0.005, "Lines = same donor; bars = median. * Treg only assigned in samples without FOXP3 artefact (see setting treg_artefact_as_na). NK/ILC: thresholds from paired unstained; ILC = CD3− Lin− CD127+ CD94− CD4−.", fontsize=7, color="#4d4d4d")
fig.tight_layout(rect=(0, 0.03, 1, 0.95))
for ext in ("svg", "pdf", "png"): fig.savefig(os.path.join(H, "AN_08_Figures", f"Abundance_sublineages_normal_vs_adenoma.{ext}"), dpi=200 if ext == "png" else None, facecolor="white")
