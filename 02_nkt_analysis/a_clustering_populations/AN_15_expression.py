# AN_15 - marker expression per sublineage, normal vs adenoma: readout = median arcsinh per sample and sublineage (>= 30 cells); z-score over samples
# Sublineages of AN_08; all markers except Lineage, Viability, NKp80, CD45; FOXP3/CXCR5/CD223/granzyme B only in samples without FOXP3 artefact.
# Paired Wilcoxon test (pairs with >= 30 cells in both samples); BH over all tests. Figures: effect heat map (median delta z), exhaustion markers paired.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
for _d in ['AN_08_Figures']: _os.makedirs(_d, exist_ok=True)
import glob, os
import numpy as np, pandas as pd, flowio, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import wilcoxon
H = cfg.stage("nkt_analysis"); V = cfg.DATA
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
FOX = ["FOXP3", "CXCR5", "CD223", "GranzymeB"]; FOX_PROBEN = cfg.artefact_samples(); MIN = 30
MARK = [m for m in MK if m not in ("Lineage", "Viability", "NKp80", "CD45")]
REIHE = ["gd T", "CD4 CD45RA+RO-", "CD4 Gedaechtnis", "CD4 Trm CD103+", "Treg", "CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "CD8 Trm", "IEL-artige T (CD8dim/CD8-)",
         "NK", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)"]
EN = {"gd T": "γδ T", "CD4 CD45RA+RO-": "CD4 CD45RA+RO−", "CD4 Gedaechtnis": "CD4 memory", "CD4 Trm CD103+": "CD4 Trm CD103+", "Treg": "Treg*", "CD8 CD45RA+RO-": "CD8 CD45RA+RO−",
      "CD8 CD69-": "CD8 CD69−", "CD8 CD69+ CD103-": "CD8 CD69+CD103−", "CD8 Trm": "CD8 Trm", "IEL-artige T (CD8dim/CD8-)": "IEL-like T", "NK": "NK", "ILC2 (CRTH2+)": "ILC2", "ILC3 NKp44+": "ILC3 NKp44+",
      "ILC NKp44- (ILC1/ILC3 NKp44-)": "ILC NKp44−"}
def wilcox_wie_R(b, a):
    d = np.asarray(b, float) - np.asarray(a, float); dz = d[d != 0]
    if len(dz) == 0: return 1.0
    if len(dz) < 50 and len(np.unique(np.abs(dz))) == len(dz) and len(dz) == len(d): return wilcoxon(b, a, method="exact").pvalue
    return wilcoxon(b, a, zero_method="wilcox", correction=True, method="approx").pvalue
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
Z = pd.read_csv(os.path.join(H, "AN_08_zellen_sublinie.csv.gz")); P = pd.read_csv(os.path.join(H, "AN_02_proben.csv")); PA = pd.read_csv(os.path.join(H, "AN_04_paare.csv"))
rows = []
for p in P.itertuples():
    zz = Z[Z.probe == p.probe]; F = lese(glob.glob(os.path.join(V, f"NK_Run_{p.run}_entmischt", "FCS", "FINAL_K", p.well + " *.fcs"))[0]).iloc[zz.ev.values]
    A = pd.DataFrame(np.arcsinh(F[MARK].values / 6000), columns=MARK); A["sublinie"] = zz.sublinie.values
    for s_, d in A.groupby("sublinie"):
        if s_ in REIHE and len(d) >= MIN: rows.append(dict(probe=p.probe, sublinie=s_, n=len(d), **d[MARK].median().to_dict()))
K = pd.DataFrame(rows); K.loc[K.probe.isin(FOX_PROBEN), FOX] = np.nan; K.to_csv(os.path.join(H, "AN_15_kennwerte_je_probe.csv"), index=False)
st = []
for s_ in REIHE:
    Ks = K[K.sublinie == s_].set_index("probe")
    for m in MARK:
        mu, sd = Ks[m].mean(), Ks[m].std(ddof=1)
        ok = [(x, y) for x, y in zip(PA.ad0, PA.ad1) if x in Ks.index and y in Ks.index and np.isfinite(Ks.loc[x, m]) and np.isfinite(Ks.loc[y, m])]
        if len(ok) < 6: continue
        a = np.array([Ks.loc[x, m] for x, _ in ok]); b = np.array([Ks.loc[y, m] for _, y in ok])
        st.append(dict(sublinie=s_, marker=m, n_paare=len(ok), median_ad0=np.median(a), median_ad1=np.median(b), median_diff_asinh=np.median(b - a),
                       median_diff_z=np.median((b - a) / sd) if sd > 0 else 0.0, ad1_hoeher=int((b > a).sum()), p=wilcox_wie_R(b, a)))
S = pd.DataFrame(st); S["q_bh"] = bh(S.p); S.to_csv(os.path.join(H, "AN_15_expression_ad0_ad1.csv"), index=False)
pd.set_option("display.width", 220); print(f"{len(S)} tests; q < 0.05: {(S.q_bh < .05).sum()}"); print(S[S.q_bh < .1].sort_values("q_bh")[["sublinie", "marker", "n_paare", "median_ad0", "median_ad1", "median_diff_z", "ad1_hoeher", "p", "q_bh"]].round(3).to_string(index=False))
# Effekt-Heatmap
su = [s_ for s_ in REIHE if s_ in set(S.sublinie)]; mk = [m for m in MARK if m in set(S.marker)]
D = S.pivot(index="sublinie", columns="marker", values="median_diff_z").reindex(index=su, columns=mk); Q = S.pivot(index="sublinie", columns="marker", values="q_bh").reindex(index=su, columns=mk)
g = np.nanmax(np.abs(D.values)); cm = LinearSegmentedColormap.from_list("rdbu", ["#2166ac", "#ffffff", "#b2182b"])
fig, ax = plt.subplots(figsize=(0.34 * len(mk) + 3.2, 0.36 * len(su) + 2.2)); im = ax.imshow(D.values, cmap=cm, vmin=-g, vmax=g, aspect="auto")
for i in range(len(su)):
    for j in range(len(mk)):
        q = Q.values[i, j]
        if np.isfinite(q) and q < 0.05: ax.text(j, i, "***" if q < 0.001 else "**" if q < 0.01 else "*", ha="center", va="center", fontsize=7, color="#1a1a1a")
        elif not np.isfinite(D.values[i, j]): ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, color="#eeeeee"))
ax.set_xticks(range(len(mk))); ax.set_xticklabels([m + ("*" if m in FOX else "") for m in mk], rotation=55, ha="right", fontsize=7.5); ax.set_yticks(range(len(su))); ax.set_yticklabels([EN[s_] for s_ in su], fontsize=8)
cb = fig.colorbar(im, ax=ax, fraction=0.025); cb.set_label("median paired Δ z (adenoma − normal)", fontsize=7.5); cb.ax.tick_params(labelsize=6.5)
ax.set_title("Marker expression per sublineage, adenoma vs normal (paired, sample median arcsinh, z over samples)\n* q < 0.05, ** q < 0.01, *** q < 0.001 (BH over all tests); grey = < 6 pairs with ≥ 30 cells; marker* = only samples without FOXP3 artefact",
             fontsize=9, loc="left")
fig.tight_layout()
for ext in ("svg", "pdf", "png"): fig.savefig(os.path.join(H, "AN_08_Figures", f"Expression_effects_sublineages.{ext}"), dpi=200 if ext == "png" else None, facecolor="white")
plt.close(fig)
# exhaustion markers, paired: PD-1, TIM-3, CD39, TIGIT, CD223 on CD8 Trm, CD4 memory, CD4 Trm, NK, ILC NKp44-
EX = ["PD-1", "TIM-3", "CD39", "TIGIT", "CD223"]; SU = ["CD8 Trm", "CD4 Gedaechtnis", "CD4 Trm CD103+", "NK", "ILC NKp44- (ILC1/ILC3 NKp44-)"]
fig, ax = plt.subplots(len(SU), len(EX), figsize=(2.3 * len(EX), 2.1 * len(SU)))
for i, s_ in enumerate(SU):
    Ks = K[K.sublinie == s_].set_index("probe")
    for j, m in enumerate(EX):
        g_ = ax[i, j]; ok = [(x, y) for x, y in zip(PA.ad0, PA.ad1) if x in Ks.index and y in Ks.index and np.isfinite(Ks.loc[x, m]) and np.isfinite(Ks.loc[y, m])]
        a = np.array([Ks.loc[x, m] for x, _ in ok]); b = np.array([Ks.loc[y, m] for _, y in ok])
        for x0, x1 in zip(a, b): g_.plot([0, 1], [x0, x1], color="#c8c8c8", lw=0.6)
        g_.scatter(np.zeros(len(a)), a, s=9, color="#2166ac"); g_.scatter(np.ones(len(b)), b, s=9, color="#b2182b")
        for x, v in ((0, a), (1, b)):
            if len(v): g_.plot([x - 0.18, x + 0.18], [np.median(v)] * 2, color="#1a1a1a", lw=1.4)
        r = S[(S.sublinie == s_) & (S.marker == m)]; q = r.q_bh.iloc[0] if len(r) else np.nan
        g_.set_title(f"{EN[s_]} · {m}{'*' if m in FOX else ''}\nn = {len(ok)}, q = {q:.3f}" if np.isfinite(q) else f"{EN[s_]} · {m}\n< 6 pairs", fontsize=7, fontweight="bold" if np.isfinite(q) and q < 0.05 else "normal")
        g_.set_xticks([0, 1]); g_.set_xticklabels(["normal", "adenoma"], fontsize=6.5); g_.set_xlim(-0.4, 1.4); g_.tick_params(axis="y", labelsize=6)
        for sp in ("top", "right"): g_.spines[sp].set_visible(False)
fig.suptitle("Exhaustion markers (always shown): sample median arcsinh per sublineage, paired normal → adenoma", fontsize=10, fontweight="bold", x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.97))
for ext in ("svg", "pdf", "png"): fig.savefig(os.path.join(H, "AN_08_Figures", f"Exhaustion_markers_paired.{ext}"), dpi=200 if ext == "png" else None, facecolor="white")
