# ADD_07 - exhaustion/inhibitory receptors and HLA-DR, adenoma vs normal (paired), for CD4 T, CD8 T, CD8 Trm, non-IE CD8 Trm, IE-TRM and NK (exploratory).
# Method as SP_11 Z3: median asinh(x/6000) per sample and population (>= 30 cells); FOXP3, CXCR5, CD223 and granzyme B not evaluated in samples with the FOXP3
# staining artefact; delta z = median over pairs of (adenoma - normal) / SD of the marker over all samples of the population; paired Wilcoxon test; BH per population
# over the functional markers (identity markers are descriptive). No centring per run: both samples of a patient were acquired in the same run.
# Checks: medians recalculated from FCS = SP_11; tests of the three CD8 Trm rows = SP_11 Z3.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
import os, sys, glob
import numpy as np, pandas as pd, flowio
from scipy.stats import wilcoxon
import figure_style as ST
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

V = cfg.DATA; H = cfg.stage("nkt_spigelman"); A = cfg.stage("nkt_spigelman_input"); OUT = os.path.join(cfg.stage("additional"), "exhaustion"); os.makedirs(OUT, exist_ok=True)
LOG = []; ok = True
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
MARK = [m for m in MK if m not in ("Lineage", "Viability", "NKp80", "CD45")]
FOXM = ["FOXP3", "CXCR5", "CD223", "GranzymeB"]
IDENT = ["CD3", "CD4", "CD8a", "TCRgd", "CD45RA", "CD45RO", "CD69", "CD103", "CD94", "CD39"]
FUNK = [m for m in MARK if m not in IDENT]
FOX = [l for l in open(os.path.join(A, "AN_01b_foxp3_proben.txt")).read().split() if l]
MIN = 30
Z = pd.read_csv(os.path.join(A, "AN_08_zellen_sublinie.csv.gz"))
IE = pd.read_csv(os.path.join(A, "AN_24_je_probe.csv"), dtype={"spender": str})
P2 = pd.read_csv(os.path.join(A, "AN_02_proben.csv")).set_index("probe")
PA = pd.read_csv(os.path.join(A, "AN_04_paare.csv"))
K11 = pd.read_csv(os.path.join(H, "SP_11_kennwerte_je_probe.csv"))
Z3 = pd.read_csv(os.path.join(H, "SP_11_Z3_adenom_vs_normal.csv"))


def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)


# ---------------- readouts CD4 T / CD8 T (new) and control of CD8 Trm / NK against SP_11 ----------------
rows, ktr, pct = [], [], []
for p in IE.itertuples():
    well = P2.loc[p.probe, "well"]; zz = Z[Z.probe == p.probe]
    F = lese(glob.glob(os.path.join(V, f"NK_Run_{p.run}_entmischt", "FCS", "FINAL_K", well + " *.fcs"))[0]).iloc[zz.ev.values]
    X = pd.DataFrame(np.arcsinh(F[MARK].values / 6000), columns=MARK)
    for pop, m_ in (("CD4 T", zz.linie.values == "CD4"), ("CD8 T", zz.linie.values == "CD8"), ("CD8 Trm", zz.sublinie.values == "CD8 Trm"), ("NK", zz.sublinie.values == "NK")):
        n = int(m_.sum())
        if n < MIN:
            continue
        r = dict(probe=p.probe, run=p.run, gewebe=p.gewebe, population=pop, n=n); r.update(X.loc[m_, MARK].median().to_dict())
        (rows if pop in ("CD4 T", "CD8 T") else ktr).append(r)
        if pop == "CD8 Trm":
            pct.append(dict(probe=p.probe, n=n, **{m: np.nan if (m in FOXM and p.probe in FOX) else 100 * float((X.loc[m_, m] > CY[m]).mean()) for m in ("PD-1", "TIM-3", "TIGIT", "CD223", "HLA-DR")}))
KN = pd.DataFrame(rows); KN.loc[KN.probe.isin(FOX), FOXM] = np.nan
pd.DataFrame(pct).to_csv(os.path.join(OUT, "ADD_07_pct_positive_CD8Trm.csv"), index=False)  # descriptive, fixed thresholds
KT = pd.DataFrame(ktr); KT.loc[KT.probe.isin(FOX), FOXM] = np.nan
m = KT.merge(K11, on=["probe", "population"], suffixes=("", "_sp11"))
dmax = max(float(np.nanmax(np.abs(m[c].values - m[c + "_sp11"].values))) for c in MARK)
LOG.append(f"check recalculation from FCS vs SP_11 (CD8 Trm, NK): {len(m)} of {len(KT)} sample rows matched (SP_11: {int(K11.population.isin(['CD8 Trm', 'NK']).sum())}); "
           f"n equal {bool((m.n == m.n_sp11).all())}; max |Δ Median| {dmax:.2e}")
ok &= len(m) == len(KT) == int(K11.population.isin(["CD8 Trm", "NK"]).sum()) and bool((m.n == m.n_sp11).all()) and dmax < 1e-9
KN.to_csv(os.path.join(OUT, "ADD_07_per_sample.csv"), index=False)
K = pd.concat([KN, K11[K11.population.isin(["CD8 Trm", "Nicht-IE CD8 TRM", "IE-TRM", "NK"])]], ignore_index=True)


def wil(b, a):
    d = np.asarray(b, float) - np.asarray(a, float); dz = d[d != 0]
    if len(dz) == 0: return 1.0
    if len(dz) < 50 and len(np.unique(np.abs(dz))) == len(dz) and len(dz) == len(d): return wilcoxon(b, a, method="exact").pvalue
    return wilcoxon(b, a, zero_method="wilcox", correction=True, method="approx").pvalue


POPS = [("CD4 T", "CD4 T"), ("CD8 T", "CD8 T"), ("CD8 Trm", "CD8 Trm (cluster)"), ("Nicht-IE CD8 TRM", "Non-IE CD8 Trm"), ("IE-TRM", "IE-TRM"), ("NK", "NK")]
R = []
for pop, _ in POPS:
    d0 = K[K.population == pop].set_index("probe")
    for mk in MARK:
        x = pd.DataFrame({"n0": d0[mk].reindex(PA.ad0).values, "n1": d0[mk].reindex(PA.ad1).values}).dropna()
        sd = d0[mk].dropna().std(ddof=1)
        R.append(dict(population=pop, marker=mk, identitaet=mk in IDENT, n_paare=len(x), median_dz=float(((x.n1 - x.n0) / sd).median()) if len(x) else np.nan,
                      adenom_hoeher=int((x.n1 > x.n0).sum()), p=wil(x.n1.values, x.n0.values) if len(x) else np.nan))
R = pd.DataFrame(R); R["q_bh"] = np.nan
for pop, idx in R[~R.identitaet].groupby("population").groups.items():
    R.loc[idx, "q_bh"] = bh(R.loc[idx, "p"].values)
c = R.merge(Z3, on=["population", "marker"], suffixes=("", "_z3"))
dz3 = max(float((c.p - c.p_z3).abs().max()), float((c.q_bh - c.q_bh_z3).abs().max(skipna=True)), float((c.median_dz - c.median_dz_z3).abs().max()))
LOG.append(f"check of the TRM rows against SP_11 Z3: {len(c)} marker rows, max |Δ| (P, q, Δz) {dz3:.2e}, n equal {bool((c.n_paare == c.n_paare_z3).all())}")
ok &= len(c) == 3 * len(MARK) and dz3 < 1e-12 and bool((c.n_paare == c.n_paare_z3).all())
R.to_csv(os.path.join(OUT, "ADD_07_all_tests.csv"), index=False)

# ---------------- Heatmap ----------------
SP = [("PD-1", "PD-1"), ("TIM-3", "TIM-3"), ("TIGIT", "TIGIT"), ("CD223", "LAG-3 (CD223)§"), ("CD39", "CD39‡"), ("HLA-DR", "HLA-DR")]
G = R.set_index(["population", "marker"])
D = np.array([[G.loc[(p, mk), "median_dz"] for mk, _ in SP] for p, _ in POPS])
Qm = np.array([[G.loc[(p, mk), "q_bh"] for mk, _ in SP] for p, _ in POPS])
Nm = np.array([[G.loc[(p, mk), "n_paare"] for mk, _ in SP] for p, _ in POPS])
gr = float(np.ceil(np.nanmax(np.abs(D)) * 10) / 10)
fig = plt.figure(figsize=(ST.BREITE_CM * ST.CM, 4.95 * ST.CM))
W_, H_ = ST.BREITE_CM, 4.95
ax = lambda x0, y0, w, h: fig.add_axes([x0 / W_, y0 / H_, w / W_, h / H_])
rowlab_w, cw, gap, rh = 3.0, 1.45, 0.35, 0.52
x0 = 0.15 + rowlab_w; y0 = 0.55; hh = rh * len(POPS)
a1 = ax(x0, y0, cw * 5, hh); a2 = ax(x0 + cw * 5 + gap, y0, cw, hh)
norm = TwoSlopeNorm(vcenter=0, vmin=-gr, vmax=gr)
for a_, cols in ((a1, slice(0, 5)), (a2, slice(5, 6))):
    im = a_.imshow(D[:, cols], aspect="auto", cmap=ST.CMAP, norm=norm, interpolation="nearest")
    nc = D[:, cols].shape[1]
    a_.set_xticks(range(nc)); a_.set_xticklabels([t for _, t in SP[cols]], fontsize=7); a_.xaxis.tick_top(); a_.tick_params(length=0, pad=2)
    for x_ in np.arange(-0.5, nc, 1): a_.axvline(x_, color="white", lw=0.8)
    for y_ in np.arange(-0.5, len(POPS), 1): a_.axhline(y_, color="white", lw=0.8)
    for i in range(len(POPS)):
        for j in range(nc):
            if np.isfinite(Qm[i, cols][j]) and Qm[i, cols][j] < 0.05:
                a_.text(j, i + 0.22, "*", ha="center", va="center", fontsize=10, fontweight="bold", color="black")
    for s in a_.spines.values(): s.set_linewidth(0.5)
a1.set_yticks(range(len(POPS))); a1.set_yticklabels([t for _, t in POPS], fontsize=7)
a2.set_yticks([])
fig.text((x0 + cw * 2.5) / W_, (y0 + hh + 0.62) / H_, "Exhaustion / inhibitory receptors", ha="center", va="bottom", fontsize=7, fontweight="bold")
fig.text((x0 + cw * 5 + gap + cw / 2) / W_, (y0 + hh + 0.62) / H_, "Activation", ha="center", va="bottom", fontsize=7, fontweight="bold")
# n Paare rechts
xn = x0 + cw * 6 + gap + 0.15
fig.text(xn / W_, (y0 + hh + 0.08) / H_, "n pairs", ha="left", va="bottom", fontsize=7)
for i in range(len(POPS)):
    lo, hi = int(np.nanmin(Nm[i])), int(np.nanmax(Nm[i]))
    fig.text(xn / W_, (y0 + hh - rh * (i + 0.5)) / H_, f"{lo}" if lo == hi else f"{lo}–{hi}", ha="left", va="center", fontsize=7)
# Farbskala
cax = ax(xn + 1.25, y0 + 0.35, 0.22, hh - 0.7)
cb = fig.colorbar(im, cax=cax); cb.set_ticks([-gr, -gr / 2, 0, gr / 2, gr]); cb.ax.tick_params(labelsize=7, length=2, width=0.4); cb.outline.set_linewidth(0.4)
cb.set_label("Δz (adenoma − normal)", fontsize=7)
fig.text(x0 / W_, 0.12 / H_, "* q < 0.05 (BH within population); ‡ CD39 descriptive only (defines IE-TRM); § artefact-free samples only", ha="left", va="bottom", fontsize=7, color="#333333")
f_ = ST.pruefe_texte(fig, "S_Exhaustion_markers_adenoma_vs_normal", LOG)
ST.speichern(fig, os.path.join(OUT, "S_Exhaustion_markers_adenoma_vs_normal"))
EN = dict(POPS)
T = R[R.marker.isin([m for m, _ in SP])].copy()
T = pd.DataFrame({"Population": T.population.map(EN), "Marker": T.marker.map(dict(SP)).str.replace("[‡§]", "", regex=True), "n pairs": T.n_paare,
                  "Δz (median paired)": T.median_dz.round(2), "Pairs with adenoma higher": T.adenom_hoeher, "P (paired Wilcoxon)": T.p.map(lambda v: float(f"{v:.3g}")),
                  "q (BH within population, functional markers)": T.q_bh.map(lambda v: float(f"{v:.3g}") if np.isfinite(v) else np.nan)})
T.to_csv(os.path.join(OUT, "Table_S_exhaustion_heatmap_values.csv"), index=False)
print("\n".join(LOG)); sys.exit(0 if ok else 1)
