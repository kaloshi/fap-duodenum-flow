# AN_12 - CD3- compartment (Lin- CD3- lymphocytes), descriptive: subclusters and UMAP coloured by marker. No test and no readout is based on it.
# Why: NK cells and ILC are assigned with thresholds (AN_08, AN_11). This figure shows where these markers lie among all CD3- cells, without using the thresholds for the clustering.
# At most 800 cells per sample (so that large samples do not dominate), 19 NK/ILC markers, each scaled between its 1st and 99th percentile; FlowSOM 8 x 8, Ward linkage of the node
# medians into 14 subclusters; UMAP (30 neighbours, min_dist 0.25). "Positive" in the profile table: above the 99.5th percentile of the paired unstained sample, as in AN_11.
# Outputs: AN_12_lin_cd3neg_zellen.csv.gz, AN_12_subcluster_profil.csv, AN_08_Figures/UMAP_CD3neg_subclusters.*  (UMAP coordinates of an existing output are reused if the cells are the same)
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import glob, os, re
import numpy as np, pandas as pd, anndata as ad, flowio, flowsom as fs, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.stats import gaussian_kde
H = cfg.stage("nkt_analysis"); G = cfg.stage("nkt_gating"); CLD = cfg.stage("nkt_artefacts"); OUT = os.path.join(H, "AN_12_lin_cd3neg_zellen.csv.gz")
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
P = pd.read_csv(os.path.join(H, "AN_02_proben.csv")); GZ = pd.read_csv(os.path.join(G, "GS_01_zahlen.csv"))
FEAT = ["c-kit", "NKp44", "CD127", "CRTH2", "CD56", "CD94", "CD45RA", "CD45RO", "CD69", "CD103", "CD49a", "CD38", "CD39", "HLA-DR", "CD25", "CD4", "CD8a", "TCRgd", "CD278"]
UM = ["c-kit", "NKp44", "CD127", "CRTH2", "CD56", "CD94", "CD4"]; SEED, NMAX = 20261021, 800


def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)


eins = lambda pat: sorted(glob.glob(pat))[0]; a = lambda df, m: np.arcsinh(df[m].values / 6000); rng = np.random.default_rng(SEED); TB = []
for q in P.itertuples():
    g = GZ[GZ.gruppe.str.startswith(f"Run {q.run}") & GZ.gruppe.str.contains(" gefärbt") & GZ.datei.str.startswith(q.well)].iloc[0]
    ms = np.load(os.path.join(G, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", g.gruppe) + "__" + g.datei + ".npy"))
    ca = np.load(os.path.join(CLD, "CL_01_mitglied", f"Run{q.run}_{q.well}.npy")); art = np.zeros(len(ms), bool); art[ca[ca[:, 2] == 1, 0]] = True
    E = os.path.join(cfg.DATA, f"NK_Run_{q.run}_entmischt"); ev = np.flatnonzero(ms & ~art); X = lese(eins(os.path.join(E, "FCS", "FINAL_K", q.well + " *.fcs"))).iloc[ev]
    U = lese(eins(os.path.join(E, "FCS_ungefaerbt_B", "FINAL_K", "F" + q.well[1:] + " *.fcs"))); fq = np.quantile(X["FSC-A"], [.025, .975]); sq = np.quantile(X["SSC-A"], [.025, .975])
    U = U[U["FSC-A"].between(*fq) & U["SSC-A"].between(*sq)]
    idx = np.flatnonzero((a(X, "Lineage") <= 1) & (a(X, "CD3") <= CY["CD3"])); idx = rng.choice(idx, min(NMAX, len(idx)), replace=False)
    T = pd.DataFrame({m: a(X, m)[idx] for m in FEAT}); T["probe"] = q.probe; T["ev"] = ev[idx]
    for m in UM: T[m + "+"] = T[m] > np.quantile(a(U, m), .995)
    TB.append(T)
TB = pd.concat(TB, ignore_index=True); lo, hi = TB[FEAT].quantile(.01), TB[FEAT].quantile(.99); X = ((TB[FEAT] - lo) / (hi - lo)).clip(-0.2, 1.2).values
var = pd.DataFrame({"channel": FEAT, "marker": FEAT, "pnn": FEAT, "pns": FEAT}, index=FEAT)
node = fs.FlowSOM(ad.AnnData(X, var=var), n_clusters=14, cols_to_use=FEAT, xdim=8, ydim=8, seed=SEED).get_cell_data().obs["clustering"].values.astype(int)
codes = pd.DataFrame(X, columns=FEAT).groupby(node).median(); lab = dict(zip(codes.index, fcluster(linkage(codes.values, "ward"), 14, "maxclust"))); TB["sc"] = [f"S{lab[n]:02d}" for n in node]
alt = pd.read_csv(OUT) if os.path.exists(OUT) else None
if alt is not None and len(alt) == len(TB) and (alt.probe.values == TB.probe.values).all() and (alt.ev.values == TB.ev.values).all():
    TB["umap1"], TB["umap2"] = alt.umap1.values, alt.umap2.values; print("UMAP coordinates of the existing output reused")
else:
    import umap
    TB[["umap1", "umap2"]] = umap.UMAP(n_neighbors=30, min_dist=0.25, random_state=SEED).fit_transform(X)
TB.to_csv(OUT, index=False)
PR = TB.groupby("sc")[[m + "+" for m in UM]].mean().mul(100).round(0); n = TB.groupby("sc").size(); PR.insert(0, "n", n); PR.insert(1, "% CD3−Lin−", (100 * n / len(TB)).round(1)); PR.to_csv(os.path.join(H, "AN_12_subcluster_profil.csv")); print(PR.to_string())
E_ = TB[["umap1", "umap2"]].values; pal = plt.get_cmap("tab20").colors; plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "pdf.fonttype": 42})
fig, ax = plt.subplots(2, 4, figsize=(19, 9.5)); ax = ax.ravel()
for i, c in enumerate(sorted(TB.sc.unique())):
    xy = E_[TB.sc.values == c]; ax[0].scatter(xy[:, 0], xy[:, 1], s=1, color=pal[i % 20], rasterized=True)
    if len(xy) > 20: x_, y_ = xy[np.argmax(gaussian_kde(xy.T)(xy.T))]; ax[0].text(x_, y_, c, fontsize=8, ha="center", va="center", bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.75))
ax[0].set_title("Lin− CD3− subclusters (FlowSOM 8 × 8, Ward 14)", fontsize=10)
for a_, m in zip(ax[1:], ["c-kit", "NKp44", "CD127", "CRTH2", "CD56", "CD94", "CD45RA"]):
    v = TB[m].values; o = np.argsort(v); vl, vh = np.quantile(v, [.02, .99]); s = a_.scatter(E_[o, 0], E_[o, 1], s=1, c=v[o], cmap="viridis", vmin=vl, vmax=vh, rasterized=True); a_.set_title(f"{m} (arcsinh)", fontsize=10); plt.colorbar(s, ax=a_, fraction=0.04)
for a_ in ax: a_.set_xticks([]); a_.set_yticks([]); a_.set_xlabel("UMAP 1", fontsize=8); a_.set_ylabel("UMAP 2", fontsize=8)
fig.suptitle(f"NK/T – Lin− CD3− cells ({len(TB):,} cells, at most {NMAX} per sample, {TB.probe.nunique()} samples)", fontsize=12); fig.tight_layout(rect=(0, 0, 1, 0.96)); os.makedirs(os.path.join(H, "AN_08_Figures"), exist_ok=True)
for ext in ("svg", "pdf", "png"): fig.savefig(os.path.join(H, "AN_08_Figures", "UMAP_CD3neg_subclusters." + ext), dpi=200, facecolor="white")
