# AN_08 - cell-wise sublineages, heat maps and UMAP of the NK/T panel
# Main T lineage ("container") per FlowSOM node = most frequent cell category of the node (AN_02/03); sublineages cell-wise by fixed thresholds in a fixed order:
#   CD4: Treg (FOXP3+ CD127-; only samples without FOXP3 artefact) -> CD69+ CD103+ = Trm CD103+ -> CD45RA+ CD45RO- -> rest memory; CD8: CD69+ CD103+ = Trm -> CD45RA+ CD45RO- -> CD69+ CD103- -> CD69-;
#   DN: TCRgd+ -> gd T, else IEL-like T; CD3-: NK (CD56+ CD94+ TCRgd- CD4-), ILC (CD127+ CD94- CD4- CD3-): ILC2 CRTH2+, ILC3 NKp44+, rest NKp44-; all other CD3- cells unassigned.
# Fine clusters = Ward metaclusters (T01-T24, N01-N16); label = sublineage of most cells (plus a second one if >= 20 %).
# Heat map: z-score of the cluster medians per marker (across rows), markers hierarchically ordered; left: cell number (log10), lineage and cluster strips. UMAP of a balanced sample of cells.
# Cluster colours = shades of the lineage colour.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
for _d in ['AN_08_Figures']: _os.makedirs(_d, exist_ok=True)
import glob, os, re, colorsys
import numpy as np, pandas as pd, flowio, umap, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from matplotlib.colors import LinearSegmentedColormap, to_rgb, to_hex
from scipy.stats import gaussian_kde
from matplotlib.ticker import FixedLocator, NullFormatter, FixedFormatter
from scipy.cluster.hierarchy import linkage, leaves_list
H = cfg.stage("nkt_analysis"); V = cfg.DATA
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
FOX = ["FOXP3", "CXCR5", "CD223", "GranzymeB"]; FOX_PROBEN = cfg.artefact_samples()
LINIEN_FARBEN = {"B-Zellen": "#1f77b4", "Myeloid": "#8c564b", "gd T": "#9467bd", "CD4": "#2ca02c", "CD8": "#d62728", "IEL-artige T (CD8dim/CD8-)": "#ff7f0e",
                 "NK": "#17becf", "ILC": "#e377c2", "DP T": "#bcbd22", "nicht zuordenbar": "#b3b3b3"}
EINHEIT_REIHE = ["gd T", "CD4 CD45RA+RO-", "CD4 Gedaechtnis", "CD4 Trm CD103+", "Treg", "CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "CD8 Trm",
                 "IEL-artige T (CD8dim/CD8-)", "DP T", "NK", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)", "nicht zuordenbar"]
EN = {"gd T": "γδ T", "CD4 CD45RA+RO-": "CD4 CD45RA+RO−", "CD4 Gedaechtnis": "CD4 memory", "CD4 Trm CD103+": "CD4 Trm CD103+", "Treg": "Treg",
      "CD8 CD45RA+RO-": "CD8 CD45RA+RO−", "CD8 CD69-": "CD8 CD69−", "CD8 CD69+ CD103-": "CD8 CD69+CD103−", "CD8 Trm": "CD8 Trm", "IEL-artige T (CD8dim/CD8-)": "IEL-like T (CD8dim/CD8−)",
      "DP T": "DP T", "NK": "NK", "ILC2 (CRTH2+)": "ILC2 (CRTH2+)", "ILC3 NKp44+": "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)": "ILC NKp44− (ILC1/ILC3 NKp44−)", "nicht zuordenbar": "unassigned",
      "CD4": "CD4", "CD8": "CD8", "ILC": "ILC"}
linie_von = lambda e: "CD4" if e.startswith("CD4") or e == "Treg" else "CD8" if e.startswith("CD8 ") else "ILC" if e.startswith("ILC") else e
Z = pd.read_csv(os.path.join(H, "AN_03_zuordnung.csv.gz")); P = pd.read_csv(os.path.join(H, "AN_02_proben.csv"))
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
A = []; UMK = ["CD127", "CD94", "CD4", "CRTH2", "NKp44", "CD56", "TCRgd", "CD3"]; UT = []   # thresholds from the paired unstained sample (99.5 %, scatter window) per sample
for p in P.itertuples():
    zz = Z[Z.probe == p.probe]; E_ = os.path.join(V, f"NK_Run_{p.run}_entmischt"); F = lese(glob.glob(os.path.join(E_, "FCS", "FINAL_K", p.well + " *.fcs"))[0]).iloc[zz.ev.values]
    A.append(pd.DataFrame(np.arcsinh(F[MK].values / 6000), columns=MK, index=zz.index))
    U_ = lese(glob.glob(os.path.join(E_, "FCS_ungefaerbt_B", "FINAL_K", "F" + p.well[1:] + " *.fcs"))[0]); fq = np.quantile(F["FSC-A"], [.025, .975]); sq = np.quantile(F["SSC-A"], [.025, .975])
    U_ = U_[U_["FSC-A"].between(*fq) & U_["SSC-A"].between(*sq)]; UT.append(dict(probe=p.probe, **{m: float(np.quantile(np.arcsinh(U_[m].values / 6000), .995)) for m in UMK}))
A = pd.concat(A).loc[Z.index]; pz = {m: (A[m] > CY[m]).values for m in MK if m in CY and np.isfinite(CY[m])}
sauber = ~Z.probe.isin(FOX_PROBEN).values; T = (Z.ebene == "T").values
# ---- container per T node (majority of the cell category)
kat = np.where(pz["TCRgd"], "gd T", np.where(pz["CD4"] & pz["CD8a"], "DP T", np.where(pz["CD4"], "CD4", np.where(pz["CD8a"], "CD8", "IEL-artige T (CD8dim/CD8-)"))))
cont = np.full(len(Z), "", object)
knt = pd.DataFrame({"node": Z.node.values[T], "kat": kat[T]}).groupby("node").kat.agg(lambda k: k.value_counts().index[0])
cont[T] = knt.loc[Z.node.values[T]].values
fein = np.full(len(Z), "", object); lin = cont.copy()
c4, c8 = cont == "CD4", cont == "CD8"
treg = c4 & sauber & pz["FOXP3"] & ~pz["CD127"]; fein[treg] = "Treg"
m = c4 & (fein == "") & pz["CD103"] & pz["CD69"]; fein[m] = "CD4 Trm CD103+"
m = c4 & (fein == "") & pz["CD45RA"] & ~pz["CD45RO"]; fein[m] = "CD4 CD45RA+RO-"
fein[c4 & (fein == "")] = "CD4 Gedaechtnis"
m = c8 & pz["CD103"] & pz["CD69"]; fein[m] = "CD8 Trm"
m = c8 & (fein == "") & pz["CD45RA"] & ~pz["CD45RO"]; fein[m] = "CD8 CD45RA+RO-"
m = c8 & (fein == "") & pz["CD69"]; fein[m] = "CD8 CD69+ CD103-"
fein[c8 & (fein == "")] = "CD8 CD69-"
dn = cont == "IEL-artige T (CD8dim/CD8-)"; m = dn & pz["TCRgd"]; fein[m] = "gd T"; lin[m] = "gd T"; fein[dn & (fein == "")] = "IEL-artige T (CD8dim/CD8-)"
fein[cont == "gd T"] = "gd T"; fein[cont == "DP T"] = "DP T"
# ---- CD3-: NK and ILC, thresholds from the unstained sample; ILC defined by CD127 (c-kit is not used)
N = ~T; UTd = pd.DataFrame(UT).set_index("probe"); pd.DataFrame(UT).to_csv(os.path.join(H, "AN_08_schwellen_ungefaerbt.csv"), index=False)
pu = {m: A[m].values > UTd.loc[Z.probe.values, m].values for m in UMK}; CD127_TAL = float("nan")
nk = N & pu["CD56"] & pu["CD94"] & ~pu["TCRgd"] & ~pu["CD4"]; fein[nk] = "NK"; lin[nk] = "NK"
# ILC: CD3 below the valley (level N) and also <= 99.5 % of the paired unstained sample, so that T cells with low CD3 are not counted as ILC
ilc = N & ~nk & pu["CD127"] & ~pu["CD94"] & ~pu["CD4"] & ~pu["CD3"]
for nm_, mm in (("ILC2 (CRTH2+)", ilc & pu["CRTH2"]), ("ILC3 NKp44+", ilc & ~pu["CRTH2"] & pu["NKp44"]), ("ILC NKp44- (ILC1/ILC3 NKp44-)", ilc & ~pu["CRTH2"] & ~pu["NKp44"])):
    fein[mm] = nm_; lin[mm] = "ILC"
rest = N & (fein == ""); fein[rest] = "nicht zuordenbar"; lin[rest] = "nicht zuordenbar"
Z["container"], Z["sublinie"], Z["linie"] = cont, fein, lin
Z[["probe", "ev", "ebene", "node", "meta", "container", "linie", "sublinie"]].to_csv(os.path.join(H, "AN_08_zellen_sublinie.csv.gz"), index=False)
# ---- cluster assignment, labels, colours
ZU = []
for cl, d in Z.groupby("meta"):
    vc = d.sublinie.value_counts(normalize=True); s1, a1 = vc.index[0], vc.iloc[0]; s2, a2 = (vc.index[1], vc.iloc[1]) if len(vc) > 1 else (None, 0)
    et = f"{cl}  {EN[s1]} ({100 * a1:.0f} %)" + (f" · {EN[s2]} ({100 * a2:.0f} %)" if s2 and a2 >= 0.20 else "")
    ZU.append(dict(cluster=cl, n_cluster=len(d), hauptlinie=linie_von(s1), sublinie_1=s1, anteil_1=a1, sublinie_2=s2, anteil_2=a2, etikett=et,
                   zusammensetzung="; ".join(f"{EN[k]} {100 * v:.1f}%" for k, v in vc.items() if v >= 0.005)))
ZU = pd.DataFrame(ZU)
ZU["ord"] = ZU.sublinie_1.map(lambda s: EINHEIT_REIHE.index(s)); ZU = ZU.sort_values(["ord", "n_cluster"], ascending=[True, False]).reset_index(drop=True)
def abstufen(basis, v):
    r, g_, b = to_rgb(basis); h, l, s = colorsys.rgb_to_hls(r, g_, b); l = l * (1 + v) if v < 0 else l + (1 - l) * v
    return to_hex(colorsys.hls_to_rgb(h, min(max(l, 0), 1), s))
ZU["farbe_linie"] = ZU.hauptlinie.map(LINIEN_FARBEN)
for L, d in ZU.groupby("hauptlinie"):
    st = [0.0] if len(d) == 1 else np.linspace(-0.30, 0.34, len(d))
    ZU.loc[d.index, "farbe_cluster"] = [abstufen(LINIEN_FARBEN[L], s) for s in st]
ZU.to_csv(os.path.join(H, "AN_08_cluster_zuordnung.csv"), index=False)
os.makedirs(os.path.join(H, "AN_08_Figures"), exist_ok=True)
def sichern(fig, name):
    for ext in ("svg", "pdf", "png"): fig.savefig(os.path.join(H, "AN_08_Figures", f"{name}.{ext}"), dpi=200 if ext == "png" else None, bbox_inches="tight", facecolor="white")
    plt.close(fig)
# ---- heat map
HM_MK = [m for m in MK if m != "Viability"]
med = A.groupby(Z.meta)[HM_MK].median()
for m_ in FOX: med[m_] = A[sauber].groupby(Z.meta[sauber])[m_].median()
med = med.loc[ZU.cluster]; S = (med - med.mean()) / med.std(ddof=1); S = S.fillna(0)
mo = leaves_list(linkage(S.T.values, "average", metric="euclidean")); S = S.iloc[:, mo]
pd.DataFrame({"cluster": np.repeat(S.index, S.shape[1]), "etikett": np.repeat(ZU.etikett.values, S.shape[1]), "marker": np.tile(S.columns, len(S)),
              "median": med[S.columns].values.ravel(), "z": S.values.ravel(), "n": np.repeat(ZU.n_cluster.values, S.shape[1])}).to_csv(os.path.join(H, "AN_08_heatmap_werte.csv"), index=False)
gr = np.abs(S.values).max(); cm = LinearSegmentedColormap.from_list("rdbu", ["#2166ac", "#ffffff", "#b2182b"])
# fixed geometry in inches (no overlapping text)
nz, nm_ = len(S), S.shape[1]; zh = 0.17; hm_b = 0.26 * nm_; oben, unten = 2.0, 0.55
W = 0.25 + 1.0 + 0.05 + 0.18 + 0.18 + 0.05 + hm_b + 3.9 + 1.7; Hh = oben + zh * nz + unten
fig = plt.figure(figsize=(W, Hh)); ax_ = lambda x, y, w, h: fig.add_axes([x / W, y / Hh, w / W, h / Hh])
y0, hh = unten, zh * nz; x = 0.25
a0 = ax_(x, y0, 1.0, hh); x += 1.05; a1 = ax_(x, y0, 0.18, hh); x += 0.18; a2 = ax_(x, y0, 0.18, hh); x += 0.23; a3 = ax_(x, y0, hm_b, hh)
x_leg = x + hm_b + 3.9
yy = np.arange(nz)
a0.barh(yy, ZU.n_cluster.values, color="#8c8c8c", height=0.72); a0.set_xscale("log"); a0.invert_xaxis(); a0.set_ylim(nz - 0.5, -0.5); a0.set_yticks([])
a0.xaxis.set_major_locator(FixedLocator([1e2, 1e3, 1e4])); a0.xaxis.set_major_formatter(FixedFormatter(["100", "1k", "10k"])); a0.xaxis.set_minor_formatter(NullFormatter()); a0.set_xlabel("cells (log10)", fontsize=6.4, color="#595959"); a0.tick_params(labelsize=5.6, colors="#595959"); [sp.set_visible(False) for sp in a0.spines.values()]; a0.grid(axis="x", color="#e0e0e0", lw=0.25)
for a_, col in ((a1, ZU.farbe_linie), (a2, ZU.farbe_cluster)):
    for i, c in enumerate(col): a_.add_patch(plt.Rectangle((0, i - 0.5), 1, 1, color=c, ec="white", lw=0.3))
    a_.set_xlim(0, 1); a_.set_ylim(nz - 0.5, -0.5); a_.axis("off")
im = a3.imshow(S.values, aspect="auto", cmap=cm, vmin=-gr, vmax=gr, interpolation="nearest")
a3.set_xticks(range(nm_)); a3.set_xticklabels([c + ("*" if c in FOX else "†" if c == "NKp80" else "") for c in S.columns], rotation=55, ha="left", fontsize=7)
a3.xaxis.tick_top(); a3.set_yticks(yy); a3.yaxis.tick_right(); a3.set_yticklabels(ZU.etikett, fontsize=6.6); a3.tick_params(length=0)
for x_ in np.arange(-0.5, nm_, 1): a3.axvline(x_, color="white", lw=0.15)
for y_ in np.arange(-0.5, nz, 1): a3.axhline(y_, color="white", lw=0.15)
cax = ax_(x_leg, y0 + hh - 1.6, 0.14, 1.5); cb = fig.colorbar(im, cax=cax); cb.set_label("z-score", fontsize=7); cb.ax.tick_params(labelsize=6)
lg = ax_(x_leg - 0.05, y0 + hh - 3.9, 1.6, 2.0); lg.axis("off")
han = [plt.Rectangle((0, 0), 1, 1, color=LINIEN_FARBEN[L]) for L in ZU.hauptlinie.unique()]
lg.legend(han, [EN.get(L, L) for L in ZU.hauptlinie.unique()], title="Main lineage", loc="upper left", fontsize=6.4, title_fontsize=7.2, frameon=False)
fig.text(0.25 / W, 1 - 0.22 / Hh, "C  Cluster marker profiles and sublineage assignment – FAP duodenum, NK/T panel (FINAL_K)", ha="left", va="top", fontsize=11, fontweight="bold")
fig.text(0.25 / W, 1 - 0.50 / Hh, "Fine clusters (FlowSOM 10×10 per level, Ward metaclusters T 24 / CD3− 16). Sublineages assigned cell-wise (rules in the header of this script); each row names the sublineage of most of its cells with its share,\n"
         "and a second one if it holds ≥ 20 %. Strips: main lineage | cluster (colours as in the UMAP). z-score of the median expression per marker across rows (arcsinh, cofactor 6000); markers hierarchically grouped.\n"
         "* only samples without FOXP3 artefact; Treg assigned in those samples only. † NKp80 channel unreliable (unmixing). NK/ILC (CD3−): thresholds from paired unstained (99.5 %); ILC = CD127+ CD94− CD4−; c-kit not used (no positive population).", ha="left", va="top", fontsize=6.6, color="#4d4d4d")
sichern(fig, "Heatmap_fine_sublineages_clusters")
# ---- UMAP of a balanced sample of cells, label at the densest position
feat = [m for m in MK if m not in ["Lineage", "Viability", "CD45", "NKp80", "CD3"] + FOX] + ["CD3"]
rng = np.random.default_rng(20261021); proz = 45000 // len(P)
idx = np.concatenate([rng.choice(np.flatnonzero(Z.probe.values == pr), min(proz, (Z.probe.values == pr).sum()), replace=False) for pr in P.probe])
X = A.iloc[idx][feat].values; X = (X - X.mean(0)) / X.std(0)
UMAP_FILE = os.path.join(H, "AN_08_umap_punkte.csv.gz")
if cfg.settings()["umap_reuse_coordinates"] and os.path.exists(UMAP_FILE):
    _u = pd.read_csv(UMAP_FILE); assert (_u.zeile.values == Z.index[idx]).all(), "stored UMAP coordinates belong to another cell sample"
    E = _u[["umap1", "umap2"]].values
else:
    E = umap.UMAP(n_neighbors=30, min_dist=0.3, random_state=20261021).fit_transform(X)
pd.DataFrame({"zeile": Z.index[idx], "probe": Z.probe.values[idx], "ev": Z.ev.values[idx], "meta": Z.meta.values[idx], "umap1": E[:, 0], "umap2": E[:, 1]}).to_csv(os.path.join(H, "AN_08_umap_punkte.csv.gz"), index=False)
fz = dict(zip(ZU.cluster, ZU.farbe_cluster)); cl = Z.meta.values[idx]; lin_i = Z.linie.values[idx]
def dichteste(xy):
    if len(xy) < 5: return xy.mean(0)
    k = gaussian_kde(xy.T); return xy[np.argmax(k(xy.T))]
for art in ("clusters", "main_lineages"):
    fig, ax = plt.subplots(figsize=(10.4, 6.4) if art == "clusters" else (7.2, 5.0))
    if art == "clusters":
        ax.scatter(E[:, 0], E[:, 1], s=0.6, c=[fz[c] for c in cl], linewidths=0, rasterized=True)
        for c in ZU.cluster:
            k = cl == c
            if k.sum() >= 10:
                x_, y_ = dichteste(E[k]); ax.text(x_, y_, c, fontsize=6.4, ha="center", va="center", color="#1a1a1a", bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.7))
        han = [plt.Line2D([], [], marker="o", ls="", color=fz[c], markersize=4.5) for c in ZU.cluster]
        ax.legend(han, ZU.etikett, title="Cluster  sublineage", fontsize=5.4, title_fontsize=6.2, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), ncol=2)
        ax.set_title("UMAP – fine clusters coloured as shades of their main lineage", fontsize=10, loc="left", fontweight="bold")
    else:
        for L in [l for l in LINIEN_FARBEN if l in set(lin_i)]:
            k = lin_i == L; ax.scatter(E[k, 0], E[k, 1], s=0.6, c=LINIEN_FARBEN[L], linewidths=0, rasterized=True, label=EN.get(L, L))
        ax.legend(markerscale=8, fontsize=6.4, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), title="Main lineage", title_fontsize=7)
        ax.set_title("UMAP – main lineages (cell-wise)", fontsize=10, loc="left", fontweight="bold")
    ax.text(0, -0.06, f"{len(idx):,} of {len(Z):,} cells drawn (equal number per sample, {len(P)} samples); FINAL_K, user gate, Lin−, artefact clusters removed".replace(",", " "),
            transform=ax.transAxes, fontsize=6.2, color="#595959")
    ax.set_xlabel("UMAP 1", fontsize=7); ax.set_ylabel("UMAP 2", fontsize=7); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color("#cccccc"); s.set_linewidth(0.3)
    sichern(fig, f"UMAP_fine_{art}" if art == "clusters" else "UMAP_coarse_main_lineages")
# ---- heat map B (one row per sublineage, cell-wise) and UMAP by sublineage
eh = [e for e in EINHEIT_REIHE if (Z.sublinie == e).sum() >= 10]
nE = Z.sublinie.value_counts().reindex(eh).values; LE = [linie_von(e) for e in eh]
fE = {}
for L in dict.fromkeys(LE):
    ii = [i for i, l in enumerate(LE) if l == L]; st = [0.0] if len(ii) == 1 else np.linspace(-0.30, 0.34, len(ii))
    for i, v in zip(ii, st): fE[eh[i]] = abstufen(LINIEN_FARBEN[L], v)
medE = A.groupby(Z.sublinie)[HM_MK].median()
for m_ in FOX: medE[m_] = A[sauber].groupby(Z.sublinie[sauber])[m_].median()
medE = medE.loc[eh]; SE = ((medE - medE.mean()) / medE.std(ddof=1)).fillna(0); SE = SE.iloc[:, leaves_list(linkage(SE.T.values, "average"))]
pd.DataFrame({"sublinie": np.repeat(SE.index, SE.shape[1]), "marker": np.tile(SE.columns, len(SE)), "median": medE[SE.columns].values.ravel(), "z": SE.values.ravel(),
              "n": np.repeat(nE, SE.shape[1])}).to_csv(os.path.join(H, "AN_08_heatmap_sublinien_werte.csv"), index=False)
grE = np.abs(SE.values).max(); nz2, nm2 = len(SE), SE.shape[1]; zh2 = 0.24; W2 = 0.25 + 1.0 + 0.05 + 0.18 + 0.23 + 0.26 * nm2 + 2.6 + 1.7; H2 = 2.0 + zh2 * nz2 + 0.55
fig = plt.figure(figsize=(W2, H2)); axb = lambda x, y, w, h: fig.add_axes([x / W2, y / H2, w / W2, h / H2]); hh2 = zh2 * nz2
b0 = axb(0.25, 0.55, 1.0, hh2); b1 = axb(1.30, 0.55, 0.18, hh2); b3 = axb(1.53, 0.55, 0.26 * nm2, hh2)
b0.barh(range(nz2), nE, color="#8c8c8c", height=0.72); b0.set_xscale("log"); b0.invert_xaxis(); b0.set_ylim(nz2 - 0.5, -0.5); b0.set_yticks([])
b0.xaxis.set_major_locator(FixedLocator([1e2, 1e3, 1e4])); b0.xaxis.set_major_formatter(FixedFormatter(["100", "1k", "10k"])); b0.xaxis.set_minor_formatter(NullFormatter()); b0.set_xlabel("cells (log10)", fontsize=6.4, color="#595959"); b0.tick_params(labelsize=5.6, colors="#595959"); [sp.set_visible(False) for sp in b0.spines.values()]
for i, e in enumerate(eh): b1.add_patch(plt.Rectangle((0, i - 0.5), 1, 1, color=LINIEN_FARBEN[LE[i]], ec="white", lw=0.3))
b1.set_xlim(0, 1); b1.set_ylim(nz2 - 0.5, -0.5); b1.axis("off")
imE = b3.imshow(SE.values, aspect="auto", cmap=cm, vmin=-grE, vmax=grE, interpolation="nearest")
b3.set_xticks(range(nm2)); b3.set_xticklabels([c + ("*" if c in FOX else "†" if c == "NKp80" else "") for c in SE.columns], rotation=55, ha="left", fontsize=7); b3.xaxis.tick_top()
b3.set_yticks(range(nz2)); b3.yaxis.tick_right(); b3.set_yticklabels([f"{EN[e]}  (n = {n:,})".replace(",", " ") for e, n in zip(eh, nE)], fontsize=7.4); b3.tick_params(length=0)
for x_ in np.arange(-0.5, nm2, 1): b3.axvline(x_, color="white", lw=0.15)
for y_ in np.arange(-0.5, nz2, 1): b3.axhline(y_, color="white", lw=0.15)
xl = 1.53 + 0.26 * nm2 + 2.6; cb2 = fig.colorbar(imE, cax=axb(xl, 0.55 + hh2 - 1.6, 0.14, 1.5)); cb2.set_label("z-score", fontsize=7); cb2.ax.tick_params(labelsize=6)
lg2 = axb(xl - 0.05, 0.55 + hh2 - 3.7, 1.6, 1.9); lg2.axis("off")
lg2.legend([plt.Rectangle((0, 0), 1, 1, color=LINIEN_FARBEN[L]) for L in dict.fromkeys(LE)], [EN.get(L, L) for L in dict.fromkeys(LE)], title="Main lineage", loc="upper left", fontsize=6.4, title_fontsize=7.2, frameon=False)
fig.text(0.25 / W2, 1 - 0.22 / H2, "B  Sublineage marker profiles – FAP duodenum, NK/T panel (FINAL_K)", ha="left", va="top", fontsize=11, fontweight="bold")
fig.text(0.25 / W2, 1 - 0.50 / H2, "One row per sublineage (cells assigned cell-wise). z-score of the median expression per marker across rows (arcsinh, cofactor 6000); markers hierarchically grouped.\n"
         "T sublineages by the rules in the header of this script; NK/ILC (CD3−): thresholds from paired unstained (99.5 %), ILC = CD127+ CD94− CD4−, ILC2 CRTH2+, ILC3 NKp44+, ILC NKp44− (ILC1/ILC3 NKp44−, c-kit not usable).\n"
         "* only samples without FOXP3 artefact; † NKp80 channel unreliable. DP T: many markers high at once – likely doublets, not interpreted.", ha="left", va="top", fontsize=6.6, color="#4d4d4d")
sichern(fig, "Heatmap_fine_sublineages")
sub_i = Z.sublinie.values[idx]
fig, ax = plt.subplots(figsize=(8.6, 5.6))
for e in eh:
    k = sub_i == e
    if k.any(): ax.scatter(E[k, 0], E[k, 1], s=0.6 if not e.startswith("ILC") and e != "NK" else 2.2, c=fE[e], linewidths=0, rasterized=True, label=f"{EN[e]}", zorder=3 if e.startswith("ILC") or e == "NK" else 1)
ax.legend(markerscale=6, fontsize=6.4, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), title="Sublineage", title_fontsize=7)
ax.set_title("UMAP – sublineages (cell-wise; NK/ILC drawn on top)", fontsize=10, loc="left", fontweight="bold"); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP 1", fontsize=7); ax.set_ylabel("UMAP 2", fontsize=7)
for sp in ax.spines.values(): sp.set_color("#cccccc"); sp.set_linewidth(0.3)
sichern(fig, "UMAP_fine_sublineages")
print(f"CD127-Tal {CD127_TAL:.3f}; Sublinien:", Z.sublinie.value_counts().to_dict())
