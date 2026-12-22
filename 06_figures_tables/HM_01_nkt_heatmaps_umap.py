# HM_01 - NK/T annotation figures from the stored tables of AN_08: heat maps per sublineage (N03) and per cluster (N04), UMAP coloured by sublineage (N02) and
# by fine cluster (V01). No calculation; z-scores, cell numbers, colours and UMAP coordinates are read from AN_08.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import colorsys, os
import numpy as np, pandas as pd
from matplotlib.colors import to_hex, to_rgb
from scipy.stats import gaussian_kde
import figure_style as ST, labels
import matplotlib.pyplot as plt
Q = cfg.stage("nkt_analysis"); E_ = cfg.stage("figures")
AB = os.path.join(E_, "NKT", "5_Annotation"); VC = os.path.join(E_, "NKT", "6_Supplement_Vorclustering"); os.makedirs(AB, exist_ok=True); os.makedirs(VC, exist_ok=True)
LOG = []
LINIEN_FARBEN = {"gd T": "#9467bd", "CD4": "#2ca02c", "CD8": "#d62728", "IEL-artige T (CD8dim/CD8-)": "#ff7f0e", "NK": "#17becf", "ILC": "#e377c2",
                 "DP T": "#bcbd22", "nicht zuordenbar": "#b3b3b3"}
# English names
EN = {"gd T": "γδ T", "CD4 CD45RA+RO-": "CD4 CD45RA+RO−", "CD4 Gedaechtnis": "CD4 memory", "CD4 Trm CD103+": "CD4 Trm CD103+",
      "Treg": "Treg", "CD8 CD45RA+RO-": "CD8 CD45RA+RO−", "CD8 CD69-": "CD8 CD69−", "CD8 CD69+ CD103-": "CD8 CD69+CD103−", "CD8 Trm": "CD8 Trm",
      "IEL-artige T (CD8dim/CD8-)": "IEL-like T (CD8dim/CD8−)", "DP T": "DP T", "NK": "NK", "ILC2 (CRTH2+)": "ILC2 (CRTH2+)", "ILC3 NKp44+": "ILC3 NKp44+",
      "ILC NKp44- (ILC1/ILC3 NKp44-)": "ILC NKp44− (ILC1/ILC3 NKp44−)", "nicht zuordenbar": "Unassigned", "CD4": "CD4", "CD8": "CD8", "ILC": "ILC"}
# short forms for the cluster heat map (definitions belong in the legend)
KURZ = dict(EN)
KURZ.update({"CD4 Gedaechtnis": "CD4 memory", "IEL-artige T (CD8dim/CD8-)": "IEL-like T", "ILC NKp44- (ILC1/ILC3 NKp44-)": "ILC NKp44−",
             "ILC2 (CRTH2+)": "ILC2", "CD8 CD45RA+RO-": "CD8 CD45RA+"})
LEG_EN = {"gd T": "γδ T", "CD4": "CD4", "CD8": "CD8", "IEL-artige T (CD8dim/CD8-)": "IEL-like T", "DP T": "DP T", "NK": "NK", "ILC": "ILC", "nicht zuordenbar": "Unassigned"}
FOX = ["FOXP3", "CXCR5", "CD223", "GranzymeB"]
MARKER_EN = {"AndrogenR": "AR", "EstrogenR": "ER", "GranzymeB": "Granzyme B", "TCRgd": "TCRγδ", "CD8a": "CD8α", "Lineage": "Lineage"}


def mname(m):  # § = affected by the staining artefact (values from artefact-free samples only), ‡ = unreliable channel, shown for completeness; * is reserved for q < 0.05
    return MARKER_EN.get(m, m) + ("§" if m in FOX else "‡" if m == "NKp80" else "")


EINHEIT_REIHE = ["gd T", "CD4 CD45RA+RO-", "CD4 Gedaechtnis", "CD4 Trm CD103+", "Treg", "CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "CD8 Trm",
                 "IEL-artige T (CD8dim/CD8-)", "DP T", "NK", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)", "nicht zuordenbar"]  # order as in AN_08
linie_von = lambda e: "CD4" if e.startswith("CD4") or e == "Treg" else "CD8" if e.startswith("CD8 ") else "ILC" if e.startswith("ILC") else e

# ---------------- N03: per sublineage ----------------
S = pd.read_csv(os.path.join(Q, "AN_08_heatmap_sublinien_werte.csv"))
reihen = list(dict.fromkeys(S.sublinie))
marker = list(dict.fromkeys(S.marker))
assert len(S) == len(reihen) * len(marker)
# row order = table; marker order must be the same in all rows
for r_ in reihen:
    assert list(S[S.sublinie == r_].marker) == marker
Zm = np.vstack([S[S.sublinie == r_].z.values for r_ in reihen])
n = np.array([S[S.sublinie == r_].n.iloc[0] for r_ in reihen])
gr = np.abs(Zm).max()
lin = [linie_von(r_) for r_ in reihen]
zeilen = [f"{EN[r_]}  (n = {int(k):,})".replace(",", " ") for r_, k in zip(reihen, n)]
leg = [(LEG_EN[L], LINIEN_FARBEN[L]) for L in dict.fromkeys(lin)]
f1 = ST.heatmap(Zm, zeilen, [mname(m) for m in marker], n, [[LINIEN_FARBEN[L] for L in lin]], -gr, gr, leg,
                os.path.join(AB, "N03_Heatmap_sublineages"), LOG, zeilenhoehe_cm=0.40, cb_ticks=[-3, -2, -1, 0, 1, 2, 3])

# ---------------- N04: per cluster ----------------
C = pd.read_csv(os.path.join(Q, "AN_08_heatmap_werte.csv"))
ZU = pd.read_csv(os.path.join(Q, "AN_08_cluster_zuordnung.csv"))
cl = list(dict.fromkeys(C.cluster))
mk4 = list(dict.fromkeys(C.marker))
for c_ in cl:
    assert list(C[C.cluster == c_].marker) == mk4
assert cl == list(ZU.cluster), "cluster order differs from the assignment"
Z4 = np.vstack([C[C.cluster == c_].z.values for c_ in cl])
n4 = np.array([C[C.cluster == c_].n.iloc[0] for c_ in cl])
assert (n4 == ZU.n_cluster.values).all()
gr4 = np.abs(Z4).max()
kurz = []
for r in ZU.itertuples():
    zweit = isinstance(r.sublinie_2, str) and r.anteil_2 >= 0.20
    kurz.append(f"{r.cluster}  {KURZ[r.sublinie_1]} ({100 * r.anteil_1:.0f} %)" + (f" · {KURZ[r.sublinie_2]} ({100 * r.anteil_2:.0f} %)" if zweit else ""))
leg4 = [(LEG_EN[L], LINIEN_FARBEN[L]) for L in dict.fromkeys(ZU.hauptlinie)]
f2 = ST.heatmap(Z4, kurz, [mname(m) for m in mk4], n4, [list(ZU.farbe_linie), list(ZU.farbe_cluster)], -gr4, gr4, leg4,
                os.path.join(AB, "N04_Heatmap_clusters"), LOG, zeilenhoehe_cm=0.36, cb_ticks=[-4, -2, 0, 2, 4])

# ---------------- UMAPs ----------------
EN_UMAP = {"gd T": "γδ T", "CD4 CD45RA+RO-": "CD4 CD45RA+RO−", "CD4 Gedaechtnis": "CD4 memory", "CD4 Trm CD103+": "CD4 Trm CD103+", "Treg": "Treg",
      "CD8 CD45RA+RO-": "CD8 CD45RA+RO−", "CD8 CD69-": "CD8 CD69−", "CD8 CD69+ CD103-": "CD8 CD69+CD103−", "CD8 Trm": "CD8 Trm", "IEL-artige T (CD8dim/CD8-)": "IEL-like T (CD8dim/CD8−)",
      "DP T": "DP T", "NK": "NK", "ILC2 (CRTH2+)": "ILC2 (CRTH2+)", "ILC3 NKp44+": "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)": "ILC NKp44− (ILC1/ILC3 NKp44−)", "nicht zuordenbar": "unassigned",
      "CD4": "CD4", "CD8": "CD8", "ILC": "ILC"}


def abstufen(basis, v):
    r, g_, b = to_rgb(basis); h, l, s = colorsys.rgb_to_hls(r, g_, b); l = l * (1 + v) if v < 0 else l + (1 - l) * v
    return to_hex(colorsys.hls_to_rgb(h, min(max(l, 0), 1), s))


Z = pd.read_csv(os.path.join(Q, "AN_08_zellen_sublinie.csv.gz"))
U = pd.read_csv(os.path.join(Q, "AN_08_umap_punkte.csv.gz"))
ZU = pd.read_csv(os.path.join(Q, "AN_08_cluster_zuordnung.csv"))
idx = U.zeile.values
assert (Z.probe.values[idx] == U.probe.values).all() and (Z.ev.values[idx] == U.ev.values).all()
E = U[["umap1", "umap2"]].values
nP = Z.probe.nunique()
fz = dict(zip(ZU.cluster, ZU.farbe_cluster)); cl = Z.meta.values[idx]
eh = [e for e in EINHEIT_REIHE if (Z.sublinie == e).sum() >= 10]
LE = [linie_von(e) for e in eh]
fE = {}
for L in dict.fromkeys(LE):
    ii = [i for i, l in enumerate(LE) if l == L]; st = [0.0] if len(ii) == 1 else np.linspace(-0.30, 0.34, len(ii))
    for i, v in zip(ii, st): fE[eh[i]] = abstufen(LINIEN_FARBEN[L], v)
sub_i = Z.sublinie.values[idx]
T = labels.display


def dichteste(xy):
    if len(xy) < 5: return xy.mean(0)
    k = gaussian_kde(xy.T); return xy[np.argmax(k(xy.T))]


def n02(basis, formate):
    fig, ax = plt.subplots(figsize=(8.6, 5.6))
    for e in eh:
        k = sub_i == e
        if k.any(): ax.scatter(E[k, 0], E[k, 1], s=0.6 if not e.startswith("ILC") and e != "NK" else 2.2, c=fE[e], linewidths=0, rasterized=True, label=T(f"{EN_UMAP[e]}"), zorder=3 if e.startswith("ILC") or e == "NK" else 1)
    ax.legend(markerscale=6, fontsize=6.4, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), title="Sublineage", title_fontsize=7)
    ax.set_title("UMAP – sublineages (cell-wise; NK/ILC drawn on top)", fontsize=10, loc="left", fontweight="bold"); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP 1", fontsize=7); ax.set_ylabel("UMAP 2", fontsize=7)
    for sp in ax.spines.values(): sp.set_color("#cccccc"); sp.set_linewidth(0.3)
    for ext in formate:
        fig.savefig(basis + "." + ext, dpi=200 if ext == "png" else None, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def v01(basis, formate):
    fig, ax = plt.subplots(figsize=(10.4, 6.4))
    ax.scatter(E[:, 0], E[:, 1], s=0.6, c=[fz[c] for c in cl], linewidths=0, rasterized=True)
    for c in ZU.cluster:
        k = cl == c
        if k.sum() >= 10:
            x_, y_ = dichteste(E[k]); ax.text(x_, y_, c, fontsize=6.4, ha="center", va="center", color="#1a1a1a", bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.7))
    han = [plt.Line2D([], [], marker="o", ls="", color=fz[c], markersize=4.5) for c in ZU.cluster]
    ax.legend(han, [T(x) for x in ZU.etikett], title="Cluster  sublineage", fontsize=5.4, title_fontsize=6.2, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), ncol=2)
    ax.set_title("UMAP – fine clusters coloured as shades of their main lineage", fontsize=10, loc="left", fontweight="bold")
    ax.text(0, -0.06, f"{len(idx):,} of {len(Z):,} cells drawn (equal number per sample, {nP} samples); FINAL_K, manually defined gate, Lin−, artefact clusters removed".replace(",", " "),
            transform=ax.transAxes, fontsize=6.2, color="#595959")
    ax.set_xlabel("UMAP 1", fontsize=7); ax.set_ylabel("UMAP 2", fontsize=7); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color("#cccccc"); s.set_linewidth(0.3)
    for ext in formate:
        fig.savefig(basis + "." + ext, dpi=200 if ext == "png" else None, bbox_inches="tight", facecolor="white")
    plt.close(fig)


n02(os.path.join(AB, "N02_UMAP_Sublinien"), ["png", "pdf"])
v01(os.path.join(VC, "V01_UMAP_Feincluster_FlowSOM"), ["png", "pdf"])
print("\n".join(LOG))
