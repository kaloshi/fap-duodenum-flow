# ES_02 - annotation figures per panel: 5_Annotation (final UMAPs/heat maps) and 6_Supplement_Vorclustering (pre-clustering, intermediate steps),
# and UMAPs coloured by run and by tissue (batch control) from stored UMAP coordinates.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import run_style  # noqa: E402
import os
import shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

E = cfg.stage("figures")
for _d in ['NKT', 'NKT/5_Annotation', 'NKT/6_Supplement_Vorclustering', 'MAC', 'MAC/5_Annotation', 'MAC/6_Supplement_Vorclustering']: os.makedirs(os.path.join(E, _d), exist_ok=True)
V = cfg.DATA
AF = cfg.stage("nkt_analysis")
MAC = cfg.stage("mac_base")
GEWF = {"Ad0 (normal)": "#1b1f6b", "Ad1 (adenoma)": "#8e1b1b"}
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42})


def kopie(liste, ziel):
    os.makedirs(ziel, exist_ok=True)
    for src, dst in liste:
        for ext in (".png", ".pdf"):
            s = os.path.splitext(src)[0] + ext
            if os.path.exists(s):
                shutil.copy2(s, os.path.join(ziel, dst + ext))


def umap_farbe(x, y, gruppen, farben, titel, pfad, rng):
    fig, ax = plt.subplots(figsize=(6.2, 5.0), facecolor="white")
    o = rng.permutation(len(x))  # random drawing order, so that no group lies systematically on top
    ax.scatter(x[o], y[o], s=0.4, c=[farben[g] for g in np.asarray(gruppen)[o]], linewidths=0, rasterized=True)
    for g, c in farben.items():
        n = int((np.asarray(gruppen) == g).sum())
        if n:
            ax.scatter([], [], s=25, color=c, label=f"{g} (n = {n:,})")
    ax.legend(frameon=False, fontsize=7, markerscale=1, bbox_to_anchor=(1.01, 1), loc="upper left")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP 1", fontweight="bold")
    ax.set_ylabel("UMAP 2", fontweight="bold")
    ax.set_title(titel, fontweight="bold", fontsize=9)
    for ext in (".png", ".pdf"):
        fig.savefig(pfad + ext, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


rng = np.random.default_rng(20261113)
# ---------------- NK/T ----------------
Z = os.path.join(E, "NKT")
AF8 = os.path.join(cfg.stage("nkt_analysis"), "AN_08_Figures")
kopie([(os.path.join(AF8, "UMAP_coarse_main_lineages.png"), "N01_UMAP_Hauptlinien"),
       (os.path.join(AF8, "UMAP_fine_sublineages.png"), "N02_UMAP_Sublinien"),
       (os.path.join(AF8, "Heatmap_fine_sublineages.png"), "N03_Heatmap_Sublinien"),
       (os.path.join(AF8, "Heatmap_fine_sublineages_clusters.png"), "N04_Heatmap_Sublinien_je_Cluster")], os.path.join(Z, "5_Annotation"))
kopie([(os.path.join(AF8, "UMAP_fine_clusters.png"), "V01_UMAP_Feincluster_FlowSOM")],
      os.path.join(Z, "6_Supplement_Vorclustering"))
U = pd.read_csv(os.path.join(AF, "AN_08_umap_punkte.csv.gz"))
P = pd.read_csv(os.path.join(AF, "AN_02_proben.csv")).set_index("probe")
U = U[U.probe.isin(P.index)]
umap_farbe(U.umap1.values, U.umap2.values, ("Run " + U.probe.str[1]).values, {f"Run {r}": run_style.colour(r) for r in cfg.runs("nkt")},
           "NK/T – UMAP coloured by acquisition run (batch check)", os.path.join(Z, "6_Supplement_Vorclustering", "V06_UMAP_nach_Run"), rng)
umap_farbe(U.umap1.values, U.umap2.values, U.probe.map(P.ad).map({"Ad0": "Ad0 (normal)", "Ad1": "Ad1 (adenoma)"}).values, GEWF,
           "NK/T – UMAP coloured by tissue", os.path.join(Z, "5_Annotation", "N05_UMAP_nach_Gewebe"), rng)
# ---------------- MAC ----------------
Z = os.path.join(E, "MAC")
S2 = cfg.stage("mac_stage2")
A2 = os.path.join(S2, "Abbildungen")
kopie([(os.path.join(A2, "MS_10_01_UMAP_gesamt_final.png"), "N01_UMAP_Hauptlinien_final"), (os.path.join(A2, "MS_10_02_UMAP_B_final.png"), "N02_UMAP_B-Kompartiment_final"),
       (os.path.join(A2, "MS_10_03_UMAP_Myeloid_final.png"), "N03_UMAP_Myeloid-Kompartiment_final"), (os.path.join(A2, "MS_10_04_Heatmap_B_final.png"), "N04_Heatmap_B_final"),
       (os.path.join(A2, "MS_10_05_Heatmap_Myeloid_final.png"), "N05_Heatmap_Myeloid_final"), (os.path.join(A2, "MS_10_06_Anteile_je_Probe_Myeloid.png"), "N06_Anteile_je_Probe_Myeloid"),
       (os.path.join(A2, "MS_10_07_Anteile_je_Probe_B.png"), "N07_Anteile_je_Probe_B")], os.path.join(Z, "5_Annotation"))
kopie([(os.path.join(S2, "MS_04_profil_meta20.png"), "V01_Metacluster20_Profil_Stufe2"), (os.path.join(A2, "MS_06_01_UMAP_gesamt_hauptlinien.png"), "V02_UMAP_Vorlabels_gesamt"),
       (os.path.join(A2, "MS_06_02_UMAP_B.png"), "V03_UMAP_Vorlabels_B"), (os.path.join(A2, "MS_06_03_UMAP_Myeloid.png"), "V04_UMAP_Vorlabels_Myeloid"),
       (os.path.join(A2, "MS_06_04_Heatmap_B.png"), "V05_Heatmap_Vorlabels_B"), (os.path.join(A2, "MS_06_05_Heatmap_Myeloid.png"), "V06_Heatmap_Vorlabels_Myeloid")]
      + [(os.path.join(cfg.stage("mac_stage1"), f"MK_03_run{r}_heatmap.png"), f"V1{r}_Stufe1_Leiden_Heatmap_Run{r}") for r in cfg.runs("mac")],
      os.path.join(Z, "6_Supplement_Vorclustering"))
UM = pd.read_csv(os.path.join(S2, "MS_06_umap_gesamt.csv"))
ZM = pd.read_csv(os.path.join(S2, "MS_10_zellen.csv.gz"), usecols=["probe", "run"])
PRM = pd.concat([pd.read_csv(os.path.join(cfg.stage("mac_spigelman"), f)).set_index("probe") for f in ("MSP_01_proben.csv", "MSP_01_excluded_samples.csv")])  # descriptive figure: all measured samples
zz = ZM.iloc[UM.idx.values].reset_index(drop=True)
umap_farbe(UM.x.values, UM.y.values, ("Run " + zz.run.astype(str)).values, {f"Run {r}": run_style.colour(r) for r in cfg.runs("mac")},
           "MAC – UMAP coloured by acquisition run (batch check)", os.path.join(Z, "6_Supplement_Vorclustering", "V09_UMAP_nach_Run"), rng)
umap_farbe(UM.x.values, UM.y.values, zz.probe.map(PRM.ad).map({"Ad0": "Ad0 (normal)", "Ad1": "Ad1 (adenoma)"}).values, GEWF,
           "MAC – UMAP coloured by tissue", os.path.join(Z, "5_Annotation", "N08_UMAP_nach_Gewebe"), rng)
for p in ("NKT", "MAC"):
    for u in ("5_Annotation", "6_Supplement_Vorclustering"):
        print(p, u, sorted(f for f in os.listdir(os.path.join(E, p, u)) if f.endswith(".png")))
