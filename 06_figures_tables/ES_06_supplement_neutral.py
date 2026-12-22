# ES_06 - supplementary control figures with neutral labels (no sample codes).
# NK/T artefact clusters per run, MAC live/dead gate, MAC plasma cells CD45-negative (MS_11).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import glob
import os
import numpy as np
import pandas as pd
import flowio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

E = cfg.stage("figures")
for _d in ['NKT', 'NKT/6_Supplement_Vorclustering', 'MAC', 'MAC/6_Supplement_Vorclustering']: os.makedirs(os.path.join(E, _d), exist_ok=True)
V = cfg.DATA
CLD = cfg.stage("nkt_artefacts")
MK = cfg.stage("mac_stage1")
S2 = cfg.stage("mac_stage2")
P = pd.read_csv(os.path.join(cfg.stage("nkt_analysis"), "AN_02_proben.csv"))
AD = dict(zip(P.probe, P.ad))


def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True)
    n = int(d.text["par"])
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=[d.text[f"p{i}n"] for i in range(1, n + 1)])


# ---------- NK/T: artefact clusters per run (as CL_03) ----------
B = pd.read_csv(os.path.join(CLD, "CL_01_cluster.csv")).set_index("cluster")
GR = B.grund.fillna("")
tr = lambda v: np.arcsinh(np.asarray(v) / 3000.0)
rng = np.random.default_rng(1)
out = os.path.join(E, "NKT", "6_Supplement_Vorclustering")
for run in cfg.runs("nkt"):
    fs = sorted(glob.glob(os.path.join(CLD, "CL_01_mitglied", f"Run{run}_E*.npy")))
    fig, ax = plt.subplots(4, 6, figsize=(26, 17))
    for k, f in enumerate(fs):
        c = np.load(f)
        w = os.path.basename(f)[5:8]
        F = lese(glob.glob(os.path.join(V, f"NK_Run_{run}_entmischt", "FCS", "FINAL", w + " *.fcs"))[0]).iloc[c[:, 0]]
        g = GR.loc[c[:, 1]].values
        col = np.where(g == "", "#9a9a9a", np.where(g == "CD45 < 0,2 × T", "#D55E00", "#0072B2"))
        e = np.arange(len(c))
        e = e if len(e) <= 25000 else rng.choice(e, 25000, replace=False)
        gew = {"Ad0": "normal", "Ad1": "adenoma"}.get(AD.get(f"R{run}_{w}", ""), "")
        for j, (x, y) in enumerate((("CD45", "SSC-A"), ("FSC-A", "SSC-A"))):
            a = ax[(k // 6) * 2 + j, k % 6]
            a.scatter(tr(F[x].values[e]), tr(F[y].values[e]), s=0.4, c=col[e], alpha=0.4, rasterized=True)
            a.set_title(f"Run {run}, sample {k + 1} ({gew}): kept {int((g == '').sum()):,} / {len(g):,}", fontsize=8)
            a.tick_params(labelsize=6)
            a.set_xlabel(x + " (asinh)", fontsize=6)
            a.set_ylabel(y + " (asinh)", fontsize=6)
    for k in range(len(fs), 12):
        ax[(k // 6) * 2, k % 6].axis("off")
        ax[(k // 6) * 2 + 1, k % 6].axis("off")
    fig.suptitle(f"NK/T run {run} – artefact removal: grey = kept, red = CD45 < 0.2 × T-cell median, blue = artefact cluster (≥ 3 markers strongly negative, or CD45 low + autofluorescence high)", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(os.path.join(out, f"V1{run}_Artefakt-Cluster_Run{run}.png"), dpi=70)
    plt.close(fig)
print("NK/T artefact images neutral: 7")

# ---------- MAC: control of the live/dead gate ----------
Ev = pd.read_parquet(os.path.join(MK, "MK_01_ereignisse.parquet"), columns=["probe", "cd45_flowjo", "Viability", "SSC-A"])
L = pd.read_parquet(os.path.join(MK, "MH_02_ld_ereignisse.parquet"))
Ev["ld"] = L.ld.values
Ev = Ev[Ev.cd45_flowjo]
pr = sorted(Ev.probe.unique(), key=lambda p: (int(p[1]), p))
fig, axs = plt.subplots(10, 7, figsize=(28, 36))
axs = axs.T.ravel()
zaehl = {}
for a, p in zip(axs, pr):
    r = int(p[1])
    zaehl[r] = zaehl.get(r, 0) + 1
    e = Ev[Ev.probe == p]
    x = np.log10(np.clip(e["SSC-A"].values, 1, None))
    y = np.arcsinh(e.Viability.values / 6000)
    m = e.ld.values
    a.scatter(x[~m], y[~m], s=1, c="0.55", alpha=.4, rasterized=True)
    a.scatter(x[m], y[m], s=1, c="tab:red", alpha=.6, rasterized=True)
    a.set_title(f"Run {r}, sample {zaehl[r]}: dead (LD) {100 * m.mean():.1f} % of {len(e):,}", fontsize=9)
    a.set_xlim(4, 7)
    a.set_ylim(-3, 7)
    a.tick_params(labelsize=6)
for a in axs[len(pr):]:
    a.axis("off")
fig.suptitle("MAC – manual gate LD = dead cells (red, excluded) among CD45+ events: x = log10 SSC-A, y = arcsinh(Viability/6000)", fontsize=14)
plt.tight_layout(rect=(0, 0, 1, .99))
plt.savefig(os.path.join(E, "MAC", "6_Supplement_Vorclustering", "V08_LD-Gate_Kontrolle.png"), dpi=60)
plt.close()
print("MAC LD-Kontrolle neutral")

# ---------- MAC: plasma cells, CD45-negative (as MS_11) ----------
MKS = ["CD45", "CD38", "IgA", "IgM", "CD138", "CD64", "CD14", "CD19", "CD27", "HLA-DR", "PD-L1", "Lineage"]
X = pd.read_csv(os.path.join(S2, "MS_11_ereignisse.csv.gz"))
C = pd.read_csv(os.path.join(S2, "MS_10_zellen.csv.gz"))
D = pd.read_parquet(os.path.join(S2, "MS_00c_eingang.parquet"), columns=["as_CD45", "as_CD38", "as_IgA", "as_IgM"])
Ev2 = pd.read_parquet(os.path.join(MK, "MK_01_ereignisse.parquet"), columns=["probe", "ev", "FSC-A", "SSC-A"])
pos = pd.MultiIndex.from_arrays([Ev2.probe, Ev2.ev]).get_indexer(pd.MultiIndex.from_arrays([C.probe, C.ev]))
rng = np.random.default_rng(0)
ip = np.flatnonzero(C.hauptlinie.values == "Plasma cells")
it = rng.choice(np.flatnonzero(C.hauptlinie.values == "NK/T"), 3000, replace=False)
fig, axs = plt.subplots(1, 3, figsize=(16, 5))
for ax, (a, b, lab) in zip(axs, [("CD45", "CD38", "arcsinh"), ("IgA", "IgM", "arcsinh"), ("FSC-A", "SSC-A", "× 10³")]):
    def xy(idx, quelle):
        if quelle == "zus":
            return (X["as_" + a] if a in MKS else X[a] / 1e3), (X["as_" + b] if b in MKS else X[b] / 1e3)
        if a in MKS:
            return D["as_" + a].values[idx], D["as_" + b].values[idx]
        return Ev2[a].values[pos[idx]] / 1e3, Ev2[b].values[pos[idx]] / 1e3
    for idx, q, col, nm in [(it, "s2", "0.75", "T/NK (sample of 3,000)"), (ip, "s2", "#35978f", f"plasma cells, final (n = {len(ip)})"),
                            (None, "zus", "#d6604d", f"plasma cells CD45-negative, suspected (n = {len(X)})")]:
        x, y = xy(idx, q)
        ax.scatter(x, y, s=3, c=col, alpha=.6, linewidths=0, label=nm)
    ax.set_xlabel(f"{a} ({lab})")
    ax.set_ylabel(f"{b} ({lab})")
axs[0].legend(fontsize=8, markerscale=4, frameon=False)
fig.suptitle("MAC – additional category: CD45-negative plasma cells (suspected), post hoc, descriptive", fontsize=10)
plt.tight_layout()
plt.savefig(os.path.join(E, "MAC", "6_Supplement_Vorclustering", "V07_Plasmazellen_CD45neg_Vergleich.png"), dpi=130)
plt.close()
print("MAC plasma cells neutral")
