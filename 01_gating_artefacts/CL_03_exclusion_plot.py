# CL_03 - visual check of the excluded artefact clusters: one image per run, per sample CD45 x SSC and FSC x SSC of the events in the manual gate,
# grey = kept, red = CD45 < 0.2 x T, blue = neg3 / CD45 low and AF high. Output CL_03_bilder/Run<r>.png
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_artefacts"))
for _d in ['CL_03_bilder', 'CL_01_mitglied']: _os.makedirs(_d, exist_ok=True)
import glob, os
import numpy as np, pandas as pd, flowio, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = cfg.stage("nkt_artefacts"); V = cfg.DATA; OUT = os.path.join(H, "CL_03_bilder"); os.makedirs(OUT, exist_ok=True)
B = pd.read_csv(os.path.join(H, "CL_01_cluster.csv")).set_index("cluster"); GR = B.grund.fillna("")
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)
tr = lambda v: np.arcsinh(np.asarray(v) / 3000.0); rng = np.random.default_rng(1)
for run in cfg.runs("nkt"):
    fs = sorted(glob.glob(os.path.join(H, "CL_01_mitglied", f"Run{run}_E*.npy")))
    fig, ax = plt.subplots(4, 6, figsize=(26, 17))
    for k, f in enumerate(fs):
        c = np.load(f); w = os.path.basename(f)[5:8]
        F = lese(glob.glob(os.path.join(V, f"NK_Run_{run}_entmischt", "FCS", "FINAL", w + " *.fcs"))[0]).iloc[c[:, 0]]
        g = GR.loc[c[:, 1]].values; col = np.where(g == "", "#9a9a9a", np.where(g == "CD45 < 0,2 × T", "#D55E00", "#0072B2"))
        e = np.arange(len(c)); e = e if len(e) <= 25000 else rng.choice(e, 25000, replace=False)
        for j, (x, y) in enumerate((("CD45", "SSC-A"), ("FSC-A", "SSC-A"))):
            a = ax[(k // 6) * 2 + j, k % 6]; a.scatter(tr(F[x].values[e]), tr(F[y].values[e]), s=0.4, c=col[e], alpha=0.4, rasterized=True)
            a.set_title(f"R{run} {w}: kept {int((g == '').sum()):,} / {len(g):,}", fontsize=8); a.tick_params(labelsize=6)
            a.set_xlabel(x + " (asinh)", fontsize=6); a.set_ylabel(y + " (asinh)", fontsize=6)
    for k in range(len(fs), 12):
        ax[(k // 6) * 2, k % 6].axis("off"); ax[(k // 6) * 2 + 1, k % 6].axis("off")
    fig.suptitle(f"Run {run}: grey = kept, red = CD45 < 0.2 × T, blue = artefact (neg3 / CD45 low + AF high)", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(os.path.join(OUT, f"Run{run}.png"), dpi=55); plt.close(fig)
print("ok")
