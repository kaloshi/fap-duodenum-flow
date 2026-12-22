# HM_02 - MAC main lineages: heat map of the weighted median marker expression per lineage (all runs, all measured samples; descriptive).
# z-score across rows (ddof = 1); markers ordered by hierarchical clustering (average linkage, Euclidean distance); "unassigned" is the last row.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import os
import numpy as np, pandas as pd, pyarrow.parquet as pq
from scipy.cluster.hierarchy import leaves_list, linkage
import figure_style as ST
S2 = cfg.stage("mac_stage2"); AB = os.path.join(cfg.stage("figures"), "MAC", "5_Annotation"); os.makedirs(AB, exist_ok=True)
LOG = []
EOS = "CD11b+CD24+ HLA-DR-lo, SSC hoch (Eos-Verdacht)"; NZ = "myeloid, nicht zuordenbar"
HF = {"B cells": "#2166ac", "Plasma cells": "#35978f", "Macrophages": "#b2182b", EOS: "#e7298a", "Dendritic cells": "#e08214", NZ: "#4d9221",
      "Granulocytes": "#bf812d", "NK/T": "#c8c8c8", "unassigned": "#e3e3e3"}
HL_EN = {"B cells": "B cells", "Plasma cells": "Plasma cells", "Macrophages": "Macrophages", EOS: "Eosinophil (suspected)", "Dendritic cells": "Dendritic cells",
         NZ: "Myeloid, n.o.s.", "Granulocytes": "Granulocytes", "NK/T": "NK/T", "unassigned": "Unassigned"}
MARKER_EN = {"BDCA2": "BDCA-2"}
REIHE8 = ["B cells", "Plasma cells", "Macrophages", EOS, "Dendritic cells", NZ, "Granulocytes", "NK/T"]
REIHE = REIHE8 + ["unassigned"]
C = pd.read_csv(os.path.join(S2, "MS_10_zellen.csv.gz"))
AS = [c for c in pq.read_schema(os.path.join(S2, "MS_00c_eingang.parquet")).names if c.startswith("as_") and c != "as_Viability"]
D = pd.read_parquet(os.path.join(S2, "MS_00c_eingang.parquet"), columns=["probe", "ev", "gewicht"] + AS)
assert (D.probe.values == C.probe.values).all() and (D.ev.values == C.ev.values).all() and np.array_equal(D.gewicht.values, C.gewicht.values)
assert set(C.hauptlinie.unique()) == set(REIHE), sorted(C.hauptlinie.unique())
def wmedian(x, w):
    o = np.argsort(x, kind="mergesort"); x, w = x[o], w[o]
    cw = np.cumsum(w); h = cw[-1] / 2.0; k = int(np.searchsorted(cw, h, side="left"))
    if np.isclose(cw[k], h, rtol=0, atol=1e-9) and k + 1 < len(x): return (x[k] + x[k + 1]) / 2.0
    return x[k]
mkH = [c[3:] for c in AS]
MW, NH, NG = [], [], []
for h in REIHE:
    s = (C.hauptlinie == h).values; w = C.gewicht.values[s]
    MW.append([wmedian(D[a].values[s].astype(float), w) for a in AS]); NH.append(int(s.sum())); NG.append(float(w.sum()))
MW = pd.DataFrame(MW, index=REIHE, columns=mkH)
SH = (MW - MW.mean()) / MW.std(ddof=1)
mo = leaves_list(linkage(SH.T.values, "average", metric="euclidean")); SH = SH.iloc[:, mo]
gr = float(np.abs(SH.values).max())
zeilen = [f"{HL_EN[h]}  (n = {k:,})".replace(",", " ") for h, k in zip(REIHE, NH)]
f_ = ST.heatmap(SH.values, zeilen, [MARKER_EN.get(m, m) for m in SH.columns], np.array(NH), [[HF[h] for h in REIHE]], -gr, gr,
                [(HL_EN[h], HF[h]) for h in REIHE], os.path.join(AB, "N00_Heatmap_main_lineages"), LOG, zeilenhoehe_cm=0.45, cb_ticks=[-2, -1, 0, 1, 2])
W = []
for h, k, g in zip(REIHE, NH, NG):
    for m in SH.columns:
        W.append(dict(zeile=HL_EN[h], marker=m, median_gewichtet=MW.loc[h, m], z=SH.loc[h, m], n_zellen=k, n_gewichtet=g))
pd.DataFrame(W).to_csv(os.path.join(AB, "N00_values.csv"), index=False, float_format="%.17g")
print("\n".join(LOG))
