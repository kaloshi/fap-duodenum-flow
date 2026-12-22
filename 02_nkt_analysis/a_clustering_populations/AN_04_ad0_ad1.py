# AN_04 - normal (Ad0) vs adenoma (Ad1), paired per donor: share of each metacluster (AN_03) within its level (T: % of CD3+, N: % of CD3- Lin-).
# Pairs: same run and donor, both samples >= 300 cells; tissue corrections are applied in AN_01.
# Clusters with >= 50 % of cells from one sample are not tested. Wilcoxon signed-rank test (two-sided), Benjamini-Hochberg per level.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_analysis"))
import os
import numpy as np, pandas as pd
from scipy.stats import wilcoxon

def wilcox_wie_R(b, a):
    """Paired Wilcoxon test as R wilcox.test(paired = TRUE): exact without zeros/ties (n < 50), otherwise normal approximation with continuity correction."""
    d = np.asarray(b, float) - np.asarray(a, float); dz = d[d != 0]
    if len(dz) == 0: return 1.0
    bindungen = len(np.unique(np.abs(dz))) < len(dz)
    if len(dz) < 50 and not bindungen and len(dz) == len(d): return wilcoxon(b, a, method="exact").pvalue
    return wilcoxon(b, a, zero_method="wilcox", correction=True, method="approx").pvalue
H = cfg.stage("nkt_analysis")
C = pd.read_csv(os.path.join(H, "AN_03_anzahl_je_probe.csv"), index_col=0); P = pd.read_csv(os.path.join(H, "AN_02_proben.csv"), dtype={"spender": str}).set_index("probe")
POS = pd.read_csv(os.path.join(H, "AN_03_metacluster_pos_pct.csv"), index_col=0)
T = [c for c in C.columns if c.startswith("T")]; N = [c for c in C.columns if c.startswith("N")]
F = pd.concat([C[T].div(C[T].sum(1), axis=0), C[N].div(C[N].sum(1), axis=0)], axis=1) * 100
F.to_csv(os.path.join(H, "AN_04_anteile_je_probe.csv"))
paare = [(g.index[g.ad == "Ad0"][0], g.index[g.ad == "Ad1"][0], s, r) for (r, s), g in P.groupby(["run", "spender"]) if sorted(g.ad) == ["Ad0", "Ad1"]]
# order of the pairs: run, then donor code of the file name (before donor_corrections) as text without leading zeros; the bootstrap intervals depend on this order
roh = {str(v).zfill(4): str(k) for k, v in (cfg.cohort().get("donor_corrections") or {}).items()}
paare.sort(key=lambda t: (t[3], roh.get(str(t[2]).zfill(4), str(t[2])).lstrip("0")))
pd.DataFrame(paare, columns=["ad0", "ad1", "spender", "run"]).to_csv(os.path.join(H, "AN_04_paare.csv"), index=False)
rows = []
for cl in T + N:
    if POS.loc[cl, "top_probe_anteil"] >= 50: continue
    a = np.array([F.loc[x, cl] for x, _, _, _ in paare]); b = np.array([F.loc[y, cl] for _, y, _, _ in paare]); d = b - a
    p = wilcox_wie_R(b, a)
    rows.append(dict(cluster=cl, ebene=cl[0], n_paare=len(paare), median_ad0=np.median(a), median_ad1=np.median(b), median_diff=np.median(d), ad1_hoeher=int((d > 0).sum()), p=p))
R = pd.DataFrame(rows); R["q_bh"] = np.concatenate([bh(R[R.ebene == e].p) for e in ("T", "N")]) if False else np.nan
for e in ("T", "N"): R.loc[R.ebene == e, "q_bh"] = bh(R.loc[R.ebene == e, "p"])
R.sort_values("p").to_csv(os.path.join(H, "AN_04_ad0_ad1_cluster.csv"), index=False)
pd.set_option("display.width", 200); print(f"{len(paare)} Paare"); print(R.sort_values("p").head(12).round(4).to_string(index=False))
