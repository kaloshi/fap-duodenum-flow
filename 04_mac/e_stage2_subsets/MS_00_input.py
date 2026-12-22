# MS_00 - input of stage 2: leukocytes of stage 1 (MK_03) without the clusters excluded by the analyst (decision file mac_stage1_clusters.yml);
# arcsinh with the stage-1 cofactors per run, positive = > 99.5th percentile of the unstained sample (MK_01); flag for small events, groups A1-A3/B1/B2, manual gate, weight.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_stage2_reference"))
import os, sys, numpy as np, pandas as pd
K = cfg.stage("mac_stage1_reference"); sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import MK
E = pd.read_parquet(f"{K}/MK_01_ereignisse.parquet"); Q = pd.read_csv(f"{K}/MK_01_schwellen.csv").set_index("probe"); Z = pd.read_csv(f"{K}/MK_03_zuordnung.csv.gz")
assert (Z.ev.values == E.ev.values).all() and (Z.probe.values == E.probe.values).all()
DEC = cfg.decision("mac_stage1_clusters.yml"); raus, klein = ({(r, c) for r, cs in (DEC[k] or {}).items() for c in cs} for k in ("exclude", "small"))
rc = list(zip(E.run.values, Z.cluster.values)); ex = np.array([x in raus for x in rc]); kl = np.array([x in klein for x in rc])
sel = Z.leuko.values & ~ex & (Z.klasse.values != "tot")
print(f"leukocytes stage 1: {int(Z.leuko.sum())}, of these manually excluded aggregates {int((Z.leuko.values & ex).sum())} → stage 2: {int(sel.sum())} events (weighted {E.gewicht.values[sel].sum():.0f})")
X = E[sel].reset_index(drop=True); S = Z[sel].reset_index(drop=True)
cof = {r: pd.read_csv(f"{K}/MK_02_run{r}_kofaktoren.csv", index_col=0).kofaktor for r in cfg.runs("mac_reference")}
D = pd.DataFrame({"probe": X.probe, "run": X.run, "ev": X.ev, "gewicht": X.gewicht, "im_nutzer_gate": X.cd45_flowjo, "s1_cluster": S.cluster, "klein": kl[sel]})
for g in ["A1", "A2", "A3", "B1", "B2"]: D["grp_" + g] = S["grp_" + g].values
qv = Q.loc[X.probe]
for m in MK:
    D["as_" + m] = np.arcsinh(X[m].values / np.array([cof[r][m] for r in X.run.values]))
    D["pos_" + m] = X[m].values > qv[m].values
D["n_cd45_probe"] = D.probe.map(E[E.cd45_flowjo].groupby("probe").size())
D.to_parquet("MS_00_eingang.parquet", index=False)
print(D.groupby("run").size().to_dict(), "| small:", int(D.klein.sum()), "| samples < 500 CD45⁺:", sorted(D.probe[D.n_cd45_probe < 500].unique()))
