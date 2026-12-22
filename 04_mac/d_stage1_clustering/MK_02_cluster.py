# MK_02 - Leiden clustering per run: arcsinh cofactor max(150; 5 x rSD(neg) / 2) per run and marker, scaling (max 6), PCA 15, 15 neighbours,
# resolution 1.0, seed 0, igraph implementation, n_iterations -1; 33 fluorescence channels including viability and CD45, without AF and scatter.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
S1, RUNS, PROJECTED = cfg.mac_stage1()  # reference runs, or with --projected the run that is projected onto the reference solution
_os.chdir(S1)
import warnings; warnings.filterwarnings("ignore")
import os, sys, time, numpy as np, pandas as pd, scanpy as sc, anndata as ad
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import MK
E = pd.read_parquet("MK_01_ereignisse.parquet")
def kof(v):
    neg = v[v < 0]; neg = np.concatenate([neg, -neg]) if len(neg) > 50 else np.array([-300, 300])
    return max(150.0, 5 * 1.4826 * np.median(np.abs(neg - np.median(neg))) / 2)
for r, X in E.groupby("run"):
    t0 = time.time(); X = X.reset_index(drop=True); cof = {m: kof(X[m].values) for m in MK}
    A = ad.AnnData(np.column_stack([np.arcsinh(X[m].values / cof[m]) for m in MK]).astype(np.float32)); A.var_names = MK
    sc.pp.scale(A, max_value=6); sc.tl.pca(A, n_comps=15, random_state=0); sc.pp.neighbors(A, n_neighbors=15, random_state=0)
    sc.tl.leiden(A, resolution=1.0, random_state=0, flavor="igraph", n_iterations=-1)
    pd.DataFrame({"probe": X.probe, "ev": X.ev, "cluster": A.obs.leiden.astype(int).values}).to_csv(f"MK_02_run{r}_zuordnung.csv.gz", index=False)
    pd.Series(cof).to_csv(f"MK_02_run{r}_kofaktoren.csv", header=["kofaktor"])
    print(f"Run {r}: {len(X)} events, {A.obs.leiden.nunique()} Cluster, {(time.time()-t0)/60:.1f} min", flush=True)
