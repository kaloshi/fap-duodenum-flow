# MP1_04 - projected MAC run: stage-2 input computed exactly as MS_00 (reference runs), and export of the reference cells with their fixed assignments
# (metacluster, compartment, fine cluster, final labels) for the projection in R (MP1_05).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import MK

RUN, = cfg.runs("mac_projected"); K = os.path.join(cfg.stage("mac_projection"), "stage1"); S2 = cfg.stage("mac_stage2_reference")
OUT = os.path.join(cfg.stage("mac_projection"), "input"); os.makedirs(OUT, exist_ok=True)
_d = pd.read_csv(os.path.join(K, "MP1_03_decisions.csv")); raus, klein = ({(RUN, int(c)) for c in _d.cluster[_d.decision == k]} for k in ("exclude", "small"))
E = pd.read_parquet(f"{K}/MK_01_ereignisse.parquet"); Q = pd.read_csv(f"{K}/MK_01_schwellen.csv").set_index("probe"); Z = pd.read_csv(f"{K}/MK_03_zuordnung.csv.gz")
assert (Z.ev.values == E.ev.values).all() and (Z.probe.values == E.probe.values).all() and set(E.run) == {RUN}
rc = list(zip(E.run.values, Z.cluster.values)); ex = np.array([x in raus for x in rc]); kl = np.array([x in klein for x in rc])
sel = Z.leuko.values & ~ex & (Z.klasse.values != "tot")
print(f"stage-1 leukocytes: {int(Z.leuko.sum())}, excluded clusters {int((Z.leuko.values & ex).sum())}, stage-2 input {int(sel.sum())} events")
X = E[sel].reset_index(drop=True); S = Z[sel].reset_index(drop=True)
cof = {RUN: pd.read_csv(f"{K}/MK_02_run{RUN}_kofaktoren.csv", index_col=0).kofaktor}
D = pd.DataFrame({"probe": X.probe, "run": X.run, "ev": X.ev, "gewicht": X.gewicht, "im_nutzer_gate": X.cd45_flowjo, "s1_cluster": S.cluster, "klein": kl[sel]})
for g in ["A1", "A2", "A3", "B1", "B2"]:
    D["grp_" + g] = S["grp_" + g].values
qv = Q.loc[X.probe]
for m in MK:
    D["as_" + m] = np.arcsinh(X[m].values / np.array([cof[r][m] for r in X.run.values]))
    D["pos_" + m] = X[m].values > qv[m].values
D["n_cd45_probe"] = D.probe.map(E[E.cd45_flowjo].groupby("probe").size())
D.to_parquet(os.path.join(OUT, "MP1_04_input.parquet"), index=False)
D[["probe", "run", "ev", "gewicht"] + ["as_" + m for m in MK]].to_csv(os.path.join(OUT, "MP1_04_input.csv.gz"), index=False, float_format="%.9g")
# ---- reference cells with fixed assignments
R = pd.read_parquet(os.path.join(S2, "MS_00c_eingang.parquet"))
F = pd.read_csv(os.path.join(S2, "MS_05_fein.csv.gz"))
C = pd.read_csv(os.path.join(S2, "MS_10_zellen.csv.gz"))
assert (F.ev.values == R.ev.values).all() and (F.probe.values == R.probe.values).all() and (C.ev.values == R.ev.values).all() and (C.probe.values == R.probe.values).all()
ref = R[["probe", "run", "ev", "gewicht", "meta20", "gruppe_nutzer", "komp"] + ["as_" + m for m in MK]].copy()
ref["fein"] = F.fein.values; ref["hauptlinie"] = C.hauptlinie.values; ref["subset"] = C.subset.values
ref.to_csv(os.path.join(OUT, "MP1_04_reference.csv.gz"), index=False, float_format="%.9g")
print(f"projected run: {len(D)} events in {D.probe.nunique()} samples; reference: {len(ref)} events")
