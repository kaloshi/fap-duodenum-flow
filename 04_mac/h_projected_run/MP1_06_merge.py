# MP1_06 - add the projected MAC run to the stage-1 and stage-2 tables of the reference runs without changing the reference runs.
#   Output 1 (stage mac_stage1): MK_01/MK_03/MK_04/MH_02 tables = reference runs (same order) followed by the projected run; per-run files linked.
#   Output 2 (stage mac_stage2): MS_00c_eingang and MS_10_zellen with the projected labels, MS_10_je_probe recalculated with the function used by MS_10.
#   Samples listed under mac_not_evaluable_samples (local cohort file) are left out of stage 2.
#   Default: rows below the main lineage (subsets) are written for the reference runs only, because the projection onto
#   fine clusters has to be validated separately (MP1_05 validate); with --subsets-with-projected-run they are written for all runs (sensitivity analysis).
# Then run MS_11 on the merged tables.  Usage: python MP1_06_merge.py [--subsets-with-projected-run]
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "e_stage2_subsets")); from stage2_tables import abbildungen, haeufigkeiten

ALL_SUBSETS = "--subsets-with-projected-run" in sys.argv
RUN, = cfg.runs("mac_projected"); PR = cfg.stage("mac_projection"); P1S = os.path.join(PR, "stage1")
MKO, S2O, MK1, S21 = (cfg.stage(k) for k in ("mac_stage1_reference", "mac_stage2_reference", "mac_stage1", "mac_stage2"))
assert len({os.path.realpath(p) for p in (MKO, MK1, S2O, S21)}) == 4, "reference and merged stage folders must differ"


def link(src, dst):
    if os.path.lexists(dst):
        os.remove(dst)
    os.symlink(src, dst)


def read(p):
    return pd.read_parquet(p) if p.endswith(".parquet") else pd.read_csv(p)


# ---------------- stage 1 ----------------
MERGED = ["MK_01_ereignisse.parquet", "MK_03_zuordnung.csv.gz", "MH_02_ld_ereignisse.parquet", "MK_01_schwellen.csv", "MK_03_cluster.csv", "MK_03_je_probe.csv", "MK_04_artefakt_verdacht.csv"]
for r in cfg.runs("mac_reference"):
    for f in (f"MK_02_run{r}_zuordnung.csv.gz", f"MK_02_run{r}_kofaktoren.csv", f"MK_03_run{r}_heatmap.png"):
        link(os.path.join(MKO, f), os.path.join(MK1, f))
for f in (f"MK_02_run{RUN}_zuordnung.csv.gz", f"MK_02_run{RUN}_kofaktoren.csv", f"MK_03_run{RUN}_heatmap.png"):
    link(os.path.join(P1S, f), os.path.join(MK1, f))
for f in MERGED:
    d = pd.concat([read(os.path.join(MKO, f)), read(os.path.join(P1S, f))], ignore_index=True)
    d.to_parquet(os.path.join(MK1, f), index=False) if f.endswith(".parquet") else d.to_csv(os.path.join(MK1, f), index=False)
pd.concat([pd.read_csv(os.path.join(MKO, "MH_02_ld_je_probe.csv")), pd.read_csv(os.path.join(PR, "events", "MP1_01_dead_per_sample.csv"))],
          ignore_index=True).to_csv(os.path.join(MK1, "MH_02_ld_je_probe.csv"), index=False)
E = pd.read_parquet(os.path.join(MK1, "MK_01_ereignisse.parquet"), columns=["probe", "ev"]); L = pd.read_parquet(os.path.join(MK1, "MH_02_ld_ereignisse.parquet"))
Z = pd.read_csv(os.path.join(MK1, "MK_03_zuordnung.csv.gz"), usecols=["probe", "ev"])
assert (E.probe.values == L.probe.values).all() and (E.ev.values == L.ev.values).all() and (E.probe.values == Z.probe.values).all() and (E.ev.values == Z.ev.values).all()

# ---------------- stage 2 ----------------
os.makedirs(os.path.join(S21, "Abbildungen"), exist_ok=True)
for f in ("MS_10_zuordnung_feincluster.csv", "MS_06_umap_gesamt.csv", "MS_06_umap_B.csv", "MS_06_umap_Myeloid.csv"):
    link(os.path.join(S2O, f), os.path.join(S21, f))
for f in sorted(os.listdir(os.path.join(S2O, "Abbildungen"))):
    if not f.startswith(("MS_10_0", "MS_11_")):
        link(os.path.join(S2O, "Abbildungen", f), os.path.join(S21, "Abbildungen", f))
D0 = pd.read_parquet(os.path.join(S2O, "MS_00c_eingang.parquet"))
D1 = pd.read_parquet(os.path.join(PR, "input", "MP1_04_input.parquet"))
P1 = pd.read_csv(os.path.join(PR, "projection", "MP1_05_project_assignment.csv"))
D1 = D1.merge(P1[["probe", "ev", "meta20", "gruppe_nutzer", "komp"]], on=["probe", "ev"], how="left", validate="one_to_one")
assert D1.komp.notna().all() and len(D1) == len(P1)
OUT_ = cfg.cohort().get("mac_not_evaluable_samples") or []
assert set(OUT_) <= set(D1.probe) | set(D0.probe)
D1 = D1[~D1.probe.isin(OUT_)].reset_index(drop=True)
D = pd.concat([D0, D1[D0.columns]], ignore_index=True)
D.to_parquet(os.path.join(S21, "MS_00c_eingang.parquet"), index=False)
C0 = pd.read_csv(os.path.join(S2O, "MS_10_zellen.csv.gz"))
C1 = D1[["probe", "ev", "run", "gewicht"]].merge(P1[["probe", "ev", "komp", "meta20", "fein", "hauptlinie", "subset"]], on=["probe", "ev"], validate="one_to_one")
zu = pd.read_csv(os.path.join(S2O, "MS_10_zuordnung_feincluster.csv"))
C1["ebene"] = np.where(C1.fein.notna(), C1.fein.map(zu.set_index("fein").ebene), "Nenner/unveraendert")
C = pd.concat([C0, C1[C0.columns]], ignore_index=True)
C.to_csv(os.path.join(S21, "MS_10_zellen.csv.gz"), index=False)
C["n_cd45_probe"] = D.n_cd45_probe.values
H_all, _, _ = haeufigkeiten(C)
H = H_all if ALL_SUBSETS else H_all[~((H_all.run == RUN) & (H_all.ebene_tabelle == "subset"))].reset_index(drop=True)
H.to_csv(os.path.join(S21, "MS_10_je_probe.csv"), index=False)

# check: rows of the reference runs are unchanged
key = ["ebene_tabelle", "probe", "komp", "hauptlinie", "subset"]
a_, n_ = pd.read_csv(os.path.join(S2O, "MS_10_je_probe.csv")), H[H.run != RUN].copy()
for d_ in (a_, n_):
    d_["subset"] = d_.subset.fillna("")
mm = a_.merge(n_, on=key, how="outer", suffixes=("_ref", "_new"), indicator=True)
num = ("n_gew", "n_roh", "pct_leukozyten", "pct_kompartiment", "pct_makrophagen")
same = (mm._merge == "both").all() and all(np.nanmax(np.abs(mm[c + "_ref"].astype(float) - mm[c + "_new"].astype(float))) <= 1e-9 and (mm[c + "_ref"].isna() == mm[c + "_new"].isna()).all() for c in num)
assert same, "rows of the reference runs changed"
print(f"reference rows unchanged; new rows of the projected run: {int((H.run == RUN).sum())}")

# ---------------- figures ----------------
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]
keep = np.ones(len(C), bool) if ALL_SUBSETS else C.run.values != RUN
os.chdir(S21)
abbildungen(C[keep].reset_index(drop=True), D[keep].reset_index(drop=True), H_all if ALL_SUBSETS else H_all[H_all.run != RUN], zu, "all runs" if ALL_SUBSETS else "reference runs")
