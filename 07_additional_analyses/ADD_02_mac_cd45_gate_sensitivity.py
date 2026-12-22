# ADD_02 - MAC sensitivity analysis: only cells inside the manual CD45 gate and without individually dead cells.
# Final cell labels (MS_10_zellen) stay unchanged; frequencies per sample are recalculated on the remaining events, then MAN_01 and its R check run on them.
# Output: <additional>/mac_cd45_gate/{stage2, adenoma_vs_normal}
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import os, subprocess, sys
import pandas as pd
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "e_stage2_subsets")); from stage2_tables import haeufigkeiten

S2, S1 = cfg.stage("mac_stage2"), cfg.stage("mac_stage1")
OUT = os.path.join(cfg.stage("additional"), "mac_cd45_gate"); S2S, MANS = os.path.join(OUT, "stage2"), os.path.join(OUT, "adenoma_vs_normal")
os.makedirs(S2S, exist_ok=True); os.makedirs(MANS, exist_ok=True)
for f in ("MS_10_zuordnung_feincluster.csv", "MS_11_je_probe.csv"):
    if os.path.lexists(os.path.join(S2S, f)):
        os.remove(os.path.join(S2S, f))
    os.symlink(os.path.join(S2, f), os.path.join(S2S, f))
D = pd.read_parquet(os.path.join(S2, "MS_00c_eingang.parquet"), columns=["probe", "ev", "im_nutzer_gate", "n_cd45_probe"])
C = pd.read_csv(os.path.join(S2, "MS_10_zellen.csv.gz"))
assert (C.probe.values == D.probe.values).all() and (C.ev.values == D.ev.values).all()
ld = D[["probe", "ev"]].merge(pd.read_parquet(os.path.join(S1, "MH_02_ld_ereignisse.parquet")), on=["probe", "ev"], how="left", validate="one_to_one").ld
assert ld.notna().all()
keep = D.im_nutzer_gate.values.astype(bool) & ~ld.values.astype(bool)
C["n_cd45_probe"] = D.n_cd45_probe.values
CS = C[keep].reset_index(drop=True)
print(f"{keep.sum()} of {len(C)} events kept")
CS.drop(columns=["n_cd45_probe"]).to_csv(os.path.join(S2S, "MS_10_zellen.csv.gz"), index=False)
haeufigkeiten(CS)[0].to_csv(os.path.join(S2S, "MS_10_je_probe.csv"), index=False)
env = dict(os.environ, FAP_STAGE_MAC_STAGE2=S2S, FAP_STAGE_MAC_ADENOMA=MANS)
subprocess.run([sys.executable, os.path.join(cfg.REPO, "04_mac", "g_adenoma_vs_normal", "MAN_01_adenom_normal.py")], env=env, check=True)
subprocess.run(["Rscript", os.path.join(cfg.REPO, "tests", "MAN_R01_check.R")], env=env, check=True)
