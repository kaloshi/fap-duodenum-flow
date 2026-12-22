# MP1_02 - projected MAC run: live/dead flag in the event order of MK_01 --projected (same file name and format as MH_02 for the reference runs).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import os
import pandas as pd

S1 = os.path.join(cfg.stage("mac_projection"), "stage1")
E = pd.read_parquet(os.path.join(S1, "MK_01_ereignisse.parquet"), columns=["probe", "ev"])
L = pd.read_parquet(os.path.join(cfg.stage("mac_projection"), "events", "MP1_01_pool.parquet"), columns=["probe", "ev", "ld"])
M = E.merge(L, on=["probe", "ev"], how="left", validate="one_to_one")
assert M.ld.notna().all() and len(M) == len(E), "events without live/dead flag"
M[["probe", "ev", "ld"]].to_parquet(os.path.join(S1, "MH_02_ld_ereignisse.parquet"), index=False)
print("events:", len(M))
