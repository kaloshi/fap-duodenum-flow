# MP1_03 - projected MAC run: decision on suspicious stage-1 clusters by fixed categories (the categories used by the analyst for the reference runs).
#   K1 aggregate (groups A1/A2/B2, or mean positivity >= 0.35 and FSC >= 2 x lymphocytes)                    -> exclude
#   K3 small HLA-DR+ CD39+ CD68+ events (patterns V1/V2 and FSC < 0.6 x lymphocytes)                         -> keep, flag as small
#   K2 autofluorescence over-subtraction (V4) or group A3                                                    -> keep
#   K4 spectral pattern V2, not small                                                                        -> keep
#   no suspicion pattern                                                                                     -> keep
#   only V6 (sample-specific) and/or V8 (close to the dead-cell criterion), or no category                   -> exclude
# Patterns V1-V8: MK_04. Output: MP1_03_decisions.csv (column decision: exclude | small | keep).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import os
import pandas as pd

S1 = os.path.join(cfg.stage("mac_projection"), "stage1")
V = pd.read_csv(os.path.join(S1, "MK_04_artefakt_verdacht.csv"))


def rule(r):
    if r.klasse != "Leukozyt":
        return "keep", "not a leukocyte cluster (does not enter stage 2)"
    v = str(r.verdacht) if pd.notna(r.verdacht) else ""
    parts = [x.strip()[:2] for x in v.split("|") if x.strip()]
    grp = v[v.find("V7"):] if "V7" in v else ""
    if ("V7" in v and any(g in grp for g in ("A1", "A2", "B2"))) or (r.mittl_pos >= 0.35 and r.fsc_rel_lymph >= 2):
        return "exclude", "K1 aggregate"
    if any(t in ("V1", "V2") for t in parts) and r.fsc_rel_lymph < 0.6:
        return "small", "K3 small HLA-DR+ CD39+ CD68+"
    if "V4" in parts or ("V7" in parts and "A3" in grp):
        return "keep", "K2 autofluorescence over-subtraction / group A3"
    if "V2" in parts:
        return "keep", "K4 spectral pattern, not small"
    if not parts:
        return "keep", "no suspicion pattern"
    if set(parts) <= {"V6", "V8"}:
        return "exclude", "only V6/V8: no biological category"
    return "exclude", "no category"


V[["decision", "reason"]] = V.apply(lambda r: pd.Series(rule(r)), axis=1)
V.to_csv(os.path.join(S1, "MP1_03_decisions.csv"), index=False)
L = V[V.klasse == "Leukozyt"]; print(L[["cluster", "n_roh", "verdacht", "decision", "reason"]].to_string(index=False))
