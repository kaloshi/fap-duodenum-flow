# QN_03 - apply the final residual-spillover matrix K to FCS files:
# X_new[:, markers+AF] = X[:, markers+AF] (I + K)^-1; all other columns (scatter, TIME, AF Index) unchanged; same events and order.
# Usage: python QN_03_apply_K.py <K.json> <source folder FINAL> <target folder FINAL_K>
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import glob, json, os, sys
import numpy as np, flowio
kj, quelle, ziel = sys.argv[1], sys.argv[2], sys.argv[3]
St = json.load(open(kj, encoding="utf-8"))
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return nm, np.reshape(np.asarray(d.events, np.float64), (-1, n))
os.makedirs(ziel, exist_ok=True); n = 0
for f in sorted(glob.glob(os.path.join(quelle, "*.fcs"))):
    nm, X = lese(f)
    NAM = [c for c in nm if c not in ("FSC-A", "FSC-H", "FSC-W", "SSC-A", "SSC-H", "SSC-W", "TIME", "AF Index")]
    assert NAM[-1] == "AF" and len(NAM) == 34, NAM
    K = np.zeros((len(NAM), len(NAM)))
    for e in St["eintraege"]:
        assert e["ziel"] != "AF"; K[NAM.index(e["quelle"]), NAM.index(e["ziel"])] = e["k"]
    idx = [nm.index(c) for c in NAM]
    Y = X.copy(); Y[:, idx] = X[:, idx] @ np.linalg.inv(np.eye(len(NAM)) + K)
    with open(os.path.join(ziel, os.path.basename(f)), "wb") as fh:
        flowio.create_fcs(fh, Y.astype(np.float32).ravel(), nm)
    n += 1
print(f"{n} files → {ziel} ({len(St['eintraege'])} entries from {os.path.basename(kj)})")
