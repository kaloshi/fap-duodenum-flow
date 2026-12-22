# QM_03 - apply the residual-spillover matrix K to version WS_F1, all runs, stained and unstained half B.
# X_new[:, markers] = X[:, markers] (I + K)^-1 with K[source, target] = k; scatter, TIME, AF and AF Index unchanged.
# Usage: python QM_03_apply_K.py <K.json> <target version, e.g. WS_F1_K1220V>
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import glob, json, os, sys, numpy as np, pandas as pd, flowio
kj, ziel = sys.argv[1], sys.argv[2]
V = cfg.DATA
MARKER = list(pd.read_csv(cfg.ref("MAC_SPECTRA_V3"), index_col=0).index)
St = json.load(open(kj, encoding="utf-8"))
K = np.zeros((len(MARKER), len(MARKER)))
for e in St["eintraege"]:
    K[MARKER.index(e["quelle"]), MARKER.index(e["ziel"])] = e["k"]
MI = np.linalg.inv(np.eye(len(MARKER)) + K)
def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return nm, np.reshape(np.asarray(d.events, np.float64), (-1, n))
n = 0
for r in cfg.runs("mac"):
    for sub in ("FCS", "FCS_ungefaerbt_B"):
        for f in sorted(glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/{sub}/WS_F1/*.fcs"))):
            p = os.path.join(V, f"MAC_Run_{r}_entmischt/{sub}/{ziel}/{os.path.basename(f)}")
            if os.path.exists(p): raise SystemExit("already exists: " + p)
            nm, X = lese(f); assert [c for c in nm if c in MARKER] == MARKER, f
            idx = [nm.index(m) for m in MARKER]; Y = X.copy(); Y[:, idx] = X[:, idx] @ MI
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "wb") as fh: flowio.create_fcs(fh, Y.astype(np.float32).flatten().tolist(), nm)
            n += 1
json.dump(dict(quelle=kj, eintraege=St["eintraege"], marker=MARKER), open(os.path.join(cfg.stage("mac_qc"), f"QM_03_{ziel}_angewendet.json"), "w"), indent=1, ensure_ascii=False)
print(f"{n} files → {ziel} ({len(St['eintraege'])} entries)")
