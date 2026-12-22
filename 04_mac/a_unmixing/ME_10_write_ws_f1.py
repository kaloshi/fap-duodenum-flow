# ME_10 - write version WS_F1 = WS, with the markers chosen in ME_09_af_wahl.csv taken from WS_AF. AF and AF Index from WS_AF. All runs, stained and unstained half B.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_unmixing"))
import os, glob, numpy as np, pandas as pd, flowio
V = cfg.DATA; AUS = cfg.stage("mac_unmixing")
wahl = pd.read_csv(os.path.join(AUS, "ME_09_af_wahl.csv"), index_col=0).wahl
def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    return nm, np.reshape(np.asarray(fc.events, dtype=np.float64), (-1, n))
n = 0
for r in cfg.runs("mac"):
    for sub in ("FCS", "FCS_ungefaerbt_B"):
        for fa in sorted(glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/{sub}/WS_AF/*.fcs"))):
            fw = os.path.join(V, f"MAC_Run_{r}_entmischt/{sub}/WS/{os.path.basename(fa)}"); assert os.path.exists(fw), fw
            nw, W = lese(fw); na, A = lese(fa); assert nw == na and len(W) == len(A) and np.array_equal(W[:, nw.index("SSC-A")], A[:, na.index("SSC-A")])
            M = W.copy()
            for m in wahl.index[wahl == "WS_AF"]: M[:, nw.index(m)] = A[:, na.index(m)]
            for c in ("AF", "AF Index"): M[:, nw.index(c)] = A[:, na.index(c)]
            p = os.path.join(V, f"MAC_Run_{r}_entmischt/{sub}/WS_F1/{os.path.basename(fa)}")
            if os.path.exists(p): raise SystemExit("already exists: " + p)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "wb") as fh: flowio.create_fcs(fh, M.astype(np.float32).flatten().tolist(), nw)
            n += 1
print("written:", n, "files; WS_AF markers:", list(wahl.index[wahl == "WS_AF"]))
