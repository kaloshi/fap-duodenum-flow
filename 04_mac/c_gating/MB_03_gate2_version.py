# MB_03 - version GATE2 (MAC): V3_AF for all channels, viability from V3_WLS.
# Reason: the CD45 threshold from unstained samples is AF-shifted in V3_WLS; viability separates live and dead cells better in V3_WLS.
# Same events and order as the raw file. Output per run <unmixed>/FCS/GATE2 and FCS_ungefaerbt_B/GATE2. Check: MB_R03_gate2_check.R
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_base"))
import glob, os
import numpy as np, flowio
V = cfg.DATA; AUS_WLS = ["Viability"]
def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); return list(fc.pnn_labels), fc.as_array(preprocess=False).astype(np.float64)
n = 0
for run in cfg.runs("mac"):
    E = os.path.join(V, f"MAC_Run_{run}_entmischt")
    for sub in ("FCS", "FCS_ungefaerbt_B"):
        os.makedirs(os.path.join(E, sub, "GATE2"), exist_ok=True)
        for f in sorted(glob.glob(os.path.join(E, sub, "V3_AF", "*.fcs"))):
            ziel = os.path.join(E, sub, "GATE2", os.path.basename(f))
            if os.path.exists(ziel):
                raise SystemExit("ABBRUCH: already exists " + ziel)
            na, A = lese(f); nw, W = lese(os.path.join(E, sub, "V3_WLS", os.path.basename(f)))
            assert len(A) == len(W) and np.allclose(A[:, na.index("FSC-A")], W[:, nw.index("FSC-A")], rtol=1e-6), f
            for m in AUS_WLS:
                A[:, na.index(m)] = W[:, nw.index(m)]
            with open(ziel, "wb") as fh:
                flowio.create_fcs(fh, A.astype(np.float32).ravel(), na)
            n += 1
print("GATE2 written:", n)
