# AV_87 - version V7MIX: the channels listed in config/nkt_channel_rules.yml (v7mix_without_af) are replaced by cell-wise weighted least squares without AF (V7 spectra),
#   all other channels come from V7_187_DT3 (AV_84, AutoSpectral with AF). Cell-wise WLS: global WLS with weight
#   1/max(|column mean|,125) over the whole matrix, then per cell 1/max(|fitted value|,125). Unstained samples: half B (events 1,3,5,... as AV_84).
# Usage: python AV_87_mix_run.py <raw folder> <unmixed folder>          -> <unmixed>/FCS/V7MIX/, <unmixed>/FCS_ungefaerbt_B/V7MIX/
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import glob, os, sys
import numpy as np, pandas as pd, flowio
B = os.path.dirname(os.path.abspath(__file__)); FLOOR = 125.0
Sdf = pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "V7.csv"), index_col=0); S = Sdf.values / Sdf.values.max(1, keepdims=True); DET = list(Sdf.columns); MK = list(Sdf.index)
import yaml
OH = yaml.safe_load(open(os.path.join(cfg.REPO, "config", "nkt_channel_rules.yml"), encoding="utf-8"))["v7mix_without_af"]  # Kanalwahl (AV_86, fest)

def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    return nm, np.reshape(np.asarray(fc.events, dtype=np.float64), (-1, n))

def wls_zelle(Y, stueck=20000):
    wgl = 1.0 / np.maximum(np.abs(Y.mean(0)), FLOOR)
    Ug = np.linalg.solve((S * wgl) @ S.T, (S * wgl) @ Y.T).T; U = np.empty_like(Ug)
    for a in range(0, len(Y), stueck):
        y = Y[a:a + stueck]; W = 1.0 / np.maximum(np.abs(Ug[a:a + stueck] @ S), FLOOR)
        # optimize=True: same calculation, faster
        A = np.einsum("fd,nd,gd->nfg", S, W, S, optimize=True); b = np.einsum("fd,nd,nd->nf", S, W, y, optimize=True)
        U[a:a + stueck] = np.linalg.solve(A, b[..., None])[..., 0]
    return U

def schreibe(pfad, nm, Z):
    os.makedirs(os.path.dirname(pfad), exist_ok=True)
    with open(pfad, "wb") as fh:
        flowio.create_fcs(fh, Z.astype(np.float32).ravel(), nm)

RAW, AUS = sys.argv[1], sys.argv[2]
print("without AF correction:", OH, flush=True)
for sub, muster in (("FCS", "_stained_"), ("FCS_ungefaerbt_B", "_unstained_")):
    for f in sorted(glob.glob(os.path.join(AUS, sub, "V7_187_DT3", "*.fcs"))):
        nm, Z = lese(f); w = os.path.basename(f)[:3]
        fr = [p for p in glob.glob(os.path.join(RAW, w + " *Raw.fcs")) if muster in os.path.basename(p)]; assert len(fr) == 1, (f, fr)
        nr, X = lese(fr[0])
        if sub == "FCS_ungefaerbt_B":
            X = X[0::2]
        assert len(X) == len(Z) and np.allclose(X[:, nr.index("FSC-A")], Z[:, nm.index("FSC-A")], rtol=1e-6), f
        U = wls_zelle(X[:, [nr.index(d) for d in DET]])
        for m in OH:
            Z[:, nm.index(m)] = U[:, MK.index(m)]
        schreibe(os.path.join(AUS, sub, "V7MIX", os.path.basename(f)), nm, Z)
        print(sub, os.path.basename(f), len(Z), flush=True)
print("done", AUS)
