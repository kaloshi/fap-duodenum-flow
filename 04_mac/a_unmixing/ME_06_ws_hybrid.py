# SPDX-License-Identifier: AGPL-3.0-or-later  (imports autospectral_joint.py; licence text: LICENSES/AGPL-3.0-or-later.txt)
# ME_06 - versions WS (instrument unmixing, Sony WLSM, unchanged) and WS_AF (hybrid: u_WS - k (AF_j M_s); k and j from joint_k with the SL spectra).
# Stained: all events, AF library AF/SL_AF/<D..>_af.csv (ME_02, from the COMPLETE unstained sample). Unstained: half B (odd events = Python 0,2,4...), AF library from half A (ME_06a).
# Output: MAC_Run_<r>_entmischt/{FCS,FCS_ungefaerbt_B}/{WS,WS_AF}/<name>.fcs (scatter, TIME, 33 markers, AF, AF Index). Usage: python ME_06_ws_hybrid.py <run>
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_unmixing"))
import os, sys, glob, time, numpy as np, pandas as pd, flowio
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from autospectral_joint import joint_k  # AGPL-3.0-or-later, see the header of that file
from mac_functions import DET, FLUO, MK, lese_roh as lese
V = cfg.DATA; AUS = cfg.stage("mac_unmixing")
WS = os.path.join(V, "MAC_WLSM_Sony")
SC = ["FSC-A", "FSC-H", "FSC-W", "SSC-A", "SSC-H", "SSC-W", "TIME"]
SL = pd.read_csv(cfg.ref("MAC_SPECTRA_SL"), index_col=0)[DET].values; SL = SL / SL.max(1, keepdims=True)
r = int(sys.argv[1]); TEIL = sys.argv[2] if len(sys.argv) > 2 else "alle";   # "gef" (stained) | "ungef" (unstained) | "alle" (all)
LOG = open(os.path.join(AUS, f"ME_06_run{r}.log"), "a")
def lg(s):
    s = f"{time.strftime('%H:%M:%S')} {s}"; print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
def schreibe(Xsc, U, K, J, pfad):
    if os.path.exists(pfad): raise SystemExit("already exists: " + pfad)
    os.makedirs(os.path.dirname(pfad), exist_ok=True)
    M = np.column_stack([Xsc, U, K, J]).astype(np.float32)
    with open(pfad, "wb") as fh: flowio.create_fcs(fh, M.flatten().tolist(), SC + MK + ["AF", "AF Index"])
def hybrid(Y, Uws, AF, wg_all):
    i = np.random.default_rng(0).choice(len(Y), min(200000, len(Y)), replace=False)
    M, *_ = np.linalg.lstsq(Y[i], Uws[i], rcond=None)                     # linear map raw detectors -> instrument unmixing of this sample (182 x 33)
    r2 = 1 - ((Uws[i] - Y[i] @ M) ** 2).sum(0) / ((Uws[i] - Uws[i].mean(0)) ** 2).sum(0)
    _, K, J = joint_k(SL, Y, AF, 1, wg_all)
    A = AF @ M                                                            # AF footprint of each library entry in the marker space of the instrument unmixing
    return Uws - K[:, None] * A[J - 1], K, J, float(np.median(r2)), float(r2.min())
for fw in sorted(glob.glob(os.path.join(WS, os.environ.get("FAP_MAC_WLSM_RUN_GLOB", "*_{r}[ _]MAC*").format(r=r), "**", "*WLSM.fcs"), recursive=True)):
    w = os.path.basename(fw)[:3]
    if (TEIL == "gef" and not w.startswith("D")) or (TEIL == "ungef" and not w.startswith("F")): continue
    fr = glob.glob(os.path.join(V, f"MAC_Run_{r}", f"{w} *Raw.fcs"))
    if len(fr) != 1: lg(f"{w}: no raw file – WS only");
    t0 = time.time(); nw, Uf = lese(fw); Uws = Uf[:, [nw.index(m) for m in FLUO]]; name = os.path.basename(fw).replace(" WLSM.fcs", ".fcs")
    gef = w.startswith("D"); sub = "FCS" if gef else "FCS_ungefaerbt_B"
    if len(fr) != 1:
        ii = np.arange(len(Uf)) if gef else np.arange(0, len(Uf), 2)
        schreibe(Uf[ii][:, [nw.index(c) for c in SC]], Uws[ii], np.zeros(len(ii)), np.zeros(len(ii)), os.path.join(V, f"MAC_Run_{r}_entmischt/{sub}/WS/{name}")); continue
    nr, X = lese(fr[0]); assert len(X) == len(Uf) and np.allclose(X[:, nr.index("SSC-A")], Uf[:, nw.index("SSC-A")]), w
    Y = X[:, [nr.index(d) for d in DET]]; wg = 1.0 / np.maximum(Y.mean(0), 125.0)
    if gef:
        AF = pd.read_csv(os.path.join(V, f"MAC_Run_{r}_entmischt/AF/SL_AF/{w}_af.csv"), index_col=0)[DET].values; ii = np.arange(len(Y))
        Uh, K, J, r2m, r2min = hybrid(Y, Uws, AF, wg)
    else:
        AF = pd.read_csv(os.path.join(V, f"MAC_Run_{r}_entmischt/AF/SL_AF_haelfteA/{w}_af_A.csv"), index_col=0)[DET].values; ii = np.arange(0, len(Y), 2)
        Uh, K, J, r2m, r2min = hybrid(Y[ii], Uws[ii], AF, 1.0 / np.maximum(Y[ii].mean(0), 125.0))   # map and weights from half B itself
    Xsc = X[ii][:, [nr.index(c) for c in SC]]
    schreibe(Xsc, Uws[ii], np.zeros(len(ii)), np.zeros(len(ii)), os.path.join(V, f"MAC_Run_{r}_entmischt/{sub}/WS/{name}"))
    schreibe(Xsc, Uh, K, J, os.path.join(V, f"MAC_Run_{r}_entmischt/{sub}/WS_AF/{name}"))
    lg(f"{w}: {len(ii)} events, Sony mapping R² Median {r2m:.5f} min {r2min:.4f}, AF-Median {np.median(K):.0f}, AF library {len(AF)}, {time.time() - t0:.0f} s")
lg(f"end of run {r}")
