# AV_92 - version FINAL: per marker the channel of G2P2_187_DT or of V7MIX (fixed rule in config/nkt_channel_rules.yml, determined on separate learning donors)
# Usage: python AV_92_channel_choice_final.py fap <unmixed folder>  -> <folder>/FCS/FINAL and FCS_ungefaerbt_B/FINAL
# Values are copied column by column (same events, same order; FSC-A is checked).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import glob, os, sys
import numpy as np, pandas as pd, flowio
B = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, B)
FEST_G2P2 = ["CD45", "Viability"]
# CD3 always from G2P2: in V7MIX cells with high autofluorescence can get strongly negative CD3 values
FEST_G2P2_ARTEFAKT = ["CD3"]

def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    return nm, np.reshape(np.asarray(fc.events, np.float64), (-1, n))

def mische(f_v7, f_g2, ziel, aus_g2):
    nm, Z = lese(f_v7); ng, G = lese(f_g2)
    assert len(Z) == len(G) and np.allclose(Z[:, nm.index("FSC-A")], G[:, ng.index("FSC-A")], rtol=1e-6), f_v7
    for m in aus_g2:
        Z[:, nm.index(m)] = G[:, ng.index(m)]
    os.makedirs(os.path.dirname(ziel), exist_ok=True)
    with open(ziel, "wb") as fh:
        flowio.create_fcs(fh, Z.astype(np.float32).ravel(), nm)

E = sys.argv[2]
import yaml
AG = yaml.safe_load(open(os.path.join(cfg.REPO, "config", "nkt_channel_rules.yml"), encoding="utf-8"))["final_from_g2p2"]  # Kanalwahl (AV_92, fest)
if True:
    for sub in ("FCS", "FCS_ungefaerbt_B"):
        for f in sorted(glob.glob(os.path.join(E, sub, "V7MIX", "*.fcs"))):
            mische(f, os.path.join(E, sub, "G2P2_187_DT", os.path.basename(f)), os.path.join(E, sub, "FINAL", os.path.basename(f)), AG)
    print("done", E, "channels from G2P2:", AG)
