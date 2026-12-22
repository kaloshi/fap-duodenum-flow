# AV_82 - independent check of the AV_81 workspace with FlowKit: read the workspace, apply the gates to the FCS files, compare event counts per gate with the gates.csv.
# Usage: python AV_82_check_wsp.py <WSP>
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import os, sys, urllib.parse
import pandas as pd, flowkit as fk
from lxml import etree
wsp = sys.argv[1]; G = pd.read_csv(os.path.splitext(wsp)[0] + "_gates.csv")
uris = [urllib.parse.unquote(e.get("uri")[5:]) for e in etree.parse(wsp).getroot().iter("DataSet")]
W = fk.Workspace(wsp, fcs_samples=uris)
fehler = 0
for grp in [g for g in W.get_sample_groups() if g != "All Samples"]:
    W.analyze_samples(group_name=grp, use_mp=False)
    for sid in W.get_sample_ids(group_name=grp):
        r = W.get_gating_results(sid).report; z = G[G.datei == sid].iloc[0]
        for gate in ("Zellen", "Singlets", "Leukozyten CD45+", "Lebend", "Lymphozyten"):
            q = r[r.gate_name == gate]
            if q.empty:
                continue
            spalte = {"Leukozyten CD45+": "Leukozyten"}.get(gate, gate); n_fk = int(q["count"].iloc[0]); n_py = int(z[spalte])
            if n_fk != n_py:
                fehler += 1; print("ERROR", grp, sid, gate, "FlowKit", n_fk, "AV_81", n_py)
    print(grp, "geprüft", len(W.get_sample_ids(group_name=grp)), "Proben", flush=True)
print(f"\n{fehler} Abweichungen" if fehler else "\nall gate counts equal (FlowKit = AV_81)")
if fehler:
    raise SystemExit(1)
