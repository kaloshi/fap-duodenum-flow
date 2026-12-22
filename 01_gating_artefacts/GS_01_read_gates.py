# GS_01 - read the manual gating (FlowJo) with FlowKit: event counts per gate and membership of every event in the last gate (lymphocytes) per sample.
# Usage: python GS_01_read_gates.py <WSP> [<WSP> ...]  -> GS_01_zahlen.csv, GS_01_mitglied/<group>__<file>.npy (bool per event, last gate)
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("nkt_gating"))
for _d in ['GS_01_mitglied']: _os.makedirs(_d, exist_ok=True)
import os, sys, urllib.parse, re
import numpy as np, pandas as pd, flowkit as fk
from lxml import etree
H = cfg.stage("nkt_gating"); os.makedirs(os.path.join(H, "GS_01_mitglied"), exist_ok=True)
KURZ = ["CD45_SSC", "Singlets1", "Singlets2", "Lebend", "Lymph"]
zeilen = []
for wsp in sys.argv[1:]:
  uris = [cfg.fcs_path(e.get("uri")) for e in etree.parse(wsp).getroot().iter("DataSet")]
  W = fk.Workspace(wsp, fcs_samples=uris)
  for grp in [g for g in W.get_sample_groups() if g not in ("All Samples", "Compensation")]:
      W.analyze_samples(group_name=grp, use_mp=False)
      for sid in W.get_sample_ids(group_name=grp):
          gr = W.get_gating_results(sid); rep = gr.report
          pfade = sorted(set(map(tuple, rep.gate_path.map(lambda p: tuple(p)).tolist())), key=len)
          z = dict(gruppe=grp, datei=sid, gesamt=W.get_sample(sid).event_count)
          for (gid, gp) in [(r.gate_name, r.gate_path) for r in rep.itertuples()]:
              tiefe = len(gp)  # ('root', ...) → Tiefe 1 = erstes Gate
              z[KURZ[tiefe - 1]] = int(rep[(rep.gate_name == gid) & (rep.gate_path.map(tuple) == tuple(gp))]["count"].iloc[0])
              if tiefe == len(KURZ):
                  m = gr.get_gate_membership(gid, gate_path=gp)
                  np.save(os.path.join(H, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", grp) + "__" + sid + ".npy"), m)
          zeilen.append(z)
      print(grp, "done", flush=True)
pd.DataFrame(zeilen).to_csv(os.path.join(H, "GS_01_zahlen.csv"), index=False); print("written GS_01_zahlen.csv", len(zeilen))
