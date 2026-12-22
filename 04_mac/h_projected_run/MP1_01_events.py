# MP1_01 - projected MAC run: event pool taken directly from the analyst workspace of this run (FlowKit evaluates the gate hierarchy as drawn).
#   Gates: Singlets > Single Cells > CD45+ Ihr Gate > viable. Dead = single cell outside "viable".
#   For events outside the CD45 gate the same polygon "viable" is applied as a copy directly below Single Cells, so that every event has a live/dead flag.
#   Event pool as in MC_01: all CD45+ events (weight 1) plus a random sample (seed 0, at most 20,000) of the remaining single cells (weight N/n).
#   Unstained half B: Single Cells with the gates of the paired stained sample -> mask for the 99.5 % thresholds (MK_01 --projected).
#   Check: counts per gate against the counts stored by FlowJo in the workspace.
# Input: FlowJo copies written by MH_01 --projected (MAC_Run_<r>_entmischt/FlowJo_WS_F1_K1220V) and FAP_REF_MAC_WSP_PROJECTED.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import copy, os, re, urllib.parse
import flowkit as fk, numpy as np, pandas as pd
from lxml import etree

WSP = cfg.ref("MAC_WSP_PROJECTED"); NMAX = 20000
OUT = os.path.join(cfg.stage("mac_projection"), "events"); os.makedirs(OUT, exist_ok=True)
RUN, = cfg.runs("mac_projected")
FJ = os.path.join(cfg.DATA, f"MAC_Run_{RUN}_entmischt", "FlowJo_WS_F1_K1220V"); DS, DU = os.path.join(FJ, "gefaerbt"), os.path.join(FJ, "ungefaerbt_haelfteB")
fj = {}  # counts stored by FlowJo
for s in etree.parse(WSP).iter("Sample"):
    nm = os.path.basename(urllib.parse.unquote(s.find("DataSet").get("uri")).replace("\\", "/"))
    fj[nm] = {"/".join([x.get("name") for x in p.iterancestors("Population")][::-1] + [p.get("name")]): int(p.get("count")) for p in s.iter("Population")}
samples = [fk.Sample(os.path.join(DS, f)) for f in sorted(os.listdir(DS)) if f.endswith(".fcs")]
W = fk.Workspace(WSP, fcs_samples=samples)
SC = ("root", "Singlets", "Single Cells"); CD45 = "CD45+ Ihr Gate"
pool, zz, masks = [], [], {}
for sid in sorted(s for s in W.get_sample_ids() if re.match(r"D\d\d ", s)):
    probe = f"R{RUN}_{sid[:3]}"
    gs = W.get_gating_strategy(sid)
    g = copy.deepcopy(gs.get_gate("viable", gate_path=SC + (CD45,))); g.gate_name = "viable_all_single_cells"
    gs.add_gate(g, gate_path=SC)
    res = gs.gate_sample(W.get_sample(sid))
    sc = res.get_gate_membership("Single Cells", gate_path=("root", "Singlets"))
    cd = res.get_gate_membership(CD45, gate_path=SC)
    via = res.get_gate_membership("viable", gate_path=SC + (CD45,))
    via_all = res.get_gate_membership("viable_all_single_cells", gate_path=SC)
    assert not (cd & (via != via_all)).any(), "copied polygon differs inside the CD45 gate"
    rest = np.flatnonzero(sc & ~cd)
    rng = np.random.default_rng(0); n = min(NMAX, len(rest)); drawn = np.sort(rng.choice(rest, n, replace=False)) if n else rest
    leu = np.flatnonzero(cd); ev = np.concatenate([leu, drawn])
    pool.append(pd.DataFrame({"probe": probe, "run": RUN, "ev": ev, "cd45_flowjo": np.r_[np.ones(len(leu), bool), np.zeros(n, bool)],
                              "gewicht": np.r_[np.ones(len(leu)), np.full(n, len(rest) / max(n, 1))], "ld": ~via_all[ev]}))
    fu = [f for f in os.listdir(DU) if f.startswith("F" + sid[1:3] + " ")]; assert len(fu) == 1, (sid, fu)
    masks[probe] = W.get_gating_strategy(sid).gate_sample(fk.Sample(os.path.join(DU, fu[0]))).get_gate_membership("Single Cells", gate_path=("root", "Singlets"))
    f = fj[sid]
    zz.append(dict(probe=probe, fk_single_cells=int(sc.sum()), fj_single_cells=f.get("Singlets/Single Cells"), fk_cd45=int(cd.sum()), fj_cd45=f.get(f"Singlets/Single Cells/{CD45}"),
                   fk_viable=int((cd & via).sum()), fj_viable=f.get(f"Singlets/Single Cells/{CD45}/viable"), fk_tot_in_cd45=int((cd & ~via).sum()),
                   pct_tot_in_cd45=100 * (cd & ~via).sum() / max(cd.sum(), 1), tot_ausserhalb_cd45=int((sc & ~cd & ~via_all).sum()), rest_single_cells=len(rest), rest_gezogen=n,
                   ungef_single_cells=int(masks[probe].sum())))
Z = pd.DataFrame(zz)
for k in ("single_cells", "cd45", "viable"):
    Z[f"abw_{k}_pct"] = 100 * (Z[f"fk_{k}"] - Z[f"fj_{k}"]) / Z[f"fj_{k}"]
Z.to_csv(os.path.join(OUT, "MP1_01_counts.csv"), index=False)
pd.concat(pool, ignore_index=True).to_parquet(os.path.join(OUT, "MP1_01_pool.parquet"), index=False)
np.savez_compressed(os.path.join(OUT, "MP1_01_unstained_single_cells.npz"), **masks)
pd.DataFrame({"probe": Z.probe, "run": RUN, "single_cells": Z.fk_single_cells, "cd45": Z.fk_cd45, "ld_in_cd45": Z.fk_tot_in_cd45,
              "ld_in_single_cells": Z.fk_tot_in_cd45 + Z.tot_ausserhalb_cd45, "pct_ld_in_cd45": Z.pct_tot_in_cd45,
              "pct_ld_in_rest": 100 * Z.tot_ausserhalb_cd45 / (Z.fk_single_cells - Z.fk_cd45)}).to_csv(os.path.join(OUT, "MP1_01_dead_per_sample.csv"), index=False)
mx = Z[[c for c in Z.columns if c.startswith("abw_")]].abs().max()
print("max. absolute difference FlowKit vs FlowJo (%):", mx.round(3).to_dict(), "| below 1 %:", bool((mx < 1).all()))
