# MH_02 - read the manual gate "LD" (dead cells) from the workspace and apply it to ALL events of each sample
# (polygon SSC-A x viability in the transformation of the workspace). Output: LD flag for the events of MK_01, counts per sample, equality of the polygons per run.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_stage1_reference"))
import os, re, sys, urllib.parse, numpy as np, pandas as pd
A = cfg.stage("mac_base")
from flowjo_gates import drin, etree, lese, pops, trafos
W = cfg.ref("MAC_WSP_LD")
E = pd.read_parquet("MK_01_ereignisse.parquet", columns=["probe", "ev", "cd45_flowjo"]); E["ld"] = False
LD = "/Singlets/Single Cells/CD45+ Ihr Gate/LD"; z = []; polys = {}
for s in etree.parse(W).iter("Sample"):
    f = cfg.fcs_path(s.find("DataSet").get("uri")); nm = os.path.basename(f)
    if "unstained" in nm: continue
    r = int(re.search(r"MAC_Run_(\d)_entmischt", f).group(1)); probe = f"R{r}_{nm[:3]}"
    D = lese(f); P = pops(s); T = trafos(s)
    sc = drin(D, P["/Singlets"], T) & drin(D, P["/Singlets/Single Cells"], T); cd = sc & (D["CD45_Ihr_Gate"].values > .5); ld_alle = drin(D, P[LD], T)
    polys[probe] = (r, tuple(P[LD][1]), np.round(P[LD][2], 3).tobytes(), repr({k: (v.negative, v.width, v.positive, v.max_value) if v is not None else None for k, v in T.items() if k in P[LD][1]}))
    i = E.index[E.probe == probe]; E.loc[i, "ld"] = ld_alle[E.ev.values[i]]
    z.append(dict(probe=probe, run=r, single_cells=int(sc.sum()), cd45=int(cd.sum()), ld_in_cd45=int((cd & ld_alle).sum()), ld_in_single_cells=int((sc & ld_alle).sum()),
                  pct_ld_in_cd45=100 * (cd & ld_alle).sum() / max(cd.sum(), 1), pct_ld_in_rest=100 * (sc & ~cd & ld_alle).sum() / max((sc & ~cd).sum(), 1)))
Z = pd.DataFrame(z).sort_values("probe"); Z.to_csv("MH_02_ld_je_probe.csv", index=False); E[["probe", "ev", "ld"]].to_parquet("MH_02_ld_ereignisse.parquet", index=False)
for r in sorted({v[0] for v in polys.values()}):
    pv = [v for k, v in polys.items() if v[0] == r]; print(f"Run {r}: {len(pv)} samples, distinct polygons {len({(v[1], v[2]) for v in pv})}, verschiedene Transformationen {len({v[3] for v in pv})}, Achsen {pv[0][1]}")
pd.set_option("display.width", 200); print(Z.round(1).to_string(index=False))
print("LD among CD45+: median {:.1f} %, range {:.1f}-{:.1f} %".format(Z.pct_ld_in_cd45.median(), Z.pct_ld_in_cd45.min(), Z.pct_ld_in_cd45.max()))
