# MK_01 - events of MC_01 (same events, weights and CD45 flag), values from WS_F1_K1220V;
# positivity thresholds = 99.5th percentile of the unstained half B (singlet polygons of the stained sample);
# viability threshold per SSC zone (below/above the SSC limit of the sample). Option --projected: events of MP1_01.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
S1, RUNS, PROJECTED = cfg.mac_stage1()  # reference runs, or with --projected the run that is projected onto the reference solution
_os.chdir(S1)
import os, re, sys, glob, urllib.parse, numpy as np, pandas as pd
V = cfg.DATA; A = cfg.stage("mac_base")
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import lese, ssc_grenze, MK
from flowjo_gates import drin, etree, pops, trafos
F = "WS_F1_K1220V"; OUT = S1
SNAP = cfg.ref("MAC_WSP_CD45")
TOP = "/CD45 : BUV395 - Area, SSC - Area subset"; SING = TOP + "/Singlets"; SC = SING + "/Single Cells"
if PROJECTED:  # event pool and unstained singlets from MP1_01 (gates of the workspace of this run)
    P1 = os.path.join(cfg.stage("mac_projection"), "events")
    E = pd.read_parquet(os.path.join(P1, "MP1_01_pool.parquet"), columns=["probe", "ev", "cd45_flowjo", "gewicht", "run"])
    MASKEN = dict(np.load(os.path.join(P1, "MP1_01_unstained_single_cells.npz")))
else:
    E = pd.read_parquet(os.path.join(cfg.stage("mac_cd45"), "MC_01_ereignisse.parquet"), columns=["probe", "ev", "cd45_flowjo", "gewicht", "run", "SSC-A", "FSC-A"])
    E = E[E.run.isin(RUNS)]
    gates = {}
    for s in etree.parse(SNAP).iter("Sample"):
        f = urllib.parse.unquote(s.find("DataSet").get("uri").replace("file:", "")); nm = os.path.basename(f)
        r = int(re.search(r"MAC_Run_(\d)_entmischt", f).group(1))
        if r in RUNS and "_stained" in nm and "unstained" not in nm: gates[f"R{r}_{nm.split(' ')[0]}"] = (pops(s), trafos(s))
teile, schw = [], []
for probe, e in E.groupby("probe", sort=True):
    r = int(probe[1]); w = probe.split("_")[1]
    fa = glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/FCS/{F}/{w} *.fcs")); fu = glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/FCS_ungefaerbt_B/{F}/F{w[1:]} *.fcs"))
    assert len(fa) == 1 and len(fu) == 1, probe
    X = lese(fa[0]); U = lese(fu[0]); ev = e.ev.values
    if PROJECTED:
        us = MASKEN[probe]; assert len(us) == len(U) and ev.max() < len(X), probe
    else:
        assert np.allclose(X["SSC-A"].values[ev], e["SSC-A"].values, rtol=1e-6) and np.allclose(X["FSC-A"].values[ev], e["FSC-A"].values, rtol=1e-6), probe  # same events
        P, T = gates[probe]; us = drin(U, P[SING], T) & drin(U, P[SC], T)
    g = ssc_grenze(np.log10(np.clip(X["SSC-A"].values[ev[e.cd45_flowjo.values]], 1, None)))
    lu = np.log10(np.clip(U["SSC-A"].values, 1, None))
    q = {m: float(np.quantile(U[m].values[us], 0.995)) for m in MK}
    q.update(probe=probe, run=r, n_ungef_B_singlets=int(us.sum()), ssc_grenze=g,
             via_klein=float(np.quantile(U["Viability"].values[us & (lu <= g)], 0.995)), via_gross=float(np.quantile(U["Viability"].values[us & (lu > g)], 0.995)),
             n_ungef_klein=int((us & (lu <= g)).sum()), n_ungef_gross=int((us & (lu > g)).sum()))
    schw.append(q)
    Z = X.iloc[ev][MK + ["AF", "FSC-A", "SSC-A"]].reset_index(drop=True)
    Z["probe"] = probe; Z["run"] = r; Z["ev"] = ev; Z["cd45_flowjo"] = e.cd45_flowjo.values; Z["gewicht"] = e.gewicht.values
    teile.append(Z)
    print(f"{probe}: {len(ev)} events, unstained B singlets {us.sum()}, SSC limit {g:.2f}, Viability q99.5 low {q['via_klein']:.0f} / high {q['via_gross']:.0f}", flush=True)
pd.concat(teile, ignore_index=True).to_parquet(os.path.join(OUT, "MK_01_ereignisse.parquet"), index=False)
pd.DataFrame(schw).to_csv(os.path.join(OUT, "MK_01_schwellen.csv"), index=False)
print("done", len(teile), "Proben")
