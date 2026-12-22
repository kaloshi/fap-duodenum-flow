# MC_01 - event set of the MAC panel from the manual CD45 gate.
# Reads the manual gates from the workspace, applies singlets (FSC-A x FSC-H) and single cells (SSC-A x SSC-H) at the root,
# flags the complete manual CD45 gate and takes per stained sample all CD45+ events plus up to 20,000 of the other single cells (seed 0, weight N/n).
# Unstained: same singlet polygons as the paired stained sample -> 99.5th percentile per channel.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import re, sys, urllib.parse, numpy as np, pandas as pd
from flowjo_gates import drin, etree, lese, pops, trafos

WSP, OUT = sys.argv[1], sys.argv[2]
NMAX = 20000

t = etree.parse(WSP)
S = []
for s in t.iter("Sample"):
    f = cfg.fcs_path(s.find("DataSet").get("uri"))
    run = int(re.search(r"MAC_Run_(\d)_entmischt", f).group(1)); nm = f.split("/")[-1]
    m = re.search(r"(ID\d{4}).*?(Ad[01])", nm)
    S.append(dict(s=s, f=f, run=run, datei=nm, id=m.group(1), ad=m.group(2), gef=("_stained" in nm) and ("unstained" not in nm), well=nm[1:3]))
S = pd.DataFrame(S)
TOP = "/CD45 : BUV395 - Area, SSC - Area subset"; SING = TOP + "/Singlets"; SC = SING + "/Single Cells"; LEU = SC + "/Leukozyten CD45+"
zeilen, zaehl, schw = [], [], []
for r, Sr in S.groupby("run"):
    for _, a in Sr[Sr.gef].iterrows():
        u = Sr[(~Sr.gef) & (Sr.well == a.well)]; assert len(u) == 1 and u.iloc[0].id == a.id and u.iloc[0].ad == a.ad, (a.datei, len(u))   # pair by well (D <-> F), donor and tissue code checked
        u = u.iloc[0]
        P = pops(a.s); T = trafos(a.s)
        D = lese(a.f)
        top, sg, sc_ = drin(D, P[TOP], T), drin(D, P[SING], T), drin(D, P[SC], T)
        leu = top & sg & sc_ & drin(D, P[LEU], T)
        wsing = sg & sc_                              # singlets at the root (without CD45 polygon)
        rest = np.flatnonzero(wsing & ~leu)
        rng = np.random.default_rng(0); n = min(NMAX, len(rest)); ziehe = np.sort(rng.choice(rest, n, replace=False)) if n else rest
        idx = np.concatenate([np.flatnonzero(leu), ziehe])
        X = D.iloc[idx].copy(); X["ev"] = idx; X["cd45_flowjo"] = np.r_[np.ones(leu.sum(), bool), np.zeros(n, bool)]
        X["gewicht"] = np.r_[np.ones(leu.sum()), np.full(n, len(rest) / max(n, 1))]
        X["run"] = r; X["datei"] = a.datei; X["probe"] = f"R{r}_{a.datei.split(' ')[0]}"
        zeilen.append(X)
        # unstained: singlet polygons of the stained sample (unstained samples are not gated by hand)
        U = lese(u.f); us = drin(U, P[SING], T) & drin(U, P[SC], T)
        q = U[us].quantile(0.995); q["probe"] = f"R{r}_{a.datei.split(' ')[0]}"; q["n_ungef_singlets"] = int(us.sum()); schw.append(q)
        zaehl.append(dict(probe=f"R{r}_{a.datei.split(' ')[0]}", run=r, datei=a.datei, wurzel=len(D), cd45_polygon=int(top.sum()),
                          singlets_unter_cd45=int((top & sg).sum()), single_cells_unter_cd45=int((top & sg & sc_).sum()), cd45_flowjo=int(leu.sum()),
                          wurzel_singlets=int(wsing.sum()), rest_singlets=len(rest), rest_gezogen=n, ungef_datei=u.datei, ungef_singlets=int(us.sum())))
        print(f"R{r} {a.datei[:3]} wurzel {len(D):7d} wurzel_singlets {wsing.sum():7d} cd45 {leu.sum():6d} rest {len(rest):7d}", flush=True)
pd.concat(zeilen, ignore_index=True).to_parquet(f"{OUT}/MC_01_ereignisse.parquet", index=False)
pd.DataFrame(zaehl).to_csv(f"{OUT}/MC_01_zaehlung_python.csv", index=False)
pd.DataFrame(schw).to_csv(f"{OUT}/MC_01_schwellen_ungefaerbt_q995.csv", index=False)
Z = pd.DataFrame(zaehl)
print(Z[["wurzel", "cd45_polygon", "cd45_flowjo", "wurzel_singlets", "rest_singlets"]].sum())
