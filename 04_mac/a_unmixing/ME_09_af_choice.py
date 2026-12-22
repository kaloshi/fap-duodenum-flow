# ME_09 - choice per marker between WS and WS_AF (version WS_F1), determined on one learning run; evaluation on the other runs.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_unmixing"))
import os, sys, glob, json, numpy as np, pandas as pd, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mac_functions import lese, ssc_grenze, bewerte, MK, K3
V = cfg.DATA; AUS = cfg.stage("mac_unmixing")
TPOS = ["Lineage", "CD45", "CD27", "CD38", "HLA-DR", "CXCR3", "CD39", "PD-L1", "CD16", "CD11b", "CD24", "Viability"]
rsd = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))
E = pd.read_parquet(os.path.join(cfg.stage("mac_cd45"), "MC_01_ereignisse.parquet"), columns=["probe", "ev", "cd45_flowjo", "run"])
LEARN = cfg.cohort()["runs"]["mac_af_learning"]; E = E[E.cd45_flowjo & E.run.isin(cfg.runs("mac_reference"))]

def daten(r, w, f):
    a = glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/FCS/{f}/{w} *.fcs")); b = glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/FCS_ungefaerbt_B/{f}/F{w[1:]} *.fcs"))
    return (lese(a[0]), lese(b[0])) if len(a) == 1 and len(b) == 1 else None

def probe_basis(r, w, ev):
    D = {f: daten(r, w, f) for f in ("WS", "WS_AF")}
    if any(v is None for v in D.values()) or len(ev) < 50: return None
    X0, U0 = D["WS"]
    ls = np.log10(np.clip(X0["SSC-A"].values[ev], 1, None)); lym = ev[ls <= ssc_grenze(ls)]
    ub = np.ones(len(U0), bool)
    for c in ("FSC-A", "SSC-A"):
        a, b = np.quantile(X0[c].values[ev], [.01, .99]); ub &= (U0[c].values >= a) & (U0[c].values <= b)
    qws = {m: np.quantile(U0[m].values[ub], .995) for m in MK}
    T = lym[(X0["Lineage"].values[lym] > qws["Lineage"]) & ~(X0["CD19"].values[lym] > qws["CD19"])]   # T cells defined once from WS
    return dict(D=D, ev=ev, lym=lym, ub=ub, T=T)

def kennzahlen(B):
    out = {}
    for f, (X, U) in B["D"].items():
        Uu = U[B["ub"]]
        for m in MK:
            sd = max(rsd(Uu[m].values), 1e-9); mu = np.median(Uu[m].values)
            v = np.sort(X[m].values[B["ev"]]); top = v[int(0.95 * len(v)):]
            out[(f, m)] = dict(rsd=sd, si=(np.median(top) - mu) / (2 * sd), tmed=float(np.median(np.arcsinh(X[m].values[B["T"]] / (5 * sd)))) if len(B["T"]) >= 20 else np.nan)
    return out

# --- pass 1: learning run ---
basis2 = {}; kz = []
for probe, e in E[E.run == LEARN].groupby("probe"):
    B = probe_basis(LEARN, probe.split("_")[1], e.ev.values)
    if B: basis2[probe] = B; kz += [dict(probe=probe, fassung=f, marker=m, **v) for (f, m), v in kennzahlen(B).items()]
KZ = pd.DataFrame(kz); KZ.to_csv(os.path.join(AUS, "ME_09_kennzahlen_learning_run.csv"), index=False)
med = KZ.groupby(["marker", "fassung"])[["rsd", "si", "tmed"]].median().unstack()
wahl = {}
for m in MK:
    a = med.loc[m, ("rsd", "WS_AF")] <= 0.8 * med.loc[m, ("rsd", "WS")]
    b = med.loc[m, ("si", "WS_AF")] >= 0.5 * med.loc[m, ("si", "WS")]
    c = True if m in TPOS else (med.loc[m, ("tmed", "WS_AF")] <= med.loc[m, ("tmed", "WS")] + 0.1)
    wahl[m] = "WS" if m == "Viability" else ("WS_AF" if (a and b and c) else "WS")
W = med.copy(); W.columns = [f"{x}_{y}" for x, y in W.columns]; W["wahl"] = pd.Series(wahl); W.to_csv(os.path.join(AUS, "ME_09_af_wahl.csv"))
print("AF choice (WS_AF):", [m for m in MK if wahl[m] == "WS_AF"], flush=True)

def f1(B):
    X = B["D"]["WS"][0].copy(); U = B["D"]["WS"][1].copy()
    for m in MK:
        if wahl[m] == "WS_AF": X[m] = B["D"]["WS_AF"][0][m].values; U[m] = B["D"]["WS_AF"][1][m].values
    return X, U

# --- pass 2: evaluation (learning run descriptive, other runs = test) ---
def kriterien(X, U, B):
    Uu = U[B["ub"]]; q = {m: np.quantile(Uu[m].values, .995) for m in MK}; sd = {m: max(rsd(Uu[m].values), 1e-9) for m in MK}
    Xl = X.iloc[B["lym"]]
    if len(Xl) < 50: return None
    pos = {m: Xl[m].values > q[m] for m in MK}; cd19 = pos["CD19"]; igd = pos["IgD"]; t = pos["Lineage"] & ~cd19
    z = dict(n_lymph=len(Xl), k1_cd19_pct=100 * cd19.mean(), k2_igd_ohne_cd19_pct=100 * (igd & ~cd19).sum() / max(igd.sum(), 1), k4_cd68_pct=100 * pos["CD68"].mean())
    for m in K3: z["k3_" + m] = float(np.median(np.arcsinh(Xl[m].values[t] / (5 * sd[m])))) if t.sum() >= 20 else np.nan
    return z
zn, zs = [], []
for (r, probe), e in E.groupby(["run", "probe"]):
    B = basis2.get(probe) if r == LEARN else probe_basis(r, probe.split("_")[1], e.ev.values)
    if not B: continue
    Xw, Uw = B["D"]["WS"]; X1, U1 = f1(B)
    for nm, (X, U) in (("WS", (Xw, Uw)), ("WS_F1", (X1, U1))):
        z = kriterien(X, U, B)
        if z: zn.append(dict(fassung=nm, run=r, probe=probe, **z))
        z = bewerte(X, U)
        if z: zs.append(dict(fassung=nm, run=r, probe=probe, **z))
    print(probe, "evaluated", flush=True)
ZN = pd.DataFrame(zn); ZS = pd.DataFrame(zs); ZN.to_csv(os.path.join(AUS, "ME_09_kriterien_nutzergate.csv"), index=False); ZS.to_csv(os.path.join(AUS, "ME_09_kriterien_schwellengate.csv"), index=False)
erg = {}
for nm, Z in (("nutzergate", ZN), ("schwellengate", ZS)):
    R = Z[Z.run != LEARN].groupby(["fassung", "run"]).median(numeric_only=True)
    for f, d in R.groupby(level="fassung"):
        k3 = {m: int((d["k3_" + m].abs() < 0.5).sum()) for m in K3}
        erg[f"{nm}:{f}"] = {"K1_median": round(float(d.k1_cd19_pct.median()), 2), "K2_median": round(float(d.k2_igd_ohne_cd19_pct.median()), 1), "K2_runs_lt25": int((d.k2_igd_ohne_cd19_pct < 25).sum()),
                            "K2stern_runs_le10": int((d.k2_igd_ohne_cd19_pct <= 10).sum()), "K3_marker": int(sum(v >= 4 for v in k3.values())),
                            "K4_median": round(float(d.k4_cd68_pct.median()), 1), "K4_runs_lt10": int((d.k4_cd68_pct < 10).sum())}
json.dump({"wahl": wahl, "bewertung": erg}, open(os.path.join(AUS, "ME_09_bericht.json"), "w"), indent=1, ensure_ascii=False)
for k, v in erg.items(): print(k, v)
