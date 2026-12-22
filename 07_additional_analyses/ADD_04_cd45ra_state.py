# ADD_04 - family F6 (exploratory): CD45RA as a state within the sublineage CD8 Trm.
# Readouts per sample (>= 30 CD8 Trm): CD45RA+ (% of CD8 Trm) and CD45RA+ CD45RO- (% of CD8 Trm); fixed thresholds, arcsinh/6000.
# Tests as NF_01 (paired Wilcoxon, r_rb with the same bootstrap matrix, BH within F6 per variant). Run diagnostics: median per run and tissue, Kruskal-Wallis
# across runs, paired tests leaving out single runs (settings.yml) and leaving out the patient with the highest share of one metacluster (settings.yml).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
import os, sys, glob
import numpy as np, pandas as pd, flowio
from scipy.stats import wilcoxon, rankdata, norm, kruskal
V = cfg.DATA; A = cfg.stage("nkt_analysis"); NFD = cfg.stage("nkt_final"); OUT = os.path.join(cfg.stage("additional"), "cd45ra_state"); os.makedirs(OUT, exist_ok=True)
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
P = pd.read_csv(os.path.join(A, "AN_02_proben.csv")); Z = pd.read_csv(os.path.join(A, "AN_08_zellen_sublinie.csv.gz"))
PA = pd.read_csv(os.path.join(A, "AN_04_paare.csv"))
EXCL = cfg.excluded_samples(P); PA = PA[~PA.ad0.isin(EXCL) & ~PA.ad1.isin(EXCL)].reset_index(drop=True)
DIAG = cfg.settings()["cd45ra_state"]; CL = str(DIAG["diagnostic_cluster"])
NF = pd.read_csv(os.path.join(NFD, "NF_01_je_probe.csv"), dtype={"spender": str}); FOL = set(NF.probe[NF.follikel_verdacht])
U = pd.read_csv(os.path.join(NFD, "NF_bootstrap_U.csv")).values


def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)


rows = []
for p in P.itertuples():
    zz = Z[Z.probe == p.probe]
    F = lese(glob.glob(os.path.join(V, f"NK_Run_{p.run}_entmischt", "FCS", "FINAL_K", p.well + " *.fcs"))[0]).iloc[zz.ev.values]
    ra = np.arcsinh(F.CD45RA.values / 6000) > CY["CD45RA"]; ro = np.arcsinh(F.CD45RO.values / 6000) > CY["CD45RO"]
    t = (zz.sublinie == "CD8 Trm").values; T = (zz.ebene == "T").values; n = int(t.sum())
    rows.append(dict(probe=p.probe, run=p.run, n_trm=n, n_T=int(T.sum()), n_cluster=int((T & (zz.meta.values == CL)).sum()),
                     ra_pct_trm=100 * (t & ra).sum() / n if n >= 30 else np.nan, raro_pct_trm=100 * (t & ra & ~ro).sum() / n if n >= 30 else np.nan))
D = pd.DataFrame(rows); D.to_csv(os.path.join(OUT, "ADD_04_per_sample.csv"), index=False); Di = D.set_index("probe")
K = [("ra_pct_trm", "CD45RA+ (% CD8 Trm)"), ("raro_pct_trm", "CD45RA+CD45RO− (% CD8 Trm)")]


def wil(b, a):
    d = np.asarray(b, float) - np.asarray(a, float); x = d[d != 0]; n = len(x)
    if n == 0: return 1.0
    r = rankdata(np.abs(x))
    if n < 50 and len(np.unique(r)) == n and n == len(d): return float(wilcoxon(b, a, method="exact").pvalue)
    v = r[x > 0].sum(); z = v - n * (n + 1) / 4; _, nt = np.unique(r, return_counts=True)
    sg = np.sqrt(n * (n + 1) * (2 * n + 1) / 24 - (nt ** 3 - nt).sum() / 48); z = (z - np.sign(z) * 0.5) / sg
    return float(2 * min(norm.cdf(z), norm.sf(z)))


def r_rb(d):
    d = d[d != 0]
    if len(d) == 0: return np.nan
    r = rankdata(np.abs(d)); wp, wm = r[d > 0].sum(), r[d < 0].sum(); return (wp - wm) / (wp + wm)


tp = Di.loc[PA.ad0, "n_cluster"].values / Di.loc[PA.ad0, "n_T"].values + Di.loc[PA.ad1, "n_cluster"].values / Di.loc[PA.ad1, "n_T"].values
P_MAX = PA.spender.values[int(np.argmax(tp))]
VAR = {f"Hauptanalyse ({len(PA)} Paare)": PA,
       "Sensitivität: ohne Follikel-Verdacht": PA[~PA.ad0.isin(FOL) & ~PA.ad1.isin(FOL)],
       **{f"Laufdiagnostik: ohne Messlauf {r}": PA[PA.run != r] for r in (DIAG["leave_out_runs"] or [])},
       "Laufdiagnostik: ohne Patient mit hoechstem Clusteranteil": PA[PA.spender != P_MAX]}
R = []
for var, pa in VAR.items():
    for k, nm in K:
        a = Di.loc[pa.ad0, k].values; b = Di.loc[pa.ad1, k].values; ok = np.isfinite(a) & np.isfinite(b); a, b = a[ok], b[ok]; d = b - a; n = len(a)
        boot = np.array([r_rb(d[np.floor(U[i, :n] * n).astype(int)]) for i in range(2000)], float)
        R.append(dict(variante=var, familie="F6 CD45RA state within CD8 Trm (exploratory)", kennwert=nm, n_paare=n, median_normal=np.median(a), median_adenom=np.median(b),
                      median_diff=np.median(d), adenom_hoeher=int((d > 0).sum()), r_rb=r_rb(d), ki_unten=np.nanquantile(boot, .025), ki_oben=np.nanquantile(boot, .975), p=wil(b, a)))
R = pd.DataFrame(R); R["q_bh"] = np.nan
for v, g in R.groupby("variante"): R.loc[g.index, "q_bh"] = bh(g.p.values)
R.to_csv(os.path.join(OUT, "ADD_04_tests.csv"), index=False)
G = NF.set_index("probe").ad
LZ = []
for k, nm in K:
    for ad, gw in (("Ad0", "normal"), ("Ad1", "Adenom")):
        d = D[D.probe.map(G) == ad].dropna(subset=[k])
        for r_, g in d.groupby("run"): LZ.append(dict(kennwert=nm, gewebe=gw, run=int(r_), n=len(g), median=g[k].median()))
        LZ.append(dict(kennwert=nm, gewebe=gw, run="Kruskal-Wallis P", n=len(d), median=kruskal(*[g[k].values for _, g in d.groupby("run")]).pvalue))
pd.DataFrame(LZ).to_csv(os.path.join(OUT, "ADD_04_by_run.csv"), index=False)
print(R.round(4).to_string(index=False)); print(pd.DataFrame(LZ).round(3).to_string(index=False))
