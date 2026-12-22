# ADD_12 - MAC sensitivity analysis: adenoma vs normal and all Spigelman associations without the follicle-suspect samples.
# Why: the flag comes from the NK/T panel (at least 5 % B-like cells, NB_01). B cells are a readout of the MAC panel, so a criterion based on MAC data would be circular. Both panels were
# stained from the same cell suspension, therefore the flag is transferred by donor and tissue. A MAC sample without evaluable NK/T sample cannot be judged; it is kept.
# Readouts, tests and families are those of MAN_01 and MSP_01. Check: the same code applied to all samples must give the stored results of both scripts (1e-9).
# Outputs: ADD_12_sample_status.csv, ADD_12_adenoma_normal.csv, ADD_12_spigelman.csv (variants "main analysis" and "without follicle-suspect")
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
import os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, norm, rankdata, spearmanr, wilcoxon
MAN, MSP, NFD = cfg.stage("mac_adenoma"), cfg.stage("mac_spigelman"), cfg.stage("nkt_final"); OUT = os.path.join(cfg.stage("additional"), "mac_without_follicle_suspect"); os.makedirs(OUT, exist_ok=True)
z4 = lambda s: s.astype(str).str.zfill(4); SP = {"spender": str}
NF = pd.read_csv(os.path.join(NFD, "NF_01_je_probe.csv"), dtype=SP); NF["spender"] = z4(NF.spender)
M = pd.read_csv(os.path.join(MAN, "MAN_01_je_probe.csv"), dtype=SP); M = M[M.kleine_probe.eq(False)].copy(); M["spender"] = z4(M.spender); FM = pd.read_csv(os.path.join(MAN, "MAN_01_kennwerte_familien.csv"))
assert not NF.duplicated(["spender", "ad"]).any() and not M.duplicated(["spender", "ad"]).any(), "more than one sample per donor and tissue"
M = M.merge(NF[["spender", "ad", "run", "follikel_verdacht"]].rename(columns={"run": "run_nkt"}), on=["spender", "ad"], how="left", validate="one_to_one")
da = M.run_nkt.notna(); assert (M.run[da] == M.run_nkt[da]).all(), "run of a sample differs between the panels"
M["status"] = np.where(~da, "not evaluable in NK/T", np.where(M.follikel_verdacht.eq(True), "follicle-suspect", "not suspect")); M[["probe", "run", "ad", "status"]].to_csv(os.path.join(OUT, "ADD_12_sample_status.csv"), index=False)
VAR = {"main analysis": M, "without follicle-suspect": M[M.status != "follicle-suspect"]}


def wilcox(b, a):   # as MAN_01
    d = b - a; x = d[d != 0]; n = len(x)
    if n == 0: return 1.0
    r = rankdata(np.abs(x))
    if n < 50 and len(np.unique(r)) == n == len(d): return float(wilcoxon(b, a, method="exact").pvalue)
    t = np.unique(r, return_counts=True)[1]; z = r[x > 0].sum() - n * (n + 1) / 4; z = (z - np.sign(z) * .5) / np.sqrt(n * (n + 1) * (2 * n + 1) / 24 - (t ** 3 - t).sum() / 48); return float(2 * min(norm.cdf(z), norm.sf(z)))


def r_rb(d):
    d = d[d != 0]; r = rankdata(np.abs(d)); return (r[d > 0].sum() - r[d < 0].sum()) / r.sum() if len(d) else np.nan


# ---------------- adenoma vs normal
R = []
for v, W in VAR.items():
    a, b = (W[W.ad == t].set_index("spender") for t in ("Ad0", "Ad1")); s = sorted(a.index.intersection(b.index))
    for k, f, m in FM[["kennwert", "familie", "metrik"]].itertuples(index=False):
        x, y = a.loc[s, k].values.astype(float), b.loc[s, k].values.astype(float); o = np.isfinite(x) & np.isfinite(y); x, y = x[o], y[o]; n = len(x)
        R.append(dict(variante=v, familie=f, metrik=m, kennwert=k, n_paare=n, median_normal=np.median(x) if n else np.nan, median_adenom=np.median(y) if n else np.nan, r_rb=r_rb(y - x), p=wilcox(y, x) if n >= 5 else np.nan))
R = pd.DataFrame(R); R["q_bh"] = R.groupby(["variante", "familie", "metrik"]).p.transform(lambda p: bh(p.values)); R.to_csv(os.path.join(OUT, "ADD_12_adenoma_normal.csv"), index=False)
def gleich(neu, alt, key, cols):   # reproduction of the stored main analysis
    X = neu[neu.variante == "main analysis"].merge(alt, on=key, suffixes=("", "_alt"), validate="one_to_one"); assert len(X) == len(alt) == (neu.variante == "main analysis").sum(), "number of tests differs"
    for c in cols: assert np.allclose(X[c], X[c + "_alt"], rtol=0, atol=1e-9, equal_nan=True), f"main analysis not reproduced: {c}"
    print(f"main analysis reproduced: {len(X)} tests")
O = pd.read_csv(os.path.join(MAN, "MAN_01_adenom_normal.csv")); gleich(R, O[O.variante == "Hauptanalyse"].drop(columns=["variante", "familie", "metrik"]), ["kennwert"], ["n_paare", "median_normal", "median_adenom", "r_rb", "p", "q_bh"])

# ---------------- Spigelman associations, as MSP_01
KEY = ["bereich", "metrik", "endpunkt", "gewebe", "parameter"]; T0 = pd.read_csv(os.path.join(MSP, "MSP_01_alle_tests.csv")); PAR = T0.drop_duplicates("parameter").set_index("parameter").test.to_dict()
WV = pd.read_csv(os.path.join(MSP, "MSP_01_werte_je_spender.csv"), dtype=SP); WV["spender"] = z4(WV.spender); WV = WV[WV.bereich.isin(T0.bereich.unique())]
KP = pd.read_csv(os.path.join(MSP, "MSP_01_klinik_je_spender.csv"), dtype=SP); KP.index = z4(KP.spender); Q = []
for v, W in VAR.items():
    s0, s1 = set(W.spender[W.ad == "Ad0"]), set(W.spender[W.ad == "Ad1"]); ERL = {"normal": s0, "Adenom": s1}
    for (b, m, e, g), d in WV.groupby(["bereich", "metrik", "endpunkt", "gewebe"], sort=False):
        d = d[d.spender.isin(ERL.get(g, s0 & s1))]; kk = KP.reindex(d.spender)   # any other tissue value = difference, needs both samples
        for par, art in PAR.items():
            y, x = d.wert.values.astype(float), kk[par].values.astype(float); o = np.isfinite(y) & np.isfinite(x); y, x = y[o], x[o]
            if art == "spearman":
                if len(y) < 10 or np.ptp(y) == 0 or np.ptp(x) == 0: continue
                eff, p = spearmanr(x, y)
            else:
                y0, y1 = y[x == 0], y[x == 1]
                if min(len(y0), len(y1)) < 5: continue
                eff, p = np.median(y1) - np.median(y0), mannwhitneyu(y1, y0, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue
            Q.append(dict(variante=v, bereich=b, metrik=m, endpunkt=e, gewebe=g, parameter=par, test=art, n=len(y), effekt=float(eff), p=float(p)))
Q = pd.DataFrame(Q); Q["q"] = Q.groupby(["variante", "bereich", "metrik", "gewebe", "parameter"]).p.transform(lambda p: bh(p.values)); Q.to_csv(os.path.join(OUT, "ADD_12_spigelman.csv"), index=False)
gleich(Q, T0[KEY + ["n", "effekt", "p", "q"]], KEY, ["n", "effekt", "p", "q"])
for v in VAR: r, q = R[R.variante == v], Q[Q.variante == v]; print(f"{v}: pairs {r.n_paare.max()}, smallest q adenoma vs normal {r.q_bh.min():.4f}; Spigelman associations with q < 0.05: {(q.q < .05).sum()}")
