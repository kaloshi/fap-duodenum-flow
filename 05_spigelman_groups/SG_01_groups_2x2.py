# SG_01 - Spigelman groups (0-II vs III-IV) x tissue, paired (K1-K4 and interaction), both panels.
# Outputs: SG_01_kontraste.csv, SG_01_gruppen_je_spender.csv (internal).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("spigelman_groups"))
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, mannwhitneyu, rankdata, norm

H = cfg.stage("spigelman_groups")
V = cfg.DATA
NKF = cfg.stage("nkt_final")
MAN = cfg.stage("mac_adenoma")


def wilcox_wie_R(b, a):
    d = np.asarray(b, float) - np.asarray(a, float)
    x = d[d != 0]
    n = len(x)
    if n == 0:
        return 1.0
    r = rankdata(np.abs(x))
    if n < 50 and len(np.unique(r)) == n and n == len(d):
        return wilcoxon(b, a, method="exact").pvalue
    v = r[x > 0].sum()
    z = v - n * (n + 1) / 4
    _, nt = np.unique(r, return_counts=True)
    z = (z - np.sign(z) * 0.5) / np.sqrt(n * (n + 1) * (2 * n + 1) / 24 - (nt ** 3 - nt).sum() / 48)
    return float(2 * min(norm.cdf(z), norm.sf(z)))


def r_rb(d):
    d = d[d != 0]
    if len(d) == 0:
        return np.nan
    r = rankdata(np.abs(d))
    return (r[d > 0].sum() - r[d < 0].sum()) / r.sum()


def cliff(hoch, nied):
    hoch, nied = np.asarray(hoch, float), np.asarray(nied, float)
    return float(np.mean(np.sign(hoch[:, None] - nied[None, :])))


def kontraste(panel, var, W, PA, FAM, grp):
    """W: values per sample (index probe), PA: pairs (spender, ad0, ad1), grp: Series donor -> 0/1 (P2), FAM: readout/family/metric."""
    rows = []
    pa = PA[PA.spender.isin(grp.dropna().index)].copy()
    pa["g"] = pa.spender.map(grp).astype(int)
    sp_n = {g: W[(W.ad == "Ad0") & W.spender.map(grp).eq(g)] for g in (0, 1)}
    sp_a = {g: W[(W.ad == "Ad1") & W.spender.map(grp).eq(g)] for g in (0, 1)}
    for k, fam, met in FAM[["kennwert", "familie", "metrik"]].itertuples(index=False):
        base = dict(panel=panel, variante=var, familie=fam, metrik=met, kennwert=k)
        for g, kn in [(0, "K1 Adenom vs normal, Stadium 0–II"), (1, "K2 Adenom vs normal, Stadium III–IV")]:
            p_ = pa[pa.g == g]
            a, b = W.loc[p_.ad0, k].values.astype(float), W.loc[p_.ad1, k].values.astype(float)
            m = np.isfinite(a) & np.isfinite(b)
            a, b = a[m], b[m]
            rows.append(dict(base, kontrast=kn, n1=len(a), n2=len(b), median1=np.median(a) if len(a) else np.nan, median2=np.median(b) if len(b) else np.nan,
                             effekt=r_rb(b - a), effektmass="r_rb (> 0 = Adenom höher)", p=wilcox_wie_R(b, a) if len(a) >= 5 else np.nan))
        for gw, dd, kn in [("normal", sp_n, "K3 III–IV vs 0–II, normal"), ("Adenom", sp_a, "K4 III–IV vs 0–II, Adenom")]:
            lo, hi = dd[0][k].dropna().values.astype(float), dd[1][k].dropna().values.astype(float)
            ok = len(lo) >= 5 and len(hi) >= 5
            rows.append(dict(base, kontrast=kn, n1=len(lo), n2=len(hi), median1=np.median(lo) if len(lo) else np.nan, median2=np.median(hi) if len(hi) else np.nan,
                             effekt=cliff(hi, lo) if ok else np.nan, effektmass="Cliff δ (> 0 = III–IV höher)",
                             p=mannwhitneyu(hi, lo, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue if ok else np.nan))
        dl = {g: (W.loc[pa[pa.g == g].ad1, k].values.astype(float) - W.loc[pa[pa.g == g].ad0, k].values.astype(float)) for g in (0, 1)}
        dl = {g: np.round(v[np.isfinite(v)], 9) for g, v in dl.items()}
        ok = len(dl[0]) >= 5 and len(dl[1]) >= 5
        rows.append(dict(base, kontrast="I Interaktion: Δ (Adenom − normal) III–IV vs 0–II", n1=len(dl[0]), n2=len(dl[1]), median1=np.median(dl[0]) if len(dl[0]) else np.nan,
                         median2=np.median(dl[1]) if len(dl[1]) else np.nan, effekt=cliff(dl[1], dl[0]) if ok else np.nan, effektmass="Cliff δ (> 0 = Δ in III–IV höher)",
                         p=mannwhitneyu(dl[1], dl[0], alternative="two-sided", method="asymptotic", use_continuity=True).pvalue if ok else np.nan))
    return rows


# ---------- NK/T ----------
KPN = pd.read_csv(os.path.join(cfg.stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
WN = pd.read_csv(os.path.join(NKF, "NF_01_je_probe.csv"), dtype={"spender": str})
WN = WN.set_index("probe")
FN = pd.read_csv(os.path.join(NKF, "NF_01_kennwerte_familien.csv"))
FN["metrik"] = ""
PN = pd.read_csv(os.path.join(cfg.stage("nkt_spigelman_input"), "AN_04_paare.csv"))
PN["spender"] = PN.ad0.map(WN.spender)
FOL = set(WN.index[WN.follikel_verdacht])
rows = kontraste("NK/T", "Hauptanalyse", WN, PN, FN, KPN.P2_stadium_III_IV)
WNf = WN[~WN.index.isin(FOL)]
PNf = PN[~PN.ad0.isin(FOL) & ~PN.ad1.isin(FOL)]
rows += kontraste("NK/T", "ohne Follikel-Verdacht", WNf, PNf, FN, KPN.P2_stadium_III_IV)
# ---------- MAC ----------
KPM = pd.read_csv(os.path.join(cfg.stage("mac_spigelman"), "MSP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
WM = pd.read_csv(os.path.join(MAN, "MAN_01_je_probe.csv"), dtype={"spender": str}).set_index("probe")
FM = pd.read_csv(os.path.join(MAN, "MAN_01_kennwerte_familien.csv"))
FM = FM[FM.familie.str.startswith(("FA", "FB", "FC Subsets (robust)"))]
PM = pd.read_csv(os.path.join(MAN, "MAN_01_paare.csv"), dtype={"spender": str})
WM = WM[(WM.kleine_probe == False)]
rows += kontraste("MAC", "Hauptanalyse", WM, PM, FM, KPM.P2_stadium_III_IV)

R = pd.DataFrame(rows)
R["q_bh"] = np.nan
istI = R.kontrast.str.startswith("I ")
for keys, g in R.groupby(["panel", "variante", "familie", "metrik"]):
    for sel in (g.index[~istI[g.index] & g.p.notna()], g.index[istI[g.index] & g.p.notna()]):
        if len(sel):
            R.loc[sel, "q_bh"] = bh(R.loc[sel, "p"])
R.to_csv(os.path.join(H, "SG_01_kontraste.csv"), index=False)
pd.set_option("display.width", 250)
for (pn, var), g in R.groupby(["panel", "variante"]):
    s = g[g.q_bh < 0.05].sort_values("p")
    print(f"== {pn} | {var}: q < 0.05 → {len(s)}")
    print(s[["kontrast", "kennwert", "n1", "n2", "median1", "median2", "effekt", "p", "q_bh"]].round(4).to_string(index=False))
