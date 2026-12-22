# MAN_01 - MAC: adenoma vs normal, paired (MS_10).
# Families FA (main lineages, % of leukocytes), FB (ratios), FC (robust subsets, % of leukocytes/compartment/macrophages), FC* (descriptive subsets); variants: main analysis, unweighted, plasma cells including suspected CD45-negative.
# Outputs: MAN_01_je_probe.csv (internal), MAN_01_adenom_normal.csv, MAN_01_run_dominanz.csv, MAN_bootstrap_U.csv.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("mac_adenoma"))
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, rankdata, norm

H = cfg.stage("mac_adenoma")
S2 = cfg.stage("mac_stage2")
B_BOOT, SEED, MIN_NENNER = 2000, 20261114, 20
PR = pd.read_csv(os.path.join(cfg.stage("mac_spigelman"), "MSP_01_proben.csv"), dtype={"spender": str}).set_index("probe")
KP = pd.read_csv(os.path.join(cfg.stage("mac_spigelman"), "MSP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
D = pd.read_csv(os.path.join(S2, "MS_10_je_probe.csv"), keep_default_na=False, na_values=[""])
D["subset"] = D.subset.fillna("")
ZU = pd.read_csv(os.path.join(S2, "MS_10_zuordnung_feincluster.csv"))
ebene = ZU.groupby("subset").ebene.first()
hl = D[D.ebene_tabelle == "hauptlinie"]
komp_n = hl.groupby(["probe", "komp"]).n_roh.sum().unstack(fill_value=0)
mak_n = hl[hl.hauptlinie == "Macrophages"].set_index("probe").n_roh
roh_ges = hl.groupby("probe").n_roh.sum()

# ---------------- run dominance per subset (weighted) ----------------
Z = pd.read_csv(os.path.join(S2, "MS_10_zellen.csv.gz"), usecols=["run", "gewicht", "subset", "hauptlinie"])
rd = Z.groupby(["subset", "run"]).gewicht.sum().unstack(fill_value=0)
RD = pd.DataFrame({"max_run_anteil_pct": 100 * rd.max(axis=1) / rd.sum(axis=1), "dominanter_run": rd.idxmax(axis=1)})
RD["run_dominiert"] = RD.max_run_anteil_pct >= 80
RD.to_csv(os.path.join(H, "MAN_01_run_dominanz.csv"))

# ---------------- readouts per sample ----------------
KW = {}  # name -> (familie, metrik, Series(probe), Series ungewichtet)
HL_TEST = ["B cells", "Plasma cells", "Macrophages", "Dendritic cells", "CD11b+CD24+ HLA-DR-lo, SSC hoch (Eos-Verdacht)", "Granulocytes", "NK/T"]
for h in HL_TEST:
    g = hl[hl.hauptlinie == h].set_index("probe")
    KW[f"{h} (% Leukozyten)"] = ("FA Hauptlinien", "L", g.pct_leukozyten, 100 * g.n_roh / roh_ges.reindex(g.index))
for h, k in [("Plasma cells", "B"), ("Macrophages", "Myeloid")]:
    g = hl[hl.hauptlinie == h].set_index("probe")
    ok = komp_n[k].reindex(g.index) >= MIN_NENNER
    KW[f"{h} / Kompartiment {k} (%)"] = ("FB Verhältnisse", "K", g.pct_kompartiment.where(ok), (100 * g.n_roh / komp_n[k].reindex(g.index)).where(ok))
su = D[(D.ebene_tabelle == "subset") & D.subset.isin(ebene.index)]
for (k, h, s), g in su.groupby(["komp", "hauptlinie", "subset"]):
    g = g.set_index("probe")
    fam = "FC Subsets (robust)" if ebene[s].startswith("robust") else "FC* Subsets (beschreibend)"
    KW[f"{h} | {s} (% Leukozyten)"] = (fam, "L", g.pct_leukozyten, 100 * g.n_roh / roh_ges.reindex(g.index))
    ok = komp_n[k].reindex(g.index) >= MIN_NENNER
    KW[f"{h} | {s} (% Kompartiment)"] = (fam, "K", g.pct_kompartiment.where(ok), (100 * g.n_roh / komp_n[k].reindex(g.index)).where(ok))
    if h == "Macrophages":
        ok = mak_n.reindex(g.index) >= MIN_NENNER
        KW[f"{h} | {s} (% Makrophagen)"] = (fam, "M", g.pct_makrophagen.where(ok), (100 * g.n_roh / mak_n.reindex(g.index)).where(ok))
M11 = pd.read_csv(os.path.join(S2, "MS_11_je_probe.csv")).set_index("probe")
PC_PLUS = 100 * (M11.pc_final_MS10 + M11.pc_cd45neg_verdacht) / M11.leukozyten_MS10
assert len(KW) == len(set(KW))

W = PR[["run", "spender", "ad", "gewebe", "kleine_probe"]].copy()
for k, (fam, met, v, vu) in KW.items():
    W[k] = v.reindex(W.index)
    W[k + " [ungewichtet]"] = vu.reindex(W.index)
W["Plasma cells inkl. CD45-neg. Verdacht (% Leukozyten)"] = PC_PLUS.reindex(W.index)
W.to_csv(os.path.join(H, "MAN_01_je_probe.csv"))
FAM = pd.DataFrame([(k, f, m) for k, (f, m, _, _) in KW.items()], columns=["kennwert", "familie", "metrik"])
FAM["subset"] = [k.split(" | ")[1].rsplit(" (", 1)[0] if " | " in k else "" for k in FAM.kennwert]
FAM["run_dominiert"] = FAM.subset.map(RD.run_dominiert).fillna(False).astype(bool)
FAM["max_run_anteil_pct"] = FAM.subset.map(RD.max_run_anteil_pct)
FAM.to_csv(os.path.join(H, "MAN_01_kennwerte_familien.csv"), index=False)

# ---------------- Paare ----------------
ok = PR[PR.kleine_probe == False]
pa = ok.reset_index().pivot_table(index="spender", columns="ad", values="probe", aggfunc="first").dropna()
PA_ALL = pa.rename(columns={"Ad0": "ad0", "Ad1": "ad1"}).reset_index()
PA_MAIN = PA_ALL  # excluded patients were removed in MSP_01
PA_ALL.to_csv(os.path.join(H, "MAN_01_paare.csv"), index=False)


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
    sigma = np.sqrt(n * (n + 1) * (2 * n + 1) / 24 - (nt ** 3 - nt).sum() / 48)
    z = (z - np.sign(z) * 0.5) / sigma
    return float(2 * min(norm.cdf(z), norm.sf(z)))


def r_rb(d):
    d = d[d != 0]
    if len(d) == 0:
        return np.nan
    r = rankdata(np.abs(d))
    return (r[d > 0].sum() - r[d < 0].sum()) / r.sum()


NMAX = cfg.settings()["bootstrap_columns"]; assert len(PA_ALL) <= NMAX, "increase bootstrap_columns in config/settings.yml"
U = np.random.default_rng(SEED).uniform(size=(B_BOOT, NMAX))
pd.DataFrame(U).to_csv(os.path.join(H, "MAN_bootstrap_U.csv"), index=False, float_format="%.17g")
rows = []
VAR = [("Hauptanalyse", PA_MAIN, ""), ("ungewichtet", PA_MAIN, " [ungewichtet]")]
for var, pa_, suf in VAR:
    for k, fam, met in FAM[["kennwert", "familie", "metrik"]].itertuples(index=False):
        a = W.loc[pa_.ad0, k + suf].values.astype(float)
        b = W.loc[pa_.ad1, k + suf].values.astype(float)
        m = np.isfinite(a) & np.isfinite(b)
        a, b = a[m], b[m]
        n = len(a)
        d = b - a
        boot = np.array([r_rb(d[np.floor(U[i, :n] * n).astype(int)]) for i in range(B_BOOT)], float) if n else np.array([np.nan])
        rows.append(dict(variante=var, familie=fam, metrik=met, kennwert=k, n_paare=n, median_normal=np.median(a) if n else np.nan, median_adenom=np.median(b) if n else np.nan,
                         median_diff=np.median(d) if n else np.nan, adenom_hoeher=int((d > 0).sum()), anteil_null_pct=100 * float(np.mean(np.r_[a, b] == 0)) if n else np.nan,
                         r_rb=r_rb(d), ki_unten=np.nanquantile(boot, 0.025) if n else np.nan, ki_oben=np.nanquantile(boot, 0.975) if n else np.nan,
                         p=wilcox_wie_R(b, a) if n >= 5 else np.nan))
# Plasma inkl. CD45-neg.
k = "Plasma cells inkl. CD45-neg. Verdacht (% Leukozyten)"
a, b = W.loc[PA_MAIN.ad0, k].values.astype(float), W.loc[PA_MAIN.ad1, k].values.astype(float)
d = b - a
rows.append(dict(variante="PC inkl. CD45-neg. Verdacht", familie="FA Hauptlinien", metrik="L", kennwert=k, n_paare=len(a), median_normal=np.median(a), median_adenom=np.median(b),
                 median_diff=np.median(d), adenom_hoeher=int((d > 0).sum()), anteil_null_pct=100 * float(np.mean(np.r_[a, b] == 0)), r_rb=r_rb(d),
                 ki_unten=np.nanquantile([r_rb(d[np.floor(U[i, :len(d)] * len(d)).astype(int)]) for i in range(B_BOOT)], 0.025),
                 ki_oben=np.nanquantile([r_rb(d[np.floor(U[i, :len(d)] * len(d)).astype(int)]) for i in range(B_BOOT)], 0.975), p=wilcox_wie_R(b, a)))
R = pd.DataFrame(rows)
R["q_bh"] = np.nan
for _, g in R.groupby(["variante", "familie", "metrik"]):
    m = g.p.notna()
    R.loc[g.index[m], "q_bh"] = bh(g.p[m])
R = R.merge(FAM[["kennwert", "run_dominiert", "max_run_anteil_pct"]], on="kennwert", how="left")
R["nullinflationiert"] = R.anteil_null_pct >= 50
R.to_csv(os.path.join(H, "MAN_01_adenom_normal.csv"), index=False)
pd.set_option("display.width", 250)
h = R[R.variante == "Hauptanalyse"]
print("pairs: main analysis", len(PA_MAIN))
print(h[h.familie.str.startswith(("FA", "FB"))][["kennwert", "n_paare", "median_normal", "median_adenom", "r_rb", "ki_unten", "ki_oben", "p", "q_bh"]].round(4).to_string(index=False))
print(h[h.familie.str.startswith("FC") & (h.q_bh < 0.10)][["familie", "kennwert", "n_paare", "r_rb", "p", "q_bh", "run_dominiert", "nullinflationiert"]].round(4).to_string(index=False))
for v in ["ungewichtet", "PC inkl. CD45-neg. Verdacht"]:
    g = R[(R.variante == v) & R.familie.str.startswith(("FA", "FB"))]
    print("==", v); print(g[["kennwert", "n_paare", "r_rb", "p", "q_bh"]].round(4).to_string(index=False))
