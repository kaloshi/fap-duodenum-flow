# NF_01 - NK/T final: readouts per sample (denominator L3 = Lin- plus B-like cells) and adenoma vs normal (paired), families F1-F5, with sensitivity analysis.
# Inputs (read only): stage nkt_analysis (AN_02/04/05/11/14/24), stage nkt_bcells (NB_01).
# Outputs: NF_01_je_probe.csv, NF_01_ad0_ad1.csv, NF_bootstrap_U.csv. NF_01_je_probe.csv contains donor codes (internal).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_final"))
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, rankdata, norm

H = cfg.stage("nkt_final")
V = cfg.DATA
A = cfg.stage("nkt_analysis")
FOLLIKEL_SCHWELLE = 5.0
B_BOOT, SEED = 2000, 20261113

P = pd.read_csv(os.path.join(A, "AN_02_proben.csv"), dtype={"spender": str})
P["spender"] = P.spender.str.zfill(4)
NB = pd.read_csv(os.path.join(cfg.stage("nkt_bcells"), "NB_01_je_probe.csv"))
F5 = pd.read_csv(os.path.join(A, "AN_05_populationen_je_probe.csv"))
S14 = pd.read_csv(os.path.join(A, "AN_14_abundanz_je_probe.csv"))
I11 = pd.read_csv(os.path.join(A, "AN_11_ilc_je_probe.csv"))
I11 = I11[I11.fassung == "FINAL_K"].drop(columns="fassung")
I24 = pd.read_csv(os.path.join(A, "AN_24_je_probe.csv"))
PA = pd.read_csv(os.path.join(A, "AN_04_paare.csv"))[["ad0", "ad1", "run"]]
EXCLUDED = cfg.excluded_samples(P)
PA = PA[~PA.ad0.isin(EXCLUDED) & ~PA.ad1.isin(EXCLUDED)].reset_index(drop=True)
cfg.expect("nkt_pairs", len(PA))

D = P[["probe", "run", "spender", "ad", "n_analyse"]].merge(NB[["probe", "n_lin_neg", "n_b_aehnlich", "L3", "b_pct_L3"]], on="probe")
assert (D.n_analyse == D.n_lin_neg).all() and len(D) == len(P)
D = D.merge(F5, on="probe").merge(S14, on="probe").merge(I11, on="probe", suffixes=("", "_i11")).merge(
    I24[["probe", "n_T", "n_trm", "n_ie", "ie_pct_trm", "ie_pct_T", "trm_pct_T", "foxp3_artefakt", "sex"]], on="probe", suffixes=("", "_i24"))
assert (D.n_T == D.n_T_i24).all() and (D.n_lin == D.n_analyse).all()
# Patients are excluded here, at the level of sample values; cell-level steps and all thresholds use every measured sample.
D = D[~D.probe.isin(EXCLUDED)].reset_index(drop=True)
cfg.expect("nkt_samples", len(D))
D["gewebe"] = np.where(D.ad == "Ad0", "normal", "Adenom")
D["follikel_verdacht"] = D.b_pct_L3 >= FOLLIKEL_SCHWELLE
f = D.n_analyse / D.L3  # Umrechnung % Lin− → % L3

# ---------------- readouts per family ----------------
KW = {}  # name -> (family, values)
for c, lab in [("T_CD4", "CD4 (% T)"), ("T_CD8", "CD8 (% T)"), ("T_gd", "γδ T (% T)"), ("T_CD8_TRM_CD69_CD103", "CD8 TRM CD69+CD103+ (% T)"),
               ("T_CD4_TRM_CD69_CD103", "CD4 TRM CD69+CD103+ (% T)"), ("T_CD8_CD94", "CD8 CD94+ (% T)"), ("T_CD56", "T CD56+ (% T)"),
               ("N_CD69_CD103", "CD3− CD69+CD103+ (% CD3−)"), ("N_NK_CD56_oder_CD94", "CD3− CD56+ oder CD94+ (% CD3−)"),
               ("N_ILC3_ckit_NKp44", "CD3− c-kit+ NKp44+ (% CD3−)"), ("N_ILC2_CRTH2", "CD3− CRTH2+ (% CD3−)")]:
    KW[lab] = ("F1 Gating-Populationen", D[c])
LIN = {"γδ T": ["gd T"], "CD4": ["CD4 CD45RA+RO-", "CD4 Gedaechtnis", "CD4 Trm CD103+", "Treg"],
       "CD8": ["CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "CD8 Trm"], "IEL-artige T (CD8dim/CD8−)": ["IEL-artige T (CD8dim/CD8-)"], "DP T": ["DP T"],
       "NK": ["NK"], "ILC": ["ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)"]}
KW["T gesamt (% L3)"] = ("F2 Linien % L3", 100 * D.n_T / D.L3)
KW["CD3− gesamt (% L3)"] = ("F2 Linien % L3", 100 * D.n_N / D.L3)
KW["B-ähnlich (% L3)"] = ("F2 Linien % L3", D.b_pct_L3)
for lin, subs in LIN.items():
    KW[f"Linie: {lin} (% L3)"] = ("F2 Linien % L3", D[subs].sum(axis=1) * f)  # prefix needed: the sublineages NK and DP T have the same name
NICHT_ZUORDENBAR_L3 = D["nicht zuordenbar"] * f  # descriptive only
for s in [c for c in S14.columns if c not in ("probe", "nicht zuordenbar")]:
    KW[f"{s} (% L3)"] = ("F3 Sublinien % L3", D[s] * f)
KW["IE-TRM (% CD8 TRM)"] = ("F4 IE-TRM", D.ie_pct_trm)
KW["IE-TRM (% T)"] = ("F4 IE-TRM", D.ie_pct_T)
KW["IE-TRM (% L3)"] = ("F4 IE-TRM", 100 * D.n_ie / D.L3)
KW["CD8 TRM (% T)"] = ("F4 IE-TRM", D.trm_pct_T)
# CD8 Trm % L3 is listed once (F3); consistency with the IE-TRM table
assert np.allclose(100 * D.n_trm / D.L3, D["CD8 Trm"] * f, atol=1e-9), "CD8 TRM (% L3) != Sublinie CD8 Trm (% L3)"
# F5 from AN_11 (alternative CD3- criterion: limit of the unstained sample only; key "streng"). ILC2/ILC3 columns have the same names in AN_14 -> suffix _i11 after merging
for c, src in [("ILC gesamt", "ILC gesamt"), ("ILC2 (CRTH2+)", "ILC2 (CRTH2+)_i11"), ("ILC3 NKp44+", "ILC3 NKp44+_i11"),
               ("ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)", "ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)")]:
    KW[f"ILC streng CD3−: {c} (% L3)"] = ("F5 ILC", D[src] * f)
KW["ILC streng CD3−: Anteil NKp44− CRTH2− an ILC (%)"] = ("F5 ILC", D["Anteil NKp44− CRTH2− an ILC"])
assert len(KW) == 45, len(KW)  # 11 F1 + 10 F2 + 15 F3 + 4 F4 + 5 F5

W = D[["probe", "run", "spender", "ad", "gewebe", "sex", "n_analyse", "n_b_aehnlich", "L3", "b_pct_L3", "follikel_verdacht", "foxp3_artefakt"]].copy()
for k, (_, v) in KW.items():
    W[k] = v.values
W["nicht zuordenbar (% L3, nur beschreibend)"] = NICHT_ZUORDENBAR_L3.values
W.to_csv(os.path.join(H, "NF_01_je_probe.csv"), index=False)
FAM = pd.DataFrame([(k, fam) for k, (fam, _) in KW.items()], columns=["kennwert", "familie"])
FAM.to_csv(os.path.join(H, "NF_01_kennwerte_familien.csv"), index=False)

# ---------------- Tests ----------------
def wilcox_wie_R(b, a):
    """As R wilcox.test(paired = TRUE): zeros dropped; exact (psignrank) for n < 50 without ties and without zeros,
    otherwise normal approximation with tie and continuity correction (formula of R implemented directly)."""
    d = np.asarray(b, float) - np.asarray(a, float)
    x = d[d != 0]
    n = len(x)
    if n == 0:
        return 1.0
    r = rankdata(np.abs(x))
    ties = len(np.unique(r)) < n
    if n < 50 and not ties and n == len(d):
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
    wp, wm = r[d > 0].sum(), r[d < 0].sum()
    return (wp - wm) / (wp + wm)


NMAX = cfg.settings()["bootstrap_columns"]; assert len(PA) <= NMAX, "increase bootstrap_columns in config/settings.yml"
U = np.random.default_rng(SEED).uniform(size=(B_BOOT, NMAX))
pd.DataFrame(U).to_csv(os.path.join(H, "NF_bootstrap_U.csv"), index=False, float_format="%.17g")
WI = W.set_index("probe")
FOL = set(W.probe[W.follikel_verdacht])
# excluded patients are not contained; second variant without follicle-suspect samples
VAR = {f"Hauptanalyse ({len(PA)} Paare)": PA,
       "Sensitivität: ohne Follikel-Verdacht": PA[~PA.ad0.isin(FOL) & ~PA.ad1.isin(FOL)]}
rows = []
for var, pa in VAR.items():
    for k, fam in FAM.itertuples(index=False):
        a = WI.loc[pa.ad0, k].values.astype(float)
        b = WI.loc[pa.ad1, k].values.astype(float)
        ok = np.isfinite(a) & np.isfinite(b)
        a, b = a[ok], b[ok]
        n = len(a)
        d = b - a
        boot = []
        for i in range(B_BOOT):
            ix = np.floor(U[i, :n] * n).astype(int)
            boot.append(r_rb(d[ix]))
        boot = np.array(boot, float)
        rows.append(dict(variante=var, familie=fam, kennwert=k, n_paare=n, median_normal=np.median(a), median_adenom=np.median(b), median_diff=np.median(d),
                         adenom_hoeher=int((d > 0).sum()), r_rb=r_rb(d), ki_unten=np.nanquantile(boot, 0.025), ki_oben=np.nanquantile(boot, 0.975),
                         p=wilcox_wie_R(b, a) if n >= 5 else np.nan))
R = pd.DataFrame(rows)
R["q_bh"] = np.nan
for (var, fam), g in R.groupby(["variante", "familie"]):
    ok = g.p.notna()
    R.loc[g.index[ok], "q_bh"] = bh(g.p[ok])
R.to_csv(os.path.join(H, "NF_01_ad0_ad1.csv"), index=False)
pd.set_option("display.width", 250)
h = R[R.variante.str.startswith("Haupt")].sort_values("p")
print(h[["familie", "kennwert", "n_paare", "median_normal", "median_adenom", "r_rb", "ki_unten", "ki_oben", "p", "q_bh"]].head(25).round(4).to_string(index=False))
print("follicle-suspect (main sample set):", len(FOL), "| pairs per variant:", {k: len(v) for k, v in VAR.items()})
