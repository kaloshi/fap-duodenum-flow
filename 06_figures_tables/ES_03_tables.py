# ES_03 - tables: A) patient characteristics per panel (Spigelman 0-II | III-IV | all | p), B) all statistics per panel in three parts
# (1 adenoma vs normal, paired; 2 Spigelman groups x tissue; 3 associations with Spigelman parameters), ranked by q. No donor codes.
# Outputs: Tabellen/Tabelle_A_Patientencharakteristik.xlsx, Tabelle_B_<panel>_Statistik.xlsx. The age row of table A is filled by ADD_03.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import labels  # noqa: E402
import json
import os
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

E = cfg.stage("figures")
for _d in ['_intern', 'Tabellen', 'MAC']: os.makedirs(os.path.join(E, _d), exist_ok=True)
V = cfg.DATA
O = os.path.join(E, "Tabellen")
os.makedirs(O, exist_ok=True)
SPH = cfg.stage("nkt_spigelman")
NKF = cfg.stage("nkt_final")
MAC = cfg.stage("mac_base")
MAN = cfg.stage("mac_adenoma")
KP = pd.read_csv(os.path.join(SPH, "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
SEX = pd.read_csv(os.path.join(cfg.stage("nkt_analysis"), "AN_24_je_probe.csv"), dtype={"spender": str})
SEX["spender"] = SEX.spender.str.zfill(4)
SEX = SEX.drop_duplicates("spender").set_index("spender").sex
SEED = 20261113


def fisher_mc(tab, B=100000, seed=SEED):
    """Fisher test r x c by Monte Carlo (permutation of the row membership, statistic = table probability as R fisher.test(simulate.p.value))."""
    t = np.asarray(tab, int)
    rows = np.repeat(np.arange(t.shape[0]), t.sum(axis=1))
    cols = np.repeat(np.arange(t.shape[1]), t.sum(axis=0))
    rng = np.random.default_rng(seed)
    from math import lgamma

    def logp(m):
        return -sum(lgamma(x + 1) for x in m.ravel())
    obs = logp(t)
    cnt = 0
    for _ in range(B):
        rng.shuffle(cols)
        m = np.zeros_like(t)
        np.add.at(m, (rows, cols), 1)
        if logp(m) <= obs + 1e-7:
            cnt += 1
    return (cnt + 1) / (B + 1)


from decimal import Decimal, ROUND_HALF_UP


def rd(v, nk):
    return str(Decimal(repr(float(v))).quantize(Decimal(1) if nk == 0 else Decimal("0." + "0" * (nk - 1) + "1"), rounding=ROUND_HALF_UP))


def med_iqr(x, nk=1):
    x = pd.Series(x).dropna()
    return f"{rd(x.median(), nk)} ({rd(x.quantile(.25), nk)}–{rd(x.quantile(.75), nk)})" if len(x) else "–"


def tabelle_a(panel, pr, zellen, zellen_label):
    """pr: DataFrame per sample with spender, ad, run (included samples); zellen: Series sample -> cell number."""
    sp = sorted(set(pr.spender))
    g = KP.reindex(sp).P2_stadium_III_IV
    grp = {"Stadium 0–II": [s for s in sp if g.get(s) == 0], "Stadium III–IV": [s for s in sp if g.get(s) == 1], "gesamt": sp}
    fehl = [s for s in sp if pd.isna(g.get(s))]
    rows = []

    def zeile(name, fn, p=None):
        rows.append([name] + [fn(v) for v in grp.values()] + ["" if p is None else (f"{p:.3f}" if p >= 0.001 else "<0.001")])
    zeile("Patienten, n", lambda s: str(len(s)))
    zeile("Proben eingeschlossen, normal / Adenom, n", lambda s: f"{((pr.spender.isin(s)) & (pr.ad == 'Ad0')).sum()} / {((pr.spender.isin(s)) & (pr.ad == 'Ad1')).sum()}")
    zeile("Vollständige Paare (normal + Adenom), n", lambda s: str(int(pr[pr.spender.isin(s)].groupby("spender").ad.nunique().eq(2).sum())))
    sx = SEX.reindex(sp)
    t_sex = [[int((sx[grp[k]] == "w").sum()), int((sx[grp[k]] == "m").sum())] for k in ("Stadium 0–II", "Stadium III–IV")]
    zeile("Geschlecht weiblich / männlich, n", lambda s: f"{int((sx.reindex(s) == 'w').sum())} / {int((sx.reindex(s) == 'm').sum())}" + (f" ({int(sx.reindex(s).isna().sum())} unbekannt)" if sx.reindex(s).isna().any() else ""),
          fisher_exact(t_sex)[1])
    zeile("Alter bei Probenentnahme, Median (IQR), Jahre", lambda s: "[nachzutragen]")
    zeile("Spigelman-Stadium 0 / I / II / III / IV, n", lambda s: " / ".join(str(int((KP.reindex(s).stadium == st).sum())) for st in ["0", "I", "II", "III", "IV"]))
    zeile("Spigelman-Summe (ohne Papille), Median (IQR)", lambda s: med_iqr(KP.reindex(s).P1_summe))
    zeile("Anzahl Duodenalpolypen, Median (IQR)", lambda s: med_iqr(KP.reindex(s).P5_anzahl_polypen))
    zeile("Max. Polypengröße, Median (IQR), mm", lambda s: med_iqr(KP.reindex(s).P6_groesse_mm))
    def anteil(s, spalte, wert=None):
        k = KP.reindex(s)[spalte].dropna()
        n = int((k == wert).sum()) if wert is not None else int(k.sum())
        return f"{n}/{len(k)} ({100 * n / len(k):.0f} %)" if len(k) else "–"
    zeile("Histologie tubulär, n/N (%)", lambda s: anteil(s, "histologie", "tubulär"))
    zeile("Dysplasie LGIEN, n/N (%)", lambda s: anteil(s, "dysplasie", "LGIEN"))
    zeile("Papillenadenom, n/N (%)", lambda s: anteil(s, "P7_papillenadenom"))
    runs = sorted(pr.run.unique())
    run_sp = pr.drop_duplicates("spender").set_index("spender").run
    t_run = [[int((run_sp.reindex(grp[k]) == r).sum()) for r in runs] for k in ("Stadium 0–II", "Stadium III–IV")]
    zeile("Messlauf (Run), n Patienten", lambda s: "", fisher_mc(t_run))
    for r in runs:
        zeile(f"   Run {r}", lambda s, r=r: str(int((run_sp.reindex(s) == r).sum())))
    z = {k: zellen[pr[pr.spender.isin(v)].index] for k, v in grp.items()}
    zeile(f"{zellen_label}, Median (IQR)", lambda s: med_iqr(zellen[pr[pr.spender.isin(s)].index], 0),
          mannwhitneyu(z["Stadium 0–II"], z["Stadium III–IV"], alternative="two-sided", method="asymptotic", use_continuity=True).pvalue)
    df = pd.DataFrame(rows, columns=["Merkmal", "Stadium 0–II", "Stadium III–IV", "Gesamt", "p (0–II vs III–IV)"])
    fuss = (f"{panel}: samples included after quality criteria. Stage = modified Spigelman score without papilla (highest value up to the day of sampling). "
            f"Continuous variables median (IQR), Mann-Whitney U; sex Fisher exact; run Fisher (Monte Carlo, 10^5). "
            + (f"{len(fehl)} patient(s) without Spigelman data only in 'Gesamt' (total). " if fehl else "")
            + "Patients in the local exclusion list (excluded_donors) are not included.")
    return df, fuss


# ---------------- Tabelle A ----------------
NF = pd.read_csv(os.path.join(NKF, "NF_01_je_probe.csv"), dtype={"spender": str})
NF = NF.set_index("probe")
A_nk, F_nk = tabelle_a("NK/T-Panel", NF[["spender", "ad", "run"]], NF.L3, "Lymphozyten je Probe (inkl. B-ähnliche, L3)")
WM = pd.read_csv(os.path.join(MAN, "MAN_01_je_probe.csv"), dtype={"spender": str}).set_index("probe")
WM = WM[WM.kleine_probe == False]
D10 = pd.read_csv(os.path.join(cfg.stage("mac_stage2"), "MS_10_je_probe.csv"))
roh = D10[D10.ebene_tabelle == "hauptlinie"].groupby("probe").n_roh.sum()
A_mac, F_mac = tabelle_a("MAC-Panel", WM[["spender", "ad", "run"]], roh, "Leukozyten je Probe (Stufe 2, roh)")
F_mac += " Inclusion: ≥ 500 events in the manual CD45 gate; the reported leukocyte number is the number of leukocytes after clustering (stage 2, unweighted) and can be lower."

# ---------------- Tabelle B ----------------
def sortiere(d, q="q", p="p"):
    d = d.copy()
    d.insert(0, "signifikant (q < 0,05)", np.where(d[q] < 0.05, "ja", "nein"))
    return d.sort_values([q, p], na_position="last")


R1 = pd.read_csv(os.path.join(NKF, "NF_01_ad0_ad1.csv"))
B1_nk = sortiere(R1.rename(columns={"q_bh": "q"})[["variante", "familie", "kennwert", "n_paare", "median_normal", "median_adenom", "median_diff", "r_rb", "ki_unten", "ki_oben", "p", "q"]])
B1_nk["variante_ord"] = B1_nk.variante.map(lambda v: 0 if v.startswith("Haupt") else 1)
B1_nk = B1_nk.sort_values(["variante_ord", "q", "p"]).drop(columns="variante_ord")
SG = pd.read_csv(os.path.join(cfg.stage("spigelman_groups"), "SG_01_kontraste.csv"))
B2_nk = sortiere(SG[SG.panel == "NK/T"].rename(columns={"q_bh": "q"}).drop(columns=["panel"]))
B2_nk["variante_ord"] = B2_nk.variante.map(lambda v: 0 if v.startswith("Haupt") else 1)
B2_nk = B2_nk.sort_values(["variante_ord", "q", "p"]).drop(columns="variante_ord")
S1 = pd.read_csv(os.path.join(SPH, "SP_01_alle_tests.csv"))
S1 = S1[S1.bereich.isin(["IE-TRM", "Populationen (FINAL_K)", "Metacluster", "Expression je Sublinie"])]  # % Lin−-Bereiche ersetzt durch L3 (NF_02)
S1 = S1.assign(groesse=S1.groesse.replace({"ie_pct_trm": "IE-TRM (% CD8 TRM)", "ie_pct_T": "IE-TRM (% T)", "trm_pct_T": "CD8 TRM, Cluster (% T)"}))
S1.loc[S1.bereich == "Metacluster", "groesse"] = "Metacluster " + S1.loc[S1.bereich == "Metacluster", "groesse"]
B3a = S1.rename(columns={"groesse": "kennwert", "q_bh": "q"})[["bereich", "kennwert", "gewebe", "parameter", "test", "n", "effekt", "p", "q"]].assign(quelle="SP_01")
N2 = pd.read_csv(os.path.join(NKF, "NF_02_spigelman_L3.csv"))
B3b = N2[N2.variante == "Hauptanalyse"].rename(columns={"familie": "bereich", "q_bh": "q"})[["bereich", "kennwert", "gewebe", "parameter", "test", "n", "effekt", "p", "q"]].assign(quelle="NF_02 (% L3)")
N2b = pd.read_csv(os.path.join(NKF, "NF_02b_C_spigelman.csv"))
N2b = N2b[N2b.variante == "Hauptanalyse"]
B3c = N2b.assign(bereich="NK-Marker auf CD8 TRM (" + N2b.bezug + ")", kennwert=N2b.marker + "+ " + N2b.population).rename(columns={"q_bh": "q"})[
    ["bereich", "kennwert", "gewebe", "parameter", "test", "n", "effekt", "p", "q"]].assign(quelle="NF_02b")
Z4 = pd.read_csv(os.path.join(SPH, "SP_11_Z4_spigelman.csv"))
B3d = Z4.assign(bereich="Expression z-Score (NK-Programm)", kennwert=Z4.marker + " auf " + Z4.population, test="spearman", effekt=Z4.rho).rename(columns={"q_bh": "q"})[
    ["bereich", "kennwert", "gewebe", "parameter", "test", "n", "effekt", "p", "q"]].assign(quelle="SP_11")
Q14 = pd.read_csv(os.path.join(SPH, "SP_14_C_spigelman.csv"))
B3e = Q14.assign(bereich="CD94-Zerlegung (" + Q14.bezug + ")", test="spearman", effekt=Q14.rho).rename(columns={"q_bh": "q"})[
    ["bereich", "kennwert", "gewebe", "parameter", "test", "n", "effekt", "p", "q"]].assign(quelle="SP_14")
B3_nk = sortiere(pd.concat([B3a, B3b, B3c, B3d, B3e], ignore_index=True))
TOP = pd.read_csv(os.path.join(cfg.stage("nkt_analysis"), "AN_03_metacluster_pos_pct.csv"), index_col=0).top_probe_anteil
B3_nk["hinweis"] = np.where(B3_nk.kennwert.astype(str).str.replace("Metacluster ", "").map(TOP).fillna(0) >= 50, "cluster mostly from one sample - not interpreted", "")

RM = pd.read_csv(os.path.join(MAN, "MAN_01_adenom_normal.csv"))
B1_mac = sortiere(RM.rename(columns={"q_bh": "q"})[["variante", "familie", "metrik", "kennwert", "n_paare", "median_normal", "median_adenom", "median_diff", "r_rb", "ki_unten", "ki_oben",
                                                     "p", "q", "anteil_null_pct", "run_dominiert", "max_run_anteil_pct"]])
B1_mac["variante_ord"] = B1_mac.variante.map(lambda v: 0 if v == "Hauptanalyse" else 1)
B1_mac["fam_ord"] = B1_mac.familie.map({"FA Hauptlinien": 0, "FB Verhältnisse": 1, "FC Subsets (robust)": 2, "FC* Subsets (beschreibend)": 3})
B1_mac = B1_mac.sort_values(["variante_ord", "fam_ord", "q", "p"]).drop(columns=["variante_ord", "fam_ord"])
B2_mac = sortiere(SG[SG.panel == "MAC"].rename(columns={"q_bh": "q"}).drop(columns=["panel"]))
ALLE = pd.read_csv(os.path.join(cfg.stage("mac_spigelman"), "MSP_01_alle_tests.csv"))  # all tests
MS = pd.read_csv(os.path.join(cfg.stage("mac_spigelman"), "MSP_02_robustheit.csv"))[["bereich", "metrik", "endpunkt", "gewebe", "parameter", "anteil_null", "nullinflationiert_posthoc"]]
RD = pd.read_csv(os.path.join(cfg.stage("mac_spigelman"), "MSP_03_run_diagnose.csv"))[["bereich", "metrik", "endpunkt", "gewebe", "parameter", "p_innerhalb_run", "bewertung"]]
K5 = ["bereich", "metrik", "endpunkt", "gewebe", "parameter"]
B3_mac = ALLE.merge(MS, on=K5, how="left").merge(RD, on=K5, how="left")
assert len(B3_mac) == len(ALLE)
keep = [c for c in ["bereich", "metrik", "endpunkt", "gewebe", "parameter", "test", "n", "effekt", "p", "q", "familie", "hauptfamilie", "anteil_null", "nullinflationiert_posthoc",
                    "kruskal_run_p", "p_innerhalb_run", "bewertung"] if c in B3_mac.columns]
B3_mac = sortiere(B3_mac[keep])

PN = {"P1_summe": "Spigelman-Summe", "P2_stadium_III_IV": "Stadium III–IV", "P3_summe_papille": "Summe inkl. Papille", "P4_max_score": "Max.-Score",
      "P5_anzahl_polypen": "Anzahl Polypen", "P6_groesse_mm": "Größe max.", "P7_papillenadenom": "Papillenadenom"}
for d in (B3_nk, B3_mac):
    d["parameter"] = d.parameter.map(PN).fillna(d.parameter)
ERKL = {"NK/T": ["Table B – NK/T panel, all statistics (supplement). Significant = q < 0.05 (Benjamini-Hochberg within the predefined family). In each part significant results first, then by q.",
                 "Part 1 adenoma (Ad1) vs normal (Ad0): paired Wilcoxon signed-rank test; r_rb = rank-biserial correlation (> 0 = higher in adenoma) with 95% bootstrap CI; BH per family (F1–F5) and variant. Main analysis " + str(int(R1[R1.variante.str.startswith("Haupt")].n_paare.max())) + " pairs.",
                 "Part 2 Spigelman groups (0–II vs III–IV) × tissue: K1/K2 paired Wilcoxon (r_rb), K3/K4 Mann-Whitney (Cliff δ, > 0 = higher in III–IV), I = interaction (Δ adenoma − normal); BH over K1–K4 and separately for I.",
                 "Part 3 associations with Spigelman parameters: Spearman ρ or Mann-Whitney (Δ median) per tissue (normal, adenoma, Δ); BH per area × tissue × parameter; exploratory. '% L3' = % of lymphocytes incl. B-like cells."],
        "MAC": ["Table B – MAC panel, all statistics (supplement). Significant = q < 0.05 (BH within the family).",
                "Part 1 adenoma vs normal: paired Wilcoxon, r_rb with 95% bootstrap CI; families FA main lineages (main analysis), FB ratios, FC robust subsets (supplement), FC* descriptive subsets; run_dominiert = ≥ 80 % of the cells from one run. Main lineages and ratios (FA/FB): " + str(int(RM[(RM.variante == "Hauptanalyse") & RM.familie.str.startswith(("FA", "FB"))].n_paare.max())) + " pairs; subsets (FC/FC*): " + str(int(RM[(RM.variante == "Hauptanalyse") & RM.familie.str.startswith("FC")].n_paare.max())) + " pairs (without the projected run; with it only as sensitivity analysis, run_mac_run_sensitivity.sh).",
                "Part 2 Spigelman groups × tissue as for NK/T.",
                "Part 3 associations with Spigelman (MSP): Spearman or Mann-Whitney, BH per area × metric × tissue × parameter; p_innerhalb_run/bewertung = supplementary run diagnostics (permutation within runs); metric L = % leukocytes, K = % compartment, M = % macrophages."]}
TB = {"NK/T": (B1_nk, B2_nk, B3_nk), "MAC": (B1_mac, B2_mac, B3_mac)}
with pd.ExcelWriter(os.path.join(O, "Tabelle_A_Patientencharakteristik.xlsx"), engine="openpyxl") as xw:
    A_nk.to_excel(xw, sheet_name="A_NKT", index=False)
    pd.DataFrame({"Fußnote": [F_nk]}).to_excel(xw, sheet_name="A_NKT", index=False, startrow=len(A_nk) + 2)
    A_mac.to_excel(xw, sheet_name="A_MAC", index=False)
    pd.DataFrame({"Fußnote": [F_mac]}).to_excel(xw, sheet_name="A_MAC", index=False, startrow=len(A_mac) + 2)
for pn, (b1, b2, b3) in TB.items():
    fn = os.path.join(O, f"Tabelle_B_{pn.replace('/', '')}_Statistik.xlsx")
    with pd.ExcelWriter(fn, engine="openpyxl") as xw:
        pd.DataFrame({"Erläuterung": ERKL[pn]}).to_excel(xw, sheet_name="Erläuterung", index=False)
        b1.to_excel(xw, sheet_name="B1_Adenom_vs_normal", index=False)
        b2.to_excel(xw, sheet_name="B2_Spigelman_Gruppen", index=False)
        b3.to_excel(xw, sheet_name="B3_Assoziationen_Spigelman", index=False)
labels.relabel_workbook(os.path.join(O, "Tabelle_B_NKT_Statistik.xlsx"), os.path.join(O, "Tabelle_B_NKT_Statistik_labelled.xlsx"))
print(A_nk.to_string(index=False)); print(F_nk); print(A_mac.to_string(index=False))
