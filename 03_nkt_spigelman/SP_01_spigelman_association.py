# SP_01 - Spigelman parameters x NK/T endpoints (exploratory).
# Inputs from SP_00 (stage nkt_spigelman_input).
# Clinical table: FAP_REF_CLINICAL_XLSX (sheet Spigelman, header in row 2; config/clinical_spigelman_columns.txt).
# Parameters P1-P7 per patient; tissue normal / adenoma / difference adenoma - normal; Spearman (asymptotic, n >= 10) or Mann-Whitney (asymptotic, continuity correction, >= 5 per group).
# BH per area x tissue x parameter; main family P1 in normal mucosa; sensitivity S3 for P1 (without imputed records).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_spigelman"))
import os
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import spearmanr, mannwhitneyu, kruskal, fisher_exact

H = cfg.stage("nkt_spigelman")
A = cfg.stage("nkt_spigelman_input")
KLINIK = cfg.ref("CLINICAL_XLSX")

# read the clinical table (cached formula values), donor code as text
ws = openpyxl.load_workbook(KLINIK, read_only=True, data_only=True)["Spigelman"]
zeilen = list(ws.iter_rows(min_row=2, values_only=True))
kopf = list(zeilen[0])
K = pd.DataFrame([r for r in zeilen[1:] if r[0] is not None], columns=kopf)
K["ID"] = K["ID"].astype(str).str.strip().str.zfill(4)
assert K["ID"].str.fullmatch(r"\d{4}").all() and K["ID"].is_unique

def zahl(s):
    return pd.to_numeric(s, errors="coerce")

pap = K[["Papille: Größe (mm)", "Papille: Pkt. Histologie", "Papille: Pkt. Dysplasie"]].notna().any(axis=1)
KP = pd.DataFrame({
    "spender": K["ID"],
    "P1_summe": zahl(K["Summe (ohne Papille)"]),
    "P2_stadium_III_IV": K["Stadium (ohne Papille)"].isin(["III", "IV"]).astype(int),
    "P3_summe_papille": zahl(K["Summe inkl. Papille"]),
    "P4_max_score": zahl(K["Max.-Score (berechnet o. Brief)"]),
    "P5_anzahl_polypen": zahl(K["Anzahl Duodenalpolypen"]),
    "P6_groesse_mm": zahl(K["Größe max. (mm)"]),
    "P7_papillenadenom": pap.astype(int),
    "stadium": K["Stadium (ohne Papille)"].astype(str),
    "histologie": K["Histologie"].astype(str),
    "dysplasie": K["Dysplasie"].astype(str),
}).set_index("spender")
# rows with imputed values (yellow cells) for S3, read from the fill colour
wsf = openpyxl.load_workbook(KLINIK, data_only=True)["Spigelman"]
gelb = set()
for r in range(3, wsf.max_row + 1):
    v = wsf.cell(r, 1).value
    if v is None:
        continue
    for c in range(1, wsf.max_column + 1):
        f = wsf.cell(r, c).fill
        if f is not None and f.fill_type and f.fgColor.rgb == "FFFFFF00":
            gelb.add(str(v).strip().zfill(4))
KP["annahme_gelb"] = KP.index.isin(gelb).astype(int)
KP.to_csv(os.path.join(H, "SP_01_klinik_je_spender.csv"))

PARAM = {"P1_summe": "spearman", "P2_stadium_III_IV": "mw", "P3_summe_papille": "spearman", "P4_max_score": "spearman",
         "P5_anzahl_polypen": "spearman", "P6_groesse_mm": "spearman", "P7_papillenadenom": "mw"}

# samples and endpoints
P = pd.read_csv(os.path.join(A, "AN_02_proben.csv"), dtype={"spender": str})
P["spender"] = P.spender.str.zfill(4)
P["gewebe"] = P.ad.map({"Ad0": "normal", "Ad1": "Adenom"})
P = P.set_index("probe")
B = {}
B["Populationen (FINAL_K)"] = pd.read_csv(os.path.join(A, "AN_05_populationen_je_probe.csv")).set_index("probe").drop(columns=["n", "n_T", "n_N"])
B["Sublinien-Abundanz (% Lin−)"] = pd.read_csv(os.path.join(A, "AN_14_abundanz_je_probe.csv")).set_index("probe")
I = pd.read_csv(os.path.join(A, "AN_11_ilc_je_probe.csv"))
B["ILC (FINAL_K, streng CD3−)"] = I[I.fassung == "FINAL_K"].set_index("probe").drop(columns=["fassung", "n_lin", "n_ilc"])
cl = pd.read_csv(os.path.join(A, "AN_04_ad0_ad1_cluster.csv")).cluster.tolist()
B["Metacluster"] = pd.read_csv(os.path.join(A, "AN_04_anteile_je_probe.csv")).set_index("probe")[cl]
E = pd.read_csv(os.path.join(A, "AN_15_kennwerte_je_probe.csv"))
mk = [c for c in E.columns if c not in ("probe", "sublinie", "n")]
X = E.melt(id_vars=["probe", "sublinie"], value_vars=mk)
X["g"] = X.sublinie + " | " + X.variable
B["Expression je Sublinie"] = X.pivot_table(index="probe", columns="g", values="value")
B["IE-TRM"] = pd.read_csv(os.path.join(A, "AN_24_je_probe.csv")).set_index("probe")[["ie_pct_trm", "ie_pct_T", "trm_pct_T"]]

HAUPT = [("Populationen (FINAL_K)", "T_CD8_TRM_CD69_CD103"), ("Populationen (FINAL_K)", "N_CD69_CD103"),
         ("ILC (FINAL_K, streng CD3−)", "ILC NKp44− CRTH2− (ILC1/ILC3 NKp44−)"),
         ("ILC (FINAL_K, streng CD3−)", "Anteil NKp44− CRTH2− an ILC"), ("ILC (FINAL_K, streng CD3−)", "ILC gesamt")]

def test(y, x, art):
    ok = np.isfinite(y) & np.isfinite(x)
    y, x = y[ok], x[ok]
    if art == "spearman":
        if len(y) < 10 or np.ptp(y) == 0:
            return None
        r, p = spearmanr(x, y)
        return dict(n=len(y), n_a=np.nan, n_b=np.nan, effekt=float(r), median_a=np.nan, median_b=np.nan, p=float(p))
    a, b = y[x == 0], y[x == 1]
    if len(a) < 5 or len(b) < 5:
        return None
    p = mannwhitneyu(b, a, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue
    return dict(n=len(y), n_a=len(a), n_b=len(b), effekt=float(np.median(b) - np.median(a)), median_a=float(np.median(a)), median_b=float(np.median(b)), p=float(p))

def werte_je_gewebe(v, meta, gew):
    if gew == "Δ Adenom − normal":
        t = pd.DataFrame({"v": v, "sp": meta.spender, "gew": meta.gewebe}).pivot_table(index="sp", columns="gew", values="v", aggfunc="mean")
        if not {"normal", "Adenom"} <= set(t.columns):
            return pd.Series(dtype=float)
        t = t.dropna(subset=["normal", "Adenom"])
        return t.Adenom - t.normal
    m = meta.gewebe == gew
    d = pd.DataFrame({"v": v[m], "sp": meta.spender[m]}).dropna(subset=["v"])
    return d.groupby("sp").v.mean()

GEWEBE = ["normal", "Adenom", "Δ Adenom − normal"]
rows = []
sens = []
for bereich, D in B.items():
    D = D.reindex(D.index.intersection(P.index))
    meta = P.loc[D.index]
    for g in D.columns:
        v = D[g].astype(float)
        for gew in GEWEBE:
            s = werte_je_gewebe(v, meta, gew)
            s = s[s.index.isin(KP.index)]
            for par, art in PARAM.items():
                r = test(s.values, KP.loc[s.index, par].values.astype(float), art)
                if r:
                    rows.append(dict(bereich=bereich, groesse=g, gewebe=gew, parameter=par, test=art, **r))
            # sensitivity for P1 only
            varianten = {"S0 Hauptanalyse": s}
            varianten["S3 ohne Annahme-Zeilen"] = s[~s.index.isin(gelb)]
            for sname, ss in varianten.items():
                r = test(ss.values, KP.loc[ss.index, "P1_summe"].values.astype(float), "spearman")
                if r:
                    sens.append(dict(bereich=bereich, groesse=g, gewebe=gew, variante=sname, n=r["n"], rho=r["effekt"], p=r["p"]))

T = pd.DataFrame(rows)
T["q_bh"] = np.nan
for _, idx in T.groupby(["bereich", "gewebe", "parameter"]).groups.items():
    T.loc[idx, "q_bh"] = bh(T.loc[idx, "p"].values)
T["hauptfamilie"] = [((b, g) in HAUPT) and gw == "normal" and pa == "P1_summe" for b, g, gw, pa in zip(T.bereich, T.groesse, T.gewebe, T.parameter)]
T["q_haupt"] = np.nan
T.loc[T.hauptfamilie, "q_haupt"] = bh(T.loc[T.hauptfamilie, "p"].values)
T = T.sort_values(["parameter", "gewebe", "bereich", "p"])
T.to_csv(os.path.join(H, "SP_01_alle_tests.csv"), index=False)
S = pd.DataFrame(sens)
S.to_csv(os.path.join(H, "SP_01_sensitivitaet_P1.csv"), index=False)

U = T.groupby(["parameter", "gewebe", "bereich"]).agg(tests=("p", "size"), p_unter_005=("p", lambda x: int((x < 0.05).sum())),
                                                    erwartet_zufall=("p", lambda x: round(0.05 * len(x), 1)),
                                                    q_unter_005=("q_bh", lambda x: int((x < 0.05).sum())), kleinstes_q=("q_bh", "min")).reset_index()
U.to_csv(os.path.join(H, "SP_01_uebersicht.csv"), index=False)

# descriptive: confounding by sex and run, coverage
SX = pd.read_csv(os.path.join(A, "AN_24_geschlecht_je_spender.csv"), dtype=str).set_index("spender").sex
run_sp = P.groupby("spender").run.first()
sp_flow = set(P.spender)
DK = KP.loc[KP.index.isin(sp_flow)].copy()
DK["sex"] = DK.index.map(SX)
DK["run"] = DK.index.map(run_sp)
besch = []
w, m = DK[DK.sex == "w"].P1_summe, DK[DK.sex == "m"].P1_summe
besch.append(dict(pruefung="P1 Summe w vs m (Mann-Whitney)", n=f"w {len(w)} / m {len(m)}", wert=f"Median w {w.median()} / m {m.median()}",
                  p=mannwhitneyu(w, m, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue))
tab = pd.crosstab(DK.sex, DK.P2_stadium_III_IV)
besch.append(dict(pruefung="Stadium III–IV vs 0–II × Geschlecht (Fisher)", n=str(tab.values.tolist()), wert="", p=fisher_exact(tab.values)[1]))
gr = [g.P1_summe.values for _, g in DK.groupby("run")]
besch.append(dict(pruefung="P1 sum by run (Kruskal-Wallis)", n=str(DK.groupby("run").size().to_dict()), wert=str(DK.groupby("run").P1_summe.median().to_dict()), p=kruskal(*gr).pvalue))
besch.append(dict(pruefung="flow donors without Spigelman data", n=str(len(sp_flow - set(KP.index))), wert=",".join(sorted(sp_flow - set(KP.index))), p=np.nan))
besch.append(dict(pruefung="Spigelman ohne Flow", n=str(len(set(KP.index) - sp_flow)), wert=",".join(sorted(set(KP.index) - sp_flow)), p=np.nan))
besch.append(dict(pruefung="Stadien (Flow-Spender)", n=str(len(DK)), wert=str(DK.stadium.value_counts().to_dict()), p=np.nan))
besch.append(dict(pruefung="Histologie (Flow-Spender)", n=str(len(DK)), wert=str(DK.histologie.value_counts().to_dict()), p=np.nan))
besch.append(dict(pruefung="Dysplasie (Flow-Spender)", n=str(len(DK)), wert=str(DK.dysplasie.value_counts().to_dict()), p=np.nan))
besch.append(dict(pruefung="Annahme-Zeilen (gelb)", n=str(len(gelb)), wert=",".join(sorted(gelb)), p=np.nan))
pd.DataFrame(besch).to_csv(os.path.join(H, "SP_01_beschreibend.csv"), index=False)

pd.set_option("display.width", 250, "display.max_colwidth", 70, "display.max_rows", 400)
print(pd.DataFrame(besch).to_string(index=False))
print("\ntests in total:", len(T))
print("\nHauptfamilie (P1, normal):")
print(T[T.hauptfamilie][["groesse", "n", "effekt", "p", "q_haupt"]].round(4).to_string(index=False))
print("\noverview (sum per parameter x tissue):")
print(T.groupby(["parameter", "gewebe"]).agg(tests=("p", "size"), p005=("p", lambda x: int((x < 0.05).sum())), erwartet=("p", lambda x: round(0.05 * len(x), 1)),
                                          q005=("q_bh", lambda x: int((x < 0.05).sum())), q_min=("q_bh", "min")).round(3).to_string())
print("\nAll tests with q < 0.10:")
print(T[T.q_bh < 0.10].sort_values("q_bh")[["parameter", "gewebe", "bereich", "groesse", "n", "effekt", "p", "q_bh"]].round(4).to_string(index=False))
