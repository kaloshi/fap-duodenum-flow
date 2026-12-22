# NF_02b - NK/T final: part C of SP_09 (NK markers on IE-TRM / non-IE / all CD8 Trm x Spigelman) with denominator L3. Otherwise identical to SP_09 (tests, BH per tissue x parameter x denominator).
# Self-check: rows "% der Population" must reproduce SP_09_C exactly.
# Additional variant without follicle-suspect samples. Outputs: NF_02b_C_spigelman.csv, NF_02b_C_werte_je_spender.csv.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
_os.chdir(cfg.stage("nkt_final"))
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

H = cfg.stage("nkt_final")
V = cfg.DATA
SPH = cfg.stage("nkt_spigelman")
TEST_MK = ["CD56", "CD94", "NKp44", "GranzymeB", "CD49a"]
PARAM = {"P1_summe": "spearman", "P2_stadium_III_IV": "mw", "P3_summe_papille": "spearman", "P4_max_score": "spearman",
         "P5_anzahl_polypen": "spearman", "P6_groesse_mm": "spearman", "P7_papillenadenom": "mw"}
KP = pd.read_csv(os.path.join(SPH, "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
IE = pd.read_csv(os.path.join(cfg.stage("nkt_spigelman_input"), "AN_24_je_probe.csv"), dtype={"spender": str})
IE["spender"] = IE.spender.str.zfill(4)
D = pd.read_csv(os.path.join(SPH, "SP_09_je_probe.csv"))
NF = pd.read_csv(os.path.join(H, "NF_01_je_probe.csv")).set_index("probe")
D["L3"] = D.probe.map(NF.L3)
assert D.L3.notna().all()
FOL = set(NF.index[NF.follikel_verdacht])
ALT = pd.read_csv(os.path.join(SPH, "SP_09_C_spigelman.csv"))


def test(y, x, art):
    ok = np.isfinite(y) & np.isfinite(x)
    y, x = y[ok], x[ok]
    if art == "spearman":
        if len(y) < 10 or np.ptp(y) == 0:
            return None
        r, p = spearmanr(x, y)
        return dict(n=len(y), effekt=float(r), p=float(p))
    a, b = y[x == 0], y[x == 1]
    if len(a) < 5 or len(b) < 5:
        return None
    p = mannwhitneyu(b, a, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue
    return dict(n=len(y), effekt=float(np.median(b) - np.median(a)), p=float(p))


W = {}
for pop in ["IE-TRM", "Nicht-IE CD8 TRM", "CD8 Trm gesamt"]:
    d0 = D[D.population == pop]
    for m in TEST_MK + ["NK3_ge1"]:
        W[(pop, m, "% der Population")] = d0.set_index("probe")[f"pct_{m}"]
        if m in TEST_MK:
            W[(pop, m, "% aller Lymphozyten (L3)")] = (100 * d0[f"npos_{m}"] / d0.L3).set_axis(d0.probe.values)
PR = IE.set_index("probe")[["spender", "gewebe"]]
RC, JP = [], []
for var in ["Hauptanalyse", "ohne Follikel-Verdacht"]:
    fol_sp = set(PR.loc[PR.index.isin(FOL), "spender"])
    for (pop, m, bz), v in W.items():
        d = PR.join(v.rename("v")).dropna(subset=["v"])
        if var != "Hauptanalyse":
            d = d[~d.index.isin(FOL)]
        t = d.pivot_table(index="spender", columns="gewebe", values="v", aggfunc="mean")
        reihen = {}
        if "normal" in t:
            reihen["normal"] = t["normal"].dropna()
        if "Adenom" in t:
            reihen["Adenom"] = t["Adenom"].dropna()
        if {"normal", "Adenom"} <= set(t.columns):
            tt = t.dropna(subset=["normal", "Adenom"])
            if var != "Hauptanalyse":
                tt = tt[~tt.index.isin(fol_sp)]
            reihen["Δ Adenom − normal"] = (tt.Adenom - tt.normal).round(9)
        for gw, s in reihen.items():
            s = s.round(9)
            s = s[s.index.isin(KP.index)]
            if var == "Hauptanalyse":
                for sp_, val in s.items():
                    JP.append(dict(spender=sp_, gewebe=gw, population=pop, marker=m, bezug=bz, wert=val))
            for par, art in PARAM.items():
                r = test(s.values, KP.loc[s.index, par].values.astype(float), art)
                if r:
                    RC.append(dict(variante=var, gewebe=gw, population=pop, marker=m, bezug=bz, parameter=par, test=art, **r))
RC = pd.DataFrame(RC)
RC["q_bh"] = np.nan
for _, idx in RC.groupby(["variante", "gewebe", "parameter", "bezug"]).groups.items():
    RC.loc[idx, "q_bh"] = bh(RC.loc[idx, "p"].values)
RC.to_csv(os.path.join(H, "NF_02b_C_spigelman.csv"), index=False)
pd.DataFrame(JP).to_csv(os.path.join(H, "NF_02b_C_werte_je_spender.csv"), index=False)
# self-check against SP_09_C (% of population)
a = RC[(RC.variante == "Hauptanalyse") & (RC.bezug == "% der Population")].merge(ALT[ALT.bezug == "% der Population"], on=["gewebe", "population", "marker", "parameter"])
assert len(a) == (ALT.bezug == "% der Population").sum() and np.allclose(a.p_x, a.p_y, rtol=0, atol=1e-12, equal_nan=True) and np.allclose(a.q_bh_x, a.q_bh_y, atol=1e-12, equal_nan=True)
print("self-check % of the population = SP_09_C:", len(a), "rows identical")
h = RC[(RC.variante == "Hauptanalyse") & (RC.bezug != "% der Population")].sort_values("p")
print(h[["gewebe", "population", "marker", "parameter", "n", "effekt", "p", "q_bh"]].head(8).round(4).to_string(index=False))
