# NF_02 - NK/T final: Spigelman parameters x % of lymphocytes (denominator L3). Tests as SP_01.
# Main sample set and a variant without follicle-suspect samples (difference: without patients with one suspect sample).
# Outputs: NF_02_spigelman_L3.csv, NF_02_werte_je_spender.csv (internal).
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
KP = pd.read_csv(os.path.join(cfg.stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
PARAM = {"P1_summe": "spearman", "P2_stadium_III_IV": "mw", "P3_summe_papille": "spearman", "P4_max_score": "spearman",
         "P5_anzahl_polypen": "spearman", "P6_groesse_mm": "spearman", "P7_papillenadenom": "mw"}
W = pd.read_csv(os.path.join(H, "NF_01_je_probe.csv"), dtype={"spender": str})
FAM = pd.read_csv(os.path.join(H, "NF_01_kennwerte_familien.csv"))
EP = FAM[FAM.kennwert.str.contains("% L3")]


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


rows, jp = [], []
for var in ["Hauptanalyse", "ohne Follikel-Verdacht"]:
    d0 = W if var == "Hauptanalyse" else W[~W.follikel_verdacht]
    fol_sp = set(W.spender[W.follikel_verdacht])
    for k, fam in EP.itertuples(index=False):
        t = d0.pivot_table(index="spender", columns="ad", values=k, aggfunc="mean")
        reihen = {"normal": t.Ad0.dropna(), "Adenom": t.Ad1.dropna()}
        tt = t.dropna(subset=["Ad0", "Ad1"])
        if var != "Hauptanalyse":
            tt = tt[~tt.index.isin(fol_sp)]
        reihen["Δ Adenom − normal"] = (tt.Ad1 - tt.Ad0).round(9)
        for gw, s in reihen.items():
            s = s[s.index.isin(KP.index)]
            if var == "Hauptanalyse":
                for sp_, val in s.items():
                    jp.append(dict(spender=sp_, gewebe=gw, familie=fam, kennwert=k, wert=val))
            for par, art in PARAM.items():
                r = test(s.values, KP.loc[s.index, par].values.astype(float), art)
                if r:
                    rows.append(dict(variante=var, gewebe=gw, familie=fam, kennwert=k, parameter=par, test=art, **r))
T = pd.DataFrame(rows)
T["q_bh"] = np.nan
for _, idx in T.groupby(["variante", "gewebe", "familie", "parameter"]).groups.items():
    T.loc[idx, "q_bh"] = bh(T.loc[idx, "p"].values)
T.to_csv(os.path.join(H, "NF_02_spigelman_L3.csv"), index=False)
pd.DataFrame(jp).to_csv(os.path.join(H, "NF_02_werte_je_spender.csv"), index=False)
pd.set_option("display.width", 250)
h = T[(T.variante == "Hauptanalyse") & (T.parameter == "P1_summe")].sort_values("p")
print(h[["gewebe", "familie", "kennwert", "n", "effekt", "p", "q_bh"]].head(15).round(4).to_string(index=False))
print("Tests:", T.groupby("variante").size().to_dict(), "| q<0.05 main:", int(((T.variante == "Hauptanalyse") & (T.q_bh < 0.05)).sum()))
print(T[(T.variante == "Hauptanalyse") & (T.q_bh < 0.10)][["gewebe", "kennwert", "parameter", "n", "effekt", "p", "q_bh"]].round(4).to_string(index=False))
