"""Collect all NK/T Spigelman associations with q < 0.05 together with the values per patient (used by NF_07 and ADD_03).

Not collected: SP_01 tests of gated populations and of fractions with denominators other than L3; they are listed in table B of ES_03."""
import os

import numpy as np
import pandas as pd


def collect(H, SPH, AF, NF):
    """H: nkt_final, SPH: nkt_spigelman, AF: nkt_analysis stage folder; NF: table NF_01_je_probe. Returns a list of dicts."""
    NB = NF.copy()
    NB["gewebe"] = np.where(NB.ad == "Ad0", "normal", "Adenom")
    TR = []  # (source, tissue, readout, parameter, test, q, p, n, effect, values per donor (Series), note)


    def reihe_aus_proben(col, gw):
        t = NB.pivot_table(index="spender", columns="gewebe", values=col, aggfunc="mean")
        if gw == "Δ Adenom − normal":
            return (t.Adenom - t.normal).dropna().round(9)
        return t[gw].dropna()


    S1 = pd.read_csv(os.path.join(SPH, "SP_01_alle_tests.csv"))
    MAP1 = {"ie_pct_trm": "IE-TRM (% CD8 Trm)", "ie_pct_T": "IE-TRM (% T)"}
    A04 = pd.read_csv(os.path.join(AF, "AN_04_anteile_je_probe.csv")).set_index("probe")
    TOP = pd.read_csv(os.path.join(AF, "AN_03_metacluster_pos_pct.csv"), index_col=0).top_probe_anteil
    for _, r in S1[(S1.q_bh < 0.05) & S1.bereich.isin(["IE-TRM", "Metacluster"])].iterrows():
        if r.bereich == "IE-TRM":
            w, lab, hin = reihe_aus_proben(MAP1[r.groesse], r.gewebe), MAP1[r.groesse], ""
        else:
            NB["_mc"] = NB.probe.map(A04[r.groesse])
            w, lab, hin = reihe_aus_proben("_mc", r.gewebe), f"Metacluster {r.groesse} (% of CD3+ or CD3− cells)", ("cluster mostly from one sample -> nicht interpretieren" if TOP[r.groesse] >= 50 else "")
        TR.append(dict(quelle="SP_01", gewebe=r.gewebe, kennwert=lab, parameter=r.parameter, test=r.test, n=int(r.n), effekt=r.effekt, p=r.p, q=r.q_bh, werte=w, hinweis=hin))
    N2 = pd.read_csv(os.path.join(H, "NF_02_spigelman_L3.csv"))
    for _, r in N2[(N2.variante == "Hauptanalyse") & (N2.q_bh < 0.05)].iterrows():
        TR.append(dict(quelle="NF_02 (% L3)", gewebe=r.gewebe, kennwert=r.kennwert, parameter=r.parameter, test=r.test, n=int(r.n), effekt=r.effekt, p=r.p, q=r.q_bh,
                       werte=reihe_aus_proben(r.kennwert, r.gewebe), hinweis=""))
    N2b = pd.read_csv(os.path.join(H, "NF_02b_C_spigelman.csv"))
    W2b = pd.read_csv(os.path.join(H, "NF_02b_C_werte_je_spender.csv"), dtype={"spender": str})
    for _, r in N2b[(N2b.variante == "Hauptanalyse") & (N2b.q_bh < 0.05)].iterrows():
        w = W2b[(W2b.gewebe == r.gewebe) & (W2b.population == r.population) & (W2b.marker == r.marker) & (W2b.bezug == r.bezug)].set_index("spender").wert
        TR.append(dict(quelle="NF_02b (SP_09 C, L3)", gewebe=r.gewebe, kennwert=f"{r.marker}+ {r.population} ({r.bezug})", parameter=r.parameter, test=r.test, n=int(r.n),
                       effekt=r.effekt, p=r.p, q=r.q_bh, werte=w, hinweis="n nur Spender mit ≥ 30 IE-TRM"))
    Z4 = pd.read_csv(os.path.join(SPH, "SP_11_Z4_spigelman.csv"))
    WZ = pd.read_csv(os.path.join(SPH, "SP_11_Z4_werte_je_spender.csv"), dtype={"spender": str})
    WZ["spender"] = WZ.spender.str.zfill(4)
    for _, r in Z4[Z4.q_bh < 0.05].iterrows():
        w = WZ[(WZ.gewebe == r.gewebe) & (WZ.population == r.population) & (WZ.marker == r.marker)].set_index("spender").wert
        TR.append(dict(quelle="SP_11 (Expression z)", gewebe=r.gewebe, kennwert=f"{r.marker} auf {r.population} (Expression, z)", parameter=r.parameter, test="spearman", n=int(r.n),
                       effekt=r.rho, p=r.p, q=r.q_bh, werte=w, hinweis="Expressionsebene, explorativ"))
    Q14 = pd.read_csv(os.path.join(SPH, "SP_14_C_spigelman.csv"))
    W14 = pd.read_csv(os.path.join(SPH, "SP_14_C_werte_je_spender.csv"), dtype={"spender": str})
    W14["spender"] = W14.spender.str.zfill(4)
    for _, r in Q14[Q14.q_bh < 0.05].iterrows():
        w = W14[(W14.gewebe == r.gewebe) & (W14.bezug == r.bezug) & (W14.kennwert == r.kennwert)].set_index("spender").wert
        TR.append(dict(quelle="SP_14 (CD94-Zerlegung)", gewebe=r.gewebe, kennwert=f"{r.kennwert}", parameter=r.parameter, test="spearman", n=int(r.n),
                       effekt=r.rho, p=r.p, q=r.q_bh, werte=w, hinweis="ergänzende CD94-Zerlegung"))
    return TR
