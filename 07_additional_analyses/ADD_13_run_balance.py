# ADD_13 - balance of the patients between the acquisition runs, and Spigelman sum by sex and run, for both panels (descriptive; no adjustment for multiple testing).
# Why: run is not adjusted for in the tests. Both samples of a patient were measured in the same run, so runs cannot create a difference between adenoma and normal mucosa; for comparisons
# BETWEEN patients (Spigelman, age) an unequal distribution of age, sex or severity over the runs would be a confounder.
# Tests: age by run and Spigelman sum by run: Kruskal-Wallis; sex by run: exact Fisher-Freeman-Halton test (complete enumeration); Spigelman sum by sex: Mann-Whitney U (asymptotic, continuity correction).
# One value per patient; patients = those of the main analysis of each panel. Output: ADD_13_run_balance.csv (test statistics only, no values of patients)
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import os
from math import comb
import numpy as np, pandas as pd
from scipy.stats import kruskal, mannwhitneyu
OUT = os.path.join(cfg.stage("additional"), "run_balance"); os.makedirs(OUT, exist_ok=True); z4 = lambda s: s.astype(str).str.strip().str.zfill(4); SP = {"spender": str}
AL = pd.read_excel(cfg.ref("AGE_TABLE"), sheet_name="Alter", dtype={"Pseudonym_ID": str}, usecols=["Pseudonym_ID", "Alter_bei_Entnahme_Jahre"]); AL.index = z4(AL.Pseudonym_ID); assert not AL.index.duplicated().any()
SX = pd.read_csv(os.path.join(cfg.stage("nkt_analysis"), "AN_24_geschlecht_je_spender.csv"), dtype=str); SX.index = z4(SX.spender); assert not SX.index.duplicated().any()


def ffh(w, m):
    """Exact Fisher-Freeman-Halton test for a 2 x k table: probability of all tables with the same margins that are at most as likely as the observed one."""
    n = [a + b for a, b in zip(w, m)]; ziel = sum(w); gew = {(0,): 1}; T = {0: [1]}   # T: women placed so far -> weights of all partial tables
    for k in n:
        N = {}
        for s, L in T.items():
            for i in range(min(k, ziel - s) + 1): N.setdefault(s + i, []).extend(x * comb(k, i) for x in L)
        T = N
    obs = 1
    for a, k in zip(w, n): obs *= comb(k, a)
    return sum(x for x in T[ziel] if x <= obs) / comb(sum(n), ziel)   # integers, therefore no rounding in the comparison


R = []
for pn, st, f, kl in (("NK/T", "nkt_final", "NF_01_je_probe.csv", ("nkt_spigelman", "SP_01_klinik_je_spender.csv")), ("MAC", "mac_adenoma", "MAN_01_je_probe.csv", ("mac_spigelman", "MSP_01_klinik_je_spender.csv"))):
    D = pd.read_csv(os.path.join(cfg.stage(st), f), dtype=SP); D = D[D.kleine_probe.eq(False)] if "kleine_probe" in D else D; D["sp"] = z4(D.spender); assert (D.groupby("sp").run.nunique() == 1).all(), "a patient was measured in two runs"
    P = D.drop_duplicates("sp").set_index("sp")[["run"]]; K = pd.read_csv(os.path.join(cfg.stage(kl[0]), kl[1]), dtype=SP); K.index = z4(K.spender)
    P["age"] = AL.Alter_bei_Entnahme_Jahre.astype(float).reindex(P.index); P["sex"] = SX.sex.reindex(P.index); P["sum"] = K.P1_summe.astype(float).reindex(P.index)
    for c in ("age", "sum"):
        d = P.dropna(subset=[c]); h, p = kruskal(*[g[c] for _, g in d.groupby("run")]); R.append(dict(panel=pn, comparison=f"{'age' if c == 'age' else 'Spigelman sum'} by run", test="Kruskal-Wallis", n=len(d), missing=len(P) - len(d), statistic=h, p=p))
    d = P[P.sex.isin(["w", "m"])]; t = pd.crosstab(d.sex, d.run).reindex(["w", "m"], fill_value=0); R.append(dict(panel=pn, comparison="sex by run", test="Fisher-Freeman-Halton, exact", n=len(d), missing=len(P) - len(d), statistic=np.nan, p=ffh(t.loc["w"].tolist(), t.loc["m"].tolist())))
    d = d.dropna(subset=["sum"]); u, p = mannwhitneyu(d["sum"][d.sex == "w"], d["sum"][d.sex == "m"], alternative="two-sided", method="asymptotic", use_continuity=True); R.append(dict(panel=pn, comparison="Spigelman sum by sex", test="Mann-Whitney U", n=len(d), missing=len(P) - len(d), statistic=u, p=p))
R = pd.DataFrame(R); R.to_csv(os.path.join(OUT, "ADD_13_run_balance.csv"), index=False); print(R.to_string(index=False))
