# MSP_03 - run diagnostics of the Spigelman associations (additional, not pre-specified).
# The run is NOT regressed out. (a) number of runs with detection, (b) permutation test within runs (|Spearman rho|, 20,000 permutations, seed 20261113).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_spigelman"))
import os
import numpy as np
import pandas as pd
from scipy.stats import rankdata

H = cfg.stage("mac_spigelman")
os.chdir(H)
B_PERM = 20000
R = pd.read_csv("MSP_02_robustheit.csv")
W = pd.read_csv("MSP_01_werte_je_spender.csv", dtype={"spender": str})
KP = pd.read_csv("MSP_01_klinik_je_spender.csv", dtype={"spender": str}).set_index("spender")
RUN = pd.read_csv("MSP_01_proben.csv", dtype={"spender": str}).drop_duplicates("spender").set_index("spender").run

def rho(a, b):
    a = a - a.mean(axis=-1, keepdims=True); b = b - b.mean()
    return (a * b).sum(axis=-1) / np.sqrt((a * a).sum(axis=-1) * (b * b).sum())

rng = np.random.default_rng(20261113)
out = []
for _, r in R.iterrows():
    w = W[(W.bereich == r.bereich) & (W.metrik == r.metrik) & (W.endpunkt == r.endpunkt) & (W.gewebe == r.gewebe)].set_index("spender").wert
    d = pd.DataFrame({"y": w, "x": KP.reindex(w.index)[r.parameter], "run": RUN.reindex(w.index)}).dropna().sort_index()
    assert len(d) == r.n, (r.endpunkt, len(d), r.n)
    rx, ry = rankdata(d.x.values), rankdata(d.y.values)
    obs = rho(rx[None, :], ry)[0]
    idx = np.tile(np.arange(len(d)), (B_PERM, 1))
    for k in d.run.unique():
        pos = np.flatnonzero(d.run.values == k)
        perm = np.argsort(rng.random((B_PERM, len(pos))), axis=1)
        idx[:, pos] = pos[perm]
    pr = rho(rx[idx], ry)
    p = (1 + np.sum(np.abs(pr) >= abs(obs) - 1e-12)) / (1 + B_PERM)
    nz = d[d.y != 0].run.nunique()
    out.append(dict(rho_raenge=obs, p_innerhalb_run=p, runs_gesamt=d.run.nunique(), runs_mit_nachweis=nz,
                    run_getragen_verdacht=bool(p >= 0.10 or nz <= 3)))
D = pd.concat([R, pd.DataFrame(out)], axis=1)
D["bewertung"] = np.select(
    [D.q >= 0.10, D.nullinflationiert_posthoc & D.run_getragen_verdacht, D.nullinflationiert_posthoc, D.run_getragen_verdacht, ~D.tragfaehig_vorab, D.tragfaehig],
    ["kein Treffer (q ≥ 0,10)", "überwiegend Nullwerte + run-getragen (Verdacht)", "überwiegend Nullwerte", "run-getragen (Verdacht)", "Vorab-Kriterium verfehlt", "Hinweis, robust innerhalb der Runs"], "")
D.to_csv("MSP_03_run_diagnose.csv", index=False)
pd.set_option("display.width", 250)
X = D[D.q < 0.10].sort_values("p")
print(X[["bereich", "metrik", "gewebe", "parameter", "endpunkt", "n", "effekt", "q", "anteil_null", "runs_mit_nachweis", "p_innerhalb_run", "bewertung"]].round(4).to_string(index=False))
print("\nrating (q < 0.10):"); print(X.bewertung.value_counts().to_string())
print("\nHauptfamilien:"); print(D[D.hauptfamilie.notna()][["hauptfamilie", "endpunkt", "effekt", "p", "q", "p_innerhalb_run", "runs_mit_nachweis"]].round(4).to_string(index=False))
