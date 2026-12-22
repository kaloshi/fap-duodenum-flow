# MS_05a - compartments from the analyst assignment of the metaclusters and two-component Gaussian mixture thresholds per run, compartment and marker
# with T/NK cells as reference; writes MS_00c_eingang.parquet (pos_* = mixture threshold, columns meta20, gruppe_nutzer, komp) and MS_05a_schwellen.csv.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_stage2_reference"))
import os, sys, numpy as np, pandas as pd
from sklearn.mixture import GaussianMixture
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import MK
D = pd.read_parquet("MS_00_eingang.parquet"); C = pd.read_csv("MS_02_cluster.csv.gz"); assert (C.ev.values == D.ev.values).all() and (C.probe.values == D.probe.values).all()
ZU = cfg.decision("mac_metaclusters.yml")["groups"]
D["meta20"] = C.meta20.values; D["gruppe_nutzer"] = D.meta20.map(ZU); assert D.gruppe_nutzer.notna().all()
D["komp"] = np.select([D.gruppe_nutzer.isin(["B", "Plasma"]), D.gruppe_nutzer.isin(["Makrophagen", "Myeloid", "klein HLA-DR+CD39+CD68+"])], ["B", "Myeloid"], D.gruppe_nutzer)
MK_B = ["CD19", "CD24", "CD27", "CD38", "IgM", "IgD", "IgA", "CD138", "HLA-DR", "CD11c", "CXCR3", "PD-L1"]
MK_M = ["CD14", "CD16", "CD11b", "CD11c", "CD33", "CD64", "CD68", "CD163", "CD206", "VSIG4", "CD1c", "CD1a", "CD141", "BDCA2", "CD123", "HLA-DR", "CD86", "AR"]
MK_REP = ["CD19", "CD138", "IgD", "IgA", "CD64", "CD68", "CD33", "CD14", "CD11b", "CD206", "CD163", "CD1c", "CD16"]   # Kreuzreparatur
rng = np.random.default_rng(0); zeilen = []
for c in MK: D["pos_" + c] = False
for r in cfg.runs("mac_reference"):
    T = np.flatnonzero((D.run.values == r) & (D.komp.values == "T/NK"))
    for komp, mk in (("B", MK_B + MK_REP), ("Myeloid", MK_M + MK_REP + ["CD19", "CD24", "CD27", "CD38", "IgM"])):
        I = np.flatnonzero((D.run.values == r) & (D.komp.values == komp)); ref = rng.choice(T, min(len(I), len(T)), replace=False)
        for m in sorted(set(mk)):
            x = D["as_" + m].values; xx = np.r_[x[I], x[ref]].reshape(-1, 1)
            g = GaussianMixture(2, random_state=0).fit(xx); mu = g.means_.ravel(); o = np.argsort(mu); sd = np.sqrt(g.covariances_.ravel())
            if (mu[o[1]] - mu[o[0]]) < np.sqrt((sd[0] ** 2 + sd[1] ** 2) / 2):
                s = float(np.quantile(x[ref], .99)); art = "q99 T/NK (ein Gipfel)"
            else:
                grid = np.linspace(mu[o[0]], mu[o[1]], 400).reshape(-1, 1); pp = g.predict_proba(grid)[:, o[1]]; s = float(grid[np.argmax(pp >= .5), 0]); art = "GMM"
            D.loc[D.index[I], "pos_" + m] = x[I] > s
            zeilen.append(dict(run=r, komp=komp, marker=m, schwelle=s, art=art, pos_pct=100 * np.mean(x[I] > s), pos_T_pct=100 * np.mean(x[ref] > s)))
S = pd.DataFrame(zeilen); S.to_csv("MS_05a_schwellen.csv", index=False); D.to_parquet("MS_00c_eingang.parquet", index=False)
pd.set_option("display.width", 200)
print(D.groupby("gruppe_nutzer").size().to_string()); print(S.groupby(["komp", "marker"])[["pos_pct", "pos_T_pct"]].median().round(1).to_string()); print(S.art.value_counts().to_string())
