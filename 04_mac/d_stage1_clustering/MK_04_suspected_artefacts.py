# MK_04 - suspicion patterns V1-V8 per cluster:
# flags only, no exclusion. Unweighted fractions.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
S1, RUNS, PROJECTED = cfg.mac_stage1()  # reference runs, or with --projected the run that is projected onto the reference solution
_os.chdir(S1)
import os, re, sys, glob, numpy as np, pandas as pd
V = cfg.DATA; A = cfg.stage("mac_base")
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import MK
E = pd.read_parquet("MK_01_ereignisse.parquet"); Q = pd.read_csv("MK_01_schwellen.csv").set_index("probe"); C = pd.read_csv("MK_03_cluster.csv")
S = pd.read_csv(cfg.ref("MAC_SPECTRA_V3"), index_col=0).loc[MK].values
SP = np.round(np.clip(S / S.max(axis=1, keepdims=True), 0, None), 4); nrm = SP / np.linalg.norm(SP, axis=1, keepdims=True); COS = pd.DataFrame(nrm @ nrm.T, index=MK, columns=MK)
AFS = ["CD1c", "CD206", "AR", "CD64", "BDCA2", "CD33", "CD14"]
qv = Q.loc[E.probe]; RAT = pd.DataFrame({m: E[m].values / qv[m].values for m in AFS})
zeilen = []
for r, X in E.groupby("run"):
    ix = X.index.values; X = X.reset_index(drop=True); Z = pd.read_csv(f"MK_02_run{r}_zuordnung.csv.gz"); assert (Z.ev.values == X.ev.values).all(); cl = Z.cluster.values
    ly = X.cd45_flowjo.values & (np.log10(np.clip(X["SSC-A"].values, 1, None)) <= Q.loc[X.probe, "ssc_grenze"].values); fsc_ly = np.median(X["FSC-A"].values[ly])
    rat = RAT.iloc[ix].reset_index(drop=True).groupby(cl).median()
    for _, c in C[C.run == r].iterrows():
        z = {m: c["z_" + m] for m in MK}
        v1 = c.mittl_pos >= .25 and c.fsc_a_median < .5 * fsc_ly
        v2l = [f"{m}↑ ({', '.join(n for n in MK if n != m and COS.loc[m, n] >= .5 and z[n] <= -1)}↓)" for m in MK if z[m] >= 2 and sum(1 for n in MK if n != m and COS.loc[m, n] >= .5 and z[n] <= -1) >= 2]
        v3 = sum(c["pos_" + m] >= .5 for m in AFS) >= 4 and c["pos_HLA-DR"] < .5
        v4l = [m for m in AFS if rat.loc[c.cluster, m] < -1]
        v5 = c.pos_CD45 < .5 and c.mittl_pos >= .25 and c.klasse != "Plasmazelle"
        v8 = .3 <= c.pos_Viability < .5
        fl = [k for k, b in [("V1 Aggregat", v1), ("V2 Spektral " + "; ".join(v2l), bool(v2l)), ("V3 AF", v3), ("V4 AF-Überabzug " + ",".join(v4l), len(v4l) >= 2),
                              ("V5 CD45-niedrig+Fremd", v5), ("V6 probenspezifisch", bool(c.probenspezifisch)), ("V7 Gruppe " + str(c.gruppen_cluster), isinstance(c.gruppen_cluster, str) and c.gruppen_cluster != ""),
                              ("V8 tot-nah", v8)] if b]
        top = sorted(MK, key=lambda m: -z[m])[:5]
        zeilen.append(dict(run=r, cluster=c.cluster, klasse=c.klasse, n_roh=c.n_roh, anteil_run_pct=100 * c.n_roh / len(X), n_spender_ge_1pct=c.n_spender_ge_1pct,
                           v1=v1, v2=bool(v2l), v3=v3, v4=len(v4l) >= 2, v5=v5, v6=bool(c.probenspezifisch), v7=isinstance(c.gruppen_cluster, str) and c.gruppen_cluster != "", v8=v8,
                           verdacht=" | ".join(fl), top_marker=", ".join(f"{m} {z[m]:.1f}" for m in top), pos_CD45=c.pos_CD45, pos_tot=c.pos_Viability, mittl_pos=c.mittl_pos,
                           fsc_rel_lymph=c.fsc_a_median / fsc_ly, ssc_a_median=c.ssc_a_median, af_median=c.af_median))
R = pd.DataFrame(zeilen); R.to_csv("MK_04_artefakt_verdacht.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
print("suspicion patterns (clusters / events):"); print(pd.DataFrame({k: [int(R[k].sum()), int(R.n_roh[R[k]].sum())] for k in ["v1", "v2", "v3", "v4", "v5", "v6", "v7", "v8"]}, index=["Cluster", "Ereignisse"]).to_string())
print("\nsuspicious clusters:"); print(R[R.verdacht != ""][["run", "cluster", "klasse", "n_roh", "anteil_run_pct", "n_spender_ge_1pct", "fsc_rel_lymph", "pos_CD45", "pos_tot", "verdacht", "top_marker"]].round(2).to_string(index=False))
