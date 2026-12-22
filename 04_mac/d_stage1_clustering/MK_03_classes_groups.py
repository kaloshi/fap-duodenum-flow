# MK_03 - cluster classes (UNWEIGHTED fractions) and counts per sample (weighted),
# flags for sample-specific clusters and for the suspicion groups A1-A3/B1-B2. Groups are not excluded automatically; the analyst decides.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
S1, RUNS, PROJECTED = cfg.mac_stage1()  # reference runs, or with --projected the run that is projected onto the reference solution
_os.chdir(S1)
import os, re, sys, glob, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.path import Path
V = cfg.DATA; A = cfg.stage("mac_base")
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import lese, MK
E = pd.read_parquet("MK_01_ereignisse.parquet"); Q = pd.read_csv("MK_01_schwellen.csv").set_index("probe")
GR = cfg.decision("mac_suspicion_groups.yml")["groups"]
GN = [g["id"] for g in GR]; NOVIA = [m for m in MK if m != "Viability"]
# --- group membership per event (lymphocytes = CD45+ in the manual gate, log10 SSC-A <= SSC limit; polygon in asinh/6000 on WS_F1 with first-order correction as drawn)
spalten = sorted({c for g in GR for c in [g["x"], g["y"]] + [k["quelle"] for k in g["korrektur_beim_zeichnen"]]})
GM = {g: np.zeros(len(E), bool) for g in GN}; lymph = np.zeros(len(E), bool); spender = pd.Series("", index=E.index)
for probe, idx in E.groupby("probe").indices.items():
    r = int(probe[1]); w = probe.split("_")[1]; f = glob.glob(os.path.join(V, f"MAC_Run_{r}_entmischt/FCS/WS_F1/{w} *.fcs")); assert len(f) == 1
    m = re.search(r"ID(\d{4})", os.path.basename(f[0])); spender.iloc[idx] = m.group(1) if m else probe   # only for counting, never written
    W = lese(f[0])[spalten].iloc[E.ev.values[idx]].reset_index(drop=True)
    ly = E.cd45_flowjo.values[idx] & (np.log10(np.clip(E["SSC-A"].values[idx], 1, None)) <= Q.loc[probe, "ssc_grenze"]); lymph[idx] = ly
    for g in GR:
        x = W[g["x"]].values.copy(); y = W[g["y"]].values.copy()
        for k in g["korrektur_beim_zeichnen"]:
            if k["ziel"] == g["x"]: x -= k["k"] * W[k["quelle"]].values
            if k["ziel"] == g["y"]: y -= k["k"] * W[k["quelle"]].values
        GM[g["id"]][idx] = ly & Path(np.array(g["polygon_asinh"])).contains_points(np.column_stack([np.arcsinh(x / 6000), np.arcsinh(y / 6000)]))
for g in GN: E["grp_" + g] = GM[g]
E["lymph"] = lymph
# --- positive per event
qv = Q.loc[E.probe]
POS = pd.DataFrame({m: E[m].values > qv[m].values for m in MK})
ls = np.log10(np.clip(E["SSC-A"].values, 1, None))
# dead = inside the manual gate "LD" (MH_02, applied to all events); replaces the viability threshold
LDF = pd.read_parquet("MH_02_ld_ereignisse.parquet"); assert (LDF.probe.values == E.probe.values).all() and (LDF.ev.values == E.ev.values).all()
POS["Viability"] = LDF.ld.values
alle_cl, alle_pr, zuo = [], [], []
fig_h = {}
for r, X in E.groupby("run"):
    ix = X.index.values; X = X.reset_index(drop=True); P = POS.iloc[ix].reset_index(drop=True)
    Z = pd.read_csv(f"MK_02_run{r}_zuordnung.csv.gz"); assert (Z.ev.values == X.ev.values).all() and (Z.probe.values == X.probe.values).all()
    cof = pd.read_csv(f"MK_02_run{r}_kofaktoren.csv", index_col=0).kofaktor; cl = Z.cluster.values
    T = pd.DataFrame({m: np.arcsinh(X[m].values / cof[m]) for m in MK})
    med = T.groupby(cl).median(); iqr = T.quantile(.75) - T.quantile(.25); zz = (med - T.median()) / T.std()
    S = pd.DataFrame(index=med.index); S.index.name = "cluster"
    S["n_roh"] = pd.Series(cl).value_counts().sort_index().values
    S["n_gewichtet"] = pd.Series(X.gewicht.values).groupby(cl).sum().values
    S["n_im_cd45_gate"] = pd.Series(X.cd45_flowjo.values).groupby(cl).sum().values
    S["anteil_im_gate_roh"] = S.n_im_cd45_gate / S.n_roh
    for m in MK: S["pos_" + m] = P[m].groupby(cl).mean().values
    S["pos_IgA_oder_IgM"] = (P.IgA | P.IgM).groupby(cl).mean().values
    S["mittl_pos"] = S[["pos_" + m for m in NOVIA]].mean(axis=1)
    S["fsc_a_median"] = X["FSC-A"].groupby(cl).median().values; S["ssc_a_median"] = X["SSC-A"].groupby(cl).median().values
    S["af_median"] = X["AF"].groupby(cl).median().values
    for m in MK: S["z_" + m] = zz[m].values
    S["artefakt_u02"] = (((med - T.median()).abs() > 10 * iqr).sum(axis=1) >= 3).values
    S["pc_regel"] = (S.z_CD38 >= 1.5) & (S.pos_CD38 >= .8) & (S.pos_CD27 >= .5) & (S.pos_IgA_oder_IgM >= .5) & (S.pos_CD138 >= .3) & (S.z_CD24 <= 0) & (S.pos_Viability < .5)
    fsc10 = np.quantile(X.loc[X.cd45_flowjo, "FSC-A"].values, .10)
    def klasse(z):
        if z.pc_regel: return "Plasmazelle"
        if z.artefakt_u02: return "Artefakt"
        if z.pos_Viability >= .5: return "tot"
        if z.pos_CD45 >= .5: return "Leukozyt"
        if z.mittl_pos < .05 and z.fsc_a_median < fsc10: return "Trümmer"
        if z.pos_CD24 >= .3 or z.pos_CD138 >= .3 or z.mittl_pos >= .10: return "Epithel/Parenchym"
        return "CD45⁻ ohne Zuordnung"
    S["klasse"] = [klasse(S.loc[c]) for c in S.index]
    pc = pd.crosstab(cl, X.probe.values); S["top_probe"] = pc.idxmax(axis=1).values; S["top_probe_anteil"] = (pc.max(axis=1) / pc.sum(axis=1)).values
    S["probenspezifisch"] = S.top_probe_anteil >= .5
    sp = pd.Series(spender.iloc[ix].values); S["n_spender_ge_1pct"] = [int(((sp[cl == c].value_counts() / sp.value_counts().reindex(sp[cl == c].value_counts().index)) >= .01).sum()) for c in S.index]
    S["n_lymph_roh"] = pd.Series(X.lymph.values).groupby(cl).sum().values
    for g in GN:
        k = X["grp_" + g].values; S[f"{g}_n"] = pd.Series(k).groupby(cl).sum().values
        S[f"{g}_anteil_im_cluster"] = S[f"{g}_n"] / S.n_roh; S[f"{g}_anteil_der_gruppe"] = S[f"{g}_n"] / max(k.sum(), 1)
    S["gruppen_cluster"] = [", ".join(g for g in GN if S.loc[c, f"{g}_anteil_im_cluster"] >= .5 or S.loc[c, f"{g}_anteil_der_gruppe"] >= .5) for c in S.index]
    S.insert(0, "run", r); alle_cl.append(S.reset_index())
    # counts per sample
    lc = (S.klasse == "Leukozyt").reindex(cl).values; pcz = (S.klasse == "Plasmazelle").reindex(cl).values; c45 = P.CD45.values
    leuko = (lc & c45) | pcz; inn = X.cd45_flowjo.values; w = X.gewicht.values; kl = S.klasse.reindex(cl).values
    D = pd.DataFrame({"probe": X.probe, "inn": inn, "leuko": leuko, "w": w, "lc": lc, "c45": c45, "kl": kl})
    for probe, d in D.groupby("probe"):
        z = dict(probe=probe, run=r, flowjo_cd45=int(d.inn.sum()), cluster_leukozyten=float((d.w * d.leuko).sum()), davon_im_gate=int((d.leuko & d.inn).sum()),
                 gewonnen_ausserhalb=float((d.w * (d.leuko & ~d.inn)).sum()), im_gate_verworfen=int((~d.leuko & d.inn).sum()),
                 verworfen_leukocluster_cd45_unter_schwelle=int((d.lc & ~d.c45 & d.inn).sum()))
        for k in ["Artefakt", "tot", "Trümmer", "Epithel/Parenchym", "CD45⁻ ohne Zuordnung"]: z["im_gate_verworfen_" + k] = int(((d.kl == k) & d.inn).sum())
        alle_pr.append(z)
    zuo.append(pd.DataFrame({"probe": X.probe, "ev": X.ev, "cluster": cl, "klasse": kl, "leuko": leuko, **{"grp_" + g: X["grp_" + g].values for g in GN}}))
    # heat map: class and group flags, no tissue information
    fig, ax = plt.subplots(figsize=(20, 0.32 * len(S) + 2.5))
    im = ax.imshow(zz[MK].values, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
    ax.set_xticks(range(len(MK))); ax.set_xticklabels(MK, rotation=60, ha="right", fontsize=8); ax.set_yticks(range(len(S)))
    ax.set_yticklabels([f"Cl {c}: {S.klasse[c]} · n {S.n_roh[c]} · CD45⁺ {100*S.pos_CD45[c]:.0f}% · dead {100*S.pos_Viability[c]:.0f}%"
                        + (f" · sample {100*S.top_probe_anteil[c]:.0f}%" if S.probenspezifisch[c] else "") + (f" · ◆ {S.gruppen_cluster[c]}" if S.gruppen_cluster[c] else "") for c in S.index], fontsize=7)
    plt.colorbar(im, ax=ax, fraction=0.02, label="z (cluster median)")
    ax.set_title(f"MAC Run {r}: Leiden (resolution 1.0), version WS_F1_K1220V - cluster classes (diamond = suspicion-group cluster, label only)", fontsize=10)
    plt.tight_layout(); plt.savefig(f"MK_03_run{r}_heatmap.png", dpi=100); plt.close(fig)
C = pd.concat(alle_cl, ignore_index=True); C.to_csv("MK_03_cluster.csv", index=False)
PR = pd.DataFrame(alle_pr); PR.to_csv("MK_03_je_probe.csv", index=False)
pd.concat(zuo, ignore_index=True).to_csv("MK_03_zuordnung.csv.gz", index=False)
# profile of the group clusters (median asinh/6000 of all markers, scatter linear), descriptive
GC = C[C.gruppen_cluster != ""]; prof = []
for _, z in GC.iterrows():
    Z = pd.read_csv(f"MK_02_run{z.run}_zuordnung.csv.gz"); X = E[E.run == z.run].reset_index(drop=True); m = Z.cluster.values == z.cluster
    d = {c: float(np.median(np.arcsinh(X[c].values[m] / 6000))) for c in MK + ["AF"]}; d.update({"FSC-A": float(np.median(X["FSC-A"].values[m])), "SSC-A": float(np.median(X["SSC-A"].values[m]))})
    prof.append(dict(run=z.run, cluster=z.cluster, klasse=z.klasse, gruppen=z.gruppen_cluster, n_roh=z.n_roh, **d))
pd.DataFrame(prof).to_csv("MK_03_gruppen_cluster_profil.csv", index=False)
# summary
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print("clusters per class (clusters / raw events):"); print(C.groupby("klasse").agg(cluster=("cluster", "size"), n_roh=("n_roh", "sum")).to_string())
s = PR[["flowjo_cd45", "cluster_leukozyten", "gewonnen_ausserhalb", "im_gate_verworfen"]].sum()
print(f"\nTOTAL manual CD45⁺ {s.flowjo_cd45:.0f} | cluster leukocytes {s.cluster_leukozyten:.0f} ({100*(s.cluster_leukozyten/s.flowjo_cd45-1):+.1f} %) | gained outside the gate {s.gewonnen_ausserhalb:.0f} | discarded within the gate {s.im_gate_verworfen:.0f}")
print(PR.filter(like="im_gate_verworfen_").sum().to_string()); print("leukocyte clusters, CD45 below threshold (within the gate):", PR.verworfen_leukocluster_cd45_unter_schwelle.sum())
PR["veraenderung_pct"] = 100 * (PR.cluster_leukozyten / PR.flowjo_cd45 - 1)
print("change per sample (%): median {:.1f}, IQR {:.1f}-{:.1f}, min {:.1f}, max {:.1f}".format(PR.veraenderung_pct.median(), *PR.veraenderung_pct.quantile([.25, .75]), PR.veraenderung_pct.min(), PR.veraenderung_pct.max()))
print("\ngroups in total (events in the subsample):", {g: int(E["grp_" + g].sum()) for g in GN})
print("\nGruppen-Cluster:"); print(GC[["run", "cluster", "klasse", "n_roh", "gruppen_cluster", "top_probe_anteil", "n_spender_ge_1pct"] + [f"{g}_anteil_im_cluster" for g in GN] + [f"{g}_anteil_der_gruppe" for g in GN]].round(2).to_string(index=False))
print("\nProbenspezifische Cluster:"); print(C[C.probenspezifisch][["run", "cluster", "klasse", "n_roh", "top_probe_anteil"]].round(2).to_string(index=False))
