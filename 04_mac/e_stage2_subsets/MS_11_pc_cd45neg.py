# MS_11 - additional category "plasma cell, CD45-negative (suspected)".
# Separate report, numbers of MS_10 unchanged. Outputs MS_11_ereignisse.csv.gz, MS_11_je_probe.csv, MS_11_zusammenfassung.csv, MS_11_pc_cd45neg.xlsx, Abbildungen/MS_11_01_*.png
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_stage2"))
for _d in ['Abbildungen']: _os.makedirs(_d, exist_ok=True)
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.chdir(cfg.stage("mac_stage2")); K = cfg.stage("mac_stage1")
E = pd.read_parquet(f"{K}/MK_01_ereignisse.parquet"); Z = pd.read_csv(f"{K}/MK_03_zuordnung.csv.gz"); LD = pd.read_parquet(f"{K}/MH_02_ld_ereignisse.parquet")
assert (Z.ev.values == E.ev.values).all() and (Z.probe.values == E.probe.values).all() and (LD.ev.values == E.ev.values).all() and (LD.probe.values == E.probe.values).all()
cof = {r: pd.read_csv(f"{K}/MK_02_run{r}_kofaktoren.csv", index_col=0).kofaktor for r in cfg.runs("mac")}
MKS = ["CD45", "CD38", "IgA", "IgM", "CD138", "CD64", "CD14", "CD19", "CD27", "HLA-DR", "PD-L1", "Lineage"]
A = pd.DataFrame({m: np.arcsinh(E[m].values / np.array([cof[r][m] for r in E.run.values])) for m in MKS})
pcl = (A.CD38 >= 2.8) & ((A.IgA >= 3) | (A.IgM >= 3) | (A.CD138 >= 1.5)) & (A.CD64 < 2) & (A.CD14 < 2.5)
DEC = cfg.decision("mac_stage1_clusters.yml")["exclude"] or {}; raus = {(r, c) for r, cs in DEC.items() for c in cs}
for r in set(cfg.runs("mac_projected")) & set(cfg.runs("mac")):  # decisions on the projected run (MP1_03)
    _d = pd.read_csv(os.path.join(cfg.stage("mac_projection"), "stage1", "MP1_03_decisions.csv")); raus |= {(r, int(c)) for c in _d.cluster[_d.decision == "exclude"]}
ex = np.array([x in raus for x in zip(E.run.values, Z.cluster.values)])
basis = E.cd45_flowjo.values & (Z.klasse.values == "Leukozyt") & ~Z.leuko.values & ~ex & pcl.values
tot = LD.ld.values.astype(bool); sel = basis & ~tot
print(f"candidates (before LD) {basis.sum()}, of these LD dead {int((basis & tot).sum())} → additional category {sel.sum()} events (weighted {E.gewicht.values[sel].sum():.1f})")
X = pd.concat([E.loc[sel, ["probe", "run", "ev", "gewicht", "FSC-A", "SSC-A", "AF"]].reset_index(drop=True), A[sel].reset_index(drop=True).add_prefix("as_")], axis=1)
X = X[~X.probe.isin(cfg.cohort().get("mac_not_evaluable_samples") or [])].reset_index(drop=True)
X.to_csv("MS_11_ereignisse.csv.gz", index=False)
# per sample relative to MS_10 (unchanged denominator)
C = pd.read_csv("MS_10_zellen.csv.gz"); n45 = pd.read_parquet("MS_00c_eingang.parquet", columns=["probe", "n_cd45_probe"]).groupby("probe").n_cd45_probe.first()
leuko = C.groupby("probe").gewicht.sum(); pcf = C[C.hauptlinie == "Plasma cells"].groupby("probe").gewicht.sum().reindex(leuko.index, fill_value=0)
J = pd.DataFrame({"run": C.groupby("probe").run.first(), "kleine_probe": n45.reindex(leuko.index) < 500, "leukozyten_MS10": leuko, "pc_final_MS10": pcf,
                  "pc_cd45neg_verdacht": X.groupby("probe").gewicht.sum().reindex(leuko.index, fill_value=0)})
J["pct_leuko_pc_final"] = 100 * J.pc_final_MS10 / J.leukozyten_MS10; J["pct_leuko_pc_cd45neg"] = 100 * J.pc_cd45neg_verdacht / J.leukozyten_MS10
J["verhaeltnis_cd45neg_zu_final"] = np.where(J.pc_final_MS10 > 0, J.pc_cd45neg_verdacht / J.pc_final_MS10, np.nan)
assert set(X.probe) <= set(J.index); J.index.name = "probe"; J.to_csv("MS_11_je_probe.csv")
g = J[~J.kleine_probe]
S = pd.DataFrame([dict(groesse=k, alle_proben=f(J), proben_ge500=f(g)) for k, f in [
    ("Ereignisse roh", lambda d: int(len(X[X.probe.isin(d.index)]))), ("gewichtet gesamt", lambda d: d.pc_cd45neg_verdacht.sum()),
    ("PC final gewichtet gesamt", lambda d: d.pc_final_MS10.sum()), ("Verhaeltnis gepoolt cd45neg/final", lambda d: d.pc_cd45neg_verdacht.sum() / d.pc_final_MS10.sum()),
    ("Median % Leuko PC final", lambda d: d.pct_leuko_pc_final.median()), ("Median % Leuko PC cd45neg", lambda d: d.pct_leuko_pc_cd45neg.median()),
    ("Median % Leuko PC final + cd45neg", lambda d: (d.pct_leuko_pc_final + d.pct_leuko_pc_cd45neg).median()),
    ("Proben mit >= 1 Ereignis", lambda d: int((d.pc_cd45neg_verdacht > 0).sum())), ("Anteil groesste Probe an Kategorie %", lambda d: 100 * d.pc_cd45neg_verdacht.max() / d.pc_cd45neg_verdacht.sum())]])
S.to_csv("MS_11_zusammenfassung.csv", index=False)
with pd.ExcelWriter("MS_11_pc_cd45neg.xlsx") as xw:
    pd.DataFrame({"Hinweis": ["Additional category 'CD45-negative plasma cells (suspected)', post hoc, descriptive; not merged into MS_10 (denominator = MS_10 leukocytes, unchanged).",
                              "Inclusion: manual CD45 gate, stage-1 leukocyte cluster with CD45 below the threshold per event, not excluded as aggregate, plasma-cell-like (loose rule), not in gate LD.",
                              "Sample identifiers are internal codes."]}).to_excel(xw, sheet_name="README", index=False)
    S.to_excel(xw, sheet_name="Zusammenfassung", index=False); J.reset_index().to_excel(xw, sheet_name="je_Probe", index=False)
# figure: final plasma cells vs additional category vs T/NK
D = pd.read_parquet("MS_00c_eingang.parquet", columns=["as_CD45", "as_CD38", "as_IgA", "as_IgM"]); Ev = pd.read_parquet(f"{K}/MK_01_ereignisse.parquet", columns=["probe", "ev", "FSC-A", "SSC-A"])
pos = pd.MultiIndex.from_arrays([Ev.probe, Ev.ev]).get_indexer(pd.MultiIndex.from_arrays([C.probe, C.ev]))
rng = np.random.default_rng(0); ip = np.flatnonzero(C.hauptlinie.values == "Plasma cells"); it = rng.choice(np.flatnonzero(C.hauptlinie.values == "NK/T"), 3000, replace=False)
fig, axs = plt.subplots(1, 3, figsize=(16, 5))
for ax, (a, b, lab) in zip(axs, [("CD45", "CD38", "arcsinh"), ("IgA", "IgM", "arcsinh"), ("FSC-A", "SSC-A", "× 10³")]):
    def xy(idx, quelle):
        if quelle == "zus": return (X["as_" + a] if a in MKS else X[a] / 1e3), (X["as_" + b] if b in MKS else X[b] / 1e3)
        if a in MKS: return D["as_" + a].values[idx], D["as_" + b].values[idx]
        return Ev[a].values[pos[idx]] / 1e3, Ev[b].values[pos[idx]] / 1e3
    for idx, q, col, nm in [(it, "s2", "0.75", "T/NK (sample of 3,000)"), (ip, "s2", "#35978f", f"plasma cells final (n={len(ip)})"), (None, "zus", "#d6604d", f"PC CD45-neg. suspected (n={len(X)})")]:
        x, y = xy(idx, q); ax.scatter(x, y, s=3, c=col, alpha=.6, linewidths=0, label=nm)
    ax.set_xlabel(f"{a} ({lab})"); ax.set_ylabel(f"{b} ({lab})")
axs[0].legend(fontsize=8, markerscale=4, frameon=False)
fig.suptitle("MAC panel: additional category CD45-negative plasma cells (suspected) - post hoc, descriptive", fontsize=10)
plt.tight_layout(); plt.savefig("Abbildungen/MS_11_01_pc_cd45neg_vergleich.png", dpi=130); plt.close()
print("Profil Median (Zusatz):"); print(X.drop(columns=["probe", "run", "ev", "gewicht"]).median().round(2).to_string())
print(S.to_string(index=False))
print("top samples, raw:", X.probe.value_counts().head(5).to_dict())
