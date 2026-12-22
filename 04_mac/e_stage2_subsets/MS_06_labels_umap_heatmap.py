# MS_06 - rule-based profile labels per fine cluster (z over the fine clusters of the compartment), main lineages, counts per sample,
# UMAP (all cells and per compartment) and heat maps.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_stage2_reference"))
for _d in ['Abbildungen']: _os.makedirs(_d, exist_ok=True)
import os, sys, numpy as np, pandas as pd, matplotlib, colorsys
matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.colors as mc
import umap
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import MK
os.makedirs("Abbildungen", exist_ok=True)
D = pd.read_parquet("MS_00c_eingang.parquet"); F = pd.read_csv("MS_05_fein.csv.gz"); assert (F.ev.values == D.ev.values).all() and (F.probe.values == D.probe.values).all()
D["fein"] = F.fein.values
E = pd.read_parquet(os.path.join(cfg.stage("mac_stage1_reference"), "MK_01_ereignisse.parquet"), columns=["probe", "ev", "SSC-A"]).set_index(["probe", "ev"]).loc[list(zip(D.probe, D.ev))]
Q = pd.read_csv(os.path.join(cfg.stage("mac_stage1_reference"), "MK_01_schwellen.csv")).set_index("probe"); D["gross"] = np.log10(E["SSC-A"].values) > Q.loc[D.probe, "ssc_grenze"].values
MK_B = ["CD19", "CD24", "CD27", "CD38", "IgM", "IgD", "IgA", "CD138", "HLA-DR", "CD11c", "CXCR3", "PD-L1"]
MK_M = ["CD14", "CD16", "CD11b", "CD11c", "CD33", "CD64", "CD68", "CD163", "CD206", "VSIG4", "CD1c", "CD1a", "CD141", "BDCA2", "CD123", "HLA-DR", "CD86"]
AFS = ["CD1c", "CD206", "AR", "CD64", "BDCA2", "CD33", "CD14"]
def profil(komp, mk):
    d = D[D.komp == komp]; med = d.groupby("fein")[["as_" + m for m in sorted(set(mk + AFS))]].median(); med.columns = [c[3:] for c in med.columns]
    z = (med - med.mean()) / med.std(); return med, z, d.groupby("fein").size()
def lab_b(z):
    h = lambda m: z[m] >= .5; n = lambda m: z[m] <= -.5
    if z["CD19"] <= -1 and not h("CD38"): return "fraglich: CD19-negativ"
    if h("CD38") and n("HLA-DR"): return "Plasmazelle (CD38++ CD27+ HLA-DR-)" if h("CD27") else "Plasmazelle (CD38++ HLA-DR-)"
    if h("CD38") and h("CD27"): return "Plasmablast (CD38++ CD27+ HLA-DR+)"
    mem = h("CD27")
    if h("IgA") and not h("IgM"):
        if h("IgD"): return "B IgA+ IgD+ (widerspruechlich)"
        return "B Gedaechtnis geswitcht IgA+" if mem else "B doppelt negativ IgA+ (geswitcht, CD27-)"
    sw = not h("IgD")
    if not sw and not mem: return "B naiv (IgD+ CD27-)"
    if not sw and mem: return "B Gedaechtnis unswitched (IgD+ CD27+, MZ-artig)"
    if sw and mem: return "B Gedaechtnis geswitcht"
    return "B doppelt negativ (IgD- CD27-)"
def lab_m(z):
    h = lambda m: z[m] >= .5
    if z["HLA-DR"] <= -1: return "fraglich: HLA-DR-negativ"
    if h("CD123") and h("BDCA2"): return "pDC (CD123+)"
    if h("CD141") and not h("CD1c") and not h("CD14") and not h("CD64"): return "cDC1 (CD141+)"
    if h("CD1c") and not h("CD14"): return "cDC2/DC3 (CD1c+)"
    if h("CD16") and not h("CD14") and not h("CD64"): return "Monozyt nicht-klassisch (CD16+)"
    reif = h("CD206") or h("VSIG4")
    if h("CD64") and reif: return "Makrophage reif (CD206+ oder VSIG4+)"
    if h("CD64") and h("CD14"): return "Monozyt/Makrophage frueh (CD14+ CD206-)"
    if h("CD64"): return "Makrophage CD206- (weniger reif)"
    return "myeloid, nicht naeher bestimmbar"
def haupt(komp, s):
    if komp == "B": return "Plasma cells" if s.startswith("Plasma") else "B cells"
    if s.startswith("AF-verdaechtig"): return "myeloid, AF-suspect"
    if "Makrophage" in s: return "Macrophages"
    if s.startswith(("cDC", "pDC")): return "Dendritic cells"
    if s.startswith("Monozyt"): return "Monocytes"
    return "other myeloid"
rows = []
for komp, mk, lab in (("B", MK_B, lab_b), ("Myeloid", MK_M, lab_m)):
    med, z, n = profil(komp, mk)
    for f in med.index:
        s = lab(z.loc[f]); af = sum(z.loc[f, a] >= .5 for a in AFS) >= 4 and z.loc[f, "HLA-DR"] <= -.5
        s2 = ("AF-verdaechtig " + s) if af else s; d = D[D.fein == f]
        rows.append(dict(fein=f, komp=komp, n=int(n[f]), subset=s2, hauptlinie=haupt(komp, s2), af=af, kennz=" ".join(f"{m}{'+' if z.loc[f, m] > 0 else '-'}" for m in z.loc[f, mk].abs().sort_values(ascending=False).index[:2] if abs(z.loc[f, m]) >= 1),
                         **{f"anteil_{g}": round(100 * (d.gruppe_nutzer == g).mean(), 1) for g in ["B", "Plasma", "Makrophagen", "Myeloid", "klein HLA-DR+CD39+CD68+"]},
                         gross_pct=round(100 * d.gross.mean(), 1), A_B_gruppen_pct=round(100 * d[["grp_A1", "grp_A2", "grp_A3", "grp_B1", "grp_B2"]].any(axis=1).mean(), 1),
                         top_run_pct=round(100 * d.run.value_counts(normalize=True).iloc[0], 1), top_probe_pct=round(100 * d.probe.value_counts(normalize=True).iloc[0], 1)))
L = pd.DataFrame(rows); L.to_csv("MS_06_feincluster_labels.csv", index=False)
D = D.merge(L[["fein", "subset", "hauptlinie"]], on="fein", how="left")
rest = {"T/NK": ("NK/T", "T/NK (nicht aufgeloest)"), "Granulozyten": ("Granulocytes", "Granulozyten (CD16+ CD11b+)"), "unklar": ("unassigned", "unklar")}
for g, (h, s) in rest.items(): D.loc[D.komp == g, ["hauptlinie", "subset"]] = [h, s]
assert D.hauptlinie.notna().all()
D[["probe", "ev", "run", "gewicht", "im_nutzer_gate", "komp", "gruppe_nutzer", "meta20", "fein", "subset", "hauptlinie"]].to_csv("MS_06_zellen.csv.gz", index=False)
# counts per sample (weighted)
tot = D.groupby("probe").gewicht.sum()
Z = D.groupby(["probe", "run", "hauptlinie", "subset"]).agg(n_gew=("gewicht", "sum"), n_roh=("ev", "size")).reset_index()
Z["pct_leukozyten"] = 100 * Z.n_gew / Z.probe.map(tot); Z["kleine_probe"] = Z.probe.isin(D[D.n_cd45_probe < 500].probe.unique()); Z.to_csv("MS_06_je_probe.csv", index=False)
# ---------- colours and figures
HF = {"B cells": "#2166ac", "Plasma cells": "#35978f", "Macrophages": "#b2182b", "Dendritic cells": "#e08214", "Monocytes": "#7b3294", "other myeloid": "#4d9221",
      "myeloid, AF-suspect": "#a6d96a", "NK/T": "#c8c8c8", "Granulocytes": "#bf812d", "unassigned": "#e3e3e3"}
def abstufung(namen, linien):
    out = {}
    for Lh in dict.fromkeys(linien):
        idx = [i for i, l in enumerate(linien) if l == Lh]; base = mc.to_rgb(HF.get(Lh, "#999999")); hh, ll, ss = colorsys.rgb_to_hls(*base)
        st = [0] if len(idx) == 1 else np.linspace(-.30, .34, len(idx))
        for i, v in zip(idx, st): out[namen[i]] = colorsys.hls_to_rgb(hh, min(max(ll + v * (1 - ll if v > 0 else ll), 0), 1), ss)
    return out
TYP = ["CD45", "BDCA2", "IgM", "CD16", "CD64", "CD206", "CD1c", "CD14", "HLA-DR", "CD24", "CD33", "CD138", "IgA", "CD123", "Lineage", "CD27", "CD163", "IgD", "CD11b", "CD11c", "CD1a", "CD19", "VSIG4", "CD68", "CD141"]
skal = lambda X: np.clip((X - np.quantile(X, .01, axis=0)) / np.maximum(np.quantile(X, .99, axis=0) - np.quantile(X, .01, axis=0), 1e-9), 0, 1)
rng = np.random.default_rng(0); nicht_t = np.flatnonzero(D.komp.values != "T/NK"); t_all = np.flatnonzero(D.komp.values == "T/NK"); t = rng.choice(t_all, min(len(t_all), max(0, 150000 - len(nicht_t))), replace=False)
iu = np.r_[nicht_t, t]; U = umap.UMAP(n_neighbors=15, min_dist=.2, random_state=0).fit_transform(skal(D.loc[iu, ["as_" + m for m in TYP]].values))
pd.DataFrame({"idx": iu, "x": U[:, 0], "y": U[:, 1]}).to_csv("MS_06_umap_gesamt.csv", index=False)
def punktbild(ax, xy, lab, farben, titel, reihen):
    o = rng.permutation(len(xy))
    ax.scatter(xy[o, 0], xy[o, 1], s=.6, c=[farben[l] for l in np.asarray(lab)[o]], linewidths=0, rasterized=True)
    for l in reihen: ax.scatter([], [], s=25, c=[farben[l]], label=f"{l} (n={int((np.asarray(lab) == l).sum()):,})".replace(",", " "))
    ax.legend(fontsize=7, markerscale=1, loc="center left", bbox_to_anchor=(1, .5), frameon=False); ax.set_title(titel, fontsize=10); ax.set_xticks([]); ax.set_yticks([])
hl = D.hauptlinie.values[iu]; reih = [h for h in HF if h in set(hl)]
fig, ax = plt.subplots(figsize=(10, 7.5)); punktbild(ax, U, hl, HF, "MAC panel: leukocytes, main lineages (UMAP, subsample; all non-T cells)", reih)
plt.tight_layout(); plt.savefig("Abbildungen/MS_06_01_UMAP_gesamt_hauptlinien.png", dpi=130); plt.close()
for komp, mk in (("B", MK_B), ("Myeloid", MK_M)):
    ii = np.flatnonzero(D.komp.values == komp); Uk = umap.UMAP(n_neighbors=30, min_dist=.2, random_state=0).fit_transform(skal(D.loc[ii, ["as_" + m for m in mk]].values))
    pd.DataFrame({"idx": ii, "x": Uk[:, 0], "y": Uk[:, 1]}).to_csv(f"MS_06_umap_{komp}.csv", index=False)
    Lk = L[L.komp == komp].sort_values(["hauptlinie", "subset", "n"], ascending=[True, True, False]); sub_ord = list(dict.fromkeys(Lk.subset))
    fs = abstufung(sub_ord, [Lk[Lk.subset == s].hauptlinie.iloc[0] for s in sub_ord]); ff = abstufung(list(Lk.fein), list(Lk.hauptlinie))
    fig, axs = plt.subplots(1, 3, figsize=(27, 8))
    punktbild(axs[0], Uk, D.hauptlinie.values[ii], HF, f"{komp}: main lineages", [h for h in HF if h in set(D.hauptlinie.values[ii])])
    punktbild(axs[1], Uk, D.subset.values[ii], fs, f"{komp}: subsets (proposal by profile)", sub_ord)
    punktbild(axs[2], Uk, D.fein.values[ii], ff, f"{komp}: fine clusters", list(Lk.fein))
    plt.tight_layout(); plt.savefig(f"Abbildungen/MS_06_0{2 if komp == 'B' else 3}_UMAP_{komp}.png", dpi=110); plt.close()
    # heat map of fine clusters
    med, z, n = profil(komp, mk); med = med.loc[Lk.fein, mk]; z = z.loc[Lk.fein, mk]
    fig = plt.figure(figsize=(0.55 * len(mk) + 9, 0.32 * len(Lk) + 2.6)); gs = fig.add_gridspec(1, 3, width_ratios=[1.2, .25, len(mk) * .55], wspace=.02)
    a0 = fig.add_subplot(gs[0]); a0.barh(range(len(Lk)), np.log10(Lk.n.values), color="0.6"); a0.invert_xaxis(); a0.set_ylim(len(Lk) - .5, -.5); a0.set_yticks([]); a0.set_xlabel("log10 cells", fontsize=8)
    a1 = fig.add_subplot(gs[1]); a1.imshow(np.array([[mc.to_rgb(HF[h])] for h in Lk.hauptlinie]), aspect="auto"); a1.set_xticks([]); a1.set_yticks([])
    a2 = fig.add_subplot(gs[2]); im = a2.imshow(z.values, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
    for i in range(len(Lk)):
        for j in range(len(mk)): a2.text(j, i, f"{med.values[i, j]:.1f}", ha="center", va="center", fontsize=6)
    a2.set_xticks(range(len(mk))); a2.set_xticklabels(mk, rotation=45, ha="right", fontsize=8); a2.yaxis.tick_right(); a2.set_yticks(range(len(Lk)))
    a2.set_yticklabels([f"{r.fein}: {r.subset}" + (f" [{r.kennz}]" if r.kennz else "") + (f" · small {r['anteil_klein HLA-DR+CD39+CD68+']:.0f}%" if r["anteil_klein HLA-DR+CD39+CD68+"] >= 20 else "") + (f" · A/B group {r.A_B_gruppen_pct:.0f}%" if r.A_B_gruppen_pct >= 10 else "") + (f" · sample {r.top_probe_pct:.0f}%" if r.top_probe_pct >= 50 else "") for _, r in Lk.iterrows()], fontsize=7)
    fig.colorbar(im, ax=a2, fraction=.02, pad=.35, label="z over fine clusters (number = median arcsinh)")
    fig.suptitle(f"{komp} compartment: fine clusters with assignment (proposal by profile)", fontsize=11); plt.savefig(f"Abbildungen/MS_06_0{4 if komp == 'B' else 5}_Heatmap_{komp}.png", dpi=120, bbox_inches="tight"); plt.close()
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
print(L[["fein", "n", "subset", "kennz", "gross_pct", "anteil_klein HLA-DR+CD39+CD68+", "anteil_Makrophagen", "A_B_gruppen_pct", "top_probe_pct"]].to_string(index=False))
