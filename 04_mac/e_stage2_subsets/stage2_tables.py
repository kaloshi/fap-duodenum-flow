"""Frequencies per sample and figures of the final stage-2 assignment; used by MS_10 (reference runs) and MP1_06 (with the projected run)."""
import colorsys

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mc  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

EOS = "CD11b+CD24+ HLA-DR-lo, SSC hoch (Eos-Verdacht)"
NZ = "myeloid, nicht zuordenbar"


def haeufigkeiten(C):
    """Weighted frequencies per sample: % of leukocytes, % of compartment, % of macrophages; categories without cells are explicit zeros."""
    klein = C.groupby("probe").n_cd45_probe.first() < 500
    tot = C.groupby("probe").gewicht.sum(); kom = C[C.komp.isin(["B", "Myeloid"])].groupby(["probe", "komp"]).gewicht.sum()
    mac = C[C.hauptlinie == "Macrophages"].groupby("probe").gewicht.sum()
    alle_p = sorted(C.probe.unique()); run_p = C.groupby("probe").run.first()
    rows = []
    for ebene_name, keys in (("hauptlinie", ["komp", "hauptlinie"]), ("subset", ["komp", "hauptlinie", "subset"])):
        G = C.groupby(["probe"] + keys).agg(n_gew=("gewicht", "sum"), n_roh=("ev", "size")).reset_index()
        kat = G[keys].drop_duplicates()
        full = kat.merge(pd.DataFrame({"probe": alle_p}), how="cross").merge(G, on=["probe"] + keys, how="left").fillna({"n_gew": 0, "n_roh": 0})  # Nullen explizit
        full["ebene_tabelle"] = ebene_name
        if ebene_name == "hauptlinie": full["subset"] = ""
        rows.append(full)
    H = pd.concat(rows, ignore_index=True)
    H["run"] = H.probe.map(run_p); H["kleine_probe"] = H.probe.map(klein)
    H["pct_leukozyten"] = 100 * H.n_gew / H.probe.map(tot)
    H["pct_kompartiment"] = [100 * n / kom.get((p, k), np.nan) if k in ("B", "Myeloid") else np.nan for n, p, k in zip(H.n_gew, H.probe, H.komp)]
    H["pct_makrophagen"] = np.where(H.hauptlinie == "Macrophages", 100 * H.n_gew / H.probe.map(mac), np.nan)
    H = H[["ebene_tabelle", "probe", "run", "kleine_probe", "komp", "hauptlinie", "subset", "n_gew", "n_roh", "pct_leukozyten", "pct_kompartiment", "pct_makrophagen"]]
    return H, klein, alle_p


def abbildungen(C, D, H, Z, label):
    """UMAPs, heat maps and per-sample frequencies of the final labels; `label` names the runs shown."""
    HF = {"B cells": "#2166ac", "Plasma cells": "#35978f", "Macrophages": "#b2182b", EOS: "#e7298a", "Dendritic cells": "#e08214", NZ: "#4d9221",
          "NK/T": "#c8c8c8", "Granulocytes": "#bf812d", "unassigned": "#e3e3e3"}
    def abstufung(namen, linien):
        out = {}
        for Lh in dict.fromkeys(linien):
            idx = [i for i, l in enumerate(linien) if l == Lh]; hh, ll, ss = colorsys.rgb_to_hls(*mc.to_rgb(HF[Lh]))
            st = [0] if len(idx) == 1 else np.linspace(-.30, .34, len(idx))
            for i, v in zip(idx, st): out[namen[i]] = colorsys.hls_to_rgb(hh, min(max(ll + v * (1 - ll if v > 0 else ll), 0), 1), ss)
        return out
    rng = np.random.default_rng(0)
    def punktbild(ax, xy, lab, farben, titel, reihen):
        o = rng.permutation(len(xy)); lab = np.asarray(lab)
        ax.scatter(xy[o, 0], xy[o, 1], s=.6, c=[farben[l] for l in lab[o]], linewidths=0, rasterized=True)
        for l in reihen: ax.scatter([], [], s=25, c=[farben[l]], label=f"{l} (n=" + f"{int((lab == l).sum()):,}".replace(",", " ") + ")")
        ax.legend(fontsize=7, loc="center left", bbox_to_anchor=(1, .5), frameon=False); ax.set_title(titel, fontsize=10); ax.set_xticks([]); ax.set_yticks([])
    U = pd.read_csv("MS_06_umap_gesamt.csv"); hl = C.hauptlinie.values[U.idx]
    fig, ax = plt.subplots(figsize=(10.5, 7.5)); punktbild(ax, U[["x", "y"]].values, hl, HF, f"MAC ({label}): leukocytes - final main lineages (UMAP sample)", [h for h in HF if h in set(hl)])
    plt.tight_layout(); plt.savefig("Abbildungen/MS_10_01_UMAP_gesamt_final.png", dpi=130); plt.close()
    MK_B = ["CD19", "CD24", "CD27", "CD38", "IgM", "IgD", "IgA", "CD138", "HLA-DR", "CD11c", "CXCR3", "PD-L1", "CD45"]
    MK_M = ["CD14", "CD16", "CD11b", "CD11c", "CD33", "CD64", "CD68", "CD163", "CD206", "VSIG4", "CD1c", "CD24", "HLA-DR", "CD86", "Lineage", "CD141", "CD123"]
    for nr, (komp, mk) in enumerate((("B", MK_B), ("Myeloid", MK_M))):
        Uk = pd.read_csv(f"MS_06_umap_{komp}.csv"); ii = Uk.idx.values; xy = Uk[["x", "y"]].values
        Zk = Z[Z.komp == komp].copy(); Zk["o"] = Zk.hauptlinie.map({h: i for i, h in enumerate(HF)}); Zk = Zk.sort_values(["o", "subset", "n"], ascending=[True, True, False])
        sub_ord = list(dict.fromkeys(Zk.subset)); fs = abstufung(sub_ord, [Zk[Zk.subset == s].hauptlinie.iloc[0] for s in sub_ord]); ff = abstufung(list(Zk.fein), list(Zk.hauptlinie))
        fig, axs = plt.subplots(1, 3, figsize=(28, 8))
        punktbild(axs[0], xy, C.hauptlinie.values[ii], HF, f"{komp}: Hauptlinien (final)", [h for h in HF if h in set(C.hauptlinie.values[ii])])
        punktbild(axs[1], xy, C.subset.values[ii], fs, f"{komp}: subsets (final)", sub_ord)
        punktbild(axs[2], xy, C.fein.values[ii], ff, f"{komp}: Feincluster", list(Zk.fein))
        plt.tight_layout(); plt.savefig(f"Abbildungen/MS_10_0{2 + nr}_UMAP_{komp}_final.png", dpi=110); plt.close()
        sel = (C.komp == komp).values
        med = pd.DataFrame(D.loc[sel, ["as_" + m for m in mk]].values, columns=mk).assign(fein=C.fein.values[sel]).groupby("fein").median()
        zz = (med - med.mean()) / med.std(); med = med.loc[Zk.fein]; zz = zz.loc[Zk.fein]
        fig = plt.figure(figsize=(0.55 * len(mk) + 10, 0.32 * len(Zk) + 2.6)); g = fig.add_gridspec(1, 3, width_ratios=[1.2, .25, len(mk) * .55], wspace=.02)
        a0 = fig.add_subplot(g[0]); a0.barh(range(len(Zk)), np.log10(Zk.n.values), color="0.6"); a0.invert_xaxis(); a0.set_ylim(len(Zk) - .5, -.5); a0.set_yticks([]); a0.set_xlabel("log10 cells", fontsize=8)
        a1 = fig.add_subplot(g[1]); a1.imshow(np.array([[mc.to_rgb(HF[h])] for h in Zk.hauptlinie]), aspect="auto"); a1.set_xticks([]); a1.set_yticks([])
        a2 = fig.add_subplot(g[2]); im = a2.imshow(zz.values, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
        for i in range(len(Zk)):
            for j in range(len(mk)): a2.text(j, i, f"{med.values[i, j]:.1f}", ha="center", va="center", fontsize=6)
        a2.set_xticks(range(len(mk))); a2.set_xticklabels(mk, rotation=45, ha="right", fontsize=8); a2.yaxis.tick_right(); a2.set_yticks(range(len(Zk)))
        a2.set_yticklabels([f"{r.fein}: {r.subset}" + (" [beschreibend]" if r.ebene == "beschreibend" else "") + (f" · {r.hinweis}" if r.hinweis else "") for _, r in Zk.iterrows()], fontsize=7)
        fig.colorbar(im, ax=a2, fraction=.02, pad=.45, label="z over fine clusters (number = median arcsinh)")
        fig.suptitle(f"{komp} compartment: final assignment", fontsize=11); plt.savefig(f"Abbildungen/MS_10_0{4 + nr}_Heatmap_{komp}_final.png", dpi=120, bbox_inches="tight"); plt.close()
    # frequencies per sample (points = samples >= 500 CD45+, bar = median)
    for nr, (komp, bez, spalte) in enumerate((("Myeloid", "% der Leukozyten", "pct_leukozyten"), ("B", "% der Leukozyten", "pct_leukozyten"))):
        Hs = H[(H.ebene_tabelle == "subset") & (H.komp == komp)]; Zk = Z[Z.komp == komp].copy(); Zk["o"] = Zk.hauptlinie.map({h: i for i, h in enumerate(HF)})
        order = list(dict.fromkeys(Zk.sort_values(["o", "subset"]).subset))
        fig, ax = plt.subplots(figsize=(11, 0.45 * len(order) + 1.5))
        for i, s in enumerate(order):
            v = Hs[(Hs.subset == s) & ~Hs.kleine_probe][spalte].values; vk = Hs[(Hs.subset == s) & Hs.kleine_probe][spalte].values
            col = HF[Zk[Zk.subset == s].hauptlinie.iloc[0]]
            ax.scatter(v, i + rng.uniform(-.15, .15, len(v)), s=12, color=col, alpha=.8, linewidths=0)
            ax.scatter(vk, i + rng.uniform(-.15, .15, len(vk)), s=12, facecolors="none", edgecolors="0.5", linewidths=.6)
            ax.plot([np.median(v)] * 2, [i - .3, i + .3], color="k", lw=1.5)
        ax.set_yticks(range(len(order))); ax.set_yticklabels([s + (" *" if (Z[Z.subset == s].ebene == "beschreibend").all() else "") for s in order], fontsize=8); ax.invert_yaxis()
        ax.set_xscale("symlog", linthresh=.1); ax.set_xlim(left=0); ax.set_xlabel(bez + " (symlog)"); ax.grid(axis="x", color="0.9")
        ax.set_title(f"{komp}: fractions per sample (filled: >= 500 CD45+, line = median; open: small sample) - * descriptive", fontsize=9)
        plt.tight_layout(); plt.savefig(f"Abbildungen/MS_10_0{6 + nr}_Anteile_je_Probe_{komp}.png", dpi=130); plt.close()
