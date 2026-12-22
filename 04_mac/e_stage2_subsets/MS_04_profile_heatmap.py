# MS_04 - profile of the leukocyte metaclusters (MS_02) without thresholds:
# median arcsinh (stage-1 cofactors) per cluster and marker; colour = z over the 20 clusters per marker; with n, share of large events (SSC above the limit), FSC/SSC median, AF, share of small events.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
_os.chdir(cfg.stage("mac_stage2_reference"))
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(cfg.REPO, "04_mac", "a_unmixing")); from mac_functions import MK
D = pd.read_parquet("MS_00_eingang.parquet"); C = pd.read_csv("MS_02_cluster.csv.gz"); assert (C.ev.values == D.ev.values).all()
E = pd.read_parquet(os.path.join(cfg.stage("mac_stage1_reference"), "MK_01_ereignisse.parquet"), columns=["probe", "ev", "FSC-A", "SSC-A", "AF"]).set_index(["probe", "ev"]).loc[list(zip(D.probe, D.ev))].reset_index()
Q = pd.read_csv(os.path.join(cfg.stage("mac_stage1_reference"), "MK_01_schwellen.csv")).set_index("probe")
D["meta"] = C.meta20.values; D["gross"] = np.log10(E["SSC-A"].values) > Q.loc[E.probe, "ssc_grenze"].values
for c in ("FSC-A", "SSC-A", "AF"): D[c] = E[c].values
M = [m for m in MK if m != "Viability"]
med = D.groupby("meta")[["as_" + m for m in M]].median(); med.columns = M
info = D.groupby("meta").agg(n=("ev", "size"), gross=("gross", "mean"), klein=("klein", "mean"), fsc=("FSC-A", "median"), ssc=("SSC-A", "median"), af=("AF", "median"), runs=("run", "nunique"))
z = (med - med.mean()) / med.std()
ordn = ["Lineage", "CD45", "CXCR3", "CD39", "PD-L1", "CD38", "CD19", "IgD", "IgM", "IgA", "CD27", "CD24", "CD138", "HLA-DR", "CD64", "CD68", "CD14", "CD163", "CD206", "VSIG4", "CD11b", "CD11c", "CD33", "CD16",
        "CD1c", "CD1a", "CD141", "BDCA2", "CD123", "CD86", "AR", "ER"]
fig, ax = plt.subplots(figsize=(19, 9)); im = ax.imshow(z[ordn].values, cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
for i in range(len(z)):
    for j, m in enumerate(ordn): ax.text(j, i, f"{med.iloc[i][m]:.1f}", ha="center", va="center", fontsize=6.5)
ax.set_xticks(range(len(ordn))); ax.set_xticklabels(ordn, rotation=60, ha="right", fontsize=9); ax.set_yticks(range(len(z)))
ax.set_yticklabels([f"Cl {k}: n {r.n:,} · groß {100*r.gross:.0f}% · SSC {r.ssc/1e3:.0f}k · AF {r.af/1e3:.0f}k".replace(",", " ") + (f" · klein {100*r.klein:.0f}%" if r.klein > .05 else "") for k, r in info.iterrows()], fontsize=8)
plt.colorbar(im, ax=ax, fraction=0.015, label="z over the 20 clusters (number = median arcsinh)")
ax.set_title("MAC panel: leukocytes (stage 2) in 20 metaclusters (cyCombine + FlowSOM): profile without thresholds", fontsize=11)
plt.tight_layout(); plt.savefig("MS_04_profil_meta20.png", dpi=110); info.assign(**{f"med_{m}": med[m] for m in ordn}).to_csv("MS_04_profil_meta20.csv")
print(info.round(2).to_string())
