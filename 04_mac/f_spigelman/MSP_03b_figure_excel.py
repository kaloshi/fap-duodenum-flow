# MSP_03b - figure of the associations that fulfil the criteria of the run diagnostics (MSP_03), and workbook sheet with the run diagnostics. No donor codes.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import run_style  # noqa: E402
_os.chdir(cfg.stage("mac_spigelman"))
for _d in ['Abbildungen']: _os.makedirs(_d, exist_ok=True)
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "pdf.fonttype": 42})
H = cfg.stage("mac_spigelman")
os.chdir(H)
D = pd.read_csv("MSP_03_run_diagnose.csv")
W = pd.read_csv("MSP_01_werte_je_spender.csv", dtype={"spender": str})
KP = pd.read_csv("MSP_01_klinik_je_spender.csv", dtype={"spender": str}).set_index("spender")
RUN = pd.read_csv("MSP_01_proben.csv", dtype={"spender": str}).drop_duplicates("spender").set_index("spender").run
PNAME = {"P1_summe": "Spigelman sum", "P2_stadium_III_IV": "Stage III–IV", "P3_summe_papille": "Sum including papilla", "P4_max_score": "Max. score",
         "P5_anzahl_polypen": "Duodenal polyps, n", "P6_groesse_mm": "Max. polyp size (mm)", "P7_papillenadenom": "Papillary adenoma"}
GEW = {"normal": "Normal mucosa", "Adenom": "Adenoma", "Δ Adenom − normal": "Δ adenoma − normal"}
MNAME = {"L": "% of leukocytes", "K": "% of compartment", "M": "% of macrophages"}
G = D[(D.bewertung == "Hinweis, robust innerhalb der Runs") & (D.q < 0.05)].sort_values("p").drop_duplicates(["endpunkt", "gewebe", "metrik", "parameter"])   # one panel per association, also if one readout is related to two parameters
n = len(G); nc = 4; nr = max(1, int(np.ceil(n / nc)))
fig, axs = plt.subplots(nr, nc, figsize=(4 * nc, 3.5 * nr), squeeze=False)
rng = np.random.default_rng(1)
for ax, (_, r) in zip(axs.flat, G.iterrows()):
    w = W[(W.bereich == r.bereich) & (W.metrik == r.metrik) & (W.endpunkt == r.endpunkt) & (W.gewebe == r.gewebe)].set_index("spender").wert
    d = pd.DataFrame({"y": w, "x": KP.reindex(w.index)[r.parameter], "run": RUN.reindex(w.index)}).dropna()
    jit = rng.uniform(-0.08, 0.08, len(d)) if r.test == "mw" else 0
    for k, g in d.assign(xj=d.x + jit).groupby("run"):
        ax.scatter(g.xj, g.y, s=28, c=run_style.colour(k), marker=run_style.marker(k), edgecolors="white", linewidths=0.6, label=f"Run {k}", clip_on=False)
    if r.gewebe.startswith("Δ"):
        ax.axhline(0, color="0.5", lw=0.7)
    if (d.y.max() > 0) and (d.y[d.y > 0].min() > 0) and d.y.max() / max(d.y[d.y > 0].median(), 1e-9) > 15 and not r.gewebe.startswith("Δ"):
        ax.set_yscale("symlog", linthresh=max(d.y[d.y > 0].quantile(0.1), 1e-3)); ax.set_ylim(bottom=0)
    if r.gewebe.startswith("Δ") and d.y.abs().max() > 15 * d.y.abs().median():
        ax.set_yscale("symlog", linthresh=max(d.y.abs().quantile(0.5), 1e-3))
    ax.set_xlabel(PNAME[r.parameter], fontsize=8); ax.set_ylabel(MNAME[r.metrik] + (" (Δ pp)" if r.gewebe.startswith("Δ") else ""), fontsize=8)
    e = r.endpunkt.replace("Macrophages | ", "Mac. | ").replace("Plasma cells | ", "PC | ").replace("B cells | ", "B | ")
    eff = f"ρ {r.effekt:+.2f}" if r.test == "spearman" else f"difference of medians {r.effekt:+.2f}"
    ttl = f"{e}\n{GEW[r.gewebe]} · {eff}, q {r.q:.3f}, p within runs {r.p_innerhalb_run:.3f}"
    ax.set_title(ttl, fontsize=7.5)
    if r.test == "mw":
        ax.set_xticks([0, 1]); ax.set_xticklabels(["no", "yes"])
    ax.tick_params(labelsize=7); ax.grid(alpha=0.25, lw=0.5)
for ax in axs.flat[n:]:
    ax.axis("off")
_hl = {}
for _ax in axs.flat:
    for _h, _l in zip(*_ax.get_legend_handles_labels()):
        _hl.setdefault(_l, _h)
l = sorted(_hl, key=lambda s: int(s.split()[-1])); h = [_hl[k] for k in l]
fig.legend(h, l, loc="lower center", ncol=7, fontsize=8, frameon=False)
fig.suptitle("MAC: Spigelman associations with q < 0.05 that fulfil the criteria of the run diagnostics (exploratory), patient values", fontsize=10)
plt.tight_layout(rect=(0, 0.04, 1, 0.97)); [plt.savefig("Abbildungen/MSP_03_01_run_diagnostics" + e, dpi=150) for e in (".png", ".pdf")]; plt.close()
with pd.ExcelWriter("MSP_02_Spigelman_MAC_Ergebnisse.xlsx", mode="a", engine="openpyxl", if_sheet_exists="replace") as xw:
    D.to_excel(xw, sheet_name="Run_Diagnose_posthoc", index=False)
print(f"figure with {n} panels; Excel sheet Run_Diagnose_posthoc ({len(D)} rows)")
