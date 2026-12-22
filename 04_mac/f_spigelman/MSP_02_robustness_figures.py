# MSP_02 - robustness of the associations (S3, S4, leave-one-run-out), figures, workbook.
# Inputs MSP_01_*. No donor codes in figures.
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
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import spearmanr, mannwhitneyu

plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "pdf.fonttype": 42})
H = cfg.stage("mac_spigelman")
os.chdir(H)
T = pd.read_csv("MSP_01_alle_tests.csv")
W = pd.read_csv("MSP_01_werte_je_spender.csv", dtype={"spender": str})
KP = pd.read_csv("MSP_01_klinik_je_spender.csv", dtype={"spender": str}).set_index("spender")
PR = pd.read_csv("MSP_01_proben.csv", dtype={"spender": str})
RUN = PR.drop_duplicates("spender").set_index("spender").run
KURZ = {"CD11b+CD24+ HLA-DR-lo, SSC hoch (Eos-Verdacht)": "CD11b+CD24+ (Eos-Verdacht)"}
PNAME = {"P1_summe": "Spigelman-Summe", "P2_stadium_III_IV": "Stadium III–IV", "P3_summe_papille": "Summe inkl. Papille", "P4_max_score": "Max.-Score",
         "P5_anzahl_polypen": "Anzahl Polypen", "P6_groesse_mm": "Größe max. (mm)", "P7_papillenadenom": "Papillenadenom"}
MNAME = {"L": "% Leukozyten", "K": "% Kompartiment", "M": "% Makrophagen"}

def kurz(e):
    for a, b in KURZ.items():
        e = e.replace(a, b)
    return e

def werte(r):
    w = W[(W.bereich == r.bereich) & (W.metrik == r.metrik) & (W.endpunkt == r.endpunkt) & (W.gewebe == r.gewebe)].set_index("spender").wert
    return pd.DataFrame({"y": w, "x": KP.reindex(w.index)[r.parameter], "run": RUN.reindex(w.index), "gelb": KP.reindex(w.index).annahme_gelb, "p1": KP.reindex(w.index).P1_summe}).dropna(subset=["y", "x"])

def eff(d, art):
    if art == "spearman":
        if len(d) < 10 or d.y.nunique() < 2 or d.x.nunique() < 2:
            return np.nan, np.nan
        r, p = spearmanr(d.x, d.y); return r, p
    a, b = d.y[d.x == 0], d.y[d.x == 1]
    if len(a) < 5 or len(b) < 5:
        return np.nan, np.nan
    return np.median(b) - np.median(a), mannwhitneyu(b, a, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue

# robustness for all tests with q < 0.10 and for both pre-specified main families
R = T[(T.q < 0.10) | (T.hauptfamilie.notna() & (T.hauptfamilie != ""))].copy()
out = []
for _, r in R.iterrows():
    d = werte(r); s = np.sign(r.effekt)
    e3, p3 = eff(d[d.gelb == 0], r.test); e4, p4 = eff(d[d.p1 > 0], r.test)
    lo = [eff(d[d.run != k], r.test) for k in sorted(d.run.unique())]
    le = np.array([x[0] for x in lo], float); lp = np.array([x[1] for x in lo], float)
    flip = int(np.sum(np.sign(le) != s)) if s != 0 else len(le)
    trag = (r.q < 0.10) and s != 0 and np.sign(e3) == s and flip == 0
    an = float((d.y == 0).mean())
    out.append(dict(S3_effekt=e3, S3_p=p3, S4_effekt=e4, S4_p=p4, LORO_effekt_min=np.nanmin(le), LORO_effekt_max=np.nanmax(le), LORO_p_max=np.nanmax(lp),
                    LORO_vorzeichenwechsel=flip, tragfaehig_vorab=bool(trag), anteil_null=an, n_ungleich_null=int((d.y != 0).sum()),
                    nullinflationiert_posthoc=an >= 0.5, tragfaehig=bool(trag and an < 0.5)))
R = pd.concat([R.reset_index(drop=True), pd.DataFrame(out)], axis=1)
R.to_csv("MSP_02_robustheit.csv", index=False)
TR = R[R.q < 0.10].sort_values("p")
print(f"associations with q < 0.10: {len(TR)}, of these fulfilling the criteria {int(TR.tragfaehig.sum())}")
pd.set_option("display.width", 260)
print(TR[["bereich", "metrik", "gewebe", "parameter", "endpunkt", "n", "effekt", "q", "anteil_null", "LORO_effekt_min", "LORO_effekt_max", "tragfaehig_vorab", "tragfaehig"]].round(3).to_string(index=False))

# figure 1: heat map of rho for P1 and P5, metric L, areas H, S, V
sel = T[(T.metrik.isin(["L", "K"])) & T.bereich.isin(["H", "S", "V"]) & T.parameter.isin(["P1_summe", "P5_anzahl_polypen"])]
sel = sel[~((sel.bereich == "S") & (sel.metrik == "K"))]
zeilen = list(dict.fromkeys(sel[sel.bereich == "H"].endpunkt.tolist())) + sorted(sel[sel.bereich == "S"].endpunkt.unique()) + sorted(sel[sel.bereich == "V"].endpunkt.unique())
spalten = [(p, g) for p in ["P1_summe", "P5_anzahl_polypen"] for g in ["Adenom", "normal", "Δ Adenom − normal"]]
M = np.full((len(zeilen), len(spalten)), np.nan); Q = np.full_like(M, np.nan)
for i, e in enumerate(zeilen):
    for j, (p, g) in enumerate(spalten):
        x = sel[(sel.endpunkt == e) & (sel.parameter == p) & (sel.gewebe == g)]
        if len(x) == 1:
            M[i, j] = x.effekt.iloc[0]; Q[i, j] = x.q.iloc[0]
fig, ax = plt.subplots(figsize=(9.5, 0.36 * len(zeilen) + 2.2))
im = ax.imshow(M, cmap="RdBu_r", norm=TwoSlopeNorm(0, -0.7, 0.7), aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if np.isfinite(M[i, j]):
            mk = "**" if Q[i, j] < 0.05 else ("*" if Q[i, j] < 0.10 else "")
            ax.text(j, i, f"{M[i, j]:+.2f}{mk}".replace(".", ","), ha="center", va="center", fontsize=7, color="white" if abs(M[i, j]) > 0.45 else "black")
ax.set_xticks(range(len(spalten))); ax.set_xticklabels([f"{PNAME[p]}\n{g}" for p, g in spalten], fontsize=7.5, rotation=30, ha="right")
lab = []
for e in zeilen:
    b = sel[sel.endpunkt == e].bereich.iloc[0]
    lab.append(("■ " if b == "H" else ("   " if b == "S" else "◆ ")) + kurz(e).replace("Macrophages | ", "Mak. | ").replace("B cells | ", "B | ").replace("Plasma cells | ", "PC | "))
ax.set_yticks(range(len(zeilen))); ax.set_yticklabels(lab, fontsize=7.5)
nh = sum(sel[sel.endpunkt == e].bereich.iloc[0] == "H" for e in zeilen); ns = sum(sel[sel.endpunkt == e].bereich.iloc[0] == "S" for e in zeilen)
for y in (nh - 0.5, nh + ns - 0.5):
    ax.axhline(y, color="0.3", lw=0.8)
ax.axvline(2.5, color="0.3", lw=0.8)
cb = plt.colorbar(im, ax=ax, shrink=0.5, pad=0.02); cb.set_label("Spearman ρ", fontsize=8)
ax.set_title("MAC panel: Spearman rho against Spigelman sum and number of polyps\nmain lineages % leukocytes · subsets (robust) % leukocytes · ratios % compartment\n** q < 0.05  * q < 0.10 (BH per family)", fontsize=8.5)
plt.tight_layout(); [plt.savefig("Abbildungen/MSP_02_01_rho_heatmap" + e, dpi=150) for e in (".png", ".pdf")]; plt.close()

# figure 2: scatter plots of associations with q < 0.10 (best parameter per endpoint and tissue), colour = run
best = TR[TR.test == "spearman"].sort_values("p").drop_duplicates(["endpunkt", "gewebe", "metrik"]).head(12)
n = len(best); nc = 4; nr = int(np.ceil(n / nc))
fig, axs = plt.subplots(nr, nc, figsize=(4 * nc, 3.4 * nr), squeeze=False)
for ax, (_, r) in zip(axs.flat, best.iterrows()):
    d = werte(r)
    for k, g in d.groupby("run"):
        ax.scatter(g.x, g.y, s=26, c=run_style.colour(k), marker=run_style.marker(k), edgecolors="white", linewidths=0.6, label=f"Run {k}")
    ax.set_xlabel(PNAME[r.parameter], fontsize=8); ax.set_ylabel(f"{MNAME[r.metrik]}" + (" (Δ pp)" if r.gewebe.startswith("Δ") else ""), fontsize=8)
    ax.set_title(f"{kurz(r.endpunkt)}\n{r.gewebe} · ρ {r.effekt:+.2f}, q {r.q:.3f}{'' if r.tragfaehig else (' (mostly zero values)' if r.nullinflationiert_posthoc else ' (criteria not fulfilled)')}".replace(".", ","), fontsize=7.5)
    ax.tick_params(labelsize=7); ax.grid(alpha=0.25, lw=0.5)
for ax in axs.flat[n:]:
    ax.axis("off")
h, l = axs.flat[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=6, fontsize=8, frameon=False)
fig.suptitle("MAC: Spigelman associations with q < 0.10, patient values, colour = run (exploratory)", fontsize=10)
plt.tight_layout(rect=(0, 0.04, 1, 0.97)); [plt.savefig("Abbildungen/MSP_02_02_scatter" + e, dpi=150) for e in (".png", ".pdf")]; plt.close()

# Excel
B = pd.read_csv("MSP_01_beschreibend.csv"); S = pd.read_csv("MSP_01_sensitivitaet.csv"); RH = pd.read_csv("MSP_01_run_hinweis.csv"); SR = pd.read_csv("MSP_01_spigelman_nach_run.csv")
with pd.ExcelWriter("MSP_02_Spigelman_MAC_Ergebnisse.xlsx") as xw:
    pd.DataFrame({"Hinweis": [
        "MAC panel, version WS_F1_K1220V, final assignment MS_10.",
        "Samples >= 500 CD45+, without excluded donors/samples. Spearman (>= 10 donors) or Mann-Whitney (>= 5 per group); BH per domain x metric x tissue x parameter.",
        "Main family: P1 x main lineages % leukocytes in adenoma; second family: the same in normal mucosa. Everything else exploratory.",
        "Domains: H main lineages; S subsets 'robust'; S* subsets 'descriptive'; V ratios. Metrics: L % leukocytes, K % compartment, M % macrophages.",
        "tragfaehig_vorab = q < 0.10, same sign without assumption rows (S3) and in all leave-one-run-out analyses. tragfaehig = additionally fraction of zeros < 50 % (post hoc). Run is not adjusted for.",
        "No donor codes in this file."]}).to_excel(xw, sheet_name="README", index=False)
    R[R.hauptfamilie.notna() & (R.hauptfamilie != "")].to_excel(xw, sheet_name="Hauptfamilien", index=False)
    TR.to_excel(xw, sheet_name="Treffer_q_unter_0,10", index=False)
    T.to_excel(xw, sheet_name="alle_Tests", index=False)
    S.to_excel(xw, sheet_name="Sensitivitaet", index=False)
    B.to_excel(xw, sheet_name="beschreibend", index=False)
    RH.to_excel(xw, sheet_name="Run_Hinweis", index=False)
    SR.to_excel(xw, sheet_name="Spigelman_nach_Run", index=False)
    PR.assign(grund=PR.grund.fillna(""))[["probe", "run", "well", "gewebe", "einschluss", "grund"]].to_excel(xw, sheet_name="Proben", index=False)
print("workbook + figures written")
