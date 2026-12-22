# NF_07 - NK/T: ranked results (adenoma vs normal, then Spigelman; by q) and a workbook with all values for Prism.
# Display of stored results (NF_01/02/02b, SP_01/09/11/14) and overview figures.
# Newly calculated: each Spigelman association with q < 0.05 without follicle-suspect samples (same test). Neutral codes instead of donor codes.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import labels  # noqa: E402
labels.activate()
_os.chdir(cfg.stage("nkt_final"))
for _d in ['Abbildungen', 'Ergebnisse_NF07', 'Ergebnisse_NF07/1_Metriken_Adenom_vs_normal', 'Ergebnisse_NF07/2_Assoziationen_Spigelman']: _os.makedirs(_d, exist_ok=True)
import os
import shutil
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from nkt_spigelman_hits import collect  # noqa: E402

H = cfg.stage("nkt_final")
V = cfg.DATA
SPH = cfg.stage("nkt_spigelman")
AF = cfg.stage("nkt_analysis")
ZIEL = os.path.join(H, "Ergebnisse_NF07")  # intern (Zwischenstand alter Stil); Endfassung: Stufe figures via ES_01
for u in ["1_Metriken_Adenom_vs_normal", "2_Assoziationen_Spigelman"]:
    os.makedirs(os.path.join(ZIEL, u), exist_ok=True)
ABB = os.path.join(H, "Abbildungen")
BLAU, ORANGE, TINTE, GRAU, HELL, WEISS = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df", "#ffffff"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.edgecolor": GRAU, "axes.labelcolor": TINTE, "xtick.color": GRAU, "ytick.color": GRAU,
                     "axes.linewidth": 0.6, "pdf.fonttype": 42})
PNAME = {"P1_summe": "Spigelman sum", "P2_stadium_III_IV": "Stage III–IV (0/1)", "P3_summe_papille": "Sum incl. papilla", "P4_max_score": "Max. score",
         "P5_anzahl_polypen": "Duodenal polyps, n", "P6_groesse_mm": "Max. polyp size (mm)", "P7_papillenadenom": "Papillary adenoma (0/1)"}

KP = pd.read_csv(os.path.join(SPH, "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
NF = pd.read_csv(os.path.join(H, "NF_01_je_probe.csv"), dtype={"spender": str})
NF = NF.copy()
PA = pd.read_csv(os.path.join(cfg.stage("nkt_spigelman_input"), "AN_04_paare.csv"))
R1 = pd.read_csv(os.path.join(H, "NF_01_ad0_ad1.csv"))
FOL = set(NF.probe[NF.follikel_verdacht])
FP = cfg.decision("figure_panels.yml")   # which single readouts are shown
FOLSP = {"normal": set(NF.spender[NF.follikel_verdacht & (NF.ad == "Ad0")]), "Adenom": set(NF.spender[NF.follikel_verdacht & (NF.ad == "Ad1")])}
FOLSP["Δ Adenom − normal"] = FOLSP["normal"] | FOLSP["Adenom"]
S0 = set(KP.index[KP.P1_summe == 0])
# neutral codes (order run, well); the key stays local
order = NF.sort_values(["run", "probe"]).spender.drop_duplicates().tolist()
CODE = {s: f"S{i + 1:02d}" for i, s in enumerate(order)}


def stil(ax):
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.grid(axis="y", color=HELL, linewidth=0.5)
    ax.set_axisbelow(True)


def en(t, w=34):
    """English label and line break (display only)."""
    for a, b in [("ILC streng CD3−: ", "ILC (alternative CD3− criterion): "), ("+ IE-TRM (% der Population)", "+ (% of IE-TRM)"), ("% aller Lymphozyten (L3)", "% of lymphocytes"), (" auf ", " on "), (" unter ", " among "),
                 ("Nicht-IE", "non-IE"), ("Gedaechtnis", "memory"), ("% L3", "% lymph."), ("B-ähnlich", "B-like"), ("Linie: ", ""),
                 ("IEL-artige", "IEL-like"), ("Anteil", "Share"), ("an ILC", "of ILC"), ("gesamt", "total"), ("CD3− gesamt", "CD3− total")]:
        t = t.replace(a, b)
    return "\n".join(textwrap.wrap(t, w))


def ptxt(p):
    return f"P = {p:.3f}" if p >= 0.001 else f"P = {p:.1e}"


def kopie(src, dst):
    for ext in (".png", ".pdf"):
        if os.path.exists(os.path.join(ABB, src + ext)):
            shutil.copy2(os.path.join(ABB, src + ext), os.path.join(ZIEL, dst + ext))


# ======================= part 1: adenoma vs normal - ranking and overview figure =======================
HA = R1[R1.variante.str.startswith("Haupt")].copy()
SF = R1[R1.variante.str.contains("Follikel")].set_index("kennwert")
HA["p_ohne_Follikel"] = HA.kennwert.map(SF.p)
HA["q_ohne_Follikel"] = HA.kennwert.map(SF.q_bh)
HA = HA.sort_values(["q_bh", "p"]).reset_index(drop=True)
HA.insert(0, "rang", np.arange(1, len(HA) + 1))
HA["bewertung"] = np.select([(HA.q_bh < 0.05) & (HA.q_ohne_Follikel < 0.05), HA.q_bh < 0.05, HA.q_bh < 0.10], ["signifikant, robust ohne Follikel", "signifikant (ohne Follikel nicht mehr q < 0,05)", "Trend (q < 0,10)"], "n. s.")
sig = HA[HA.q_bh < 0.05]
WI = NF.set_index("probe")
fp = np.array([(a in FOL) or (b in FOL) for a, b in zip(PA.ad0, PA.ad1)])
nc = 4
nr = max(1, int(np.ceil(len(sig) / nc)))
fig, axs = plt.subplots(nr, nc, figsize=(7.2, 2.15 * nr), squeeze=False, facecolor=WEISS)
for ax, (_, r) in zip(axs.flat, sig.iterrows()):
    a, b = WI.loc[PA.ad0, r.kennwert].values, WI.loc[PA.ad1, r.kennwert].values
    for i in range(len(a)):
        ax.plot([0, 1], [a[i], b[i]], color="#f5b89f" if fp[i] else "#9ec5f4", lw=0.6, zorder=2)
    for k, v in enumerate([a, b]):
        ax.scatter(np.full((~fp).sum(), k), v[~fp], s=10, color=BLAU, edgecolor=WEISS, lw=0.4, zorder=3)
        ax.scatter(np.full(fp.sum(), k), v[fp], s=15, marker="^", facecolor="none", edgecolor=ORANGE, lw=0.8, zorder=4)
        ax.plot([k - 0.18, k + 0.18], [np.median(v)] * 2, color=TINTE, lw=1.3, zorder=5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Normal", "Adenoma"])
    ax.set_xlim(-0.45, 1.45)
    ax.set_title(f"{r.rang}. {en(r.kennwert, 30)}\nr = {r.r_rb:+.2f} [{r.ki_unten:+.2f}; {r.ki_oben:+.2f}]\n{ptxt(r.p)}, q = {r.q_bh:.3f}", fontsize=6.0, loc="left")
    stil(ax)
for ax in axs.flat[len(sig):]:
    ax.axis("off")
fig.suptitle(f"NK/T: all populations with q < 0.05, adenoma vs normal (paired, {len(PA)} pairs), ranked by q; ▲ = pair with follicle-suspect sample", fontsize=7.5)
plt.tight_layout(rect=(0, 0, 1, 0.97))
for ext in (".png", ".pdf"):
    fig.savefig(os.path.join(ZIEL, "1_Metriken_Adenom_vs_normal", "M02_ranked_Adenom_vs_normal" + ext), dpi=300, facecolor=WEISS)
plt.close(fig)

# ======================= part 2: Spigelman - associations with q < 0.05 =======================
NB = NF.copy()
NB["gewebe"] = np.where(NB.ad == "Ad0", "normal", "Adenom")
TR = collect(H, SPH, AF, NF)


def reihe_aus_proben(col, gw):
    t = NB.pivot_table(index="spender", columns="gewebe", values=col, aggfunc="mean")
    if gw == "Δ Adenom − normal":
        return (t.Adenom - t.normal).dropna().round(9)
    return t[gw].dropna()


W2b = pd.read_csv(os.path.join(H, "NF_02b_C_werte_je_spender.csv"), dtype={"spender": str})


def test(y, x, art):
    ok = np.isfinite(y) & np.isfinite(x)
    y, x = y[ok], x[ok]
    if art == "spearman":
        return spearmanr(x, y)[1] if len(y) >= 10 else np.nan
    a, b = y[x == 0], y[x == 1]
    return mannwhitneyu(b, a, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue if min(len(a), len(b)) >= 5 else np.nan


for t in TR:
    w = t["werte"][t["werte"].index.isin(KP.index)]
    x = KP.loc[w.index, t["parameter"]].values.astype(float)
    p_chk = test(w.values.astype(float), x, t["test"])
    assert abs(p_chk - t["p"]) < 1e-9 and len(w) == t["n"], (t["kennwert"], p_chk, t["p"], len(w), t["n"])
    w2 = w[~w.index.isin(FOLSP[t["gewebe"]])]
    t["n_ohne_Follikel"] = len(w2)
    t["p_ohne_Follikel"] = test(w2.values.astype(float), KP.loc[w2.index, t["parameter"]].values.astype(float), t["test"])
    w3 = w[KP.loc[w.index, "P1_summe"].values > 0]
    t["p_ohne_Spigelman0"] = test(w3.values.astype(float), KP.loc[w3.index, t["parameter"]].values.astype(float), t["test"])
COLS = ["quelle", "gewebe", "kennwert", "parameter", "test", "n", "effekt", "p", "q", "hinweis", "n_ohne_Follikel", "p_ohne_Follikel", "p_ohne_Spigelman0"]
ST = pd.DataFrame([{k: v for k, v in t.items() if k != "werte"} for t in TR], columns=None if TR else COLS).astype({} if TR else {"hinweis": str, "p_ohne_Follikel": float}).sort_values(["q", "p"]).reset_index(drop=True)
ST.insert(0, "rang", np.arange(1, len(ST) + 1))
ST["parameter_name"] = ST.parameter.map(PNAME)
ST["bewertung"] = np.where(ST.hinweis.str.contains("nicht interpretieren"), "nicht interpretieren",
                           np.where(ST.p_ohne_Follikel < 0.05, "q < 0,05; ohne Follikel p < 0,05", "q < 0,05; ohne Follikel p ≥ 0,05"))
TRS = [TR[i] for i in ST.index.map(lambda i: ST.index[i])]
TRS = sorted(TR, key=lambda t: (t["q"], t["p"]))
nc = 3
nr = max(1, int(np.ceil(len(TRS) / nc)))
fig, axs = plt.subplots(nr, nc, figsize=(7.2, 2.45 * nr), squeeze=False, facecolor=WEISS)
rng = np.random.default_rng(20261113)
for i, (ax, t) in enumerate(zip(axs.flat, TRS)):
    w = t["werte"][t["werte"].index.isin(KP.index)]
    x = KP.loc[w.index, t["parameter"]].values.astype(float)
    jit = rng.uniform(-0.12, 0.12, len(x)) if t["parameter"] in ("P1_summe", "P3_summe_papille", "P4_max_score", "P2_stadium_III_IV", "P7_papillenadenom") else 0
    fo = w.index.isin(FOLSP[t["gewebe"]])
    so = w.index.isin(S0)
    m = ~fo & ~so
    ax.scatter((x + jit)[m], w.values[m], s=12, color=BLAU, edgecolor=WEISS, lw=0.4)
    ax.scatter((x + jit)[fo], w.values[fo], s=18, marker="^", facecolor="none", edgecolor=ORANGE, lw=0.8)
    ax.scatter((x + jit)[so], w.values[so], s=14, facecolor="none", edgecolor=TINTE, lw=0.8)
    if t["parameter"] == "P5_anzahl_polypen":
        ax.set_xscale("symlog", linthresh=10)
    if t["gewebe"].startswith("Δ"):
        ax.axhline(0, color=GRAU, lw=0.6)
    ax.set_xlabel(PNAME[t["parameter"]], fontsize=6)
    eff = f"ρ = {t['effekt']:+.2f}" if t["test"] == "spearman" else f"Δ median = {t['effekt']:+.2f}"
    tis = {"normal": "Normal", "Adenom": "Adenoma", "Δ Adenom − normal": "Adenoma − normal"}[t["gewebe"]]
    lab = en(f"{i + 1}. {tis}: {t['kennwert']}", 42)
    ax.set_title(f"{lab}\n{eff}, n = {t['n']}, {ptxt(t['p'])}, q = {t['q']:.3f}" + ("\n(not interpretable)" if "nicht interpretieren" in t["hinweis"] else ""), fontsize=5.6, loc="left")
    stil(ax)
for ax in axs.flat[len(TRS):]:
    ax.axis("off")
fig.suptitle("NK/T: all Spigelman associations with q < 0.05 (exploratory; BH within pre-specified families), ranked by q\n▲ follicle-suspect sample",
             fontsize=7.2)
plt.tight_layout(rect=(0, 0, 1, 0.95))
for ext in (".png", ".pdf"):
    fig.savefig(os.path.join(ZIEL, "2_Assoziationen_Spigelman", "A02_ranked_Spigelman" + ext), dpi=300, facecolor=WEISS)
plt.close(fig)

# ======================= copy figures =======================
kopie("Figure1", "1_Metriken_Adenom_vs_normal/M01_Fig1_Kohorte_Hauptpopulationen_Zusammensetzung")
kopie("Figure2", "1_Metriken_Adenom_vs_normal/M03_Fig2_NK-Rezeptor-Phaenotyp_IE_vs_nonIE")
kopie("FigureS5", "1_Metriken_Adenom_vs_normal/M04_FigS5_B-Zellen_Follikel")
kopie("Figure3", "2_Assoziationen_Spigelman/A01_Fig3_IE-TRM_vs_Spigelman")
kopie("Figure4", "2_Assoziationen_Spigelman/A03_Fig4_NK_markers_vs_Spigelman")
kopie("FigureS2", "2_Assoziationen_Spigelman/A04_FigS2_readout_vs_Spigelman")
kopie("FigureS3", "2_Assoziationen_Spigelman/A05_FigS3_inhibitory_receptors")
kopie("FigureS1", "2_Assoziationen_Spigelman/A06_FigS1_Spigelman_vs_Geschlecht_Run_Kalibrierung")
kopie("FigureS4", "2_Assoziationen_Spigelman/A07_FigS4_marker_by_run")

# ======================= Prism-Excel =======================
def paired_blatt(fam):
    g = HA[HA.familie == fam]
    out = pd.DataFrame({"Paar": [f"Paar {i + 1:02d}" for i in range(len(PA))], "Follikel_Verdacht_im_Paar": np.where(fp, "ja", "nein")})
    for k in g.kennwert:
        out[f"{k} | Normal"] = WI.loc[PA.ad0, k].values
        out[f"{k} | Adenom"] = WI.loc[PA.ad1, k].values
    return out


def spig_blatt(gw):
    sp = sorted(set(NB.spender) & set(KP.index), key=lambda s: CODE[s])
    out = pd.DataFrame({"Spender": [CODE[s] for s in sp]})
    for p_ in PNAME:
        out[PNAME[p_]] = KP.loc[sp, p_].values
    out["Follikel_Verdacht"] = ["ja" if s in FOLSP[gw] else "nein" for s in sp]
    out["Spigelman_0"] = ["ja" if s in S0 else "nein" for s in sp]
    for c in FP["nf07_workbook_readouts"]:
        out[c] = reihe_aus_proben(c, gw).reindex(sp).values
    for t in TRS:  # all associations with q < 0.05 of this tissue
        if t["gewebe"] == gw and t["kennwert"] not in out.columns:
            out[t["kennwert"]] = t["werte"].reindex(sp).values
    for pop, m, bz, lab in [tuple(d[c] for c in ("population", "marker", "denominator", "label")) for d in FP["nf07_workbook_nk_markers"]]:
        w = W2b[(W2b.gewebe == gw) & (W2b.population == pop) & (W2b.marker == m) & (W2b.bezug == bz)].set_index("spender").wert
        out[lab] = w.reindex(sp).values
    return out


D9 = pd.read_csv(os.path.join(SPH, "SP_09_je_probe.csv"))
d9 = D9[D9.gewebe == "normal"]
f2 = pd.DataFrame({"Probe (normal)": [f"N{i + 1:02d}" for i in range(d9.probe.nunique())]})
pr = sorted(d9.probe.unique(), key=lambda p: (int(p[1]), p))
f2["Follikel_Verdacht"] = ["ja" if p in FOL else "nein" for p in pr]
for m, lab in [(d["marker"], d["label"]) for d in FP["nk_markers_ie_vs_non_ie"]]:
    for pop, pl in [("Nicht-IE CD8 TRM", "Non-IE"), ("IE-TRM", "IE")]:
        f2[f"{lab} | {pl}"] = d9[d9.population == pop].set_index("probe").reindex(pr)[f"pct_{m}"].values
inhalt = pd.DataFrame({"Blatt": ["01_Rangliste_AdN", "02_Rangliste_Spigelman", "AdN_F1 … AdN_F5", "Spig_normal / Spig_Adenom / Spig_Delta", "Fig2C_IE_vs_nonIE", "Fig1D_Zusammensetzung"],
                       "Inhalt": [f"All readouts adenoma vs normal, sorted by q (main analysis {len(PA)} pairs) with effect size, CI, sensitivity analyses",
                                  "All Spigelman associations with q < 0.05 (valid versions), sorted by q, with sensitivity analyses without follicle-suspect samples and without donors with Spigelman 0",
                                  "Prism: Column table (paired). Two columns per readout normal | adenoma, rows = pairs (same order in all sheets), columns sorted by rank",
                                  "Prism: XY table. X = Spigelman parameters (columns B–H), Y = readouts; rows = donors (neutral codes S01…, same in all sheets)",
                                  "Prism: Column table (paired), normal mucosa, IE-TRM vs non-IE CD8 TRM",
                                  "Mean composition of the lymphocytes (% L3) per tissue (stacked bar)"]})
O = os.path.join(ZIEL, "NKT_Prism_Werte.xlsx")
with pd.ExcelWriter(O, engine="openpyxl") as xw:
    inhalt.to_excel(xw, sheet_name="00_Inhalt", index=False)
    HA.drop(columns=["variante"]).to_excel(xw, sheet_name="01_Rangliste_AdN", index=False)
    ST.to_excel(xw, sheet_name="02_Rangliste_Spigelman", index=False)
    for fam in sorted(HA.familie.unique()):
        paired_blatt(fam).to_excel(xw, sheet_name=("AdN_" + fam)[:31], index=False)
    for gw, sh in [("normal", "Spig_normal"), ("Adenom", "Spig_Adenom"), ("Δ Adenom − normal", "Spig_Delta")]:
        spig_blatt(gw).to_excel(xw, sheet_name=sh, index=False)
    f2.to_excel(xw, sheet_name="Fig2C_IE_vs_nonIE", index=False)
    pd.read_csv(os.path.join(ABB, "Fig1D_zusammensetzung.csv")).pivot(index="population", columns="gewebe", values="mittel_pct_L3").reset_index().to_excel(xw, sheet_name="Fig1D_Zusammensetzung", index=False)
ST.to_csv(os.path.join(H, "NF_07_spigelman_signifikant.csv"), index=False)
HA.to_csv(os.path.join(H, "NF_07_adn_rangliste.csv"), index=False)
# privacy self-check: no donor codes, no sample codes
xl = pd.ExcelFile(O)
for sh in xl.sheet_names:
    d = xl.parse(sh, dtype=str)
    for s in list(KP.index) + list(NF.probe):
        assert not d.apply(lambda c: c.str.fullmatch(s, na=False)).any().any(), (sh, "ID/sample found")
print("folder:", ZIEL)
print(ST[["rang", "gewebe", "kennwert", "parameter", "n", "effekt", "p", "q", "p_ohne_Follikel", "bewertung"]].round(4).to_string(index=False))
