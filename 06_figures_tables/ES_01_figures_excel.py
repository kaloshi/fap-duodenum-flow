# ES_01 - ranked results of both panels: all figures in Prism style (common/prism_style.py) and one workbook with all values per panel.
# Order per panel: 1 adenoma vs normal, 2 Spigelman groups (0-II vs III-IV) x tissue, 3 Spigelman associations, 4 scheme; within each part ranked by q.
# Display of stored results (NF_01/02/02b/07, MAN_01, SG_01, MSP_01-03). Neutral codes (S01...) instead of donor and sample codes.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import labels  # noqa: E402
labels.activate()
from labels import en, name_einheit  # noqa: E402
import os
import sys
import shutil
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

E = cfg.stage("figures")
for _d in ['NKT', 'NKT/3_Assoziationen_Spigelman', 'NKT/2_Spigelman_Gruppen_x_Gewebe', 'NKT/1_Metriken_Adenom_vs_normal', 'MAC', 'MAC/3_Assoziationen_Spigelman', 'MAC/2_Spigelman_Gruppen_x_Gewebe', 'MAC/1_Metriken_Adenom_vs_normal']: os.makedirs(os.path.join(E, _d), exist_ok=True)
V = cfg.DATA
sys.path.insert(0, os.path.join(cfg.REPO, "common"))
from prism_style import RC, AD0, AD1, LINIE, TINTE, gepaart_prism, qtext  # noqa: E402

plt.rcParams.update(RC)
NKF = cfg.stage("nkt_final")
SPH = cfg.stage("nkt_spigelman")
MAN = cfg.stage("mac_adenoma")
MSP = cfg.stage("mac_spigelman")
SG = pd.read_csv(os.path.join(cfg.stage("spigelman_groups"), "SG_01_kontraste.csv"))
UNT = ["1_Metriken_Adenom_vs_normal", "2_Spigelman_Gruppen_x_Gewebe", "3_Assoziationen_Spigelman"]
WEISS = "#ffffff"

def wrap(t, w=22):
    return "\n".join(textwrap.wrap(t, w))


def speichern(fig, pfad):
    for ext in (".png", ".pdf"):
        fig.savefig(pfad + ext, dpi=300, facecolor=WEISS, bbox_inches="tight")
    plt.close(fig)


def raster(liste, plotfn, titel, pfad, nc=4, h=2.5):
    if not len(liste):
        return
    nr = int(np.ceil(len(liste) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(7.4, h * nr), squeeze=False, facecolor=WEISS)
    for ax, it in zip(axs.flat, liste):
        plotfn(ax, it)
    for ax in axs.flat[len(liste):]:
        ax.axis("off")
    fig.suptitle(titel, fontsize=8.5, fontweight="bold")
    plt.tight_layout(rect=(0, 0, 1, 0.965))
    speichern(fig, pfad)


def gruppiert_prism(ax, werte, titel, ylab, q1, q2, qi, fol=None):
    """werte: dict g (0/1) -> (a, b, fol_bool). Positionen 0/1 (Stadium 0–II), 2.4/3.4 (III–IV)."""
    lo, hi = np.inf, -np.inf
    for g, x0 in [(0, 0.0), (1, 2.4)]:
        a, b, f = werte[g]
        lo, hi = min(lo, np.nanmin(np.r_[a, b, 0])), max(hi, np.nanmax(np.r_[a, b]))
        for i in range(len(a)):
            ax.plot([x0, x0 + 1], [a[i], b[i]], color=LINIE, lw=0.7, zorder=1, ls="--" if f[i] else "-")
        for k, (v, col) in enumerate([(a, AD0), (b, AD1)]):
            ax.scatter(np.full((~f).sum(), x0 + k), v[~f], s=14, color=col, zorder=3, linewidths=0)
            if f.any():
                ax.scatter(np.full(f.sum(), x0 + k), v[f], s=24, marker="^", color=col, edgecolor="white", linewidths=0.4, zorder=4)
            if len(v):
                ax.plot([x0 + k - 0.28, x0 + k + 0.28], [np.median(v)] * 2, color=TINTE, lw=1.3, zorder=5)
    rng_ = hi - lo if hi > lo else 1
    top = hi + 0.08 * rng_
    for x0, q in [(0.0, q1), (2.4, q2)]:
        if np.isfinite(q) and q < 0.05:  # bracket only for q < 0.05
            ax.plot([x0, x0, x0 + 1, x0 + 1], [top - 0.03 * rng_, top, top, top - 0.03 * rng_], color=TINTE, lw=1.1, clip_on=False)
        ax.text(x0 + 0.5, top + 0.02 * rng_, qtext(q) if np.isfinite(q) else "n < 5", ha="center", va="bottom", fontsize=6.5, fontweight="bold")
    ax.set_ylim(lo, hi + 0.30 * rng_)
    ax.set_xticks([0, 1, 2.4, 3.4])
    ax.set_xticklabels(["Ad0", "Ad1", "Ad0", "Ad1"], fontsize=7.5, fontweight="bold")
    ax.set_xlim(-0.5, 3.9)
    for x0, t in [(0.5, "Stage 0–II"), (2.9, "Stage III–IV")]:
        ax.text(x0, -0.2, t, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.5, fontweight="bold")
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.set_title(titel + f"\ninteraction {qtext(qi)}", fontsize=7.5, fontweight="bold")
    ax.set_ylabel(ylab, fontsize=7, fontweight="bold")
    ax.tick_params(labelsize=7)


# ============================================================ NK/T ============================================================
def baue_nkt():
    Z = os.path.join(E, "NKT")
    for u in UNT:
        os.makedirs(os.path.join(Z, u), exist_ok=True)
    KP = pd.read_csv(os.path.join(SPH, "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
    W = pd.read_csv(os.path.join(NKF, "NF_01_je_probe.csv"), dtype={"spender": str})
    W = W.set_index("probe")
    PA = pd.read_csv(os.path.join(cfg.stage("nkt_spigelman_input"), "AN_04_paare.csv"))
    PA["spender"] = PA.ad0.map(W.spender)
    FOL = set(W.index[W.follikel_verdacht])
    fp = np.array([(a in FOL) or (b in FOL) for a, b in zip(PA.ad0, PA.ad1)])
    HA = pd.read_csv(os.path.join(NKF, "NF_07_adn_rangliste.csv"))
    # 1 Metriken
    def pl(ax, r):
        n, u = name_einheit(r.kennwert)
        gepaart_prism(ax, W.loc[PA.ad0, r.kennwert].values, W.loc[PA.ad1, r.kennwert].values, wrap(n), u, q=r.q_bh, fol=fp)
    sig = HA[(HA.q_bh < 0.05) & (HA.familie != "F1 Gating-Populationen") & ~HA.kennwert.str.contains("same value as F3", regex=False)]  # main part: cluster-defined populations only
    raster(list(sig.itertuples()), pl, f"NK/T – adenoma (Ad1) vs normal (Ad0): cluster-defined populations with q < 0.05, ranked ({len(PA)} pairs; ▲/dashed = follicle-suspect)",
           os.path.join(Z, UNT[0], "M01_ranked_Ad1_vs_Ad0"))
    for i, (fam, lab) in enumerate([("F1 Gating-Populationen", "gated populations"), ("F4 IE-TRM", "IE-TRM and CD8 TRM"), ("F2 Linien % L3", "lineages, % of lymphocytes"),
                                    ("F5 ILC", "ILC (alternative CD3− criterion)"), ("F3 Sublinien % L3", "sublineages, % of lymphocytes")]):
        if fam.startswith("F1"):
            continue  # F1 (gates/states) goes to the supplement, see below
        hh = HA[(HA.familie == fam) & ~HA.kennwert.str.contains("same value as F3", regex=False)]
        raster(list(hh.itertuples()), pl, f"NK/T – Ad1 vs Ad0: {lab} (family {fam[:2]}), ranked by q", os.path.join(Z, UNT[0], f"M{i + 2:02d}_{fam.replace(' ', '_').replace('%', 'pct')}"))
    SUPD = os.path.join(Z, "9_Supplement_gated_and_states"); os.makedirs(SUPD, exist_ok=True)
    f1 = HA[HA.familie == "F1 Gating-Populationen"]
    raster(list(f1[f1.kennwert.str.contains("[gated", regex=False)].itertuples()), pl, "NK/T – Ad1 vs Ad0, supplement: threshold-gated populations (gated, not lineage-restricted; family F1, values and q unchanged), ranked by q",
           os.path.join(SUPD, "S02_F1_gated_not_lineage-restricted"))
    raster(list(f1[f1.kennwert.str.contains("[state", regex=False)].itertuples()), pl, "NK/T – Ad1 vs Ad0, supplement: functional states, not lineages (family F1, values and q unchanged)",
           os.path.join(SUPD, "S03_F1_functional_states_not_lineages"), nc=2, h=2.7)
    # Zusammensetzung (gestapelt) – Prism-Stil
    KOMP = [("Linie: CD4 [cluster] (% L3)", "CD4 T"), ("Linie: CD8 [cluster] (% L3)", "CD8 T"), ("Linie: IEL-artige T (CD8dim/CD8−) (% L3)", "CD8dim/DN IEL-like T"), ("Linie: γδ T [cluster] (% L3)", "γδ T"),
            ("Linie: NK [cluster] (% L3)", "NK"), ("Linie: ILC [cluster] (% L3)", "ILC"), ("B-ähnlich (% L3)", "B-like (Lin+ HLA-DR+ CD3−)")]
    FARB = ["#1b1f6b", "#8e1b1b", "#c77c0e", "#6a3d9a", "#1b7a5a", "#3a8fc7", "#7a5c2e", "#bdbdbd"]
    fig, ax = plt.subplots(figsize=(4.2, 3.4), facecolor=WEISS)
    for xi, ad in enumerate(["Ad0", "Ad1"]):
        bot = 0.0
        vals = [W[W.ad == ad][k].mean() for k, _ in KOMP]
        vals.append(100 - sum(vals))
        for v, (lab, col) in zip(vals, [(l, c) for (_, l), c in zip(KOMP + [("", "Other (DP T, unassigned)")], FARB)]):
            ax.bar(xi, v, bottom=bot, color=col, width=0.6, edgecolor="white", linewidth=0.8, label=lab if xi == 0 else None)
            bot += v
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Ad0", "Ad1"], fontweight="bold")
    ax.set_ylabel("% of lymphocytes (mean)", fontweight="bold")
    ax.set_ylim(0, 100)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.legend(frameon=False, fontsize=6.5, bbox_to_anchor=(1.02, 1), loc="upper left")
    ax.set_title("Lymphocyte composition", fontweight="bold", fontsize=9)
    speichern(fig, os.path.join(Z, UNT[0], "M07_Zusammensetzung_Lymphozyten"))
    # IE vs non-IE in Prism style
    D9 = pd.read_csv(os.path.join(SPH, "SP_09_je_probe.csv"))
    RA = pd.read_csv(os.path.join(SPH, "SP_09_A_ie_vs_nichtie.csv"))
    ra = RA[RA.gewebe == "normal"].set_index("marker")
    MKS = [(d["marker"], d["label"]) for d in cfg.decision("figure_panels.yml")["nk_markers_ie_vs_non_ie"]]
    fig, axs = plt.subplots(1, 5, figsize=(7.4, 2.6), facecolor=WEISS)
    for ax, (m, lab) in zip(axs, MKS):
        a = D9[(D9.population == "Nicht-IE CD8 TRM") & (D9.gewebe == "normal")].set_index("probe")[f"pct_{m}"]
        b = D9[(D9.population == "IE-TRM") & (D9.gewebe == "normal")].set_index("probe")[f"pct_{m}"]
        d = pd.concat([a.rename("a"), b.rename("b")], axis=1).dropna()
        gepaart_prism(ax, d.a.values, d.b.values, lab, "% of cells" if m == MKS[0][0] else "", q=ra.loc[m, "q_bh"], fol=d.index.isin(FOL), xlab=("non-IE", "IE"))
    fig.suptitle("NK/T – NK-receptor phenotype of IE-TRM vs non-IE CD8 TRM (normal mucosa)", fontsize=8.5, fontweight="bold")
    plt.tight_layout(rect=(0, 0, 1, 0.93))
    speichern(fig, os.path.join(Z, UNT[0], "M08_NK-Rezeptor_IE_vs_nonIE"))
    # 2 Spigelman-Gruppen
    sg = SG[(SG.panel == "NK/T") & (SG.variante == "Hauptanalyse")]
    grp = KP.P2_stadium_III_IV
    pa = PA[PA.spender.isin(grp.dropna().index)].copy()
    pa["g"] = pa.spender.map(grp).astype(int)
    pa["f"] = [(a in FOL) or (b in FOL) for a, b in zip(pa.ad0, pa.ad1)]
    piv = sg.pivot_table(index="kennwert", columns=sg.kontrast.str[:2], values="q_bh")
    piv["qmin"] = piv[["K1", "K2", "I "]].min(axis=1)
    piv = piv.join(HA.set_index("kennwert")[["familie", "q_bh"]]).sort_values(["qmin", "q_bh"])
    pivA = piv.copy(); pivF1 = piv[piv.familie == "F1 Gating-Populationen"]; piv = piv[(piv.familie != "F1 Gating-Populationen") & ~piv.index.str.contains("same value as F3", regex=False)]

    def plg(ax, k):
        n, u = name_einheit(k)
        wv = {g: (W.loc[pa[pa.g == g].ad0, k].values.astype(float), W.loc[pa[pa.g == g].ad1, k].values.astype(float), pa[pa.g == g].f.values) for g in (0, 1)}
        wv = {g: (a[np.isfinite(a) & np.isfinite(b)], b[np.isfinite(a) & np.isfinite(b)], f[np.isfinite(a) & np.isfinite(b)]) for g, (a, b, f) in wv.items()}
        gruppiert_prism(ax, wv, wrap(n, 26), u, pivA.loc[k, "K1"], pivA.loc[k, "K2"], pivA.loc[k, "I "])
    key = list(piv.index[(piv.q_bh < 0.05) | (piv.qmin < 0.05)])
    raster(key, plg, f"NK/T – Ad1 vs Ad0 by Spigelman stage (0–II: {int((pa.g == 0).sum())} pairs, III–IV: {int((pa.g == 1).sum())} pairs); populations with a smallest q < 0.05, ranked",
           os.path.join(Z, UNT[1], "G01_Populationen_nach_Spigelman-Stadium"), nc=3, h=2.9)
    rest = [k for k in piv.index if k not in key]
    raster(rest, plg, "NK/T – Ad1 vs Ad0 by Spigelman stage: all other populations (ranked by smallest q)", os.path.join(Z, UNT[1], "G02_weitere_Populationen_nach_Spigelman-Stadium"), nc=3, h=2.9)
    raster(list(pivF1.index), plg, "NK/T – Ad1 vs Ad0 by Spigelman stage, supplement: gated populations and functional states (family F1; not lineage-restricted)",
           os.path.join(SUPD, "S04_F1_by_Spigelman_stage"), nc=3, h=2.9)
    # 3 associations (existing figures)
    alt = os.path.join(NKF, "Abbildungen")
    for src, dst in [("Figure3", "A01_IE-TRM_vs_Spigelman"), ("Figure4", "A03_NK_markers_vs_Spigelman"), ("FigureS2", "A04_readout_vs_Spigelman"),
                     ("FigureS3", "A05_inhibitory_receptors"), ("FigureS1", "A06_Spigelman_vs_Geschlecht_Run_Kalibrierung"), ("FigureS4", "A07_marker_by_run"),
                     ("FigureS5", "A08_B-Zellen_Follikel")]:
        for ext in (".png", ".pdf"):
            ziel = os.path.join(Z, UNT[2], dst + ext)
            shutil.copy2(os.path.join(alt, src + ext), ziel)
    for ext in (".png", ".pdf"):
        shutil.copy2(os.path.join(NKF, "Ergebnisse_NF07", "2_Assoziationen_Spigelman", "A02_ranked_Spigelman" + ext),
                     os.path.join(Z, UNT[2], "A02_ranked_Spigelman" + ext))
    # Excel
    ST = pd.read_csv(os.path.join(NKF, "NF_07_spigelman_signifikant.csv"))
    order = W.sort_values(["run"]).reset_index().sort_values(["run", "probe"]).spender.drop_duplicates().tolist()
    CODE = {s: f"S{i + 1:02d}" for i, s in enumerate(order)}

    def adn_blatt(fam):
        g = HA[HA.familie == fam]
        out = pd.DataFrame({"Spender": PA.spender.map(CODE).values, "Follikel_Verdacht_im_Paar": np.where(fp, "ja", "nein")})
        for k in g.kennwert:
            out[f"{k} | Ad0"] = W.loc[PA.ad0, k].values
            out[f"{k} | Ad1"] = W.loc[PA.ad1, k].values
        return out

    def gruppen_blatt(fam):
        ks = HA[HA.familie == fam].kennwert
        p2 = pa.sort_values(["g", "spender"], key=lambda s: s.map(CODE) if s.name == "spender" else s)
        out = pd.DataFrame({"Spender": p2.spender.map(CODE).values, "Spigelman_Stadium": np.where(p2.g == 1, "III–IV", "0–II"), "Follikel_Verdacht_im_Paar": np.where(p2.f, "ja", "nein")})
        for k in ks:
            for g, gl in [(0, "0–II"), (1, "III–IV")]:
                for ad, col in [("Ad0", "ad0"), ("Ad1", "ad1")]:
                    out[f"{k} | {gl} {ad}"] = np.where(p2.g == g, W.loc[p2[col], k].values, np.nan)
        return out
    SPX = {}
    for gw, sh in [("normal", "Spig_normal"), ("Adenom", "Spig_Adenom"), ("Δ Adenom − normal", "Spig_Delta")]:
        alt_x = pd.read_excel(os.path.join(NKF, "Ergebnisse_NF07", "NKT_Prism_Werte.xlsx"), sheet_name=sh)
        SPX[sh] = alt_x.drop(columns="Spigelman_0")
    sgt = sg.copy()
    sgt["kontrast_kurz"] = sgt.kontrast.str[:2].str.strip()
    sgt = sgt.sort_values(["q_bh", "p"])
    inhalt = pd.DataFrame({"Blatt": ["01_Rangliste_AdN", "02_Rangliste_Gruppen", "03_Rangliste_Spigelman", "AdN_*", "Gruppen_*", "Spig_*", "Fig_IE_vs_nonIE"],
                           "Inhalt": [f"Adenoma (Ad1) vs normal (Ad0), all {len(HA)} readouts, by q ({len(PA)} pairs) with r, 95% CI, sensitivity analyses",
                                      "Spigelman groups × tissue: K1 Ad1 vs Ad0 in 0–II, K2 in III–IV, K3/K4 III–IV vs 0–II per tissue, interaction; by q",
                                      "Spigelman associations q < 0.05 (exploratory), by q",
                                      "Prism Column table (paired): per readout Ad0 | Ad1, rows = pairs",
                                      "Prism: four columns per readout 0–II Ad0 | 0–II Ad1 | III–IV Ad0 | III–IV Ad1 (row = donor, empty cells = other group); copy per group for two before-after tables",
                                      "Prism XY table: X = Spigelman parameters, Y = readouts, rows = donors S01…",
                                      "Prism Column table (paired): IE-TRM vs non-IE CD8 TRM, normal mucosa"]})
    O = os.path.join(Z, "NKT_Prism_Werte.xlsx")
    with pd.ExcelWriter(O, engine="openpyxl") as xw:
        inhalt.to_excel(xw, sheet_name="00_Inhalt", index=False)
        HA.to_excel(xw, sheet_name="01_Rangliste_AdN", index=False)
        sgt.drop(columns=["panel"]).to_excel(xw, sheet_name="02_Rangliste_Gruppen", index=False)
        ST.drop(columns="p_ohne_Spigelman0").to_excel(xw, sheet_name="03_Rangliste_Spigelman", index=False)
        for fam in sorted(HA.familie.unique()):
            adn_blatt(fam).to_excel(xw, sheet_name=("AdN_" + fam)[:31], index=False)
            gruppen_blatt(fam).to_excel(xw, sheet_name=("Gruppen_" + fam)[:31], index=False)
        for sh, d in SPX.items():
            d.to_excel(xw, sheet_name=sh, index=False)
        pd.read_excel(os.path.join(NKF, "Ergebnisse_NF07", "NKT_Prism_Werte.xlsx"), sheet_name="Fig2C_IE_vs_nonIE").to_excel(xw, sheet_name="Fig_IE_vs_nonIE", index=False)
    return O, set(KP.index) | set(W.index)


# ============================================================ MAC ============================================================
def baue_mac():
    Z = os.path.join(E, "MAC")
    for u in UNT[:3]:
        os.makedirs(os.path.join(Z, u), exist_ok=True)
    KP = pd.read_csv(os.path.join(MSP, "MSP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
    W = pd.read_csv(os.path.join(MAN, "MAN_01_je_probe.csv"), dtype={"spender": str}).set_index("probe")
    PA = pd.read_csv(os.path.join(MAN, "MAN_01_paare.csv"), dtype={"spender": str})
    R = pd.read_csv(os.path.join(MAN, "MAN_01_adenom_normal.csv"))
    HA = R[R.variante == "Hauptanalyse"].copy()
    for v, c in [("ungewichtet", "ungew")]:
        s = R[R.variante == v].set_index("kennwert")
        HA[f"p_{c}"] = HA.kennwert.map(s.p)
        HA[f"q_{c}"] = HA.kennwert.map(s.q_bh)
    HA["ordnung"] = HA.familie.map({"FA Hauptlinien": 0, "FB Verhältnisse": 1, "FC Subsets (robust)": 2, "FC* Subsets (beschreibend)": 3})
    HA = HA.sort_values(["ordnung", "q_bh", "p"]).reset_index(drop=True)
    HA.insert(0, "rang", np.arange(1, len(HA) + 1))

    def pl(ax, r):
        n, u = name_einheit(r.kennwert)
        if " | " in n:
            n = n.split(" | ")[1]
        zus = " [run-dominated]" if r.run_dominiert else ""
        if "/ compartment" in n:
            u = "% of " + n.split("/ compartment ")[1] + " compartment"
        a_, b_ = W.loc[PA.ad0, r.kennwert].values.astype(float), W.loc[PA.ad1, r.kennwert].values.astype(float)
        npaar = int((np.isfinite(a_) & np.isfinite(b_)).sum())
        gepaart_prism(ax, a_, b_, wrap(n + zus + (f" (n = {npaar} pairs)" if npaar < len(PA) else ""), 24), u, q=r.q_bh)
    raster(list(HA[HA.familie.str.startswith(("FA", "FB"))].itertuples()), pl, f"MAC – adenoma (Ad1) vs normal (Ad0): main lineages and ratios ({len(PA)} pairs), ranked by q",
           os.path.join(Z, UNT[0], "M01_Hauptlinien_und_Verhaeltnisse_Ad1_vs_Ad0"), nc=3, h=2.7)
    for i, met in enumerate(["L", "K", "M"]):
        raster(list(HA[(HA.familie == "FC Subsets (robust)") & (HA.metrik == met)].itertuples()), pl,
               f"MAC – Ad1 vs Ad0, supplement: robust subsets ({ {'L': '% of leukocytes', 'K': '% of compartment', 'M': '% of macrophages'}[met] }); [run-dominated] = ≥ 80 % of cells from one run",
               os.path.join(Z, UNT[0], f"M{i + 2:02d}_Supplement_Subsets_{met}"))
    raster(list(HA[(HA.familie == "FC* Subsets (beschreibend)") & (HA.metrik == "L")].itertuples()), pl, "MAC – Ad1 vs Ad0, supplement: descriptive subsets (% of leukocytes), not interpreted",
           os.path.join(Z, UNT[0], "M05_Supplement_beschreibende_Subsets"))
    # composition without T/NK
    HL = ["B cells", "Plasma cells", "Macrophages", "Dendritic cells", "CD11b+CD24+ HLA-DR-lo, SSC hoch (Eos-Verdacht)", "Granulocytes"]
    FARB = ["#1b1f6b", "#3a8fc7", "#8e1b1b", "#c77c0e", "#6a3d9a", "#1b7a5a"]
    fig, ax = plt.subplots(figsize=(4.4, 3.4), facecolor=WEISS)
    Wm = W[W.index.isin(set(PA.ad0) | set(PA.ad1))]
    for xi, ad in enumerate(["Ad0", "Ad1"]):
        bot = 0.0
        for h, col in zip(HL, FARB):
            v = Wm[Wm.ad == ad][f"{h} (% Leukozyten)"].mean()
            ax.bar(xi, v, bottom=bot, color=col, width=0.6, edgecolor="white", linewidth=0.8, label=en(h) if xi == 0 else None)
            bot += v
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Ad0", "Ad1"], fontweight="bold")
    ax.set_ylabel("% of leukocytes (mean)", fontweight="bold")
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.legend(frameon=False, fontsize=6.3, bbox_to_anchor=(1.02, 1), loc="upper left")
    ax.set_title("Non-T/NK leukocyte composition", fontweight="bold", fontsize=9)
    speichern(fig, os.path.join(Z, UNT[0], "M06_Zusammensetzung_ohne_TNK"))
    # 2 Gruppen
    sg = SG[(SG.panel == "MAC") & (SG.variante == "Hauptanalyse")]
    grp = KP.P2_stadium_III_IV
    pa = PA[PA.spender.isin(grp.dropna().index)].copy()
    pa["g"] = pa.spender.map(grp).astype(int)
    piv = sg.pivot_table(index="kennwert", columns=sg.kontrast.str[:2], values="q_bh")
    piv["qmin"] = piv[["K1", "K2", "I "]].min(axis=1)
    piv = piv.join(HA.set_index("kennwert")[["familie", "metrik", "ordnung", "q_bh", "run_dominiert"]])

    def plg(ax, k):
        n, u = name_einheit(k)
        if " | " in n:
            n = n.split(" | ")[1]
        wv = {}
        for g in (0, 1):
            a, b = W.loc[pa[pa.g == g].ad0, k].values.astype(float), W.loc[pa[pa.g == g].ad1, k].values.astype(float)
            m = np.isfinite(a) & np.isfinite(b)
            wv[g] = (a[m], b[m], np.zeros(m.sum(), bool))
        gruppiert_prism(ax, wv, wrap(n + (" [run-dominated]" if piv.loc[k, "run_dominiert"] else ""), 26), u, piv.loc[k, "K1"], piv.loc[k, "K2"], piv.loc[k, "I "])
    main = piv[piv.ordnung <= 1].sort_values(["ordnung", "qmin"]).index.tolist()
    raster(main, plg, f"MAC – Ad1 vs Ad0 by Spigelman stage (0–II: {int((pa.g == 0).sum())} pairs, III–IV: {int((pa.g == 1).sum())} pairs): main lineages and ratios",
           os.path.join(Z, UNT[1], "G01_Hauptlinien_nach_Spigelman-Stadium"), nc=3, h=2.9)
    sup = piv[(piv.ordnung == 2) & (piv.metrik == "L")].sort_values("qmin").index.tolist()
    raster(sup, plg, "MAC – Ad1 vs Ad0 by Spigelman stage, supplement: robust subsets (% of leukocytes)", os.path.join(Z, UNT[1], "G02_Supplement_Subsets_nach_Spigelman-Stadium"), nc=3, h=2.9)
    # 3 Assoziationen (MSP, Stil frei)
    for src, dst in [("MSP_03_01_run_diagnostics", "A01_Spigelman_run_diagnostics"), ("MSP_02_01_rho_heatmap", "A02_rho_Heatmap_alle_Endpunkte"),
                     ("MSP_02_02_scatter", "A03_scatter_q_below_0.10")]:
        for ext in (".png", ".pdf"):
            shutil.copy2(os.path.join(MSP, "Abbildungen", src + ext), os.path.join(Z, UNT[2], dst + ext))
    # Excel
    order = sorted(set(W.spender.dropna()), key=lambda s: (W[W.spender == s].run.iloc[0], s))  # all MAC donors
    CODE = {s: f"S{i + 1:02d}" for i, s in enumerate(order)}
    RD = pd.read_csv(os.path.join(MSP, "MSP_03_run_diagnose.csv"))
    MSPT = pd.read_csv(os.path.join(MSP, "MSP_01_alle_tests.csv"))
    MW_ = pd.read_csv(os.path.join(MSP, "MSP_01_werte_je_spender.csv"), dtype={"spender": str})

    def adn_blatt(fams, met=None):
        g = HA[HA.familie.isin(fams) & ((HA.metrik == met) if met else True)]
        out = pd.DataFrame({"Spender": PA.spender.map(CODE).values})
        for k in g.kennwert:
            out[f"{k} | Ad0"] = W.loc[PA.ad0, k].values
            out[f"{k} | Ad1"] = W.loc[PA.ad1, k].values
        return out

    def gruppen_blatt(fams):
        ks = HA[HA.familie.isin(fams)].kennwert
        p2 = pa.assign(c=pa.spender.map(CODE)).sort_values(["g", "c"])
        out = pd.DataFrame({"Spender": p2.c.values, "Spigelman_Stadium": np.where(p2.g == 1, "III–IV", "0–II")})
        for k in ks:
            for g, gl in [(0, "0–II"), (1, "III–IV")]:
                for ad, col in [("Ad0", "ad0"), ("Ad1", "ad1")]:
                    out[f"{k} | {gl} {ad}"] = np.where(p2.g == g, W.loc[p2[col], k].values, np.nan)
        return out

    def spig_blatt(gw):
        sp = sorted(set(MW_.spender) & set(KP.index), key=lambda s: CODE.get(s, "S99" + s))
        out = pd.DataFrame({"Spender": [CODE.get(s, "") for s in sp]})
        PNM = {"P1_summe": "Spigelman sum", "P2_stadium_III_IV": "Stage III–IV (0/1)", "P3_summe_papille": "Sum incl. papilla", "P4_max_score": "Max. score",
               "P5_anzahl_polypen": "Duodenal polyps, n", "P6_groesse_mm": "Max. polyp size (mm)", "P7_papillenadenom": "Papillary adenoma (0/1)"}
        for p_, l in PNM.items():
            out[l] = KP.loc[sp, p_].values
        keys = MSPT[(MSPT.gewebe == gw) & ((MSPT.bereich.isin(["H", "V"]) & (MSPT.metrik.isin(["L", "K"]))))][["bereich", "metrik", "endpunkt"]].drop_duplicates()
        rob = RD[(RD.gewebe == gw) & (RD.bewertung == "Hinweis, robust innerhalb der Runs")][["bereich", "metrik", "endpunkt"]].drop_duplicates()
        for b, m_, ep in pd.concat([keys, rob]).drop_duplicates().itertuples(index=False):
            w = MW_[(MW_.gewebe == gw) & (MW_.bereich == b) & (MW_.metrik == m_) & (MW_.endpunkt == ep)].set_index("spender").wert
            out[f"{ep} [{b}/{m_}]"] = w.reindex(sp).values
        return out
    sgt = sg.drop(columns=["panel"]).sort_values(["q_bh", "p"])
    rob = RD.sort_values("q")
    inhalt = pd.DataFrame({"Blatt": ["01_Rangliste_AdN", "02_Rangliste_Gruppen", "03_Spigelman_Hauptfamilien", "04_Spigelman_Treffer_RunDiagnose", "AdN_*", "Gruppen_*", "Spig_*"],
                           "Inhalt": [f"Adenoma vs normal ({len(PA)} pairs): FA main lineages, FB ratios, FC subsets (supplement, run dominance), FC* descriptive; r, CI, sensitivity analyses",
                                      "Spigelman groups × tissue (K1–K4, interaction), by q",
                                      "Predefined main families Spigelman (P1 × main lineages, adenoma and normal)",
                                      "All Spigelman associations with q < 0.10 with supplementary run diagnostics, by q",
                                      "Prism Column table (paired): Ad0 | Ad1, rows = pairs",
                                      "Prism: 0–II Ad0 | 0–II Ad1 | III–IV Ad0 | III–IV Ad1 per readout",
                                      "Prism XY: X = Spigelman parameters, Y = main lineages/ratios and associations that fulfil the criteria of the run diagnostics, rows = donors"]})
    O = os.path.join(Z, "MAC_Prism_Werte.xlsx")
    with pd.ExcelWriter(O, engine="openpyxl") as xw:
        inhalt.to_excel(xw, sheet_name="00_Inhalt", index=False)
        HA.drop(columns=["variante", "ordnung"]).to_excel(xw, sheet_name="01_Rangliste_AdN", index=False)
        sgt.to_excel(xw, sheet_name="02_Rangliste_Gruppen", index=False)
        MSPT[MSPT.hauptfamilie.notna()].sort_values("p").to_excel(xw, sheet_name="03_Spigelman_Hauptfamilien", index=False)
        rob.to_excel(xw, sheet_name="04_Spigelman_Treffer_RunDiag", index=False)
        adn_blatt(["FA Hauptlinien", "FB Verhältnisse"]).to_excel(xw, sheet_name="AdN_FA_FB", index=False)
        for met in ["L", "K", "M"]:
            adn_blatt(["FC Subsets (robust)"], met).to_excel(xw, sheet_name=f"AdN_FC_{met}", index=False)
        adn_blatt(["FC* Subsets (beschreibend)"], "L").to_excel(xw, sheet_name="AdN_FCstern_L", index=False)
        gruppen_blatt(["FA Hauptlinien", "FB Verhältnisse"]).to_excel(xw, sheet_name="Gruppen_FA_FB", index=False)
        gruppen_blatt(["FC Subsets (robust)"]).to_excel(xw, sheet_name="Gruppen_FC", index=False)
        for gw, sh in [("normal", "Spig_normal"), ("Adenom", "Spig_Adenom"), ("Δ Adenom − normal", "Spig_Delta")]:
            spig_blatt(gw).to_excel(xw, sheet_name=sh, index=False)
    HA.to_csv(os.path.join(MAN, "MAN_02_rangliste.csv"), index=False)
    return O, set(KP.index) | set(W.index)


for fn in (baue_nkt, baue_mac):
    O, verboten = fn()
    xl = pd.ExcelFile(O)
    for sh in xl.sheet_names:
        d = xl.parse(sh, dtype=str)
        hits = [s for s in verboten if d.apply(lambda c: c.str.fullmatch(s, na=False)).any().any()]
        assert not hits, (O, sh, "ID/sample in Excel")
        assert not any(c.lower() in ("spender_id", "probe", "spender_intern") for c in d.columns), (O, sh)
    labels.relabel_workbook(O, O.replace(".xlsx", "_labelled.xlsx"))
    print("written:", O, "| sheets:", len(xl.sheet_names))
