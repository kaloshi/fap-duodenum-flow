# HM_03 - two NK/T figures and one table from stored results (values per sample are tested again and compared with the stored tables):
#   Fig_NK_character: (A) NK receptors on IE-TRM vs non-IE CD8 Trm in normal mucosa (SP_09 A), (B) one share of the decomposition SP_14 C against the
#   Spigelman sum (markers and share: local decision file figure_panels.yml); Fig_exhaustion_CD8Trm: PD-1, TIM-3, TIGIT, LAG-3 on CD8 Trm, adenoma vs normal (SP_11 Z3; q = BH over the functional markers);
#   Table_expression_adenoma_vs_normal_CD8Trm.xlsx: all markers of SP_11 Z3.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import os
import numpy as np, pandas as pd
from scipy.stats import rankdata, norm, spearmanr, wilcoxon
import figure_style as ST
import matplotlib.pyplot as plt
plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})
SPH, NFD = cfg.stage("nkt_spigelman"), cfg.stage("nkt_final"); OUT = os.path.join(cfg.stage("figures"), "NKT", "10_Supplement_NK_exhaustion"); os.makedirs(OUT, exist_ok=True)
z4 = lambda d: d.assign(spender=d.spender.astype(str).str.zfill(4))
NF = z4(pd.read_csv(os.path.join(NFD, "NF_01_je_probe.csv"), dtype={"spender": str})); PA = pd.read_csv(os.path.join(cfg.stage("nkt_spigelman_input"), "AN_04_paare.csv"))
KP = z4(pd.read_csv(os.path.join(SPH, "SP_01_klinik_je_spender.csv"), dtype={"spender": str})).set_index("spender")
FOL = set(NF.probe[NF.follikel_verdacht]); FOLG = {g: set(NF.spender[NF.follikel_verdacht & (NF.ad == a)]) for g, a in (("normal", "Ad0"), ("Adenom", "Ad1"))}


def wil(b, a):
    """Paired Wilcoxon as NF_01."""
    d = np.asarray(b, float) - np.asarray(a, float); x = d[d != 0]; n = len(x)
    if n == 0: return 1.0
    r = rankdata(np.abs(x))
    if n < 50 and len(np.unique(r)) == n and n == len(d): return float(wilcoxon(b, a, method="exact").pvalue)
    v = r[x > 0].sum(); z = v - n * (n + 1) / 4; _, nt = np.unique(r, return_counts=True)
    sg = np.sqrt(n * (n + 1) * (2 * n + 1) / 24 - (nt ** 3 - nt).sum() / 48); z = (z - np.sign(z) * 0.5) / sg
    return float(2 * min(norm.cdf(z), norm.sf(z)))


qt = lambda q: "q < 0.001" if q < 0.001 else f"q = {q:.3f}" if q < 0.1 else f"q = {q:.2f}"
W_ = ST.BREITE_CM; LOG = []; FP = cfg.decision("figure_panels.yml")
# ---------------- figure 1 ----------------
S9 = pd.read_csv(os.path.join(SPH, "SP_09_je_probe.csv")); A9 = pd.read_csv(os.path.join(SPH, "SP_09_A_ie_vs_nichtie.csv")).drop_duplicates()
A9 = A9[A9.gewebe == "normal"].set_index("marker"); get = lambda pop: S9[(S9.population == pop) & (S9.gewebe == "normal")].set_index("probe")
IE, NI = get("IE-TRM"), get("Nicht-IE CD8 TRM"); H1 = 10.9
fig = plt.figure(figsize=(W_ * ST.CM, H1 * ST.CM)); ax = lambda x0, y0, w, h: fig.add_axes([x0 / W_, y0 / H1, w / W_, h / H1])
for i, (m, lab) in enumerate([(d["marker"], d["label"]) for d in FP["hm03_nk_markers"]]):
    d = pd.concat([IE[f"pct_{m}"].rename("ie"), NI[f"pct_{m}"].rename("ni")], axis=1).dropna()
    assert len(d) == A9.loc[m, "n"], m
    a_ = ax(1.25 + i * 5.0, 6.3, 3.4, 3.3)
    ST.gepaart(a_, d.ni.values, d.ie.values, labels=("non-IE", "IE"), ylabel="% of CD8 Trm" if i == 0 else None, titel=f"{lab}\n{qt(A9.loc[m, 'q_bh'])}"); a_.set_ylim(0, 100)
ST.buchstabe(fig, 0.05, H1 - 0.05, "A", H1); fig.text(1.05 / W_, (H1 - 0.12) / H1, "IE-TRM vs non-IE CD8 Trm, normal mucosa", fontsize=7, va="top")
Q14 = pd.read_csv(os.path.join(SPH, "SP_14_C_spigelman.csv")); W14 = z4(pd.read_csv(os.path.join(SPH, "SP_14_C_werte_je_spender.csv"), dtype={"spender": str}))
AS_ = FP["hm03_association"]; K1 = AS_["readout"]; r = Q14[(Q14.gewebe == AS_["tissue"]) & (Q14.parameter == "P1_summe") & (Q14.bezug == "Quotient") & (Q14.kennwert == K1)].iloc[0]
w = W14[(W14.gewebe == AS_["tissue"]) & (W14.bezug == "Quotient") & (W14.kennwert == K1)].set_index("spender").wert; w = w[w.index.isin(KP.index)]
rho, p = spearmanr(KP.loc[w.index, "P1_summe"].astype(float), w.values); assert len(w) == r.n and abs(rho - r.rho) < 1e-9 and abs(p - r.p) < 1e-9
aD = ax(1.45, 1.35, 9.0, 3.4)
ST.streuung(aD, KP.loc[w.index, "P1_summe"].values, w.values, w.index.isin(FOLG[AS_["tissue"]]), np.zeros(len(w), bool), "Spigelman sum", ylabel=AS_["ylabel"], jitter=0.12)
aD.set_title(f"{AS_['title']}: ρ = {rho:.2f}, n = {len(w)}, {qt(r.q_bh)}", fontsize=7, loc="left", pad=3); ST.buchstabe(fig, 0.05, 5.35, "B", H1)
han = [plt.Line2D([], [], marker="o", ls="", color=ST.BLAU, markeredgecolor="white", markersize=4.5), plt.Line2D([], [], marker="^", ls="", markerfacecolor="none", markeredgecolor=ST.ORANGE, markersize=4.5)]
fig.legend(han, ["patient", "follicle-suspect sample"], loc="center left", bbox_to_anchor=(11.2 / W_, 3.05 / H1), ncol=1, fontsize=7, frameon=False, handletextpad=0.3)
ST.pruefe_texte(fig, "Fig_NK_character", LOG); ST.speichern(fig, os.path.join(OUT, "Fig_NK_character"))
# ---------------- figure 2 ----------------
K11 = pd.read_csv(os.path.join(SPH, "SP_11_kennwerte_je_probe.csv")); Z3 = pd.read_csv(os.path.join(SPH, "SP_11_Z3_adenom_vs_normal.csv"))
kt = K11[K11.population == "CD8 Trm"].set_index("probe"); z3 = Z3[Z3.population == "CD8 Trm"].set_index("marker"); H2 = 5.6
fig = plt.figure(figsize=(W_ * ST.CM, H2 * ST.CM)); ax = lambda x0, y0, w, h: fig.add_axes([x0 / W_, y0 / H2, w / W_, h / H2])
for i, (mk, nm) in enumerate([("PD-1", "PD-1"), ("TIM-3", "TIM-3"), ("TIGIT", "TIGIT"), ("CD223", "LAG-3 (CD223)")]):
    x = pd.DataFrame({"n0": kt[mk].reindex(PA.ad0).values, "n1": kt[mk].reindex(PA.ad1).values, "f": PA.ad0.isin(FOL).values | PA.ad1.isin(FOL).values}).dropna()
    assert len(x) == z3.loc[mk, "n_paare"] and abs(wil(x.n1.values, x.n0.values) - z3.loc[mk, "p"]) < 1e-9, mk
    a_ = ax(1.25 + i * 3.75, 0.75, 2.55, 3.65); ST.buchstabe(fig, 0.05 + i * 3.75, H2 - 0.05, "ABCD"[i], H2)
    ST.gepaart(a_, x.n0.values, x.n1.values, markiert=x.f.values, ylabel="median expression (arcsinh)" if i == 0 else None, titel=f"{nm}, n = {len(x)}\nq = {z3.loc[mk, 'q_bh']:.2f}")
ST.pruefe_texte(fig, "Fig_exhaustion_CD8Trm", LOG); ST.speichern(fig, os.path.join(OUT, "Fig_exhaustion_CD8Trm"))
# ---------------- table ----------------
POP = {"IE-TRM": "IE-TRM (CD8 Trm CD94+CD39+CD103high)", "Nicht-IE CD8 TRM": "Non-IE CD8 Trm", "CD8 Trm": "CD8 Trm (cluster)"}
E = pd.DataFrame({"Population": Z3.population.map(POP), "Marker": Z3.marker, "Marker type": np.where(Z3.identitaet, "identity marker (descriptive, not tested)", "functional marker (tested)"),
                  "n pairs": Z3.n_paare, "Median normal (arcsinh)": Z3.median_normal, "Median adenoma (arcsinh)": Z3.median_adenom, "Δz (median of paired differences / SD)": Z3.median_dz,
                  "Pairs with adenoma higher": Z3.adenom_hoeher, "P (paired Wilcoxon)": Z3.p, "q (BH within population)": Z3.q_bh})
E.assign(_i=Z3.identitaet.astype(int)).sort_values(["Population", "_i", "P (paired Wilcoxon)"]).drop(columns="_i").to_excel(os.path.join(OUT, "Table_expression_adenoma_vs_normal_CD8Trm.xlsx"), index=False)
print("\n".join(LOG))
