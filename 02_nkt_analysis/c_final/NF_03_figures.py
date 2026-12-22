# NF_03 - NK/T final: figures and table 1 (display of stored results).
# Cohort numbers are taken from the data; panels that show single readouts are selected in the local decision file figure_panels.yml;
# follicle-suspect samples (B-like >= 5 % of L3) are open orange triangles; % of lymphocytes = L3 (NF_02/NF_02b).
# No donor codes in figures.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402
import labels  # noqa: E402
labels.activate()
_os.chdir(cfg.stage("nkt_final"))
for _d in ['Abbildungen']: _os.makedirs(_d, exist_ok=True)
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from scipy.stats import spearmanr, mannwhitneyu, kruskal

H = cfg.stage("nkt_final")
FP = cfg.decision("figure_panels.yml")   # which single readouts are drawn
V = cfg.DATA
SPH = cfg.stage("nkt_spigelman")
A = cfg.stage("nkt_spigelman_input")
O = os.path.join(H, "Abbildungen")
os.makedirs(O, exist_ok=True)
BLAU, ORANGE, TINTE, GRAU, HELL, WEISS = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df", "#ffffff"
SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.edgecolor": GRAU, "axes.labelcolor": TINTE, "xtick.color": GRAU, "ytick.color": GRAU,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none"})
KP = pd.read_csv(os.path.join(SPH, "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
NF = pd.read_csv(os.path.join(H, "NF_01_je_probe.csv"), dtype={"spender": str})
NF = NF.copy()
P = NF[["probe", "spender", "ad", "run", "n_analyse", "L3"]].copy()
PA = pd.read_csv(os.path.join(A, "AN_04_paare.csv"))
cfg.expect("nkt_pairs", len(PA))
R1 = pd.read_csv(os.path.join(H, "NF_01_ad0_ad1.csv"))
R1H = R1[R1.variante.str.startswith("Haupt")].set_index("kennwert")
FOL = set(NF.probe[NF.follikel_verdacht])
FOLN = set(NF.spender[NF.follikel_verdacht & (NF.ad == "Ad0")])
FOLA = set(NF.spender[NF.follikel_verdacht & (NF.ad == "Ad1")])
FOLGW = {"normal": FOLN, "Adenom": FOLA, "Δ": FOLN | FOLA, "Δ Adenom − normal": FOLN | FOLA}
S0 = set(KP.index[KP.P1_summe == 0])
rng = np.random.default_rng(20261113)
PN = {"P1_summe": "Spigelman sum", "P3_summe_papille": "Sum incl. papilla", "P4_max_score": "Max. score", "P5_anzahl_polypen": "Polyp number", "P6_groesse_mm": "Max. size (mm)"}
WERTE = []  # all numbers shown in titles, for the comparison in R


def stil(ax, grid=True):
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    if grid:
        ax.grid(axis="y", color=HELL, linewidth=0.5)
        ax.set_axisbelow(True)


def buchst(ax, b, x=-0.2, y=1.08):
    ax.text(x, y, b, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left", color=TINTE)


def ptxt(p):
    return f"P = {p:.3f}" if p >= 0.001 else f"P = {p:.1e}"


def qtxt(q):
    return f"q = {q:.3f}" if q >= 0.001 else f"q = {q:.1e}"


def streu(ax, x, y, ids, xl, yl, titel=None, gw=None, delta=False, jitter=0.15, q=None, abb=""):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    r, p = spearmanr(x, y)
    xj = x + rng.uniform(-jitter, jitter, len(x))
    so = np.array([i in S0 for i in ids])
    fo = np.array([i in FOLGW.get(gw, set()) for i in ids])
    if delta:
        ax.axhline(0, color=GRAU, linewidth=0.6, zorder=1)
    m = ~so & ~fo
    ax.scatter(xj[m], y[m], s=16, color=BLAU, edgecolor=WEISS, linewidth=0.6, zorder=3)
    ax.scatter(xj[so], y[so], s=18, facecolor="none", edgecolor=TINTE, linewidth=0.8, zorder=4)
    ax.scatter(xj[fo], y[fo], s=24, marker="^", facecolor="none", edgecolor=ORANGE, linewidth=0.9, zorder=5)
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)
    zus = f"ρ = {r:.2f}, {ptxt(p)}, n = {len(x)}" if q is None else f"ρ = {r:.2f}, {ptxt(p)}\nn = {len(x)}, {qtxt(q)}"
    ax.set_title((titel + "\n" if titel else "") + zus, fontsize=6.8, loc="left", color=TINTE)
    stil(ax)
    WERTE.append(dict(abbildung=abb, panel=(titel or yl).replace("\n", " "), rho=r, p=p, n=len(x), q=q))
    return r, p


def gepaart(ax, a, b, labs, yl, titel, p=None, q=None, fol=None, abb=""):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    fol = np.zeros(len(a), bool) if fol is None else np.asarray(fol, bool)
    for i in range(len(a)):
        ax.plot([0, 1], [a[i], b[i]], color="#f5b89f" if fol[i] else "#9ec5f4", linewidth=0.6, zorder=2)
    for k, v in enumerate([a, b]):
        ax.scatter(np.full((~fol).sum(), k), v[~fol], s=12, color=BLAU, edgecolor=WEISS, linewidth=0.5, zorder=3)
        ax.scatter(np.full(fol.sum(), k), v[fol], s=18, marker="^", facecolor="none", edgecolor=ORANGE, linewidth=0.8, zorder=4)
        ax.plot([k - 0.18, k + 0.18], [np.median(v)] * 2, color=TINTE, linewidth=1.4, zorder=5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(labs)
    ax.set_xlim(-0.45, 1.45)
    ax.set_ylabel(yl)
    t = ""
    if p is not None:
        t = ptxt(p) + (f", {qtxt(q)}" if q is not None else "")
    ax.set_title(titel + ("\n" + t if t else ""), fontsize=6.8, loc="left", color=TINTE)
    stil(ax)
    WERTE.append(dict(abbildung=abb, panel=titel.replace("\n", " "), p=p, q=q, n=len(a)))


def legende_marker(fig, y=0.005):
    h = [Line2D([], [], marker="o", ls="", color=BLAU, markeredgecolor=WEISS, markersize=4.5, label="Sample / patient"),
         Line2D([], [], marker="^", ls="", markerfacecolor="none", markeredgecolor=ORANGE, markersize=5, label="Follicle-suspect (B-like ≥ 5% of lymphocytes)")]
    fig.legend(handles=h, loc="lower center", ncol=2, frameon=False, fontsize=6.2, bbox_to_anchor=(0.5, y))


def speichern(fig, name):
    fig.savefig(os.path.join(O, name + ".png"), dpi=300, facecolor=WEISS)
    fig.savefig(os.path.join(O, name + ".pdf"), facecolor=WEISS)
    plt.close(fig)


def ci_rho(r, n):
    se = np.sqrt((1 + r ** 2 / 2) / (n - 3))
    z = np.arctanh(r)
    return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)


def fol_paar(pa):
    return np.array([(x in FOL) or (y in FOL) for x, y in zip(pa.ad0, pa.ad1)])


# ======================= table 1 =======================
flow = sorted(P.spender.unique())
K = KP.loc[[s for s in flow if s in KP.index]]
SX = NF.drop_duplicates("spender").set_index("spender").sex
t1 = [("Patients with flow cytometry data, n", f"{len(flow)}"),
      ("Female / male, n", f"{(SX == 'w').sum()} / {(SX == 'm').sum()}"),
      ("Age at sampling, median (IQR), y", "[to be added]"),
      ("Spigelman data available, n", f"{len(K)}"),
      ("Spigelman stage 0 / I / II / III / IV, n", " / ".join(str(int((K.stadium == s).sum())) for s in ["0", "I", "II", "III", "IV"])),
      ("Spigelman sum (without papilla), median (IQR)", f"{K.P1_summe.median():.0f} ({K.P1_summe.quantile(.25):.0f}–{K.P1_summe.quantile(.75):.0f})"),
      ("Number of duodenal polyps, median (IQR)", f"{K.P5_anzahl_polypen.median():.0f} ({K.P5_anzahl_polypen.quantile(.25):.0f}–{K.P5_anzahl_polypen.quantile(.75):.0f})"),
      ("Maximal polyp size, median (IQR), mm", f"{K.P6_groesse_mm.median():.0f} ({K.P6_groesse_mm.quantile(.25):.0f}–{K.P6_groesse_mm.quantile(.75):.0f})"),
      ("Tubular histology / low-grade dysplasia, n", f"{(K.histologie == 'tubulär').sum()} / {(K.dysplasie == 'LGIEN').sum()}"),
      ("Papillary adenoma, n", f"{int(K.P7_papillenadenom.sum())}"),
      ("Samples analysed (normal / adenoma), n", f"{(P.ad == 'Ad0').sum()} / {(P.ad == 'Ad1').sum()}"),
      ("Matched normal–adenoma pairs, n", f"{len(PA)}"),
      ("Acquisition runs, n", f"{P.run.nunique()}"),
      ("Lymphocytes analysed incl. B-like cells (L3), total (median per sample)", f"{int(P.L3.sum()):,} ({P.L3.median():,.0f})"),
      ("Follicle-suspect samples (B-like ≥ 5% of L3), n (normal / adenoma)", f"{len(FOL)} ({len(FOLN)} / {len(FOLA)})")]
T1 = pd.DataFrame(t1, columns=["Characteristic", "Value"])
T1.to_csv(os.path.join(O, "Tabelle1_Kohorte.csv"), index=False)
DK = pd.DataFrame({"P1": K.P1_summe, "sex": K.index.map(SX), "run": K.index.map(P.groupby("spender").run.first())})
p_sex = mannwhitneyu(DK[DK.sex == "w"].P1, DK[DK.sex == "m"].P1, alternative="two-sided").pvalue
p_run = kruskal(*[g.P1.values for _, g in DK.groupby("run")]).pvalue

# ======================= figure 1 =======================
fig = plt.figure(figsize=(7.2, 6.6), facecolor=WEISS)
gs = fig.add_gridspec(3, 5, height_ratios=[0.65, 1.1, 0.75], hspace=0.75, wspace=0.75, bottom=0.12)
ax = fig.add_subplot(gs[0, :])
ax.axis("off")
boxes = [(0.00, f"{len(flow)} patients with FAP\nsurveillance\nendoscopy"),
         (0.205, f"Paired biopsies\nnormal mucosa (n = {(P.ad == 'Ad0').sum()})\nadenoma (n = {(P.ad == 'Ad1').sum()})\n{len(PA)} pairs"),
         (0.41, f"33-parameter\nspectral flow\ncytometry\n({P.run.nunique()} runs)"),
         (0.615, "AutoSpectral\nunmixing; FlowSOM\n+ Boolean T-cell\nsublineages"),
         (0.82, "Per-patient\nmodified Spigelman\nscore (highest up\nto sampling)")]
for x0, t in boxes:
    ax.add_patch(FancyBboxPatch((x0 + 0.005, 0.05), 0.165, 0.9, boxstyle="round,pad=0.01,rounding_size=0.02", facecolor="#eef4fc", edgecolor=BLAU, linewidth=0.8, transform=ax.transAxes))
    ax.text(x0 + 0.0875, 0.5, t, ha="center", va="center", fontsize=6.3, color=TINTE, transform=ax.transAxes)
for x0 in [0.172, 0.377, 0.582, 0.787]:
    ax.annotate("", xy=(x0 + 0.035, 0.5), xytext=(x0 + 0.002, 0.5), xycoords="axes fraction", arrowprops=dict(arrowstyle="-|>", color=GRAU, lw=0.8))
buchst(ax, "A", x=-0.03, y=0.92)
ax = fig.add_subplot(gs[1, 0])
st = ["0", "I", "II", "III", "IV"]
cnt = [int((K.stadium == s).sum()) for s in st]
ax.bar(range(5), cnt, color=BLAU, width=0.7)
for i, c in enumerate(cnt):
    ax.text(i, c + 0.6, str(c), ha="center", fontsize=6.5, color=TINTE)
ax.set_xticks(range(5))
ax.set_xticklabels(st)
ax.set_xlabel("Spigelman stage")
ax.set_ylabel("Patients, n")
ax.set_ylim(0, max(cnt) + 4)
stil(ax)
buchst(ax, "B", x=-0.55)
NFI = NF.set_index("probe")
PAN = [(d["readout"], d["title"]) for d in FP["nf03_figure1c"]]
fp = fol_paar(PA)
for k, (c, lab) in enumerate(PAN):
    ax = fig.add_subplot(gs[1, k + 1])
    gepaart(ax, NFI.loc[PA.ad0, c].values, NFI.loc[PA.ad1, c].values, ["N", "A"], "%", lab, p=R1H.loc[c, "p"], q=R1H.loc[c, "q_bh"], fol=fp, abb="Figure1C")
    if k == 0:
        buchst(ax, "C", x=-0.55)
# D: composition, % of L3 (mean per tissue)
KOMP = [("Linie: CD4 [cluster] (% L3)", "CD4 T"), ("Linie: CD8 [cluster] (% L3)", "CD8 T"), ("Linie: IEL-artige T (CD8dim/CD8−) (% L3)", "CD8dim/DN IEL-like T"), ("Linie: γδ T [cluster] (% L3)", "γδ T"),
        ("Linie: NK [cluster] (% L3)", "NK"), ("Linie: ILC [cluster] (% L3)", "ILC"), ("B-ähnlich (% L3)", "B-like (Lin+ HLA-DR+ CD3−)")]
FARB = ["#0072B2", "#D55E00", "#E69F00", "#CC79A7", "#009E73", "#56B4E9", "#7a5c2e", "#b3b3b3"]
NF["Other (% L3)"] = 100 - NF[[k for k, _ in KOMP]].sum(axis=1)
KOMP.append(("Other (% L3)", "Other (DP T, unassigned)"))
ax = fig.add_subplot(gs[2, :3])
komp = []
for yi, (ad, lab) in enumerate([("Ad0", "Normal mucosa"), ("Ad1", "Adenoma")]):
    left = 0.0
    for (k, kl), col in zip(KOMP, FARB):
        v = NF[NF.ad == ad][k].mean()
        ax.barh(yi, v, left=left, color=col, height=0.6, edgecolor=WEISS, linewidth=1.0, label=kl if yi == 0 else None)
        komp.append(dict(gewebe=lab, population=kl, mittel_pct_L3=v))
        left += v
ax.set_yticks([0, 1])
ax.set_yticklabels(["Normal mucosa", "Adenoma"])
ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xlabel("% of lymphocytes incl. B-like cells (mean per tissue)")
stil(ax, grid=False)
ax.legend(frameon=False, fontsize=5.8, ncol=2, bbox_to_anchor=(1.02, 1.05), loc="upper left")
buchst(ax, "D", x=-0.2, y=1.05)
pd.DataFrame(komp).to_csv(os.path.join(O, "Fig1D_zusammensetzung.csv"), index=False)
legende_marker(fig)
speichern(fig, "Figure1")

# ======================= figure 2 (NK-receptor phenotype; data SP_09) =======================
D9 = pd.read_csv(os.path.join(SPH, "SP_09_je_probe.csv"))
RA = pd.read_csv(os.path.join(SPH, "SP_09_A_ie_vs_nichtie.csv"))
POPS = [("IE-TRM", "IE-TRM"), ("Nicht-IE CD8 TRM", "Non-IE CD8 TRM"), ("CD8 CD69− (Referenz)", "CD8 CD69−"), ("IEL-artige T (Referenz)", "CD8dim/DN IEL-like T"),
        ("γδ T (Referenz)", "γδ T"), ("NK CD3− (Referenz)", "NK (CD3−)")]
MKS = [("CD94", "CD94"), ("CD56", "CD56"), ("NKp44", "NKp44"), ("GranzymeB", "Granzyme B"), ("CD49a", "CD49a"), ("CD39", "CD39"), ("CD103", "CD103"), ("NKp80", "NKp80†")]
fig = plt.figure(figsize=(7.2, 6.4), facecolor=WEISS)
gs = fig.add_gridspec(2, 5, height_ratios=[1.15, 1], hspace=0.62, wspace=0.95, left=0.17, right=0.86, bottom=0.12)
ax = fig.add_subplot(gs[0, :3])
M = np.array([[D9[(D9.population == p) & (D9.gewebe == "normal") & (D9.n >= 30)][f"pct_{m}"].median() for m, _ in MKS] for p, _ in POPS])
cm = LinearSegmentedColormap.from_list("seq", ["#f4f8fd"] + SEQ)
im = ax.imshow(M, cmap=cm, vmin=0, vmax=100, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        ax.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center", fontsize=6.3, color=WEISS if M[i, j] > 55 else TINTE)
ax.set_xticks(range(len(MKS)))
ax.set_xticklabels([l for _, l in MKS], rotation=40, ha="right")
ax.set_yticks(range(len(POPS)))
ax.set_yticklabels([l for _, l in POPS])
ax.tick_params(length=0)
for s_ in ax.spines.values():
    s_.set_visible(False)
cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02, shrink=0.8)
cb.ax.set_title("%", fontsize=6.3)
cb.outline.set_visible(False)
ax.set_title("Marker positivity (vs. paired unstained control), normal mucosa, median", fontsize=7.2, loc="left", color=TINTE)
buchst(ax, "A", x=-0.42, y=1.06)
ax = fig.add_subplot(gs[0, 3:])
cols = [c for c in D9.columns if c.startswith("kombi_")]
stack = {}
for gw, gl in [("normal", "N"), ("Adenom", "A")]:
    for p, pl in [("IE-TRM", "IE"), ("Nicht-IE CD8 TRM", "non-IE")]:
        g = D9[(D9.population == p) & (D9.gewebe == gw) & (D9.n >= 30)].dropna(subset=cols)
        k = np.zeros(4)
        for c in cols:
            k[c.count("+")] += g[c].mean()
        stack[f"{pl}\n{'normal' if gl == 'N' else 'adenoma'}"] = k
labs = list(stack)
bot = np.zeros(len(labs))
ORD = [SEQ[0], SEQ[2], SEQ[4], SEQ[6]]
for j in range(4):
    v = np.array([stack[l][j] for l in labs])
    ax.bar(range(len(labs)), v, bottom=bot, color=ORD[j], width=0.72, edgecolor=WEISS, linewidth=1.0, label=f"{j}")
    bot += v
ax.set_xticks(range(len(labs)))
ax.set_xticklabels(labs)
ax.set_ylim(0, 100)
ax.legend(title="n positive", fontsize=6, title_fontsize=6, frameon=False, bbox_to_anchor=(1.0, 1.0), loc="upper left")
ax.set_title("CD56/NKp44/GzmB co-expression\n(% of cells, mean)", fontsize=7.5, loc="left", color=TINTE)
ax.tick_params(axis="x", labelsize=6.2)
stil(ax)
buchst(ax, "B", x=-0.32, y=1.06)
ra = RA[RA.gewebe == "normal"].set_index("marker")
for k, (m, lab) in enumerate([(d["marker"], d["label"]) for d in FP["nk_markers_ie_vs_non_ie"]]):
    ax = fig.add_subplot(gs[1, k])
    a = D9[(D9.population == "IE-TRM") & (D9.gewebe == "normal")].set_index("probe")[f"pct_{m}"]
    b = D9[(D9.population == "Nicht-IE CD8 TRM") & (D9.gewebe == "normal")].set_index("probe")[f"pct_{m}"]
    d = pd.concat([a.rename("a"), b.rename("b")], axis=1).dropna()
    gepaart(ax, d.b.values, d.a.values, ["Non-IE", "IE"], "% of cells" if k == 0 else "", lab, p=ra.loc[m, "p"], q=ra.loc[m, "q_bh"], fol=d.index.isin(FOL), abb="Figure2C")
    if k == 0:
        buchst(ax, "C", x=-0.5)
legende_marker(fig)
speichern(fig, "Figure2")

# ======================= figure 3 (IE-TRM vs Spigelman) =======================
IE = NF.copy()
IE["gewebe"] = np.where(IE.ad == "Ad0", "normal", "Adenom")
t = IE.pivot_table(index="spender", columns="gewebe", values="IE-TRM (% CD8 Trm)", aggfunc="mean")
P3 = FP["nf03_figure3b"]
tr = IE.pivot_table(index="spender", columns="gewebe", values=P3["readout"], aggfunc="mean")
fig = plt.figure(figsize=(7.2, 5.8), facecolor=WEISS)
gs = fig.add_gridspec(2, 4, hspace=0.75, wspace=0.75, bottom=0.13)
reihen = [("normal", t["normal"].dropna(), "Normal mucosa", "IE-TRM (% of CD8 TRM)"), ("Adenom", t["Adenom"].dropna(), "Adenoma", "IE-TRM (% of CD8 TRM)"),
          ("Δ", (t["Adenom"] - t["normal"]).dropna(), "Adenoma − normal", "Δ IE-TRM (percentage points)")]
for k, (g, s, ti, yl) in enumerate(reihen):
    s = s[s.index.isin(KP.index)]
    ax = fig.add_subplot(gs[0, k])
    streu(ax, KP.loc[s.index, "P1_summe"], s.values, s.index, "Spigelman sum", yl, ti, gw=g, delta=(g == "Δ"), abb="Figure3A")
    if k == 0:
        buchst(ax, "A", x=-0.42)
s = tr[P3["tissue"]].dropna()
s = s[s.index.isin(KP.index)]
ax = fig.add_subplot(gs[0, 3])
streu(ax, KP.loc[s.index, "P1_summe"], s.values, s.index, "Spigelman sum", P3["ylabel"], P3["title"], gw=P3["tissue"], abb="Figure3B")
buchst(ax, "B", x=-0.42)
ax = fig.add_subplot(gs[1, :2])
fr = []
for gw, lab in [("normal", "Normal mucosa"), ("Adenom", "Adenoma")]:
    s = t[gw].dropna()
    s = s[s.index.isin(KP.index)]
    for par in PN:
        r, p = spearmanr(KP.loc[s.index, par].astype(float), s.values)
        lo, hi = ci_rho(r, len(s))
        fr.append(dict(gewebe=lab, par=PN[par], r=r, lo=lo, hi=hi, p=p, n=len(s)))
fr = pd.DataFrame(fr)
fr.to_csv(os.path.join(O, "Fig3C_forest_werte.csv"), index=False)
yy = np.arange(len(PN))
for gi, (lab, col, off) in enumerate([("Normal mucosa", BLAU, -0.14), ("Adenoma", ORANGE, 0.14)]):
    f = fr[fr.gewebe == lab].set_index("par").loc[list(PN.values())]
    ax.errorbar(f.r, yy + off, xerr=[f.r - f.lo, f.hi - f.r], fmt="o", color=col, markersize=4, elinewidth=0.9, capsize=0, label=lab)
ax.axvline(0, color=GRAU, linewidth=0.6)
ax.set_yticks(yy)
ax.set_yticklabels(list(PN.values()))
ax.invert_yaxis()
ax.set_xlabel("Spearman ρ (95% CI), IE-TRM (% of CD8 TRM)")
ax.legend(frameon=False, fontsize=6.3, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2)
ax.set_xlim(-1, 1)
stil(ax, grid=False)
buchst(ax, "C", x=-0.3)
# D: sensitivity - main analysis and without imputed records from SP_01, additionally without follicle-suspect samples (calculated here)
SE = pd.read_csv(os.path.join(SPH, "SP_01_sensitivitaet_P1.csv"))
se = SE[(SE.groesse == "ie_pct_trm")]
VAR = [("S0 Hauptanalyse", "All"), ("S3 ohne Annahme-Zeilen", "Excl. imputed\nrecords"), ("ohne Follikel", "Excl. follicle-\nsuspect samples")]
d3 = []
for gw in ["normal", "Adenom"]:
    for v, _ in VAR[:2]:
        r_ = se[(se.gewebe == gw) & (se.variante == v)].iloc[0]
        d3.append(dict(gewebe=gw, variante=v, rho=r_.rho, p=r_.p, n=int(r_.n)))
    s = t[gw].dropna()
    s = s[s.index.isin(KP.index) & ~s.index.isin(FOLGW[gw])]
    r, p = spearmanr(KP.loc[s.index, "P1_summe"].astype(float), s.values)
    d3.append(dict(gewebe=gw, variante="ohne Follikel", rho=r, p=p, n=len(s)))
d3 = pd.DataFrame(d3)
d3.to_csv(os.path.join(O, "Fig3D_sensitivitaet.csv"), index=False)
ax = fig.add_subplot(gs[1, 2:])
for gi, (gw, lab, col, off) in enumerate([("normal", "Normal mucosa", BLAU, -0.16), ("Adenom", "Adenoma", ORANGE, 0.16)]):
    f = d3[d3.gewebe == gw].set_index("variante").loc[[v for v, _ in VAR]]
    lo, hi = zip(*[ci_rho(r, n) for r, n in zip(f.rho, f.n)])
    ax.errorbar(f.rho, np.arange(len(VAR)) + off, xerr=[f.rho - np.array(lo), np.array(hi) - f.rho], fmt="o", color=col, markersize=4, elinewidth=0.9, capsize=0, label=lab)
    for i, (r_, p_, n_) in enumerate(zip(f.rho, f.p, f.n)):
        ax.text(1.05, i + off, f"P = {p_:.3f}, n = {n_}", fontsize=5.6, va="center", color=TINTE)
ax.axvline(0, color=GRAU, linewidth=0.6)
ax.set_yticks(range(len(VAR)))
ax.set_yticklabels([l for _, l in VAR])
ax.invert_yaxis()
ax.set_xlim(-1, 1.95)
ax.set_xticks([-1, -0.5, 0, 0.5, 1])
ax.set_xlabel("Spearman ρ (95% CI) vs. Spigelman sum")
stil(ax, grid=False)
buchst(ax, "D", x=-0.3)
legende_marker(fig)
speichern(fig, "Figure3")

# ======================= figure 4 (NK markers on CD8 Trm; data NF_02b) =======================
W9 = pd.read_csv(os.path.join(H, "NF_02b_C_werte_je_spender.csv"), dtype={"spender": str})
RC = pd.read_csv(os.path.join(H, "NF_02b_C_spigelman.csv"))
RC = RC[RC.variante == "Hauptanalyse"]
RB = pd.read_csv(os.path.join(SPH, "SP_09_B_adenom_vs_normal.csv"))
fig = plt.figure(figsize=(7.2, 5.7), facecolor=WEISS)
gs = fig.add_gridspec(2, 4, hspace=0.75, wspace=0.62, bottom=0.13)
PAN4 = [tuple(d[c] for c in ("tissue", "population", "marker", "denominator", "parameter", "title", "ylabel")) for d in FP["nf03_figure4a"]]
for k, (gw, pop, m, bz, par, ti, yl) in enumerate(PAN4):
    ax = fig.add_subplot(gs[0, k])
    w = W9[(W9.gewebe == gw) & (W9.population == pop) & (W9.marker == m) & (W9.bezug == bz)].set_index("spender").wert
    xl = "Duodenal polyps, n" if par == "P5_anzahl_polypen" else "Spigelman sum"
    q = RC[(RC.gewebe == gw) & (RC.population == pop) & (RC.marker == m) & (RC.bezug == bz) & (RC.parameter == par)].q_bh.iloc[0]
    streu(ax, KP.loc[w.index, par], w.values, w.index, xl, yl, ti, gw=gw, jitter=(0.15 if par == "P1_summe" else 0.0), q=q, abb="Figure4A")
    if par == "P5_anzahl_polypen":
        ax.set_xscale("symlog", linthresh=10)
    if k == 0:
        buchst(ax, "A", x=-0.42)
rb = RB.set_index(["population", "marker"])
for k, (pop, m, lab) in enumerate([(d["population"], d["marker"], d["title"]) for d in FP["nf03_figure4b"]]):
    ax = fig.add_subplot(gs[1, k])
    d0 = D9[D9.population == pop].set_index("probe")[f"pct_{m}"]
    x = pd.DataFrame({"n0": d0.reindex(PA.ad0).values, "n1": d0.reindex(PA.ad1).values, "f": fol_paar(PA)}).dropna()
    gepaart(ax, x.n0.values, x.n1.values, ["Normal", "Adenoma"], "% of cells" if k == 0 else "", lab, p=rb.loc[(pop, m), "p"], q=rb.loc[(pop, m), "q_bh"], fol=x.f.values.astype(bool), abb="Figure4B")
    if k == 0:
        buchst(ax, "B", x=-0.5)
legende_marker(fig)
speichern(fig, "Figure4")

# ======================= S3 (inhibitory receptors, exploratory; data SP_01/AN_15) =======================
S1 = pd.read_csv(os.path.join(SPH, "SP_01_alle_tests.csv"))
SUB = [("CD8 Trm", "CD8 TRM"), ("IEL-artige T (CD8dim/CD8-)", "CD8dim/DN IEL-like"), ("gd T", "γδ T"), ("CD8 CD69+ CD103-", "CD8 CD69+CD103−"), ("CD8 CD69-", "CD8 CD69−"),
       ("CD8 CD45RA+RO-", "CD8 CD45RA+RO−"), ("CD4 Trm CD103+", "CD4 TRM"), ("CD4 Gedaechtnis", "CD4 memory"), ("CD4 CD45RA+RO-", "CD4 CD45RA+RO−"), ("NK", "NK")]
MK5 = [("PD-1", "PD-1"), ("TIGIT", "TIGIT"), ("CD278", "ICOS"), ("HLA-DR", "HLA-DR"), ("CD223", "LAG-3"), ("TIM-3", "TIM-3")]
fig = plt.figure(figsize=(7.2, 4.9), facecolor=WEISS)
gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 1.25, 1], hspace=0.75, wspace=0.6, left=0.16, right=0.97, bottom=0.24)
HM = []
cmd = LinearSegmentedColormap.from_list("div", ["#2a78d6", "#9ec5f4", "#f0efec", "#f2a3a2", "#e34948"])
for k, (gw, lab) in enumerate([("normal", "Normal mucosa"), ("Adenom", "Adenoma")]):
    ax = fig.add_subplot(gs[:, k])
    M = np.full((len(SUB), len(MK5)), np.nan)
    Pm = np.full_like(M, np.nan)
    for i, (s, _) in enumerate(SUB):
        for j, (m, _) in enumerate(MK5):
            r_ = S1[(S1.bereich == "Expression je Sublinie") & (S1.gewebe == gw) & (S1.parameter == "P1_summe") & (S1.groesse == f"{s} | {m}")]
            if len(r_):
                M[i, j] = r_.effekt.iloc[0]
                Pm[i, j] = r_.p.iloc[0]
    im = ax.imshow(M, cmap=cmd, vmin=-0.7, vmax=0.7, aspect="auto")
    HM.append(ax)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(Pm[i, j]) and Pm[i, j] < 0.05:
                ax.text(j, i, "•", ha="center", va="center", fontsize=8, color=TINTE)
    ax.set_xticks(range(len(MK5)))
    ax.set_xticklabels([l for _, l in MK5], rotation=40, ha="right")
    ax.set_yticks(range(len(SUB)))
    ax.set_yticklabels([l for _, l in SUB] if k == 0 else [])
    ax.tick_params(length=0)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.set_title(lab, fontsize=7.5, loc="left", color=TINTE)
    if k == 0:
        buchst(ax, "A", x=-0.6, y=1.03)
cb = fig.colorbar(im, ax=HM, orientation="horizontal", fraction=0.035, pad=0.16, aspect=40)
cb.set_label("Spearman ρ vs. Spigelman sum (median expression; • P < 0.05)", fontsize=6.3)
cb.outline.set_visible(False)
K15 = pd.read_csv(os.path.join(A, "AN_15_kennwerte_je_probe.csv"))
K15 = K15[K15.n >= 30].merge(P[["probe", "spender", "ad"]], on="probe")
for k, (sub, m, gwn, ti) in enumerate([(d["sublineage"], d["marker"], d["tissue"], d["title"]) for d in FP["nf03_figureS3"]]):
    gw = {"normal": "Ad0", "Adenom": "Ad1"}[gwn]
    ax = fig.add_subplot(gs[k, 2])
    d = K15[(K15.sublinie == sub) & (K15.ad == gw)].groupby("spender")[m].mean()
    d = d[d.index.isin(KP.index)].dropna()
    streu(ax, KP.loc[d.index, "P1_summe"], d.values, d.index, "Spigelman sum", f"{m} (median asinh)", ti, gw=gwn, abb="FigureS3")
    buchst(ax, "BC"[k], x=-0.42)
legende_marker(fig)
speichern(fig, "FigureS3")

# ======================= S1: Spigelman sum by sex and run, calibration =======================
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), facecolor=WEISS, gridspec_kw=dict(wspace=0.75, width_ratios=[0.8, 1, 1.1]))
fig.subplots_adjust(left=0.08, right=0.95, bottom=0.2, top=0.85)
ax = axs[0]
for i, (g, lab) in enumerate([("w", "Female"), ("m", "Male")]):
    v = DK[DK.sex == g].P1.values
    ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=12, color=BLAU, edgecolor=WEISS, linewidth=0.5)
    ax.plot([i - 0.2, i + 0.2], [np.median(v)] * 2, color=TINTE, linewidth=1.4)
ax.set_xticks([0, 1])
ax.set_xticklabels(["Female", "Male"])
ax.set_ylabel("Spigelman sum")
ax.set_title(f"Sex (P = {p_sex:.2f})", fontsize=7.5, loc="left")
stil(ax)
buchst(ax, "A", x=-0.4)
ax = axs[1]
for r_, g in DK.groupby("run"):
    ax.scatter(r_ + rng.uniform(-0.15, 0.15, len(g)), g.P1, s=12, color=BLAU, edgecolor=WEISS, linewidth=0.5)
    ax.plot([r_ - 0.25, r_ + 0.25], [g.P1.median()] * 2, color=TINTE, linewidth=1.4)
ax.set_xlabel("Acquisition run")
ax.set_ylabel("Spigelman sum")
ax.set_title(f"Run (Kruskal–Wallis P = {p_run:.2f})", fontsize=7.5, loc="left")
stil(ax)
buchst(ax, "B", x=-0.4)
ax = axs[2]
N2 = pd.read_csv(os.path.join(H, "NF_02_spigelman_L3.csv"))
N2 = N2[N2.variante == "Hauptanalyse"]
fam = [("All, adenoma", S1[S1.gewebe == "Adenom"].p), ("All, normal", S1[S1.gewebe == "normal"].p), ("All, Δ", S1[S1.gewebe == "Δ Adenom − normal"].p),
       ("% lymph. (L3), adenoma", N2[N2.gewebe == "Adenom"].p), ("% lymph. (L3), normal", N2[N2.gewebe == "normal"].p), ("NK markers, TRM", RC.p)]
obs = [100 * (v < 0.05).mean() for _, v in fam]
ax.barh(range(len(fam)), obs, color=BLAU, height=0.6)
ax.axvline(5, color=ORANGE, linewidth=0.9, linestyle="--")
for i, ((n_, v), o) in enumerate(zip(fam, obs)):
    ax.text(o + 0.3, i, f"{(v < .05).sum()}/{len(v)}", va="center", fontsize=5.8, color=TINTE)
ax.set_yticks(range(len(fam)))
ax.set_yticklabels([n for n, _ in fam])
ax.invert_yaxis()
ax.set_xlabel("% tests with P < 0.05\n(dashed line: 5% expected)")
stil(ax, grid=False)
buchst(ax, "C", x=-0.62, y=1.02)
speichern(fig, "FigureS1")
pd.DataFrame([dict(familie=n, tests=len(v), p_lt_005=int((v < .05).sum()), prozent=100 * (v < .05).mean()) for n, v in fam]).to_csv(os.path.join(O, "FigS1C_kalibrierung.csv"), index=False)

# ======================= S2: one readout against the Spigelman sum =======================
P2_ = FP["nf03_figureS2"]
J6 = pd.read_csv(os.path.join(H, "NF_02_werte_je_spender.csv"), dtype={"spender": str})
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.8), facecolor=WEISS, gridspec_kw=dict(wspace=0.55))
fig.subplots_adjust(bottom=0.3, top=0.82)
for k, (gw, ti) in enumerate([("normal", "Normal mucosa"), ("Adenom", "Adenoma"), ("Δ Adenom − normal", "Adenoma − normal")]):
    w = J6[(J6.kennwert == P2_["readout"]) & (J6.gewebe == gw)].set_index("spender").wert
    streu(axs[k], KP.loc[w.index, "P1_summe"], w.values, w.index, "Spigelman sum", P2_["ylabel"] if k < 2 else "Δ (percentage points)", ti, gw=gw,
          delta=gw.startswith("Δ"), abb="FigureS2")
    buchst(axs[k], "ABC"[k], x=-0.42)
legende_marker(fig)
speichern(fig, "FigureS2")

# ======================= S4: expression of one marker by run =======================
P4_ = FP["nf03_figureS4"]
d = K15[(K15.sublinie == P4_["sublineage"])].merge(P[["probe", "run"]], on="probe")
fig, axs = plt.subplots(1, 2, figsize=(5.2, 2.6), facecolor=WEISS, gridspec_kw=dict(wspace=0.5))
fig.subplots_adjust(bottom=0.3)
for k, gw in enumerate(["Ad0", "Ad1"]):
    g = d[d.ad == gw]
    for r_, gg in g.groupby("run"):
        f_ = gg.probe.isin(FOL).values
        xs = r_ + rng.uniform(-0.15, 0.15, len(gg))
        axs[k].scatter(xs[~f_], gg[P4_["marker"]].values[~f_], s=12, color=BLAU, edgecolor=WEISS, linewidth=0.5)
        axs[k].scatter(xs[f_], gg[P4_["marker"]].values[f_], s=18, marker="^", facecolor="none", edgecolor=ORANGE, linewidth=0.8)
        axs[k].plot([r_ - 0.25, r_ + 0.25], [gg[P4_["marker"]].median()] * 2, color=TINTE, linewidth=1.4)
    pk = kruskal(*[gg[P4_["marker"]].values for _, gg in g.groupby("run")]).pvalue
    axs[k].set_title(f"{'Normal mucosa' if gw == 'Ad0' else 'Adenoma'}\nKruskal–Wallis " + ("P < 0.001" if pk < 0.001 else f"P = {pk:.2f}"), fontsize=7, loc="left")
    axs[k].set_xlabel("Acquisition run")
    axs[k].set_ylabel(P4_["ylabel"])
    stil(axs[k])
    buchst(axs[k], "AB"[k], x=-0.35)
    WERTE.append(dict(abbildung="FigureS4", panel=gw, p=pk))
legende_marker(fig)
speichern(fig, "FigureS4")

# ======================= S5: B-like cells and follicle signature =======================
NB = pd.read_csv(os.path.join(cfg.stage("nkt_bcells"), "NB_02_kennzahlen_je_probe.csv"))
NB = NB[NB.probe.isin(NF.probe)]
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), facecolor=WEISS, gridspec_kw=dict(wspace=0.6))
fig.subplots_adjust(bottom=0.3, top=0.8)
gepaart(axs[0], NFI.loc[PA.ad0, "B-ähnlich (% L3)"].values, NFI.loc[PA.ad1, "B-ähnlich (% L3)"].values, ["Normal", "Adenoma"], "B-like (% of lymphocytes)",
        "B-like cells (Lin+ HLA-DR+ CD3−)", p=R1H.loc["B-ähnlich (% L3)", "p"], q=R1H.loc["B-ähnlich (% L3)", "q_bh"], fol=fp, abb="FigureS5")
axs[0].axhline(5, color=ORANGE, linewidth=0.7, linestyle="--")
buchst(axs[0], "A", x=-0.45)
s5 = []
for k, (c, yl) in enumerate([("CXCR5+ % CD4", "CXCR5+ (% of CD4 T)"), ("CD8 TRM % T", "CD8 TRM (gated, not\nlineage-restricted, % of T)")]):
    ax = axs[k + 1]
    g = NB.dropna(subset=[c])
    fo = g.probe.isin(FOL).values
    r, p = spearmanr(g["B-ähnlich % L3"], g[c])
    ax.scatter(g["B-ähnlich % L3"].values[~fo], g[c].values[~fo], s=14, color=BLAU, edgecolor=WEISS, linewidth=0.5)
    ax.scatter(g["B-ähnlich % L3"].values[fo], g[c].values[fo], s=22, marker="^", facecolor="none", edgecolor=ORANGE, linewidth=0.9)
    ax.set_xscale("symlog", linthresh=1)
    ax.axvline(5, color=ORANGE, linewidth=0.7, linestyle="--")
    ax.set_xlabel("B-like (% of lymphocytes)")
    ax.set_ylabel(yl)
    ax.set_title(("Supplementary, gated\n" if k == 1 else "") + f"ρ = {r:.2f}, {ptxt(p)}, n = {len(g)}", fontsize=6.8, loc="left")
    stil(ax)
    buchst(ax, "BC"[k], x=-0.42)
    s5.append(dict(panel=c, rho=r, p=p, n=len(g)))
    WERTE.append(dict(abbildung="FigureS5", panel=c, rho=r, p=p, n=len(g)))
pd.DataFrame(s5).to_csv(os.path.join(O, "FigS5_signatur.csv"), index=False)
legende_marker(fig)
speichern(fig, "FigureS5")

pd.DataFrame(WERTE).to_csv(os.path.join(O, "NF_03_titelwerte.csv"), index=False)
print("Abbildungen:", sorted(f for f in os.listdir(O) if f.endswith(".png")))
print(T1.to_string(index=False))
