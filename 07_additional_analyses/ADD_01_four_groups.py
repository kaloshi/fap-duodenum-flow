# ADD_01 - four groups: Spigelman stage (0-II / III-IV) x tissue (normal / adenoma).
#   Kruskal-Wallis over the four cells and Dunn's test (global ranks, tie correction) for all six pairwise contrasts (K1-K4 and both diagonals);
#   Benjamini-Hochberg over the whole family (all readouts x 6 contrasts); sensitivity: K1-K4 only (BH over readouts x 4).
#   Effect size Cliff's delta (second vs first cell) with BCa bootstrap 95 % CI (B = 2000, seed 1234; Python and R read the same random matrices).
# Note: Kruskal-Wallis/Dunn treat the two samples of a patient as independent; the paired counterpart of K1/K2 is SG_01.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
import labels  # noqa: E402
labels.activate()
from labels import name_einheit  # noqa: E402
import json, os, textwrap
import numpy as np
import pandas as pd
from scipy.stats import kruskal, rankdata, norm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from prism_style import RC, AD0, AD1, TINTE, qtext  # noqa: E402
plt.rcParams.update(RC)
E = cfg.stage("figures"); AUS = os.path.join(cfg.stage("additional"), "four_groups"); os.makedirs(AUS, exist_ok=True)
UNTER = "7_AddOn_Vierergruppen_KW_Dunn"
SEED, B, MIN_N = 1234, 2000, 5
ZELLEN = {"Z1": ("0–II", "Ad0"), "Z2": ("0–II", "Ad1"), "Z3": ("III–IV", "Ad0"), "Z4": ("III–IV", "Ad1")}
KONTR = [("K1", "Z2", "Z1", "Adenom vs normal, Stadium 0–II"), ("K2", "Z4", "Z3", "Adenom vs normal, Stadium III–IV"),
         ("K3", "Z3", "Z1", "III–IV vs 0–II, normal"), ("K4", "Z4", "Z2", "III–IV vs 0–II, Adenom"),
         ("D1", "Z4", "Z1", "Diagonale: III–IV Adenom vs 0–II normal"), ("D2", "Z3", "Z2", "Diagonale: III–IV normal vs 0–II Adenom")]


rng = np.random.default_rng(SEED)
U1, U2 = rng.uniform(size=(B, cfg.settings()["four_group_bootstrap_columns"])), rng.uniform(size=(B, cfg.settings()["four_group_bootstrap_columns"]))
pd.DataFrame(U1).to_csv(os.path.join(AUS, "ADD_01_bootstrap_U1.csv"), index=False, float_format="%.17g")
pd.DataFrame(U2).to_csv(os.path.join(AUS, "ADD_01_bootstrap_U2.csv"), index=False, float_format="%.17g")


def cliff(y, x):
    y, x = np.asarray(y, float), np.asarray(x, float)
    return (np.sign(y[:, None] - x[None, :])).sum() / (len(y) * len(x))


def bca(y, x):
    """BCa interval for Cliff's delta (y vs x); resampling separately per group from U2 (y) and U1 (x); jackknife over all observations."""
    t0 = cliff(y, x)
    n1, n2 = len(x), len(y)
    ix = np.floor(U1[:, :n1] * n1).astype(int)
    iy = np.floor(U2[:, :n2] * n2).astype(int)
    bt = np.array([cliff(y[iy[b]], x[ix[b]]) for b in range(B)])
    pr = np.mean(bt < t0)
    jk = np.r_[[cliff(y, np.delete(x, i)) for i in range(n1)], [cliff(np.delete(y, i), x) for i in range(n2)]]
    d = jk.mean() - jk
    den = 6 * (d ** 2).sum() ** 1.5
    if pr <= 0 or pr >= 1 or den == 0:
        return np.nan, np.nan
    z0, a = norm.ppf(pr), (d ** 3).sum() / den
    al = [norm.cdf(z0 + (z0 + z) / (1 - a * (z0 + z))) for z in norm.ppf([0.025, 0.975])]
    return tuple(np.quantile(bt, al))   # numpy linear = R quantile type 7


def dunn(v, g):
    r = rankdata(v)
    N = len(v)
    _, t = np.unique(v, return_counts=True)
    s2 = N * (N + 1) / 12 - (t ** 3 - t).sum() / (12 * (N - 1))
    mr = {z: r[g == z].mean() for z in ZELLEN}
    nn = {z: int((g == z).sum()) for z in ZELLEN}
    return {(a, b): 2 * norm.sf(abs((mr[a] - mr[b]) / np.sqrt(s2 * (1 / nn[a] + 1 / nn[b])))) for _, a, b, _ in KONTR}


def tests(panel, variante, D, FAM):
    """D: table indexed by sample with columns zelle (Z1-Z4) and readouts; FAM: readout, family."""
    rows = []
    for k, fam in FAM[["kennwert", "familie"]].itertuples(index=False):
        d = D[["zelle", k]].dropna()
        v, g = d[k].values.astype(float), d.zelle.values
        nz = {z: int((g == z).sum()) for z in ZELLEN}
        base = dict(panel=panel, variante=variante, familie=fam, kennwert=k, **{f"n_{z}": nz[z] for z in ZELLEN},
                    **{f"median_{z}": (np.median(v[g == z]) if nz[z] else np.nan) for z in ZELLEN})
        if min(nz.values()) < MIN_N or np.ptp(v) == 0:
            for kn, a, b, lab in KONTR:
                rows.append(dict(base, kontrast=kn, kontrast_text=lab, zelle_2=a, zelle_1=b, p_kruskal=np.nan, eta2_H=np.nan, p_dunn=np.nan,
                                 cliffs_delta=np.nan, ki_unten=np.nan, ki_oben=np.nan, grund="nicht getestet: " + ("< 5 Proben in einer Zelle" if min(nz.values()) < MIN_N else "alle Werte gleich")))
            continue
        H, pk = kruskal(*[v[g == z] for z in ZELLEN])
        eta = (H - 4 + 1) / (len(v) - 4)
        pd_ = dunn(v, g)
        for kn, a, b, lab in KONTR:
            y, x = v[g == a], v[g == b]
            lo, hi = bca(y, x)
            rows.append(dict(base, kontrast=kn, kontrast_text=lab, zelle_2=a, zelle_1=b, p_kruskal=pk, eta2_H=eta, p_dunn=pd_[(a, b)],
                             cliffs_delta=cliff(y, x), ki_unten=lo, ki_oben=hi, grund=""))
    R = pd.DataFrame(rows)
    R["q_BH_6"], R["q_BH_4"] = np.nan, np.nan
    for _, gidx in R.groupby(["panel", "variante", "familie"]).groups.items():
        g = R.loc[gidx]
        ok = g.p_dunn.notna()
        R.loc[g.index[ok], "q_BH_6"] = bh(g.p_dunn[ok])
        ok4 = ok & g.kontrast.str.startswith("K")
        R.loc[g.index[ok4], "q_BH_4"] = bh(g.p_dunn[ok4])
    R["signifikant_6"] = R.q_BH_6 < 0.05
    R["signifikant_4"] = R.q_BH_4 < 0.05
    return R


def zellen(W, stadium):
    s = W.spender.map(stadium)
    W = W[s.notna()].copy()
    W["zelle"] = np.select([(s[W.index] == 0) & (W.ad == "Ad0"), (s[W.index] == 0) & (W.ad == "Ad1"), (s[W.index] == 1) & (W.ad == "Ad0"), (s[W.index] == 1) & (W.ad == "Ad1")],
                           ["Z1", "Z2", "Z3", "Z4"], "")
    return W[W.zelle != ""]


# ---------------- NK/T ----------------
KPN = pd.read_csv(os.path.join(cfg.stage("nkt_spigelman"), "SP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
WN = pd.read_csv(os.path.join(cfg.stage("nkt_final"), "NF_01_je_probe.csv"), dtype={"spender": str}).set_index("probe")
FN = pd.read_csv(os.path.join(cfg.stage("nkt_final"), "NF_01_kennwerte_familien.csv"))
DN = zellen(WN, KPN.P2_stadium_III_IV)
R = [tests("NK/T", "Hauptanalyse", DN, FN),
     tests("NK/T", "Sensitivität: ohne Follikel-Verdacht", DN[~DN.follikel_verdacht.astype(bool)], FN)]
# ---------------- MAC ----------------
KPM = pd.read_csv(os.path.join(cfg.stage("mac_spigelman"), "MSP_01_klinik_je_spender.csv"), dtype={"spender": str}).set_index("spender")
WM = pd.read_csv(os.path.join(cfg.stage("mac_adenoma"), "MAN_01_je_probe.csv"), dtype={"spender": str}).set_index("probe")
FM = pd.read_csv(os.path.join(cfg.stage("mac_adenoma"), "MAN_01_kennwerte_familien.csv"))
FM = FM[FM.familie.str.startswith(("FA", "FB", "FC Subsets (robust)"))]
WM = WM[WM.kleine_probe == False]  # noqa: E712
DM = zellen(WM, KPM.P2_stadium_III_IV)
R += [tests("MAC", "Hauptanalyse", DM, FM)]
R = pd.concat(R, ignore_index=True)
R.to_csv(os.path.join(AUS, "ADD_01_vierergruppen.csv"), index=False, float_format="%.17g")
DN.reset_index()[["probe", "spender", "ad", "zelle", "follikel_verdacht"] + list(FN.kennwert)].to_csv(os.path.join(AUS, "ADD_01_daten_NKT.csv"), index=False, float_format="%.17g")
DM.reset_index()[["probe", "spender", "ad", "zelle"] + list(FM.kennwert)].to_csv(os.path.join(AUS, "ADD_01_daten_MAC.csv"), index=False, float_format="%.17g")

# ---------------- figures (Prism style) ----------------
WEISS = "#ffffff"
POS = {"Z1": 0.0, "Z2": 1.0, "Z3": 2.4, "Z4": 3.4}


def wrap(t, w=24):
    return "\n".join(textwrap.wrap(t, w))


def vierer(ax, D, k, rr):
    vals = {z: D.loc[D.zelle == z, k].dropna().values.astype(float) for z in ZELLEN}
    allv = np.concatenate([v for v in vals.values() if len(v)])
    lo, hi = min(0, allv.min()), allv.max()
    rng_ = hi - lo if hi > lo else 1
    for z, v in vals.items():
        col = AD0 if ZELLEN[z][1] == "Ad0" else AD1
        jit = (np.random.default_rng(7).uniform(-0.12, 0.12, len(v)))
        ax.scatter(POS[z] + jit, v, s=12, color=col, zorder=3, linewidths=0)
        if len(v):
            ax.plot([POS[z] - 0.28, POS[z] + 0.28], [np.median(v)] * 2, color=TINTE, lw=1.3, zorder=5)
    sig = rr[rr.signifikant_6].sort_values("q_BH_6")
    stufe = 0
    for r in sig.itertuples():
        y = hi + (0.08 + 0.14 * stufe) * rng_
        x1, x2 = sorted([POS[r.zelle_1], POS[r.zelle_2]])
        ax.plot([x1, x1, x2, x2], [y - 0.025 * rng_, y, y, y - 0.025 * rng_], color=TINTE, lw=1.0, clip_on=False)
        ax.text((x1 + x2) / 2, y + 0.01 * rng_, qtext(r.q_BH_6), ha="center", va="bottom", fontsize=6, fontweight="bold")
        stufe += 1
    ax.set_ylim(lo, hi + (0.25 + 0.14 * max(stufe, 1)) * rng_)
    ax.set_xticks([POS[z] for z in ZELLEN])
    ax.set_xticklabels(["Ad0", "Ad1", "Ad0", "Ad1"], fontsize=7.5, fontweight="bold")
    ax.set_xlim(-0.5, 3.9)
    for x0, t in [(0.5, "Stage 0–II"), (2.9, "Stage III–IV")]:
        ax.text(x0, -0.2, t, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.5, fontweight="bold")
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    n, u = name_einheit(k)
    pk = rr.p_kruskal.iloc[0]
    ax.set_title(wrap(n, 26) + (f"\nKruskal-Wallis p = {pk:.3g}" if np.isfinite(pk) else "\nnot tested (n < 5)"), fontsize=7.5, fontweight="bold")
    ax.set_ylabel(u, fontsize=7, fontweight="bold")
    ax.tick_params(labelsize=7)


def raster(liste, D, RR, titel, pfad, nc=3, h=3.0):
    if not len(liste):
        return
    nr = int(np.ceil(len(liste) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(7.4, h * nr), squeeze=False, facecolor=WEISS)
    for ax, k in zip(axs.flat, liste):
        vierer(ax, D, k, RR[RR.kennwert == k])
    for ax in axs.flat[len(liste):]:
        ax.axis("off")
    fig.suptitle("\n".join(textwrap.wrap(titel, 110)), fontsize=8.5, fontweight="bold")
    plt.tight_layout(rect=(0, 0, 1, 0.95))
    for ext in (".png", ".pdf"):
        fig.savefig(pfad + ext, dpi=300, facecolor=WEISS, bbox_inches="tight")
    plt.close(fig)


for pn, D, ordner in [("NK/T", DN, "NKT"), ("MAC", DM, "MAC")]:
    Z = os.path.join(E, ordner, UNTER)
    os.makedirs(Z, exist_ok=True)
    H_ = R[(R.panel == pn) & (R.variante == "Hauptanalyse")]
    qmin = H_.groupby("kennwert").q_BH_6.min().sort_values()
    key = list(qmin.index[qmin < 0.05])
    rest = [k for k in qmin.index if k not in key] + [k for k in H_.kennwert.unique() if k not in qmin.index]
    nz = {z: int((D.zelle == z).sum()) for z in ZELLEN}
    kopf = f"{pn} – four groups (Spigelman stage × tissue), Kruskal-Wallis + Dunn, all 6 contrasts, BH within family (n: " + ", ".join(f"{ZELLEN[z][0]} {ZELLEN[z][1]} {nz[z]}" for z in ZELLEN) + ")"
    raster(key, D, H_, kopf + "; q < 0.05", os.path.join(Z, "Z01_Vierergruppen_q_unter_0.05"))
    raster(rest, D, H_, kopf + "; all other readouts", os.path.join(Z, "Z02_Vierergruppen_weitere"))
    # values for Prism: one sheet per family, four columns per readout (column table, unpaired), no codes
    with pd.ExcelWriter(os.path.join(Z, f"{ordner}_Vierergruppen_Prism_Werte.xlsx"), engine="openpyxl") as xw:
        pd.DataFrame({"Inhalt": ["Four groups (Spigelman 0–II / III–IV × normal Ad0 / adenoma Ad1); Prism: column table, four columns per readout; rows = samples (without IDs).",
                                 "Test in Prism: Kruskal-Wallis, then Dunn's test WITHOUT correction ('uncorrected Dunn's test', all pairwise comparisons), then Benjamini-Hochberg over all readouts × 6 contrasts of the family (Analyze a stack of P values).",
                                 "Complete statistics in the sheet Statistik (Python, checked independently in R)."]}).to_excel(xw, sheet_name="00_Inhalt", index=False)
        for fam in H_.familie.unique():
            cols = {}
            for k in H_[H_.familie == fam].kennwert.unique():
                for z in ZELLEN:
                    cols[f"{k} | {ZELLEN[z][0]} {ZELLEN[z][1]}"] = pd.Series(D.loc[D.zelle == z, k].dropna().values)
            pd.DataFrame(cols).to_excel(xw, sheet_name=fam[:31].replace("/", "-"), index=False)
        R[R.panel == pn].drop(columns=["panel"]).to_excel(xw, sheet_name="Statistik", index=False)
print(R.groupby(["panel", "variante"]).agg(tests=("p_dunn", lambda s: int(s.notna().sum())), sig6=("signifikant_6", "sum"), sig4=("signifikant_4", "sum")).to_string())
