# ADD_03 - age at sampling (exploratory): table A, association of age with all readouts, age vs Spigelman, age adjustment of the Spigelman associations.
#  - Readouts and sample set: main analysis of both panels (NF_01; MAN_01 without samples < 500 CD45+ events).
#  - Per tissue (normal, adenoma, difference adenoma - normal of complete pairs) Spearman correlation (n >= 10, values not constant);
#    Benjamini-Hochberg per panel x family x tissue (MAC: family x metric).
#  - Age vs Spigelman per panel (patient level): Spearman (age, Spigelman sum), Mann-Whitney (age, stage 0-II vs III-IV).
#  - Age adjustment of all Spigelman associations with q < 0.05 (NK/T: NF_07; MAC: MSP_01): partial Spearman correlation = rank regression
#    rank(y) ~ rank(x) + rank(age) (P from t with n - 3 degrees of freedom; identity of both forms is asserted).
#  - Table A: median (IQR) of age per Spigelman group; Mann-Whitney 0-II vs III-IV.
# Input: FAP_REF_AGE_TABLE (local xlsx, sheet "Alter", columns Pseudonym_ID and Alter_bei_Entnahme_Jahre).
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
from multiplicity import bh  # noqa: E402
import labels  # noqa: E402
labels.activate()
from labels import name_einheit as name_unit  # noqa: E402
import os, textwrap
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, mannwhitneyu, rankdata, t as tdist
_sys.path.insert(0, os.path.join(cfg.REPO, "02_nkt_analysis", "c_final")); from nkt_spigelman_hits import collect  # noqa: E402

SPH, NKF, AF, MAN, MSP, E = (cfg.stage(k) for k in ("nkt_spigelman", "nkt_final", "nkt_analysis", "mac_adenoma", "mac_spigelman", "figures"))
AUS = os.path.join(cfg.stage("additional"), "age"); os.makedirs(AUS, exist_ok=True)
z4 = lambda s: pd.Series(s).astype(str).str.zfill(4).values

# ---------------- style ----------------
BLAU, ORANGE, TINTE, GRAU, HELL, WEISS = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df", "#ffffff"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.edgecolor": GRAU, "axes.labelcolor": TINTE, "xtick.color": GRAU, "ytick.color": GRAU,
                     "axes.linewidth": 0.6, "pdf.fonttype": 42})
TAG = {"[H/L]": "% of leukocytes", "[S/L]": "% of leukocytes", "[S*/L]": "% of leukocytes", "[S/K]": "% of compartment", "[S*/K]": "% of compartment",
       "[S/M]": "% of macrophages", "[S*/M]": "% of macrophages", "[V/K]": "% of compartment"}


def name_einheit(k):  # English names as in ES_01, extended by names used in the Spigelman tables
    for tg, u0 in TAG.items():
        if k.endswith(" " + tg):
            n, _ = name_unit(k[: -len(tg) - 1] + " (% Leukozyten)")
            return n.replace("HLA-DR hoch", "HLA-DR high"), u0
    k = k.replace("(% aller Lymphozyten (L3))", "(% L3)").replace("(Expression, z)", "(expression, z)")
    n, u = name_unit(k)
    for a_, b_ in (("HLA-DR hoch", "HLA-DR high"), ("Q1 % CD94+", "Q1: % CD94+"), ("% CD94+ unter", "% CD94+ among"), (" auf ", " on ")):
        n = n.replace(a_, b_)
    return n, u


GEW = ["normal", "Adenom", "Δ Adenom − normal"]
GEW_EN = {"normal": "Normal mucosa", "Adenom": "Adenoma", "Δ Adenom − normal": "Adenoma − normal"}
PNAME = {"P1_summe": "Spigelman sum", "P2_stadium_III_IV": "Stage III–IV (0/1)", "P3_summe_papille": "Sum incl. papilla", "P4_max_score": "Max. score",
         "P5_anzahl_polypen": "Duodenal polyps, n", "P6_groesse_mm": "Max. polyp size (mm)", "P7_papillenadenom": "Papillary adenoma (0/1)"}


def rho_test(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float); ok = np.isfinite(x) & np.isfinite(y); x, y = x[ok], y[ok]
    if len(y) < 10 or np.ptp(y) == 0 or np.ptp(x) == 0:
        return dict(n=int(len(y)), rho=np.nan, p=np.nan)
    r, p = spearmanr(x, y)
    return dict(n=int(len(y)), rho=float(r), p=float(p))


def partiell(y, x, z):
    """Partial Spearman correlation y~x | z and rank regression rank(y) ~ rank(x) + rank(z); returns partial rho, P and standardised beta."""
    y, x, z = (np.asarray(v, float) for v in (y, x, z)); ok = np.isfinite(y) & np.isfinite(x) & np.isfinite(z); y, x, z = y[ok], x[ok], z[ok]; n = len(y)
    ry, rx, rz = rankdata(y), rankdata(x), rankdata(z)
    c = np.corrcoef(np.vstack([ry, rx, rz])); ryx, ryz, rxz = c[0, 1], c[0, 2], c[1, 2]
    pr = (ryx - ryz * rxz) / np.sqrt((1 - ryz ** 2) * (1 - rxz ** 2))
    tt = pr * np.sqrt((n - 3) / (1 - pr ** 2)); pp = 2 * tdist.sf(abs(tt), n - 3)
    X = np.column_stack([np.ones(n), rx, rz]); b, *_ = np.linalg.lstsq(X, ry, rcond=None); res = ry - X @ b
    s2 = res @ res / (n - 3); se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[1, 1]); p_reg = 2 * tdist.sf(abs(b[1] / se), n - 3)
    assert abs(p_reg - pp) < 1e-9, (p_reg, pp)
    return dict(n_adj=n, rho_partiell=float(pr), p_adj=float(pp), beta_rang=float(b[1] * rx.std() / ry.std()), rho_alter_y=float(ryz), rho_alter_x=float(rxz))


def orig_test(y, x, art):
    ok = np.isfinite(y) & np.isfinite(x); y, x = y[ok], x[ok]
    if art == "spearman":
        return spearmanr(x, y)[1]
    a_, b_ = y[x == 0], y[x == 1]
    return mannwhitneyu(b_, a_, alternative="two-sided", method="asymptotic", use_continuity=True).pvalue


# ---------------- data of the main analysis ----------------
KPN = pd.read_csv(os.path.join(SPH, "SP_01_klinik_je_spender.csv"), dtype={"spender": str}); KPN.index = z4(KPN.spender)
KPM = pd.read_csv(os.path.join(MSP, "MSP_01_klinik_je_spender.csv"), dtype={"spender": str}); KPM.index = z4(KPM.spender)
NF = pd.read_csv(os.path.join(NKF, "NF_01_je_probe.csv"), dtype={"spender": str}); NF["sp"] = z4(NF.spender)
FN = pd.read_csv(os.path.join(NKF, "NF_01_kennwerte_familien.csv")); FN["fam"] = FN.familie
MW = pd.read_csv(os.path.join(MAN, "MAN_01_je_probe.csv"), dtype={"spender": str}); MW["sp"] = z4(MW.spender.fillna("0"))
FM = pd.read_csv(os.path.join(MAN, "MAN_01_kennwerte_familien.csv")); FM["fam"] = FM.familie + " | " + FM.metrik
RM = pd.read_csv(os.path.join(MAN, "MAN_01_adenom_normal.csv"))
assert set(FM.kennwert) == set(RM[RM.variante == "Hauptanalyse"].kennwert)
MWH = MW[MW.kleine_probe == False].copy()  # noqa: E712  main sample set of the MAC panel
PAN = pd.read_csv(os.path.join(cfg.stage("nkt_spigelman_input"), "AN_04_paare.csv")); PAM = pd.read_csv(os.path.join(MAN, "MAN_01_paare.csv"), dtype={"spender": str})
FOLP = set(NF.probe[NF.follikel_verdacht])
PANEL = {"NK/T": dict(W=NF.set_index("probe"), F=FN, KP=KPN, PA=pd.DataFrame({"sp": z4(PAN.spender), "ad0": PAN.ad0, "ad1": PAN.ad1}), fol=FOLP),
         "MAC": dict(W=MWH.set_index("probe"), F=FM, KP=KPM, PA=pd.DataFrame({"sp": z4(PAM.spender), "ad0": PAM.ad0, "ad1": PAM.ad1}), fol=set())}
assert set(PANEL["MAC"]["PA"].ad0) <= set(MWH.probe) and set(PANEL["MAC"]["PA"].ad1) <= set(MWH.probe)
PAT = {"NK/T": sorted(set(NF.sp)), "MAC": sorted(set(MWH.sp))}
# neutral codes as ES_01
_wn = NF.set_index("probe"); _o = _wn.sort_values(["run"]).reset_index().sort_values(["run", "probe"]).spender.drop_duplicates().tolist()
CODE = {"NK/T": {str(s).zfill(4): f"S{i + 1:02d}" for i, s in enumerate(_o)}}
_wm = MW.set_index("probe"); _o = sorted(set(_wm.spender.dropna()), key=lambda s: (_wm[_wm.spender == s].run.iloc[0], s))
CODE["MAC"] = {str(s).zfill(4): f"S{i + 1:02d}" for i, s in enumerate(_o)}

# ---------------- Alter ----------------
alle_pat = sorted(set(PAT["NK/T"]) | set(PAT["MAC"]))
X = pd.read_excel(cfg.ref("AGE_TABLE"), sheet_name="Alter", dtype={"Pseudonym_ID": str}, usecols=["Pseudonym_ID", "Alter_bei_Entnahme_Jahre"])
AL = pd.DataFrame({"alter": pd.to_numeric(X.Alter_bei_Entnahme_Jahre, errors="coerce").values}, index=z4(X.Pseudonym_ID))
missing = sorted(set(alle_pat) - set(AL.index[AL.alter.notna()]))
if missing:
    raise SystemExit(f"age missing for {len(missing)} patient(s) - complete the age table")
assert AL.alter.between(0, 120).all()
AL = AL.loc[alle_pat]


def alter(sp, gw):
    """Age at first sampling; the same value is used for both tissues of a patient."""
    return AL.loc[sp, "alter"]


# ---------------- 1) table A: age per Spigelman group ----------------
TA = []
for pn in ("NK/T", "MAC"):
    KP = PANEL[pn]["KP"]; sp = PAT[pn]; g = KP.reindex(sp).P2_stadium_III_IV
    grp = {"Stadium 0–II": [s for s in sp if g[s] == 0], "Stadium III–IV": [s for s in sp if g[s] == 1], "Gesamt": sp}
    zeile = {"panel": pn}
    for k_, ss in grp.items():
        v = AL.loc[ss, "alter"]
        zeile[k_] = f"{v.median():.1f} ({v.min():.0f}–{v.max():.0f})"; zeile[k_ + "_n"] = len(v)
    p = mannwhitneyu(AL.loc[grp["Stadium 0–II"], "alter"], AL.loc[grp["Stadium III–IV"], "alter"], alternative="two-sided", method="asymptotic", use_continuity=True).pvalue
    zeile["p"] = p; zeile["p_text"] = f"{p:.3f}" if p >= 0.001 else "<0.001"
    TA.append(zeile)
TA = pd.DataFrame(TA)

# ---------------- 2) Assoziation Alter ↔ Kennwerte ----------------
def werte(pn, kw, gw):
    P = PANEL[pn]; W = P["W"]
    if gw == "Δ Adenom − normal":
        pa = P["PA"]; v = (W.loc[pa.ad1, kw].values.astype(float) - W.loc[pa.ad0, kw].values.astype(float)).round(9)
        fol = np.array([(x in P["fol"]) or (y in P["fol"]) for x, y in zip(pa.ad0, pa.ad1)])
        return pd.DataFrame({"sp": pa.sp.values, "wert": v, "fol": fol}).dropna()
    s = W[W.ad == ("Ad0" if gw == "normal" else "Ad1")]
    d = pd.DataFrame({"sp": s.sp.values if "sp" in s else z4(s.spender), "wert": s[kw].values.astype(float), "fol": s.index.isin(P["fol"])}).dropna()
    assert d.sp.is_unique
    return d


AS, WL = [], []
for pn in ("NK/T", "MAC"):
    for _, f in PANEL[pn]["F"].iterrows():
        for gw in GEW:
            d = werte(pn, f.kennwert, gw); d["alter"] = [alter(s, gw) for s in d.sp]
            AS.append(dict(panel=pn, familie=f.fam, kennwert=f.kennwert, gewebe=gw, **rho_test(d.alter, d.wert)))
            WL.append(d.assign(panel=pn, kennwert=f.kennwert, gewebe=gw))
AS = pd.DataFrame(AS); WL = pd.concat(WL, ignore_index=True)
AS["q_bh"] = np.nan
for _, idx in AS.groupby(["panel", "familie", "gewebe"]).groups.items():
    AS.loc[idx, "q_bh"] = bh(AS.loc[idx, "p"].values)
print("association with age: tests", AS.p.notna().sum(), AS.groupby("panel").p.count().to_dict(), f"| q < 0.05: {int((AS.q_bh < 0.05).sum())}")

# ---------------- 3) age vs Spigelman and age adjustment ----------------
KS = []
for pn in ("NK/T", "MAC"):
    KP = PANEL[pn]["KP"]; sp = [s for s in PAT[pn] if s in KP.index]
    al = AL.loc[sp, "alter"].values; p1 = KP.loc[sp, "P1_summe"].values.astype(float); st = KP.loc[sp, "P2_stadium_III_IV"].values
    r = rho_test(p1, al)
    mw = mannwhitneyu(al[st == 1], al[st == 0], alternative="two-sided", method="asymptotic", use_continuity=True)
    KS.append(dict(panel=pn, pruefung="Alter ↔ Spigelman-Summe (Spearman)", n=r["n"], effekt=r["rho"], p=r["p"]))
    KS.append(dict(panel=pn, pruefung="Alter: Stadium III–IV vs 0–II (Mann-Whitney)", n=len(al), effekt=float(np.median(al[st == 1]) - np.median(al[st == 0])), p=float(mw.pvalue)))
KS = pd.DataFrame(KS)
# Spigelman associations with q < 0.05: NK/T collected as in NF_07, MAC from MSP_01
TRN = collect(NKF, SPH, AF, pd.read_csv(os.path.join(NKF, "NF_01_je_probe.csv"), dtype={"spender": str}))
assert len(TRN) == len(pd.read_csv(os.path.join(NKF, "NF_07_spigelman_signifikant.csv")))
TS = pd.read_csv(os.path.join(MSP, "MSP_01_alle_tests.csv")); WVM = pd.read_csv(os.path.join(MSP, "MSP_01_werte_je_spender.csv"), dtype={"spender": str})
TRM = []
for _, r in TS[TS.q < 0.05].iterrows():
    w = WVM[(WVM.bereich == r.bereich) & (WVM.metrik == r.metrik) & (WVM.endpunkt == r.endpunkt) & (WVM.gewebe == r.gewebe)]
    TRM.append(dict(quelle=f"MSP_01 ({r.bereich}/{r.metrik})", gewebe=r.gewebe, kennwert=f"{r.endpunkt} [{r.bereich}/{r.metrik}]", parameter=r.parameter, test=r.test,
                    n=int(r.n), effekt=r.effekt, p=r.p, q=r.q, werte=pd.Series(w.wert.values, index=z4(w.spender))))
KO, KW = [], []
for pn, liste in (("NK/T", TRN), ("MAC", TRM)):
    KP = PANEL[pn]["KP"]
    for t in liste:
        w = t["werte"].copy(); w.index = z4(w.index); w = w[w.index.isin(KP.index)]
        x = KP.loc[w.index, t["parameter"]].values.astype(float); y = w.values.astype(float)
        p_chk = orig_test(y, x, t["test"])
        assert abs(p_chk - t["p"]) < 1e-9 and len(w) == t["n"], (pn, t["kennwert"], p_chk, t["p"])
        al = np.array([alter(s, t["gewebe"]) for s in w.index])
        rho_u = spearmanr(x, y)[0]
        KO.append(dict(panel=pn, quelle=t["quelle"], gewebe=t["gewebe"], kennwert=t["kennwert"], parameter=t["parameter"], test=t["test"], n=int(t["n"]),
                       effekt_original=t["effekt"], p_original=t["p"], q_original=t["q"], rho_unadjustiert=float(rho_u), **partiell(y, x, al)))
        KW.append(pd.DataFrame({"panel": pn, "kennwert": t["kennwert"], "gewebe": t["gewebe"], "parameter": t["parameter"], "sp": w.index, "x": x, "y": y, "alter": al}))
KO = pd.DataFrame(KO); KW = pd.concat(KW, ignore_index=True)
KO["richtung_gleich"] = np.sign(KO.rho_partiell) == np.sign(KO.rho_unadjustiert)
KO["bewertung"] = np.where(KO.p_adj < 0.05, "bleibt nach Altersadjustierung P < 0,05", "nach Altersadjustierung P ≥ 0,05")
print("age adjustment: associations", KO.groupby("panel").size().to_dict(), f"| P_adj < 0.05: {KO.groupby('panel').p_adj.apply(lambda s: int((s < 0.05).sum())).to_dict()}")


# ---------------- 4) Abbildungen ----------------
def stil(ax):
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.grid(axis="y", color=HELL, linewidth=0.5); ax.set_axisbelow(True)


def ablegen(fig, panel_ordner, name):
    d = os.path.join(E, panel_ordner, "8_AddOn_Alter"); os.makedirs(d, exist_ok=True)
    for ext in (".png", ".pdf"):
        fig.savefig(os.path.join(d, name + ext), dpi=300, facecolor=WEISS, bbox_inches="tight")
    plt.close(fig)


def ptxt(p):
    return f"P = {p:.3f}" if p >= 0.001 else f"P = {p:.1e}"


def legende_unten(fig, mit_follikel=True):
    h = [plt.Line2D([], [], ls="", marker="o", ms=4, color=BLAU, markeredgecolor=WEISS, label="Patient")]
    if mit_follikel:
        h.append(plt.Line2D([], [], ls="", marker="^", ms=5, markerfacecolor="none", markeredgecolor=ORANGE, label="Follicle-suspect (B-like ≥ 5% of lymphocytes)"))
    fig.legend(handles=h, loc="lower center", ncol=len(h), frameon=False, fontsize=6.5)


S0 = {pn: set(PANEL[pn]["KP"].index[PANEL[pn]["KP"].P1_summe == 0]) for pn in PANEL}
# L01 Alter vs IE-TRM (NK/T)
IE = ["IE-TRM (% CD8 Trm)", "IE-TRM (% T)"]
fig, axs = plt.subplots(len(IE), 3, figsize=(7.2, 2.5 * len(IE) + 0.4), squeeze=False, facecolor=WEISS)
for i, kw in enumerate(IE):
    for j, gw in enumerate(GEW):
        ax = axs[i, j]; d = WL[(WL.panel == "NK/T") & (WL.kennwert == kw) & (WL.gewebe == gw)]; r = AS[(AS.panel == "NK/T") & (AS.kennwert == kw) & (AS.gewebe == gw)].iloc[0]
        fo = d.fol.values; so = d.sp.isin(S0["NK/T"]).values; m = ~fo & ~so
        ax.scatter(d.alter[m], d.wert[m], s=12, color=BLAU, edgecolor=WEISS, lw=0.4)
        ax.scatter(d.alter[fo], d.wert[fo], s=18, marker="^", facecolor="none", edgecolor=ORANGE, lw=0.8)
        ax.scatter(d.alter[so], d.wert[so], s=14, facecolor="none", edgecolor=TINTE, lw=0.8)
        if gw.startswith("Δ"):
            ax.axhline(0, color=GRAU, lw=0.6)
        n_, u_ = name_einheit(kw)
        ax.set_xlabel("Age at sampling (years)"); ax.set_ylabel(("Δ " if gw.startswith("Δ") else "") + f"{n_} ({u_ if not gw.startswith('Δ') else 'percentage points'})")
        ax.set_title(f"{GEW_EN[gw]}\nρ = {r.rho:+.2f}, {ptxt(r.p)}, q = {r.q_bh:.3f}, n = {r.n}", fontsize=7, loc="left")
        stil(ax)
fig.suptitle("NK/T: age at sampling vs IE-TRM (Spearman; BH within family × tissue; exploratory)", fontsize=8)
legende_unten(fig); plt.tight_layout(rect=(0, 0.05, 1, 0.97)); ablegen(fig, "NKT", "L01_Alter_vs_IE-TRM")

# L02 overview of rho(age) per panel (dot plot)
from matplotlib.colors import LinearSegmentedColormap, Normalize
CM = LinearSegmentedColormap.from_list("bo", [BLAU, WEISS, ORANGE]); NO = Normalize(-0.6, 0.6)
for pn, ordner in (("NK/T", "NKT"), ("MAC", "MAC")):
    A_ = AS[AS.panel == pn]; _F = PANEL[pn]["F"].sort_values("familie", kind="stable"); kws = list(_F.kennwert); fams = list(_F.familie)
    HF_ = 0.16 * len(kws) + 1.6; fig = plt.figure(figsize=(7.2, HF_), facecolor=WEISS)
    L0 = 0.60 if pn == "MAC" else 0.42; ax = fig.add_axes([L0, 0.9 / HF_, 0.25, 1 - 1.75 / HF_]); cax = fig.add_axes([L0 + 0.30, 0.9 / HF_ + 0.3 * (1 - 1.75 / HF_), 0.015, 0.4 * (1 - 1.75 / HF_)])
    for i, kw in enumerate(kws):
        for j, gw in enumerate(GEW):
            r = A_[(A_.kennwert == kw) & (A_.gewebe == gw)].iloc[0]
            if not np.isfinite(r.rho):
                ax.text(j, i, "–", ha="center", va="center", color=GRAU, fontsize=6); continue
            ax.scatter(j, i, s=8 + 160 * abs(r.rho), color=CM(NO(r.rho)), edgecolor=TINTE if r.q_bh < 0.05 else GRAU, lw=1.2 if r.q_bh < 0.05 else 0.3, zorder=3)
            if r.q_bh < 0.05:
                ax.text(j + 0.22, i, "*", va="center", fontsize=8, fontweight="bold")
    for i in range(1, len(kws)):
        if fams[i] != fams[i - 1]:
            ax.axhline(i - 0.5, color=HELL, lw=0.8)
    lab = []
    for kw in kws:
        n_, u_ = name_einheit(kw); lab.append(f"{n_} ({u_})" if u_ else n_)
    ax.set_yticks(range(len(kws))); ax.set_yticklabels(lab, fontsize=5.5); ax.set_ylim(len(kws) - 0.5, -0.5)
    ax.set_xticks(range(3)); ax.set_xticklabels(["Normal\nmucosa", "Adenoma", "Adenoma −\nnormal"], fontsize=6.5); ax.set_xlim(-0.6, 2.6)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    sm = plt.cm.ScalarMappable(cmap=CM, norm=NO); cb = fig.colorbar(sm, cax=cax); cb.set_label("Spearman ρ with age", fontsize=6.5); cb.ax.tick_params(labelsize=6)
    fig.text(0.02, 1 - 0.12 / HF_, f"{pn}: Spearman ρ between age at sampling and all main-analysis parameters\n(dot size ~ |ρ|; * and black ring: q < 0.05, BH within family × tissue; exploratory)", fontsize=7, va="top")
    ablegen(fig, ordner, "L02_rho_Alter_alle_Kennwerte")

# L03 Spigelman associations with and without age adjustment (and age vs Spigelman)
GF = {"normal": BLAU, "Adenom": ORANGE, "Δ Adenom − normal": GRAU}
for pn, ordner in (("NK/T", "NKT"), ("MAC", "MAC")):
    K_ = KO[KO.panel == pn].sort_values(["q_original", "p_original"]).reset_index(drop=True); KP = PANEL[pn]["KP"]; sp = [s for s in PAT[pn] if s in KP.index]
    HC = 0.30 * len(K_) + 0.3; HT = 0.95 + 2.0 + 0.9 + HC + 0.9; fig = plt.figure(figsize=(7.2, HT), facecolor=WEISS)
    fy = lambda inch: inch / HT
    ax = fig.add_axes([0.08, fy(0.9 + HC + 0.9), 0.36, fy(2.0)]); x = KP.loc[sp, "P1_summe"].values.astype(float); al = AL.loc[sp, "alter"].values; so = np.isin(sp, list(S0[pn]))
    jit = np.random.default_rng(20261119).uniform(-0.12, 0.12, len(x))
    ax.scatter((x + jit)[~so], al[~so], s=12, color=BLAU, edgecolor=WEISS, lw=0.4); ax.scatter((x + jit)[so], al[so], s=14, facecolor="none", edgecolor=TINTE, lw=0.8)
    k1 = KS[(KS.panel == pn) & KS.pruefung.str.startswith("Alter ↔")].iloc[0]
    ax.set_xlabel("Spigelman sum"); ax.set_ylabel("Age at sampling (years)"); ax.set_title(f"A  Age vs Spigelman sum\nρ = {k1.effekt:+.2f}, {ptxt(k1.p)}, n = {k1.n}", fontsize=7, loc="left"); stil(ax)
    ax = fig.add_axes([0.58, fy(0.9 + HC + 0.9), 0.36, fy(2.0)]); st = KP.loc[sp, "P2_stadium_III_IV"].values
    for k, g in enumerate((0, 1)):
        v = al[st == g]; jj = np.random.default_rng(k).uniform(-0.12, 0.12, len(v)); s0 = so[st == g]
        ax.scatter((k + jj)[~s0], v[~s0], s=12, color=BLAU, edgecolor=WEISS, lw=0.4); ax.scatter((k + jj)[s0], v[s0], s=14, facecolor="none", edgecolor=TINTE, lw=0.8)
        ax.plot([k - 0.25, k + 0.25], [np.median(v)] * 2, color=TINTE, lw=1.3)
    k2 = KS[(KS.panel == pn) & KS.pruefung.str.startswith("Alter: Stadium")].iloc[0]
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Stage 0–II", "Stage III–IV"]); ax.set_xlim(-0.6, 1.6); ax.set_ylabel("Age at sampling (years)")
    ax.set_title(f"B  Age by Spigelman stage\nMann-Whitney {ptxt(k2.p)}", fontsize=7, loc="left"); stil(ax)
    ax = fig.add_axes([0.42, fy(0.9), 0.33, fy(HC)])
    for i, r in K_.iterrows():
        c = GF[r.gewebe]
        ax.plot([r.rho_unadjustiert, r.rho_partiell], [i, i], color=c, lw=1.0, zorder=2)
        ax.scatter(r.rho_unadjustiert, i, s=22, color=c, zorder=3); ax.scatter(r.rho_partiell, i, s=22, facecolor=WEISS, edgecolor=c, lw=1.0, zorder=4)
        ax.text(1.04, i, f"{ptxt(r.p_original)} → {ptxt(r.p_adj)}, n = {r.n_adj}", transform=ax.get_yaxis_transform(), va="center", fontsize=6)
    ax.axvline(0, color=GRAU, lw=0.6)
    lab = [textwrap.fill(f"{(lambda nu: nu[0] + (f' ({nu[1]})' if nu[1] else ''))(name_einheit(r.kennwert))} – {PNAME[r.parameter]} ({GEW_EN[r.gewebe]})", 62) for _, r in K_.iterrows()]
    ax.set_yticks(range(len(K_))); ax.set_yticklabels(lab, fontsize=5.5); ax.set_ylim(len(K_) - 0.5, -0.5); ax.set_xlim(-1, 1)
    ax.set_xlabel("Spearman ρ (filled: unadjusted; open: partial, adjusted for age)")
    ax.set_title("C  Spigelman associations with q < 0.05: without vs with adjustment for age\n(partial Spearman = rank regression with age as covariate)", fontsize=7, loc="center")
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    h = [plt.Line2D([], [], ls="", marker="o", ms=5, color=GF[g], label=GEW_EN[g]) for g in GEW if g in set(K_.gewebe)]
    fig.legend(handles=h, loc="lower center", ncol=len(h), frameon=False, fontsize=6.5)
    fig.suptitle(f"{pn}: Is age a confounder of the Spigelman associations? (exploratory)", fontsize=8, y=1 - fy(0.08), va="top")
    ablegen(fig, ordner, "L03_Spigelman_mit_ohne_Altersadjustierung")

# ---------------- 5) tables and workbook sheets ----------------
def prism_blaetter(pn):
    """Sheets with values and statistics for age (neutral codes)."""
    C = CODE[pn]; KP = PANEL[pn]["KP"]; out = {}
    rl = AS[AS.panel == pn].sort_values(["q_bh", "p"]).copy(); rl["bewertung"] = np.select([rl.q_bh < 0.05, rl.q_bh < 0.10], ["q < 0,05", "Trend (q < 0,10)"], "n. s.")
    out["Alter_Rangliste"] = rl[["familie", "kennwert", "gewebe", "n", "rho", "p", "q_bh", "bewertung"]].rename(columns={"rho": "rho_Spearman"})
    for gw, bl in (("normal", "Alter_Werte_normal"), ("Adenom", "Alter_Werte_Adenom"), ("Δ Adenom − normal", "Alter_Werte_Delta")):
        d = WL[(WL.panel == pn) & (WL.gewebe == gw)].pivot_table(index="sp", columns="kennwert", values="wert", aggfunc="first")
        d = d[[k for k in PANEL[pn]["F"].kennwert if k in d.columns]]
        b = pd.DataFrame({"Spender": [C[s] for s in d.index], "Alter_Jahre": [alter(s, gw) for s in d.index],
                          "Spigelman sum": KP.reindex(d.index).P1_summe.values, "Stage III–IV (0/1)": KP.reindex(d.index).P2_stadium_III_IV.values,
                          })
        if pn == "NK/T":
            fl = WL[(WL.panel == pn) & (WL.gewebe == gw)].groupby("sp").fol.max()
            b.insert(4, "Follikel_Verdacht", np.where(fl.reindex(d.index).fillna(False).values, "ja", "nein"))
        out[bl] = pd.concat([b.reset_index(drop=True), d.reset_index(drop=True)], axis=1).sort_values("Spender")
    sp = [s for s in PAT[pn] if s in KP.index]
    out["Alter_Spigelman_Kontrolle"] = pd.DataFrame({"Spender": [C[s] for s in sp], "Alter_Jahre": AL.loc[sp, "alter"].values, "Spigelman sum": KP.loc[sp, "P1_summe"].values,
                                                     "Stage III–IV (0/1)": KP.loc[sp, "P2_stadium_III_IV"].values}).sort_values("Spender")
    ko = KO[KO.panel == pn].sort_values("q_original")
    out["Alter_Spigelman_adjustiert"] = pd.concat([KS[KS.panel == pn].drop(columns="panel").rename(columns={"pruefung": "kennwert"}).assign(gewebe="Patienten"),
                                                    ko[["gewebe", "kennwert", "parameter", "n", "rho_unadjustiert", "p_original", "q_original", "rho_partiell", "p_adj", "bewertung"]]],
                                                   ignore_index=True)
    return out


import openpyxl
from openpyxl.utils.dataframe import dataframe_to_rows


def add_table_a():
    """Write age (median, IQR; Mann-Whitney P) into the age row of table A."""
    from decimal import Decimal, ROUND_HALF_UP
    rd = lambda v: str(Decimal(repr(float(v))).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))
    p = os.path.join(E, "Tabellen", "Tabelle_A_Patientencharakteristik.xlsx"); wb = openpyxl.load_workbook(p)
    for pn, bl in (("NK/T", "A_NKT"), ("MAC", "A_MAC")):
        ws = wb[bl]; z = [c for c in ws["A"] if str(c.value).startswith("Alter bei Probenentnahme")][0].row
        g = PANEL[pn]["KP"].reindex(PAT[pn]).P2_stadium_III_IV
        for j, ss in ((2, g.index[g == 0]), (3, g.index[g == 1]), (4, g.index)):
            v = AL.loc[ss, "alter"]; ws.cell(z, j).value = f"{rd(v.median())} ({rd(v.quantile(.25))}–{rd(v.quantile(.75))})"
        ws.cell(z, 5).value = TA[TA.panel == pn].p_text.iloc[0]
    wb.save(p)


def add_sheets(pn, quelle, ziel):
    wb = openpyxl.load_workbook(quelle)
    for name, d in prism_blaetter(pn).items():
        ws = wb.create_sheet(name)
        for row in dataframe_to_rows(d, index=False, header=True):
            ws.append([None if (isinstance(v, float) and not np.isfinite(v)) else v for v in row])
    wb.save(ziel)


AS.to_csv(os.path.join(AUS, "ADD_03_age_association.csv"), index=False)
KO.to_csv(os.path.join(AUS, "ADD_03_spigelman_age_adjusted.csv"), index=False)
KS.to_csv(os.path.join(AUS, "ADD_03_age_vs_spigelman.csv"), index=False)
TA.to_csv(os.path.join(AUS, "ADD_03_table_a_age.csv"), index=False)
KW.to_csv(os.path.join(AUS, "ADD_03_internal_values.csv"), index=False)  # donor codes: for the R check only, never share
AL.rename_axis("sp").reset_index().to_csv(os.path.join(AUS, "ADD_03_internal_age.csv"), index=False)  # donor codes: never share
for pn, ordner, fn in (("NK/T", "NKT", "NKT_Prism_Werte"), ("MAC", "MAC", "MAC_Prism_Werte")):
    add_sheets(pn, os.path.join(E, ordner, fn + ".xlsx"), os.path.join(E, ordner, "8_AddOn_Alter", fn + "_with_age.xlsx"))
add_table_a()
print("ADD_03 written:", AUS)
