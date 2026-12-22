# ADD_05 - composition of every threshold gate of family F1 by cluster-defined sublineage (descriptive, no test), and share of CD69+ CD103+ cells in the
# sublineage CD8 CD45RA+ (CD45RO-). Cell level: FINAL_K and the fixed assignment of AN_08; gates as in AN_05 (level T = CD3+, level N = CD3-).
# Check: gate percentages per sample = AN_05; rows sum to 100 %.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import os, sys, glob, colorsys
import numpy as np, pandas as pd, flowio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb, to_hex
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none"})
V = cfg.DATA; A = cfg.stage("nkt_analysis"); OUT = os.path.join(cfg.stage("additional"), "gate_composition"); os.makedirs(OUT, exist_ok=True)
ABB = os.path.join(cfg.stage("figures"), "NKT", "9_Supplement_gated_and_states"); os.makedirs(ABB, exist_ok=True)
MK = list(pd.read_csv(os.path.join(cfg.ref("NKT_SPECTRA_DIR"), "G2P2.csv"), index_col=0).index)
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]
P = cfg.drop_excluded(pd.read_csv(os.path.join(A, "AN_02_proben.csv"), dtype={"spender": str})); Z = pd.read_csv(os.path.join(A, "AN_08_zellen_sublinie.csv.gz"))
A05 = pd.read_csv(os.path.join(A, "AN_05_populationen_je_probe.csv")).set_index("probe")
LOG, ZA = [], []
# gate: (column of AN_05, level, condition, display name, class)
GATES = [("T_CD8_TRM_CD69_CD103", "T", lambda p: p("CD8a") & ~p("CD4") & p("CD69") & p("CD103"), "CD8 TRM (gated)", "B"),
         ("T_CD8", "T", lambda p: p("CD8a") & ~p("CD4"), "CD8 (gated)", "B"),
         ("T_CD4", "T", lambda p: p("CD4") & ~p("CD8a"), "CD4 (gated)", "B"),
         ("T_CD8_CD94", "T", lambda p: p("CD8a") & p("CD94"), "CD8 CD94+ (gated)", "B"),
         ("T_gd", "T", lambda p: p("TCRgd"), "γδ T (gated)", "B"),
         ("T_CD4_TRM_CD69_CD103", "T", lambda p: p("CD4") & ~p("CD8a") & p("CD69") & p("CD103"), "CD4 TRM (gated)", "B"),
         ("N_NK_CD56_oder_CD94", "N", lambda p: p("CD56") | p("CD94"), "CD3− CD56+ or CD94+ (gated)", "B"),
         ("N_ILC3_ckit_NKp44", "N", lambda p: p("c-kit") & p("NKp44"), "CD3− c-kit+ NKp44+ (gated)", "B"),
         ("N_ILC2_CRTH2", "N", lambda p: p("CRTH2"), "CD3− CRTH2+ (gated)", "B"),
         ("T_CD56", "T", lambda p: p("CD56"), "T CD56+ (state)", "C"),
         ("N_CD69_CD103", "N", lambda p: p("CD69") & p("CD103"), "CD3− CD69+CD103+ (state)", "C")]
SUB = ["CD8 Trm", "CD8 CD45RA+RO-", "CD8 CD69-", "CD8 CD69+ CD103-", "IEL-artige T (CD8dim/CD8-)", "gd T", "CD4 Trm CD103+", "CD4 Gedaechtnis",
       "CD4 CD45RA+RO-", "Treg", "DP T", "NK", "ILC2 (CRTH2+)", "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)", "nicht zuordenbar"]
EN = {"CD8 Trm": "CD8 Trm", "CD8 CD45RA+RO-": "CD8 CD45RA+ (CD45RO−),\nnon-resident", "CD8 CD69-": "CD8 CD69−", "CD8 CD69+ CD103-": "CD8 CD69+CD103−", "IEL-artige T (CD8dim/CD8-)": "IEL-like T (CD8dim/CD8−)",
      "gd T": "γδ T", "CD4 Trm CD103+": "CD4 Trm CD103+", "CD4 Gedaechtnis": "CD4 memory", "CD4 CD45RA+RO-": "CD4 CD45RA+ (CD45RO−),\nnon-resident", "Treg": "Treg",
      "DP T": "DP T", "NK": "NK", "ILC2 (CRTH2+)": "ILC2", "ILC3 NKp44+": "ILC3 NKp44+", "ILC NKp44- (ILC1/ILC3 NKp44-)": "ILC NKp44−", "nicht zuordenbar": "unassigned (CD3−)"}
LIN = {"CD8 Trm": "CD8", "CD8 CD45RA+RO-": "CD8", "CD8 CD69-": "CD8", "CD8 CD69+ CD103-": "CD8", "IEL-artige T (CD8dim/CD8-)": "IEL", "gd T": "gd", "CD4 Trm CD103+": "CD4",
       "CD4 Gedaechtnis": "CD4", "CD4 CD45RA+RO-": "CD4", "Treg": "CD4", "DP T": "DP", "NK": "NK", "ILC2 (CRTH2+)": "ILC", "ILC3 NKp44+": "ILC",
       "ILC NKp44- (ILC1/ILC3 NKp44-)": "ILC", "nicht zuordenbar": "NA"}
LF = {"CD8": "#d62728", "IEL": "#ff7f0e", "gd": "#9467bd", "CD4": "#2ca02c", "DP": "#bcbd22", "NK": "#17becf", "ILC": "#e377c2", "NA": "#b3b3b3"}


def abstufen(basis, v):
    r, g_, b = to_rgb(basis); h, l, s = colorsys.rgb_to_hls(r, g_, b); l = l * (1 + v) if v < 0 else l + (1 - l) * v
    return to_hex(colorsys.hls_to_rgb(h, min(max(l, 0), 1), s))


FARBE = {}
for L in dict.fromkeys(LIN.values()):
    ss = [s for s in SUB if LIN[s] == L]; st = [0.0] if len(ss) == 1 else np.linspace(-0.30, 0.34, len(ss))
    for s, v in zip(ss, st): FARBE[s] = abstufen(LF[L], v)


def lese(f):
    d = flowio.FlowData(f, ignore_offset_error=True); n = int(d.text["par"]); nm = [d.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, n)), columns=nm)


rows, je, ra = [], [], []
for p in P.itertuples():
    zz = Z[Z.probe == p.probe]
    F = lese(glob.glob(os.path.join(V, f"NK_Run_{p.run}_entmischt", "FCS", "FINAL_K", p.well + " *.fcs"))[0]).iloc[zz.ev.values]
    X = np.arcsinh(F[MK].values / 6000); Xd = dict(zip(MK, X.T))
    pos = lambda m: Xd[m] > CY[m]
    eb = zz.ebene.values; sub = zz.sublinie.values
    for col, e_, f_, nm, kl in GATES:
        g = (eb == e_) & f_(pos)
        je.append(dict(probe=p.probe, gate=col, pct_basis=100 * g.sum() / (eb == e_).sum()))
        vc = pd.Series(sub[g]).value_counts()
        for s, n in vc.items():
            rows.append(dict(probe=p.probe, gate=col, sublinie=s, n=int(n)))
    m = sub == "CD8 CD45RA+RO-"
    ra.append(dict(probe=p.probe, n_RA=int(m.sum()), n_RA_69_103=int((m & pos("CD69") & pos("CD103")).sum())))
R = pd.DataFrame(rows); JE = pd.DataFrame(je); RA = pd.DataFrame(ra)
d = max(float(abs(JE[JE.gate == c].set_index("probe").pct_basis - A05.loc[JE[JE.gate == c].probe, c].values).max()) for c, *_ in GATES)
LOG.append(f"check gate fractions per sample = AN_05 (gates x {len(P)} samples): max |Δ| {d:.2e}")
ok = d < 1e-9
K = R.groupby(["gate", "sublinie"]).n.sum().reset_index()
K["pct"] = 100 * K.n / K.groupby("gate").n.transform("sum")
ok &= bool(np.allclose(K.groupby("gate").pct.sum(), 100))
K.to_csv(os.path.join(OUT, "ADD_05_composition.csv"), index=False)
# Kreuztabelle CD8 TRM (gated)
g8 = R[R.gate == "T_CD8_TRM_CD69_CD103"]
tot = g8.groupby("probe").n.sum()
kt = g8.groupby("sublinie").n.sum().reindex(SUB).fillna(0).astype(int)
med = {s: float((g8[g8.sublinie == s].set_index("probe").n.reindex(tot.index).fillna(0) / tot * 100).median()) for s in SUB}
KT = pd.DataFrame({"sublinie": SUB, "n": kt.values, "pct": 100 * kt.values / kt.sum(), "median_je_probe_pct": [med[s] for s in SUB]})
KT.to_csv(os.path.join(OUT, "ADD_05_crosstab_CD8TRM_gated.csv"), index=False)
ZZ = [("CD8 TRM (gated) Zellen gesamt", kt.sum())] + [(f"CD8 TRM (gated) Anteil {s} (%)", 100 * kt[s] / kt.sum()) for s in SUB]
ZZ += [("CD8 TRM (gated) Anteil CD4-Linie übrige (CD4 CD45RA+RO−, Treg) + DP (%)", 100 * (kt["CD4 CD45RA+RO-"] + kt["Treg"] + kt["DP T"]) / kt.sum())]
ZZ += [("CD8 CD45RA+ (CD45RO−): Zellen gesamt", RA.n_RA.sum()), ("CD8 CD45RA+ (CD45RO−): Anteil CD69+CD103+ (%)", 100 * RA.n_RA_69_103.sum() / RA.n_RA.sum())]
for col, e_, f_, nm, kl in GATES:
    k = K[K.gate == col].set_index("sublinie")
    ZZ += [(f"{nm}: Zellen gesamt", k.n.sum())] + [(f"{nm}: Anteil {s} (%)", k.pct.get(s, 0.0)) for s in SUB]
pd.DataFrame(ZZ, columns=["kennwert", "wert"]).to_csv(os.path.join(OUT, "ADD_05_summary.csv"), index=False)
# ---- figure: stacked 100 % bars (16 cm)
CM = 1 / 2.54
fig, ax = plt.subplots(figsize=(16 * CM, 9.2 * CM))
fig.subplots_adjust(left=0.27, right=0.585, top=0.92, bottom=0.10)
yl = [nm + ("" if kl == "B" else "") for _, _, _, nm, kl in GATES]
for i, (col, e_, f_, nm, kl) in enumerate(GATES):
    k = K[K.gate == col].set_index("sublinie")
    left = 0.0
    for s in SUB:
        v = float(k.pct.get(s, 0.0))
        if v > 0:
            ax.barh(i, v, left=left, color=FARBE[s], edgecolor="white", linewidth=0.3, height=0.72)
            left += v
ax.set_yticks(range(len(GATES))); ax.set_yticklabels(yl, fontsize=7); ax.invert_yaxis()
ax.axhline(8.5, color="#333333", lw=0.6, ls="--")
ax.set_xlim(0, 100); ax.set_xlabel("cells of the gate, by cluster sublineage (%)", fontsize=7); ax.tick_params(labelsize=7, length=2)
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.text(101.5, 4, "gated,\nnot lineage-\nrestricted", fontsize=7, va="center")
ax.text(101.5, 9.5, "states", fontsize=7, va="center")
han = [plt.Rectangle((0, 0), 1, 1, color=FARBE[s]) for s in SUB]
fig.legend(han, [EN[s] for s in SUB], loc="center left", bbox_to_anchor=(0.725, 0.52), fontsize=7, frameon=False, title="Cluster sublineage", title_fontsize=7, handlelength=1.0)
fig.text(0.01, 0.965, f"Composition of threshold-gated populations by cluster-defined sublineage (all {len(P)} samples, pooled cells)", fontsize=7, ha="left", va="center")
import figure_style as STIL
mang = STIL.pruefe_texte(fig, "S05_gate_composition_by_sublineage", LOG); 
for ext in ("png", "pdf", "svg"):
    fig.savefig(os.path.join(ABB, f"S05_gate_composition_by_sublineage.{ext}"), dpi=600 if ext == "png" else None, facecolor="white",
                metadata={"Software": None} if ext == "png" else ({"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None} if ext == "pdf" else {"Date": None, "Creator": None}))
plt.close(fig)
# ---- Prism-Excel
with pd.ExcelWriter(os.path.join(OUT, "S05_gate_composition.xlsx")) as xw:
    pd.DataFrame({"Sheet": ["S05_composition_pct", "CD8TRM_gated_crosstab"],
                  "Content": ["Prism grouped table: rows = gates, columns = cluster sublineages, values = % of the gate's cells (all samples pooled); rows sum to 100 %",
                              "CD8 TRM (gated) × cluster sublineage: cells, % of gated cells (pooled), median per sample (%)"]}).to_excel(xw, sheet_name="00_Contents", index=False)
    T_ = pd.DataFrame([{**{"Gate": nm, "Class": "gated, not lineage-restricted" if kl == "B" else "functional state"},
                        **{EN[s]: float(K[(K.gate == col) & (K.sublinie == s)].pct.sum()) for s in SUB}} for col, e_, f_, nm, kl in GATES])
    T_.to_excel(xw, sheet_name="S05_composition_pct", index=False)
    KT.assign(Sublineage=KT.sublinie.map(EN))[["Sublineage", "n", "pct", "median_je_probe_pct"]].rename(
        columns={"n": "Cells", "pct": "Pct_of_gated_cells", "median_je_probe_pct": "Median_per_sample_pct"}).to_excel(xw, sheet_name="CD8TRM_gated_crosstab", index=False)
print("\n".join(LOG)); sys.exit(0 if ok else 1)
