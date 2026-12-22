# ADD_10 - gating of ONE example sample of the NK/T panel, started by hand:  python ADD_10_gating_example.py <sample code R<run>_<well>> <workspace.wsp> [<workspace.wsp> ...]
# Workspaces: the ones given to GS_01 (manual gates on version G2P2_187_DT). Figures: Fig_pregating (manual gates: leukocytes -> singlets -> live -> lymphocytes) and
# Fig_threshold_gating (fixed thresholds of AN_05: Lineage/CD3 -> CD8a/CD4 -> CD69/CD103 on version FINAL_K). FlowJo-like density plots on the axis scales of the workspace.
# Checks: events per gate and gate membership = GS_01; selected cells and percentages = AN_05. The figure files carry no sample code; the numbers are in ADD_10_internal_numbers.csv.
# Choice of the example: a normal-mucosa sample that is neither follicle-suspect nor affected by the staining artefact and shows a distinct population of dead cells. The first two
# conditions and the tissue are enforced here. An example illustrates the gates, it is not evidence for a result.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import glob, os, re, sys, urllib.parse, warnings
warnings.filterwarnings("ignore")   # FlowKit lists the names of all other files of the workspace
import numpy as np, pandas as pd, flowio, flowkit as fk
from lxml import etree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from density_plot import Plot, gate  # noqa: E402
from matplotlib.patches import FancyArrowPatch
if len(sys.argv) < 3 or not re.fullmatch(r"R\d+_E\d{2}", sys.argv[1]): raise SystemExit("usage: ADD_10_gating_example.py <sample code R<run>_<well>> <workspace.wsp> [...]")
probe = sys.argv[1]; run, well = re.fullmatch(r"R(\d+)_(E\d{2})", probe).groups()
A_, G = cfg.stage("nkt_analysis"), cfg.stage("nkt_gating"); OUT = os.path.join(cfg.stage("additional"), "gating_example"); os.makedirs(OUT, exist_ok=True)
CY = pd.read_csv(cfg.ref("NKT_THRESHOLDS")).set_index("marker")["schwelle"]; LIN_MAX = 1.0   # Lineage-negative: asinh(x/6000) <= 1 as in AN_05
NF = pd.read_csv(os.path.join(cfg.stage("nkt_final"), "NF_01_je_probe.csv")).set_index("probe")
if probe not in NF.index or NF.loc[probe, "ad"] != "Ad0" or NF.loc[probe, "follikel_verdacht"] or probe in cfg.artefact_samples():
    raise SystemExit("the example must be an analysed normal-mucosa sample that is neither follicle-suspect nor affected by the staining artefact")

# ---------------- manual gates
gz = pd.read_csv(os.path.join(G, "GS_01_zahlen.csv")); gz = gz[gz.gruppe.str.startswith(f"Run {run}") & gz.gruppe.str.contains(" gefärbt") & gz.datei.str.startswith(well)]
assert len(gz) == 1, "sample not found once in GS_01"; gz = gz.iloc[0]
treffer = [(w, e.get("uri")) for w in sys.argv[2:] for e in etree.parse(w).getroot().iter("DataSet")]
treffer = [(w, u) for w, u in treffer if urllib.parse.unquote(u).replace("\\", "/").endswith("/" + gz.datei) and f"/NK_Run_{run}_" in urllib.parse.unquote(u)]
if len(treffer) != 1: raise SystemExit(f"the sample was found {len(treffer)} times in the workspaces, expected once")
W = fk.Workspace(treffer[0][0], fcs_samples=[cfg.fcs_path(treffer[0][1])]); sid = W.get_sample_ids()[0]; W.analyze_samples(sample_id=sid, use_mp=False)
rep = W.get_gating_results(sid).report; rep = rep.assign(tiefe=rep.gate_path.map(len)).sort_values("tiefe"); assert list(rep.tiefe) == [1, 2, 3, 4, 5], "expected five nested gates"
GT = [W.get_gate(sid, r.gate_name, gate_path=tuple(r.gate_path)) for r in rep.itertuples()]; mem = [W.get_gate_membership(sid, r.gate_name, gate_path=tuple(r.gate_path)) for r in rep.itertuples()]
for m, c in zip(mem, ["CD45_SSC", "Singlets1", "Singlets2", "Lebend", "Lymph"]): assert int(m.sum()) == int(gz[c]), f"gate {c} differs from GS_01"
ms = np.load(os.path.join(G, "GS_01_mitglied", re.sub(r"[^\w.-]+", "_", gz.gruppe) + "__" + gz.datei + ".npy")).astype(bool); assert np.array_equal(mem[4], ms)
TR = W.get_transforms(sid); sm = W.get_sample(sid); KAN = dict(zip([s.split(" : ")[0].strip().lower() for s in sm.pns_labels], sm.pnn_labels)); XG = pd.DataFrame(sm.get_events(source="raw"), columns=sm.pnn_labels)

# ---------------- thresholds as AN_05
f = glob.glob(os.path.join(cfg.DATA, f"NK_Run_{run}_entmischt", "FCS", "FINAL_K", well + " *.fcs")); assert len(f) == 1
d = flowio.FlowData(f[0], ignore_offset_error=True); k = int(d.text["par"]); F = pd.DataFrame(np.reshape(np.asarray(d.events, float), (-1, k)), columns=[d.text[f"p{i}n"] for i in range(1, k + 1)])
assert len(F) == len(XG) and np.allclose(F["FSC-A"], XG["FSC-A"], rtol=1e-6), "events of the two versions differ"
ca = np.load(os.path.join(cfg.stage("nkt_artefacts"), "CL_01_mitglied", f"Run{run}_{well}.npy")); art = np.zeros(len(F), bool); art[ca[ca[:, 2] == 1, 0]] = True
wert = lambda m: np.arcsinh(F[m].values / 6000); pos = lambda m: wert(m) > CY[m]
basis = ms & ~art; lin_neg = wert("Lineage") <= LIN_MAX; T = basis & lin_neg & pos("CD3"); N = basis & lin_neg & ~pos("CD3"); cd8 = T & pos("CD8a") & ~pos("CD4"); cd4 = T & pos("CD4") & ~pos("CD8a"); trm = cd8 & pos("CD69") & pos("CD103")
A5 = pd.read_csv(os.path.join(A_, "AN_05_populationen_je_probe.csv")).set_index("probe").loc[probe]; assert T.sum() == A5.n_T and N.sum() == A5.n_N, "cell numbers differ from AN_05"
for c, m in (("T_CD8", cd8), ("T_CD4", cd4), ("T_CD8_TRM_CD69_CD103", trm)): assert abs(100 * m.sum() / T.sum() - A5[c]) < 1e-9, f"{c} differs from AN_05"

# ---------------- drawing on the axis scale of the workspace (0 to 4096)
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none", "mathtext.default": "regular"})
PL = Plot(TR); xf, dichte = PL.xf, PL.dichte

pfeil = lambda fig, a, b: fig.add_artist(FancyArrowPatch(a, b, transform=fig.transFigure, arrowstyle="-|>", mutation_scale=9, lw=0.9, color="black"))
speichern = lambda fig, name: [fig.savefig(os.path.join(OUT, f"{name}.{e}"), dpi=400, facecolor="white", bbox_inches="tight") for e in ("png", "pdf", "svg")]
kurz = lambda ch: re.sub(r"[\[\]]|-A$", "", ch).strip()
kan = lambda m: (m, KAN[m.lower()])

# ---- manual gates
fig = plt.figure(figsize=(7.6, 3.9), facecolor="white"); ax = [fig.add_axes([x, y, 0.165, 0.33]) for x, y in ((0.07, 0.6), (0.315, 0.6), (0.56, 0.6), (0.805, 0.6), (0.07, 0.1))]
NAME = {"FSC-A": "FSC-A", "FSC-H": "FSC-H", "SSC-A": "SSC-A", "SSC-H": "SSC-H", KAN["cd45"]: "CD45 " + kurz(KAN["cd45"]), KAN["viability"]: "Viability " + kurz(KAN["viability"])}
V = []
for a, g, m in zip(ax, GT, [np.ones(len(XG), bool)] + mem[:4]):
    x, y = [d_.id for d_ in g.dimensions]; dichte(a, XG, m, (x, x), (y, y), NAME.get(x, x), NAME.get(y, y)); V.append(gate(a, g))
tot = 100 * (1 - mem[3].sum() / mem[2].sum())
for a, x, y, t, ha in ((ax[0], .62, .06, "Leukocytes", "center"), (ax[1], .05, .9, "Singlets (SSC)", "left"), (ax[2], .05, .9, "Singlets (FSC)", "left"), (ax[4], .55, .06, "Lymphocytes", "center")): a.text(x, y, t, transform=a.transAxes, fontsize=8.5, ha=ha)
ax[3].text(0.04, 0.93, f"Dead cells\n{tot:.1f}%", transform=ax[3].transAxes, fontsize=7.5, va="top")
ax[3].annotate(f"Live cells\n{100 - tot:.1f}%", xy=(V[3][:, 0].min(), V[3][:, 1].mean()), xytext=(0.05, 0.42), textcoords="axes fraction", fontsize=7.5, va="center", arrowprops=dict(arrowstyle="-|>", lw=0.8, color="black", mutation_scale=7))
zu_fig = lambda a, xy: fig.transFigure.inverted().transform(a.transData.transform(xy))
for i in range(3): p = zu_fig(ax[i], V[i].mean(0)); pfeil(fig, p, (ax[i + 1].get_position().x0 - 0.062, p[1]))
p = zu_fig(ax[3], (V[3][:, 0].max(), V[3][:, 1].mean())); t4 = ax[4].get_position(); xr = ax[3].get_position().x1 + 0.015; xm = (t4.x0 + t4.x1) / 2
fig.add_artist(Line2D([p[0], xr, xr, xm], [p[1], p[1], 0.5, 0.5], transform=fig.transFigure, color="black", lw=0.9)); pfeil(fig, (xm, 0.5), (xm, t4.y1 + 0.01)); speichern(fig, "Fig_pregating"); plt.close(fig)

# ---- fixed thresholds
fig = plt.figure(figsize=(7.4, 2.55), facecolor="white"); ax = [fig.add_axes([x, 0.17, 0.235, 0.66]) for x in (0.07, 0.4, 0.73)]
ecke = {"++": (.97, .97, "right", "top"), "+-": (.97, .03, "right", "bottom"), "-+": (.03, .97, "left", "top"), "--": (.03, .03, "left", "bottom")}
text = lambda a, e, t: a.text(ecke[e][0], ecke[e][1], t, transform=a.transAxes, fontsize=7.5, ha=ecke[e][2], va=ecke[e][3], fontweight="bold", linespacing=1.1)
linie = lambda a, m, wo, s: (a.axvline if wo == "x" else a.axhline)(xf(KAN[m.lower()], [6000 * np.sinh(s)])[0], color="black", lw=1.0)


def feld(a, maske, mx, my, titel, lab, labels, sy=None):
    dichte(a, F, maske, kan(mx), kan(my), f"{lab[0]} {kurz(KAN[mx.lower()])}", f"{lab[1]} {kurz(KAN[my.lower()])}"); linie(a, mx, "x", CY[mx]); linie(a, my, "y", CY[my] if sy is None else sy); a.set_title(titel, fontsize=8.5, fontweight="bold", pad=3)
    if labels is None: return
    px, py = pos(mx), pos(my); q = {"++": px & py, "+-": px & ~py, "-+": ~px & py, "--": ~px & ~py}
    for e, m in q.items(): v = f"{100 * (maske & m).sum() / maske.sum():.1f}%"; l = labels.get(e); text(a, e, v if l is None else f"{l}\n{v}" if e[1] == "-" else f"{v}\n{l}")


feld(ax[0], basis, "CD3", "Lineage", "Lymphocytes (artefact clusters removed)", ("CD3", "Lineage"), None, LIN_MAX); pc = lambda m: f"{100 * m.sum() / basis.sum():.1f}%"
text(ax[0], "+-", f"T cells\n{pc(T)}"); text(ax[0], "--", f"CD3$^{{-}}$\n{pc(N)}"); text(ax[0], "-+", f"Lin$^{{+}}$ {pc(basis & ~lin_neg)}")
feld(ax[1], T, "CD8a", "CD4", "Lin$^{-}$ T cells", ("CD8α", "CD4"), {"+-": "CD8", "-+": "CD4", "++": "DP"}); feld(ax[2], cd8, "CD103", "CD69", "CD8α$^{+}$CD4$^{-}$ T cells", ("CD103", "CD69"), {"++": "CD8 TRM"})
for a, b in zip(ax, ax[1:]): y = a.get_position().y0 + a.get_position().height / 2; pfeil(fig, (a.get_position().x1 + 0.004, y), (b.get_position().x0 - 0.062, y))
speichern(fig, "Fig_threshold_gating"); plt.close(fig)
pd.DataFrame([dict(probe=probe, gesamt=len(F), leukozyten=int(mem[0].sum()), singlets_ssc=int(mem[1].sum()), singlets_fsc=int(mem[2].sum()), lebend=int(mem[3].sum()), lymphozyten=int(ms.sum()), tot_pct=tot, artefakt=int((ms & art).sum()),
                   lin_pos=int((basis & ~lin_neg).sum()), T=int(T.sum()), CD3neg=int(N.sum()), cd8_pct_T=100 * cd8.sum() / T.sum(), cd4_pct_T=100 * cd4.sum() / T.sum(), cd8trm_pct_T=100 * trm.sum() / T.sum())]).to_csv(os.path.join(OUT, "ADD_10_internal_numbers.csv"), index=False)
print("ADD_10: gates = GS_01, thresholds = AN_05; figures written")
