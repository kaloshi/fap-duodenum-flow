# ADD_14 - gating of ONE example sample of the MAC panel, started by hand:  python ADD_14_mac_gating_example.py <sample code R<run>_<well>>
# Shows the manual gates singlets (FSC-A x FSC-H) -> singlets (SSC-A x SSC-H) -> CD45+ leukocytes (CD45 x SSC-A) of the workspace FAP_REF_MAC_WSP_CD45 on version GATE2.
# The workspace also has a wide CD45 polygon ABOVE the singlet gates; it is not drawn. The final selection is the intersection of all gates, so that the order does not matter.
# Checks: singlets and CD45+ events of the sample = MC_01. The gate for dead cells (MH_02) is not part of the figure, because it removes clusters and not single events.
# The figure file carries no sample code; the numbers are in ADD_14_internal_numbers.csv. An example illustrates the gates, it is not evidence for a result.
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "common"))
import fapcfg as cfg  # noqa: E402
import os, re, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Polygon
from density_plot import Plot
from flowjo_gates import biex_ext, drin, etree, lese, pops, trafos
if len(sys.argv) != 2 or not re.fullmatch(r"R\d+_D\d{2}", sys.argv[1]): raise SystemExit("usage: ADD_14_mac_gating_example.py <sample code R<run>_<well>>")
probe = sys.argv[1]; OUT = os.path.join(cfg.stage("additional"), "gating_example"); os.makedirs(OUT, exist_ok=True)
Z = pd.read_csv(os.path.join(cfg.stage("mac_cd45"), "MC_01_zaehlung_python.csv")).set_index("probe")
MAN = pd.read_csv(os.path.join(cfg.stage("mac_adenoma"), "MAN_01_je_probe.csv")).set_index("probe")
if probe not in Z.index or probe not in MAN.index or MAN.loc[probe, "kleine_probe"]: raise SystemExit("the example must be a sample of the main analysis")
z = Z.loc[probe]; run = probe[1:probe.index("_")]; S = []
for s in etree.parse(cfg.ref("MAC_WSP_CD45")).iter("Sample"):
    u = s.find("DataSet").get("uri"); f = cfg.fcs_path(u) if f"MAC_Run_{run}_" in u else ""
    if os.path.basename(f) == z.datei: S.append((s, f))
assert len(S) == 1, "sample not found once in the workspace"
s, f = S[0]; D, P, T = lese(f), pops(s), trafos(s); TOP = "/CD45 : BUV395 - Area, SSC - Area subset"; SING, SC = TOP + "/Singlets", TOP + "/Singlets/Single Cells"; LEU = SC + "/Leukozyten CD45+"
m1 = drin(D, P[SING], T); m2 = m1 & drin(D, P[SC], T); leu = m2 & drin(D, P[LEU], T); alle = leu & drin(D, P[TOP], T)
assert m2.sum() == z.wurzel_singlets and alle.sum() == z.cd45_flowjo, "numbers differ from MC_01"
PL = Plot(T); plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none", "mathtext.default": "regular"}); LIM = (0, 4096)
fig = plt.figure(figsize=(7.4, 2.5), facecolor="white"); ax = [fig.add_axes([x, 0.18, 0.235, 0.7]) for x in (0.07, 0.4, 0.73)]
name = lambda c: "CD45 " + c[:-2] if c.startswith("BUV") else c; ecken = []
for a, m, g, t in zip(ax, (np.ones(len(D), bool), m1, m2), (P[SING], P[SC], P[LEU]), ("Singlets (FSC)", "Singlets (SSC)", "Leukocytes")):
    art, (cx, cy), V = g; PL.dichte(a, D, m, (cx, cx), (cy, cy), name(cx), name(cy))
    if art == "poly": V = np.column_stack([biex_ext(T[c], V[:, i]) for i, c in enumerate((cx, cy))])
    else:
        (x0, x1), (y0, y1) = [[LIM[i] if not np.isfinite(v) else PL.xf(c, [v])[0] for i, v in enumerate(l)] for c, l in zip((cx, cy), V)]; V = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
    a.add_patch(Polygon(np.clip(V, *LIM), closed=True, fill=False, ec="black", lw=1.0)); a.text(.05, .93, t, transform=a.transAxes, fontsize=8.5, va="top"); ecken.append(V)
for i in (0, 1):
    p = fig.transFigure.inverted().transform(ax[i].transData.transform(np.clip(ecken[i], *LIM).mean(0))); fig.add_artist(FancyArrowPatch(p, (ax[i + 1].get_position().x0 - 0.062, p[1]), transform=fig.transFigure, arrowstyle="-|>", mutation_scale=9, lw=0.9, color="black"))
for e in ("png", "pdf", "svg"): fig.savefig(os.path.join(OUT, "Fig_mac_gating." + e), dpi=400, facecolor="white", bbox_inches="tight")
pd.DataFrame([dict(probe=probe, gesamt=len(D), singlets_fsc=int(m1.sum()), singlets_ssc=int(m2.sum()), cd45=int(alle.sum()))]).to_csv(os.path.join(OUT, "ADD_14_internal_numbers.csv"), index=False)
print("ADD_14: numbers = MC_01; figure written")
