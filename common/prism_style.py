# prism_style - figure style for paired comparisons adenoma (Ad1) vs normal (Ad0):
# bold Arial, strong black axes without grid, Ad0 dark blue, Ad1 dark red, grey pair lines, median as black bar,
# q above a bracket between the groups. Follicle-suspect samples (if given): triangle in the tissue colour.
import numpy as np
import matplotlib.pyplot as plt

AD0, AD1, LINIE, TINTE = "#1b1f6b", "#8e1b1b", "#8c8c8c", "#000000"
RC = {"font.family": "Arial", "font.weight": "bold", "font.size": 8, "axes.labelweight": "bold", "axes.titleweight": "bold",
      "axes.linewidth": 1.6, "xtick.major.width": 1.6, "ytick.major.width": 1.6, "xtick.major.size": 4, "ytick.major.size": 4,
      "axes.edgecolor": TINTE, "xtick.color": TINTE, "ytick.color": TINTE, "pdf.fonttype": 42}


def qtext(q):
    if q is None or not np.isfinite(q):
        return ""
    return f"q = {q:.3f}" if q >= 0.001 else f"q = {q:.1e}"


def gepaart_prism(ax, a, b, titel, ylab, q=None, fol=None, xlab=("Ad0", "Ad1"), punkt=18):
    """a = Ad0 values, b = Ad1 values (same order of pairs); fol = bool per pair (follicle-suspect) or None."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    fol = np.zeros(len(a), bool) if fol is None else np.asarray(fol, bool)
    ok = np.isfinite(a) & np.isfinite(b)  # complete pairs only (as in the test)
    a, b, fol = a[ok], b[ok], fol[ok]
    for i in range(len(a)):
        ax.plot([0, 1], [a[i], b[i]], color=LINIE, lw=0.8, zorder=1, ls="--" if fol[i] else "-")
    for k, (v, col) in enumerate([(a, AD0), (b, AD1)]):
        ax.scatter(np.full((~fol).sum(), k), v[~fol], s=punkt, color=col, zorder=3, linewidths=0)
        if fol.any():
            ax.scatter(np.full(fol.sum(), k), v[fol], s=punkt * 1.6, marker="^", color=col, edgecolor="white", linewidths=0.5, zorder=4)
        ax.plot([k - 0.28, k + 0.28], [np.median(v)] * 2, color=TINTE, lw=1.4, zorder=5)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(list(xlab), fontsize=9, fontweight="bold")
    ax.set_xlim(-0.5, 1.5)
    lo = min(0, np.nanmin(np.r_[a, b]))
    hi = np.nanmax(np.r_[a, b])
    top = hi + 0.10 * (hi - lo if hi > lo else 1)
    ax.set_ylim(lo, hi + 0.30 * (hi - lo if hi > lo else 1))
    if q is not None and np.isfinite(q) and q < 0.05:  # bracket only for q < 0.05
        ax.plot([0, 0, 1, 1], [top * 0.97 + lo * 0.03, top, top, top * 0.97 + lo * 0.03], color=TINTE, lw=1.2, clip_on=False)
    ax.set_title(titel + ("\n" + qtext(q) if q is not None else ""), fontsize=9, fontweight="bold", pad=4)
    ax.set_ylabel(ylab, fontsize=8, fontweight="bold")
    ax.tick_params(labelsize=8)
    for t in ax.get_yticklabels():
        t.set_fontweight("bold")
