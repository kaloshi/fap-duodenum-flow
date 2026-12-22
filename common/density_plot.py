"""FlowJo-like density plots of gates on the axis scale of a FlowJo workspace (0 to 4096), used by the gating examples ADD_10 and ADD_14."""
import numpy as np
from matplotlib.patches import Polygon
from scipy.ndimage import gaussian_filter

LIM = (0, 4096)


class Plot:
    """TR: transformation per channel, as read from the workspace."""

    def __init__(self, TR):
        self.TR = TR

    def xf(self, ch, v):
        return np.asarray(self.TR[ch].apply(np.asarray(v, float).reshape(-1, 1))).ravel()

    def achse(self, ax, ch, wo, lab):
        kand = [(self.xf(ch, [0])[0], "0")] + [(self.xf(ch, [s * 10 ** e])[0], ("−" if s < 0 else "") + f"$10^{{{e}}}$") for e in range(1, 8) for s in (1, -1)]
        behalten = []
        for p, l in sorted(x for x in kand if x[1] == "0" or LIM[0] + 5 < x[0] < LIM[1] - 1):   # minimum distance of the labels; 0 has priority
            if l == "0": behalten = [x for x in behalten if abs(x[0] - p) > 230] + [(p, l)]
            elif all(abs(p - x[0]) > (330 if l.startswith("−") else 230) for x in behalten): behalten.append((p, l))
        neg = [x for x in behalten if x[1].startswith("−")][:1]; behalten = sorted([x for x in behalten if not x[1].startswith("−")] + neg)
        klein = [p for p in self.xf(ch, [s * j * 10 ** e for e in range(8) for s in (1, -1) for j in range(2, 10)]) if LIM[0] < p < LIM[1]]
        a = ax.xaxis if wo == "x" else ax.yaxis; a.set_ticks([p for p, _ in behalten], [l for _, l in behalten]); a.set_ticks(klein, minor=True); a.set_label_text(lab, fontweight="bold", fontsize=9); a.labelpad = 1
        ax.tick_params(which="minor", length=1.8, width=0.6); ax.tick_params(which="major", length=3.5, width=0.8, labelsize=7, pad=1.5)

    def dichte(self, ax, D, maske, x_, y_, labx, laby):
        """x_, y_ = (column of D, channel that defines the axis scale)."""
        x, y = self.xf(x_[1], D[x_[0]].values[maske]), self.xf(y_[1], D[y_[0]].values[maske]); H, xe, ye = np.histogram2d(x, y, bins=256, range=[LIM, LIM]); H = gaussian_filter(H, 1.5)
        c = H[np.clip(np.digitize(x, xe) - 1, 0, 255), np.clip(np.digitize(y, ye) - 1, 0, 255)]; o = np.argsort(c, kind="stable")
        ax.scatter(x[o], y[o], c=c[o] / c.max(), cmap="jet", s=1.0, linewidths=0, rasterized=True, vmin=0, vmax=0.8); ax.set_xlim(LIM); ax.set_ylim(LIM); self.achse(ax, x_[1], "x", labx); self.achse(ax, y_[1], "y", laby)


def gate(ax, g):
    if hasattr(g, "vertices"): V = np.asarray(g.vertices, float)
    else:
        (x0, x1), (y0, y1) = [(LIM[0] if d_.min is None else d_.min, LIM[1] if d_.max is None else d_.max) for d_ in g.dimensions]; V = np.array([[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
    ax.add_patch(Polygon(V, closed=True, fill=False, ec="black", lw=1.0)); return V
