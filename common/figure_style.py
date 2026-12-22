"""Heat map and point-plot helpers with a fixed final width of 16 cm, Arial and text >= 7 pt; includes a check for text size and overlap."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter, NullLocator
from matplotlib.text import Text

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": 0.5})
CM = 1 / 2.54
BREITE_CM = 16.0
FS = 7.0
# colour scale blue - white - red
CMAP = LinearSegmentedColormap.from_list("rdbu_v5", ["#2166ac", "#ffffff", "#b2182b"])
GRAU_TEXT = "#333333"


def textbreite_cm(texte, fs=FS, rotation=0):
    """Largest width (or height for 90 degrees) of a list of texts in cm."""
    f = plt.figure(figsize=(10, 10))
    r = f.canvas.get_renderer()
    w = 0.0
    for t in texte:
        tt = f.text(0, 0, t, fontsize=fs, rotation=rotation)
        bb = tt.get_window_extent(renderer=r)
        w = max(w, (bb.height if rotation == 90 else bb.width) / f.dpi / CM)
    plt.close(f)
    return w


def pruefe_texte(fig, name, log):
    """Font size >= 7 pt, all text inside the figure, no overlap of two texts; returns the list of problems."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    fb = fig.bbox
    T = [t for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip() and t.figure is fig]
    fehler = []
    bbs = []
    for t in T:
        if t.get_fontsize() < FS - 1e-9:
            fehler.append(f"Schrift {t.get_fontsize():.2f} pt < 7: {t.get_text()!r}")
        bb = t.get_window_extent(renderer=r)
        if bb.x0 < fb.x0 - 1 or bb.y0 < fb.y0 - 1 or bb.x1 > fb.x1 + 1 or bb.y1 > fb.y1 + 1:
            fehler.append(f"außerhalb: {t.get_text()!r}")
        bbs.append((t.get_text(), bb))
    for i in range(len(bbs)):
        for j in range(i + 1, len(bbs)):
            a, b = bbs[i][1], bbs[j][1]
            ov_x = min(a.x1, b.x1) - max(a.x0, b.x0)
            ov_y = min(a.y1, b.y1) - max(a.y0, b.y0)
            if ov_x > 0.5 and ov_y > 0.5:
                fehler.append(f"Überlappung: {bbs[i][0]!r} / {bbs[j][0]!r}")
    groessen = sorted({round(t.get_fontsize(), 2) for t in T})
    w, h = fig.get_size_inches() / CM
    log.append(f"{name}: {w:.2f} × {h:.2f} cm, {len(T)} texts, font sizes {groessen} pt, defects {len(fehler)}")
    for f_ in fehler:
        log.append("   MANGEL " + f_)
    return fehler


def speichern(fig, basis):
    """PNG 600 dpi, PDF and SVG; fixed size (no bbox_inches='tight'), metadata without date."""
    fig.savefig(basis + ".png", dpi=600, facecolor="white", metadata={"Software": None})
    fig.savefig(basis + ".pdf", facecolor="white", metadata={"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None})
    fig.savefig(basis + ".svg", facecolor="white", metadata={"Date": None, "Creator": None})
    plt.close(fig)


def log_ticks(nmin, nmax):
    """Decades in the range; with more than three only every second."""
    v = [10 ** k for k in range(1, 7) if nmin / 3 <= 10 ** k <= nmax * 2.0]
    if len(v) > 3:
        v = v[::2]
    return v, [{10: "10", 100: "100", 1000: "1k", 10000: "10k", 100000: "100k", 1000000: "1M"}[x] for x in v]


def heatmap(Z, zeilen, spalten, n, streifen, vmin, vmax, legende, basis, log, zeilenhoehe_cm=0.40, cb_label="z-score", cb_ticks=None,
            n_label="cells (log)", legende_titel="Main lineage", cb_extend="neither"):
    """Z: 2D array (rows x markers, colour values); zeilen/spalten: row/column labels; n: cells per row (bars, log);
    streifen: list of colour lists (per row); legende: list (text, colour); returns the problems found by the text check."""
    nz, nm = Z.shape
    lab_w = textbreite_cm(zeilen) + 0.10
    col_h = textbreite_cm(spalten, rotation=90) + 0.10
    links, rechts = 0.10, 0.10
    nbar_w = 1.60
    x_bar = links
    x = x_bar + nbar_w + 0.12
    strip_x = []
    for _ in streifen:
        strip_x.append(x)
        x += 0.30
    x_hm = x + 0.08
    hm_w = BREITE_CM - rechts - lab_w - 0.08 - x_hm
    assert hm_w / nm >= 0.20, f"heat map too narrow: {hm_w / nm:.3f} cm per marker ({basis})"
    hh = zeilenhoehe_cm * nz
    # foot: colour scale and legend below the heat map
    cb_w = 3.0
    leg_x = x_hm + cb_w + 0.9
    leg_avail = BREITE_CM - rechts - leg_x
    item_w = textbreite_cm([t for t, _ in legende]) + 0.55
    ncol = max(1, int(leg_avail // item_w))
    nrow_leg = int(np.ceil(len(legende) / ncol))
    leg_h = 0.42 + 0.40 * nrow_leg
    fuss = max(1.25, leg_h) + 0.15
    oben = col_h + 0.10
    H = oben + hh + 0.15 + fuss
    fig = plt.figure(figsize=(BREITE_CM * CM, H * CM))
    ax = lambda x0, y0, w, h: fig.add_axes([x0 / BREITE_CM, y0 / H, w / BREITE_CM, h / H])
    y_hm = H - oben - hh
    # Zellzahl-Balken
    a0 = ax(x_bar, y_hm, nbar_w, hh)
    a0.barh(np.arange(nz), n, color="#8c8c8c", height=0.70)
    a0.set_xscale("log")
    a0.set_xlim(max(n) * 2.0, min(n) / 3.0)
    a0.set_ylim(nz - 0.5, -0.5)
    a0.set_yticks([])
    p_, l_ = log_ticks(min(n), max(n))
    a0.xaxis.set_major_locator(FixedLocator(p_))
    a0.xaxis.set_major_formatter(FixedFormatter(l_))
    a0.xaxis.set_minor_locator(NullLocator())
    a0.xaxis.set_minor_formatter(NullFormatter())
    a0.tick_params(axis="x", labelsize=FS, length=2, width=0.4, pad=1.5, colors=GRAU_TEXT)
    a0.set_xlabel(n_label, fontsize=FS, color=GRAU_TEXT, labelpad=2)
    for s in ("top", "right", "left"):
        a0.spines[s].set_visible(False)
    a0.spines["bottom"].set_linewidth(0.4)
    # Streifen (Linie / Cluster)
    for sx, farben in zip(strip_x, streifen):
        a_ = ax(sx, y_hm, 0.26, hh)
        for i, c in enumerate(farben):
            a_.add_patch(plt.Rectangle((0, i - 0.5), 1, 1, facecolor=c, edgecolor="white", lw=0.3))
        a_.set_xlim(0, 1)
        a_.set_ylim(nz - 0.5, -0.5)
        a_.axis("off")
    # Heatmap
    a3 = ax(x_hm, y_hm, hm_w, hh)
    im = a3.imshow(Z, aspect="auto", cmap=CMAP, vmin=vmin, vmax=vmax, interpolation="nearest")
    a3.set_xticks(range(nm))
    a3.set_xticklabels(spalten, rotation=90, fontsize=FS, ha="center", va="bottom")
    a3.xaxis.tick_top()
    a3.set_yticks(range(nz))
    a3.yaxis.tick_right()
    a3.set_yticklabels(zeilen, fontsize=FS)
    a3.tick_params(length=0, pad=2)
    for x_ in np.arange(-0.5, nm, 1):
        a3.axvline(x_, color="white", lw=0.25)
    for y_ in np.arange(-0.5, nz, 1):
        a3.axhline(y_, color="white", lw=0.25)
    for s in a3.spines.values():
        s.set_linewidth(0.5)
    # Farbskala
    cax = ax(x_hm, y_hm - 0.15 - 0.55 - 0.22, cb_w, 0.22)
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend=cb_extend)
    if cb_ticks is not None:
        cb.set_ticks(cb_ticks)
    cb.ax.tick_params(labelsize=FS, length=2, width=0.4, pad=1.5)
    cb.outline.set_linewidth(0.4)
    fig.text((x_hm + cb_w / 2) / BREITE_CM, (y_hm - 0.15 - 0.42) / H, cb_label, ha="center", va="bottom", fontsize=FS)
    # Legende Linien
    if legende:
        lg = fig.legend([plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="none") for _, c in legende], [t for t, _ in legende],
                        loc="upper left", bbox_to_anchor=(leg_x / BREITE_CM, (y_hm - 0.12) / H), ncol=ncol, fontsize=FS, frameon=False,
                        title=legende_titel, title_fontsize=FS, alignment="left", handlelength=1.0, handleheight=0.8, columnspacing=0.8,
                        handletextpad=0.4, borderaxespad=0, borderpad=0)
    fehler = pruefe_texte(fig, os.path.basename(basis), log)
    speichern(fig, basis)
    return fehler


# ---------------- point plots, all text 7 pt ----------------
NAVY, ROT, LINIE, BLAU, ORANGE, TINTE, GRAU, HELL, WEISS = "#1f2f6f", "#9b2226", "#9a9a9a", "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df", "#ffffff"


def achse(ax, grid=True):
    ax.tick_params(labelsize=FS, length=2.5, width=0.5, colors=GRAU, pad=1.5)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    for s_ in ("left", "bottom"):
        ax.spines[s_].set_color(GRAU); ax.spines[s_].set_linewidth(0.6)
    if grid:
        ax.grid(axis="y", color=HELL, linewidth=0.5); ax.set_axisbelow(True)


def gepaart(ax, a, b, markiert=None, labels=("Normal", "Adenoma"), farben=(NAVY, ROT), ylabel=None, titel=None, ms=10):
    """Paired values a (left) and b (right); markiert: bool array (triangle, dashed line); black bar = median."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.zeros(len(a), bool) if markiert is None else np.asarray(markiert, bool)
    for i in range(len(a)):
        ax.plot([0, 1], [a[i], b[i]], color=LINIE, lw=0.5, ls="--" if m[i] else "-", zorder=1)
    for x, v, c in ((0, a, farben[0]), (1, b, farben[1])):
        ax.scatter(np.full((~m).sum(), x), v[~m], s=ms, color=c, edgecolor=WEISS, lw=0.3, zorder=3)
        ax.scatter(np.full(m.sum(), x), v[m], s=ms + 2, marker="^", color=c, edgecolor=WEISS, lw=0.3, zorder=3)
        ax.plot([x - 0.22, x + 0.22], [np.median(v)] * 2, color=TINTE, lw=1.1, zorder=4)
    ax.set_xlim(-0.45, 1.45); ax.set_xticks([0, 1]); ax.set_xticklabels(labels, fontsize=FS)
    if ylabel: ax.set_ylabel(ylabel, fontsize=FS, labelpad=2)
    if titel: ax.set_title(titel, fontsize=FS, loc="left", pad=3)
    achse(ax)


def streuung(ax, x, y, follikel, s0, xlabel, ylabel=None, titel=None, logx=False, jitter=None, seed=20261124):
    """Spearman scatter plot: blue = other, orange triangle = follicle-suspect sample, black open circle = Spigelman stage 0."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    fo, so = np.asarray(follikel, bool), np.asarray(s0, bool)
    xj = x + (np.random.default_rng(seed).uniform(-jitter, jitter, len(x)) if jitter else 0)
    m = ~fo & ~so
    ax.scatter(xj[m], y[m], s=12, color=BLAU, edgecolor=WEISS, lw=0.4, zorder=3)
    ax.scatter(xj[fo], y[fo], s=16, marker="^", facecolor="none", edgecolor=ORANGE, lw=0.8, zorder=4)
    ax.scatter(xj[so], y[so], s=14, facecolor="none", edgecolor=TINTE, lw=0.8, zorder=5)
    if logx:
        ax.set_xscale("symlog", linthresh=10)
        ax.xaxis.set_major_locator(FixedLocator([0, 10, 100])); ax.xaxis.set_major_formatter(FixedFormatter(["0", "10", "100"]))
        ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(xlabel, fontsize=FS, labelpad=2)
    if ylabel: ax.set_ylabel(ylabel, fontsize=FS, labelpad=2)
    if titel: ax.set_title(titel, fontsize=FS, loc="left", pad=3)
    achse(ax)


def buchstabe(fig, x_cm, y_cm, b, H):
    fig.text(x_cm / BREITE_CM, y_cm / H, b, fontsize=9, fontweight="bold", ha="left", va="top")
