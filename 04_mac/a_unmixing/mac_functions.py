"""Shared constants and functions of the MAC-panel scripts."""
import os
import sys

import flowio
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "common"))
import fapcfg as cfg  # noqa: E402

DET = list(pd.read_csv(cfg.ref("MAC_SPECTRA_V3"), index_col=0, nrows=0).columns)  # detector order of the reference spectra
VERSION = "WS_F1_K1220V"  # unmixed version used for the analysis (folder name below FCS/ and FCS_ungefaerbt_B/)
MK = ["Viability", "CD45", "BDCA2", "IgM", "CD16", "CD64", "CD206", "CXCR3", "CD1c", "CD14", "HLA-DR", "CD24", "CD33", "CD138", "IgA", "CD123", "Lineage", "CD27",
      "CD163", "IgD", "CD11b", "CD39", "AR", "CD11c", "ER", "CD1a", "CD19", "VSIG4", "PD-L1", "CD68", "CD86", "CD38", "CD141"]
FLUO = ["[LD UV455 ]-A", "BUV395-A", "BUV563-A", "BUV661-A", "BUV737-A", "BV421-A", "VioBlue-A", "BV480-A", "BV510-A", "VioGreen-A", "BV570-A", "BV605-A",
        "BV650-A", "BV711-A", "BV750-A", "BV785-A", "FITC-A", "NB610-A", "PerCP-Vio700-A", "BB700-A", "RB744-A", "RB780-A", "PE-A", "PE-Dazzle594-A",
        "AF594-A", "PE-Cy5-A", "PE-Fire700-A", "PE-Cy7-A", "PE-Fire810-A", "AF647-A", "SparkNIR-685-A", "AF700-A", "APC-Vio770-A"]
K3 = ["CD19", "IgD", "IgM", "IgA", "CD27", "CD24", "CD38", "CD138", "CD64", "CD14", "CD68", "CD163", "CD206"]
rsd = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))

def lese(f, umbenennen=False):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    D = pd.DataFrame(np.reshape(np.asarray(fc.events, dtype=float), (-1, n)), columns=nm)
    return D.rename(columns=dict(zip(FLUO, MK))) if umbenennen else D

def ssc_grenze(ls):
    h, e = np.histogram(ls[(ls > 4.0) & (ls < 6.6)], bins=120); h = np.convolve(h, np.ones(7) / 7, "same"); m = (e[:-1] + e[1:]) / 2
    g = int(np.argmax(np.where((m >= 4.5) & (m <= 5.8), h, -1))); s = (m > m[g] + 0.1) & (m <= 6.2)
    return min(float(m[s][np.argmin(h[s])]), float(m[g]) + 0.3)

def bewerte(X, U, cd45_X=None, cd45_U=None):
    """X, U: stained / unstained (columns MK and FSC-A/SSC-A). CD45 gate: CD45 > 99.5th percentile of the unstained sample (all events)."""
    c45x = X["CD45"].values if cd45_X is None else cd45_X; c45u = U["CD45"].values if cd45_U is None else cd45_U
    ev = np.flatnonzero(c45x > np.quantile(c45u, 0.995))
    if len(ev) < 50: return None
    ls = np.log10(np.clip(X["SSC-A"].values[ev], 1, None)); lym = ev[ls <= ssc_grenze(ls)]
    ub = np.ones(len(U), bool)
    for c in ("FSC-A", "SSC-A"):
        a, b = np.quantile(X[c].values[ev], [.01, .99]); ub &= (U[c].values >= a) & (U[c].values <= b)
    Uu = U[ub]; q = {m: np.quantile(Uu[m].values, .995) for m in MK}; sd = {m: max(rsd(Uu[m].values), 1e-9) for m in MK}
    Xl = X.iloc[lym]
    if len(Xl) < 50: return None
    pos = {m: Xl[m].values > q[m] for m in MK}; cd19 = pos["CD19"]; igd = pos["IgD"]; t = pos["Lineage"] & ~cd19
    z = dict(n_cd45=len(ev), n_lymph=len(Xl), k1_cd19_pct=100 * cd19.mean(), k2_igd_ohne_cd19_pct=100 * (igd & ~cd19).sum() / max(igd.sum(), 1), k4_cd68_pct=100 * pos["CD68"].mean())
    for m in K3: z["k3_" + m] = float(np.median(np.arcsinh(Xl[m].values[t] / (5 * sd[m])))) if t.sum() >= 20 else np.nan
    return z


def lese_roh(f):
    """FCS file -> (channel names, float matrix)."""
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    return nm, np.reshape(np.asarray(fc.events, dtype=float), (-1, n))
