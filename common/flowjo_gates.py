"""Read gates and transformations from a FlowJo workspace and evaluate them event by event.

Polygon gates are tested in the transformed (biexponential) space of the workspace; above 0.9 x maxRange the transformation is continued
as in CytoML/flowWorkspace, because hand-drawn vertices can lie above the nominal range.
"""
import flowio
import flowkit as fk
import numpy as np
import pandas as pd
from lxml import etree  # noqa: F401  (re-exported for the calling scripts)
from matplotlib.path import Path

GML = "http://www.isac-net.org/std/Gating-ML/v2.0/"
G, DT, TR = (lambda t: "{%sgating}%s" % (GML, t)), (lambda t: "{%sdatatypes}%s" % (GML, t)), (lambda t: "{%stransformations}%s" % (GML, t))


def lese(f):
    fc = flowio.FlowData(f, ignore_offset_error=True); n = int(fc.text["par"]); nm = [fc.text[f"p{i}n"] for i in range(1, n + 1)]
    return pd.DataFrame(np.reshape(np.asarray(fc.events, float), (-1, n)), columns=nm)


def trafos(s):
    T = {}
    for x in s.find("Transformations"):
        p = x.find(DT("parameter")); nm = p.get(DT("name"))
        if x.tag == TR("biex"):
            T[nm] = fk.transforms.WSPBiexTransform(negative=float(x.get(TR("neg"))), width=float(x.get(TR("width"))),
                                                   positive=float(x.get(TR("pos"))), max_value=float(x.get(TR("maxRange"))))
        else:
            T[nm] = None
    return T


def gate(p):
    g = p.find("Gate")[0]
    dims = [d.find(DT("fcs-dimension")).get(DT("name")) for d in g.findall(G("dimension"))]
    if g.tag == G("PolygonGate"):
        V = np.array([[float(c.get(DT("value"))) for c in v.findall(G("coordinate"))] for v in g.findall(G("vertex"))])
        return ("poly", dims, V)
    lim = [(float(d.get(G("min"), "-inf")), float(d.get(G("max"), "inf"))) for d in g.findall(G("dimension"))]
    return ("rect", dims, lim)


def biex_ext(tr, v):
    # gate vertices can lie above maxRange; FlowKit clips there (its lookup table ends at 0.999 max).
    # As CytoML/flowWorkspace: above 0.9 max continue with the slope at the end of the table.
    v = np.asarray(v, float); m = tr.max_value; y = tr.apply(np.clip(v, None, 0.9 * m).reshape(-1, 1)).ravel()
    a, b = tr.apply(np.array([[0.85 * m], [0.9 * m]])).ravel(); s9 = (b - a) / (0.05 * m) * 0.875 / 0.9   # slope ~ 1/x at 0.9 max
    hoch = v > 0.9 * m; x = v[hoch]
    y[hoch] = b + s9 * 0.9 * m * np.log(np.minimum(x, m) / (0.9 * m)) + np.where(x > m, s9 * 0.9 * (x - m), 0.0); return y


def drin(D, gt, T):
    art, dims, V = gt
    if art == "rect":
        m = np.ones(len(D), bool)
        for d, (lo, hi) in zip(dims, V): m &= (D[d].values >= lo) & (D[d].values < hi)
        return m
    tf = lambda d, v: (biex_ext(T[d], v) if T.get(d) is not None else np.asarray(v, float))
    P = np.column_stack([tf(dims[0], V[:, 0]), tf(dims[1], V[:, 1])])
    return Path(P).contains_points(np.column_stack([tf(dims[0], D[dims[0]].values), tf(dims[1], D[dims[1]].values)]))


def pops(s):
    R = {}
    def rek(knoten, pfad):
        sp = knoten.find("Subpopulations")
        if sp is None: return
        for p in sp.findall("Population"):
            q = pfad + "/" + p.get("name"); R[q] = gate(p); rek(p, q)
    rek(s.find("SampleNode"), ""); return R
