"""Benjamini-Hochberg adjustment used by all scripts."""
import numpy as np


def bh(p):
    """q values as R p.adjust(p, "BH"): missing p values stay missing and do not count as tests."""
    p = np.asarray(p, float)
    q = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    n = int(ok.sum())
    if n:
        v = p[ok]
        o = np.argsort(v)
        r = np.empty(n)
        r[o] = np.minimum.accumulate((v[o] * n / np.arange(1, n + 1))[::-1])[::-1]
        q[ok] = np.minimum(r, 1)
    return q
