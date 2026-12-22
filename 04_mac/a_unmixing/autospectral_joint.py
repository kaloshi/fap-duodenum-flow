# SPDX-License-Identifier: AGPL-3.0-or-later
# Python/numpy translation of unmix.autospectral.joint() (AF-only path, R/unmix_autospectral_joint.R) from AutoSpectral 1.8.0,
# https://github.com/DrCytometer/AutoSpectral, by Oliver Burton, Adrian Liston and Nathan Laniewski, licensed AGPL (>= 3).
# Modified 2026-10-19 by Benjamin Kraemer: the numerator of the AF abundance k uses the detector weight w instead of w^2 (argument potenz_zaehler: 1 = modified, 2 = original);
# cells are processed in blocks. Licence text: LICENSES/AGPL-3.0-or-later.txt. Copyright of the original code: the AutoSpectral authors. Other licences in this repository: README.md.
"""Autofluorescence (AF) spectrum and abundance per cell for the MAC panel; used by ME_06_ws_hybrid.py."""
import numpy as np

FLOOR = 125.0


def joint_k(S, Yall, AF, potenz_zaehler=1, wg=None):
    if wg is None:
        wg = 1.0 / np.maximum(Yall.mean(0), FLOOR)
    sq = np.sqrt(wg); Sw = S * sq
    P = np.linalg.solve(Sw @ Sw.T, Sw) * sq
    v_lib = P @ AF.T; r_lib = AF.T - S.T @ v_lib
    r_dots = ((r_lib ** 2) * wg[:, None]).sum(0); r_dots = np.maximum(r_dots, 0.01 * max(r_dots.max(), 1e-10))
    r_lib_wz = r_lib * (wg ** potenz_zaehler)[:, None]; r_dots_raw = (r_lib ** 2).sum(0)
    w_af = np.sqrt(np.abs(np.diag(P @ np.cov(AF.T) @ P.T))) + 1e-8
    N = len(Yall); U = np.empty((N, len(S))); K = np.empty(N); J = np.empty(N, int)
    G = Sw @ Sw.T
    for i0 in range(0, N, 400):
        y = Yall[i0:i0 + 400]
        init = y @ P.T; br = y - init @ S
        brs = np.maximum((br ** 2).sum(1), 1e-16); brn = np.sqrt(brs); bfl = np.maximum(np.abs(init) @ w_af, 1e-8)
        k = np.maximum(y @ r_lib_wz, 0) / r_dots
        rs = brs[:, None] - 2 * k * (br @ r_lib) + k ** 2 * r_dots_raw
        pres = np.sqrt(np.maximum(rs, 0)) / brn[:, None]
        pfl = np.einsum("nfa,f->na", np.abs(k[:, None, :] * v_lib[None, :, :] - init[:, :, None]), w_af) / bfl[:, None]
        j = np.argmin(pres * pfl, 1); kk = k[np.arange(len(y)), j]
        R = y - kk[:, None] * AF[j]
        coeff = np.linalg.solve(G, Sw @ (R * sq).T).T
        yhat = coeff @ S + (y - R)
        W = 1.0 / np.maximum(np.abs(yhat), FLOOR)
        A = np.einsum("fd,nd,gd->nfg", S, W, S); b = np.einsum("fd,nd,nd->nf", S, W, R)
        U[i0:i0 + 400] = np.linalg.solve(A, b[..., None])[..., 0]; K[i0:i0 + 400] = kk; J[i0:i0 + 400] = j + 1
    return U, K, J
