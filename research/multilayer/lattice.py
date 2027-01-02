"""Closed-form modes of the reference lattice (the grid of exact25d.py, one rectangular outline).

The 5-point Neumann lattice of exact25d (cell-assembled stiffness K, lumped mass M) has the cosine
modes as exact eigenvectors:  K v = lam M v,  v_mn(i, j) = cos(pi m i / NX) cos(pi n j / NY),
lam_mn = (2 - 2 cos(pi m / NX)) / h^2 + (2 - 2 cos(pi n / NY)) / h^2.  So every scalar cavity
(K / Zs + j w C' M) on this lattice is inverted by a sum over the (NX+1)(NY+1) modes, and the
static Green function K^+ (zero-mean gauge) as well.  Used by t08 and t09 to predict, without any
of the package code, what each formulation must give.
"""
from __future__ import annotations

import numpy as np

from cases import H, NX, NY

AREA = NX * H * NY * H
_m, _n = np.arange(NX + 1), np.arange(NY + 1)
LAM = ((2 - 2 * np.cos(np.pi * _m / NX))[:, None] + (2 - 2 * np.cos(np.pi * _n / NY))[None, :]).ravel() / H**2


def phi(points):
    """M-normalised modal values (npoints, nmodes) at lattice points given in metres."""
    i = np.array([round(x / H) for x, _ in points])
    j = np.array([round(y / H) for _, y in points])
    assert np.allclose(i * H, [x for x, _ in points]) and np.allclose(j * H, [y for _, y in points])
    fx = np.cos(np.pi * np.outer(i, _m) / NX) / np.sqrt(np.where((_m == 0) | (_m == NX), NX, NX / 2) * H)
    fy = np.cos(np.pi * np.outer(j, _n) / NY) / np.sqrt(np.where((_n == 0) | (_n == NY), NY, NY / 2) * H)
    return (fx[:, :, None] * fy[:, None, :]).reshape(len(points), -1)


def cavity(f, zs, cap):
    """Impedance matrix (nf, np, np) of the cavity -div(grad u / zs) + j w cap u = source, f = phi(points)."""
    w_cap_zs = np.asarray(cap * zs)  # already multiplied by j w by the caller
    out = np.empty((len(zs), len(f), len(f)), complex)
    for k in range(len(zs)):
        out[k] = zs[k] * (f / (LAM + w_cap_zs[k])) @ f.T
    return out


def static(f, keep=None):
    """K^+ between the points (zero-mean gauge): sum over the modes but the constant one.

    keep: boolean mask over the modes; only those are summed (the constant one is always left out).
    """
    pick = LAM > 0 if keep is None else keep & (LAM > 0)
    return (f[:, pick] / LAM[pick]) @ f[:, pick].T


def lowest(count):
    """Mask of the `count` lowest non-constant modes (what fields._modes keeps besides the constant)."""
    order = np.argsort(LAM, kind="stable")
    mask = np.zeros(len(LAM), bool)
    mask[order[1 : count + 1]] = True
    return mask
