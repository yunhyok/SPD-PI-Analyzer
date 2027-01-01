"""Experiment G: mass-lumped quadratic triangle (seven nodes: P2 plus the cubic bubble, mass by the
quadrature at its nodes with weights 1/40, 1/15, 9/40 on the reference triangle, as read in
refs/ngsolve_h1lumping.cpp lines 300-306) against the ordinary P2 element with its consistent mass.

Resonance frequencies of the 60 x 40 mm cavity of experiment A, 40 modes below 10 GHz, on the meshes
of expD.py at twice the P1 pitch (P2 pitch = 2 lambda / N, about the unknowns of P1 at lambda / N).
In the frequency domain a diagonal mass saves nothing in the factorisation (the pattern is that of
the stiffness), so only the accuracy per unknown matters. The bubble of a triangle couples to that
triangle alone and can be eliminated at each frequency, which leaves the unknowns of P2.
scikit-fem's basis of this space is not the nodal one, so its matrix is not diagonal here; the
eigenvalues do not depend on the basis.

usage: expG.py
"""
import sys
from math import pi, sqrt

import numpy as np
from scipy.sparse.linalg import eigsh

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/literature/dl/x_skfem")
from skfem import Basis, ElementTriCCR, ElementTriP2, MeshTri  # noqa: E402
from skfem.models.poisson import laplace, mass  # noqa: E402

from scipy.spatial import Delaunay  # noqa: E402

import expD  # noqa: E402
from expD import A, B, EPS, ER, FX, LAM, MU  # noqa: E402

NODES = np.array([[0, 1, 0, 0.5, 0.5, 0, 1 / 3], [0, 0, 1, 0, 0.5, 0.5, 1 / 3]])
WEIGHTS = np.array([1 / 40] * 3 + [1 / 15] * 3 + [9 / 40])
assert abs(WEIGHTS.sum() - 0.5) < 1e-15


def errors(k, m):
    scale = k.shape[0] / m.sum()
    values = eigsh(k.tocsc(), k=len(FX) + 1, M=(m * scale).tocsc(), sigma=-1e-6, which="LM", return_eigenvectors=False)
    found = np.sqrt(np.sort(values)[1:] * scale) / (2 * pi * sqrt(MU * EPS * ER))
    return 100 * (found / FX - 1)


print(__doc__)
print(f"{'N':>3s} {'mesh':28s} | {'P2 unknowns':>11s} {'consistent: max (mean)':>24s} | {'7-node unknowns':>15s} {'lumped: max (mean)':>22s} | ratio")
for n in (36, 20, 12, 8):
    rng = np.random.default_rng(7)
    for label, points, faces in expD.meshes(n / 2, rng):
        if label.startswith("jitter"):
            # expD moves every interior point; at pitch lambda/10 and lambda/4 the lattice has points closer
            # to the edge than the jitter, which left the plate (out/probe_jitter.txt). Keep those fixed here.
            h = 2 * LAM / n
            points = next(m for m in expD.meshes(n / 2, np.random.default_rng(7)))[1].copy()
            edge = np.minimum.reduce([points[:, 0], A - points[:, 0], points[:, 1], B - points[:, 1]])
            free = edge > 0.31 * h
            points[free] += np.random.default_rng(7).uniform(-0.3 * h, 0.3 * h, (free.sum(), 2))
            faces = Delaunay(points).simplices
            assert points[:, 0].min() > -1e-12 and points[:, 0].max() < A + 1e-12 and points[:, 1].min() > -1e-12 and points[:, 1].max() < B + 1e-12
        mesh = MeshTri(points.T.copy(), np.ascontiguousarray(faces.T))
        p2 = Basis(mesh, ElementTriP2())
        e2 = errors(laplace.assemble(p2), mass.assemble(p2))
        k = laplace.assemble(Basis(mesh, ElementTriCCR()))
        m = mass.assemble(Basis(mesh, ElementTriCCR(), quadrature=(NODES, WEIGHTS)))
        e7 = errors(k, m)
        print(f"{n:3d} {label:28s} | {p2.N:11d} {abs(e2).max():12.5f} ({e2.mean():+9.5f}) | {k.shape[0]:15d} {abs(e7).max():10.5f} ({e7.mean():+9.5f}) | "
              f"{abs(e2).max() / abs(e7).max():5.1f}", flush=True)
