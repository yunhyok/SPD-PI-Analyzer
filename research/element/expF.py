"""Experiment F: a mass correction that keeps the sparsity pattern of the stiffness.

M_kp = M_lumped - sum over triangles (area_T / 8) * K_T   (K_T = cotangent element stiffness, dimensionless)
On the right-triangle lattice this equals the 5/8 blend for plane waves (error +-(kh)^2/96) but adds no
matrix entries, because the diagonal edges carry no stiffness. Question: is it safe on other meshes?
Printed per mesh and mass: largest and mean relative error of the 40 resonance frequencies [%], the smallest
eigenvalue of D^-1/2 M D^-1/2 (D = lumped mass; > 0 means the mass matrix is positive definite), the
number of matrix entries of K + g^2 M, and the time of one complex factorisation plus solve (best of 3).

usage: expF.py [N ...]
"""
import sys
import time
from math import pi, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
from analytic import EPS, MU, sheet_admittances  # noqa: E402
from expD import A, B, ER, FX, meshes  # noqa: E402


def matrices(points, faces):
    p = points[faces]
    u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    faces, p, area = faces[area > 1e-16], p[area > 1e-16], area[area > 1e-16]
    e = np.roll(p, -1, axis=1) - p
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * area[:, None])
    ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    n = len(points)

    def laplacian(weights):
        adj = sparse.coo_matrix((weights, (ia, ib)), shape=(n, n)).tocsr()
        adj = adj + adj.T
        out = (sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj).tocsr()
        out.eliminate_zeros()
        return out

    k = laplacian(cot.ravel())
    lumped = np.bincount(faces.ravel(), np.repeat(area / 3, 3), minlength=n)
    graph = laplacian(np.repeat(area / 12, 3))            # consistent = lumped - graph
    weighted = laplacian((cot * area[:, None] / 8).ravel())  # sum of (area/8) * K_T
    masses = {"lumped": sparse.diags(lumped).tocsr(), "blend 0.5": sparse.diags(lumped) - 0.5 * graph,
              "blend 0.55": sparse.diags(lumped) - 0.45 * graph, "blend 0.625": sparse.diags(lumped) - 0.375 * graph,
              "K-proportional": sparse.diags(lumped) - weighted}
    return k, lumped, masses


def main(ns):
    rng = np.random.default_rng(7)
    ys, yc = sheet_admittances(np.array([7.3e9]), 18e-6, 5.8e7, 1e-4, ER, 0.02)
    g2 = yc[0] / ys[0]
    print(__doc__)
    print(f"{'N':>3s} {'mesh':28s} {'mass':15s} {'max err %':>9s} {'mean err %':>10s} {'min eig of M/D':>14s} {'entries':>8s} {'factor+solve ms':>15s}")
    for n in ns:
        for label, points, faces in meshes(n, rng):
            k, lumped, masses = matrices(points, faces)
            scale = 1 / lumped.mean()
            inv = sparse.diags(1 / np.sqrt(lumped))
            for name, m in masses.items():
                low = eigsh((inv @ m @ inv).tocsc(), k=1, which="SA", return_eigenvectors=False, tol=1e-6)[0] if name != "lumped" else 1.0
                if low > 1e-6:
                    values = np.sort(eigsh(k.tocsc(), k=len(FX) + 1, M=(m * scale).tocsc(), sigma=-1e-6, return_eigenvectors=False))[1:] * scale
                    err = 100 * (np.sqrt(values) / (2 * pi * sqrt(MU * EPS * ER)) / FX - 1)
                    shown = f"{abs(err).max():9.4f} {err.mean():+10.4f}"
                else:
                    shown = f"{'mass not positive definite':>20s}"
                a = (k + g2 * m).tocsc()
                a.eliminate_zeros()
                rhs = np.zeros(len(lumped), complex)
                rhs[0] = 1
                best = 1e9
                for _ in range(3):
                    began = time.perf_counter()
                    splu(a).solve(rhs)
                    best = min(best, time.perf_counter() - began)
                print(f"{n:3d} {label:28s} {name:15s} {shown} {low:14.4f} {a.nnz:8d} {best * 1e3:15.1f}", flush=True)


if __name__ == "__main__":
    main([int(x) for x in sys.argv[1:]] or [36, 12])
