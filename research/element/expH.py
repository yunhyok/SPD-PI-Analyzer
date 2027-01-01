"""Experiment H: a blended mass that keeps the sparsity pattern of the stiffness and stays positive definite.

The plain blend puts -(1 - alpha) * area / 12 on all three edges of a triangle. On the repository lattice
the long edge of a right triangle carries no stiffness, so the blend adds matrix entries there (5 -> 7 per
row) and that is its whole cost. Here the same total, 3 * (1 - alpha) * area / 12, is shared between the
edges of a triangle in proportion to their cotangent weights (negative ones count as zero):

    M_T = area * I / 3 - (1 - alpha) * (area / 12) * sum_e w_e G_e,   w_e = 3 max(cot_e, 0) / sum max(cot, 0)

Equilateral triangle: w = 1, 1, 1, the plain blend. Right isosceles triangle: w = 0, 1.5, 1.5, nothing on
the long edge. sum_e w_e G_e has eigenvalues of at most 2 * 3 = 6, so M_T is positive semidefinite for
every triangle when alpha >= 1/3, and the assembled matrix is positive definite.
On the right-triangle lattice its correction of the frequency is +(1 - alpha) (kh)^2 / 16, isotropic.

Part 1 (expH.py 1 [N ...]): the meshes of expD.py; largest and mean error of 40 resonances [%], the smallest
        eigenvalue of D^-1/2 M D^-1/2, entries of K + g^2 M, time of one factorisation and solve (best of 5).
Part 2 (expH.py 2 N LOSS ALPHA): |Z| error against the analytic series on the 60 x 40 mm plate with the
        repository contact rule, as expA.py.
"""
import sys
import time
from math import pi, sqrt

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
from analytic import impedance, sheet_admittances  # noqa: E402
from elem import Sheet, stats  # noqa: E402

import expD  # noqa: E402
from expD import A, B, EPS, ER, FX, LAM, MU  # noqa: E402

PORTS = [(0.013, 0.009, 1e-4), (0.041, 0.027, 1e-4), (0.0525, 0.0115, 1e-4)]
LOSS = {"fr4": (0.02, 1e-4), "low": (0.002, 2e-4)}


def pattern_mass(points, faces, areas, alpha):
    """Lumped mass minus the coupling shared by cotangent weight; returns it and the lumped diagonal."""
    n = len(points)
    corners = points[faces]
    e = np.roll(corners, -1, axis=1) - corners
    w = np.maximum(-(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None]), 0.0)
    w[w < 1e-9 * w.max(axis=1, keepdims=True)] = 0.0  # a right angle: exactly no entry
    w *= 3 / w.sum(axis=1, keepdims=True)
    ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    off = sparse.coo_matrix((((1 - alpha) * areas[:, None] / 12 * w).ravel(), (ia, ib)), shape=(n, n)).tocsr()
    off = off + off.T
    off.eliminate_zeros()
    lumped = np.bincount(faces.ravel(), np.repeat(areas / 3, 3), minlength=n)
    return (sparse.diags(lumped - np.asarray(off.sum(axis=1)).ravel()) + off).tocsc(), lumped


def part1(ns, alphas=(0.5, 0.45, 0.433, 0.4, 0.35)):
    ys, yc = sheet_admittances(np.array([7.3e9]), 18e-6, 5.8e7, 1e-4, ER, 0.02)
    g2 = yc[0] / ys[0]
    print(__doc__)
    print(f"{'N':>3s} {'mesh':28s} {'mass':15s} {'max err %':>9s} {'mean err %':>10s} {'min eig of M/D':>14s} {'entries':>8s} {'factor+solve ms':>15s}")
    for n in ns:
        rng = np.random.default_rng(7)
        for label, points, faces in expD.meshes(n, rng):
            p = points[faces]
            areas = 0.5 * abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 1, 1] - p[:, 0, 1]) * (p[:, 2, 0] - p[:, 0, 0]))
            faces, areas = faces[areas > 1e-16], areas[areas > 1e-16]
            e = np.roll(points[faces], -1, axis=1) - points[faces]
            cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
            ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
            count = len(points)

            def laplacian(weights):
                adj = sparse.coo_matrix((weights, (ia, ib)), shape=(count, count)).tocsr()
                adj = adj + adj.T
                out = (sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj).tocsr()
                out.eliminate_zeros()
                return out

            k = laplacian(cot.ravel())
            lumped = np.bincount(faces.ravel(), np.repeat(areas / 3, 3), minlength=count)
            masses = {"lumped": sparse.diags(lumped).tocsr(), "blend 0.55": (sparse.diags(lumped) - 0.45 * laplacian(np.repeat(areas / 12, 3))).tocsr()}
            for a in alphas:
                masses[f"pattern {a:g}"] = pattern_mass(points, faces, areas, a)[0].tocsr()
            scale = 1 / lumped.mean()
            inv = sparse.diags(1 / np.sqrt(lumped))
            for name, m in masses.items():
                low = eigsh((inv @ m @ inv).tocsc(), k=1, which="SA", return_eigenvectors=False, tol=1e-6)[0] if name != "lumped" else 1.0
                values = np.sort(eigsh(k.tocsc(), k=len(FX) + 1, M=(m * scale).tocsc(), sigma=-1e-6, return_eigenvectors=False))[1:] * scale
                err = 100 * (np.sqrt(values) / (2 * pi * sqrt(MU * EPS * ER)) / FX - 1)
                system = (k + g2 * m).tocsc()
                rhs = np.ones(count, complex)
                best = 1e9
                for _ in range(5):
                    began = time.perf_counter()
                    splu(system).solve(rhs)
                    best = min(best, time.perf_counter() - began)
                print(f"{n:3d} {label:28s} {name:15s} {abs(err).max():9.4f} {err.mean():+10.4f} {low:14.4f} {system.nnz:8d} {1e3 * best:15.1f}", flush=True)


def part2(n, loss, alpha):
    n, alpha = int(n), float(alpha)
    tand, d = LOSS[loss]
    sheet = Sheet(sh.box(0, 0, A, B), LAM / n, PORTS)
    m, lumped = pattern_mass(sheet.points, sheet.faces, sheet.areas, alpha)
    assert np.allclose(lumped, sheet.lumped)
    hz = np.r_[np.geomspace(1e8, 1e10, 201), np.linspace(1e9, 1e10, 301)]
    ys, yc = sheet_admittances(hz, 18e-6, 5.8e7, d, ER, tand)
    ref = impedance(hz, A, B, PORTS, ys, yc)
    rhs = np.zeros((sheet.n, 3), complex)
    rhs[sheet.pins, np.arange(3)] = 1.0
    z = np.empty((len(hz), 3, 3), complex)
    began = time.time()
    for f, (s, c) in enumerate(zip(ys, yc)):
        z[f] = (splu((sheet.k + (c / s) * m).tocsc()).solve(rhs)[sheet.pins] + np.diag(sheet.squares)) / s
    seconds = time.time() - began
    recip = np.max(abs(z - z.transpose(0, 2, 1))) / np.max(abs(z))
    passive = min(np.linalg.eigvalsh((zz + zz.conj().T) / 2).min() for zz in z)
    lin = np.arange(201, 502)
    out = []
    for idx in (lin, 201 + np.flatnonzero(hz[lin] >= 5e9)):
        for pairs in ([(0, 0), (1, 1), (2, 2)], [(1, 0), (2, 0), (2, 1)]):
            s = np.array([stats(z[idx], ref[idx], i, j) for i, j in pairs])
            out.append(f"{np.median(s[:, 0]):.2f} / {s[:, 1].max():.2f} / {s[:, 2].max():.2f}")
    print(f"pattern {alpha:g} lambda/{n} {loss}: {sheet.n} nodes, entries {(sheet.k + m).nnz}; 1-10 GHz self {out[0]} ; transfer {out[1]} | "
          f"5-10 GHz self {out[2]} ; transfer {out[3]} | reciprocity {recip:.1e}, smallest eigenvalue of Re Z {passive:.3e} ohm, {seconds:.0f} s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "1":
        part1([int(x) for x in sys.argv[2:]] or [36, 12])
    else:
        part2(*sys.argv[2:5])
