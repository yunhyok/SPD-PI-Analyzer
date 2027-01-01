"""Experiment D: does the blended mass keep its benefit on meshes that are not a lattice?

60 x 40 mm plate, er 4, 40 cavity modes below 10 GHz (exact frequencies known), pitch lambda(10 GHz)/N.
Meshes
  square      pi_analyzer.mesh.triangulate, no contact (the repository start mesh)
  hex         the same with the equilateral lattice (research switch)
  jitter      square lattice, every interior point moved by up to +-0.3 pitch, Delaunay
  graded      repository mesh with 3 contacts and refinement seeds around them: rings of radius
              pitch * 2**-k (k = 1..5) with 8 points each, as local refinement near contacts leaves them
  adaptive    the start mesh plus midpoints of all edges inside three discs of radius 6 pitches
              (a patch of halved pitch next to unrefined cells, as marked refinement leaves it)
Masses: lumped part alpha = 1 (repository), 0.625, 0.5, 0 (consistent).
Printed: largest |relative error| of the 40 resonance frequencies in percent, and the mean error.

usage: expD.py [N ...]
"""
import sys
from math import pi, sqrt

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial import Delaunay

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
from analytic import EPS, MU, modes  # noqa: E402
from elem import pm  # noqa: E402

A, B, ER, FTOP = 0.060, 0.040, 4.0, 1e10
PORTS = np.array([(0.013, 0.009), (0.041, 0.027), (0.0525, 0.0115)])
LAM = 1 / (FTOP * sqrt(MU * EPS * ER))
EXACT = modes(A, B, ER, FTOP)
FX = np.array([f for f, _, _ in EXACT])
import os  # noqa: E402

ALPHAS = tuple(float(x) for x in os.environ.get("ALPHAS", "1,0.625,0.5,0").split(","))


def spectrum(points, faces):
    p = points[faces]
    u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    faces, p, area = faces[area > 1e-16], p[area > 1e-16], area[area > 1e-16]
    assert abs(area.sum() - A * B) < 1e-9 * A * B, area.sum()
    e = np.roll(p, -1, axis=1) - p
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * area[:, None])
    ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    n = len(points)
    adj = sparse.coo_matrix((cot.ravel(), (ia, ib)), shape=(n, n)).tocsr()
    adj = adj + adj.T
    k = (sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj).tocsc()
    lumped = np.bincount(faces.ravel(), np.repeat(area / 3, 3), minlength=n)
    off = sparse.coo_matrix((np.repeat(area / 12, 3), (ia, ib)), shape=(n, n)).tocsr()
    off = off + off.T
    scale = 1 / lumped.mean()
    out = []
    for alpha in ALPHAS:
        o = (1 - alpha) * off
        m = (sparse.diags(lumped - np.asarray(o.sum(axis=1)).ravel()) + o) * scale
        values = np.sort(eigsh(k, k=len(FX) + 1, M=m.tocsc(), sigma=-1e-6, return_eigenvectors=False))[1:] * scale
        err = 100 * (np.sqrt(values) / (2 * pi * sqrt(MU * EPS * ER)) / FX - 1)
        out.append((abs(err).max(), err.mean()))
    edges = np.linalg.norm(e, axis=2)
    quality = 4 * sqrt(3) * area / (edges**2).sum(axis=1)
    return n, len(faces), out, edges.min() / edges.max(), quality.min()


def meshes(n, rng):
    h = LAM / n
    box = sh.box(0, 0, A, B)
    none = np.empty((0, 2))
    points, faces, _, _ = pm.triangulate(box, h, none)
    yield "square (repository)", points, faces
    pm.LATTICE = "hex"
    try:
        hp, hf, _, _ = pm.triangulate(box, 1.0746 * h, none)
    finally:
        pm.LATTICE = "square"
    yield "hex, same node density", hp, hf
    inner = (points[:, 0] > 1e-9) & (points[:, 0] < A - 1e-9) & (points[:, 1] > 1e-9) & (points[:, 1] < B - 1e-9)
    moved = points.copy()
    moved[inner] += rng.uniform(-0.3 * h, 0.3 * h, (inner.sum(), 2))
    yield "jitter +-0.3 pitch", moved, Delaunay(moved).simplices
    t = np.arange(8) * pi / 4
    seeds = np.vstack([c + h * 2.0**-k * np.column_stack((np.cos(t + k), np.sin(t + k))) for c in PORTS for k in range(1, 6)])
    gp, gf, _, _ = pm.triangulate(box, h, PORTS, seeds, np.full(len(PORTS), 1.25e-4))
    yield "graded rings at 3 contacts", gp, gf
    # Midpoints of every edge that lies inside a disc around a contact.
    edges = np.unique(np.sort(np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1), axis=0)
    mid = points[edges].mean(axis=1)
    near = (np.linalg.norm(mid[:, None] - PORTS[None], axis=2) < 6 * h).any(axis=1)
    ap, af, _, _ = pm.triangulate(box, h, none, mid[near], None)
    yield "patches of halved pitch", ap, af


def main(ns):
    rng = np.random.default_rng(7)
    print(__doc__)
    print(f"{'N':>3s} {'mesh':28s} {'nodes':>6s} {'cells':>6s} {'edge min/max':>12s} {'worst quality':>13s} | "
          + " | ".join(f"alpha {a:<5g} max, mean" for a in ALPHAS))
    for n in ns:
        for label, points, faces in meshes(n, rng):
            nodes, cells, out, ratio, quality = spectrum(points, faces)
            print(f"{n:3d} {label:28s} {nodes:6d} {cells:6d} {ratio:12.3f} {quality:13.3f} | "
                  + " | ".join(f"{m:8.4f} {a:+8.4f}   " for m, a in out), flush=True)


if __name__ == "__main__":
    main([int(x) for x in sys.argv[1:]] or [36, 20, 12])
