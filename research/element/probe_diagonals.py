"""Plain 48x32 (lambda/12) and 144x96 (lambda/36) lattices on 60x40 mm: one diagonal direction versus the mixed
diagonals that scipy Delaunay returns, and a random choice. Relative error of cavity resonances in percent."""
import sys
sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/research/element")
import numpy as np
from math import pi, sqrt
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial import Delaunay
from analytic import modes, MU, EPS
A, B, ER, FTOP = 0.060, 0.040, 4.0, 1e10
exact = modes(A, B, ER, FTOP); fx = np.array([f for f, _, _ in exact])
ax = np.array([m == 0 or k == 0 for _, m, k in exact])

def run(pts, tri, label):
    p = pts[tri]; u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    e = np.roll(p, -1, axis=1) - p
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * area[:, None])
    ia, ib = np.roll(tri, -1, axis=1).ravel(), np.roll(tri, 1, axis=1).ravel()
    n = len(pts)
    adj = sparse.coo_matrix((cot.ravel(), (ia, ib)), shape=(n, n)).tocsr(); adj = adj + adj.T
    k = (sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj).tocsc()
    lumped = np.bincount(tri.ravel(), np.repeat(area / 3, 3), minlength=n)
    off = sparse.coo_matrix((np.repeat(area / 12, 3), (ia, ib)), shape=(n, n)).tocsr(); off = off + off.T
    sc = 1 / lumped.mean()
    out = []
    for alpha in (1.0, 0.0, 0.5, 0.625):
        o = (1 - alpha) * off
        m = (sparse.diags(lumped - np.asarray(o.sum(axis=1)).ravel()) + o) * sc
        vals = np.sort(eigsh(k, k=len(exact) + 1, M=m.tocsc(), sigma=-1e-6, return_eigenvectors=False))[1:] * sc
        err = 100 * (np.sqrt(vals) / (2 * pi * sqrt(MU * EPS * ER)) / fx - 1)
        out.append(f"a={alpha}: top axis mode {err[-1]:+.4f} axis max {abs(err[ax]).max():.4f} other max {abs(err[~ax]).max():.4f}")
    print(f"{label:34s} lumped mass spread {lumped.min() / lumped.mean():.2f}..{lumped.max() / lumped.mean():.2f} | " + " | ".join(out))

rng = np.random.default_rng(1)
for nx, ny in ((48, 32), (144, 96)):
    x, y = np.meshgrid(np.linspace(0, A, nx + 1), np.linspace(0, B, ny + 1))
    pts = np.column_stack((x.ravel(), y.ravel()))
    idx = np.arange((nx + 1) * (ny + 1)).reshape(ny + 1, nx + 1)
    a, b, c, d = idx[:-1, :-1].ravel(), idx[:-1, 1:].ravel(), idx[1:, 1:].ravel(), idx[1:, :-1].ravel()
    one = np.vstack((np.column_stack((a, b, c)), np.column_stack((a, c, d))))
    flip = rng.random(len(a)) < 0.5
    rnd = np.vstack((np.column_stack((a, b, c))[~flip], np.column_stack((a, c, d))[~flip],
                     np.column_stack((a, b, d))[flip], np.column_stack((b, c, d))[flip]))
    alt = (np.add.outer(np.arange(ny), np.arange(nx)) % 2 == 0).ravel()
    jack = np.vstack((np.column_stack((a, b, c))[~alt], np.column_stack((a, c, d))[~alt],
                      np.column_stack((a, b, d))[alt], np.column_stack((b, c, d))[alt]))
    dl = Delaunay(pts).simplices
    print(f"--- {nx} x {ny} cells, lambda(10 GHz)/{15e-3 / (A / nx):.1f}; theory 5-point + uniform lumped mass, axis: {-100 * (1 - np.sin(pi * 8 / nx / 2) / (pi * 8 / nx / 2)):+.4f} %")
    run(pts, one, "all diagonals '/'")
    run(pts, jack, "alternating diagonals (criss-cross)")
    run(pts, rnd, "random diagonals")
    run(pts, dl, "scipy Delaunay (repository)")
