import sys
sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/research/element")
import numpy as np, shapely as sh
from math import pi, sqrt
from elem import Sheet, MU, EPS, pm
from analytic import modes
A, B, ER, FTOP = 0.060, 0.040, 4.0, 1e10
PORTS = [(0.013, 0.009, 1e-4), (0.041, 0.027, 1e-4), (0.0525, 0.0115, 1e-4)]
lam = 1 / (FTOP * sqrt(MU * EPS * ER))
exact = modes(A, B, ER, FTOP); fx = np.array([f for f, _, _ in exact])
ax = np.array([m == 0 or k == 0 for _, m, k in exact])
top = len(exact) - 1
print("mode (8,0) is", exact[top])
for n in (12, 36):
    h = lam / n
    for label, ports, rule in (("3 ports + wells rule", PORTS, True), ("3 ports, no rule", PORTS, False)):
        s = Sheet(sh.box(0, 0, A, B), h, ports, "square", rule)
        for alpha in (1.0, 0.5):
            f = np.sqrt(s.eigen(len(exact), alpha)) / (2 * pi * sqrt(MU * EPS * ER))
            err = 100 * (f / fx - 1)
            print(f"lambda/{n} {label:22s} alpha={alpha}: (8,0) {err[top]:+.4f}%  (1,0) {err[0]:+.5f}% (4,0) {err[[i for i,e in enumerate(exact) if e[1:]==(4,0)][0]]:+.4f}% max {abs(err).max():.4f}%  theory lumped axis {-100*(2*pi/n)**2/24:+.4f}%")
    # plain structured grid without boundary segmentation effects: nodes on a regular lattice incl. the boundary
    nx, ny = round(A / h), round(B / h)
    x, y = np.meshgrid(np.linspace(0, A, nx + 1), np.linspace(0, B, ny + 1))
    pts = np.column_stack((x.ravel(), y.ravel()))
    from scipy.spatial import Delaunay
    from scipy import sparse
    from scipy.sparse.linalg import eigsh
    tri = Delaunay(pts).simplices
    p = pts[tri]; u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]); tri, p, area = tri[area > 1e-14], p[area > 1e-14], area[area > 1e-14]
    e = np.roll(p, -1, axis=1) - p
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * area[:, None])
    ia, ib = np.roll(tri, -1, axis=1).ravel(), np.roll(tri, 1, axis=1).ravel()
    nn = len(pts)
    adj = sparse.coo_matrix((cot.ravel(), (ia, ib)), shape=(nn, nn)).tocsr(); adj = adj + adj.T
    k = (sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj).tocsc()
    lumped = np.bincount(tri.ravel(), np.repeat(area / 3, 3), minlength=nn)
    sc = 1 / lumped.mean()
    vals = np.sort(eigsh(k, k=len(exact) + 1, M=sparse.diags(lumped * sc).tocsc(), sigma=-1e-6, return_eigenvectors=False))[1:] * sc
    f = np.sqrt(vals) / (2 * pi * sqrt(MU * EPS * ER)); err = 100 * (f / fx - 1)
    print(f"lambda/{n} plain lattice {nx}x{ny} cells, nodes on the edges, lumped: (8,0) {err[top]:+.4f}% max {abs(err).max():.4f}%")
