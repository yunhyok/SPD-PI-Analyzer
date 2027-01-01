"""Candidate c4 as a stiffness stamp: does K + K_L B K_L^T (cluster.stamp) give Z + dZ, and does it stay positive definite?
Prints: largest difference between (K')^-1 on the lands + series squares and Z + dZ, the smallest eigenvalue of B,
the smallest eigenvalue of the grounded K' relative to that of K, the added non-zeros, the series squares range.
"""
import numpy as np
from scipy.sparse.linalg import eigsh, splu

import exact
from cluster import correction, stamp
from harness import Sheet, arc, disc, laplacian, quarter

A, R = 100e-6, 20e-3
CENTRE = np.array((2.6e-3, -1.4e-3))
DIRECTION = np.array((np.cos(0.5), np.sin(0.5)))


def case(title, shape, c, lands, domain, pitch, order=10):
    s = Sheet(shape, pitch * A, c, lands, rule="none")
    lap = laplacian(s)
    z = s.points[s.pins] @ (1, 1j)
    dz, _ = correction(lap, s.points, s.pins, exact.Model(z, s.lands, domain, np.inf, order, False), 3)
    dz = dz + exact.Model(z, s.lands, domain, np.inf, order).z - exact.points_only(z, s.lands, domain)
    free = ~arc(R)(s.points)
    rhs = np.zeros((free.sum(), len(s.pins)))
    at = np.searchsorted(np.flatnonzero(free), s.pins)
    rhs[at, np.arange(len(s.pins))] = 1.0
    plain = splu(lap[free][:, free].tocsc()).solve(rhs)[at]
    out = []
    for split in ("series", "multiport"):
        series, stamped, low = stamp(lap, s.pins, dz, split)
        new = splu(stamped[free][:, free].tocsc()).solve(rhs)[at] + (np.diag(series) if series.ndim == 1 else series)
        definite = "?"
        if free.sum() <= 6000:
            try:
                np.linalg.cholesky(stamped[free][:, free].toarray())
                definite = "yes"
            except np.linalg.LinAlgError:
                definite = "NO"
        part = np.linalg.eigvalsh(series)[0] if series.ndim == 2 else series.min()
        out.append(f"{split}: |Z'-(Z+dZ)| {abs(new - plain - dz).max():.0e} min eig B {low:+.1e} K' definite {definite} series part >= {part:+.3f} nnz +{stamped.nnz - lap.nnz}")
    print(f"{title:22s} h={pitch:3.0f}a lands {len(s.pins):2d} vertices {s.vertices:5d} dZ diag {dz.diagonal().min():+.3f}..{dz.diagonal().max():+.3f} off {abs(dz - np.diag(dz.diagonal())).max():.3f} | " + " | ".join(out))


for d in (2.5, 5):
    c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
    for pitch in (20, 5, 2):
        case(f"pair d={d}", disc(R), c, [A, A], "disc", pitch)
for pitch in (20, 5, 2):
    case("corner g=1.5", quarter(R), np.array([(1.5 * A, 1.5 * A)]), [A], "quarter", pitch, 24)
for ratio in (4, 10):
    grid = (np.arange(5) - 2) * ratio * A
    c = CENTRE + np.array([(x, y) for y in grid for x in grid])
    for pitch in (20, 5):
        case(f"array 5x5 p/a={ratio}", disc(R), c, np.full(25, A), "disc", pitch, 8)
