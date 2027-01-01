"""A realisation of the cluster correction dZ (candidate c4) that cannot lose positive definiteness.
    dZ = P + N,  P = positive eigen-part + eps I (series multiport, positive definite),  N = negative eigen-part - eps I
    dK = (Z + N)^-1 - Z^-1 on the land vertices, Z = the mesh's own impedance matrix of those vertices
    -> (K + E dK E^T)^-1 on the lands = Z + N exactly (Woodbury), and dK is positive semidefinite whenever Z + N is
       positive definite (N <= 0), so K only gains stiffness.
Needs Z of the land vertices on the unit Laplacian (one factorisation, one solve per land), here with the far arc as datum.
Prints: lambda_min(Z + N) (must be > 0), lambda_min(dK) / |dK| (>= -rounding), the largest error of the realised
impedance against Z + dZ, and the errors of the realised alone / loop against exact.solve in 1e-3 sq.
"""
import numpy as np
from scipy.sparse.linalg import splu

import exact
from cluster import correction
from harness import Sheet, arc, disc, laplacian, quarter

A, R = 100e-6, 20e-3
CENTRE = np.array((2.6e-3, -1.4e-3))
DIRECTION = np.array((np.cos(0.5), np.sin(0.5)))
EPS = 1e-3


def case(title, shape, c, lands, domain, pitch, order=10):
    s = Sheet(shape, pitch * A, c, lands, rule="none")
    lap = laplacian(s).tocsr()
    zc = s.points[s.pins] @ (1, 1j)
    dz, _ = correction(lap, s.points, s.pins, exact.Model(zc, s.lands, domain, np.inf, order, False), 3)
    dz = dz + exact.Model(zc, s.lands, domain, np.inf, order).z - exact.points_only(zc, s.lands, domain)
    free = ~arc(R)(s.points)
    at = np.searchsorted(np.flatnonzero(free), s.pins)
    m = len(at)
    rhs = np.zeros((free.sum(), m))
    rhs[at, np.arange(m)] = 1.0
    kff = lap[free][:, free].tocsc()
    z = splu(kff).solve(rhs)[at]
    z = 0.5 * (z + z.T)
    lam, q = np.linalg.eigh(dz)
    p = (q * np.maximum(lam, 0)) @ q.T + EPS * np.eye(m)
    n = (q * np.minimum(lam, 0)) @ q.T - EPS * np.eye(m)
    low = np.linalg.eigvalsh(z + n)[0]
    if low <= 0:
        print(f"{title:22s} h={pitch:3.0f}a lands {m:2d}  Z + N is not positive definite (lambda_min {low:+.3e}): no such stamp")
        return
    dk = np.linalg.inv(z + n) - np.linalg.inv(z)
    dk = 0.5 * (dk + dk.T)
    stiff = kff.tolil()
    stiff[np.ix_(at, at)] = stiff[np.ix_(at, at)] + dk
    new = splu(stiff.tocsc()).solve(rhs)[at] + p
    ref = exact.solve(zc, s.lands, domain, R, 16)[0] if domain == "disc" else None
    mid = m // 2
    text = ""
    if ref is not None:
        lp = lambda v: v[mid, mid] + v[mid - 1, mid - 1] - 2 * v[mid, mid - 1] if m > 1 else 0.0
        text = f" | realised alone {1e3*(new[mid, mid]-ref[mid, mid]):+6.2f} loop {1e3*(lp(new)-lp(ref)):+6.2f}; uncorrected mesh alone {1e3*(z[mid, mid]-ref[mid, mid]):+8.1f} loop {1e3*(lp(z)-lp(ref)):+8.1f}"
    print(f"{title:22s} h={pitch:3.0f}a lands {m:2d} eig(dZ) {lam[0]:+.3f}..{lam[-1]:+.3f} lambda_min(Z+N) {low:+.4f} "
          f"lambda_min(dK)/|dK| {np.linalg.eigvalsh(dk)[0]/max(abs(dk).max(), 1e-300):+.1e} |dK| max {abs(dk).max():8.1f} "
          f"|Z'+P-(Z+dZ)| {abs(new - z - dz).max():.0e}" + text)


for d in (2.5, 5):
    c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
    for pitch in (20, 5, 2):
        case(f"pair d={d}", disc(R), c, [A, A], "disc", pitch)
for pitch in (20, 5, 2):
    case("corner g=1.5", quarter(R), np.array([(1.5 * A, 1.5 * A)]), [A], "quarter", pitch, 24)
for ratio in (3.2, 4, 10):
    grid = (np.arange(5) - 2) * ratio * A
    c = CENTRE + np.array([(x, y) for y in grid for x in grid])
    for pitch in (20, 5, 2):
        case(f"array 5x5 p/a={ratio}", disc(R), c, np.full(25, A), "disc", pitch, 8)
