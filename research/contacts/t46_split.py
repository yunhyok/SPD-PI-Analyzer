"""Can the cluster correction dZ (candidate c4) be realised without losing positive definiteness?
t45 split dZ by diagonal dominance and lost definiteness for dense arrays. Here the split is by eigenvalue:
    dZ = P + v I,  v = min(0, lambda_min(dZ) - 1e-3)  ->  P is positive definite: a passive series multiport between
    the contact nodes and the land vertices (stamp P^-1 on the 2m terminals, positive semidefinite);
    v I <= 0 goes into the stiffness as K' = K + K_L B K_L^T, B = |v| (I - |v| K_LL)^-1, which is positive definite
    exactly when rho = |v| lambda_max(K_LL) < 1 (wells() caps the same quantity of one land at 0.9).
Prints lambda_min(dZ), v, rho, lambda_min(P), and a Cholesky test of the grounded K' (dense, up to 6000 unknowns).
"""
import numpy as np

import exact
from cluster import correction
from harness import Sheet, arc, disc, laplacian, quarter
from scipy import sparse

A, R = 100e-6, 20e-3
CENTRE = np.array((2.6e-3, -1.4e-3))
DIRECTION = np.array((np.cos(0.5), np.sin(0.5)))


def case(title, shape, c, lands, domain, pitch, order=10):
    s = Sheet(shape, pitch * A, c, lands, rule="none")
    lap = laplacian(s).tocsr()
    z = s.points[s.pins] @ (1, 1j)
    dz, _ = correction(lap, s.points, s.pins, exact.Model(z, s.lands, domain, np.inf, order, False), 3)
    dz = dz + exact.Model(z, s.lands, domain, np.inf, order).z - exact.points_only(z, s.lands, domain)
    low = np.linalg.eigvalsh(dz)[0]
    v = min(0.0, low - 1e-3)
    p = dz - v * np.eye(len(dz))
    kll = lap[s.pins][:, s.pins].toarray()
    rho = -v * np.linalg.eigvalsh(kll)[-1]
    definite = "-"
    free = ~arc(R)(s.points)
    if v < 0 and rho < 1 and free.sum() <= 6000:
        m = len(s.pins)
        b = -v * np.linalg.inv(np.eye(m) + v * kll)
        kl = lap[:, s.pins].toarray()
        rows = np.flatnonzero(abs(kl).sum(axis=1) > 0)
        block = kl[rows] @ b @ kl[rows].T
        extra = sparse.csr_matrix((block.ravel(), (np.repeat(rows, len(rows)), np.tile(rows, len(rows)))), shape=lap.shape)
        try:
            np.linalg.cholesky((lap + extra)[free][:, free].toarray())
            definite = "yes"
        except np.linalg.LinAlgError:
            definite = "NO"
    print(f"{title:22s} h={pitch:3.0f}a lands {len(s.pins):2d} lambda_min(dZ) {low:+.3f} v {v:+.3f} rho {rho:5.2f} "
          f"{'ok' if rho < 0.9 else 'OVER 0.9' if rho < 1 else 'NOT DEFINITE'}  lambda_min(P) {np.linalg.eigvalsh(p)[0]:+.4f}  Cholesky of K' {definite}")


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
