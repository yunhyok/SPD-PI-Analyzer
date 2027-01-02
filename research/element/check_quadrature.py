"""Check: on a P1 triangle every vertex-symmetric quadrature rule gives a blend of lumped and consistent mass.

Three points with barycentric coordinates (t, (1-t)/2, (1-t)/2) and its permutations, weight area/3 each.
Element mass / area = a*I + b*(J - I) with 3a + 6b = 1; lumped part alpha = 1 - 12 b.
"""
import numpy as np

lumped = np.eye(3) / 3
consistent = (np.ones((3, 3)) + np.eye(3)) / 12
for t in (1.0, 2 / 3, (2 + np.sqrt(10)) / 6, (2 + np.sqrt(11.5)) / 6, 1 / 3):
    pts = np.array([np.roll([t, (1 - t) / 2, (1 - t) / 2], k) for k in range(3)])
    m = sum(np.outer(p, p) for p in pts) / 3
    alpha = 1 - 12 * m[0, 1]
    blend = alpha * lumped + (1 - alpha) * consistent
    print(f"t = {t:.4f}: diagonal {m[0, 0]:.5f} off-diagonal {m[0, 1]:.5f} -> lumped part alpha = {alpha:+.4f}; "
          f"max |rule - blend| = {abs(m - blend).max():.1e}; smallest eigenvalue {np.linalg.eigvalsh(m)[0]:+.4f}")
# any symmetric rule: random points with all six permutations of their barycentric coordinates
rng = np.random.default_rng(1)
worst = 0.0
for _ in range(200):
    lam = rng.dirichlet(np.ones(3), size=4)
    w = rng.dirichlet(np.ones(4))
    m = np.zeros((3, 3))
    for l, weight in zip(lam, w):
        for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            m += weight / 6 * np.outer(l[list(perm)], l[list(perm)])
    alpha = 1 - 12 * m[0, 1]
    worst = max(worst, abs(m - (alpha * lumped + (1 - alpha) * consistent)).max())
print(f"200 random symmetric rules with 24 points each: largest |rule - blend| = {worst:.1e}")
