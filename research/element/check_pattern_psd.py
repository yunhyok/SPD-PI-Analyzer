"""Element-wise check of section 4.8: the pattern blend of any triangle is positive semidefinite for a lumped
share of at least 1/3, keeps the row sums of the lumped mass, and equals known forms on two shapes.

usage: check_pattern_psd.py     (200,000 random triangles, thin and obtuse ones included)
"""
import numpy as np

rng = np.random.default_rng(3)


def element(corners, alpha):
    """3x3 pattern-blend mass of triangles `corners` (n, 3, 2); the rule of expH.pattern_mass per element."""
    e = np.roll(corners, -1, axis=1) - corners  # e[i] = p[i+1] - p[i], opposite to vertex i+2
    area = 0.5 * abs(e[:, 0, 0] * e[:, 1, 1] - e[:, 0, 1] * e[:, 1, 0])
    # cotangent of the angle at vertex i, which weights the edge (i+1, i+2)
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * area[:, None]) * 2
    w = np.maximum(cot, 0.0)
    w[w < 1e-9 * w.max(axis=1, keepdims=True)] = 0.0
    w *= 3 / w.sum(axis=1, keepdims=True)
    m = np.zeros((len(corners), 3, 3))
    for i in range(3):
        a, b = (i + 1) % 3, (i + 2) % 3
        g = np.zeros((3, 3))
        g[a, a] = g[b, b] = 1
        g[a, b] = g[b, a] = -1
        m -= ((1 - alpha) * area / 12 * w[:, i])[:, None, None] * g
    m += (area / 3)[:, None, None] * np.eye(3)
    return m, area, cot


# random shapes: a base edge of length 1, the apex anywhere in a box, heights down to 1e-4 (needles, obtuse)
n = 200000
apex = np.c_[rng.uniform(-3, 4, n), 10 ** rng.uniform(-4, 0.5, n)]
corners = np.stack((np.zeros((n, 2)), np.tile([1.0, 0.0], (n, 1)), apex), axis=1)
print(f"{n} random triangles: smallest angle down to {np.degrees(np.arctan(1e-4)):.4f} deg; "
      f"obtuse share {np.mean((element(corners, 0.5)[2] < 0).any(axis=1)):.2f}")
for alpha in (0.30, 1 / 3, 0.4, 0.433, 0.5):
    m, area, _ = element(corners, alpha)
    low = np.linalg.eigvalsh(m)[:, 0] / (area / 3)
    rows = abs(m.sum(axis=2) - (area / 3)[:, None]).max() / area.max()
    print(f"  lumped share {alpha:.3f}: smallest eigenvalue / (A/3) over all triangles = {low.min():+.4f} "
          f"(bound 1 - 1.5 (1 - alpha) = {1 - 1.5 * (1 - alpha):+.4f}); row sums differ from the lumped mass by {rows:.1e}")

# two shapes with known answers
h = 1.0
right = np.array([[[0, 0], [h, 0], [0, h]]], float)
equi = np.array([[[0, 0], [1, 0], [0.5, np.sqrt(3) / 2]]], float)
m, area, cot = element(right, 0.433)
print("right isosceles triangle, 0.433: entry on the long edge", m[0, 1, 2], "; on a short edge / A:", m[0, 0, 1] / area[0],
      "(expected (1 - 0.433) 1.5 / 12 =", (1 - 0.433) * 1.5 / 12, ")")
m, area, cot = element(equi, 0.5)
blend = 0.5 * np.eye(3) * area[0] / 3 + 0.5 * area[0] / 12 * (np.ones((3, 3)) + np.eye(3))
print("equilateral triangle, 0.5: largest difference from the plain 50/50 blend", abs(m[0] - blend).max())
