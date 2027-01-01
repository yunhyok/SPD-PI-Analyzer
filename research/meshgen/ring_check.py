"""P1 conductance between the rings r = 1 and r = 2 of a ring mesh with 8 sectors (each quad cut by one diagonal).
Own arithmetic for section 4 of REPORT.md: 9.94 against the exact 2 pi / ln 2 = 9.06, whatever the radius."""
import numpy as np

n = 8
phi = np.arange(n) * 2 * np.pi / n
pts = np.vstack((np.column_stack((np.cos(phi), np.sin(phi))), 2 * np.column_stack((np.cos(phi), np.sin(phi)))))
K = np.zeros((2 * n, 2 * n))
for k in range(n):
    a, b, c, d = k, (k + 1) % n, n + (k + 1) % n, n + k
    for f in ((a, b, c), (a, c, d)):
        p = pts[list(f)]
        for i in range(3):
            o, u, v = p[i], p[(i + 1) % 3] - p[i], p[(i + 2) % 3] - p[i]
            w = 0.5 * (u @ v) / abs(u[0] * v[1] - u[1] * v[0])
            j, m = f[(i + 1) % 3], f[(i + 2) % 3]
            K[j, j] += w; K[m, m] += w; K[j, m] -= w; K[m, j] -= w
v = np.r_[np.ones(n), np.zeros(n)]
g, exact = v @ K @ v, 2 * np.pi / np.log(2)
assert abs(g / exact - 1.0967) < 1e-3
print(f"P1 {g:.4f}  exact {exact:.4f}  ratio {g / exact:.4f}")
