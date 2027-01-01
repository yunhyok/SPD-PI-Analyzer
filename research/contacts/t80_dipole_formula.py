"""How much of the polarisation matrix dZ = Z(discs) - Z(point sources) do closed forms give? No mesh involved.
  first  : dZ_ij = -2 pi a^2 sum_k E_ki . E_kj                (each land answers the field of every source alone)
  dipoles: the same with the dipoles acting on one another     (one 2N x 2N solve, Foldy-Lax at dipole level)
  near D : 'dipoles' restricted to lands within D pitches of the driven land and of the observed land
Reference: exact.solve (multipoles of order 16) in the plane. Errors in 1e-3 sq.
"""
import numpy as np

import exact

TWO_PI = 2 * np.pi


def fields(c):
    d = c[:, None, :] - c[None, :, :]                      # x_k - x_i
    r2 = (d**2).sum(axis=2)
    np.fill_diagonal(r2, np.inf)
    return -d / (TWO_PI * r2[..., None])                   # E[k, i] = field at land k of a unit source at land i


def dipole_matrix(c, a, mask=None):
    n = len(c)
    e = fields(c)                                           # (k, i, 2)
    alpha = TWO_PI * a * a
    first = -np.einsum("kix,kjx->ij", e * alpha[:, None, None], e)
    d = c[:, None, :] - c[None, :, :]                       # x_k - x_l
    r2 = (d**2).sum(axis=2)
    np.fill_diagonal(r2, np.inf)
    # field at k of a unit dipole p at l: -(1 / 2 pi) (p / r^2 - 2 d (d . p) / r^4)
    t = -(np.eye(2)[None, None] / r2[..., None, None] - 2 * d[..., :, None] * d[..., None, :] / (r2**2)[..., None, None]) / TWO_PI
    system = np.eye(2 * n) - (alpha[:, None, None, None] * t).transpose(0, 2, 1, 3).reshape(2 * n, 2 * n)
    inc = (alpha[:, None, None] * e).transpose(0, 2, 1).reshape(2 * n, n)
    p = np.linalg.solve(system, inc)                        # dipoles of all lands for every unit source
    full = -np.einsum("kxi,kxj->ij", e.transpose(0, 2, 1), p.reshape(n, 2, n))
    return first, 0.5 * (full + full.T)


def show(title, c, a, mid, nb):
    z = c[:, 0] + 1j * c[:, 1]
    ref = exact.solve(z, a, "disc", np.inf, 16)[0] - exact.points_only(z, a)
    first, full = dipole_matrix(c, a)
    loop = lambda m: m[mid, mid] + m[nb, nb] - 2 * m[mid, nb]
    out = f"{title:20s} dZ alone {1e3*ref[mid,mid]:+7.2f} loop {1e3*loop(ref):+7.2f} | "
    for name, m in (("first", first), ("dipoles", full)):
        out += f"{name}: alone {1e3*(m[mid,mid]-ref[mid,mid]):+6.2f} loop {1e3*(loop(m)-loop(ref)):+6.2f} worst entry {1e3*abs(m-ref).max():5.2f} | "
    print(out)


for d in (2.5, 3, 4, 5, 7):
    show(f"pair d={d}", np.array([(0.0, 0.0), (d, 0.0)]), np.ones(2), 0, 1)
for n in (5, 9):
    for ratio in (3.2, 4, 6.5, 10):
        grid = (np.arange(n) - (n - 1) / 2) * ratio
        c = np.array([(x, y) for y in grid for x in grid])
        show(f"array {n}x{n} p/a={ratio}", c, np.ones(len(c)), (n * n) // 2, (n * n) // 2 + 1)
