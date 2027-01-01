"""Closed-form polarisation (dipole level) with mirror images: land at a straight edge, land in a right-angle corner,
pair at an edge and in a corner. No mesh. Candidate c5 = point sources (+ all images) + this correction.
  first  : dZ = -2 pi a^2 |E|^2, E = field of the images (and neighbours) at the land
  dipoles: the same with all dipoles (lands and images) acting on one another (t80.dipole_matrix)
Reference: exact.solve - exact.points_only in the same half / quarter plane (multipoles, order 60). Errors in 1e-3 sq.
"""
import contextlib
import io

import numpy as np

import exact

with contextlib.redirect_stdout(io.StringIO()):  # the module prints its own table when imported
    from t80_dipole_formula import dipole_matrix


def copies(z, domain):
    if domain == "half":
        return [z, np.conj(z)]
    return [z, np.conj(z), -np.conj(z), -z]


def model(z, a, domain):
    z = np.asarray(z, complex)
    n = len(z)
    every = np.concatenate(copies(z, domain))
    xy = np.column_stack((every.real, every.imag))
    first, full = dipole_matrix(xy, np.tile(a, len(every) // n))
    fold = lambda m: sum(m[:n, k * n:(k + 1) * n] for k in range(len(every) // n))
    # the land's own images also polarise it: the first-order formula needs the field of all sources together
    e = np.zeros((n, n, 2))
    for j in range(n):
        for k, src in enumerate(every.reshape(-1, n)[:, j]):
            for i in range(n):
                if k == 0 and i == j:
                    continue
                d = z[i] - src
                e[i, j] += np.array((d.real, d.imag)) / (2 * np.pi * abs(d) ** 2)
    alpha = 2 * np.pi * np.asarray(a) ** 2
    own = -np.einsum("k,kix,kjx->ij", alpha, e, e)
    return own, fold(full)


def show(title, z, a, domain):
    z = np.asarray(z, complex)
    ref = exact.solve(z, a, domain, np.inf, 60)[0] - exact.points_only(z, a, domain)
    own, full = model(z, a, domain)
    out = f"{title:34s} dZ alone {1e3*ref[0,0]:8.2f}"
    errs = [f"first {1e3*(own[0,0]-ref[0,0]):+7.2f}", f"dipoles {1e3*(full[0,0]-ref[0,0]):+7.2f}"]
    if len(z) > 1:
        lp = lambda m: m[0, 0] + m[1, 1] - m[0, 1] - m[1, 0]
        out += f" loop {1e3*lp(ref):8.2f}"
        errs = [f"first alone {1e3*(own[0,0]-ref[0,0]):+7.2f} loop {1e3*(lp(own)-lp(ref)):+7.2f}",
                f"dipoles alone {1e3*(full[0,0]-ref[0,0]):+7.2f} loop {1e3*(lp(full)-lp(ref)):+7.2f}"]
    print(out + " | error " + " | ".join(errs))


for g in (1.1, 1.25, 1.5, 2, 3, 5):
    show(f"edge g={g}", [1j * g], [1.0], "half")
for g in (1.25, 1.5, 2, 3, 5):
    show(f"corner g={g}", [g * (1 + 1j)], [1.0], "quarter")
for d in (2.5, 3, 4):
    show(f"pair d={d} at g=1.5 from an edge", [1j * 1.5, d + 1j * 1.5], [1.0, 1.0], "half")
    show(f"pair d={d} at g=1.5 in a corner", [1.5 * (1 + 1j), 1.5 + d + 1.5j], [1.0, 1.0], "quarter")
