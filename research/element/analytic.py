"""Exact impedance of ring ports on a rectangular plane pair (the continuous 2.5D model).

Continuous problem (the one that mesh.planar discretises for a power sheet over one facing sheet):

    -div( Ys grad V ) + Yc V = J          on 0<x<a, 0<y<b, with n.grad V = 0 on the edges
    Ys = 1 / ( r u/tanh(u) + jw L ),  u = sqrt(jw skin)      [siemens, per square]
    Yc = jw C' (1 - j tand)                                   [siemens per m^2]

With gamma^2 = Yc / Ys, V = g / Ys and (-lap + gamma^2) g = delta.

    g(r, r') = sum_m (eps_m / a) cos(al_m x) cos(al_m x')
               cosh(G_m y<) cosh(G_m (b - y>)) / (G_m sinh(G_m b)),
    al_m = m pi / a,  G_m = sqrt(al_m^2 + gamma^2),  eps_0 = 1, eps_m = 2.

(the sum over n of the double cosine series is done in closed form; the double series itself is in
`double_series` and is used as a check).

A port is a ring of radius rho carrying a uniform current, read by the average voltage on the ring.
For any solution u of (-lap + gamma^2) u = 0 the ring average is I0(gamma rho) u(centre), and
Graf's addition theorem gives the ring-ring average of K0(gamma |r - r'|) / 2 pi as
I0(gamma rho) K0(gamma rho) / 2 pi.  Hence, exactly (rings inside the plate, not overlapping):

    Z_ij = I0(g rho_i) I0(g rho_j) g(r_i, r_j) / Ys                               (i != j)
    Z_ii = [ I0 K0 (g rho_i) / 2 pi + I0(g rho_i)^2 g_reg(r_i) ] / Ys
    g_reg(r_i) = lim_{r -> r_i} [ g(r, r_i) - K0(gamma |r - r_i|) / 2 pi ]

g_reg is smooth; it is evaluated from symmetric offsets +-d and +-d/2 in y and x with Richardson
extrapolation (error O(d^4)); the two directions must agree, which is printed by `selfcheck`.
"""
from math import pi, sqrt

import numpy as np
from scipy.special import iv, j0, kv

MU = 4e-7 * pi
EPS = 8.8541878128e-12


def sheet_admittances(hz, t, sigma, d, er, tand, split=1.0):
    """Ys and Yc of mesh.planar for a power sheet facing one sheet of the same metal (split = 1)."""
    jw = 2j * pi * np.asarray(hz, float)
    faces = 1 + split
    r = faces / (t * sigma)
    ell = MU * d
    skin = MU * sigma * (t * 2 * split / faces) ** 2
    u = np.sqrt(jw * skin)
    ys = 1 / (r * u / np.tanh(np.where(u.real > 350, 350, u)) + jw * ell)
    yc = jw * (EPS * er / d) * (1 - 1j * tand)
    return ys, yc


def _g_single(gamma, a, b, x, y, xs, ys_, terms):
    """g for arrays of gamma (nf,), scalar points, summed over m with the closed form in y."""
    m = np.arange(terms)
    al = m * pi / a
    eps = np.where(m == 0, 1.0, 2.0)
    big = np.sqrt(al[None, :] ** 2 + gamma[:, None] ** 2)
    lo, hi = min(y, ys_), max(y, ys_)
    num = np.exp(-big * (hi - lo)) * (1 + np.exp(-2 * big * lo)) * (1 + np.exp(-2 * big * (b - hi)))
    den = 2 * big * (1 - np.exp(-2 * big * b))
    return ((eps / a) * np.cos(al * x) * np.cos(al * xs) * (num / den)).sum(axis=1)


def green(gamma, a, b, p, q):
    """g(p, q). The direction of the closed-form sum is the one with the larger separation."""
    gamma = np.atleast_1d(gamma)
    dx, dy = abs(p[0] - q[0]), abs(p[1] - q[1])
    if dy >= dx:
        sep, length = dy, a
        terms = int(min(200000, max(64, 40 * length / (pi * max(sep, 1e-9)))))
        return _g_single(gamma, a, b, p[0], p[1], q[0], q[1], terms)
    sep, length = dx, b
    terms = int(min(200000, max(64, 40 * length / (pi * max(sep, 1e-9)))))
    return _g_single(gamma, b, a, p[1], p[0], q[1], q[0], terms)


def regular(gamma, a, b, p, d=None, axis=1):
    """g_reg(p): g minus K0/2pi at the source, by symmetric offsets and Richardson extrapolation."""
    gamma = np.atleast_1d(gamma)
    if d is None:
        # O(d^4): with d = 0.1 mm the x- and y-offset results agree to 5e-8 at 10 GHz (out/analytic_selfcheck.txt)
        d = 1e-4
    room = min(p[axis], (a, b)[axis] - p[axis])
    d = min(d, 0.45 * room)

    def sym(step):
        total = 0
        for sign in (1, -1):
            q = list(p)
            q[axis] += sign * step
            total = total + green(gamma, a, b, q, p)
        return total / 2 - kv(0, gamma * step) / (2 * pi)

    return (4 * sym(d / 2) - sym(d)) / 3


def impedance(hz, a, b, ports, ys, yc):
    """Z[f, i, j] of ring ports [(x, y, rho), ...]."""
    gamma = np.sqrt(yc / ys)
    gamma = np.where(gamma.real < 0, -gamma, gamma)
    n = len(ports)
    z = np.empty((len(hz), n, n), complex)
    for i, (xi, yi, ri) in enumerate(ports):
        z[:, i, i] = (iv(0, gamma * ri) * kv(0, gamma * ri) / (2 * pi)
                      + iv(0, gamma * ri) ** 2 * regular(gamma, a, b, (xi, yi))) / ys
        for j in range(i):
            xj, yj, rj = ports[j]
            z[:, i, j] = z[:, j, i] = iv(0, gamma * ri) * iv(0, gamma * rj) * green(gamma, a, b, (xi, yi), (xj, yj)) / ys
    return z


def double_series(gamma, a, b, p, q, rp, rq, kmax):
    """The double cosine series with ring factors J0(k rho), all modes with al_m, be_n < kmax."""
    m = np.arange(int(kmax * a / pi) + 1)
    n = np.arange(int(kmax * b / pi) + 1)
    al, be = m * pi / a, n * pi / b
    cx = np.where(m == 0, 1.0, 2.0) * np.cos(al * p[0]) * np.cos(al * q[0]) / a
    cy = np.where(n == 0, 1.0, 2.0) * np.cos(be * p[1]) * np.cos(be * q[1]) / b
    total = np.zeros(len(np.atleast_1d(gamma)), complex)
    for rows in np.array_split(np.arange(len(m)), max(1, len(m) * len(n) // 2_000_000)):
        k2 = al[rows, None] ** 2 + be[None, :] ** 2
        k = np.sqrt(k2)
        w = cx[rows, None] * cy[None, :] * j0(k * rp) * j0(k * rq)
        for f, g in enumerate(np.atleast_1d(gamma)):
            total[f] += (w / (k2 + g * g)).sum()
    return total


def modes(a, b, er, fmax):
    """Cavity modes (f, m, n) below fmax, without loss."""
    c = 1 / sqrt(MU * EPS * er)
    out = []
    for m in range(int(2 * a * fmax / c) + 2):
        for n in range(int(2 * b * fmax / c) + 2):
            f = c / 2 * sqrt((m / a) ** 2 + (n / b) ** 2)
            if 0 < f <= fmax:
                out.append((f, m, n))
    return sorted(out)


def selfcheck():
    a, b = 0.060, 0.040
    hz = np.array([1e7, 1e9, 3.3e9, 7.7e9, 1e10])
    ys, yc = sheet_admittances(hz, 18e-6, 5.8e7, 1e-4, 4.0, 0.02)
    gamma = np.sqrt(yc / ys)
    p, q = (0.013, 0.009), (0.041, 0.027)
    print("gamma", gamma)
    # 1. the two directions of the closed-form sum agree
    g1 = _g_single(gamma, a, b, p[0], p[1], q[0], q[1], 4000)
    g2 = _g_single(gamma, b, a, p[1], p[0], q[1], q[0], 4000)
    print("transfer g: x-sum vs y-sum, max rel diff", np.max(abs(g1 - g2) / abs(g1)))
    # 2. regular part: offsets in y and in x, and two offset sizes
    ry = regular(gamma, a, b, p, axis=1)
    rx = regular(gamma, a, b, p, axis=0)
    ry2 = regular(gamma, a, b, p, d=0.0002, axis=1)
    print("g_reg: y-offset vs x-offset", np.max(abs(ry - rx) / abs(ry)), " d=0.1mm vs 0.2mm", np.max(abs(ry - ry2) / abs(ry)))
    # 3. double cosine series with ring factors, ring radius 1 mm: differences between frequencies
    #    converge as k^-4 (Kummer), the absolute value as 1/(rho kmax)
    rho = 1e-3
    z = impedance(hz, a, b, [(p[0], p[1], rho), (q[0], q[1], rho)], ys, yc)
    single_self = z[:, 0, 0] * ys
    single_tr = z[:, 0, 1] * ys
    for kmax in (2e4, 8e4):
        ds = double_series(gamma, a, b, p, p, rho, rho, kmax)
        dt = double_series(gamma, a, b, p, q, rho, rho, kmax)
        print(f"double series kmax={kmax:g}: self abs rel diff {np.abs(ds - single_self) / abs(single_self)}")
        print(f"     self difference between successive frequencies (Kummer, k^-4 tail) rel diff "
              f"{np.abs(np.diff(ds) - np.diff(single_self))[1:] / abs(np.diff(single_self))[1:]}")
        print(f"     transfer rel diff {np.abs(dt - single_tr) / abs(single_tr)}")


if __name__ == "__main__":
    selfcheck()
