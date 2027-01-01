"""Analytic impedance of a rectangular plane pair (open edges) between round ports.

Model (one cavity of height d between two copper sheets):

    -div(grad v / Zser) + Ysh v = J          v: voltage between the sheets, J: A/m2 injected
    Zser = j w mu0 d + Zs_upper + Zs_lower   ohm per square
    Ysh  = j w eps0 er (1 - j tand) / d      S per m2
    Zs   = (g / sigma) coth(g t), g = sqrt(j w mu0 sigma)   one-sided sheet of thickness t

With al2 = Zser Ysh (= -k^2) the Neumann Green's function of (-lap + al2) on [0,a]x[0,b] is the
double cosine series

    G = sum_mn em en / (a b) cos(km x) cos(km x') cos(kn y) cos(kn y') / (km^2 + kn^2 + al2)

(em = 1 for m = 0, else 2) and Z_ij = Zser <G> averaged over the two port circles.  That is the
classical cavity formula Z = j w mu d / (a b) sum ... / (kmn^2 - k^2) with the prefactor and k
kept exact in the conductor loss.  It is evaluated here as a single sum (the other direction
summed in closed form), so a 40 um port needs 1e4 terms and not 1e9:

    G = sum_m em / a cos(km x) cos(km x') cosh(gm y<) cosh(gm (b - y>)) / (gm sinh(gm b)),
    gm = sqrt(km^2 + al2)

Round port of radius r = uniform current on the circle, voltage averaged over the circle.  Every
mode is an eigenfunction of the Laplacian, so its circle average is I0(al r) times its centre
value: Z_ij = Zser I0(al ri) I0(al rj) G(ci, cj), and the self term is
Zser I0(al r) mean_theta G(c + r e^(j theta), c).  An equipotential disc differs from this by
O((r / distance to the nearest edge or port)^2).

zstack is the same for N sheets of one outline stacked over each other (N - 1 coupled cavities).

Run this file for the self-check (single sum against the plain double series, zstack against
zcavity in the cases where the stack reduces to one plane pair).
"""

import numpy as np
from scipy.special import iv, jv

MU0 = 4e-7 * np.pi
EPS0 = 8.8541878128e-12


def surface_z(w, t, sigma):
    """One-sided surface impedance, ohm per square: 1/(sigma t) at DC, (1+j)/(sigma delta) above."""
    w = np.asarray(w, float)
    if not sigma or not np.isfinite(sigma):
        return np.zeros(w.shape, complex)
    g = np.sqrt(1j * w * MU0 * sigma)
    return g / sigma / np.tanh(g * t)


def series_shunt(f, d, er, tand=0.0, t=(0.0, 0.0), sigma=(None, None)):
    """(Zser ohm per square, Ysh S/m2) of a plane pair; sigma None: no conductor loss."""
    w = 2 * np.pi * np.atleast_1d(np.asarray(f, float))
    zser = 1j * w * MU0 * d + surface_z(w, t[0], sigma[0]) + surface_z(w, t[1], sigma[1])
    return zser, 1j * w * EPS0 * er * (1 - 1j * tand) / d


def green(p, q, a, b, al2, digits=36.0):
    """G(p, q) for each al2 (array): modes summed along the direction in which p and q are closer."""
    (x, y), (xs, ys) = p, q
    if abs(y - ys) < abs(x - xs):
        x, y, xs, ys, a, b = y, x, ys, xs, b, a
    gap, both = abs(y - ys), y + ys
    m = np.arange(int(np.ceil(digits * a / (np.pi * gap))) + 2)
    km = m * np.pi / a
    weight = np.where(m == 0, 1.0, 2.0) / a * np.cos(km * x) * np.cos(km * xs)
    g = np.sqrt(km[None, :] ** 2 + np.atleast_1d(al2)[:, None])
    top = np.exp(-g * gap) + np.exp(-g * both) + np.exp(-g * (2 * b - both)) + np.exp(-g * (2 * b - gap))
    return (weight * top / (2 * g * (1 - np.exp(-2 * g * b)))).sum(1)


def zcavity(f, a, b, d, er, tand, ports, t=(0.0, 0.0), sigma=(None, None), points=8):
    """Z (F, P, P) of an a x b plane pair, ports = [(x, y, radius)] measured from a corner, SI units."""
    zser, ysh = series_shunt(f, d, er, tand, t, sigma)
    al2 = zser * ysh
    al = np.sqrt(al2)
    angles = (np.arange(points) + 0.5) * 2 * np.pi / points
    z = np.empty((len(zser), len(ports), len(ports)), complex)
    for i, (xi, yi, ri) in enumerate(ports):
        ring = sum(green((xi + ri * np.cos(u), yi + ri * np.sin(u)), (xi, yi), a, b, al2) for u in angles)
        z[:, i, i] = zser * iv(0, al * ri) * ring / points
        for j, (xj, yj, rj) in enumerate(ports[:i]):
            assert np.hypot(xi - xj, yi - yj) > ri + rj, "ports overlap"
            z[:, i, j] = z[:, j, i] = zser * iv(0, al * ri) * iv(0, al * rj) * green((xi, yi), (xj, yj), a, b, al2)
    return z


def zcavity_double(f, a, b, d, er, tand, ports, t=(0.0, 0.0), sigma=(None, None), modes=(1500, 750)):
    """The same by the plain double series (slow, truncated): only for checking zcavity."""
    zser, ysh = series_shunt(f, d, er, tand, t, sigma)
    km = np.arange(modes[0]) * np.pi / a
    kn = np.arange(modes[1]) * np.pi / b
    k2 = km[:, None] ** 2 + kn[None, :] ** 2
    em = np.where(km == 0, 1.0, 2.0)[:, None] * np.where(kn == 0, 1.0, 2.0)[None, :] / (a * b)
    shape = [np.cos(km * x)[:, None] * np.cos(kn * y)[None, :] * jv(0, np.sqrt(k2) * r) for x, y, r in ports]
    z = np.empty((len(zser), len(ports), len(ports)), complex)
    for n, (zs, ys) in enumerate(zip(zser, ysh)):
        kernel = em / (k2 + zs * ys)
        for i, si in enumerate(shape):
            for j, sj in enumerate(shape):
                z[n, i, j] = zs * (kernel * si * sj).sum()
    return z


def sheet_pair(w, t, sigma):
    """(z11, z12) of a sheet with current on both faces, ohm per square:
    E on a face = z11 K(that face) + z12 K(other face); both 1/(sigma t) at DC, z12 -> 0 above."""
    w = np.asarray(w, float)
    if not sigma or not np.isfinite(sigma):
        return np.zeros(w.shape, complex), np.zeros(w.shape, complex)
    g = np.sqrt(1j * w * MU0 * sigma)
    thick = abs(g * t) > 300
    gt = np.where(thick, 1.0, g * t)
    return g / sigma / np.where(thick, 1.0, np.tanh(gt)), np.where(thick, 0.0, g / sigma / np.sinh(gt))


def zstack(f, a, b, sheets, gaps, ports, points=8):
    """Z (F, P, P) of N sheets of one a x b outline stacked over each other (open edges).

    sheets = [(t, sigma)] from the top, gaps = [(d, er, tand)] between them, ports =
    [(x, y, radius, plus, minus)] with sheet indices: a vertical current from sheet `minus` to
    sheet `plus` (it passes the sheets in between without touching them).  SI units.

    Cavity i lies between sheets i and i+1: v_i = V_i - V_(i+1), K_i on the lower face of sheet i
    and back on the upper face of sheet i+1.

        -grad v = Zc K,   div K + Yc v = J,   Zc tridiagonal, Yc diagonal:
        Zc[i, i] = j w mu0 d_i + z11(i) + z11(i+1),  Zc[i, i-1] = Zc[i-1, i] = -z12(i)
        Yc[i] = j w eps0 er_i (1 - j tand_i) / d_i,  J_i = port current through cavity i

    so -lap v + (Zc Yc) v = Zc J.  With Zc Yc = T diag(lam) T^-1 every eigen-voltage is one scalar
    cavity with al2 = lam_k (see zcavity for the ring port):

        Z_pq = b_p' T diag_k(<G_k>_pq) T^-1 Zc b_q,   b_p = 1 on the cavities the port crosses.

    For N = 2 this is zcavity.  Ports at one (x, y) must have one radius.
    """
    w = 2 * np.pi * np.atleast_1d(np.asarray(f, float))
    n = len(sheets) - 1
    assert len(gaps) == n and n >= 1
    z11, z12 = zip(*(sheet_pair(w, t, sigma) for t, sigma in sheets))
    zc = np.zeros((len(w), n, n), complex)
    yc = np.empty((len(w), n), complex)
    for i, (d, er, tand) in enumerate(gaps):
        zc[:, i, i] = 1j * w * MU0 * d + z11[i] + z11[i + 1]
        yc[:, i] = 1j * w * EPS0 * er * (1 - 1j * tand) / d
        if i:
            zc[:, i, i - 1] = zc[:, i - 1, i] = -z12[i]
    lam, t = np.linalg.eig(zc * yc[:, None, :])
    right = np.linalg.solve(t, zc)  # T^-1 Zc
    al2 = lam.ravel()
    al = np.sqrt(al2)
    spots = sorted({p[:3] for p in ports})
    assert len({p[:2] for p in spots}) == len(spots), "ports at one point with different radii"
    angles = (np.arange(points) + 0.5) * 2 * np.pi / points
    g = np.empty((len(al2), len(spots), len(spots)), complex)
    for i, (xi, yi, ri) in enumerate(spots):
        ring = sum(green((xi + ri * np.cos(u), yi + ri * np.sin(u)), (xi, yi), a, b, al2) for u in angles)
        g[:, i, i] = iv(0, al * ri) * ring / points
        for j, (xj, yj, rj) in enumerate(spots[:i]):
            assert np.hypot(xi - xj, yi - yj) > ri + rj, "ports overlap"
            g[:, i, j] = g[:, j, i] = iv(0, al * ri) * iv(0, al * rj) * green((xi, yi), (xj, yj), a, b, al2)
    g = g.reshape(len(w), n, len(spots), len(spots))
    cross = np.zeros((len(ports), n))
    for k, (_, _, _, plus, minus) in enumerate(ports):
        cross[k, min(plus, minus) : max(plus, minus)] = 1.0 if plus < minus else -1.0
    where = [spots.index(p[:3]) for p in ports]
    left = cross @ t  # (F, P, n): b_p' T
    drive = right @ cross.T  # (F, n, P): T^-1 Zc b_q
    return np.einsum("fpk,fkpq,fkq->fpq", left, g[:, :, where][:, :, :, where], drive)


if __name__ == "__main__":
    f = np.array([1e5, 1e7, 3e8, 1.9e9, 3e9])
    case = dict(a=0.04, b=0.02, d=1e-4, er=4.0, tand=0.02, t=(18e-6, 18e-6), sigma=(5.8e7, 5.8e7))
    ports = [(0.008, 0.007, 1e-3), (0.029, 0.012, 1.5e-3)]
    fast, slow = zcavity(f, ports=ports, **case), zcavity_double(f, ports=ports, **case)
    err = abs(fast - slow) / abs(slow)
    print("single sum against double series, relative difference per frequency (max over entries):")
    print(err.max((1, 2)))
    assert err.max() < 5e-3, err.max()  # the double series is truncated at 1500 x 750 modes
    assert abs(zcavity(f, ports=ports, points=12, **case) - fast).max() < 1e-9 * abs(fast).max()
    c = EPS0 * 4 * 0.04 * 0.02 / 1e-4
    low = zcavity(np.array([1e3]), 0.04, 0.02, 1e-4, 4.0, 0.0, ports)[0]
    assert abs(low.imag * 2 * np.pi * 1e3 * c + 1).max() < 1e-3  # plane capacitance at low frequency

    cu = (18e-6, 5.8e7)
    two = zstack(f, 0.04, 0.02, [cu, cu], [(1e-4, 4.0, 0.02)], [(*p, 0, 1) for p in ports])
    assert abs(two - fast).max() < 1e-9 * abs(fast).max()  # two sheets: the plane pair
    # Three equal sheets, a port from the top to the bottom one: both cavities carry the same
    # current, the middle sheet none, so Z = 2 x one pair whose middle sheet has z11 - z12.
    three = zstack(f, 0.04, 0.02, [cu, cu, cu], [(1e-4, 4.0, 0.02)] * 2, [(*p, 0, 2) for p in ports])
    w = 2 * np.pi * f
    z11, z12 = sheet_pair(w, *cu)
    zser, ysh = 1j * w * MU0 * 1e-4 + 2 * z11 - z12, series_shunt(f, 1e-4, 4.0, 0.02)[1]
    al2 = zser * ysh
    (x1, y1, r1), (x2, y2, r2) = ports
    want = 2 * zser * iv(0, np.sqrt(al2) * r1) * iv(0, np.sqrt(al2) * r2) * green((x1, y1), (x2, y2), 0.04, 0.02, al2)
    assert abs(three[:, 0, 1] - want).max() < 1e-9 * abs(want).max()
    # A port into the upper cavity only, no conductor loss: the lower cavity stays dead.
    ideal = zstack(f, 0.04, 0.02, [(0, None)] * 3, [(1e-4, 4.0, 0.02)] * 2, [(*ports[0], 0, 1), (*ports[1], 1, 2)])
    alone = zcavity(f, 0.04, 0.02, 1e-4, 4.0, 0.02, ports[:1])
    assert abs(ideal[:, 0, 0] - alone[:, 0, 0]).max() < 1e-9 * abs(alone).max() and abs(ideal[:, 0, 1]).max() == 0
    # Reciprocity of the stack with loss, ports between different sheets.
    mixed = zstack(f, 0.04, 0.02, [cu, (35e-6, 5.8e7), cu], [(1e-4, 4.0, 0.02), (2e-4, 3.5, 0.01)],
                   [(*ports[0], 0, 1), (*ports[1], 1, 2), (*ports[0], 0, 2), (*ports[1], 2, 0)])
    assert abs(mixed - mixed.transpose(0, 2, 1)).max() < 1e-9 * abs(mixed).max()
    # top-to-bottom port at ports[0] = sum of the two cavity ports there (same point, same current)
    both = zstack(f, 0.04, 0.02, [cu, (35e-6, 5.8e7), cu], [(1e-4, 4.0, 0.02), (2e-4, 3.5, 0.01)],
                  [(*ports[0], 0, 1), (*ports[0], 1, 2), (*ports[0], 0, 2)])
    assert abs(both[:, 2, 2] - both[:, :2, :2].sum((1, 2))).max() < 1e-9 * abs(both).max()
    print("ok")
