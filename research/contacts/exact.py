"""Mesh-free reference: sheet potentials (in squares, unit sheet conductance) of equipotential discs.

Domain: the disc |z| < R whose rim is held at 0 V ("disc"), its upper half with an insulating diameter
("half"), or its first quadrant with two insulating straight edges ("quarter"). R = inf gives the plane,
the half plane and the quadrant; potentials then hold up to one common constant (loops are exact).

Every land j is a disc (centre c_j, radius a_j) at one potential V_j that carries the net current I_j.
Field = sum_j I_j G(z; c_j) + sum_{j,k} Re(alpha_jk F_jk(z)),
  G(w; c)  = -ln(R |w - c| / |R^2 - conj(c) w|) / 2 pi          (zero on |w| = R)
  F_jk(w)  = (a / (w - c))^k - (a conj(w) / (R^2 - c conj(w)))^k   (zero on |w| = R, Kelvin image)
each summed over the mirror maps of the straight edges, so that every term satisfies the outer boundary
conditions exactly. alpha and V are fitted on the rims by least squares collocation; the residual on the
rims is returned and bounds the error (maximum principle).

shortcut: lands that cross an edge or each other are not representable (use union()), upgrade if needed.
"""

from math import pi

import numpy as np

MIRRORS = {
    "disc": [lambda z: z],
    "half": [lambda z: z, np.conj],
    "quarter": [lambda z: z, np.conj, lambda z: -np.conj(z), lambda z: -z],
}


def _terms(z, c, a, order, R, maps):
    log = np.zeros(len(z))
    mult = np.zeros((order, len(z)), complex)
    k = np.arange(1, order + 1)[:, None]
    for m in maps:
        w = m(z)
        if np.isfinite(R):
            log -= np.log(R * abs(w - c) / abs(R * R - np.conj(c) * w)) / (2 * pi)
            mult += (a / (w - c)) ** k - (a * np.conj(w) / (R * R - c * np.conj(w))) ** k
        else:
            log -= np.log(abs(w - c)) / (2 * pi)
            mult += (a / (w - c)) ** k
    return log, mult


def solve(centres, radii, domain="disc", R=np.inf, order=24, points=None, drive=None):
    """Potential matrix Z[j, i] of land j for unit current into land i (others carry none), and the rim residual.

    `drive` (lands x cases) replaces the unit currents.
    """
    centres = np.asarray(centres, complex).ravel()
    radii = np.broadcast_to(np.asarray(radii, float), centres.shape)
    n = len(centres)
    points = points or max(64, 4 * order)
    maps = MIRRORS[domain]
    t = np.exp(2j * pi * (np.arange(points) + 0.5) / points)
    rim = np.concatenate([c + a * t for c, a in zip(centres, radii)])
    logs, cols = [], []
    for c, a in zip(centres, radii):
        log, mult = _terms(rim, c, a, order, R, maps)
        logs.append(log)
        cols += [mult.real.T, mult.imag.T]
    pot = np.zeros((len(rim), n))
    for j in range(n):
        pot[j * points : (j + 1) * points, j] = -1.0
    matrix = np.hstack((*cols, pot))
    drive = np.eye(n) if drive is None else np.asarray(drive, float).reshape(n, -1)
    rhs = -np.column_stack(logs) @ drive
    sol = np.linalg.lstsq(matrix, rhs, rcond=1e-14)[0]
    residual = abs(matrix @ sol - rhs).max()
    return sol[-n:], residual


def points_only(centres, radii, domain="disc", R=np.inf):
    """The same matrix for lands that do not disturb the field of one another: point sources in plain copper,
    each with the self term of its own radius. This is what a converged mesh with a per-land equivalent radius
    tends to (mirror images and the outer rim included, no polarisation of any land or image)."""
    centres = np.asarray(centres, complex).ravel()
    radii = np.broadcast_to(np.asarray(radii, float), centres.shape)
    n = len(centres)
    z = np.zeros((n, n))
    for i, (c, a) in enumerate(zip(centres, radii)):
        for j, d in enumerate(centres):
            total = 0.0
            for index, m in enumerate(MIRRORS[domain]):
                w = m(np.array([d]))
                gap = abs(w - c)[0]
                if i == j and index == 0:
                    gap = a
                if np.isfinite(R):
                    total -= np.log(R * gap / abs(R * R - np.conj(c) * w)[0]) / (2 * pi)
                else:
                    total -= np.log(gap) / (2 * pi)
            z[j, i] = total
    return z


def union_capacity(distance):
    """Logarithmic capacity of the union of two overlapping unit discs whose centres are `distance` apart (< 2)."""
    s = np.arccos(distance / 2)
    return pi / 2 if s == 0 else pi * np.sin(s) / (2 * s)


if __name__ == "__main__":
    # 1. eccentric land in a grounded disc: closed form
    R = 20e-3
    for a, c in ((100e-6, 0.0), (100e-6, 6e-3), (250e-6, 17e-3), (100e-6, 19.5e-3), (100e-6, 19.85e-3)):
        exact = np.arccosh((R * R + a * a - c * c) / (2 * a * R)) / (2 * pi)
        for order in (4, 12, 24):
            v, res = solve([c], [a], "disc", R, order)
            print(f"eccentric a {a*1e6:.0f} um offset {c*1e3:.2f} mm order {order:2d}: {v[0,0]:.8f} exact {exact:.8f} "
                  f"error {v[0,0]-exact:+.1e} residual {res:.1e}")
    # 2. two equal lands in the plane, +1 / -1: acosh(d / 2a) / pi
    for d in (2.05, 2.2, 2.5, 3, 4, 5, 7, 10):
        exact = np.arccosh(d / 2) / pi
        out = []
        for order in (8, 24, 48, 80):
            v, res = solve([0, d], [1, 1], "disc", np.inf, order)
            loop = v[0, 0] + v[1, 1] - v[0, 1] - v[1, 0]
            out.append(f"order {order}: {loop-exact:+.1e} (res {res:.0e})")
        pts = points_only([0, d], [1, 1])
        print(f"pair d {d:5.2f}: exact {exact:.6f}  point sources {pts[0,0]+pts[1,1]-2*pts[0,1]-exact:+.5f} | " + "  ".join(out))
    # 3. land next to a straight open edge in the half plane: effective image distance against the touching limit
    for g in (1.0005, 1.02, 1.1, 1.25, 1.5, 2, 3, 5, 10):
        v, res = solve([1j * g], [1], "half", np.inf, 80)
        deff = np.exp(-2 * pi * v[0, 0])
        D = 2 * g
        fit = np.sqrt(D * D + 1 + min(D, 1))
        print(f"half plane gap {g:7.4f}: exp(-2 pi V) {deff:.5f} (touching limit pi^2/4 = {pi*pi/4:.5f}) point image {D:.4f} "
              f"-> point error {np.log(deff/D)/(2*pi):+.5f} sq, repository fit {fit:.4f} error {np.log(deff/fit)/(2*pi):+.5f} sq, residual {res:.1e}")
    for g in (0.0, 0.25, 0.5, 0.75, 0.9, 1.0):
        c = union_capacity(2 * g) if g else 1.0
        D = 2 * g
        fit = np.sqrt(D * D + 1 + min(D, 1))
        print(f"half plane gap {g:4.2f} (land crosses the edge): capacity^2 {c*c:.4f} repository fit {fit:.4f} error {np.log(c*c/fit)/(2*pi):+.5f} sq")


class Model:
    """Local analytic model of a cluster of lands: potentials of the lands and the field anywhere, per unit drive.

    polarised=True: equipotential discs (multipoles fitted as in solve()). False: point sources with the self term
    of each radius, i.e. the superposition of the logarithmic fields only.
    """

    def __init__(self, centres, radii, domain="disc", R=np.inf, order=12, polarised=True):
        self.c = np.asarray(centres, complex).ravel()
        self.a = np.broadcast_to(np.asarray(radii, float), self.c.shape).copy()
        self.domain, self.R, self.order = domain, R, order
        n = len(self.c)
        self.coef = np.zeros((2 * order * n, n))
        if polarised:
            points = max(64, 4 * order)
            t = np.exp(2j * pi * (np.arange(points) + 0.5) / points)
            rim = np.concatenate([c + a * t for c, a in zip(self.c, self.a)])
            logs, cols = self._basis(rim)
            pot = np.zeros((len(rim), n))
            for j in range(n):
                pot[j * points : (j + 1) * points, j] = -1.0
            sol = np.linalg.lstsq(np.hstack((cols, pot)), -logs, rcond=1e-14)[0]
            self.coef, self.z = sol[:-n], sol[-n:]
            self.residual = abs(np.hstack((cols, pot)) @ sol + logs).max()
        else:
            self.z, self.residual = points_only(self.c, self.a, domain, R), 0.0

    def _basis(self, x):
        logs, cols = [], []
        for c, a in zip(self.c, self.a):
            log, mult = _terms(x, c, a, self.order, self.R, MIRRORS[self.domain])
            logs.append(log)
            cols += [mult.real.T, mult.imag.T]
        return np.column_stack(logs), np.hstack(cols)

    def field(self, x):
        """Potentials at the complex points x (outside the lands), one column per unit drive."""
        x = np.asarray(x, complex)
        with np.errstate(all="ignore"):
            logs, cols = self._basis(x)
            out = logs + cols @ self.coef
        for j, (c, a) in enumerate(zip(self.c, self.a)):
            out[abs(x - c) < a] = self.z[j]  # inside a land: its potential
        return out


def strip_loop(width, centres, radii, order=30, points=None):
    """Loop (+1 into land 0, -1 out of land 1) between two equipotential discs on the infinite strip 0 < y < width
    with insulating edges. Images in both edges are summed in closed form: the logarithm of sinh for the sources,
    powers of coth for the multipoles. Returns the loop in squares and the rim residual."""
    c = np.asarray(centres, complex).ravel()
    a = np.broadcast_to(np.asarray(radii, float), c.shape)
    kappa = pi / (2 * width)
    points = points or max(96, 4 * order)
    t = np.exp(2j * pi * (np.arange(points) + 0.5) / points)
    rim = np.concatenate([cc + aa * t for cc, aa in zip(c, a)])
    k = np.arange(1, order + 1)[:, None]
    logs, cols = [], []
    for cc, aa in zip(c, a):
        logs.append(-(np.log(abs(np.sinh(kappa * (rim - cc)))) + np.log(abs(np.sinh(kappa * (rim - np.conj(cc)))))) / (2 * pi))
        q1 = (aa * kappa / np.tanh(kappa * (rim - cc))) ** k
        q2 = (aa * kappa / np.tanh(kappa * (rim - np.conj(cc)))) ** k
        cols += [(q1 + q2).real.T, (q2 - q1).imag.T]
    pot = np.zeros((len(rim), 2))
    pot[:points, 0] = pot[points:, 1] = -1.0
    matrix = np.hstack((*cols, pot))
    rhs = -(logs[0] - logs[1])
    sol = np.linalg.lstsq(matrix, rhs, rcond=1e-14)[0]
    return sol[-2] - sol[-1], abs(matrix @ sol - rhs).max()
