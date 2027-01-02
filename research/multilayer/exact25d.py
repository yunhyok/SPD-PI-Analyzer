"""Exact 2.5D multilayer plane model on a structured grid (reference of track "multilayer").

Own derivation (REPORT.md section 2). Unknowns are the potentials V_s(x) of every copper sheet s on
the nodes it covers. Where sheet a lies directly above sheet b (no copper between them at that x) the
two form a cavity k with voltage u_k = V_a - V_b, surface current J_k on the lower face of a (and
-J_k on the upper face of b) and

    -grad u_k = sum_l Z_kl J_l ,    div J_k = -j w C'_k u_k + source_k

    Z_kk      = j w mu0 d_k + Zss(a) + Zss(b)        Zss = zc coth(g t),  zc = g / sigma
    Z_k,k+1   = -Zst(shared sheet)                    Zst = zc / sinh(g t), g = sqrt(j w mu0 sigma)
    C'_k      = eps0 er (1 - j tand) / d_k

(slab two-port of a conductor of thickness t: E on a face = Zss K_own + Zst K_other). The weak form is

    sum_regions sum_kl Y_kl (D_k V)' K (D_l V) + j w sum_k C'_k (D_k V)' M (D_k V),  Y = Z^-1,

with D_k V = V_a - V_b, K the P1 stiffness and M the (lumped) mass of the cells of the region. The
natural boundary condition at the rim of a sheet is the wrap-around of the current from one face to
the other. A point source on a node of a square lattice of pitch h is an equipotential land of radius
0.19852 h (lattice Green function, ln r_eq/h = -gamma - 1.5 ln 2), so h is chosen from the land.

Only column-balanced sources have a solution (the sum of the currents into all sheets at one x is
zero), which holds for ports between two sheets at one x and for vias between sheets.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

MU = 4e-7 * np.pi
EPS = 8.8541878128e-12
REQ = np.exp(-np.euler_gamma - 1.5 * np.log(2))  # 0.19852: equivalent radius / pitch of a lattice node


def slab(w, sigma, t):
    """Self and transfer surface impedance of a conductor slab, ohm per square."""
    g = np.sqrt(1j * w * MU * sigma)
    x = g * t
    x = np.where(x.real > 300, 300 + 1j * x.imag, x)
    zc = g / sigma
    return zc / np.tanh(x), zc / np.sinh(x)


class Model:
    def __init__(self, board, h, sigma=5.8e7, er=4.0, tand=0.02):
        self.b = board
        self.h = h
        self.sigma, self.er, self.tand = board.get("sigma", sigma), board.get("er", er), board.get("tand", tand)
        boxes = [box for _, _, plus, _ in board["sheets"] for box in plus]
        self.x0, self.y0 = min(b[0] for b in boxes), min(b[1] for b in boxes)
        x1, y1 = max(b[2] for b in boxes), max(b[3] for b in boxes)
        self.nx, self.ny = round((x1 - self.x0) / h), round((y1 - self.y0) / h)
        assert abs(self.nx * h - (x1 - self.x0)) < 1e-9 and abs(self.ny * h - (y1 - self.y0)) < 1e-9, "outline off grid"
        nx, ny = self.nx, self.ny
        cx, cy = np.meshgrid(self.x0 + (np.arange(nx) + 0.5) * h, self.y0 + (np.arange(ny) + 0.5) * h)
        self.layer = [layer for _, layer, _, _ in board["sheets"]]
        self.net = [net for net, _, _, _ in board["sheets"]]
        masks = []
        for _, _, plus, minus in board["sheets"]:
            m = np.zeros((ny, nx), bool)
            for bx in plus:
                m |= (cx > bx[0]) & (cx < bx[2]) & (cy > bx[1]) & (cy < bx[3])
            for bx in minus:
                m &= ~((cx > bx[0]) & (cx < bx[2]) & (cy > bx[1]) & (cy < bx[3]))
            masks.append(m)
        self.masks = np.array(masks)
        # Two sheets of one layer must not overlap.
        for a in range(len(masks)):
            for c in range(a):
                assert self.layer[a] != self.layer[c] or not (masks[a] & masks[c]).any()
        # z of the faces of every metal layer.
        z, self.top, self.bot = 0.0, [], []
        for i, (_, t) in enumerate(board["layers"]):
            self.top.append(z)
            self.bot.append(z + t)
            z += t + (board["gaps"][i] if i < len(board["gaps"]) else 0.0)
        self.thick = [t for _, t in board["layers"]]
        nn = (nx + 1) * (ny + 1)
        self.nn = nn
        node = np.arange(nn).reshape(ny + 1, nx + 1)
        self.corners = np.stack((node[:-1, :-1], node[:-1, 1:], node[1:, :-1], node[1:, 1:]), axis=-1)
        # Degrees of freedom: (sheet, node) for the nodes of the cells of a sheet.
        self.dof = np.full((len(masks), nn), -1)
        count = 0
        for s, m in enumerate(masks):
            used = np.unique(self.corners[m])
            self.dof[s, used] = count + np.arange(len(used))
            count += len(used)
        self.ndof = count
        # Regions of equal vertical sequence of sheets.
        code = sum(self.masks[s].astype(np.int64) << s for s in range(len(masks)))
        self.regions = []
        for value in np.unique(code):
            sheets = [s for s in range(len(masks)) if value >> s & 1]
            sheets.sort(key=lambda s: self.layer[s])
            if len(sheets) < 2:
                continue
            cells = self.corners[code == value]
            n00, n10, n01, n11 = cells.T
            a = np.r_[n00, n01, n00, n10]
            c = np.r_[n10, n11, n01, n11]
            k = sparse.coo_matrix((np.full(len(a), 0.5), (a, c)), shape=(nn, nn)).tocsr()
            k = k + k.T
            k = (sparse.diags(np.asarray(k.sum(axis=1)).ravel()) - k).tocsr()
            mass = np.bincount(cells.ravel(), minlength=nn) * (h * h / 4)
            self.regions.append((sheets, k, mass))
        # One gauge per column: all sheets of a node may be shifted together at no cost.
        self.free = np.ones(count, bool)
        present = self.dof >= 0
        order = np.argsort(self.layer)
        for s in order[::-1]:
            pick = present[s] & (self.free[np.where(self.dof >= 0, self.dof, 0)] | ~present).all(axis=0)
            self.free[self.dof[s, pick]] = False
        assert (present.sum(axis=0)[present.any(axis=0)] - 1).sum() == self.free.sum()

    def node(self, x, y):
        i, j = (x - self.x0) / self.h, (y - self.y0) / self.h
        assert abs(i - round(i)) < 1e-6 and abs(j - round(j)) < 1e-6, f"({x}, {y}) is not a grid node"
        return round(j) * (self.nx + 1) + round(i)

    def sheet_at(self, layer, n):
        found = [s for s in range(len(self.layer)) if self.layer[s] == layer and self.dof[s, n] >= 0]
        assert len(found) == 1, f"no sheet of layer {layer} at node {n}"
        return found[0]

    def select(self, s):
        """Rows: grid nodes, columns: dofs. Picks the potential of sheet s."""
        n = np.flatnonzero(self.dof[s] >= 0)
        return sparse.csr_matrix((np.ones(len(n)), (n, self.dof[s, n])), shape=(self.nn, self.ndof))

    def cavities(self, sheets, w):
        """Z (nf, nc, nc) per square and C' (nf, nc) per area of the cavities of a column of sheets."""
        nc = len(sheets) - 1
        z = np.zeros((len(w), nc, nc), complex)
        cap = np.zeros((len(w), nc), complex)
        for k in range(nc):
            a, c = self.layer[sheets[k]], self.layer[sheets[k + 1]]
            d = self.top[c] - self.bot[a]
            zs_a, zt_a = slab(w, self.sigma, self.thick[a])
            zs_c, zt_c = slab(w, self.sigma, self.thick[c])
            z[:, k, k] = 1j * w * MU * d + zs_a + zs_c
            if k + 1 < nc:
                z[:, k, k + 1] = z[:, k + 1, k] = -zt_c
            cap[:, k] = EPS * self.er * (1 - 1j * self.tand) / d
        return z, cap

    def system(self, hz):
        """Matrix factory: returns the list of (coefficients over frequency, real matrix)."""
        w = 2 * np.pi * np.asarray(hz, float)
        terms = []
        for sheets, k, mass in self.regions:
            z, cap = self.cavities(sheets, w)
            y = np.linalg.inv(z)
            d = [self.select(sheets[i]) - self.select(sheets[i + 1]) for i in range(len(sheets) - 1)]
            for i in range(len(d)):
                terms.append((1j * w * cap[:, i], (d[i].T @ sparse.diags(mass) @ d[i]).tocsr()))
                for j in range(i + 1):
                    m = d[i].T @ k @ d[j]
                    terms.append((y[:, i, j], (m if i == j else m + m.T).tocsr()))
        return terms

    def solve(self, hz, ports=None, ties=None, tie_z=None, extra=None):
        """Port impedance matrix (nf, np, np). Ports and ties default to those of the board.

        `tie_z(w)` is the series impedance of one tie (default: DC resistance of a barrel of its radius).
        `extra(w)` may return a list of (coefficients, matrix) in dof space to be added (for variants).
        """
        hz = np.asarray(hz, float)
        w = 2 * np.pi * hz
        ports = self.b["ports"] if ports is None else ports
        ties = self.b.get("ties", ()) if ties is None else ties
        rhs = np.zeros((self.ndof, len(ports)))
        for i, (x, y, la, lb) in enumerate(ports):
            n = self.node(x, y)
            rhs[self.dof[self.sheet_at(la, n), n], i] += 1
            rhs[self.dof[self.sheet_at(lb, n), n], i] -= 1
        terms = self.system(hz)
        if extra is not None:
            terms += extra(w)
        rows, cols, vals = [], [], []
        for x, y, la, lb, radius in ties:
            n = self.node(x, y)
            a, c = self.dof[self.sheet_at(la, n), n], self.dof[self.sheet_at(lb, n), n]
            length = abs(self.top[max(la, lb)] - self.bot[min(la, lb)])
            r = length / (self.sigma * np.pi * radius**2)
            zt = np.full(len(w), r, complex) if tie_z is None else tie_z(w, length, radius)
            inc = sparse.csr_matrix(([1.0, -1.0], ([0, 0], [a, c])), shape=(1, self.ndof))
            terms.append((1 / zt, (inc.T @ inc).tocsr()))
        keep = np.flatnonzero(self.free)
        reduced = [(c, m[keep][:, keep].tocsc()) for c, m in terms]
        b = rhs[keep]
        z = np.empty((len(hz), len(ports), len(ports)), complex)
        for f in range(len(hz)):
            a = reduced[0][0][f] * reduced[0][1]
            for c, m in reduced[1:]:
                a = a + c[f] * m
            x = splu(a.tocsc(), permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True}).solve(b.astype(complex))
            z[f] = b.T @ x
        return z


def cavity_series(a, b, d, ports, hz, r0, sigma=5.8e7, t=18e-6, er=4.0, tand=0.02, modes=400, static_modes=6000):
    """Analytic impedance of a rectangular plane pair with open edges and ring ports of radius r0.

    Z_ij = Zsq sum_mn e_m e_n f_mn(i) f_mn(j) J0(k_mn r0)^2 / (a b (k_mn^2 - k^2)),  k^2 = -j w C' Zsq.
    The sum is split into its static part (computed once with many modes plus the integral of its
    tail) and a remainder that falls as k_mn^-4.
    """
    from scipy.special import j0

    w = 2 * np.pi * np.asarray(hz, float)
    zs, _ = slab(w, sigma, t)
    zsq = 1j * w * MU * d + 2 * zs
    cap = EPS * er * (1 - 1j * tand) / d
    k2 = -1j * w * cap * zsq
    xy = np.asarray(ports, float)
    npt = len(xy)

    def block(m, n):
        """Modal factors (len(m), len(n), npt) with the Neumann weights, and k_mn^2."""
        fx = np.cos(np.outer(m, xy[:, 0]) * np.pi / a) * np.where(m == 0, 1.0, np.sqrt(2.0))[:, None]
        fy = np.cos(np.outer(n, xy[:, 1]) * np.pi / b) * np.where(n == 0, 1.0, np.sqrt(2.0))[:, None]
        kk = (m[:, None] * np.pi / a) ** 2 + (n[None, :] * np.pi / b) ** 2
        return fx, fy, kk

    # Static part with the ring factor, in strips of m to bound memory.
    static = np.zeros((npt, npt))
    mmax = static_modes
    nmax = int(static_modes * b / a)
    n = np.arange(nmax)
    for start in range(0, mmax, 256):
        m = np.arange(start, min(mmax, start + 256))
        fx, fy, kk = block(m, n)
        kk[kk == 0] = np.inf
        g = j0(np.sqrt(np.where(np.isfinite(kk), kk, 0.0)) * r0) ** 2 / kk
        static += np.einsum("mi,mj,mn,ni,nj->ij", fx, fx, g, fy, fy, optimize=True)
    static /= a * b
    # Tail of the self terms beyond the ellipse-free rectangle of modes: the strips kx > K or ky > K.
    # Mean of e_m e_n cos^2 cos^2 is 1, so sum/(ab) -> (1/pi^2) * integral over the quadrant outside.
    kcut = mmax * np.pi / a
    kend = max(2000.0 / r0, 4 * kcut)
    kr = np.arange(kcut, kend, 0.05 / r0)
    # Quadrant outside the square [0,K]^2, in polar form: angle outside it at radius k.
    outside = np.where(kr < kcut * np.sqrt(2), 2 * np.arccos(np.minimum(1.0, kcut / kr)), np.pi / 2)
    tail = np.trapezoid(j0(kr * r0) ** 2 / kr * outside, kr) / np.pi**2
    # Beyond kend the ring factor averages 1 / (pi k r0).
    tail += 1 / (2 * np.pi**2 * r0 * kend)
    static[np.arange(npt), np.arange(npt)] += tail
    # Dynamic remainder: k^2 / (k_mn^2 (k_mn^2 - k^2)), without the ring factor above the static cut.
    m, n = np.arange(modes), np.arange(int(modes * b / a) + 1)
    fx, fy, kk = block(m, n)
    ring = j0(np.sqrt(kk) * r0) ** 2
    kk[0, 0] = np.inf
    z = np.empty((len(w), npt, npt), complex)
    for f in range(len(w)):
        with np.errstate(invalid="ignore"):
            g = ring * k2[f] / (kk * (kk - k2[f]))
        g[0, 0] = 0.0
        dyn = np.einsum("mi,mj,mn,ni,nj->ij", fx, fx, g, fy, fy, optimize=True) / (a * b)
        z[f] = zsq[f] * (static + dyn - 1 / (a * b * k2[f]))
    return z
