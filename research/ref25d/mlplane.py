"""Exact 2.5D multilayer plane model on ONE conforming triangular mesh (numpy, scipy, shapely).

Unknowns: the potential V_k of every copper sheet at every mesh node under it.  In a triangle the
sheets present are k_1 .. k_m from top to bottom; between consecutive ones there is a cavity with
voltage v_i = V_ki - V_k(i+1) and sheet current K_i (on the lower face of k_i, returning on the
upper face of k_(i+1)):

    -grad v_i = (j w mu0 d_i + z11(k_i) + z11(k_(i+1))) K_i - z12(k_i) K_(i-1) - z12(k_(i+1)) K_(i+1)
    div K_i + j w eps_i (1 - j tand_i) / d_i  v_i = current injected between the two sheets

z11 = (g/sigma) coth(g t), z12 = (g/sigma) / sinh(g t), g = sqrt(j w mu0 sigma): a sheet carrying
current on both faces (exact 1D diffusion through the thickness; 1/(sigma t) each at DC).  With
P1 elements the element matrix is  (B' inv(Zcol) B) x K_T + (B' diag(Ycap) B) x M_T,  B the
difference matrix of the column, K_T and M_T the unit stiffness and mass of the triangle.

What that is and is not:
 * copper that faces nothing in a triangle carries no current there and gets no unknowns;
 * the net current of a column is zero (no field above the top sheet or below the bottom one);
 * an aperture joins the cavities above and below it (the column simply has one sheet less), the
   sheet edge lets current pass from one face to the other; fringing at edges is neglected;
 * a port, via or lumped branch is vertical: it joins equipotential discs (radius r) on two sheets
   at one (x, y).  A sheet it passes on the way stays unconnected, and is one (floating) potential
   over the disc: the rim of an anti-pad of the size of the disc.

Run this file for the self-check.  See README.md for use.
"""

import numpy as np
import scipy.sparse as sp
import shapely
from scipy.sparse.csgraph import connected_components
from scipy.linalg import qr
from scipy.sparse.linalg import splu
from scipy.spatial import Delaunay, cKDTree

MU0 = 4e-7 * np.pi
EPS0 = 8.8541878128e-12


def rings(r, h, ntheta):
    """Radii of the node rings around a disc of radius r: geometric, alternate rings turned half a
    step (near equilateral triangles), out to a node spacing of h.

    All nodes of a ring are equivalent, so a ring is an equipotential of the discrete field around
    the disc, and two consecutive rings are joined by 2 ntheta equal edges: the discrete conductance
    of a ring pair, g, is known exactly.  It is larger than the 2 pi / ln(q) of the annulus, so the
    first ring is drawn in by that much: the ring zone then has the resistance ln(last / r) / 2 pi
    of the annulus around the true disc.
    """
    q = 1 + np.sqrt(3) * np.pi / ntheta
    count = max(1, int(np.ceil(np.log(h * ntheta / (2 * np.pi * r)) / np.log(q))))
    a, a2 = np.array([1.0, 0.0]), np.array([np.cos(2 * np.pi / ntheta), np.sin(2 * np.pi / ntheta)])
    b, b2 = (q * np.array([np.cos(np.pi / ntheta), sign * np.sin(np.pi / ntheta)]) for sign in (1, -1))

    def cot(p, u, v):
        u, v = u - p, v - p
        return (u @ v) / abs(u[0] * v[1] - u[1] * v[0])

    g = ntheta * (cot(a2, a, b) + cot(b2, a, b))
    return r * np.exp(count * (2 * np.pi / g - np.log(q))) * q ** np.arange(count + 1)


def sheet_z(w, t, sigma, surface="coupled"):
    """(z11, z12) of a sheet, ohm per square: E on a face = z11 K(that face) + z12 K(other face)."""
    if surface == "none" or not sigma or not np.isfinite(sigma):
        return 0j, 0j
    g = np.sqrt(1j * w * MU0 * sigma)
    z11 = g / sigma / np.tanh(g * t)
    return z11, g / sigma / np.sinh(g * t) if surface == "coupled" and abs(g * t) < 300 else 0j


def signed_area(p):
    u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    return 0.5 * (u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])


def triangulate(shapes, spots, h, ntheta=32):
    """Delaunay mesh of the union of `shapes` (shapely) in which every outline is a chain of edges.

    spots = [(x, y, radius)]: node rings around each disc (see rings).  Returns points (N, 2) and
    triangles (T, 3).
    """
    union = shapely.unary_union(shapes)
    lines = shapely.unary_union([s.boundary for s in shapes])
    chunks, edges = [], []
    for part in shapely.get_parts(lines):
        c = np.asarray(part.coords)
        for p, q in zip(c[:-1], c[1:]):
            n = max(1, int(np.ceil(np.hypot(*(q - p)) / h - 1e-9)))
            s = p + np.linspace(0, 1, n + 1)[:, None] * (q - p)
            chunks.append(s)
            edges.append(np.hstack([s[:-1], s[1:]]))
    x0, y0, x1, y1 = union.bounds
    grid = np.concatenate(
        [
            np.column_stack([xs := np.arange(x0 + (j % 2) * h / 2, x1 + h, h), np.full(len(xs), y)])
            for j, y in enumerate(np.arange(y0, y1 + h, h * np.sqrt(3) / 2))
        ]
    )
    keep = shapely.contains_xy(union, grid[:, 0], grid[:, 1])
    keep[keep] = shapely.distance(shapely.points(grid[keep]), lines) > 0.5 * h
    grid = grid[keep]
    for x, y, r in spots:
        radii = rings(r, h, ntheta)
        clear = radii[-1] + 0.6 * h
        room = shapely.distance(shapely.Point(x, y), lines)
        assert room > clear, f"contact at ({x}, {y}) is {room:.2e} m from an outline, needs {clear:.2e}: lower h"
        grid = grid[np.hypot(grid[:, 0] - x, grid[:, 1] - y) > clear]
        for j, rad in enumerate(radii):
            u = (np.arange(ntheta) + 0.5 * (j % 2)) * 2 * np.pi / ntheta
            chunks.append(np.column_stack([x + rad * np.cos(u), y + rad * np.sin(u)]))
        chunks.append(np.array([[x, y]]))
    pts = np.unique(np.round(np.concatenate(chunks + [grid]), 10), axis=0)
    tri = Delaunay(pts).simplices
    p = pts[tri]
    area = signed_area(p)
    c = p.mean(1)
    tri = tri[shapely.contains_xy(union, c[:, 0], c[:, 1]) & (abs(area) > 1e-6 * h * h)]
    tree = cKDTree(pts)
    e = np.concatenate(edges)
    i, j = tree.query(e[:, :2])[1], tree.query(e[:, 2:])[1]
    have = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    lost = ~np.isin(np.minimum(i, j) * len(pts) + np.maximum(i, j), have[:, 0] * len(pts) + have[:, 1])
    assert not lost.any(), f"{lost.sum()} outline edges are not mesh edges (outlines closer than h?): lower h"
    return pts, tri


class Board:
    """Stack, sheets, contacts.  Build top to bottom: copper, dielectric, copper, ...  (SI units)."""

    def __init__(self):
        self.layers = []  # (name, thickness, conductivity)
        self.gaps = []  # below copper layer i: (thickness, er, tand)
        self.sheets = []  # (layer index, shapely geometry)
        self.contacts = []  # (x, y, radius, sheet)
        self.ports = []  # (name, contact +, contact -)
        self.branches = []  # (contact, contact, z(w) or None for an ideal tie)

    def copper(self, name, t, sigma=5.8e7):
        self.layers.append((name, t, sigma))

    def dielectric(self, d, er, tand=0.0):
        self.gaps.append((d, er, tand))

    def sheet(self, layer, shape):
        self.sheets.append(([n for n, _, _ in self.layers].index(layer), shape))
        return len(self.sheets) - 1

    def _contact(self, x, y, r, sheet):
        self.contacts.append((x, y, r, sheet))
        return len(self.contacts) - 1

    def port(self, name, x, y, r, plus, minus):
        """Current source from sheet `minus` to sheet `plus` at (x, y), discs of radius r."""
        self.ports.append((name, self._contact(x, y, r, plus), self._contact(x, y, r, minus)))

    def branch(self, x, y, r, a, b, z=None):
        """Via or lumped part between sheets a and b at (x, y): z(w) ohm, or None for an ideal tie."""
        self.branches.append((self._contact(x, y, r, a), self._contact(x, y, r, b), z))

    def solve(self, freqs, h, ntheta=32, mass="consistent", surface="coupled", mesh=None, info=None, deflate=True):
        """Z (F, P, P) between the ports.  mass: consistent | lumped | mixed (their mean);
        surface: coupled (two-sided sheets) | decoupled (z12 = 0) | none (no conductor loss);
        deflate=False solves the plain nodal system (wrong below about 1 MHz, see below)."""
        assert len(self.gaps) == len(self.layers) - 1, "stack must be copper, dielectric, ..., copper"
        shapes = [s for _, s in self.sheets]
        pts, tri = mesh or triangulate(shapes, sorted({c[:3] for c in self.contacts}), h, ntheta)
        p = pts[tri]
        cen = p.mean(1)
        inside = np.array([shapely.contains_xy(s, cen[:, 0], cen[:, 1]) for s in shapes])
        order = sorted(range(len(shapes)), key=lambda s: self.sheets[s][0])
        for lay in range(len(self.layers)):
            on = [s for s in order if self.sheets[s][0] == lay]
            assert inside[on].sum(0).max(initial=0) <= 1, "two sheets of one layer overlap"
        code = (inside[order] * (1 << np.arange(len(order)))[:, None]).sum(0)

        bx = np.roll(p[:, :, 1], -1, 1) - np.roll(p[:, :, 1], 1, 1)
        cx = np.roll(p[:, :, 0], 1, 1) - np.roll(p[:, :, 0], -1, 1)
        area = abs(signed_area(p))
        stiff = (bx[:, :, None] * bx[:, None, :] + cx[:, :, None] * cx[:, None, :]) / (4 * area[:, None, None])
        full, lump = (1 + np.eye(3)) / 12, np.eye(3) / 3
        unit = {"consistent": full, "lumped": lump, "mixed": (full + lump) / 2}[mass]
        masses = area[:, None, None] * unit

        types = [(c, [order[i] for i in range(len(order)) if c >> i & 1]) for c in np.unique(code)]
        types = [(c, members) for c, members in types if len(members) > 1]
        dof = -np.ones((len(shapes), len(pts)), int)
        for c, members in types:
            for s in members:
                dof[s, tri[code == c]] = 0
        dof[dof == 0] = np.arange((dof == 0).sum())
        count = dof.max() + 1

        rows, cols, kv, mv, cid, base = [], [], [], [], [], 0
        for c, members in types:
            sel = code == c
            for a, sa in enumerate(members):
                for b, sb in enumerate(members):
                    rows.append(np.broadcast_to(dof[sa][tri[sel]][:, :, None], (sel.sum(), 3, 3)).ravel())
                    cols.append(np.broadcast_to(dof[sb][tri[sel]][:, None, :], (sel.sum(), 3, 3)).ravel())
                    kv.append(stiff[sel].ravel())
                    mv.append(masses[sel].ravel())
                    cid.append(np.full(sel.sum() * 9, base + a * len(members) + b))
            base += len(members) ** 2

        # A sheet between the two ends of a port or branch is not connected to it, but the rim of its
        # anti-pad is one potential: its nodes in the disc are tied to each other.  Left free, the two
        # cavities would be coupled through the disc even with the port open (v1 + v2 fixed on it).
        contacts = list(self.contacts)
        for a, b in [p[1:] for p in self.ports] + [p[:2] for p in self.branches]:
            x, y, r, sa = self.contacts[a]
            low, high = sorted((self.sheets[sa][0], self.sheets[self.contacts[b][3]][0]))
            contacts += [(x, y, r, s) for s, (lay, shape) in enumerate(self.sheets) if low < lay < high and shape.contains(shapely.Point(x, y))]

        def spot(k):
            x, y, r, s = contacts[k]
            near = np.flatnonzero(np.hypot(pts[:, 0] - x, pts[:, 1] - y) <= rings(r, h, ntheta)[0] * (1 + 1e-6))
            found = dof[s, near]
            assert len(found) and (found >= 0).all(), f"contact {contacts[k]} is on copper that faces nothing"
            return found

        discs = [spot(k) for k in range(len(contacts))]
        ties = [(d[0], other) for d in discs for other in d[1:]]
        ties += [(discs[a][0], discs[b][0]) for a, b, z in self.branches if z is None]
        ta, tb = np.array(ties, int).reshape(-1, 2).T
        merged = connected_components(sp.coo_matrix((np.ones(len(ta)), (ta, tb)), shape=(count, count)))[1]
        lumped = [(merged[discs[a][0]], merged[discs[b][0]], z) for a, b, z in self.branches if z is not None]
        for n, (a, b, _) in enumerate(lumped):
            rows.append(np.array([a, b, a, b]))
            cols.append(np.array([a, b, b, a]))
            kv.append(np.array([1.0, 1.0, -1.0, -1.0]))
            mv.append(np.zeros(4))
            cid.append(np.full(4, base + n))
        rows, cols = merged[np.concatenate(rows[: len(rows) - len(lumped)])], merged[np.concatenate(cols[: len(cols) - len(lumped)])]
        if lumped:
            rows = np.concatenate([rows] + [np.array([a, b, a, b]) for a, b, _ in lumped])
            cols = np.concatenate([cols] + [np.array([a, b, b, a]) for a, b, _ in lumped])
        kv, mv, cid = np.concatenate(kv), np.concatenate(mv), np.concatenate(cid)
        size = merged.max() + 1

        # Only differences between the sheets of a column enter, so one potential is arbitrary at
        # every mesh node (at every tied disc: one for the whole disc).  Ground one unknown in each.
        node = np.empty(count, int)
        for s in range(len(shapes)):
            node[dof[s, dof[s] >= 0]] = np.flatnonzero(dof[s] >= 0)
        pairs = [(d[0], other) for d in discs for other in d[1:]]
        na, nb = node[np.array(pairs, int).reshape(-1, 2)].T
        cell = connected_components(sp.coo_matrix((np.ones(len(na)), (na, nb)), shape=(len(pts),) * 2))[1]
        triple = np.unique(np.column_stack([cell[node], merged, node]), axis=0)
        pair, cover = np.unique(triple[:, :2], axis=0, return_counts=True)
        extent = np.bincount(np.unique(triple[:, [0, 2]], axis=0)[:, 0], minlength=cell.max() + 1)
        whole = pair[cover == extent[pair[:, 0]]]
        cells, first = np.unique(whole[:, 0], return_index=True)
        assert len(cells) == (extent > 0).sum(), "discs of different sheets overlap without one covering the other"
        free = np.ones(size, bool)
        free[whole[first, 1]] = False
        index = np.where(free, np.cumsum(free) - 1, -1)
        rhs = np.zeros((free.sum(), len(self.ports)), complex)
        for n, (name, a, b) in enumerate(self.ports):
            a, b = merged[discs[a][0]], merged[discs[b][0]]
            assert a != b, f"port {name} is shorted"
            for end, sign in ((a, 1), (b, -1)):
                if free[end]:
                    rhs[index[end], n] = sign
        live = free[rows] & free[cols]
        key, inverse = np.unique(index[cols[live]] * len(rhs) + index[rows[live]], return_inverse=True)
        pointer = np.searchsorted(key // len(rhs), np.arange(len(rhs) + 1))
        kv, mv, cid = kv[live], mv[live], cid[live]

        # A potential that is constant on every conductor (a sheet, with what is tied to it) has no
        # gradient, so only the capacitances and the lumped branches see it: the stiffness S does not.
        # In floating point S times such a vector is not zero but 1e-16 |S|, which the solve divides
        # by (w C)^2: ohms of error between two cavities at 10 kHz.  So these vectors N are taken out:
        # x = y + N a with y = 0 at one root unknown per vector, and the equations of the roots replaced
        # by N' (A x - b) = 0, in which S N = 0 and N' S = 0 are used exactly.  With W = (A - S) N:
        #     [Aoo  Wo  ] [yo]   [bo  ]
        #     [Wo'  N' W] [a ] = [N' b]      (o: all unknowns but the roots; complex symmetric)
        modes, roots = np.zeros((len(rhs), 0)), np.zeros(0, int)
        if deflate:
            links = [merged[dof[s][tri[code == c]]][:, pair] for c, members in types for s in members for pair in ([0, 1], [1, 2])]
            la, lb = np.concatenate(links).T
            label = connected_components(sp.coo_matrix((np.ones(len(la)), (la, lb)), shape=(size, size)))[1]
            home = np.empty(size, int)
            home[merged] = cell[node]
            pinned = np.zeros(cell.max() + 1, int)
            pinned[whole[first, 0]] = label[whole[first, 1]]
            if label.max() < 200:
                every = np.arange(size)
                lift = np.zeros((size, label.max() + 1))
                lift[every, label] += 1.0
                lift[every, pinned[home]] -= 1.0  # the potential of a node is that above its grounded unknown
                lift = lift[free]
                val, vec = np.linalg.eigh(lift.T @ lift)
                modes = lift @ vec[:, val > 1e-9 * max(val.max(), 1e-300)]
                roots = qr(modes.T, mode="r", pivoting=True)[1][: modes.shape[1]]
        others = np.ones(len(rhs), bool)
        others[roots] = False
        inner = others[key % len(rhs)] & others[key // len(rhs)]  # entries of Aoo
        load = rhs * others[:, None]
        load[roots] = modes.T @ rhs
        lumped_ids = base

        def column(w, members):
            lay = [self.sheets[s][0] for s in members]
            z = [sheet_z(w, *self.layers[k][1:], surface) for k in lay]
            m = len(members)
            zz, yc = np.zeros((m - 1, m - 1), complex), np.zeros(m - 1, complex)
            for i in range(m - 1):
                d = stiffness = 0.0
                for k in range(lay[i], lay[i + 1]):
                    dd, er, tand = self.gaps[k]
                    dd += self.layers[k][1] if k > lay[i] else 0.0  # a copper layer absent here: resin
                    d += dd
                    stiffness += dd / (EPS0 * er * (1 - 1j * tand))
                zz[i, i] = 1j * w * MU0 * d + z[i][0] + z[i + 1][0]
                if i:
                    zz[i, i - 1] = zz[i - 1, i] = -z[i][1]
                yc[i] = 1j * w / stiffness
            b = np.eye(m - 1, m) - np.eye(m - 1, m, 1)
            return (b.T @ np.linalg.inv(zz) @ b).ravel(), (b.T @ (yc[:, None] * b)).ravel()

        if info is not None:
            info.update(nodes=len(pts), triangles=len(tri), unknowns=len(rhs), columns=[m for _, m in types], deflated=modes.shape[1])
        out = np.empty((len(freqs), len(self.ports), len(self.ports)), complex)

        def csc(data, mask=1.0):
            value = np.bincount(inverse, data.real, len(key)) + 1j * np.bincount(inverse, data.imag, len(key))
            return sp.csc_matrix((value * mask, key % len(rhs), pointer), shape=(len(rhs),) * 2)

        for n, w in enumerate(2 * np.pi * np.asarray(freqs, float)):
            parts = [column(w, members) for _, members in types]
            ck = np.concatenate([a for a, _ in parts] + [np.atleast_1d(1 / z(w)) for _, _, z in lumped])[cid]
            cm = np.concatenate([b for _, b in parts] + [np.zeros(len(lumped))])[cid]
            matrix, scale = csc(ck * kv + cm * mv, inner), 1.0
            if len(roots):
                border = csc(cm * mv + np.where(cid >= lumped_ids, ck * kv, 0)) @ modes
                corner = modes.T @ border
                scale = np.sqrt(abs(matrix.data).max() / abs(corner).max())  # a = scale a': entries of one size
                edge = sp.csc_matrix((border * others[:, None] * scale).T)
                place = sp.csc_matrix((np.ones(len(roots)), (roots, np.arange(len(roots)))), shape=(len(rhs), len(roots)))
                matrix = matrix + place @ edge + (place @ edge).T + place @ sp.csc_matrix(corner * scale**2) @ place.T
            lu = splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01, options=dict(SymmetricMode=True))
            x = lu.solve(load * np.where(others, 1.0, scale)[:, None])
            out[n] = rhs.T @ (x * others[:, None] + modes @ (scale * x[roots]))
        return out


def connect(z, keep, links=(), loads=()):
    """Close ports of Z (F, N, N) and return Z between the ports `keep`.

    links = [(a, b, zl)]: the + terminals of ports a and b are joined through zl (a via between two
    sheets; their - terminals must be one node).  loads = [(k, zl)]: port k is closed on zl.
    zl in ohm, a number or an array over frequency.
    """
    n, m = z.shape[1], len(links) + len(loads)
    t, zd = np.zeros((n, m)), np.zeros((len(z), m), complex)
    for c, (a, b, zl) in enumerate(links):
        t[a, c], t[b, c], zd[:, c] = -1.0, 1.0, zl
    for c, (k, zl) in enumerate(loads, len(links)):
        t[k, c], zd[:, c] = 1.0, zl
    s = np.eye(n)[:, list(keep)]
    zt = z @ t
    inner = t.T @ zt + zd[:, :, None] * np.eye(m)
    return s.T @ z @ s - s.T @ zt @ np.linalg.solve(inner, np.swapaxes(zt, 1, 2) @ s)


if __name__ == "__main__":
    from cavity import zcavity

    f = np.array([1e6, 1e8, 1.5e9])
    box = shapely.box(0, 0, 0.02, 0.012)
    spots = [(0.005, 0.004), (0.014, 0.008), (0.010, 0.005)]

    def plate(tie):
        b = Board()
        b.copper("A", 18e-6)
        b.dielectric(1e-4, 4.0, 0.02)
        b.copper("B", 18e-6)
        top, bottom = b.sheet("A", box), b.sheet("B", box)
        for n, (x, y) in enumerate(spots[: 2 if tie else 3]):
            b.port(f"P{n + 1}", x, y, 1e-4, top, bottom)
        if tie:
            b.branch(*spots[2], 1e-4, top, bottom, lambda w: 1e-3 + 1j * w * 1e-10)
        return b.solve(f, 4e-4, ntheta=16)

    z3 = plate(False)
    exact = zcavity(f, 0.02, 0.012, 1e-4, 4.0, 0.02, [(x, y, 1e-4) for x, y in spots], (18e-6, 18e-6), (5.8e7, 5.8e7))
    err = abs(z3 - exact).max((1, 2)) / abs(exact).max((1, 2))
    print("FEM against the series, 20 x 12 mm plate, h = 0.4 mm, 16 nodes a ring:", err)
    assert err.max() < 0.03, err
    closed = connect(z3, [0, 1], loads=[(2, 1e-3 + 2j * np.pi * f * 1e-10)])
    err = abs(plate(True) - closed).max() / abs(closed).max()
    print("lumped branch inside the mesh against the same load applied to the 3-port:", err)
    assert err < 1e-6, err

    # Three sheets (two coupled cavities), ports between different pairs of sheets: zstack.
    from cavity import zstack

    stack = [(18e-6, 5.8e7), (35e-6, 5.8e7), (18e-6, 5.8e7)]
    gaps = [(1e-4, 4.0, 0.02), (2e-4, 3.5, 0.01)]
    ends = [(0, 1), (1, 2), (0, 2), (2, 1)]
    where = spots + [spots[0]]
    b = Board()
    for n, (t, sigma) in enumerate(stack):
        if n:
            b.dielectric(*gaps[n - 1])
        b.copper(f"L{n}", t, sigma)
    sheets = [b.sheet(f"L{n}", box) for n in range(3)]
    for n, ((x, y), (plus, minus)) in enumerate(zip(where, ends)):
        b.port(f"P{n + 1}", x, y, 1e-4, sheets[plus], sheets[minus])
    z4 = b.solve(f, 4e-4, ntheta=16)
    exact = zstack(f, 0.02, 0.012, stack, gaps, [(x, y, 1e-4, *e) for (x, y), e in zip(where, ends)])
    err = abs(z4 - exact).max((1, 2)) / abs(exact).max((1, 2))
    print("three sheets, ports between sheets 0-1, 1-2, 0-2 and 2-1, against the stack series:", err)
    assert err.max() < 0.03, err
    print("ok")
