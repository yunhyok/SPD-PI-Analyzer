"""Unit-level harness: DC sheet resistance (squares, unit sheet conductance) between lands on the program mesh.

Sheet() reproduces what pi_analyzer.mesh.planar does with a refinable graph (graph.seeds is not None) for a
sheet without holes: triangulate(outline, pitch, xy, seeds, 1.25 * lands), the tie of every vertex inside a
land, the grouping of lands that share a vertex, wells(), the extra self-term edges, and the series squares.
The package is imported from an unmodified copy (base/), nothing is written to the repository.

Options for the candidates:
  ring=(n, q, count)   explicit land: n vertices on the land circle (tied by the program's own rule) and
                       `count` graded rings of n vertices at radius a q^k, staggered          (candidate b)
  rule="wells" | "none" | "old"   v0.4.0 rule, no rule, v0.3.0 rule (0.35 sqrt(mass / pi), ties inside the land)
"""

from __future__ import annotations

import sys
import time
from math import pi
from pathlib import Path

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE / "base"))
from pi_analyzer import adapt  # noqa: E402
from pi_analyzer.mesh import triangulate, wells  # noqa: E402

import types  # noqa: E402

# the same wells() with the switch FIT (image distance fit on / off); its relative imports go to base/
variant_mesh = types.ModuleType("variant_mesh")
exec(compile((HERE / "variant" / "pi_analyzer" / "mesh.py").read_text().replace("from .", "from pi_analyzer."),
             "variant/pi_analyzer/mesh.py", "exec"), variant_mesh.__dict__)
variant_mesh.FIT = False


def dipoles(points, faces, pins, lands, cap=0.6):
    """Candidate c7: the polarisability of an equipotential land that the mesh holds as one vertex.

    A disc of radius a at one potential answers a uniform field E with the dipole 2 pi a^2 E. The same dipole
    comes from c B^T B in the stiffness, B = the mean gradient over the faces around the vertex (2 x n) and
    c = 2 pi a^2 / (1 - f), f = pi a^2 / area of those faces (the field inside a disc-like inclusion is weaker
    than outside by 1 - f: Maxwell Garnett). Returns the sparse term to add to the stiffness.
    """
    n = len(points)
    x, y = points[faces][..., 0], points[faces][..., 1]
    # area * gradient of the hat function of every corner
    gx = 0.5 * (np.roll(y, -1, axis=1) - np.roll(y, 1, axis=1))
    gy = 0.5 * (np.roll(x, 1, axis=1) - np.roll(x, -1, axis=1))
    area = 0.5 * abs((x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0]))
    term = sparse.csr_matrix((n, n))
    for p, a in zip(pins, lands):
        around = np.flatnonzero((faces == p).any(axis=1))
        star = area[around].sum()
        f = min(cap, pi * a * a / star)
        c = 2 * pi * a * a / (1 - f)
        cols = faces[around].ravel()
        b = sparse.csr_matrix((np.r_[gx[around].ravel(), gy[around].ravel()] / star,
                               (np.r_[np.zeros(len(cols), int), np.ones(len(cols), int)], np.r_[cols, cols])), shape=(2, n))
        term = term + c * (b.T @ b)
    return term

DISC = np.column_stack((np.cos(np.linspace(0, 2 * pi, 361)[:-1]), np.sin(np.linspace(0, 2 * pi, 361)[:-1])))


def disc(radius):
    return sh.Polygon(radius * DISC)


def half(radius):
    """Upper half disc, open (insulating) diameter on y = 0."""
    return sh.Polygon(radius * DISC[:181])


def quarter(radius):
    """First quadrant of the disc, open edges on x = 0 and y = 0."""
    return sh.Polygon(np.vstack(((0.0, 0.0), radius * DISC[:91])))


def arc(radius):
    return lambda points: np.linalg.norm(points, axis=1) > radius * (1 - 1e-6)


def ring_points(polygon, contacts, lands, n, q, count, phase=0.0, inset=1e-7):
    """Vertices of explicit lands: ring 0 on the land circle, then `count` rings at a q^k, staggered.

    A ring vertex is dropped outside the copper, next to an edge, inside another land (rings k > 0) and where
    it would crowd a vertex of a finer ring. Where a ring crosses the copper edge it gets a vertex on the edge.
    """
    edge = polygon.boundary
    cand = []
    for index, (c, a) in enumerate(zip(contacts, lands)):
        for k in range(count + 1):
            r = a * (1 - inset) * q**k
            step = 2 * pi * r / n
            t = phase + (np.arange(n) + 0.5 * (k % 2)) * 2 * pi / n
            p = c + r * np.column_stack((np.cos(t), np.sin(t)))
            p = p[sh.contains_xy(polygon, *p.T)]
            if len(p):
                p = p[sh.distance(sh.points(p), edge) > 0.35 * step]
            cut = sh.get_coordinates(edge.intersection(sh.Point(*c).buffer(r, quad_segs=max(8, n)).exterior))
            cut = cut.reshape(-1, 2)
            cand += [(step, k, index, *xy) for xy in (np.vstack((cut, p)) if len(cut) else p)]
    if not cand:
        return np.empty((0, 2))
    cand = np.array(sorted(cand))
    tree = cKDTree(contacts)
    keep = np.ones(len(cand), bool)
    for i, near in enumerate(tree.query_ball_point(cand[:, 3:], lands.max())):
        near = [j for j in near if j != int(cand[i, 2])]
        if near and cand[i, 1] > 0:
            d = np.linalg.norm(contacts[near] - cand[i, 3:], axis=1)
            keep[i] = not (d < 1.02 * lands[near]).any()
    cand = cand[keep]
    kept = np.empty((0, 2))
    steps = cand[:, 0]
    start = 0
    while start < len(cand):
        stop = np.searchsorted(steps, steps[start] * (1 + 1e-9), side="right")
        block = cand[start:stop, 3:]
        if len(kept):
            block = block[cKDTree(kept).query(block)[0] > 0.55 * steps[start]]
        good = []
        for p in block:
            if not good or np.linalg.norm(np.array(good) - p, axis=1).min() > 0.45 * steps[start]:
                good.append(p)
        if good:
            kept = np.vstack((kept, good))
        start = stop
    return kept


def ringed(polygon, pitch, contacts, seeds, clear, spec, tri=triangulate):
    """triangulate() with explicit lands. Ring vertices are passed as given vertices that clear nothing."""
    n, q, count = spec[:3]
    lands = clear / 1.25
    extra = ring_points(polygon, contacts, lands, n, q, count, *spec[3:])
    reach = np.maximum(clear, 1.12 * lands * q**count)
    points, faces, areas, pins = tri(
        polygon, pitch, np.vstack((contacts, extra)), seeds, np.r_[reach, np.zeros(len(extra))]
    )
    return points, faces, areas, pins[: len(contacts)]


class Sheet:
    def __init__(self, shape, pitch, contacts, lands, seeds=None, rule="wells", ring=None, rings=3, dipole=False):
        start = time.perf_counter()
        contacts = np.atleast_2d(np.asarray(contacts, float))
        lands = np.atleast_1d(np.asarray(lands, float)).copy()
        if rule == "old":
            points, faces, areas, pins = triangulate(shape, pitch, contacts)
        elif ring is None:
            points, faces, areas, pins = triangulate(shape, pitch, contacts, seeds, 1.25 * lands)
        else:
            points, faces, areas, pins = ringed(shape, pitch, contacts, seeds, 1.25 * lands, ring)
        n = len(points)
        corners = points[faces]
        e = np.roll(corners, -1, axis=1) - corners
        cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
        ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
        tied = cKDTree(points).query_ball_point(points[pins], lands)
        # graph.tie of every vertex in a land, then the groups of lands whose pins share a root
        rows = np.concatenate([np.full(len(row), p) for p, row in zip(pins, tied)])
        cols = np.concatenate([np.asarray(row, int) for row in tied])
        link = sparse.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
        _, root = connected_components(link, directed=False)
        self.covered = np.zeros(n, bool)
        count = len(pins)
        hub_of = np.arange(count)
        if rule == "old":
            mass = np.bincount(faces.ravel(), np.repeat(areas / 3, 3), minlength=n)
            mass *= shape.area / mass.sum()
            squares = np.array([np.log(max(1.0, 0.35 * np.sqrt(mass[p] / pi) / a)) / (2 * pi) for p, a in zip(pins, lands)])
            extra = (np.empty(0, int), np.empty(0, int), np.empty(0))
            hubs = np.arange(count)
        else:
            groups = {}
            for index, p in enumerate(pins):
                groups.setdefault(root[p], []).append(index)
            hubs = []
            tied = list(tied)
            for group in groups.values():
                hub = max(group, key=lands.__getitem__)
                hubs.append(hub)
                hub_of[group] = hub
                if len(group) > 1:
                    discs = sh.buffer(sh.points(points[pins[group]]), lands[group])
                    lands[hub] = np.sqrt(sh.union_all(discs).area / pi)
                    tied[hub] = sorted(set().union(*(tied[k] for k in group)))
            hubs = np.array(hubs)
            if rule in ("wells", "plain"):  # "plain": wells() without the fit of the image distance
                squares_h, extra, self.covered = (wells if rule == "wells" else variant_mesh.wells)(
                    points, ia, ib, cot.ravel(), pins[hubs], lands[hubs], [tied[k] for k in hubs], 1.0, rings
                )
            else:
                squares_h = np.zeros(len(hubs))
                extra = (np.empty(0, int), np.empty(0, int), np.empty(0))
            squares = np.zeros(count)
            squares[hubs] = squares_h
        self.extra_edges = len(extra[0])
        w = sparse.coo_matrix((np.r_[cot.ravel(), extra[2]], (np.r_[ia, extra[0]], np.r_[ib, extra[1]])), shape=(n, n)).tocsr()
        w = w + w.T
        lap = (sparse.diags(np.asarray(w.sum(axis=1)).ravel()) - w).tocsr()
        if dipole:
            single = [k for k in hubs if len(tied[k]) == 1]
            lap = (lap + dipoles(points, faces, pins[single], lands[single], dipole if dipole is not True else 0.6)).tocsr()
        keep, node = np.unique(root, return_inverse=True)
        project = sparse.csr_matrix((np.ones(n), (np.arange(n), node)), shape=(n, len(keep)))
        self.matrix = (project.T @ lap @ project).tocsc()
        self.points, self.faces, self.areas, self.cot, self.pins = points, faces, areas, cot, pins
        self.node, self.hub_of, self.hubs = node, hub_of, hubs
        self.squares = squares
        self.lands, self.tied = lands, tied
        self.vertices, self.cells = n, len(faces)
        self.build_time = time.perf_counter() - start

    def impedance(self, grounded=None):
        """Z between the contacts (hub contacts stand for their group), and the vertex voltages of unit drives."""
        m = self.matrix.shape[0]
        ports = self.node[self.pins]
        free = np.ones(m, bool)
        if grounded is None:
            free[-1 if ports[0] != m - 1 else 0] = False
        else:
            free[np.unique(self.node[grounded(self.points)])] = False
        rhs = np.zeros((m, len(ports)))
        rhs[ports, np.arange(len(ports))] = 1.0
        v = np.zeros((m, len(ports)))
        v[free] = splu(self.matrix[free][:, free].tocsc()).solve(rhs[free])
        # lands of one group are one node: the series squares of the hub belong to all of them
        same = self.hub_of[:, None] == self.hub_of[None, :]
        z = v[ports] + np.where(same, self.squares[self.hub_of][:, None], 0.0)
        return z, v[self.node]


def loop(z, i, j):
    return z[i, i] + z[j, j] - z[i, j] - z[j, i]


def laplacian(sheet):
    """Plain P1 stiffness of the sheet's mesh: no ties, no contact rule."""
    n = sheet.vertices
    ia, ib = np.roll(sheet.faces, -1, axis=1).ravel(), np.roll(sheet.faces, 1, axis=1).ravel()
    w = sparse.coo_matrix((sheet.cot.ravel(), (ia, ib)), shape=(n, n)).tocsr()
    w = w + w.T
    return (sparse.diags(np.asarray(w.sum(axis=1)).ravel()) - w).tocsr()


def refine_run(shape, pitch, contacts, lands, grounded, tolerance=0.02, passes=4, drives=None, post=None, **kw):
    """The refinement loop of reduce.refined on the DC fields of the contacts (or of the given drive columns).

    Yields (step, sheet, z, change, done) for every mesh, with the program's indicator, marking, bisection
    and stopping rule (adapt.indicators / mark / bisect / settled) and its cell budget.
    """
    seeds, last, cells, changes = None, None, [], [None]
    for step in range(passes + 1):
        sheet = Sheet(shape, pitch, contacts, lands, seeds=seeds, **kw)
        cells.append(sheet.cells)
        z, volts = sheet.impedance(grounded)
        if post is not None:
            # a candidate rule: a correction of the land impedances and the vertices it models itself
            dz, inside = post(sheet)
            z = z + dz
            sheet.covered = np.zeros(sheet.vertices, bool)
            sheet.covered[inside] = True
        if drives is not None:
            zd = drives.T @ z @ drives
            volts = volts @ drives
        else:
            zd = z
        done = False
        if last is not None:
            changes.append(float(np.linalg.norm(zd - last) / np.linalg.norm(zd)))
            done = adapt.settled(cells, changes, tolerance)
        yield step, sheet, z, changes[-1], done
        if done or step == passes:
            break
        last = zd
        energy = np.maximum(abs(np.diag(zd)), 1e-300)
        mesh = (sheet.points, sheet.faces, sheet.cot, np.ones(sheet.cells), None, None, 1.0, sheet.covered[sheet.faces].any(axis=1))
        store = {} if seeds is None else {0: seeds}
        grown = adapt.refine(store, [mesh], [volts], [1.0 / energy])
        if not grown or sheet.cells + 2 * grown > max(4 * cells[0], cells[0] + 20000):
            break
        seeds = store[0]
