"""Two-sided P1 bounds of the effective sheet conductance of a perforated sheet (research only).

A rectangle [0, W] x [0, H] of unit sheet conductance with insulating holes. Current along x.
  primal: u = 0 on the left edge, 1 on the right edge, natural on the other edges and the hole rims.
          Dirichlet energy = conductance of the sample, an UPPER bound on a conforming P1 mesh.
  dual:   stream function s = 0 on the bottom edge, 1 on the top edge, constant on every hole rim
          (0 or 1 if the hole touches the bottom or the top edge), natural on the left and right edges.
          Dirichlet energy = resistance for unit current, an UPPER bound, so 1 / energy is a LOWER
          bound of the conductance. (Keller's interchange of the two phases in two dimensions.)
Both bounds hold for the polygonal holes that are meshed (regular n-gons of the area of the circle).
The mesher is Shewchuk's Triangle, used here for research comparisons only.
"""

from __future__ import annotations

import sys
from math import pi

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import splu

sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/verify-fem/pylib")
import triangle  # noqa: E402


def ngon(x, y, r, n, phase=0.0, preserve=True):
    """Regular n-gon; with `preserve` it has the area of the circle of radius r."""
    rp = r * np.sqrt(2 * pi / (n * np.sin(2 * pi / n))) if preserve else r
    t = phase + np.arange(n) * 2 * pi / n
    return sh.Polygon(np.column_stack((x + rp * np.cos(t), y + rp * np.sin(t))))


def domain(w, h, holes, n=64, phase=None):
    """Box minus the holes. The default phase puts an edge midpoint of every n-gon on the axes through its
    centre, so that a hole centred on an edge of the box is cut at a right angle (no sliver for the mesher)."""
    box = sh.box(0, 0, w, h)
    if not len(holes):
        return box
    phase = pi / n if phase is None else phase
    cut = box.difference(sh.union_all([ngon(x, y, r, n, phase) for x, y, r in holes]))
    return sh.set_precision(cut, 1e-12 * max(w, h))


def mesh_polygon(poly, size, min_angle=30, sizing=None, passes=10, extra=None):
    """Quality mesh of a (multi)polygon. Lengths are scaled so that Triangle's decimal area switch works."""
    parts = list(sh.get_parts(poly))
    scale = 1.0 / max(poly.bounds[2] - poly.bounds[0], poly.bounds[3] - poly.bounds[1])
    verts, segs, holes = [], [], []
    for part in parts:
        for k, ring in enumerate([part.exterior, *part.interiors]):
            xy = np.asarray(ring.coords)[:-1] * scale
            base, m = len(verts), len(xy)
            verts.extend(xy)
            segs.extend((base + i, base + (i + 1) % m) for i in range(m))
            if k:
                holes.append(np.asarray(sh.Polygon(ring).representative_point().coords)[0] * scale)
    # Triangle fills the convex hull of the segments unless a hole seed is given: seed the gaps too.
    hull = sh.box(*poly.bounds).difference(poly)
    for gap in sh.get_parts(hull):
        if gap.area > 1e-14 * poly.area and not any(sh.Polygon(r).contains(gap.representative_point())
                                                     for p in parts for r in p.interiors):
            holes.append(np.asarray(gap.representative_point().coords)[0] * scale)
    if extra is not None and len(extra):
        verts.extend(np.asarray(extra) * scale)
    data = {"vertices": np.asarray(verts, float), "segments": np.asarray(segs, int)}
    if holes:
        data["holes"] = np.asarray(holes, float)
    out = triangle.triangulate(data, f"pq{min_angle}a{0.433 * (size * scale) ** 2:.14f}")
    if sizing is not None:
        for _ in range(passes):
            c = out["vertices"][out["triangles"]]
            u, v = c[:, 1] - c[:, 0], c[:, 2] - c[:, 0]
            area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
            target = 0.433 * (sizing(c.mean(axis=1) / scale) * scale) ** 2
            if np.all(area <= target * 1.0001):
                break
            out["triangle_max_area"] = target.reshape(-1, 1)
            out = triangle.triangulate(out, f"prq{min_angle}a")
    return np.asarray(out["vertices"], float) / scale, np.asarray(out["triangles"], int)


def stiffness(points, faces, weight=None):
    c = points[faces]
    e = np.roll(c, -1, axis=1) - c
    u, v = c[:, 1] - c[:, 0], c[:, 2] - c[:, 0]
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * area[:, None])
    if weight is not None:
        cot = cot * weight[:, None]
    ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    n = len(points)
    w = sparse.coo_matrix((cot.ravel(), (ia, ib)), shape=(n, n)).tocsr()
    w = w + w.T
    return (sparse.diags(np.asarray(w.sum(axis=1)).ravel()) - w).tocsr(), area


def solve(k, b):
    return splu(k.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                options={"SymmetricMode": True}).solve(b)


def dirichlet_energy(k, value, fixed):
    """Minimum of u^T K u with u = value on `fixed`."""
    u = np.where(fixed, value, 0.0)
    free = ~fixed
    if free.any():
        u[free] = solve(k[free][:, free], -(k[free][:, fixed] @ u[fixed]))
    return float(u @ (k @ u)), u


def rim_edges(points, faces):
    """Boundary edges (one adjacent triangle) as vertex pairs."""
    n = len(points)
    a, b = faces.ravel(), np.roll(faces, -1, axis=1).ravel()
    key = np.minimum(a, b).astype(np.int64) * n + np.maximum(a, b)
    edge, count = np.unique(key, return_counts=True)
    edge = edge[count == 1]
    return np.column_stack((edge // n, edge % n))


def bounds(w, h, holes, size, n=64, sizing=None, phase=None, poly=None):
    """(lower, upper) bound of the effective conductance along x times W / H, and the vertex count."""
    poly = domain(w, h, holes, n, phase) if poly is None else poly
    points, faces = mesh_polygon(poly, size, sizing=sizing)
    k, area = stiffness(points, faces)
    assert abs(area.sum() - poly.area) < 1e-9 * poly.area
    tol = 1e-9 * max(w, h)
    x, y = points.T
    left, right, bottom, top = x < tol, x > w - tol, y < tol, y > h - tol
    fixed = left | right
    upper = dirichlet_energy(k, np.where(right, 1.0, 0.0), fixed)[0] * w / h
    # Dual: tie every hole rim into one unknown.
    edges = rim_edges(points, faces)
    mid = points[edges].mean(axis=1)
    outer = (mid[:, 0] < tol) | (mid[:, 0] > w - tol) | (mid[:, 1] < tol) | (mid[:, 1] > h - tol)
    label = np.arange(len(points))
    if len(holes) and (~outer).any():
        hole = np.asarray(holes, float)
        rim = edges[~outer]
        d = np.abs(np.linalg.norm(mid[~outer][:, None] - hole[None, :, :2], axis=2) - hole[None, :, 2])
        owner = d.argmin(axis=1)
        # Union-find over rim edges keeps rims of merged (overlapping) holes together.
        parent = np.arange(len(points))

        def root(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        first = {}
        for (i, j), o in zip(rim, owner):
            for v in (i, j):
                if o in first:
                    a, b = root(first[o]), root(v)
                    parent[max(a, b)] = min(a, b)
                else:
                    first[o] = v
        label = np.array([root(i) for i in range(len(points))])
    uniq, node = np.unique(label, return_inverse=True)
    p = sparse.coo_matrix((np.ones(len(points)), (np.arange(len(points)), node)), shape=(len(points), len(uniq))).tocsr()
    kd = (p.T @ k @ p).tocsr()
    lo = np.zeros(len(uniq), bool)
    hi = np.zeros(len(uniq), bool)
    lo[node[bottom]] = True
    hi[node[top]] = True
    assert not (lo & hi).any(), "a hole joins the bottom and the top edge"
    resistance = dirichlet_energy(kd, np.where(hi, 1.0, 0.0), lo | hi)[0]
    lower = 1.0 / resistance * w / h
    return lower, upper, len(points)


if __name__ == "__main__":
    # Self-check: solid sheet, and a square lattice against the dilute expansion.
    lo, up, n = bounds(1.0, 1.0, [], 0.1)
    assert abs(lo - 1) < 1e-12 and abs(up - 1) < 1e-12, (lo, up)
    phi = 0.05
    r = np.sqrt(phi / pi)
    lo, up, n = bounds(0.5, 0.5, [(0, 0, r)], 0.01, n=256)
    mg = (1 - phi) / (1 + phi)
    print(f"square lattice phi = {phi}: bounds {lo:.6f} .. {up:.6f} ({n} vertices); Maxwell Garnett {mg:.6f}")
    assert lo <= up and abs(0.5 * (lo + up) - mg) < 2e-4
    print("ok")
