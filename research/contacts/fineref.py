"""Independent reference: P2 finite elements on a graded Triangle mesh with every land cut out as a polygon at
one potential (research only: Shewchuk's Triangle and scikit-fem are not proposed for the product).

Nothing here comes from exact.py: other mesher, other element, no images, no multipoles. It is used to check
exact.py where no closed form exists (corner, arrays, strip, union of two discs) and as the second reference of the
candidate comparisons.

solve(outer, lands, grounded) -> Z (lands x lands, squares)   outer: polygon vertices (n x 2, counter-clockwise)
    lands: list of closed polygons (each n x 2) that are cut out and held at one potential each
    grounded: function(midpoints of boundary facets, 2 x m) -> bool mask of the part of the outer boundary at 0 V,
              or None: then lands[-1] is the reference and Z is returned for the others.
The conductance matrix G (energy of the Dirichlet solutions) is inverted: Z = G^-1. P2 energies converge from
above in G (from below in Z); three mesh levels and the change between them are reported by run().
"""
import sys
import time
from math import pi

import numpy as np
from scipy.sparse.linalg import splu

sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/verify-fem/pylib")
sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/literature/dl/x_skfem")
import triangle  # noqa: E402
from skfem import Basis, ElementTriP2, MeshTri, asm  # noqa: E402
from skfem.models.poisson import laplace  # noqa: E402


def circle(centre, radius, n=96, area=True):
    """Regular n-gon for a disc. area=True: the polygon has the area of the disc (its capacity is then within
    O(n^-4) of the disc's); False: inscribed."""
    t = 2 * pi * (np.arange(n) + 0.5) / n
    rho = radius * (np.sqrt(2 * pi / (n * np.sin(2 * pi / n))) if area else 1.0)
    return np.asarray(centre, float) + rho * np.column_stack((np.cos(t), np.sin(t)))


def arc_polygon(radius, start, stop, n):
    """Vertices on a circle about 0 from angle start to stop (inclusive), equal-area scaling as circle()."""
    t = np.linspace(start, stop, n + 1)
    step = (stop - start) / n
    rho = radius * np.sqrt(step / np.sin(step))
    return rho * np.column_stack((np.cos(t), np.sin(t)))


def mesh(outer, lands, grade=0.25, hmin=None, hmax=None, passes=12):
    """Graded quality mesh: target edge = clip(grade * distance to the nearest land rim, hmin, hmax)."""
    rings = [np.asarray(outer, float)] + [np.asarray(p, float) for p in lands]
    vertices, segments, start = [], [], 0
    for ring in rings:
        n = len(ring)
        vertices.append(ring)
        segments.append(start + np.column_stack((np.arange(n), (np.arange(n) + 1) % n)))
        start += n
    data = {"vertices": np.vstack(vertices), "segments": np.vstack(segments)}
    if lands:
        data["holes"] = np.array([np.mean(p, axis=0) for p in lands])
    centres = np.array([np.mean(p, axis=0) for p in lands])
    radii = np.array([np.linalg.norm(p - c, axis=1).mean() for p, c in zip(lands, centres)])
    side = np.array([np.linalg.norm(p[1] - p[0]) for p in lands])
    hmin = hmin or side.min()
    span = np.ptp(np.asarray(outer), axis=0).max()
    hmax = hmax or span / 40
    t = triangle.triangulate(data, "pq30")
    for _ in range(passes):
        tri, pts = t["triangles"], t["vertices"]
        mid = pts[tri].mean(axis=1)
        dist = (np.linalg.norm(mid[:, None, :] - centres[None], axis=2) - radii[None]).min(axis=1)
        target = np.clip(np.maximum(side.min(), grade * np.maximum(dist, 0.0)), hmin, hmax)
        e = pts[tri[:, [1, 2, 0]]] - pts[tri]
        area = 0.5 * abs(e[:, 0, 0] * e[:, 1, 1] - e[:, 0, 1] * e[:, 1, 0])
        want = 0.433 * target**2
        if (area <= 1.5 * want).all():
            break
        t = triangle.triangulate({**t, "triangle_max_area": want}, "rpq30a")
    return t["vertices"], t["triangles"]


def solve(outer, lands, grounded=None, grade=0.25, hmin=None, hmax=None):
    pts, tri = mesh(outer, lands, grade, hmin, hmax)
    m = MeshTri(pts.T.copy(), tri.T.astype(np.int64).copy())
    basis = Basis(m, ElementTriP2())
    k = asm(laplace, basis).tocsr()
    mid = m.p[:, m.facets[:, m.boundary_facets()]].mean(axis=1)
    facets = m.boundary_facets()
    centres = np.array([np.mean(p, axis=0) for p in lands])
    reach = np.array([np.linalg.norm(p - c, axis=1).max() for p, c in zip(lands, centres)])
    gap = np.linalg.norm(mid.T[:, None, :] - centres[None], axis=2) / (reach[None] * (1 + 1e-9))
    owner = np.where(gap.min(axis=1) <= 1.0, gap.argmin(axis=1), -1)
    sets = [basis.get_dofs(facets[owner == j]).flatten() for j in range(len(lands))]
    if grounded is None:
        zero = sets[-1]
        sets = sets[:-1]
    else:
        on = (owner < 0) & grounded(mid)
        zero = basis.get_dofs(facets[on]).flatten()
    fixed = np.unique(np.concatenate([zero, *sets]))
    free = np.setdiff1d(np.arange(k.shape[0]), fixed)
    lu = splu(k[free][:, free].tocsc())
    u = np.zeros((k.shape[0], len(sets)))
    for j, dofs in enumerate(sets):
        u[dofs, j] = 1.0
    u[free] = -lu.solve((k[free] @ u))
    g = u.T @ (k @ u)
    return np.linalg.inv(g), basis.N, len(tri)


def run(title, outer, lands, grounded, measure, levels=((0.35, 1.0), (0.25, 0.5), (0.18, 0.25)), exact=None):
    """Three mesh levels (grade, hmin as a multiple of the land side). Prints every measure and the changes."""
    side = min(np.linalg.norm(np.asarray(p)[1] - np.asarray(p)[0]) for p in lands)
    rows = []
    for grade, factor in levels:
        t = time.perf_counter()
        z, dofs, cells = solve(outer, lands, grounded, grade, factor * side)
        rows.append(([f(z) for f in measure.values()], dofs, time.perf_counter() - t))
    out = []
    for i, name in enumerate(measure):
        v = [r[0][i] for r in rows]
        text = f"  {name:8s} " + " ".join(f"{x:.6f}" for x in v) + f"   last change {v[2]-v[1]:+.1e}"
        if exact is not None:
            text += f"   exact.py {exact[name]:.6f}  difference {v[2]-exact[name]:+.1e} sq"
        out.append(text)
    print(f"{title}: dofs " + "/".join(str(r[1]) for r in rows) + f", {sum(r[2] for r in rows):.1f} s")
    print("\n".join(out), flush=True)
    return {name: rows[2][0][i] for i, name in enumerate(measure)}
