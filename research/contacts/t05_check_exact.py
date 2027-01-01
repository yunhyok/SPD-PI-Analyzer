"""Check of the mesh-free reference exact.py against the independent P2 reference fineref.py (and of fineref.py
against closed forms where they exist). a = 100 um, R = 20 mm as in the other scripts. Values in squares.
usage: python t05_check_exact.py [single pair corner edge array overlap strip rowcorner ...]
"""
import sys
from math import pi

import numpy as np

import exact
import fineref as fr

A, R = 100e-6, 20e-3
want = sys.argv[1:] or ["single", "pair", "corner", "edge", "array", "overlap", "strip", "rowcorner"]
loop = lambda z: z[0, 0] + z[1, 1] - z[0, 1] - z[1, 0]
common = lambda z: 1 / np.linalg.inv(z).sum()
far = lambda radius: (lambda mid: np.hypot(*mid) > 0.9995 * radius)  # arc facets only: 0.98 also caught the ends of the straight edges

DISC = fr.arc_polygon(R, 0, 2 * pi, 720)[:-1]
HALF = fr.arc_polygon(R, 0, pi, 360)
QUARTER = np.vstack(((0.0, 0.0), fr.arc_polygon(R, 0, pi / 2, 180)))
CENTRE = np.array((2.6e-3, -1.4e-3))
DIRECTION = np.array((np.cos(0.5), np.sin(0.5)))

if "single" in want:
    for c in ((0.0, 0.0), (6e-3, 0.0), (17e-3, 0.0)):
        closed = np.arccosh((R * R + A * A - c[0] ** 2) / (2 * A * R)) / (2 * pi)
        fr.run(f"single land offset {c[0]*1e3:.0f} mm (closed form {closed:.6f})", DISC, [fr.circle(c, A)], far(R),
               {"Z11": lambda z: z[0, 0]}, exact={"Z11": closed})

if "pair" in want:
    for d in (2.5, 4.0):
        c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
        ref, _ = exact.solve(c[:, 0] + 1j * c[:, 1], [A, A], "disc", R, 60)
        fr.run(f"pair d={d} (plane closed form for the loop {np.arccosh(d/2)/pi:.6f})", DISC, [fr.circle(x, A) for x in c], far(R),
               {"loop": loop, "alone": lambda z: z[0, 0], "common": common},
               exact={"loop": loop(ref), "alone": ref[0, 0], "common": common(ref)})

if "corner" in want:
    for g in (1.25, 1.5, 3.0):
        c = np.array([g * A, g * A])
        ref, res = exact.solve([complex(*c)], [A], "quarter", R, 60)
        fr.run(f"corner g={g}", QUARTER, [fr.circle(c, A)], far(R), {"Z11": lambda z: z[0, 0]}, exact={"Z11": ref[0, 0]})

if "edge" in want:
    for g in (1.25, 2.0):
        c = np.array([1.3e-3, g * A])
        ref, res = exact.solve([complex(*c)], [A], "half", R, 80)
        fr.run(f"edge g={g}", HALF, [fr.circle(c, A)], far(R), {"Z11": lambda z: z[0, 0]}, exact={"Z11": ref[0, 0]})
    # land that crosses the edge (g = 0.5): the copper outline follows the part of the circle inside, held at one potential
    g = 0.5
    c = np.array([1.3e-3, g * A])
    cap = exact.union_capacity(2 * g)
    closed = 0.0
    for source, size in ((c, A), (c * (1, -1), cap * cap * A)):
        inverse = R * R * source / (source @ source)
        closed += np.log(np.linalg.norm(source) * np.linalg.norm(c - inverse) / (R * size)) / (2 * pi)
    n = 96
    t = np.linspace(-np.arcsin(g), pi + np.arcsin(g), n + 1)
    cut = c + A * np.column_stack((np.cos(t), np.sin(t)))
    cut[[0, -1], 1] = 0.0
    arc_pts = fr.arc_polygon(R, 0, pi, 360)
    outer = np.vstack((arc_pts, [(cut[-1, 0], 0.0)], cut[-2:0:-1], [(cut[0, 0], 0.0)]))
    import shapely as sh
    assert sh.Polygon(outer).is_valid
    # the land rim is part of the outer boundary here: hold it by a second "grounded" set through a two-step solve
    from skfem import Basis, ElementTriP2, MeshTri, asm
    from skfem.models.poisson import laplace
    from scipy.sparse.linalg import splu
    import triangle
    vals = []
    for hm in (8e-6, 4e-6, 2e-6):
        nv = len(outer)
        data = {"vertices": outer, "segments": np.column_stack((np.arange(nv), (np.arange(nv) + 1) % nv))}
        tt = triangle.triangulate(data, "pq30")
        for _ in range(14):
            tri, pts = tt["triangles"], tt["vertices"]
            mid = pts[tri].mean(axis=1)
            dist = np.maximum(np.linalg.norm(mid - c, axis=1) - A, 0.0)
            target = np.clip(0.2 * dist, hm, R / 40)
            e = pts[tri[:, [1, 2, 0]]] - pts[tri]
            area = 0.5 * abs(e[:, 0, 0] * e[:, 1, 1] - e[:, 0, 1] * e[:, 1, 0])
            if (area <= 1.5 * 0.433 * target**2).all():
                break
            tt = triangle.triangulate({**tt, "triangle_max_area": 0.433 * target**2}, "rpq30a")
        m = MeshTri(tt["vertices"].T.copy(), tt["triangles"].T.astype(np.int64).copy())
        basis = Basis(m, ElementTriP2())
        k = asm(laplace, basis).tocsr()
        facets = m.boundary_facets()
        mid = m.p[:, m.facets[:, facets]].mean(axis=1)
        on_land = (abs(np.hypot(mid[0] - c[0], mid[1] - c[1]) - A) < 0.02 * A) & (mid[1] > 1e-9)
        on_rim = np.hypot(*mid) > 0.9995 * R
        land, rim = basis.get_dofs(facets[on_land]).flatten(), basis.get_dofs(facets[on_rim]).flatten()
        free = np.setdiff1d(np.arange(k.shape[0]), np.r_[land, rim])
        u = np.zeros(k.shape[0])
        u[land] = 1.0
        u[free] = -splu(k[free][:, free].tocsc()).solve(k[free] @ u)
        vals.append(1 / (u @ (k @ u)))
    print(f"edge g=0.5 (land crosses the edge): fineref {vals[0]:.6f} {vals[1]:.6f} {vals[2]:.6f}  closed form used in t10 {closed:.6f}  "
          f"difference {vals[2]-closed:+.1e} sq", flush=True)

if "array" in want:
    for ratio in (3.2, 4.0):
        grid = (np.arange(5) - 2) * ratio * A
        c = CENTRE + np.array([(x, y) for y in grid for x in grid])
        ref, res = exact.solve(c[:, 0] + 1j * c[:, 1], np.full(25, A), "disc", R, 16)
        mid = 12
        lp = lambda z: z[mid, mid] + z[mid + 1, mid + 1] - 2 * z[mid, mid + 1]
        d = lambda z: np.diag(z)[:, None] + np.diag(z)[None, :] - z - z.T
        out = fr.run(f"array 5x5 p/a={ratio} (exact.py residual {res:.0e})", DISC, [fr.circle(x, A, 64) for x in c], far(R),
                     {"alone": lambda z: z[mid, mid], "loop": lp, "common": common, "corner": lambda z: z[0, 0], "far loop": lambda z: d(z)[0, 24]},
                     exact={"alone": ref[mid, mid], "loop": lp(ref), "common": common(ref), "corner": ref[0, 0], "far loop": d(ref)[0, 24]})

if "overlap" in want:
    import shapely as sh
    for d in (1.2, 1.5, 1.8):
        c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
        cap = exact.union_capacity(d) * A
        closed = np.log((R * R - CENTRE @ CENTRE) / (R * cap)) / (2 * pi)
        union = sh.union_all([sh.Polygon(fr.circle(x, A, 128)) for x in c])
        ring = np.asarray(union.exterior.coords)[:-1]
        if sh.Polygon(ring).exterior.is_ccw is False:
            ring = ring[::-1]
        fr.run(f"overlap d={d}: union of two discs as one conductor (capacity formula pi sin s / 2 s -> {closed:.6f})", DISC, [ring], far(R),
               {"Z11": lambda z: z[0, 0]}, exact={"Z11": closed})

if "strip" in want:
    for width, offset in ((3, 0.5), (6, 0.25)):
        span = 30.0
        c = np.array([(-span / 2, offset * width), (span / 2, offset * width)]) * A
        ref, res = exact.strip_loop(width, c[:, 0] / A + 1j * c[:, 1] / A, [1, 1], 40)
        outer = np.array([(-45 * A, 0), (45 * A, 0), (45 * A, width * A), (-45 * A, width * A)])
        # the harness strip is 90 a long with open ends; exact.strip_loop is the infinite strip: both are given
        fr.run(f"strip {width} a wide, lands 30 a apart at {offset} of the width (infinite strip, exact.py {ref:.6f})", outer,
               [fr.circle(x, A) for x in c], None, {"loop": lambda z: z[0, 0]}, exact={"loop": ref})

if "rowcorner" in want:
    g, d = 1.5, 3
    c = np.array([(g * A, g * A), (g * A + d * A, g * A)])
    ref, _ = exact.solve(c[:, 0] + 1j * c[:, 1], [A, A], "quarter", R, 60)
    fr.run(f"pair d={d} at g={g} in a corner", QUARTER, [fr.circle(x, A) for x in c], far(R),
           {"loop": loop, "alone": lambda z: z[0, 0], "common": common},
           exact={"loop": loop(ref), "alone": ref[0, 0], "common": common(ref)})
    c = np.array([(1.3e-3, g * A), (1.3e-3 + d * A, g * A)])
    ref, _ = exact.solve(c[:, 0] + 1j * c[:, 1], [A, A], "half", R, 60)
    fr.run(f"pair d={d} at g={g} from an edge", HALF, [fr.circle(x, A) for x in c], far(R),
           {"loop": loop, "alone": lambda z: z[0, 0], "common": common},
           exact={"loop": loop(ref), "alone": ref[0, 0], "common": common(ref)})
