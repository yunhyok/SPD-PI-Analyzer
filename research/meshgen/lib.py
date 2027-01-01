"""Track "meshgen": alternative triangulators behind pi_analyzer.mesh.triangulate, and a pipeline harness.

Everything imports the PRIVATE copy of the package in ./variant; the repository is not touched.
Every generator has the contract of mesh.triangulate:
    gen(polygon, pitch, contacts, seeds=None, clear=None) -> points, faces, area, pins
"""

from __future__ import annotations

import os
import sys
import time
from itertools import pairwise
from math import pi, sqrt
from pathlib import Path

R = Path("/tmp/claude-0/s/861341289722/scratchpad/research/meshgen")
SCR = Path("/tmp/claude-0/s/861341289722/scratchpad")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.dont_write_bytecode = True
sys.path[:0] = [str(R / "variant"), str(SCR / "verify-fem/pylib"), str(R / "pylib"), str(SCR / "fix-mesh-verify")]

import numpy as np  # noqa: E402
import shapely as sh  # noqa: E402
from scipy.spatial import Delaunay, Voronoi, cKDTree  # noqa: E402

import pi_analyzer.adapt as ADAPT  # noqa: E402
import pi_analyzer.mesh as M  # noqa: E402
from pi_analyzer.apertures import rings  # noqa: E402

assert str(R / "variant") in M.__file__, M.__file__
ORIG = M.triangulate
MU, EPS = M.MU, M.EPS


# --------------------------------------------------------------------------------------------------
# Shared tail of mesh.triangulate (verbatim logic): recover the ring edges, keep the faces in copper.
# --------------------------------------------------------------------------------------------------
def recover(polygon, points, edges, pins, h, stats=None):
    for step in range(40):
        triangles = Delaunay(points).simplices
        ne = len(points)
        b = np.roll(triangles, 1, axis=1)
        keys = np.minimum(triangles, b).astype(np.int64) * ne + np.maximum(triangles, b)
        query = np.min(edges, axis=1) * ne + np.max(edges, axis=1)
        missing = ~np.isin(query, keys)
        if not np.any(missing):
            break
        if step == 3:
            missing |= np.linalg.norm(points[edges[:, 0]] - points[edges[:, 1]], axis=1) > 0.65 * h
        a, b = edges[missing].T
        mid = (points[a] + points[b]) / 2
        lengths = np.linalg.norm(points[b] - points[a], axis=1)
        tree = cKDTree(points)
        new, split = [], []
        for i, candidates in enumerate(tree.query_ball_point(mid, lengths * 0.5)):
            lo, hi = a[i], b[i]
            p0 = points[lo]
            u = points[hi] - p0
            on = []
            for j in candidates:
                if j in (lo, hi):
                    continue
                v = points[j] - p0
                if abs(u[0] * v[1] - u[1] * v[0]) < 2e-12 * lengths[i]:
                    on.append((v @ u, j))
            if on:
                chain = [lo, *(j for _, j in sorted(on)), hi]
                split.extend(pairwise(chain))
            else:
                split.extend(((lo, ne + len(new)), (ne + len(new), hi)))
                new.append(mid[i])
        edges = np.vstack((edges[~missing], split))
        if new:
            points = np.vstack((points, new))
    else:
        raise ValueError("boundary recovery failed (40 passes)")
    if stats is not None:
        stats["recovery_passes"] = step
        stats["delaunay_calls"] = step + 1
    centroids = points[triangles].mean(axis=1)
    faces = triangles[sh.contains_xy(polygon, *centroids.T)]
    u, v = (points[faces[:, 1:]] - points[faces[:, 0, None]]).transpose(1, 0, 2)
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    longest = np.maximum.reduce([np.linalg.norm(edge, axis=1) for edge in (u, v, u - v)])
    keep = 2 * area > 2e-10 * longest
    if stats is not None:
        stats["dropped_flat"] = int((~keep).sum())
    faces, area = faces[keep], area[keep]
    if not len(area) or not np.isclose(area.sum(), polygon.area, rtol=1e-5, atol=1e-17):
        raise ValueError("mesh area does not match the copper area")
    used = np.bincount(faces.ravel(), minlength=len(points)) > 0
    if not used.all():
        if not used[pins].all():
            raise ValueError("a contact was separated from the mesh")
        dense = np.cumsum(used) - 1
        return points[used], dense[faces], area, dense[pins]
    return points, faces, area, pins


def lattice_points(polygon, h, kind):
    xmin, ymin, xmax, ymax = polygon.bounds
    if kind == "square":
        x, y = np.meshgrid(np.arange(xmin + h / 2, xmax, h), np.arange(ymin + h / 2, ymax, h))
    else:
        # Equilateral lattice with the same number of points per area as the square grid of step h.
        a = h * sqrt(2 / sqrt(3))
        dy = a * sqrt(3) / 2
        ys = np.arange(ymin + dy / 2, ymax, dy)
        xs = np.arange(xmin + a / 4, xmax + a, a)
        x, y = np.meshgrid(xs, ys)
        x = x - (a / 2) * (np.arange(len(ys)) % 2)[:, None]
        ok = (x > xmin) & (x < xmax)
        x, y = x[ok], y[ok]
    keep = sh.contains_xy(polygon, x, y)
    return np.column_stack((x[keep], y[keep]))


def _circumcentres(p, tri):
    a, b, c = p[tri[:, 0]], p[tri[:, 1]], p[tri[:, 2]]
    o = a.copy()
    b, c = b - o, c - o
    d = 2 * (b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0])
    bb, cc = (b * b).sum(axis=1), (c * c).sum(axis=1)
    ux = (c[:, 1] * bb - b[:, 1] * cc) / d
    uy = (b[:, 0] * cc - c[:, 0] * bb) / d
    return o + np.column_stack((ux, uy)), np.abs(d) / 4


def smooth_points(polygon, given, interior, extra, h, kind, sweeps, guard=0.3):
    """Move only the free lattice points. kind: 'odt' (area-weighted circumcentres of the star),
    'cpt' (area-weighted centroids of the star), 'lloyd' (centroid of the Voronoi cell)."""
    if not len(interior):
        return interior
    edges = sh.STRtree(sh.get_parts(polygon.boundary))
    first = len(given)
    for _ in range(sweeps):
        pts = np.vstack((given, interior, extra))
        pts = pts + 0.0
        if kind == "lloyd":
            vor = Voronoi(pts)
            target = interior.copy()
            for k in range(len(interior)):
                region = vor.regions[vor.point_region[first + k]]
                if not region or -1 in region:
                    continue
                v = vor.vertices[region]
                c = interior[k]
                order = np.argsort(np.arctan2(v[:, 1] - c[1], v[:, 0] - c[0]))
                v = v[order] - c
                w = np.roll(v, -1, axis=0)
                cross = v[:, 0] * w[:, 1] - v[:, 1] * w[:, 0]
                area = cross.sum() / 2
                if area <= 0:
                    continue
                target[k] = c + ((v + w) * cross[:, None]).sum(axis=0) / (6 * area)
        else:
            tri = Delaunay(pts).simplices
            tri = tri[sh.contains_xy(polygon, *pts[tri].mean(axis=1).T)]
            cc, area = _circumcentres(pts, tri)
            good = area > 1e-12 * h * h
            tri, cc, area = tri[good], cc[good], area[good]
            centre = cc if kind == "odt" else pts[tri].mean(axis=1)
            den = np.bincount(tri.ravel(), np.repeat(area, 3), minlength=len(pts))
            num = np.column_stack(
                [np.bincount(tri.ravel(), np.repeat(area * centre[:, k], 3), minlength=len(pts)) for k in (0, 1)]
            )
            with np.errstate(invalid="ignore", divide="ignore"):
                target = (num / den[:, None])[first : first + len(interior)]
        ok = np.isfinite(target).all(axis=1)
        ok[ok] = sh.contains_xy(polygon, *target[ok].T)
        # Keep the distance of the grid points from the copper edge and from the given vertices.
        close = edges.query(sh.points(target[ok]), predicate="dwithin", distance=guard * h)[0]
        idx = np.flatnonzero(ok)
        ok[idx[np.unique(close)]] = False
        idx = np.flatnonzero(ok)
        near = cKDTree(given).query(target[idx])[0] if len(given) else np.full(len(idx), np.inf)
        ok[idx[near <= 0.22 * h]] = False
        interior = np.where(ok[:, None], target, interior)
    return interior


def make(lattice="square", smooth=None, sweeps=0, scale=1.0, hook=None, graded=None, log=None):
    """The repository generator with its grid of free points replaced.

    lattice 'square' and no smoothing reproduces mesh.triangulate exactly (checked in selfcheck()).
    graded: callable(polygon, h, contacts, clear) -> extra seed points (a-priori size field).
    """

    def triangulate(polygon, pitch, contacts, seeds=None, clear=None):
        began = time.perf_counter()
        pitch = pitch * scale
        contacts = np.asarray(contacts, float).reshape(-1, 2)
        xmin, ymin, xmax, ymax = polygon.bounds
        h = max(pitch, sqrt((xmax - xmin) * (ymax - ymin) / 30000), max(xmax - xmin, ymax - ymin) / 30000)
        boundary = sh.get_rings(sh.segmentize(polygon, h))
        xy, ring = sh.get_coordinates(boundary, return_index=True)
        start = np.flatnonzero(np.diff(ring) == 0)
        interior = lattice_points(polygon, h, lattice)

        def outside(free):
            if clear is None or not len(free) or not len(contacts):
                return free
            near = cKDTree(contacts).sparse_distance_matrix(cKDTree(free), clear.max(), output_type="coo_matrix")
            inside = np.zeros(len(free), bool)
            inside[near.col[near.data < clear[near.row]]] = True
            return free[~inside]

        if graded is not None:
            more = graded(polygon, h, contacts, clear)
            seeds = more if seeds is None else np.vstack((seeds, more))
        given = np.vstack((xy, contacts) if seeds is None else (xy, contacts, outside(seeds)))
        if len(interior):
            near = cKDTree(given).query(interior)[0]
            interior = outside(interior[near > h * 0.22])
            if clear is not None:
                edges = sh.STRtree(sh.get_parts(polygon.boundary))
                close = edges.query(sh.points(interior), predicate="dwithin", distance=0.3 * h)[0]
                interior = np.delete(interior, close, axis=0)
        if smooth and sweeps and len(interior):
            fixed0 = np.vstack((given, interior))
            extra0 = outside(rings(polygon, h, fixed0))
            interior = outside(smooth_points(polygon, given, interior, extra0, h, smooth, sweeps))
        fixed = np.vstack((given, interior))
        extra = outside(rings(polygon, h, fixed))
        points, ids = np.unique(np.vstack((fixed, extra)).round(12), axis=0, return_inverse=True)
        ids = ids.ravel()
        pins = ids[len(xy) : len(xy) + len(contacts)]
        edges = np.column_stack((ids[start], ids[start + 1]))
        edges = edges[edges[:, 0] != edges[:, 1]]
        stats = {}
        out = recover(polygon, points, edges, pins, h, stats)
        if log is not None:
            log.append(record(polygon, pitch, contacts, seeds, clear, out, time.perf_counter() - began, h, stats))
        return out

    return triangulate


def record(polygon, pitch, contacts, seeds, clear, out, seconds, h=None, stats=None):
    return {
        "polygon": polygon,
        "pitch": pitch,
        "h": h,
        "contacts": np.asarray(contacts, float).reshape(-1, 2),
        "seeds": 0 if seeds is None else len(seeds),
        "clear": clear,
        "points": out[0],
        "faces": out[1],
        "areas": out[2],
        "pins": out[3],
        "seconds": seconds,
        **(stats or {}),
    }


def logged(gen, log):
    """Wrap any generator so that every call is recorded with its time."""

    def triangulate(polygon, pitch, contacts, seeds=None, clear=None):
        began = time.perf_counter()
        out = gen(polygon, pitch, contacts) if seeds is None and clear is None else gen(polygon, pitch, contacts, seeds, clear)
        log.append(record(polygon, pitch, contacts, seeds, clear, out, time.perf_counter() - began))
        return out

    return triangulate


# --------------------------------------------------------------------------------------------------
# (h) Geometric quality passes with the code the repository already has: faces with a small angle are
#     marked and adapt.bisect (Rivara's longest-edge path) gives the midpoints, which go in as seeds.
# --------------------------------------------------------------------------------------------------
def min_angles(points, faces):
    p = points[faces]
    e = np.roll(p, -1, axis=1) - p
    ln = np.linalg.norm(e, axis=2)
    cosang = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (ln * np.roll(ln, 1, axis=1))
    return np.degrees(np.arccos(np.clip(cosang, -1, 1))).min(axis=1)


def with_quality(gen, angle=20.0, rounds=8, log=None, floor=None):
    """Re-run `gen` with the longest-edge midpoints of every face whose smallest angle is below `angle`."""

    def triangulate(polygon, pitch, contacts, seeds=None, clear=None):
        began = time.perf_counter()
        plain = seeds is None and clear is None
        out = gen(polygon, pitch, contacts) if plain else gen(polygon, pitch, contacts, seeds, clear)
        extra = np.empty((0, 2))
        done = 0
        for done in range(1, rounds + 1):
            chosen = min_angles(out[0], out[1]) < angle
            if not chosen.any():
                done -= 1
                break
            mid = ADAPT.bisect((out[0], out[1]), chosen) if floor is None else ADAPT.bisect((out[0], out[1]), chosen, floor)
            if len(extra) and len(mid):
                mid = mid[cKDTree(extra).query(mid)[0] > 1e-9]
            if not len(mid):
                done -= 1
                break
            extra = np.vstack((extra, mid))
            more = extra if seeds is None else np.vstack((seeds, extra))
            out = gen(polygon, pitch, contacts, more, clear)
        if log is not None:
            log.append(record(polygon, pitch, contacts, seeds, clear, out, time.perf_counter() - began, None,
                              {"quality_rounds": done, "quality_seeds": len(extra)}))
        return out

    return triangulate


# --------------------------------------------------------------------------------------------------
# (d) Shewchuk's Triangle: constrained Delaunay + Ruppert/Chew refinement. Research only.
# --------------------------------------------------------------------------------------------------
def _pslg(polygon):
    """Vertices, segments and hole points of a polygon with holes."""
    verts, segs, holes = [], [], []
    for k, ring in enumerate(sh.get_rings(polygon)):
        c = sh.get_coordinates(ring)[:-1]
        n0 = len(verts)
        verts.extend(c)
        segs.extend((n0 + i, n0 + (i + 1) % len(c)) for i in range(len(c)))
        if k:
            holes.append(sh.get_coordinates(sh.Polygon(c).representative_point())[0])
    return np.array(verts), np.array(segs, np.int32), np.array(holes).reshape(-1, 2)


def _finish(polygon, points, faces, contacts, npins_first):
    u, v = (points[faces[:, 1:]] - points[faces[:, 0, None]]).transpose(1, 0, 2)
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    if not np.isclose(area.sum(), polygon.area, rtol=1e-5, atol=1e-17):
        raise ValueError(f"mesh area {area.sum():.6e} does not match the copper area {polygon.area:.6e}")
    pins = cKDTree(points).query(contacts)[1] if len(contacts) else np.empty(0, int)
    if len(contacts) and np.abs(points[pins] - contacts).max() > 1e-12:
        raise ValueError("a contact is not a vertex")
    used = np.bincount(faces.ravel(), minlength=len(points)) > 0
    if not used.all():
        if len(pins) and not used[pins].all():
            raise ValueError("a contact was separated from the mesh")
        dense = np.cumsum(used) - 1
        return points[used], dense[faces], area, dense[pins]
    return points, faces, area, pins


def make_triangle(quality=30, scale=1.0, size=None, segment_h=True, log=None, conforming=False, maxsteiner=None):
    """CDT with Ruppert refinement (switches p q a). `scale` multiplies the edge length of the area cap.

    size: callable(xy, h, polygon, contacts) -> wanted edge length at xy, applied by refining with
    per-triangle area limits until every triangle is below the limit at its centroid.
    The 1.25-land circles are cleared of free vertices afterwards, as the repository does.
    """
    import triangle as T

    def triangulate(polygon, pitch, contacts, seeds=None, clear=None):
        began = time.perf_counter()
        contacts = np.asarray(contacts, float).reshape(-1, 2)
        xmin, ymin, xmax, ymax = polygon.bounds
        h = max(pitch, sqrt((xmax - xmin) * (ymax - ymin) / 30000), max(xmax - xmin, ymax - ymin) / 30000) * scale
        poly = sh.segmentize(polygon, h) if segment_h else polygon
        verts, segs, holes = _pslg(poly)
        extra = contacts if seeds is None else np.vstack((contacts, seeds))
        # Points that coincide with a ring vertex would be duplicates for Triangle.
        if len(extra):
            extra = np.unique(extra.round(12), axis=0)
            far = cKDTree(verts).query(extra)[0] > 1e-9
            extra = extra[far]
        origin = np.array([xmin, ymin])
        unit = h
        data = {"vertices": (np.vstack((verts, extra)) - origin) / unit, "segments": segs}
        if len(holes):
            data["holes"] = (holes - origin) / unit
        # Equilateral triangle of edge 1 (in units of h) has area sqrt(3)/4; the grid has h^2/2 per face.
        cap = 0.5
        flags = f"p{'D' if conforming else ''}q{quality:g}a{cap:.8f}" + (f"S{maxsteiner}" if maxsteiner is not None else "")
        out = T.triangulate(data, flags)
        if size is not None:
            for _ in range(30):
                p, t = out["vertices"], out["triangles"]
                c = p[t].mean(axis=1) * unit + origin
                want = size(c, h, polygon, contacts) / unit
                limit = np.minimum(cap, 0.5 * want**2)
                u, v = (p[t[:, 1:]] - p[t[:, 0, None]]).transpose(1, 0, 2)
                area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
                if (area <= limit * 1.0001).all():
                    break
                again = {k: out[k] for k in ("vertices", "triangles", "segments") if k in out}
                if len(holes):
                    again["holes"] = data["holes"]
                again["triangle_max_area"] = limit
                out = T.triangulate(again, f"prq{quality:g}a")
        points = out["vertices"] * unit + origin
        faces = out["triangles"].astype(np.int64)
        steiner_in_clear = 0
        if clear is not None and len(contacts):
            marker = out["vertex_markers"].ravel()
            free = np.flatnonzero(marker == 0)
            free = free[cKDTree(np.vstack((contacts, np.zeros((0, 2))))).query(points[free])[0] > 1e-12]
            if seeds is not None and len(seeds) and len(free):
                pass
            near = cKDTree(contacts).sparse_distance_matrix(cKDTree(points[free]), clear.max(), output_type="coo_matrix")
            bad = np.unique(near.col[near.data < clear[near.row]])
            steiner_in_clear = len(bad)
            if len(bad):
                keep = np.ones(len(points), bool)
                keep[free[bad]] = False
                renum = np.cumsum(keep) - 1
                seg = out["segments"]
                again = {"vertices": out["vertices"][keep], "segments": renum[seg].astype(np.int32)}
                if len(holes):
                    again["holes"] = data["holes"]
                out = T.triangulate(again, "p")
                points = out["vertices"] * unit + origin
                faces = out["triangles"].astype(np.int64)
        # Snap the given vertices back to their exact coordinates (scaling costs a few ulp).
        given = np.vstack((verts, extra))
        points[: len(given)] = given if len(points) >= len(given) else points
        res = _finish(polygon, points, faces, contacts, len(verts))
        if log is not None:
            log.append(record(polygon, pitch, contacts, seeds, clear, res, time.perf_counter() - began, h,
                              {"steiner_in_clear": steiner_in_clear}))
        return res

    return triangulate


# --------------------------------------------------------------------------------------------------
# (e) Gmsh (GPL): frontal-Delaunay 6, Delaunay 5, MeshAdapt 1, packing of parallelograms 9. Research only.
# --------------------------------------------------------------------------------------------------
def make_gmsh(algorithm=6, scale=1.0, size=None, log=None, smoothing=1):
    import gmsh

    def triangulate(polygon, pitch, contacts, seeds=None, clear=None):
        began = time.perf_counter()
        contacts = np.asarray(contacts, float).reshape(-1, 2)
        xmin, ymin, xmax, ymax = polygon.bounds
        h = max(pitch, sqrt((xmax - xmin) * (ymax - ymin) / 30000), max(xmax - xmin, ymax - ymin) / 30000) * scale
        origin, unit = np.array([xmin, ymin]), h
        gmsh.initialize()
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.option.setNumber("General.NumThreads", 1)
            gmsh.model.add("sheet")
            geo = gmsh.model.geo
            loops, ring_nodes = [], []
            for ring in sh.get_rings(polygon):
                c = (sh.get_coordinates(ring)[:-1] - origin) / unit
                tags = [geo.addPoint(x, y, 0.0) for x, y in c]
                ring_nodes.append((tags, c))
                lines = [geo.addLine(tags[i], tags[(i + 1) % len(tags)]) for i in range(len(tags))]
                loops.append(geo.addCurveLoop(lines))
            surface = geo.addPlaneSurface(loops)
            extra = contacts if seeds is None else np.vstack((contacts, seeds))
            embedded = []
            if len(extra):
                extra = np.unique(extra.round(12), axis=0)
                ringxy = np.vstack([c for _, c in ring_nodes]) * unit + origin
                extra = extra[cKDTree(ringxy).query(extra)[0] > 1e-9]
                embedded = [geo.addPoint(*((p - origin) / unit), 0.0) for p in extra]
            geo.synchronize()
            if embedded:
                gmsh.model.mesh.embed(0, embedded, 2, surface)
            gmsh.option.setNumber("Mesh.Algorithm", algorithm)
            gmsh.option.setNumber("Mesh.Smoothing", smoothing)
            gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
            gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
            if size is None:
                gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
                # Edge of the equilateral triangle with the area of half a grid square.
                gmsh.option.setNumber("Mesh.MeshSizeMax", sqrt(2 / sqrt(3)))
                gmsh.option.setNumber("Mesh.MeshSizeMin", 0.0)
            else:
                gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)

                def callback(dim, tag, x, y, z, lc):
                    return float(size(np.array([[x, y]]) * unit + origin, h, polygon, contacts)[0] / unit) * sqrt(2 / sqrt(3))

                gmsh.model.mesh.setSizeCallback(callback)
            gmsh.model.mesh.generate(2)
            tags, coords, _ = gmsh.model.mesh.getNodes()
            _, _, enodes = gmsh.model.mesh.getElements(2)
            order = np.argsort(tags)
            lookup = np.zeros(int(tags.max()) + 1, np.int64)
            lookup[tags.astype(np.int64)] = np.arange(len(tags))
            points = coords.reshape(-1, 3)[:, :2] * unit + origin
            faces = lookup[enodes[0].astype(np.int64)].reshape(-1, 3)
        finally:
            gmsh.finalize()
        # Exact coordinates for the given vertices.
        given = np.vstack([c for _, c in ring_nodes]) * unit + origin
        allgiven = np.vstack((sh.get_coordinates(sh.get_rings(polygon)), extra)) if len(extra) else sh.get_coordinates(sh.get_rings(polygon))
        d, j = cKDTree(points).query(allgiven)
        points[j[d < 1e-9 * unit]] = allgiven[d < 1e-9 * unit]
        res = _finish(polygon, points, faces, contacts, len(given))
        violations = 0
        if clear is not None and len(contacts):
            tree = cKDTree(res[0])
            for c, r in zip(contacts, clear):
                violations += len(tree.query_ball_point(c, r)) - 1
        if log is not None:
            log.append(record(polygon, pitch, contacts, seeds, clear, res, time.perf_counter() - began, h,
                              {"in_clear": violations}))
        return res

    return triangulate


# --------------------------------------------------------------------------------------------------
# (g) CDT by Artem Amirkhanov (MPL-2.0) through PythonCDT: constrained Delaunay + refinement.
# --------------------------------------------------------------------------------------------------
def make_cdt(quality=25.0, scale=1.0, segment_h=True, log=None, refine=True, worst_first=True):
    import pythoncdt as C

    def build(pts, segs):
        t = C.Triangulation(C.VertexInsertionOrder.AUTO, C.IntersectingConstraintEdges.NOT_ALLOWED, 0.0)
        t.insert_vertices(np.ascontiguousarray(pts, dtype=np.float64))
        t.insert_edges(np.ascontiguousarray(segs, dtype=np.uintc))
        return t

    def arrays(t):
        vv, tt = t.vertices_array(), t.triangles_array()
        return np.column_stack((vv["x"], vv["y"])).astype(float), tt["vertices"].astype(np.int64)

    def triangulate(polygon, pitch, contacts, seeds=None, clear=None):
        began = time.perf_counter()
        contacts = np.asarray(contacts, float).reshape(-1, 2)
        xmin, ymin, xmax, ymax = polygon.bounds
        h = max(pitch, sqrt((xmax - xmin) * (ymax - ymin) / 30000), max(xmax - xmin, ymax - ymin) / 30000) * scale
        poly = sh.segmentize(polygon, h) if segment_h else polygon
        verts, segs, _ = _pslg(poly)
        extra = contacts if seeds is None else np.vstack((contacts, seeds))
        if len(extra):
            extra = np.unique(extra.round(12), axis=0)
            extra = extra[cKDTree(verts).query(extra)[0] > 1e-9]
        origin, unit = np.array([xmin, ymin]), h
        given = np.vstack((verts, extra))
        t = build((given - origin) / unit, segs)
        stats = {}
        if refine:
            erase = t.collect_outer_triangles_and_holes()
            order = C.RefinementOrder.WORST_FIRST if worst_first else C.RefinementOrder.FIFO
            limit = 40 * int(polygon.area / h**2 + len(given)) + 1000
            a = t.refine_triangles(limit, C.RefinementCriterion.LARGEST_AREA, 0.5, erase, 1e-6, order)
            b = t.refine_triangles(limit, C.RefinementCriterion.SMALLEST_ANGLE, C.deg_to_rad(quality), erase, 1e-6, order)
            stats["unrefined"] = sum(getattr(x, k) for x in (a, b) for k in (
                "short_edge_triangles", "circumcenter_outside", "circumcenter_on_vertex", "sharp_fixed_corner", "short_edges", "split_vertex_invalid"))
            t.finalize_triangulation(erase)
        else:
            t.erase_outer_triangles_and_holes()
        p, faces = arrays(t)
        points = p * unit + origin
        points[: len(given)] = given
        steiner_in_clear = 0
        if clear is not None and len(contacts) and len(points) > len(given):
            free = np.arange(len(given), len(points))
            # Steiner points on the boundary stay; only interior ones can be dropped.
            n = len(points)
            ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
            key = np.minimum(ia, ib) * n + np.maximum(ia, ib)
            uniq, count = np.unique(key, return_counts=True)
            rim = uniq[count == 1]
            on_rim = np.zeros(n, bool)
            on_rim[rim // n] = on_rim[rim % n] = True
            free = free[~on_rim[free]]
            near = cKDTree(contacts).sparse_distance_matrix(cKDTree(points[free]), clear.max(), output_type="coo_matrix")
            bad = np.unique(near.col[near.data < clear[near.row]])
            steiner_in_clear = len(bad)
            if len(bad):
                keep = np.ones(n, bool)
                keep[free[bad]] = False
                renum = np.cumsum(keep) - 1
                edges = np.column_stack((renum[rim // n], renum[rim % n]))
                t = build((points[keep] - origin) / unit, edges)
                t.erase_outer_triangles_and_holes()
                p, faces = arrays(t)
                kept = points[keep]
                points = p * unit + origin
                points[: len(kept)] = kept
        res = _finish(polygon, points, faces, contacts, len(verts))
        stats["steiner_in_clear"] = steiner_in_clear
        if log is not None:
            log.append(record(polygon, pitch, contacts, seeds, clear, res, time.perf_counter() - began, h, stats))
        return res

    return triangulate


# --------------------------------------------------------------------------------------------------
# Mesh quality
# --------------------------------------------------------------------------------------------------
def quality(points, faces, polygon=None):
    p = points[faces]
    e = np.roll(p, -1, axis=1) - p  # e[k] = p[k+1] - p[k]
    ln = np.linalg.norm(e, axis=2)
    u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    # Angle at corner k is between e[k] and -e[k-1].
    cosang = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (ln * np.roll(ln, 1, axis=1))
    ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * area[:, None])  # 0.5*cot of the corner angle
    n = len(points)
    ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    key = np.minimum(ia, ib).astype(np.int64) * n + np.maximum(ia, ib)
    uniq, inv, count = np.unique(key, return_inverse=True, return_counts=True)
    w = np.bincount(inv, cot.ravel(), minlength=len(uniq))
    elen = np.linalg.norm(points[uniq // n] - points[uniq % n], axis=1)
    interior_edge = count == 2
    neg_int = (w < -1e-9) & interior_edge
    neg_bnd = (w < -1e-9) & ~interior_edge
    # Non-Delaunay interior edges have a negative cotangent sum: for Delaunay all interior sums are >= 0.
    # Grading: ratio of the longest to the shortest edge at every vertex, and neighbour-face area ratios.
    vmax = np.zeros(n)
    vmin = np.full(n, np.inf)
    for end in (uniq // n, uniq % n):
        np.maximum.at(vmax, end, elen)
        np.minimum.at(vmin, end, elen)
    used = vmax > 0
    # Radius ratio 2 r_in / r_out in (0, 1], 1 for equilateral.
    s = ln.sum(axis=1) / 2
    rin = area / s
    rout = ln.prod(axis=1) / (4 * area)
    return {
        "vertices": int(used.sum()),
        "faces": len(faces),
        "min_angle": float(ang.min()),
        "max_angle": float(ang.max()),
        "min_hist": np.histogram(ang.min(axis=1), [0, 1, 5, 10, 20, 30, 40, 50, 60.001])[0],
        "max_hist": np.histogram(ang.max(axis=1), [59.999, 75, 90, 100, 120, 150, 170, 180.001])[0],
        "lt10": int((ang.min(axis=1) < 10).sum()),
        "lt20": int((ang.min(axis=1) < 20).sum()),
        "gt120": int((ang.max(axis=1) > 120).sum()),
        "gt150": int((ang.max(axis=1) > 150).sum()),
        "gt170": int((ang.max(axis=1) > 170).sum()),
        "edges": len(uniq),
        "neg_interior": int(neg_int.sum()),
        "neg_boundary": int(neg_bnd.sum()),
        "w_min": float(w.min()),
        "w_max": float(w.max()),
        "neg_int_worst": float(w[interior_edge].min()) if interior_edge.any() else 0.0,
        "edge_min": float(elen.min()),
        "edge_p50": float(np.median(elen)),
        "edge_max": float(elen.max()),
        "vertex_grading_p50": float(np.median(vmax[used] / vmin[used])),
        "vertex_grading_p95": float(np.percentile(vmax[used] / vmin[used], 95)),
        "vertex_grading_max": float((vmax[used] / vmin[used]).max()),
        "radius_ratio_p05": float(np.percentile(2 * rin / rout, 5)),
        "radius_ratio_min": float((2 * rin / rout).min()),
        "ang": ang,
        "area": area,
    }


def qline(q):
    return (
        f"V {q['vertices']:6d} F {q['faces']:6d} | angle min {q['min_angle']:6.2f} max {q['max_angle']:6.2f} | "
        f"<10deg {q['lt10']:4d} <20deg {q['lt20']:5d} | >120 {q['gt120']:4d} >150 {q['gt150']:3d} >170 {q['gt170']:3d} | "
        f"neg cot edges int {q['neg_interior']:3d} (worst {q['neg_int_worst']:+.3f}) bnd {q['neg_boundary']:3d} (min {q['w_min']:+.3f}) | "
        f"edge min/med/max {q['edge_min'] * 1e3:.4f}/{q['edge_p50'] * 1e3:.3f}/{q['edge_max'] * 1e3:.3f} mm | "
        f"grading p50/p95/max {q['vertex_grading_p50']:.2f}/{q['vertex_grading_p95']:.2f}/{q['vertex_grading_max']:.1f} | "
        f"rr p05 {q['radius_ratio_p05']:.2f} min {q['radius_ratio_min']:.3f}"
    )


# --------------------------------------------------------------------------------------------------
# Pipeline harness
# --------------------------------------------------------------------------------------------------
def analyze(text_or_path, hz, gen=None, passes=None, mode=None, tolerance=0.0, workdir=None, name="board"):
    """Run the private copy of the pipeline with `gen` in place of mesh.triangulate.

    passes: fixed number of refinement passes with the v0.4.0 contact rule (0 = start mesh).
    mode: 'uniform' | 'adaptive' | 'fine' instead of passes.
    Returns the Result and the seconds of the whole analysis.
    """
    from pi_analyzer.api import analyze as run

    if isinstance(text_or_path, Path) or (isinstance(text_or_path, str) and "\n" not in text_or_path):
        path = Path(text_or_path)
    else:
        path = Path(workdir or R / "boards") / f"{name}.spd"
        if not path.exists() or path.read_text() != text_or_path:
            path.write_text(text_or_path, encoding="ascii")
    if passes is not None:
        ADAPT.MODES["fixed"] = (tolerance, passes)
        mode = "fixed"
    M.triangulate = gen or ORIG
    began = time.perf_counter()
    try:
        result = run(path, hz, backend="cpu", workers=1, mesh=mode)
    finally:
        M.triangulate = ORIG
    return result, time.perf_counter() - began


def selfcheck():
    """make('square') must reproduce the repository generator bit for bit."""
    rng = np.random.default_rng(1)
    poly = sh.box(0, 0, 30e-3, 20e-3).difference(sh.box(14e-3, 0, 14.3e-3, 12e-3)).difference(
        sh.Point(22e-3, 8e-3).buffer(0.3e-3)
    )
    contacts = rng.uniform((1e-3, 13e-3), (29e-3, 19e-3), (7, 2))
    seeds = rng.uniform((1e-3, 13e-3), (29e-3, 19e-3), (40, 2))
    clear = np.full(7, 125e-6)
    mine = make()
    for args in ((poly, 1.3e-3, contacts), (poly, 0.7e-3, contacts, seeds, clear), (poly, 0.4e-3, contacts, None, clear)):
        a, b = ORIG(*args), mine(*args)
        assert all(np.array_equal(x, y) for x, y in zip(a, b)), "variant differs from the repository generator"
    return True


if __name__ == "__main__":
    print("selfcheck", selfcheck())
