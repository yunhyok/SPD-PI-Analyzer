"""Conforming triangular power sheets and their distributed AC admittances."""

from __future__ import annotations

from itertools import pairwise
from math import log, pi, sqrt

import numpy as np
import shapely as sh
from scipy.spatial import Delaunay, cKDTree

from .fields import attach

MU = 4e-7 * pi
EPS = 8.8541878128e-12


def triangulate(polygon, pitch, contacts):
    """Make a P1 mesh with a vertex at every distinct contact, recovering all ring edges."""
    xmin, ymin, xmax, ymax = polygon.bounds
    h = max(pitch, sqrt((xmax - xmin) * (ymax - ymin) / 30000), max(xmax - xmin, ymax - ymin) / 30000)
    boundary = sh.get_rings(sh.segmentize(polygon, h))
    xy, ring = sh.get_coordinates(boundary, return_index=True)
    start = np.flatnonzero(np.diff(ring) == 0)
    x, y = np.meshgrid(np.arange(xmin + h / 2, xmax, h), np.arange(ymin + h / 2, ymax, h))
    keep = sh.contains_xy(polygon, x, y)
    interior = np.column_stack((x[keep], y[keep]))
    if len(interior):
        near = cKDTree(np.vstack((xy, contacts))).query(interior)[0]
        interior = interior[near > h * 0.22]
    points, ids = np.unique(np.vstack((xy, contacts, interior)).round(12), axis=0, return_inverse=True)
    pins = ids[len(xy) : len(xy) + len(contacts)]
    edges = np.column_stack((ids[start], ids[start + 1]))
    edges = edges[edges[:, 0] != edges[:, 1]]
    # A segment with an empty diameter disc is a Delaunay edge. Only split missing ones.
    for _ in range(20):
        triangles = Delaunay(points).simplices
        ne = len(points)
        b = np.roll(triangles, 1, axis=1)
        keys = np.minimum(triangles, b).astype(np.int64) * ne + np.maximum(triangles, b)
        query = np.min(edges, axis=1) * ne + np.max(edges, axis=1)
        missing = ~np.isin(query, keys)
        if not np.any(missing):
            break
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
        raise ValueError("구리면 경계를 복원할 수 없습니다.")
    centroids = points[triangles].mean(axis=1)
    faces = triangles[sh.contains_xy(polygon, *centroids.T)]
    u, v = (points[faces[:, 1:]] - points[faces[:, 0, None]]).transpose(1, 0, 2)
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    # Collinear boundary points can produce zero-height faces under roundoff.
    longest = np.maximum.reduce([np.linalg.norm(edge, axis=1) for edge in (u, v, u - v)])
    keep = 2 * area > 2e-10 * longest
    faces, area = faces[keep], area[keep]
    if not len(area) or not np.isclose(area.sum(), polygon.area, rtol=1e-5, atol=1e-17):
        raise ValueError("구리면 면적과 삼각형 메시 면적 불일치")
    used = np.bincount(faces.ravel(), minlength=len(points)) > 0
    if not used.all():
        if not used[pins].all():
            raise ValueError("구리면 접점이 메시에서 분리되었습니다.")
        dense = np.cumsum(used) - 1
        return points[used], dense[faces], area, dense[pins]
    return points, faces, area, pins


def planar(graph, name, sheet, layer, locations, max_hz):
    if not locations:
        graph.warnings.add("접점이 없는 전원면 제외 · 도체 연결 확인 필요")
        return
    all_xy = np.asarray(locations)[:, :2]
    all_pins = np.asarray(locations, dtype=np.int64)[:, 2]
    size = min(2e-3, 1 / (36 * max_hz * sqrt(MU * EPS * layer.er)))
    for poly in sh.get_parts(sheet.shape):
        if poly.area <= 0:
            continue
        sh.prepare(poly)
        inside = np.flatnonzero(sh.intersects_xy(poly, *all_xy.T))
        if not len(inside):
            graph.warnings.add("접점이 없는 전원면 조각 제외 · 도체 연결 확인 필요")
            continue
        pitch = max(10e-6, min(size, sqrt(poly.area / 270)))
        outline = poly.simplify(min(5e-6, pitch / 50))
        if (
            abs(outline.area - poly.area) > poly.area * 0.002
            or not sh.intersects_xy(outline, *all_xy[inside].T).all()
        ):
            outline = poly
        points, faces, areas, pins = triangulate(outline, pitch, all_xy[inside])
        graph.cells += len(faces)
        first = len(graph.parent)
        graph.parent.extend(range(first, first + len(points)))
        ids = np.arange(first, first + len(points))
        mass = np.bincount(faces.ravel(), np.repeat(areas / 3, 3), minlength=len(points))
        mass *= poly.area / areas.sum()
        # P1 cotangent stiffness. A negative boundary weight is valid within its triangle.
        corners = points[faces]
        e = np.roll(corners, -1, axis=1) - corners
        cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
        ia = np.roll(faces, -1, axis=1).ravel()
        ib = np.roll(faces, 1, axis=1).ravel()
        fill = max(0.02, sheet.fill)
        # One DC sheet and split returns. At high frequency each gap uses two facing skins.
        r = (1 + sheet.split) / (layer.t * layer.sigma * fill)
        ell = MU * sheet.gap / fill
        skin = MU * layer.sigma * (layer.t * 2 * sheet.split / (1 + sheet.split)) ** 2
        key = ("metal", round(ell / r, 16), round(skin, 16))
        graph.edges[key].extend(zip(ids[ia], ids[ib], cot.ravel() / r))
        # The logarithmic singularity of a 2-D injection is cut off at the contact land.
        for node, p in zip(all_pins[inside], pins):
            radius = sqrt(mass[p] / pi)
            squares = log(max(1.0, 0.35 * radius / 40e-6)) / (2 * pi)
            graph.copper(node, int(ids[p]), r * squares, ell * squares, skin)
        weight = mass / sheet.shape.area
        if sheet.capacitance:
            graph.edges["cap", sheet.loss].extend(
                zip(ids, np.zeros(len(ids), int), sheet.capacitance * weight)
            )
        if sheet.contacts:
            wavelength = 1 / (max_hz * sqrt(MU * EPS * layer.er))
            attach(
                graph,
                name,
                sheet,
                poly,
                points,
                faces,
                areas,
                mass,
                ids,
                ia,
                ib,
                cot,
                wavelength,
                r,
                ell,
                skin,
            )
