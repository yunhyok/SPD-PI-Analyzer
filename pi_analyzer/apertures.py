"""Resolve nearby void boundaries and account for smaller cut-outs per finite element."""

from math import pi

import numpy as np
import shapely as sh
from scipy.spatial import cKDTree

from .layout import _shape, record


def perforate(sheet, terminals, data):
    small = sheet.apertures
    if not len(small):
        return sheet.shape, small, 0
    radius = np.sqrt(small[:, 2] / pi)
    # Prefer holes close to a feed, then large openings. Retain a bounded local detail budget.
    if len(terminals):
        dist = cKDTree(terminals).query(small[:, :2])[0]
        priority = dist / np.maximum(radius, 1e-12)
    else:
        priority = 1 / np.maximum(radius, 1e-12)
    limit = min(len(small), max(32, min(400, 8 * len(terminals))))
    order = np.argsort(priority, kind="stable")
    chosen = order[:limit]
    voids = []
    for i in chosen:
        line = record(data, int(small[i, 3]))
        if line[:6].lower() == "circle":
            hole = sh.Point(*small[i, :2]).buffer(radius[i], quad_segs=4)
        else:
            hole = _shape(line).simplify(radius[i] * 0.03)
        voids.append(hole)
    cut = sheet.shape.difference(sh.union_all(voids))
    return cut, small[order[limit:]], len(chosen)


def rings(polygon, pitch, fixed):
    """Grade the P1 mesh away from small holes so the transverse field can turn."""
    voids = sh.polygons(sh.get_rings(polygon)[1:])
    area = sh.area(voids)
    use = (area < pi * pitch**2) & (4 * pi * area > 0.55 * sh.length(voids) ** 2)
    if not use.any():
        return np.empty((0, 2))
    center = sh.get_coordinates(sh.centroid(voids[use]))
    radius = np.sqrt(area[use] / pi)
    tree = cKDTree(fixed)
    adjacent = cKDTree(center)
    shells = []
    for scale, steps in (
        (1.25, 20),
        (1.65, 20),
        (2.25, 16),
        (3.25, 16),
        (5.0, 12),
        (8.0, 12),
        (14.0, 8),
        (24.0, 8),
    ):
        width = radius * scale
        selected = width < pitch * 1.2
        if not selected.any():
            break
        angle = np.arange(steps) * (2 * pi / steps)
        coords = center[selected, None] + width[selected, None, None] * np.column_stack(
            (np.cos(angle), np.sin(angle))
        )
        points = coords.reshape(-1, 2)
        d = np.repeat(width[selected], steps)
        away = tree.query(points)[0] > 0.16 * d
        own = adjacent.query(points)[0] >= d * 0.999
        shells.append(points[own & away & sh.contains_xy(polygon, *points.T)])
    return np.vstack(shells) if shells else np.empty((0, 2))


def local_fill(points, faces, areas, holes):
    """Deposit each unresolved opening over its local patch, conserving removed area."""
    if not len(holes):
        return np.ones(len(faces))
    centers = points[faces].mean(axis=1)
    tree = cKDTree(centers)
    d, ids = tree.query(holes[:, :2], k=np.arange(1, 1 + min(32, len(faces))))
    # A disk with insulating walls disturbs the field over a distance of order its radius.
    scale = np.maximum(4 * holes[:, 2, None] / pi, areas[ids] / pi)
    kernel = areas[ids] / (d * d + scale) ** 2
    weights = holes[:, 2, None] * kernel / kernel.sum(axis=1, keepdims=True)
    removed = np.bincount(ids.ravel(), weights.ravel(), minlength=len(areas))
    return np.clip(1 - removed / areas, 0.02, 1.0)


def conducting(fraction):
    """Sheet conductance left where unresolved round holes leave the copper area `fraction`.

    Current detours around every hole, so the sheet conducts as (1 - phi) / (1 + phi) and not as
    its copper area 1 - phi: Maxwell's result for dilute discs, which Rayleigh's series for a
    square array follows up to a term in phi**4.
    """
    return fraction / (2 - fraction)


def electric_fill(sheet, gap):
    """Approximate fringing charge within an opening using the decay length of a gap mode."""
    if not len(sheet.apertures):
        return sheet.fill
    radius = np.sqrt(sheet.apertures[:, 2] / pi)
    # Grazing fields penetrate from both exposed copper edges.
    inset = gap / pi * np.log1p(pi * radius / gap)
    return max(sheet.fill, 1 - pi * np.sum((radius - inset) ** 2) / sheet.shape.area)
