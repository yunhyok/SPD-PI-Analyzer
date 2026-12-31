"""Locate ground barrels by span for the quasi-static via return path."""

from __future__ import annotations

from collections import defaultdict
from mmap import ACCESS_READ, mmap

import numpy as np
from scipy.spatial import cKDTree

from .layout import attrs, length, record


def barrels(layout, reference):
    net = layout.nets[reference]
    groups = defaultdict(list)
    with layout.path.open("rb") as f, mmap(f.fileno(), 0, access=ACCESS_READ) as data:
        nodes = {}
        for offset in net.nodes:
            line = record(data, offset)
            row = attrs(line)
            nodes[line.split(None, 1)[0].partition("::")[0]] = (
                row["layer"],
                length(row["x"]),
                length(row["y"]),
            )
        for offset in net.lines:
            line = record(data, offset)
            if line[:3].lower() != "via":
                continue
            row = attrs(line)
            top, x, y = nodes[row["uppernode"].partition("::")[0]]
            bottom = nodes[row["lowernode"].partition("::")[0]][0]
            pad = layout.pads.get(row.get("padstack", "~DefaultPadStack"))
            if top not in layout.layers or bottom not in layout.layers:
                raise ValueError(f"기준 비아의 적층 확인 필요 · {top}, {bottom}")
            if top != bottom and pad:
                groups[top, bottom].append((x, y, pad[0]))
    return {key: np.asarray(group, dtype=np.float32) for key, group in groups.items()}


def spans(layers, groups):
    # Only barrels with a resolved axial section use the finite-length return calculation.
    return {
        key: group
        for key, group in groups.items()
        if abs(layers[key[0]].z - layers[key[1]].z) > 4 * np.median(group[:, 2])
    }


def _partial(h, d):
    """Parallel-filament partial inductance divided by mu0*h/(2*pi)."""
    return np.arcsinh(h / d) - (np.hypot(h, d) - d) / h


def microvia_factors(xy, returns, radius, height, apertures):
    """Local coaxial reference for a short section of a stacked via."""
    d, idx = cKDTree(returns[:, :2]).query(xy, k=list(range(1, min(5, len(returns) + 1))))
    span = np.maximum(2 * radius, d[:, 0])
    factors = np.log(span / radius)
    # Near a reference-plane crossing the field closes at the aperture rim.
    for thickness, holes in apertures:
        offset, i = cKDTree(holes[:, :2]).query(xy)
        rim = np.sqrt(holes[i, 2] / np.pi)
        inside = offset + radius <= rim
        depth = np.minimum(0.5, (thickness / 2 + rim / np.pi) / height)
        factors -= np.where(inside, depth * np.maximum(0.0, np.log(span / rim)), 0.0)
    factors = np.maximum(1.0, np.round(factors * 16)) / 16
    # Local return density falls with squared separation. Loss scales with squared current.
    rg = returns[idx, 2]
    weights = 1 / np.maximum(d, radius + rg) ** 2
    weights /= weights.sum(axis=1, keepdims=True)
    extra = np.sum(weights**2 * radius / rg, axis=1)
    return factors, 1 + np.round(4 * extra) / 4


def _neighbours(job, layer, other):
    span = layer, other
    if span not in job.neighbours:
        middle = (job.layers[layer].z + job.layers[other].z) * 0.5
        coords = [
            v
            for (a, b), v in job.return_vias.items()
            if min(job.layers[a].z, job.layers[b].z) < middle <= max(job.layers[a].z, job.layers[b].z)
        ]
        if not coords:
            job.neighbours[span] = None
        else:
            points = np.vstack(coords).astype(float)
            job.neighbours[span] = (cKDTree(points[:, :2]), points)
    return job.neighbours[span]


def loop_matrix(job, xy, layer, other, radius, with_skin=False):
    """Partial inductance of parallel loops with shared, locally balanced returns."""
    h = abs(job.layers[layer].z - job.layers[other].z)
    if h <= 4 * radius or not job.return_vias:
        return None
    near = _neighbours(job, layer, other)
    if near is None:
        return None
    tree, points = near
    _, idx = tree.query(xy, k=list(range(1, min(5, len(points) + 1))))
    unique, labels = np.unique(idx, return_inverse=True)
    ground = points[unique]
    labels = labels.reshape(idx.shape)
    rg = ground[:, 2]
    sep = np.linalg.norm(ground[:, None, :2] - ground[None, :, :2], axis=2)
    gg = _partial(h, np.maximum(sep, np.sqrt(rg[:, None] * rg)))
    pg = _partial(h, np.maximum(np.linalg.norm(xy[:, None] - ground[None, :, :2], axis=2), radius + rg))
    pp = _partial(h, np.maximum(np.linalg.norm(xy[:, None] - xy[None, :], axis=2), radius))
    w = np.zeros_like(pg)
    for i, row in enumerate(labels):
        kernel = gg[np.ix_(row, row)]
        m = pg[i, row]
        try:
            u, v = np.linalg.solve(kernel, np.column_stack((m, np.ones(len(row))))).T
            w[i, row] = u + (1 - u.sum()) / v.sum() * v
        except np.linalg.LinAlgError:
            w[i, row] = 1 / len(row)
    mutual = pg @ w.T
    matrix = pp + w @ gg @ w.T - mutual - mutual.T
    if with_skin:
        return matrix, (w * (radius / rg)) @ w.T
    return matrix


def loop_factor(job, x, y, layer, other, radius):
    matrix = loop_matrix(job, np.array([[x, y]]), layer, other, radius)
    if matrix is None or not (0 < matrix[0, 0] < np.inf):
        return None
    return round(float(matrix[0, 0]) * 20) / 20
