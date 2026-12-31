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


def loop_factor(job, x, y, layer, other, radius):
    """Minimize magnetic energy with equal and opposite total current in nearby return barrels."""
    h = abs(job.layers[layer].z - job.layers[other].z)
    if h <= 4 * radius or not job.return_vias:
        return None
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
    if job.neighbours[span] is None:
        return None
    tree, points = job.neighbours[span]
    dist, idx = tree.query((x, y), k=list(range(1, min(5, len(points) + 1))))
    near = points[idx]
    rg = near[:, 2]
    sep = np.linalg.norm(near[:, None, :2] - near[None, :, :2], axis=2)
    kernel = _partial(h, np.maximum(sep, np.sqrt(rg[:, None] * rg)))
    m = _partial(h, np.maximum(dist, radius + rg))
    try:
        u, v = np.linalg.solve(kernel, np.column_stack((m, np.ones(len(m))))).T
        weights = u + (1 - u.sum()) / v.sum() * v
    except np.linalg.LinAlgError:
        weights = np.full(len(m), 1 / len(m))
    k = _partial(h, radius) + weights @ kernel @ weights - 2 * weights @ m
    if not np.isfinite(k) or k <= 0:
        return None
    # Group very similar stacks for the reduced material matrices.
    return round(float(k) * 20) / 20
