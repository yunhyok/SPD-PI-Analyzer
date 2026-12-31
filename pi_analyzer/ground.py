"""Distributed reference conductor. Only one nodal potential is used as the gauge."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from math import log1p, pi
from mmap import ACCESS_READ, mmap

import numpy as np
from scipy.spatial import cKDTree

from .geometry import Graph, Task, _net
from .mesh import MU


@dataclass
class Ground:
    surfaces: dict
    pins: dict
    negative: np.ndarray
    edges: list
    size: int
    cells: int
    boundaries: int
    subgrid: int
    warnings: set

    def indices(self, layer, xy):
        tree, ids = self.surfaces[layer]
        return ids[tree.query(xy)[1]]


def build(layout, circuit, reference, max_hz):
    """Triangulate the reference, connect its traces, via barrels and actual terminal pads."""
    net = layout.nets[reference]
    returns = tuple(s.layer for s in net.sheets)
    job = Task(
        layout.path,
        {reference: net},
        layout.layers,
        layout.pads,
        returns,
        dict(enumerate(circuit.ports)),
        [],
        {},
        reference,
        reference,
    )
    g = Graph(is_ground=True)
    nodes = {}
    with job.path.open("rb") as f, mmap(f.fileno(), 0, access=ACCESS_READ) as data:
        _net(data, job, reference, net, g, nodes, max_hz)
    pins = {key: nodes[key][3] for key, (name, _) in layout.terminals.items() if name == reference}
    sheets = {}
    for layer, patches in g.surfaces.items():
        points, ids = zip(*patches)
        sheets[layer] = cKDTree(np.vstack(points)), np.concatenate(ids)
    if not sheets:
        raise ValueError("GND 삼각형 메시를 구성할 수 없습니다.")
    # Some simple files give a pad on an outer layer but omit its access via.
    connected = {g.root(int(p)) for _, ids in sheets.values() for p in ids}
    for group in g.edges.values():
        for i, j, _ in group:
            connected.add(g.root(i))
            connected.add(g.root(j))
    for key, i in pins.items():
        if g.root(i) in connected:
            continue
        x, y, layer, _ = nodes[key]
        metal = layout.layers[layer]
        other = min(sheets, key=lambda k: abs(metal.z - layout.layers[k].z))
        tree, ids = sheets[other]
        gap, j = tree.query((x, y))
        h = abs(metal.z - layout.layers[other].z)
        if gap > 2.1e-3 or not h:
            raise ValueError(f"GND 단자 도체 연결 확인 필요 · {key}")
        r = 25e-6
        g.copper(
            i, int(ids[j]), h / (pi * r * r * metal.sigma), MU * h / (2 * pi) * log1p(0.25e-3 / r), 0.0
        )
        g.warnings.add("도체 연결이 없는 GND 패드에 인접층 접근 비아 추정")
    for p in circuit.ports:
        for t in p.negative[1:]:
            g.tie(pins[p.negative[0]], pins[t])
    for part in circuit.parts:
        if part.a in pins and part.b in pins:
            g.edges["part", part.model, 0.0, 0.0].append((pins[part.a], pins[part.b], 1.0))
    for s in net.sheets:
        for other, c, loss, sites in s.returns:
            if s.layer in sheets and other in sheets:
                a, b = [sheets[k][1][sheets[k][0].query(sites)[1]] for k in (s.layer, other)]
                g.edges["cap", loss].extend(zip(a, b, np.full(len(a), c / len(a))))
    del nodes, connected
    roots = np.fromiter((g.root(i) for i in range(len(g.parent))), np.int32)
    base = np.cumsum(roots == np.arange(len(roots)), dtype=np.int32) - 1
    idx = base[roots] - 1
    del g.parent, roots, base
    edges = defaultdict(list)
    for key, rows in g.edges.items():
        block = np.asarray(rows, float)
        rows.clear()
        if len(block):
            edges[key].append(
                (idx[block[:, 0].astype(int)], idx[block[:, 1].astype(int)], block[:, 2].copy())
            )
    for key, a, b, w in g.tri_edges:
        edges[key].append((idx[a], idx[b], w))
    bundles = []
    for key, groups in edges.items():
        a, b, w = (np.concatenate(v) for v in zip(*groups))
        keep = a != b
        if np.any(keep):
            bundles.append((key, a[keep], b[keep], w[keep]))
        groups.clear()
    pins = {k: idx[i] for k, i in pins.items()}
    negative = np.array([pins[p.negative[0]] for p in circuit.ports])
    surfaces = {layer: (tree, idx[ids]) for layer, (tree, ids) in sheets.items()}
    return Ground(
        surfaces,
        pins,
        negative,
        bundles,
        int(idx.max() + 1),
        g.cells,
        g.boundaries,
        g.subgrid,
        g.warnings,
    )
