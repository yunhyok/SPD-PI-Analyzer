"""Distributed reference conductor. Only one nodal potential is used as the gauge."""

from __future__ import annotations

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from math import log1p, pi
from mmap import ACCESS_READ, mmap

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.spatial import cKDTree

from .adapt import refine, settled
from .geometry import Graph, Task, _net
from .geometry import sheets as mesh_sheets
from .mesh import MU
from .reduce import admittance, halted
from .reference import basis, metric

# Radius of the access via that is assumed under a reference pad without copper.
LAND = 25e-6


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
    # Refinement passes, the last measured change, the starting cell count, and whether it settled.
    refinement: tuple = (0, None, 0, True)

    def indices(self, layer, xy):
        tree, ids = self.surfaces[layer]
        return ids[tree.query(xy)[1]]


def _fields(ground, meshes, max_hz, threads, check):
    """Return currents from each port sink to the part pads and to the sheet area it can reach."""
    coeff = [
        0.0 if e[0][0] == "part" else abs(admittance(e[0], 2j * pi * max_hz, None)) for e in ground.edges
    ]
    matrix = metric(ground, coeff)
    # A current that had to leave an island through its gauge node would be a false singularity.
    island = sparse.csgraph.connected_components(matrix, directed=False)[1]
    area = np.zeros(ground.size)
    for points, faces, _, _, ids, *_ in meshes:
        u, v = (points[faces[:, 1:]] - points[faces[:, 0, None]]).transpose(1, 0, 2)
        np.add.at(area, ids[faces], (np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]) / 6)[:, None])
    sinks = np.unique(ground.negative)
    pads = np.setdiff1d(np.fromiter(ground.pins.values(), int), sinks)
    rows, cols, values = [], [], []
    for sink in sinks:
        for nodes, weights in ((pads, np.ones(len(pads))), (np.flatnonzero(area), area[area > 0])):
            reached = island[nodes] == island[sink]
            nodes, weights = nodes[reached], weights[reached]
            if len(nodes):
                rows.append(np.r_[sink, nodes])
                cols.append(np.full(len(nodes) + 1, len(cols)))
                values.append(np.r_[1.0, -weights / weights.sum()])
    shape = ground.size, len(cols)
    # There is no column when every return pad is on a trace that reaches neither a part nor a sheet.
    rows, cols, values = (np.concatenate(v or [[]]) for v in (rows, cols, values))
    load = sparse.csr_matrix((values, (rows, cols)), shape=shape)
    check()
    with ThreadPoolExecutor(threads) as pool:
        field = basis(matrix, load, ground.negative, None, check, load.shape[1], pool)
    field = field[:, : load.shape[1]]
    energy = np.maximum((load.T @ field).diagonal(), 1e-300)
    return field, energy, {e[0]: c for e, c in zip(ground.edges, coeff)}


def build(layout, circuit, reference, max_hz, mesh=None, threads=1, check=halted, note=None):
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
    calls = None if mesh is None else []
    with job.path.open("rb") as f, mmap(f.fileno(), 0, access=ACCESS_READ) as data:
        _net(data, job, reference, net, g, nodes, max_hz, calls)
    if mesh is None:
        return _network(layout, circuit, reference, net, g, nodes)[0]
    g.access = []
    tolerance, passes = mesh
    seeds, last, cells, changes = {}, None, [], [None]
    for step in range(passes + 1):
        check()
        ground, meshes, bare = _network(
            layout, circuit, reference, net, mesh_sheets(job, g, calls, seeds, check), nodes
        )
        if step == 0 and bare:
            # An estimated access via becomes a contact with its own land, so that its
            # spreading term no longer follows the mesh. Mesh once more with these.
            for i, layer, xy, r, ell in bare:
                g.access.append((i, g.new(), r, ell))
                g.drills[g.access[-1][1]] = LAND
                next(c for c in calls if c[1].layer == layer)[3].append((*xy, g.access[-1][1]))
            ground, meshes, _ = _network(
                layout, circuit, reference, net, mesh_sheets(job, g, calls, seeds, check), nodes
            )
        cells.append(ground.cells)
        field, energy, scale = _fields(ground, meshes, max_hz, threads, check)
        # Without a field there is nothing to refine.
        done = not len(energy)
        if last is not None:
            changes.append(float(np.max(abs(energy - last) / energy)))
            done = settled(cells, changes, tolerance)
        if note:
            note(step, ground.cells, changes[-1])
        if done or step == passes:
            break
        last = energy
        grown = refine(
            seeds, meshes, [field[m[4]] for m in meshes], [scale[m[5]] / energy for m in meshes]
        )
        done = grown == 0 and (changes[-1] or 0) < tolerance
        if not grown or ground.cells + 2 * grown > max(4 * cells[0], cells[0] + 20000):
            break
    ground.refinement = step, changes[-1], cells[0], done
    return ground


def _network(layout, circuit, reference, net, g, nodes):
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
    for i, contact, r, ell in getattr(g, "access", ()):
        # The contact is missing when its vertex fell outside the copper that was meshed again.
        if g.root(contact) in connected:
            g.copper(i, contact, r, ell, 0.0)
            connected.add(g.root(i))
            g.warnings.add("도체 연결이 없는 GND 패드에 인접층 접근 비아 추정")
    bare = []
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
        barrel = h / (pi * LAND**2 * metal.sigma), MU * h / (2 * pi) * log1p(0.25e-3 / LAND)
        g.copper(i, int(ids[j]), *barrel, 0.0)
        g.warnings.add("도체 연결이 없는 GND 패드에 인접층 접근 비아 추정")
        # At the nearest vertex of the coarse mesh it could fall together with another via.
        copper = [s.shape for s in net.sheets if s.layer == other]
        sh.prepare(copper)
        inside = sh.intersects_xy(copper, x, y).any()
        for holes in (s.apertures for s in net.sheets if s.layer == other):
            # Small openings are kept apart from the outline.
            inside &= not (np.hypot(holes[:, 0] - x, holes[:, 1] - y) < np.sqrt(holes[:, 2] / pi)).any()
        # On the rim itself the contact would be lost to rounding.
        at = (x, y) if inside else tree.data[j] + (tree.data[j] - (x, y)) * LAND / max(gap, LAND)
        bare.append((i, other, at, *barrel))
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
    del connected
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
    meshes = [(*m[:4], idx[m[4]], *m[5:]) for m in g.meshes]
    network = Ground(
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
    return network, meshes, bare
