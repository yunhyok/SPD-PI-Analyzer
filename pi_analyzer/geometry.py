"""Quasi-static network extraction in SI units, with one work item per connected rail group."""

from __future__ import annotations

import copy
import itertools
from collections import defaultdict
from dataclasses import dataclass, field
from math import cos, exp, hypot, log, log1p, pi, radians, sin
from mmap import ACCESS_READ, mmap
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .apertures import electric_fill
from .fields import quadrature
from .layout import Layer, Net, attrs, length, record
from .mesh import EPS, MU, patches, planar
from .returns import barrels, loop_factor, loop_matrix, microvia_factors, spans


def pair_planes(layout, reference):
    """Use intersecting facing copper. Each active sheet carries its own displacement current."""
    layers = layout.layers
    groups = defaultdict(list)
    pairs = []
    for name, net in layout.nets.items():
        for sheet in net.sheets:
            sheet.contacts = {}
            sheet.returns = []
            sheet.split = 0.0
            sheet.capacitance = sheet.loss = sheet.gap = 0.0
            groups[sheet.layer].append((name, sheet))
    ordered = sorted(groups, key=lambda k: layers[k].z)
    for top, bottom in itertools.pairwise(ordered):
        a, b = layers[top], layers[bottom]
        distance = b.z - a.z - (a.t + b.t) / 2
        if distance < 1e-10:
            raise ValueError(f"도체층 사이 유전체 두께 확인 필요 · {top}, {bottom}")
        fills = {
            id(s): electric_fill(s, distance) for group in (groups[top], groups[bottom]) for _, s in group
        }
        for u, first in groups[top]:
            for v, second in groups[bottom]:
                if (u == v and u != reference) or not first.shape.intersects(second.shape):
                    continue
                region = first.shape.intersection(second.shape)
                area = region.area * first.fill * second.fill
                if area <= 0:
                    continue
                c = EPS * a.er * region.area * fills[id(first)] * fills[id(second)] / distance
                if u == v == reference:
                    first.returns.append((bottom, c, a.loss, quadrature(region)))
                elif u == reference:
                    second.returns.append((top, c, a.loss, None))
                elif v == reference:
                    first.returns.append((bottom, c, a.loss, None))
                mutual = reference is not None and reference not in (u, v)
                if mutual:
                    pair = len(pairs)
                    sites = quadrature(region)
                    pairs.append(((u, top), (v, bottom)))
                for name, sheet in ((u, first), (v, second)):
                    if name != reference:
                        sheet.capacitance += c
                        sheet.loss += c * a.loss
                    sheet.gap += area / distance
                    if sheet is first:
                        sheet.split += area / distance
                    if mutual:
                        sheet.contacts[pair] = (sites, c, area / distance)
    for name, net in layout.nets.items():
        for sheet in net.sheets:
            layer = layers[sheet.layer]
            if sheet.gap:
                side = sheet.split / sheet.gap
                sheet.split = side**2 + (1 - side) ** 2
                sheet.contacts = {
                    p: (xy, cv / sheet.capacitance, hv / sheet.gap)
                    for p, (xy, cv, hv) in sheet.contacts.items()
                }
                sheet.gap = sheet.shape.area * sheet.fill / sheet.gap
                if sheet.capacitance:
                    sheet.loss /= sheet.capacitance
            else:
                sheet.split = 1.0
                sheet.gap = return_gap(layer, layers, ordered)
    return pairs


def return_gap(layer, layers, returns):
    return min(
        (abs(layer.z - layers[k].z) - (layer.t + layers[k].t) / 2 for k in returns if layers[k] != layer),
        default=0.2e-3,
    )


@dataclass
class Task:
    path: Path
    nets: dict[str, Net]
    layers: dict[str, Layer]
    pads: dict
    returns: tuple
    ports: dict
    parts: list
    ground: dict
    reference: str | None
    name: str
    return_vias: dict = field(default_factory=dict)
    neighbours: dict = field(default_factory=dict)
    short_returns: dict = field(default_factory=dict)
    clearances: dict = field(default_factory=dict)


def plan(layout, circuit):
    labels = {k: v[0] for k, v in layout.terminals.items()}
    pos = {labels[k] for p in circuit.ports for k in p.positive}
    neg = {labels[k] for p in circuit.ports for k in p.negative}
    ref = next(iter(neg)) if len(neg) == 1 and not neg & pos else None
    if ref is not None and not layout.nets[ref].sheets:
        ref = None
    returns = tuple(s.layer for s in layout.nets[ref].sheets) if ref else ()
    if ref is None and any(n.sheets for n in layout.nets.values()):
        raise ValueError("평면 해석은 동일한 기준 NET의 음극 단자와 기준면이 필요합니다.")
    pairs = pair_planes(layout, ref)
    parent = {k: k for k in layout.nets if k != ref}

    def root(net):
        while parent[net] != net:
            net = parent[net]
        return net

    def join(names):
        group = {root(labels[k]) for k in names if labels[k] != ref}
        if group:
            first = min(group)
            for name in group:
                parent[name] = first

    for p in circuit.ports:
        join(p.positive + p.negative)
    for part in circuit.parts:
        join((part.a, part.b))
    tasks = {}
    for name in parent:
        if root(name) == name:
            tasks[name] = Task(
                layout.path, {}, layout.layers, layout.pads, returns, {}, [], {}, ref, name
            )
    for name in parent:
        tasks[root(name)].nets[name] = layout.nets[name]
    ground = {}
    if ref is not None:
        grid = barrels(layout, ref)
        paths = spans(layout.layers, grid)
        openings = {s.layer: s.apertures[:, :3] for s in layout.nets[ref].sheets if len(s.apertures)}
        for task in tasks.values():
            task.return_vias = paths
            task.short_returns = {span: a for span, a in grid.items() if span not in paths}
            task.clearances = openings
        with layout.path.open("rb") as f, mmap(f.fileno(), 0, access=ACCESS_READ) as data:
            for pin, (net, offset) in layout.terminals.items():
                if net == ref:
                    row = attrs(record(data, offset))
                    ground[pin] = (row["layer"], length(row["x"]), length(row["y"]))
    for i, p in enumerate(circuit.ports):
        task = tasks[root(labels[p.positive[0]])]
        task.ports[i] = p
        if ref:
            task.ground.update((pin, ground[pin]) for pin in p.negative)
    for part in circuit.parts:
        a, b = labels[part.a], labels[part.b]
        if a == b == ref:
            continue
        task = tasks[root(b if a == ref else a)]
        task.parts.append(part)
        if ref in (a, b):
            pin = part.a if a == ref else part.b
            task.ground[pin] = ground[pin]
    jobs = [task for task in tasks.values() if task.ports]
    if len(jobs) != len(tasks):
        raise ValueError("포트와 연결되지 않은 수동소자 NET이 있습니다. 활성 NET을 확인하세요.")
    return sorted(jobs, key=lambda t: -sum(len(n.nodes) for n in t.nets.values())), pairs


@dataclass
class Bridge:
    spec: tuple
    total: float
    weights: np.ndarray
    pins: tuple
    sites: list
    sheet: tuple | None


class Graph:
    def __init__(self, is_ground=False, seeds=None):
        self.is_ground = is_ground
        # None keeps the uniform mesh. A mapping of extra vertices per sheet selects h-adaptation.
        self.seeds = seeds
        self.meshes = []
        self.surfaces = defaultdict(list)
        self.tri_edges = []
        self.bridges = []
        self.boundaries = 0
        self.subgrid = 0
        self.parent = [0]
        self.edges = defaultdict(list)
        self.taps = defaultdict(list)
        self.modes = []
        self.parallel = []
        self.bundles = []
        self.drills = {}
        self.ports = {}
        self.warnings = set()
        self.cells = 0

    def fork(self, seeds):
        """The wires of this graph, to be meshed again. Rows are shared, containers are not."""
        g = copy.copy(self)
        g.seeds, g.meshes = seeds, []
        g.parent = self.parent.copy()
        g.edges = defaultdict(list, {k: v.copy() for k, v in self.edges.items()})
        g.taps = defaultdict(list, {k: v.copy() for k, v in self.taps.items()})
        g.surfaces, g.tri_edges = defaultdict(list), []
        g.bridges, g.modes, g.warnings = self.bridges.copy(), self.modes.copy(), self.warnings.copy()
        return g

    def bridge(self, spec, ids, weights, pins=(), sites=None, total=None, sheet=None):
        if total is None:
            total = sum(weights)
        if total <= 0:
            return
        shape = np.asarray(weights) / total
        self.bridges.append((Bridge(spec, total, shape, pins, sites or [], sheet), list(zip(ids, shape))))

    def new(self):
        i = len(self.parent)
        self.parent.append(i)
        return i

    def root(self, i):
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def tie(self, a, b):
        i, j = self.root(a), self.root(b)
        self.parent[max(i, j)] = min(i, j)

    def copper(self, i, j, r, inductance, skin):
        if r <= 0:
            self.tie(i, j)
            return
        # Normalize by DC conductance. Many thousands of segments share one material and cross-section.
        key = ("metal", round(inductance / r, 16), round(skin, 16))
        self.edges[key].append((i, j, 1 / r))
        return key, len(self.edges[key]) - 1


def _microvias(g, groups, job=None, stray=None):
    """Resolve even and odd currents in close parallel pairs. Do not pair isolated barrels."""
    for (_layer, _other, r, ell, skin, radius, height), rows in groups.items():
        used = set()
        xy = np.asarray([row[:2] for row in rows])
        unit = MU * height / (2 * pi)
        inductances = np.full(len(rows), ell)
        skin_factors = np.ones(len(rows))
        if job is not None:
            returns = job.short_returns
            neighbours = returns.get((_layer, _other), returns.get((_other, _layer)))
            if neighbours is not None:
                apertures = [
                    (job.layers[end].t, job.clearances[end])
                    for end in (_layer, _other)
                    if end in job.clearances
                ]
                factors, skin_factors = microvia_factors(xy, neighbours, radius, height, apertures)
                inductances = unit * factors
            metal = job.layers[_layer]
            for (x, y, i, j), inductance in zip(rows, inductances):
                cap = 0.5 * MU * EPS * metal.er * height**2 / inductance
                stray[metal.loss][i, _layer, x, y] += cap
                stray[metal.loss][j, _other, x, y] += cap
        if len(rows) > 1:
            d, ix = cKDTree(xy).query(xy, k=2)
            for a, (gap, b) in enumerate(zip(d[:, 1], ix[:, 1])):
                if b <= a or ix[b, 1] != a or not 2 * radius <= gap <= 6.5 * radius:
                    continue
                ell = 0.5 * (inductances[a] + inductances[b])
                mutual = ell - unit * log(gap / radius)
                if not 0 < mutual < ell:
                    continue
                loss = skin * (0.5 * (skin_factors[a] + skin_factors[b])) ** 2
                plus = g.copper(*rows[a][2:], r, ell + mutual, loss)
                minus = g.copper(*rows[b][2:], r, ell - mutual, loss)
                g.parallel.append((plus, minus))
                used.update((a, b))
        for a, (_, _, u, v) in enumerate(rows):
            if a not in used:
                g.copper(u, v, r, inductances[a], skin * skin_factors[a] ** 2)


def _net(data, job, name, net, g, nodes, max_hz, calls=None):
    by_layer = defaultdict(list)
    lands = defaultdict(list)
    unique = {}
    for offset in net.nodes:
        line = record(data, offset)
        key = line.split(None, 1)[0].partition("::")[0]
        a = attrs(line)
        x, y, layer = length(a["x"]), length(a["y"]), a["layer"]
        if key in nodes or layer not in job.layers:
            raise ValueError(f"중복 Node 또는 적층 확인 필요 · {key}, {layer}")
        if (x, y, layer) not in unique:
            unique[x, y, layer] = g.new()
            by_layer[layer].append((x, y, unique[x, y, layer]))
        nodes[key] = x, y, layer, unique[x, y, layer]
        if "padstack" in a:
            pad = a["padstack"]
            dims = job.pads.get((pad, layer), job.pads.get((pad, "DefaultLibLayer")))
            if dims:
                angle = radians(float(a.get("absoluterotation", "0")))
                lands[layer].append((x, y, nodes[key][3], *dims, cos(angle), sin(angle)))
    # A via may land within a pin pad without an explicit trace from the pin centre.
    for layer, pads in lands.items():
        locations = by_layer[layer]
        tree = cKDTree([(x, y) for x, y, _ in locations])
        for x, y, i, w, h, cs, sn in pads:
            for index in tree.query_ball_point((x, y), hypot(w, h) + 1e-12):
                xx, yy, j = locations[index]
                dx, dy = xx - x, yy - y
                if not h or (abs(cs * dx + sn * dy) <= w + 1e-12 and abs(cs * dy - sn * dx) <= h + 1e-12):
                    g.tie(i, j)
    gaps = {key: return_gap(layer, job.layers, job.returns) for key, layer in job.layers.items()}
    stray = defaultdict(lambda: defaultdict(float))
    groups = defaultdict(list)
    bundles = defaultdict(list)
    plane_layers = {s.layer for s in net.sheets}
    for offset in net.lines:
        line = record(data, offset)
        a = attrs(line)
        via = line[:3].lower() == "via"
        first, last = ("uppernode", "lowernode") if via else ("startingnode", "endingnode")
        x, y, layer, i = nodes[a[first].partition("::")[0]]
        xx, yy, other, j = nodes[a[last].partition("::")[0]]
        if i == j:
            continue
        metal = job.layers[layer]
        if via:
            distance = abs(metal.z - job.layers[other].z)
            if distance <= 0:
                raise ValueError("동일 층 Via · " + line.split()[0])
            pad_name = a.get("padstack", "~DefaultPadStack")
            pad = job.pads.get(pad_name)
            if "backdrilledfrom" in a:
                raise ValueError("백드릴 비아는 지원하지 않습니다.")
            if not pad:
                g.warnings.add("홀 치수가 없는 비아에 반경 50 µm의 구리 충진 가정")
            outer, inner = pad or (50e-6, 0.0)
            if not 0 <= inner < outer:
                raise ValueError(f"비아 반경 확인 필요 · {a.get('padstack')}")
            for end, node in ((layer, i), (other, j)):
                if end in plane_layers:
                    w, h = job.pads.get((pad_name, end), (outer, 0.0))
                    g.drills[node] = max(g.drills.get(node, 0.0), outer, min(w, h) if h else w)
            r = distance / (metal.sigma * pi * (outer**2 - inner**2))
            factor = None if g.is_ground else loop_factor(job, x, y, layer, other, outer)
            ell = MU * distance / (2 * pi) * (factor or log1p(0.25e-3 / outer))
            # Preserve the exact DC area and the high-frequency outer circumference.
            skin = MU * metal.sigma * ((outer**2 - inner**2) / (2 * outer)) ** 2
            # A plated through via may contact several power planes between its endpoints.
            steps = [(0.0, i), (1.0, j)]
            for middle in sorted(plane_layers):
                if (pad_name, middle) not in job.pads:
                    continue
                t = (job.layers[middle].z - metal.z) / (job.layers[other].z - metal.z)
                if 0 < t < 1:
                    point = x + t * (xx - x), y + t * (yy - y), middle
                    if point not in unique:
                        unique[point] = g.new()
                        by_layer[middle].append((*point[:2], unique[point]))
                    steps.append((t, unique[point]))
                    g.drills[unique[point]] = outer
            if (
                len(steps) == 2
                and distance <= 4 * outer
                and job.reference
                and not g.is_ground
                and (x, y) == (xx, yy)
            ):
                # Integrate ln(D/r) across the barrel and the two half-thickness lands.
                widening = 0.0
                for end in (layer, other):
                    w, h = job.pads.get((pad_name, end), (outer, 0.0))
                    widening += job.layers[end].t / 2 * log(max(1.0, (min(w, h) if h else w) / outer))
                radius = outer * exp(widening / distance)
                groups[layer, other, r, ell, skin, radius, distance].append((x, y, i, j))
                continue
            elif len(steps) == 2 and factor:
                edge = g.copper(i, j, r, ell, skin)
                bundles[layer, other, outer, r, skin, distance].append((x, y, edge))
            else:
                for (ta, u), (tb, v) in itertools.pairwise(sorted(steps)):
                    g.copper(u, v, (tb - ta) * r, (tb - ta) * ell, skin)
        else:
            if layer != other:
                raise ValueError("서로 다른 층의 Trace · " + line.split()[0])
            width = length(a["width"]) if "width" in a else metal.width
            if "width" not in a and width == 0:
                width = 0.1e-3
                g.warnings.add("배선과 층에 폭 지정이 없는 경우 기본 100 µm 적용")
            end_width = length(a["endingwidth"]) if "endingwidth" in a else width
            if min(width, end_width) <= 2 * metal.narrowing:
                raise ValueError("배선 폭 확인 필요 · " + line.split()[0])
            width -= metal.narrowing
            end_width -= metal.narrowing
            if width != end_width:
                width = (end_width - width) / log(end_width / width)
            distance = hypot(x - xx, y - yy)
            r = distance / (metal.sigma * width * metal.t)
            ell = MU * distance / (2 * pi) * log1p(2 * pi * gaps[layer] / (width + metal.t))
            skin = MU * metal.sigma * (metal.t / 2) ** 2
            if job.reference and not g.is_ground:
                # A filament at height h has a Lorentzian return profile of effective width 2*pi*h.
                surface = width / (width + 2 * metal.t) + width / (width + 2 * pi * gaps[layer])
                skin = MU * metal.sigma * (metal.t * max(0.5, surface)) ** 2
            g.copper(i, j, r, ell, skin)
        if job.reference and not g.is_ground and ell > 0:
            # Quasi-TEM pi section: L' C' = mu epsilon. Keep loading at both physical ends.
            cap = 0.5 * MU * EPS * metal.er * distance**2 / ell
            stray[metal.loss][i, layer, x, y] += cap
            stray[metal.loss][j, other, xx, yy] += cap
    _microvias(g, groups, job, stray)
    for (layer, other, outer, r, skin, h), rows in bundles.items():
        if 1 < len(rows) <= 128:
            xy = np.array([item[:2] for item in rows])
            matrix, loss = loop_matrix(job, xy, layer, other, outer, with_skin=True)
            g.bundles.append(([item[2] for item in rows], skin, matrix * (MU * h / (2 * pi * r)), loss))
    nearest = (
        {
            layer: min(job.returns, key=lambda k: abs(job.layers[k].z - metal.z))
            for layer, metal in job.layers.items()
        }
        if job.returns
        else {}
    )
    for loss, charges in stray.items():
        ids, layers, xs, ys = zip(*charges)
        key = ("cap", loss)
        g.edges[key].extend((i, 0, w) for i, w in zip(ids, charges.values()))
        sites = defaultdict(list)
        for index, l in enumerate(layers):
            sites[nearest[l]].append(index)
        xy = np.column_stack((xs, ys))
        g.bridge(
            key, ids, list(charges.values()), sites=[(k, np.asarray(j), xy[j]) for k, j in sites.items()]
        )
    ports = set()
    for port in job.ports.values():
        for pin in port.negative if g.is_ground else port.positive:
            if pin in nodes:
                x, y, layer, _ = nodes[pin]
                ports.add((x, y))
    launches = sorted(ports)
    for sheet in net.sheets:
        if calls is None:
            planar(g, name, sheet, job.layers[sheet.layer], by_layer[sheet.layer], max_hz, data, launches)
        else:
            calls.append((name, sheet, job.layers[sheet.layer], by_layer[sheet.layer], max_hz, launches))


def sheets(job, base, calls, seeds, check):
    """Mesh the sheets of a wired graph with the given extra vertices."""
    g = base.fork(seeds)
    with job.path.open("rb") as f, mmap(f.fileno(), 0, access=ACCESS_READ) as data:
        for *args, launches in calls:
            check()
            planar(g, *args, data, launches)
    return g


def extract(job, max_hz=2e9, calls=None):
    """The network of one rail group. With `calls`, the sheets are left for `sheets` to mesh."""
    g, nodes = Graph(), {}
    with job.path.open("rb") as f, mmap(f.fileno(), 0, access=ACCESS_READ) as data:
        for name, net in job.nets.items():
            _net(data, job, name, net, g, nodes, max_hz, calls)

    def terminal(group):
        ids = [nodes[k][3] for k in group]
        for i in ids[1:]:
            g.tie(ids[0], i)
        return ids[0]

    for index, port in job.ports.items():
        positive = terminal(port.positive)
        if job.reference:
            negative = 0
        else:
            negative = terminal(port.negative)
            if not g.ports:
                g.tie(negative, 0)
        g.ports[index] = positive, negative
    loads = defaultdict(list)
    for part in job.parts:
        a, b = part.a, part.b
        if a in job.ground:
            a, b = b, a
        i = nodes[a][3]
        key = ("part", part.model, 0.0, 0.0)
        j = nodes[b][3] if b not in job.ground else 0
        g.edges[key].append((i, j, 1.0))
        if j == 0:
            loads[key].append((i, b))
    for key, items in loads.items():
        xy = np.array([job.ground[b][1:] for i, b in items])
        for idx in patches(xy, min(len(items), 4)):
            ids, pins = zip(*(items[i] for i in idx))
            g.bridge(key, ids, np.ones(len(ids)), pins=pins)
    return g
