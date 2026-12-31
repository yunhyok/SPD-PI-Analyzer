"""Quasi-static network extraction in SI units, with one work item per connected rail group."""

from __future__ import annotations

import itertools
from collections import defaultdict
from dataclasses import dataclass
from math import cos, hypot, log, log1p, pi, radians, sin, sqrt
from mmap import ACCESS_READ, mmap
from pathlib import Path

import numpy as np
import shapely as sh
from scipy.spatial import cKDTree

from .layout import Layer, Net, attrs, length, record

MU = 4e-7 * pi
EPS = 8.8541878128e-12


def pair_planes(layout, reference):
    """Use intersecting facing copper. Each active sheet carries its own displacement current."""
    layers = layout.layers
    groups = defaultdict(list)
    pairs = defaultdict(complex)
    for name, net in layout.nets.items():
        for sheet in net.sheets:
            groups[sheet.layer].append((name, sheet))
    ordered = sorted(groups, key=lambda k: layers[k].z)
    for top, bottom in itertools.pairwise(ordered):
        a, b = layers[top], layers[bottom]
        distance = b.z - a.z - (a.t + b.t) / 2
        if distance < 1e-10:
            raise ValueError(f"도체층 사이 유전체 두께 확인 필요 · {top}, {bottom}")
        for u, first in groups[top]:
            for v, second in groups[bottom]:
                if u == v or not first.shape.intersects(second.shape):
                    continue
                area = first.shape.intersection(second.shape).area * first.fill * second.fill
                if area <= 0:
                    continue
                c = EPS * a.er * area / distance
                mutual = reference is not None and reference not in (u, v)
                if mutual:
                    pairs[(u, top), (v, bottom)] += c * complex(1.0, -a.loss)
                for name, sheet in ((u, first), (v, second)):
                    if name == reference:
                        continue
                    sheet.capacitance += c
                    sheet.loss += c * a.loss
                    sheet.gap += area / distance
                    if mutual:
                        sheet.mutual += c
    for name, net in layout.nets.items():
        for sheet in net.sheets:
            layer = layers[sheet.layer]
            if sheet.gap:
                sheet.gap = sheet.shape.area * sheet.fill / sheet.gap
                sheet.loss /= sheet.capacitance
            else:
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
        with layout.path.open("rb") as f, mmap(f.fileno(), 0, access=ACCESS_READ) as data:
            for pin, (net, offset) in layout.terminals.items():
                if net == ref:
                    ground[pin] = attrs(record(data, offset))["layer"]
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


class Graph:
    def __init__(self):
        self.parent = [0]
        self.edges = defaultdict(list)
        self.taps = defaultdict(list)
        self.ports = {}
        self.warnings = set()
        self.cells = 0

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


def _mesh(g, name, sheet, layer, locations):
    """Rectangular finite-volume cells and logarithmic contact spreading inside a cell."""
    x, y, pins = (np.asarray(a) for a in zip(*locations)) if locations else (np.empty(0),) * 3
    target = max(10e-6, sqrt(sheet.shape.area / 850))
    for polygon in sh.get_parts(sheet.shape):
        if polygon.area <= 0:
            continue
        sh.prepare(polygon)
        inside = np.flatnonzero(sh.intersects_xy(polygon, x, y))
        if not inside.size:
            continue
        x0, y0, x1, y1 = polygon.bounds
        pitch = max(target, sqrt((x1 - x0) * (y1 - y0) / 3000), max(x1 - x0, y1 - y0) / 160)
        nx, ny = max(1, round((x1 - x0) / pitch)), max(1, round((y1 - y0) / pitch))
        dx, dy = (x1 - x0) / nx, (y1 - y0) / ny
        xs, ys = x0 + dx * (np.arange(nx) + 0.5), y0 + dy * (np.arange(ny) + 0.5)
        xx, yy = np.meshgrid(xs, ys)
        valid = sh.intersects_xy(polygon, xx, yy)
        if not valid.any():
            xx[0, 0], yy[0, 0] = polygon.representative_point().coords[0]
            valid[0, 0] = True
        cell = np.full(valid.shape, -1, dtype=int)
        ids = [g.new() for _ in range(int(valid.sum()))]
        cell[valid] = ids
        g.cells += len(ids)
        fraction = min(sheet.fill, sheet.fill * polygon.area / (len(ids) * dx * dy))
        area_ratio = polygon.area / sheet.shape.area / len(ids)
        r = 2 / (layer.sigma * layer.t * max(0.02, fraction))
        ell = MU * sheet.gap / max(0.02, fraction)
        skin = MU * layer.sigma * (layer.t / 2) ** 2
        for i, j in zip(*np.nonzero(valid)):
            k = int(cell[i, j])
            if i and cell[i - 1, j] >= 0:
                g.copper(k, int(cell[i - 1, j]), r * dy / dx, ell * dy / dx, skin)
            if j and cell[i, j - 1] >= 0:
                g.copper(k, int(cell[i, j - 1]), r * dx / dy, ell * dx / dy, skin)
            if sheet.capacitance:
                g.edges["cap", sheet.loss].append((k, 0, sheet.capacitance * area_ratio))
            if sheet.mutual:
                g.taps[name, sheet.layer].append((k, sheet.mutual * area_ratio))
        tree = cKDTree(np.column_stack((xx[valid], yy[valid])))
        dist, links = tree.query(np.column_stack((x[inside], y[inside])))
        for index, offset, d in zip(inside, links, dist):
            squares = log1p(max(d, 0.25 * sqrt(dx * dy)) / 40e-6) / (2 * pi)
            g.copper(int(pins[index]), ids[offset], r * squares, ell * squares, skin)


def _net(data, job, name, net, g, nodes):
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
    stray = defaultdict(float)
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
            r = distance / (metal.sigma * pi * (outer**2 - inner**2))
            ell = MU * distance / (2 * pi) * log1p(0.25e-3 / outer)
            skin = MU * metal.sigma * ((outer - inner) / 2) ** 2
            # A plated through via may contact several power planes between its endpoints.
            steps = [(0.0, i), (1.0, j)]
            for middle in plane_layers:
                if (pad_name, middle) not in job.pads:
                    continue
                t = (job.layers[middle].z - metal.z) / (job.layers[other].z - metal.z)
                if 0 < t < 1:
                    point = x + t * (xx - x), y + t * (yy - y), middle
                    if point not in unique:
                        unique[point] = g.new()
                        by_layer[middle].append((*point[:2], unique[point]))
                    steps.append((t, unique[point]))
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
            g.copper(i, j, r, ell, skin)
        if job.reference and ell > 0:
            # Quasi-TEM pi section: L' C' = mu epsilon. Keep loading at both physical ends.
            cap = 0.5 * MU * EPS * metal.er * distance**2 / ell
            stray[i, metal.loss] += cap
            stray[j, metal.loss] += cap
    for (i, loss), cap in stray.items():
        g.edges["cap", loss].append((i, 0, cap))
    for sheet in net.sheets:
        _mesh(g, name, sheet, job.layers[sheet.layer], by_layer[sheet.layer])


def extract(job):
    g, nodes = Graph(), {}
    with job.path.open("rb") as f, mmap(f.fileno(), 0, access=ACCESS_READ) as data:
        for name, net in job.nets.items():
            _net(data, job, name, net, g, nodes)

    def terminal(group):
        ids = [nodes[k][3] for k in group]
        for i in ids[1:]:
            g.tie(ids[0], i)
        return ids[0]

    def access(pin):
        layer = job.layers[job.ground[pin]]
        d = min(abs(layer.z - job.layers[k].z) for k in job.returns)
        radius = 25e-6
        return d / (pi * radius**2 * layer.sigma), MU * d / (2 * pi) * log1p(0.25e-3 / radius)

    ground_nodes = {}
    for index, port in job.ports.items():
        positive = terminal(port.positive)
        if job.reference:
            negative = 0
            group = frozenset(port.negative)
            if group not in ground_nodes:
                r, ell = np.mean([access(k) for k in group], axis=0) / len(group)
                neg = g.new()
                g.copper(neg, 0, r, ell, 0.0)
                ground_nodes[group] = neg
            negative = ground_nodes[group]
        else:
            negative = terminal(port.negative)
            if not g.ports:
                g.tie(negative, 0)
        g.ports[index] = positive, negative
    for part in job.parts:
        a, b = part.a, part.b
        if a in job.ground:
            a, b = b, a
        i = nodes[a][3]
        if b in job.ground:
            r, ell = access(b)
            j = 0
        else:
            j, r, ell = nodes[b][3], 0.0, 0.0
        g.edges["part", part.model, r, ell].append((i, j, 1.0))
    return g
