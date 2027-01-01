"""Harness of the verifier: put a tree first on sys.path, then import this.

run(path, hz, mode, scale, spec, rings)   one analysis. `rings` resolves every land as a tied disc and turns the contact rule off.
"""
import pathlib
import sys
import time
from contextlib import ExitStack
from unittest.mock import patch

import numpy as np
import shapely as sh
from scipy.spatial import cKDTree

HERE = pathlib.Path(__file__).parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

from pi_analyzer import adapt, api, ground, mesh, reduce  # noqa: E402

TRI = mesh.triangulate
MODES0 = dict(adapt.MODES)


def rings(polygon, contacts, lands, h, ratio=0.13, count=48):
    """Graded vertices: on every land circle, then outwards with a spacing of `ratio` times the distance to the land."""
    edge = polygon.boundary
    cand = []
    for c, a in zip(contacts, lands):
        r, k = a * (1 - 1e-7), 0
        while True:
            step = r * 2 * np.pi / count
            if step > h and k:
                break
            t = (np.arange(count) + 0.5 * (k % 2)) * 2 * np.pi / count
            p = c + r * np.column_stack((np.cos(t), np.sin(t)))
            p = p[sh.contains_xy(polygon, *p.T)]
            if len(p):
                p = p[sh.distance(sh.points(p), edge) > 0.35 * step]
            cut = sh.get_coordinates(edge.intersection(sh.Point(*c).buffer(r, quad_segs=90).exterior)).reshape(-1, 2)
            q = np.vstack((cut, p)) if len(cut) else p
            cand += [(step, k, *xy) for xy in q]
            r, k = r * (1 + ratio), k + 1
    if not cand:
        return np.empty((0, 2))
    cand = np.array(sorted(cand))
    # A vertex of an outer ring may not fall into another land, nor crowd a finer one.
    tree = cKDTree(contacts)
    inside = np.zeros(len(cand), bool)
    for i, near in enumerate(tree.query_ball_point(cand[:, 2:], lands.max())):
        d = np.linalg.norm(contacts[near] - cand[i, 2:], axis=1)
        inside[i] = cand[i, 1] > 0 and (d < 1.02 * lands[near]).any()
    cand = cand[~inside]
    kept = np.empty((0, 2))
    steps = cand[:, 0]
    start = 0
    while start < len(cand):
        stop = np.searchsorted(steps, steps[start] * (1 + 1e-9), side="right")
        block = cand[start:stop, 2:]
        if len(kept):
            block = block[cKDTree(kept).query(block)[0] > 0.55 * steps[start]]
        good = []
        for p in block:
            if not good or np.linalg.norm(np.array(good) - p, axis=1).min() > 0.45 * steps[start]:
                good.append(p)
        if good:
            kept = np.vstack((kept, good))
        start = stop
    return kept


class Runner:
    def __init__(self):
        self.scale, self.rings, self.history = 1.0, False, []

    def _tri(self, polygon, pitch, contacts, seeds=None, clear=None):
        h = pitch * self.scale
        if not self.rings:
            return TRI(polygon, h, contacts, *(() if clear is None and seeds is None else (seeds, clear)))
        xmin, ymin, xmax, ymax = polygon.bounds
        extra = rings(polygon, contacts, clear / 1.25, h) if len(contacts) else np.empty((0, 2))
        if seeds is not None:
            extra = np.vstack((extra, seeds))
        return TRI(polygon, h, contacts, extra, None)

    def run(self, path, hz, mode, scale=1.0, spec=None, rings=False, **kw):
        self.scale, self.rings, self.history = scale, rings, []
        rail, gnd = reduce.refined, ground.build

        def spy(label, note):
            def report(step, cells, change):
                self.history.append((label, step, cells, change))
                if note:
                    note(step, cells, change)
            return report

        def refined(job, hz, models, tolerance, passes, threads=1, check=reduce.halted, note=None):
            return rail(job, hz, models, tolerance, passes, threads, check, spy(job.name, note))

        def build(layout, circuit, reference, max_hz, mesh=None, threads=1, check=reduce.halted, note=None):
            return gnd(layout, circuit, reference, max_hz, mesh, threads, check, spy("GND", note))

        def none(points, a, b, weights, pins, *_):
            empty = np.empty(0, int)
            return np.zeros(len(pins)), (empty, empty, np.zeros(0)), np.zeros(len(points), bool)

        cpu = time.process_time()
        with ExitStack() as stack:
            stack.enter_context(patch("pi_analyzer.mesh.triangulate", self._tri))
            stack.enter_context(patch("pi_analyzer.reduce.refined", refined))
            stack.enter_context(patch("pi_analyzer.ground.build", build))
            stack.enter_context(patch.dict(adapt.MODES, {"x": spec} if spec else {}))
            if rings:
                stack.enter_context(patch("pi_analyzer.mesh.wells", none))
            kw = {"backend": "cpu", "workers": 1, **kw}
            r = api.analyze(path, hz, mesh="x" if spec else mode, **kw)
        self.cpu = time.process_time() - cpu
        return r


def write(name, text):
    path = OUT / f"{name}.spd"
    if not path.exists() or path.read_text(encoding="ascii") != text:
        path.write_text(text, encoding="ascii")
    return path


def cells(r):
    def grab(tag):
        rows = [d for d in r.details if tag in d]
        return int(rows[0].split(tag)[1].split("개")[0].replace(",", "")) if rows else 0
    return grab("전원면 삼각형 "), grab("GND 삼각형 ")


def told(r):
    return any("적응형 메시 · 목표" in w for w in r.warnings)


def passes(r):
    line = [d for d in r.details if d.startswith("적응형 메시")]
    if not line:
        return "-"
    return line[0].split("전원면 세분화 ")[1].split("회")[0] + "+" + line[0].split("GND 세분화 ")[1].split("회")[0]


def last(r):
    """The reported last changes in %, power and GND."""
    line = [d for d in r.details if d.startswith("적응형 메시")]
    return [x.split("·")[0].strip() for x in line[0].split("마지막 변화 ")[1:]] if line else []


def diag(z):
    return np.einsum("fii->fi", z)


def err(z, ref):
    """P90 of | |Zii| / |ref| - 1 | in %, pooled and per port, and the maximum."""
    e = abs(abs(diag(z)) / abs(diag(ref)) - 1) * 100
    return np.percentile(e, 90), np.percentile(e, 90, axis=0), np.median(e, axis=0), e.max()
