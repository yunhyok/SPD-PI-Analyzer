"""Harness of the track "adaptive". Imports the unmodified copy of the package in ./variant.

Nothing under the repository is touched. Every variant is a run-time patch of that copy.

load(name)                 board text -> Case (layout, circuit, rail jobs, paths)
rail_loop(case, job, cfg)  a re-statement of reduce.refined with hooks; returns one Pass per mesh
zband(graph, hz, circuit)  port impedance of a rail graph by sparse direct solves (the stop rule's own quantity)
full(case, hz, spec)       the whole program (power + GND + coupling) at a fixed number of passes
"""
from __future__ import annotations

import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import inspect
import pathlib
import sys
import time
from dataclasses import dataclass, field

HERE = pathlib.Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path[:0] = [str(HERE / "variant"), "/tmp/claude-0/s/861341289722/scratchpad/fix-mesh-verify"]

import numpy as np  # noqa: E402
from scipy import sparse  # noqa: E402

import pi_analyzer  # noqa: E402

assert str(HERE / "variant") in pi_analyzer.__file__, pi_analyzer.__file__
from pi_analyzer import adapt, api, ground, mesh  # noqa: E402
from pi_analyzer import reduce as red  # noqa: E402
from pi_analyzer.circuits import read_circuits  # noqa: E402
from pi_analyzer.geometry import extract, plan, sheets  # noqa: E402
from pi_analyzer.layout import read_layout  # noqa: E402

OUT = HERE / "out"
BOARDS = HERE / "boards"
OUT.mkdir(exist_ok=True)
BOARDS.mkdir(exist_ok=True)

TRI0 = mesh.triangulate
REFINED0 = red.refined
BUILD0 = ground.build


# ----------------------------------------------------------------------------------------------
# boards
# ----------------------------------------------------------------------------------------------
@dataclass
class Case:
    name: str
    path: pathlib.Path
    band: tuple
    circuit: object = None
    layout: object = None
    jobs: list = field(default_factory=list)


def load(name, text=None, band=None):
    """A board by name: the verifier's set (vb.ALL) or one of boards.py."""
    import boards as own

    if text is None:
        if name in own.ALL:
            text, band = own.ALL[name]()
        else:
            import vb

            text, band = vb.ALL[name]()
    path = BOARDS / f"{name}.spd"
    if not path.exists() or path.read_text(encoding="ascii") != text:
        path.write_text(text, encoding="ascii")
    case = Case(name, path, band)
    case.circuit = read_circuits(path)
    case.layout = read_layout(path, case.circuit, lambda *_: None)
    case.jobs, _ = plan(case.layout, case.circuit)
    return case


def sweep(case, points=181, probes=False):
    """Log sweep of the band. With `probes` the program's six probe frequencies are part of it (exactly)."""
    hz = np.geomspace(case.band[0], case.band[1], points)
    if probes:
        band = solver_band(*case.band)
        hz = np.unique(np.r_[hz, band[probe_indices(band, red.PROBES)]])
    return hz


def solver_band(lo, hi):
    """The fixed grid on which solver.solve builds the rail models and on which refined() picks its probes."""
    return np.union1d(np.geomspace(lo, hi, 121), np.linspace(lo, hi, 241))


# ----------------------------------------------------------------------------------------------
# rail level
# ----------------------------------------------------------------------------------------------
class Rail:
    """Sparse system of one rail graph, split by frequency function so that a sweep only re-weights it."""

    def __init__(self, graph):
        self.specs, incidence, weights, types, rhs = red._index(graph)
        self.specs = list(self.specs)
        self.ports = rhs[:, : len(graph.ports)]
        self.size = rhs.shape[0]
        order = np.argsort(types, kind="stable")
        bounds = np.r_[0, np.cumsum(np.bincount(types, minlength=len(self.specs)))]
        self.parts = []
        for k in range(len(self.specs)):
            rows = order[bounds[k] : bounds[k + 1]]
            g = incidence[rows]
            self.parts.append((g.T @ g.multiply(weights[rows, None])).tocsc())
        # One pattern for all of them, so that a frequency is a weighted sum of data arrays.
        total = sum(abs(p) for p in self.parts).tocsc()
        total.sort_indices()
        self.pattern = total
        self.data = np.zeros((len(self.parts), total.nnz))
        lookup = sparse.csc_matrix((np.arange(1, total.nnz + 1), total.indices, total.indptr), shape=total.shape)
        for k, p in enumerate(self.parts):
            p = p.tocoo()
            at = np.asarray(lookup[p.row, p.col]).ravel() - 1
            np.add.at(self.data[k], at, p.data)

    def matrix(self, hz, models):
        coeff = np.array([red.admittance(key, 2j * np.pi * hz, models) for key in self.specs])
        return sparse.csc_matrix((coeff @ self.data, self.pattern.indices, self.pattern.indptr), shape=self.pattern.shape)

    def solve(self, hz, models, rhs=None):
        lu = red.factor(self.matrix(hz, models))
        return lu.solve((self.ports if rhs is None else rhs).astype(complex))

    def z(self, hz, circuit):
        """Port impedance matrix at every frequency of `hz`."""
        out = np.empty((len(hz), self.ports.shape[1], self.ports.shape[1]), complex)
        for i, f in enumerate(hz):
            models = {k: m.impedance(np.array([f]))[0] for k, m in circuit.models.items()}
            out[i] = self.ports.T @ self.solve(f, models)
        return out


def zband(graph, hz, circuit):
    return Rail(graph).z(hz, circuit)


@dataclass
class Pass:
    step: int
    cells: int
    size: int
    probes: np.ndarray
    z: np.ndarray            # impedance at the probes that read convergence
    change: float | None     # as reduce.refined measures it
    per_probe: np.ndarray | None
    grown: int | None = None
    seeds: dict | None = None
    seconds: float = 0.0
    extra: dict = field(default_factory=dict)


def probe_indices(hz, fractions):
    return sorted({int(np.argmin(abs(hz - f))) for f in hz[-1] * np.array(fractions)})


def default_fields(graph, specs, coeff, z, volts):
    """The fields and scales that reduce.refined hands to adapt.refine."""
    energy = np.maximum(abs(np.einsum("kii->ki", z)), 1e-300)
    fields, scales = [], []
    for m in graph.meshes:
        u = graph.unknown[m[4]]
        fields.append(np.hstack([np.where(u[:, None] >= 0, v[u], 0) for v in volts]))
        scales.append((coeff[:, specs.index(m[5]), None] / energy).ravel())
    return fields, scales


def rail_loop(
    case,
    job,
    passes,
    fractions=red.PROBES,
    probes=None,
    read=None,
    etas=None,
    share=0.5,
    least=0.2,
    budget="program",
    on_graph=None,
    stop=None,
    hz=None,
):
    """reduce.refined with hooks. Defaults reproduce it (checked in check_harness.py).

    fractions  probe fractions of the top frequency, snapped to the solver's band grid like the program does
    probes     or explicit probe frequencies in Hz (callable(pass_index, history) allowed) that steer refinement
    read       frequencies whose impedance change is the reported change; default: the steering probes
    etas       callable(graph, specs, coeff, z, volts) -> list of indicator arrays per sheet; default adapt.indicators
    budget     "program" = max(4 cells0, cells0 + 20000), None = no cap, or a number of cells
    on_graph   callable(step, graph) called for every mesh
    stop       callable(history) -> bool, ends the loop after the current mesh
    """
    lo, hi = case.band
    band = solver_band(lo, hi) if hz is None else hz
    calls = []
    base = extract(job, band[-1], calls)
    seeds, last, history = {}, None, []
    for step in range(passes + 1):
        began = time.process_time()
        graph = sheets(job, base, calls, seeds, red.halted)
        if not graph.meshes:
            history.append(Pass(step, graph.cells, 0, np.empty(0), np.empty(0), None, None))
            break
        if probes is None:
            f = band[probe_indices(band, fractions)]
        else:
            f = np.asarray(probes(step, history) if callable(probes) else probes, float)
        fr = f if read is None else np.asarray(read(step, history) if callable(read) else read, float)
        both = np.unique(np.r_[f, fr])
        local = {k: m.impedance(both) for k, m in case.circuit.models.items()}
        specs, coeff, z, volts = red._probe(graph, both, local, 1, red.halted)
        rd = np.searchsorted(both, fr)
        st = np.searchsorted(both, f)
        change = per = None
        if last is not None and len(last) == len(rd):
            per = np.array([np.linalg.norm(a - b) / np.linalg.norm(a) for a, b in zip(z[rd], last)])
            change = float(per.max())
        row = Pass(step, graph.cells, z.shape[-1] and len(volts[0]), fr, z[rd].copy(), change, per, seeds={k: v.copy() for k, v in seeds.items()})
        history.append(row)
        row.seconds = time.process_time() - began
        if on_graph:
            on_graph(step, graph)
        if step == passes or (stop and stop(history)):
            break
        began = time.process_time()
        last = z[rd].copy()
        zs, vs, cs = z[st], [volts[i] for i in st], coeff[st]
        if etas is None:
            fields, scales = default_fields(graph, specs, cs, zs, vs)
            eta = [adapt.indicators(m, v, s) for m, v, s in zip(graph.meshes, fields, scales)]
        else:
            eta = etas(graph, specs, cs, zs, vs)
        if not all(np.isfinite(e).all() for e in eta):
            break
        grown = 0
        for index, (m, chosen) in enumerate(zip(graph.meshes, adapt.mark(eta, share, least))):
            points = adapt.bisect(m, chosen)
            if len(points):
                seeds[index] = np.vstack((seeds[index], points)) if index in seeds else points
                grown += len(points)
        row.grown = grown
        row.seconds += time.process_time() - began
        cap = np.inf if budget is None else max(4 * history[0].cells, history[0].cells + 20000) if budget == "program" else budget
        if not grown or graph.cells + 2 * grown > cap:
            break
    return history


def graph_at(case, job, seeds, hz_top=None):
    calls = []
    base = extract(job, case.band[1] if hz_top is None else hz_top, calls)
    return sheets(job, base, calls, seeds, red.halted)


# ----------------------------------------------------------------------------------------------
# whole program
# ----------------------------------------------------------------------------------------------
def lift_budget(cap=4_000_000):
    """Remove the triangle budget of both loops (and only that) in the copy of the package."""
    for module, name in ((red, "refined"), (ground, "build")):
        source = inspect.getsource(getattr(module, name))
        changed = source.replace("max(4 * cells[0], cells[0] + 20000)", str(cap))
        assert changed != source
        exec(compile(changed, f"<{name} without budget>", "exec"), module.__dict__)


def restore_budget():
    red.refined, ground.build = REFINED0, BUILD0


class Spy:
    """Collects what both loops report per pass while api.analyze runs. `rail` / `gnd` override (tolerance, passes)."""

    def __init__(self, rail=None, gnd=None):
        self.history = []
        self.spec = rail, gnd

    def __enter__(self):
        self.rail, self.gnd = red.refined, ground.build
        spy = self

        def refined(job, hz, models, tolerance, passes, threads=1, check=red.halted, note=None):
            def report(step, cells, change):
                spy.history.append((job.name, step, cells, change))
                if note:
                    note(step, cells, change)

            if spy.spec[0] is not None:
                tolerance, passes = spy.spec[0]
            return spy.rail(job, hz, models, tolerance, passes, threads, check, report)

        def build(layout, circuit, reference, max_hz, mesh=None, threads=1, check=red.halted, note=None):
            def report(step, cells, change):
                spy.history.append(("GND", step, cells, change))
                if note:
                    note(step, cells, change)

            if spy.spec[1] is not None and mesh is not None:
                mesh = spy.spec[1]
            return spy.gnd(layout, circuit, reference, max_hz, mesh, threads, check, report)

        red.refined, ground.build = refined, build
        return self

    def __exit__(self, *exc):
        red.refined, ground.build = self.rail, self.gnd


def full(case, hz, spec=None, mode="adaptive", scale=1.0, rail=None, gnd=None, **kw):
    """api.analyze with a (tolerance, passes) pair and the pitch of every start mesh times `scale`.

    `rail` and `gnd` give the two loops their own (tolerance, passes).
    """

    def tri(polygon, pitch, contacts, *rest):
        return TRI0(polygon, pitch * scale, contacts, *rest)

    mesh.triangulate = tri
    if spec is not None:
        adapt.MODES["x"] = spec
        mode = "x"
    began = time.process_time()
    try:
        with Spy(rail, gnd) as spy:
            r = api.analyze(case.path, hz, backend="cpu", workers=1, mesh=mode, **kw)
    finally:
        mesh.triangulate = TRI0
        adapt.MODES.pop("x", None)
    return r, spy.history, time.process_time() - began


def flags(r):
    """Warnings that qualify a result: reduced models not settled, pitch widened, refinement limit."""
    keys = ("축소 모델", "메시 간격 확대", "세분화 한도", "반복 풀이")
    return [w for w in r.warnings if any(k in w for k in keys)]


def cells(r):
    def grab(tag):
        rows = [d for d in r.details if tag in d]
        return int(rows[0].split(tag)[1].split("개")[0].replace(",", "")) if rows else 0

    return grab("전원면 삼각형 "), grab("GND 삼각형 ")


# ----------------------------------------------------------------------------------------------
# error measures
# ----------------------------------------------------------------------------------------------
def errors(z, ref):
    """Relative errors in percent over a band. z, ref: (nf, n, n).

    self_mag   | |Zii| / |ref| - 1 |                 the measure of the documents
    self_cplx  |Zii - ref| / |ref|
    trans      |Zij - ref| / |ref|, i != j
    trans_n    |Zij - ref| / sqrt(|Zii| |Zjj|), i != j
    frob       ||Z - ref||_F / ||ref||_F per frequency: the norm of the stop rule
    """
    n = z.shape[1]
    d = np.einsum("fii->fi", z)
    dr = np.einsum("fii->fi", ref)
    out = {
        "self_mag": 100 * abs(abs(d) / abs(dr) - 1),
        "self_cplx": 100 * abs(d - dr) / abs(dr),
        "frob": 100 * np.linalg.norm(z - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2)),
    }
    if n > 1:
        off = ~np.eye(n, dtype=bool)
        scale = np.sqrt(abs(dr)[:, :, None] * abs(dr)[:, None, :])
        out["trans"] = 100 * (abs(z - ref) / abs(ref))[:, off]
        out["trans_n"] = 100 * (abs(z - ref) / scale)[:, off]
    return out


def stats(e):
    e = np.asarray(e).ravel()
    return float(np.median(e)), float(np.percentile(e, 90)), float(e.max())


def fmt(e):
    return "%7.3f %7.3f %7.2f" % stats(e)
