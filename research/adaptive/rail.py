"""Rail-level experiments: the quantity the stop rule itself watches (port impedance of one rail group
against an ideal reference node), over the whole band, for any variant of the refinement loop.

zsweep(graph, hz, circuit)       band response through the program's own checked reduced model (reduce.project)
reference(case, level, passes)   deep mesh of every rail: pitch / level, no grid cap, floor 5 um, `passes` default passes
run(case, key, **loop options)   rail_loop of every rail with the band response of every pass, cached in out/r_<board>_<key>.npz
"""
from __future__ import annotations

import inspect
import time

import numpy as np

import h
from h import adapt, mesh, red

POINTS = 361


def zsweep(graph, hz, circuit, direct=False):
    """Port impedance over `hz`. The reduced model is the program's; `direct` solves the sparse system instead."""
    if direct:
        return h.zband(graph, hz, circuit)
    models = {k: m.impedance(hz) for k, m in circuit.models.items()}
    system = red.project(graph, hz, models, 1, red.halted)
    n = len(system.ports)
    drive = system.drive[:, :n]
    flat = system.stamps.reshape(len(system.stamps), -1)
    size = system.stamps.shape[-1]
    out = np.empty((len(hz), n, n), complex)
    for i, row in enumerate(system.coefficients):
        a = (row @ flat).reshape(size, size)
        out[i] = drive.T @ np.linalg.solve(a, drive)
    warned = [w for w in system.warnings if "축소 모델" in w]
    return out, warned


def uncapped():
    src = inspect.getsource(h.TRI0).replace("/ 30000), max(xmax - xmin, ymax - ymin) / 30000)", "/ 40000000), 0)")
    assert "40000000" in src
    ns = dict(mesh.__dict__)
    exec(compile(src, "<triangulate without cap>", "exec"), ns)
    return ns["triangulate"]


class deep:
    """Context of the references: start pitch times `scale`, no grid cap, floor of `floor` metres."""

    def __init__(self, scale, floor=5e-6):
        self.scale, self.floor = scale, floor

    def __enter__(self):
        tri = uncapped()
        scale = self.scale
        self.keep = mesh.triangulate, adapt.FLOOR, adapt.bisect.__defaults__
        mesh.triangulate = lambda polygon, pitch, contacts, *rest: tri(polygon, pitch * scale, contacts, *rest)
        adapt.FLOOR = self.floor
        adapt.bisect.__defaults__ = (self.floor,)

    def __exit__(self, *exc):
        mesh.triangulate, adapt.FLOOR, adapt.bisect.__defaults__ = self.keep


def reference(case, level, passes=4, points=POINTS, force=False):
    """Band response of every rail on a deep mesh. Cached. Returns {rail name: z}, cells, hz."""
    path = h.OUT / f"rref_{case.name}_{level}_{passes}.npz"
    hz = h.sweep(case, points, probes=True)
    if path.exists() and not force:
        d = np.load(path)
        if len(d["hz"]) == len(hz):
            return {j.name: d[f"z_{j.name}"] for j in case.jobs}, {j.name: int(d[f"cells_{j.name}"]) for j in case.jobs}, hz
    out = {"hz": hz}
    began = time.process_time()
    with deep(1.0 / level):
        for job in case.jobs:
            history = []
            graphs = {}
            history = h.rail_loop(case, job, passes, budget=None, on_graph=lambda step, g: graphs.__setitem__(0, g))
            z, warned = zsweep(graphs[0], hz, case.circuit)
            out[f"z_{job.name}"] = z
            out[f"cells_{job.name}"] = history[-1].cells
            out[f"warned_{job.name}"] = bool(warned)
    out["cpu"] = time.process_time() - began
    np.savez(path, **out)
    return {j.name: out[f"z_{j.name}"] for j in case.jobs}, {j.name: int(out[f"cells_{j.name}"]) for j in case.jobs}, hz


def run(case, key, passes=8, points=POINTS, force=False, **options):
    """One variant of the loop on every rail of a board, with the band response of every pass.

    Saved arrays per rail r: cells_r[p], size_r[p], change_r[p], z_r[p, f, i, j], probes_r (of the last pass),
    zp_r[p] (impedance at the read probes), cpu_r[p] (seconds of mesh + probe solves, without the band sweep).
    """
    path = h.OUT / f"r_{case.name}_{key}.npz"
    if path.exists() and not force:
        return dict(np.load(path, allow_pickle=True))
    hz = h.sweep(case, points, probes=True)
    out = {"hz": hz}
    for job in case.jobs:
        zs, warn = [], []

        rom = []

        def on_graph(step, graph):
            t = time.process_time()
            z, warned = zsweep(graph, hz, case.circuit)
            rom.append(time.process_time() - t)
            zs.append(z)
            warn.append(bool(warned))

        # Sums of the plain indicator per probe and port, and of the face-wise products per port pair:
        # the program's own estimate of the error of Zii, and the goal-oriented one of Zij.
        est, prod, inner = [], [], options.pop("etas", None)

        def etas(graph, specs, coeff, z, volts):
            import variants as V

            cols, _ = V.columns(graph, volts)
            nk, n = z.shape[0], z.shape[1]
            e, q = np.zeros((nk, n)), np.zeros((nk, n, n))
            for c, m in zip(cols, graph.meshes):
                alpha = coeff[:, specs.index(m[5])]
                c = np.sqrt(c.reshape(len(c), nk, n))
                q += alpha[:, None, None] * np.einsum("fki,fkj->kij", c, c)
            est.append((np.einsum("kii->ki", q), z.copy()))
            prod.append(q)
            if inner is not None:
                return inner(graph, specs, coeff, z, volts)
            fields, scales = h.default_fields(graph, specs, coeff, z, volts)
            return [adapt.indicators(m, v, s) for m, v, s in zip(graph.meshes, fields, scales)]

        began = time.process_time()
        history = h.rail_loop(case, job, passes, on_graph=on_graph, etas=etas, **options)
        r = job.name
        if prod and len({q.shape for q in prod}) == 1:
            out[f"prod_{r}"] = np.array(prod)          # [pass, probe, i, j]; pass p belongs to mesh p
            out[f"zsteer_{r}"] = np.array([z for _, z in est])
        out[f"cells_{r}"] = np.array([p.cells for p in history])
        out[f"size_{r}"] = np.array([p.size for p in history])
        out[f"change_{r}"] = np.array([np.nan if p.change is None else p.change for p in history])
        out[f"grown_{r}"] = np.array([-1 if p.grown is None else p.grown for p in history])
        out[f"z_{r}"] = np.array(zs)
        out[f"warned_{r}"] = np.array(warn)
        out[f"cpu_{r}"] = np.array([p.seconds for p in history])
        out[f"rom_{r}"] = np.array(rom)
        out[f"probes_{r}"] = np.array(history[-1].probes)
        out[f"nprobe_{r}"] = np.array([len(p.probes) for p in history])
        out[f"total_{r}"] = time.process_time() - began
    np.savez(path, **out)
    return out
