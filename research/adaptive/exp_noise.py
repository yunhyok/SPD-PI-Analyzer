"""Mesh-placement noise of the port impedance at a fixed resolution.  python exp_noise.py board[,..] [scales=1,0.5,0.25]

The start grid of mesh.triangulate is shifted by fractions of its pitch (nothing else changes: same outline,
same contacts, same pitch). The scatter of Z between the shifted meshes is what a mesh of this resolution
cannot determine; the change between two passes of the refinement loop cannot fall below it either.
Reported per scale: relative scatter (max - min) / mean of |Zii| and of |Zij| over the shifts: median, P90 and
max over the band, and at the six probe frequencies.
"""
import inspect
import sys

import numpy as np

import ana
import h
import rail
from h import mesh

SHIFTS = [(0.5, 0.5), (0.2, 0.5), (0.5, 0.2), (0.8, 0.35), (0.35, 0.8), (0.1, 0.9), (0.65, 0.65)]


def shifted(shift, scale):
    src = inspect.getsource(h.TRI0)
    a = "np.arange(xmin + h / 2, xmax, h), np.arange(ymin + h / 2, ymax, h)"
    assert a in src
    src = src.replace(a, f"np.arange(xmin + h * {shift[0]}, xmax, h), np.arange(ymin + h * {shift[1]}, ymax, h)")
    src = src.replace("/ 30000), max(xmax - xmin, ymax - ymin) / 30000)", "/ 40000000), 0)")
    ns = dict(mesh.__dict__)
    exec(compile(src, "<shifted triangulate>", "exec"), ns)
    tri = ns["triangulate"]
    return lambda polygon, pitch, contacts, *rest: tri(polygon, pitch * scale, contacts, *rest)


names = sys.argv[1].split(",")
scales = [float(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [1.0, 0.5, 0.25]
for name in names:
    case = h.load(name)
    hz = h.sweep(case, 361, probes=True)
    idx = ana.probe_idx(hz)
    out = {"hz": hz}
    for scale in scales:
        zs, cells = [], []
        for shift in SHIFTS:
            mesh.triangulate = shifted(shift, scale)
            try:
                graph = h.graph_at(case, case.jobs[0], {})
            finally:
                mesh.triangulate = h.TRI0
            z, _ = rail.zsweep(graph, hz, case.circuit)
            zs.append(z)
            cells.append(graph.cells)
        zs = np.array(zs)
        out[f"z_{scale}"] = zs
        out[f"cells_{scale}"] = np.array(cells)
        a = abs(zs)
        spread = (a.max(axis=0) - a.min(axis=0)) / a.mean(axis=0)  # [f, i, j]
        n = zs.shape[2]
        diag = 100 * np.einsum("fii->fi", spread)
        fro = 100 * np.array([[np.linalg.norm(zs[s, f] - zs[0, f]) / np.linalg.norm(zs[0, f]) for f in range(len(hz))] for s in range(1, len(SHIFTS))]).max(axis=0)
        line = f"{name:9s} pitch x{scale:<5} cells {min(cells):6d}-{max(cells):6d} | self |Z| spread %: median {np.median(diag):.3f} P90 {np.percentile(diag, 90):.3f} max {diag.max():.2f}; at probes max {diag[idx].max():.3f}"
        line += f" | per port median {' '.join(f'{v:.3f}' for v in np.median(diag, axis=0))}"
        if n > 1:
            off = 100 * spread[:, ~np.eye(n, dtype=bool)]
            line += f" | transfer median {np.median(off):.3f} P90 {np.percentile(off, 90):.3f} max {off.max():.2f}"
        line += f" | Frobenius change between shifts: P90 {np.percentile(fro, 90):.3f} max {fro.max():.2f}, at probes max {fro[idx].max():.3f}"
        print(line, flush=True)
    np.savez(h.OUT / f"noise_{name}.npz", **out)
