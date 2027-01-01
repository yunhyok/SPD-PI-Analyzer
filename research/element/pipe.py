"""Run the private copy of the pipeline (variant/pi_analyzer) with the research switches of track "element".

run(text, hz, mass=1.0, modal="lumped", lattice="square", pitch=1.0, mesh="fixed", passes=0)
  mass     part of the lumped mass in the plane capacitance (1.0 = repository)
  modal    "lumped" (repository) or "blend" (standing waves and charge shapes with the same mass)
  lattice  "square" (repository) or "hex"
  pitch    factor on the grid pitch of mesh.triangulate (as tests/test_mesh.py does)
  mesh     "uniform", "adaptive", "fine" or "fixed" (= v0.4.0 contact rule with `passes` refinement passes)
  modes    limit of the standing waves per sheet (repository: 5)
  limit    grid points per outline that triangulate allows (repository: 30000)
Returns a dict with z, frequencies, warnings, details, seconds and counters read from the run.
"""
import os
import sys
import tempfile
import time

import numpy as np

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE + "/variant")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import pi_analyzer.adapt as adapt  # noqa: E402
import pi_analyzer.fields as fields  # noqa: E402
import pi_analyzer.mesh as pm  # noqa: E402
import pi_analyzer.reduce as red  # noqa: E402
from pi_analyzer.api import analyze  # noqa: E402

sys.path.insert(0, HERE)
from boards import cavity  # noqa: E402,F401

assert pm.__file__.startswith(HERE), pm.__file__
_triangulate = pm.triangulate
_index = red._index
_galerkin = red._galerkin
STATS = []


def _counted(graph):
    out = _index(graph)
    groups, incidence, weights, types, drive = out
    kinds = np.array([g[0] for g in groups])[types]
    row = {k: int((kinds == k).sum()) for k in sorted(set(kinds))}
    row.update(unknowns=int(incidence.shape[1]), negative_cap=int(((kinds == "cap") & (weights < 0)).sum()),
               negative_metal=int(((kinds == "metal") & (weights < 0)).sum()), cells=int(graph.cells))
    STATS.append(("index", row))
    return out


def _checked(basis, incidence, weights, types, count, threads, check):
    began = time.perf_counter()
    stamps = _galerkin(basis, incidence, weights, types, count, threads, check)
    spent = time.perf_counter() - began
    low = []
    for stamp in stamps:
        values = np.linalg.eigvalsh((stamp + stamp.T) / 2)
        low.append(float(values[0] / max(values[-1], 1e-300)))
    STATS.append(("galerkin", {"seconds": spent, "order": int(basis.shape[1]), "min_eig_over_max": low}))
    return stamps


red._index = _counted
red._galerkin = _checked


def run(text, hz, mass=1.0, modal="lumped", lattice="square", pitch=1.0, mesh="fixed", passes=0, modes=5, limit=30000):
    pm.MASS, pm.MODAL, pm.LATTICE, pm.GRID_LIMIT = mass, modal, lattice, limit
    fields.MODE_LIMIT = modes
    adapt.MODES["fixed"] = (0.0, passes)

    def scaled(polygon, h, *rest):
        return _triangulate(polygon, h * pitch, *rest)

    pm.triangulate = scaled
    STATS.clear()
    with tempfile.TemporaryDirectory(dir=HERE + "/out") as folder:
        path = os.path.join(folder, "board.spd")
        with open(path, "w", encoding="ascii") as f:
            f.write(text)
        began = time.perf_counter()
        cpu = time.process_time()
        try:
            r = analyze(path, hz, backend="cpu", workers=1, mesh=mesh)
        finally:
            pm.MASS, pm.MODAL, pm.LATTICE, pm.triangulate, pm.GRID_LIMIT = 1.0, "lumped", "square", _triangulate, 30000
            fields.MODE_LIMIT = 5
        wall, cpu = time.perf_counter() - began, time.process_time() - cpu
    z = r.z
    index = [row for kind, row in STATS if kind == "index"]
    stamps = [row for kind, row in STATS if kind == "galerkin"]
    return {
        "z": z, "hz": r.frequencies, "warnings": r.warnings, "details": r.details, "seconds": wall, "cpu": cpu,
        "index": index[-1] if index else {}, "galerkin_seconds": sum(row["seconds"] for row in stamps),
        "min_stamp_eig": min((min(row["min_eig_over_max"]) for row in stamps), default=float("nan")),
        "reciprocity": float(np.max(abs(z - z.transpose(0, 2, 1))) / np.max(abs(z))),
        "min_eig_re_z": float(min(np.linalg.eigvalsh((zz + zz.conj().T) / 2).min() for zz in z)),
    }

