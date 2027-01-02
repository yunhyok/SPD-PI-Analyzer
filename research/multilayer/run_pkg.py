"""Run the v0.4.0 package (an untouched copy) on a board dict. python run_pkg.py is a smoke test."""
from __future__ import annotations

import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.environ.get("VARIANT", "variant")))  # variant = untouched v0.4.0
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

import boards  # noqa: E402
from pi_analyzer import adapt  # noqa: E402
from pi_analyzer.api import analyze  # noqa: E402


def run(name, board, hz, mesh="adaptive", passes=None):
    path = os.path.join(HERE, "boards", f"{name}.spd")
    with open(path, "w", encoding="ascii") as f:
        f.write(boards.spd(board))
    if passes is not None:
        adapt.MODES["fixed"] = (0.0, passes)
        mesh = "fixed"
    t = time.time()
    r = analyze(path, hz, backend="cpu", workers=1, mesh=mesh)
    return r, time.time() - t


if __name__ == "__main__":
    hz = np.geomspace(1e5, 3e9, 31)
    for mesh in ("uniform", "adaptive"):
        r, t = run("smoke_i", boards.case_i(), hz, mesh)
        print(mesh, f"{t:.1f} s", abs(r.z[[0, 15, 30], 0, 0]))
        for line in r.details:
            print("   ", line)
        for line in r.warnings:
            print("   !", line)
