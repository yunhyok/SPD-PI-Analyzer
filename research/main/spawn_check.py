"""Does a module constant set in the calling process reach the worker processes of the program?

    python research/main/spawn_check.py G0TREE

G0TREE is a v0.4.0 source tree with research/multilayer/patches/variant_g0.diff applied (GND_SCALE = 1e-6).
tests/real_boards.py --set changes a constant in the process of one board.  Worker processes inherit it
where they are forked (Linux) and read the module afresh where they are spawned (Windows).  Each case
below runs in a process of its own with the start method named, and the table compares the results.
"""

import multiprocessing
import subprocess
import sys
import tempfile
from importlib import import_module
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BOARDS = {"a": ROOT / "research/ref25d/boards/a.spd", "demo": ROOT / "examples/demo.spd"}


def one(tree, method, board, item, workers, out):
    sys.path.insert(0, tree)
    multiprocessing.set_start_method(method)
    from pi_analyzer import api, solver

    solver.SMALL = 0  # use the pool whatever the size of the board
    if item != "-":
        name, value = item.split("=")
        module, name = name.rsplit(".", 1)
        module = import_module(f"pi_analyzer.{module}")
        setattr(module, name, type(getattr(module, name))(float(value)))  # as tests/real_boards.py does
    hz = np.geomspace(1e6, 1e9, 31)
    np.save(out, api.analyze(str(BOARDS[board]), hz, backend="cpu", workers=int(workers), mesh="adaptive").z)


def main(g0):
    base = str(ROOT)
    cases = {
        "base a fork 4": (base, "fork", "a", "-", 4),
        "base a spawn 4": (base, "spawn", "a", "-", 4),
        "base a fork 1": (base, "fork", "a", "-", 1),
        "g0 a fork 4": (g0, "fork", "a", "-", 4),
        "g0 a fork 4 GND_SCALE=1": (g0, "fork", "a", "mesh.GND_SCALE=1", 4),
        "g0 a spawn 4 GND_SCALE=1": (g0, "spawn", "a", "mesh.GND_SCALE=1", 4),
        "g0 a spawn 1 GND_SCALE=1": (g0, "spawn", "a", "mesh.GND_SCALE=1", 1),
        "base demo fork 4": (base, "fork", "demo", "-", 4),
        "base demo fork 1": (base, "fork", "demo", "-", 1),
        "base demo fork 4 SETTLED=0": (base, "fork", "demo", "reference.SETTLED=0", 4),
        "base demo spawn 4 SETTLED=0": (base, "spawn", "demo", "reference.SETTLED=0", 4),
    }
    z = {}
    with tempfile.TemporaryDirectory() as folder:
        for name, case in cases.items():
            out = str(Path(folder) / "z.npy")
            subprocess.run([sys.executable, __file__, "one", *map(str, case), out], check=True)
            z[name] = np.load(out)
    print("| 비교 | 최대 차이 ÷ 최대 크기 |")
    print("| :--- | ---: |")
    for a, b in (
        ("base a spawn 4", "base a fork 4"),
        ("base a fork 1", "base a fork 4"),
        ("g0 a fork 4 GND_SCALE=1", "base a fork 4"),
        ("g0 a spawn 4 GND_SCALE=1", "base a fork 4"),
        ("g0 a spawn 4 GND_SCALE=1", "g0 a fork 4"),
        ("g0 a spawn 1 GND_SCALE=1", "base a fork 4"),
        ("base demo fork 1", "base demo fork 4"),
        ("base demo fork 4 SETTLED=0", "base demo fork 4"),
        ("base demo spawn 4 SETTLED=0", "base demo fork 4 SETTLED=0"),
    ):
        print(f"| {a}  대  {b} | {abs(z[a] - z[b]).max() / abs(z[b]).max():.3e} |")


if __name__ == "__main__":
    if sys.argv[1] == "one":
        one(*sys.argv[2:8])
    else:
        main(str(Path(sys.argv[1]).resolve()))
