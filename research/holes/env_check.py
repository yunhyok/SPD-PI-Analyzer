"""Do the HOLES_* variables reach the program through tests/real_boards.py and through its worker processes?

    python research/holes/env_check.py > research/holes/out/env_check.txt

Needs research/holes/variant (v0.4.0 with patches/variant.diff applied), as the other scripts of this folder.
Part 1 runs "solve" and "differ" on the boards band and bga with the variables set in the parent process.
Part 2 forces the process pool and compares the start method of Windows ("spawn") with one worker and with "fork".
"""

import multiprocessing
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MG = {"HOLES_RULE": "mg", "HOLES_CROWD": "off"}
RUNS = {
    "no variable": {},
    "HOLES_RULE=mg HOLES_CROWD=off": MG,
    "HOLES_SPLIT=0.38,0.43 HOLES_CROWD=off HOLES_MASS=0.52": {"HOLES_SPLIT": "0.38,0.43", "HOLES_CROWD": "off", "HOLES_MASS": "0.52"},
    "HOLES_RULE=none": {"HOLES_RULE": "none"},
    "HOLES_SHAPE=6": {"HOLES_SHAPE": "6"},
}


def one(method, workers, board, out):
    multiprocessing.set_start_method(method)
    sys.path.insert(0, str(HERE / "variant"))
    from pi_analyzer import api, solver

    solver.SMALL = 0  # the pool is used whatever the size of the board
    hz = np.geomspace(1e6, 1e9, 31)
    np.save(out, api.analyze(board, hz, backend="cpu", workers=int(workers), mesh="adaptive").z)


def call(*args, env=None):
    done = subprocess.run([sys.executable, "-B", *map(str, args)], check=True, capture_output=True, text=True, env={**os.environ, **(env or {})})
    return done.stdout


def main():
    import hb

    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        boards = work / "boards"
        boards.mkdir()
        for name in ("band", "bga"):
            (boards / f"{name}.spd").write_text(getattr(hb, name)()[0], encoding="ascii")
        check = ROOT / "tests" / "real_boards.py"
        call(check, "solve", boards, work / "adaptive", "--mesh", "adaptive", "--backend", "cpu", "--tree", ROOT)
        print("1. tests/real_boards.py: v0.4.0 against the patched tree, variables set in the parent process")
        for k, (label, env) in enumerate(RUNS.items()):
            call(check, "solve", boards, work / str(k), "--mesh", "adaptive", "--backend", "cpu", "--tree", HERE / "variant", env=env)
            print(f"\n{label}\n" + call(check, "differ", boards, work / "adaptive", work / str(k)).strip(), flush=True)
        print("\n2. worker processes, largest |difference of Z| / largest |Z|, 31 points 1 MHz to 1 GHz")
        for name in ("band", "bga"):
            z = {}
            for label, method, workers, env in (("mg spawn 4", "spawn", 4, MG), ("mg spawn 1", "spawn", 1, MG), ("mg fork 4", "fork", 4, MG), ("plain spawn 4", "spawn", 4, {})):
                call(__file__, "one", method, workers, boards / f"{name}.spd", work / "z.npy", env=env)
                z[label] = np.load(work / "z.npy")
            first = z.pop("mg spawn 4")
            for label, other in z.items():
                print(f"{name:5s} mg spawn 4 against {label:14s} {abs(first - other).max() / abs(other).max():.3e}", flush=True)


if __name__ == "__main__":
    one(*sys.argv[2:]) if sys.argv[1:2] == ["one"] else main()
