"""Run the earlier prototype of the full coupling ("contact form", main/waves/exact2) on a board dict.

A separate process from run_pkg.py, because both packages are called pi_analyzer.
python run_proto.py case gap  ->  out/proto_<case>.npz with the modal rule and the contact form of that tree.
"""
from __future__ import annotations

import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/main/waves/exact2")
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

import boards  # noqa: E402
import cases  # noqa: E402
from pi_analyzer import adapt, mesh  # noqa: E402
from pi_analyzer.api import analyze  # noqa: E402


def run(name, board, hz, exact, passes=3):
    path = os.path.join(HERE, "boards", f"proto_{name}.spd")
    with open(path, "w", encoding="ascii") as f:
        f.write(boards.spd(board))
    adapt.MODES["fixed"] = (0.0, passes)
    mesh.EXACT, mesh.IMAGES = exact, {}
    t = time.time()
    r = analyze(path, hz, backend="cpu", workers=1, mesh="fixed")
    return r, time.time() - t


if __name__ == "__main__":
    which = sys.argv[1]
    hz = np.geomspace(1e5, 3e9, 121)
    b = cases.TODO[which]()
    save = {"hz": hz}
    for exact in (False, True):
        r, t = run(which, b, hz, exact)
        save["contact" if exact else "rule"] = r.z
        print(which, "contact form" if exact else "modal rule", f"{t:.1f} s", [d for d in r.details if "삼각형" in d])
    np.savez(os.path.join(HERE, "out", f"proto_{which}.npz"), **save)
