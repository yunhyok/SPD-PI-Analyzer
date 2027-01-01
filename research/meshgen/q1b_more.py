"""Q1b: the parts of Q1 that q1_quality.py left out.

  (1) more adaptive passes (6, and the shipped modes 'adaptive' and 'fine') on the boards where the start
      mesh has poor triangles (web14, holes) and on two with corner singularities (neck, slot);
  (2) a large plain plate (198 x 148 mm) with a top frequency of 3 GHz and of 6 GHz (the 30,000-point cap);
  (3) vertex count against the target: area / h^2 for the pitch that mesh.spacing() asks for.
Private copy of the package, generator untouched (lib.make() is bit-identical, see lib.selfcheck()).
usage: q1b_more.py passes | big
"""

import sys
import time

import numpy as np

import boards
import lib
from q1_quality import report


def last_calls(log):
    last = {}
    for call in log:
        last[(round(call["polygon"].area, 12), len(call["contacts"]))] = call
    return last


def passes():
    hz = np.geomspace(1e5, 3e9, 31)
    for name in ("web14", "holes", "neck", "slot"):
        text = boards.NOCAP[name]
        for label, kw in (("passes 6", {"passes": 6}), ("mode adaptive", {"mode": "adaptive"}), ("mode fine", {"mode": "fine"})):
            log = []
            result, seconds = lib.analyze(text, hz, lib.make(log=log), name=f"q1_{name}", **kw)
            note = [d for d in result.details if "적응형" in d]
            print(f"[{name}] {label}: {len(log)} triangulate calls, {sum(c['seconds'] for c in log):.2f} s in them, analysis {seconds:.1f} s; {note}")
            for key, call in last_calls(log).items():
                kind = "GND" if abs(call["polygon"].area - 600e-6) < 1e-9 else "power"
                report(f"{kind} {label}", call)
            sys.stdout.flush()


def big():
    text = boards.bigplate()
    for top in [float(v) for v in sys.argv[2:]] or (3e9, 6e9):
        hz = np.geomspace(1e5, top, 31)
        for n in (0, 3):
            log = []
            began = time.perf_counter()
            result, seconds = lib.analyze(text, hz, lib.make(log=log), passes=n, name="q1_bigplate")
            target = lib.M.spacing(type("L", (), {"er": 4.0})(), top)
            print(f"[bigplate 198 x 148 mm, top {top / 1e9:g} GHz] passes {n}: spacing() asks {target * 1e3:.3f} mm = {198e-3 * 148e-3 / target**2:,.0f} points;"
                  f" {len(log)} triangulate calls, {sum(c['seconds'] for c in log):.2f} s in them, analysis {seconds:.1f} s")
            print("   warnings:", [w for w in result.warnings if "메시" in w])
            print("   details:", [d for d in result.details if "삼각형" in d][:2])
            for key, call in last_calls(log).items():
                kind = "GND" if call["polygon"].area > 29500e-6 else "power"
                report(f"{kind} pass {n}", call)
            sys.stdout.flush()


if __name__ == "__main__":
    {"passes": passes, "big": big}[sys.argv[1]]()
