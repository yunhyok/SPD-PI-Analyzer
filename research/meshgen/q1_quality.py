"""Q1: quality of the v0.4.0 meshes (private copy of the package, generator untouched, only observed).

For every board the pipeline runs with the v0.4.0 contact rule and a fixed number of refinement passes
(0 and 3; 'fine' = up to 8 with its own stop rule). Reported per sheet (power and GND) for the last mesh.
"""

import sys
import time

import numpy as np
import shapely as sh

import boards
import lib

HZ = np.geomspace(1e5, 3e9, 31)


def report(tag, call):
    q = lib.quality(call["points"], call["faces"])
    grid = 0 if call["h"] is None else call["polygon"].area / call["h"] ** 2
    ring_vertices = sum(len(sh.get_coordinates(r)) - 1 for r in sh.get_rings(call["polygon"]))
    print(
        f"  {tag:16s} h {1e3 * (call['h'] or 0):.3f} mm seeds {call['seeds']:5d} contacts {len(call['contacts']):3d} | "
        f"{lib.qline(q)} | area/h^2 {grid:7.0f} ring vertices {ring_vertices:5d} | recovery passes {call.get('recovery_passes', -1)} "
        f"dropped flat {call.get('dropped_flat', -1)} | {call['seconds'] * 1e3:7.1f} ms"
    )
    print(f"  {'':16s} min-angle hist [0-1,1-5,5-10,10-20,20-30,30-40,40-50,50-60]: {q['min_hist'].tolist()}   "
          f"max-angle hist [60-75,75-90,90-100,100-120,120-150,150-170,170-180]: {q['max_hist'].tolist()}")
    return q


def main():
    rows = []
    names = sys.argv[1:] or list(boards.NOCAP)
    for name in names:
        text = boards.NOCAP[name]
        for passes in (0, 3):
            log = []
            began = time.perf_counter()
            result, seconds = lib.analyze(text, HZ, lib.make(log=log), passes=passes, name=f"q1_{name}")
            print(f"[{name}] passes {passes}: {len(log)} triangulate calls, analysis {seconds:.1f} s; "
                  f"{[d for d in result.details if '삼각형' in d]}")
            # The last call per distinct outline is the mesh that was analysed.
            last = {}
            for call in log:
                last[(round(call["polygon"].area, 12), len(call["contacts"]))] = call
            for key, call in last.items():
                kind = "GND" if abs(call["polygon"].area - 600e-6) < 1e-9 else "power"
                q = report(f"{kind} pass {passes}", call)
                rows.append((name, kind, passes, q, call))
    print("\nSUMMARY  board sheet passes: vertices faces | min<10 min<20 max>120 max>150 | negative interior/boundary cot sums | ms")
    for name, kind, passes, q, call in rows:
        print(f"  {name:6s} {kind:5s} {passes}: {q['vertices']:6d} {q['faces']:6d} | {q['lt10']:4d} ({100 * q['lt10'] / q['faces']:.2f}%) "
              f"{q['lt20']:5d} ({100 * q['lt20'] / q['faces']:.2f}%) {q['gt120']:4d} ({100 * q['gt120'] / q['faces']:.2f}%) {q['gt150']:3d} | "
              f"{q['neg_interior']:3d} / {q['neg_boundary']:3d} | min angle {q['min_angle']:.2f} max {q['max_angle']:.2f} | {call['seconds'] * 1e3:.0f} ms")


if __name__ == "__main__":
    main()
