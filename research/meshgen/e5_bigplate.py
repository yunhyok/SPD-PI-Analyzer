"""E5: time and quality of the generators on a large plain plate (198 x 148 mm, the 30,000-point cap),
with 2 and 400 contacts, with and without 10,000 seeds of an adaptive pass, and with 300 resolved antipads.
Direct calls with the v0.4.0 arguments. One thread. Best of two runs."""

import cProfile
import pstats
import sys
import time

import numpy as np
import shapely as sh
from scipy.spatial import Delaunay

import lib

MM = 1e-3
rng = np.random.default_rng(3)
PLATE = sh.box(1 * MM, 1 * MM, 199 * MM, 149 * MM)
TWO = np.array([[40.0, 30.0], [150.0, 110.0]]) * MM
GRID = np.array([[60 + i, 50 + j] for i in range(20) for j in range(20)], float) * MM
SEEDS = rng.uniform((2 * MM, 2 * MM), (198 * MM, 148 * MM), (10000, 2))
HOLES = sh.union_all([sh.Point((30 + 1.0 * i) * MM, (30 + 1.0 * j) * MM).buffer(0.3 * MM, quad_segs=4) for i in range(20) for j in range(15)])
PERFORATED = PLATE.difference(HOLES)
HCONTACTS = np.array([[30.5 + i, 30.5 + j] for i in range(0, 20, 2) for j in range(0, 14, 2)], float) * MM

CASES = {
    "plate, 2 contacts, no seeds": (PLATE, TWO, np.empty((0, 2))),
    "plate, 400 contacts, no seeds": (PLATE, GRID, np.empty((0, 2))),
    "plate, 400 contacts, 10000 seeds": (PLATE, GRID, SEEDS),
    "plate with 300 antipads (16-gons), 70 contacts": (PERFORATED, HCONTACTS, np.empty((0, 2))),
}
GENS = {
    "current": lambda log: lib.make(log=log),
    "hex lattice": lambda log: lib.make("hex", log=log),
    "square + 5 ODT": lambda log: lib.make("square", "odt", 5, log=log),
    "triangle q30 (research)": lambda log: lib.make_triangle(30, scale=1.2, log=log),
    "cdt MPL q25": lambda log: lib.make_cdt(25, scale=1.2, log=log),
    "gmsh 6 (research)": lambda log: lib.make_gmsh(6, log=log),
}


def main():
    pitch = 0.8 * MM
    print(f"pitch asked {pitch * 1e3:.2f} mm; cap h = sqrt(bbox area / 30000) = {np.sqrt(198 * 148 / 30000):.3f} mm")
    for case, (poly, contacts, seeds) in CASES.items():
        clear = np.full(len(contacts), 125e-6)
        print(f"\n{case}")
        for name, factory in GENS.items():
            best, q, rec = np.inf, None, None
            for _ in range(2):
                log = []
                began = time.perf_counter()
                try:
                    out = factory(log)(poly, pitch, contacts, seeds, clear)
                except Exception as exc:  # noqa: BLE001
                    print(f"  {name:26s} FAILED {type(exc).__name__}: {str(exc)[:80]}")
                    break
                took = time.perf_counter() - began
                if took < best:
                    best, q, rec = took, lib.quality(out[0], out[1]), log[0].get("recovery_passes")
                if took > 40:
                    break
            if q is not None:
                print(f"  {name:26s} {best * 1e3:9.1f} ms  recovery passes {rec}  {lib.qline(q)[:128]}", flush=True)
        if case.endswith("no seeds") and "2 contacts" in case:
            pts = lib.lattice_points(poly, np.sqrt(198 * 148 / 30000) * MM, "square")
            began = time.perf_counter()
            Delaunay(pts)
            print(f"  one scipy Delaunay of the {len(pts)} lattice points alone: {(time.perf_counter() - began) * 1e3:.1f} ms")
    if "profile" in sys.argv:
        poly, contacts, seeds = CASES["plate, 400 contacts, 10000 seeds"]
        prof = cProfile.Profile()
        prof.enable()
        lib.ORIG(poly, pitch, contacts, seeds, np.full(len(contacts), 125e-6))
        prof.disable()
        pstats.Stats(prof).sort_stats("cumulative").print_stats(14)


if __name__ == "__main__":
    main()
