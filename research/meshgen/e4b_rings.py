"""E4b: the corner ring seeds of E3 (candidate f) on the awkward outlines and the fuzz of E4, and their cost on
sheets with many small polygonal voids (every 90 degree corner of a void is a re-entrant corner of the copper).

usage: e4b_rings.py cases | fuzz N SEED | voids
"""
import sys
import time

import numpy as np
import shapely as sh

import e4_robust
import lib
from e3_graded import corners, ring_seeds

GENS = {
    "current": lambda log: lib.make(log=log),
    "gc4 (8 points, 4 rings)": lambda log: lib.make(graded=ring_seeds(4), log=log),
    "gc6n16 (16 points, 6 rings)": lambda log: lib.make(graded=ring_seeds(6, False, 16), log=log),
}
e4_robust.generators = lambda: GENS

if sys.argv[1] == "cases":
    e4_robust.main.__globals__["sys"].argv = ["e4_robust.py"]
    e4_robust.main()
elif sys.argv[1] == "fuzz":
    e4_robust.fuzz(int(sys.argv[2]), int(sys.argv[3]))
else:
    MM = 1e-3
    rng = np.random.default_rng(3)
    for label, count, shape in (("300 square voids 0.5 mm", 300, "square"), ("300 octagon voids r 0.3 mm", 300, "octagon"),
                                ("300 16-gon voids r 0.3 mm", 300, "16-gon"), ("2000 square voids 0.5 mm", 2000, "square"),
                                ("2000 octagon voids r 0.3 mm", 2000, "octagon")):
        plate = sh.box(0, 0, 198 * MM, 148 * MM)
        nx = int(np.ceil(np.sqrt(count * 198 / 148)))
        xy = [(3 + 192 * (i + 0.5) / nx, 3 + 142 * (j + 0.5) / (count // nx + 1)) for i in range(nx) for j in range(count // nx + 1)][:count]
        if shape == "square":
            voids = [sh.box((x - 0.25) * MM, (y - 0.25) * MM, (x + 0.25) * MM, (y + 0.25) * MM) for x, y in xy]
        else:
            voids = [sh.Point(x * MM, y * MM).buffer(0.3 * MM, quad_segs=2 if shape == "octagon" else 4) for x, y in xy]
        polygon = plate.difference(sh.union_all(voids))
        contacts = rng.uniform((5 * MM, 5 * MM), (190 * MM, 140 * MM), (40, 2))
        contacts = contacts[sh.distance(sh.points(contacts), polygon.boundary) > 0.4 * MM]
        contacts = contacts[sh.contains_xy(polygon, *contacts.T)]
        clear = np.full(len(contacts), 125e-6)
        print(f"{label}: {len(corners(polygon))} re-entrant corners of 45 degrees or more")
        for key, factory in GENS.items():
            log = []
            began = time.perf_counter()
            try:
                out = factory(log)(polygon, 0.8e-3, contacts, np.empty((0, 2)), clear)
            except Exception as exc:  # noqa: BLE001
                print(f"  {key:28s} FAILED {type(exc).__name__}: {str(exc)[:80]}")
                continue
            q = lib.quality(out[0], out[1])
            print(f"  {key:28s} V {q['vertices']:7d} angles {q['min_angle']:5.1f}-{q['max_angle']:5.1f} faces above 150 degrees {q['gt150']:5d}  {1e3 * (time.perf_counter() - began):8.0f} ms", flush=True)
