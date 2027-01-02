"""Exact 2.5-D solve (research/ref25d/mlplane.py) of the plane pair with the 25 GND holes of d_antipads cut out.

    python research/ref3d/holes25d.py > research/ref3d/out/holes25d.txt

The plane pair of a_plain without the Top layer and the vias, two column ports (40 um); holes of radius 0.25 mm at a
pitch of 0.8 mm (24-sided polygons) in GND.  Lossless copper, er 4, tan d 0.02, 50 MHz and 3.4 to 6.2 GHz in steps of 20 MHz.
"""

import sys
from pathlib import Path

import numpy as np
import shapely

from compare import summary

sys.path.append(str(Path(__file__).resolve().parents[1] / "ref25d"))
from mlplane import Board  # noqa: E402

MM = 1e-3
F = np.r_[0.05, np.arange(3.4, 6.2, 0.02)]
POWER, GROUND = shapely.box(1 * MM, 1 * MM, 15 * MM, 9 * MM), shapely.box(0, 0, 16 * MM, 10 * MM)
HOLES = shapely.union_all([shapely.Point((6.4 + 0.8 * i) * MM, (3.4 + 0.8 * j) * MM).buffer(0.25 * MM, quad_segs=6) for i in range(5) for j in range(5)])

print("first pole / C against a_plain, 3-D runs: -2.41 % / -1.29 % (out/deltas_c1.md), -2.45 % / -2.27 % (out/deltas_base.md); v0.4.0: -0.00 % / -4.39 %")
for h in (0.15, 0.1):
    first = None
    for name, ground in (("no hole", GROUND), ("25 holes", GROUND.difference(HOLES))):
        b = Board()
        b.copper("P", 1e-6, 1e12)
        b.dielectric(1e-4, 4.0, 0.02)
        b.copper("G", 1e-6, 1e12)
        p, g = b.sheet("P", POWER), b.sheet("G", ground)
        b.port("P1", 4 * MM, 3 * MM, 40e-6, p, g)
        b.port("P2", 11 * MM, 6.5 * MM, 40e-6, p, g)
        info = {}
        s = summary({"f_ghz": F, "z": b.solve(F * 1e9, h * MM, ntheta=16, info=info, surface="none")})
        now = s["poles"][0][0], s["Z21"]["C_pF"]
        first = first or now
        print(f"mesh {h} mm, {name:8s} {info['unknowns']:6,} unknowns: first pole {now[0]:.4f} GHz {100 * (now[0] / first[0] - 1):+.2f} %, C {now[1]:.3f} pF {100 * (now[1] / first[1] - 1):+.2f} %", flush=True)
