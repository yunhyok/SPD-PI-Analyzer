"""Exact 2.5-D solve (research/ref25d/mlplane.py) of the plane pair with a slot: does the 2.5-D model itself show it?

    python research/ref3d/slot25d.py > research/ref3d/out/slot25d.txt

The plane pair of a_plain without the Top layer and the vias, two column ports (40 um); the slot of c_gslot in GND and
the slot of c_pslot in the power sheet.  Lossless copper, er 4, tan d 0.02, 50 MHz and 3 to 12 GHz in steps of 25 MHz.
"""

import sys
from pathlib import Path

import numpy as np
import shapely

from compare import summary

sys.path.append(str(Path(__file__).resolve().parents[1] / "ref25d"))
from mlplane import Board  # noqa: E402

MM = 1e-3
F = np.r_[0.05, np.linspace(3.0, 12.0, 361)]


def box(*sides):
    return shapely.box(*(MM * v for v in sides))


POWER, GROUND = box(1, 1, 15, 9), box(0, 0, 16, 10)
CASES = {
    "no slot": (POWER, GROUND),
    "GND slot": (POWER, GROUND.difference(box(7.5, 2, 7.8, 8))),
    "power slot": (POWER.difference(box(7.5, 1, 7.8, 7)), GROUND),
}

print("first pole, 3-D run: a_plain 5.3087, c_gslot 4.1998 (-20.89 %), c_pslot 3.3308 GHz; v0.4.0: 5.3348, 5.3348 (-0.00 %), 3.1632 GHz")
for h in (0.15, 0.1):
    first = None
    for name, (power, ground) in CASES.items():
        b = Board()
        b.copper("P", 1e-6, 1e12)
        b.dielectric(1e-4, 4.0, 0.02)
        b.copper("G", 1e-6, 1e12)
        p, g = b.sheet("P", power), b.sheet("G", ground)
        b.port("P1", 4 * MM, 3 * MM, 40e-6, p, g)
        b.port("P2", 11 * MM, 6.5 * MM, 40e-6, p, g)
        info = {}
        s = summary({"f_ghz": F, "z": b.solve(F * 1e9, h * MM, ntheta=16, info=info, surface="none")})
        pole = s["poles"][0][0]
        first = first or pole
        print(f"mesh {h} mm, {name:10s} {info['unknowns']:6,} unknowns: C {s['Z21']['C_pF']:.3f} pF, poles {', '.join(f'{f:.4f}' for f, _ in s['poles'][:4])} GHz, first pole {100 * (pole / first - 1):+.2f} %", flush=True)
