"""Exact 2.5-D solve (research/ref25d/mlplane.py) of b_stitched: is the 6.43 GHz resonance of the 3-D run a 2.5-D effect?

    python research/ref3d/stitch25d.py > research/ref3d/out/stitch25d.txt

GND - power - GND with all via barrels between the two GND sheets and the ports between power and the upper GND sheet.
Left out: the Top layer with its pads and straps, and the antipads.  Via discs of 0.1 mm (the barrel) and, last row,
0.25 mm (the antipad).  Lossless copper, er 4, tan d 0.02, 50 MHz and 4.8 to 8.3 GHz in steps of 50 MHz.
"""

import sys
from pathlib import Path

import numpy as np
import shapely

from compare import summary

sys.path.append(str(Path(__file__).resolve().parents[1] / "ref25d"))
from mlplane import Board  # noqa: E402

MM = 1e-3
F = np.r_[0.05, np.arange(4.8, 8.3, 0.05)]
POWER, GROUND = shapely.box(1 * MM, 1 * MM, 15 * MM, 9 * MM), shapely.box(0, 0, 16 * MM, 10 * MM)
VIAS = ((4.8, 3.0), (11.0, 7.3), (2.5, 7.5), (8.0, 2.5), (13.5, 2.5), (8.0, 7.5))

print("3-D run (out/compare_b_stitched.md): poles 5.2893 (Q 50.0), 6.4340, 7.1259 GHz; v0.4.0: 5.3116, 7.7465 GHz")
for h, disc in ((0.3, 0.1), (0.25, 0.1), (0.22, 0.1), (0.3, 0.25)):
    b = Board()
    for name in ("G1", "P", "G2"):
        if name != "G1":
            b.dielectric(1e-4, 4.0, 0.02)
        b.copper(name, 1e-6, 1e12)
    g1, p, g2 = b.sheet("G1", GROUND), b.sheet("P", POWER), b.sheet("G2", GROUND)
    b.port("P1", 4 * MM, 3 * MM, 1e-4, p, g1)
    b.port("P2", 11 * MM, 6.5 * MM, 1e-4, p, g1)
    for x, y in VIAS:
        b.branch(x * MM, y * MM, disc * MM, g1, g2)
    info = {}
    s = summary({"f_ghz": F, "z": b.solve(F * 1e9, h * MM, ntheta=16, info=info, surface="none")})
    poles = ", ".join(f"{f:.4f} (Q {q:.1f})" for f, q in s["poles"])
    peaks = ", ".join(f"{f:.3f} GHz {z:.2f} ohm" for f, z in s["Z11"]["peaks"][:3])
    print(f"mesh {h} mm, via disc {disc} mm, {info['unknowns']} unknowns: C {s['Z11']['C_pF']:.3f} pF, poles {poles} GHz; |Z11| peaks {peaks}", flush=True)
