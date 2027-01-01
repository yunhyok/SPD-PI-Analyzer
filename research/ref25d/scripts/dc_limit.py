"""Resistive limit of the 2.5D model where the facing sheets have different outlines (cases b, c, f).

The model ties the current of a sheet to the opposite current of the sheet it faces.  That is what
the field enforces once w mu0 d exceeds the sheet resistance (here above about 2.4 MHz).  Below,
each sheet conducts on its own: the return spreads over the whole GND sheet, not only under the
power sheet.  The loop resistance is then the sum of the two-point resistances of the two sheets,
each taken alone.  A sheet alone = the sheet over a perfect conductor of its own outline (mlplane,
1 kHz), so the numbers come from the same mesh rules as everything else.  Case a is the control:
same outlines, the two must agree.

Prints, for port P1 (and P2 in case f) with P3 closed on 1 mohm, the board part of R (the load
removed): the 2.5D model at 100 kHz, independent sheets, and the program at 100 kHz.
"""
import sys
import numpy as np
import shapely
import cases
sys.path.insert(0, cases.ROOT)
from mlplane import Board, connect


def alone(name, layer, keep):
    """Two-point resistances to P3 (ohm) in one sheet of the case, over a perfect conductor of its own outline."""
    c = cases.CASES[name]
    _, add, cut = c["layers"][layer]
    shape = shapely.unary_union([shapely.box(x, y, x + w, y + h) for x, y, w, h in add])
    for x, y, w, h in cut:
        shape = shape.difference(shapely.box(x, y, x + w, y + h))
    shape = shapely.affinity.scale(shape, 1e-3, 1e-3, origin=(0, 0))
    b = Board()
    b.copper("S", cases.T, cases.SIGMA)
    b.dielectric(cases.D, cases.ER, cases.TAND)
    b.copper("IDEAL", cases.T, 1e15)
    up, low = b.sheet("S", shape), b.sheet("IDEAL", shape)
    for port, x, y, _, _ in c["ports"]:
        b.port(port, x * 1e-3, y * 1e-3, cases.RADIUS, up, low)
    return np.diag(connect(b.solve([1e3], 0.5e-3, ntheta=32, mass="mixed"), keep, loads=[(2, cases.SHORT)])[0].real) - cases.SHORT


print("board part of the loop resistance at a port with P3 closed, mohm (the 1 mohm load removed)")
print("case port | 2.5D model at 100 kHz | sheets conducting independently (power + GND) | model / independent | program adaptive / independent | program with GND sheet Z = 0 / independent")
for name, ports in (("a", [0]), ("b", [0]), ("c", [0]), ("f", [0, 1])):
    c = cases.CASES[name]
    keep = [k for k in range(len(c["ports"])) if k != 2]
    power, ground = alone(name, 0, keep), alone(name, 1, keep)
    at100k = lambda tag: np.diag(connect(np.load(f"{cases.ROOT}/out/{tag}.npz")["z"][:1], keep, loads=[(2, cases.SHORT)])[0].real) - cases.SHORT
    model, prog, prog0 = at100k(f"ref_{name}"), at100k(f"prog_{name}_adaptive"), at100k(f"prog0_{name}_adaptive")
    for k in ports:
        free = power[k] + ground[k]
        print(f"{name}    {c['ports'][keep[k]][0]}   | {model[k] * 1e3:7.4f} | {free * 1e3:7.4f} ({power[k] * 1e3:.4f} + {ground[k] * 1e3:.4f}) | "
              f"{model[k] / free:.4f} | {prog[k] / free:.4f} | {prog0[k] / free:.4f}", flush=True)
