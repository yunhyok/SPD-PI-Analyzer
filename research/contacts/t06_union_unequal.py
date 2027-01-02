"""Capacity of the union of two overlapping discs of unequal radii: closed form against the P2 reference (fineref.py).
The union is bounded by two arcs that meet at the exterior angle s1 + s2 (s_i: angle at centre i between the line of
centres and the radius to the crossing point). w = (z - ic) / (z + ic) turns the outside into a wedge of angle
t = s1 + s2 in which infinity lies at the angle s1 from one side; the power pi / t opens it to a half plane:
    cap = pi c / (t sin(pi s1 / t)),   c = a1 sin s1 = half the common chord.
Equal radii: pi sin(s) / (2 s), the formula of exact.union_capacity. (A first version without the sine factor was
wrong by 0.02 to 0.07 sq for unequal radii: out/t06_union_unequal_wrong_formula.txt.)
Z11 of the union at the centre of the grounded disc R is ln(R / cap) / (2 pi) up to (size / R)^2.
"""
from math import acos, log, pi, sin, sqrt

import numpy as np
import shapely as sh

import fineref as fr

A, R = 100e-6, 20e-3
DISC = fr.arc_polygon(R, 0, 2 * pi, 720)[:-1]
far = lambda mid: np.hypot(*mid) > 0.9995 * R

for a1, a2, d in ((1.0, 1.0, 1.5), (1.0, 0.6, 1.2), (1.0, 0.4, 1.0), (1.0, 0.8, 0.5), (1.0, 0.5, 1.45)):
    s1 = acos((d * d + a1 * a1 - a2 * a2) / (2 * d * a1))
    s2 = acos((d * d + a2 * a2 - a1 * a1) / (2 * d * a2))
    cap = pi * a1 * sin(s1) / ((s1 + s2) * sin(pi * s1 / (s1 + s2)))
    x1, x2 = -a1 * np.cos(s1), d - a1 * np.cos(s1)  # the common chord on the y axis
    union = sh.union_all([sh.Polygon(fr.circle((x1 * A, 0.0), a1 * A, 128)), sh.Polygon(fr.circle((x2 * A, 0.0), a2 * A, 128))])
    ring = np.asarray(union.exterior.coords)[:-1]
    if not union.exterior.is_ccw:
        ring = ring[::-1]
    area = sqrt(union.area / pi) / A
    closed = log(R / (cap * A)) / (2 * pi)
    fr.run(f"union a1={a1} a2={a2} d={d}: capacity radius {cap:.4f}, equal-area radius {area:.4f} "
           f"(equal-area error {log(cap / area) / (2 * pi) * 1e3:+.2f}e-3 sq), largest land alone {log(cap / max(a1, a2)) / (2 * pi) * 1e3:+.2f}e-3 sq",
           DISC, [ring], far, {"Z11": lambda z: z[0, 0]}, exact={"Z11": closed})
