"""Baseline (a): the v0.4.0 contact rule on the weak cases, against the mesh-free reference exact.py.

Land radius a = 100 um, outer radius R = 20 mm (rim held at 0 V), unit sheet conductance: all values in squares.
Uniform pitch / a = 20, 10, 5, 2 without refinement, then the program's refinement loop from pitch 20 a and 10 a
("adaptive" = 2 % and 4 passes, "fine" = 0.5 % and 8 passes) driven by the DC fields of the lands.
usage: python t10_baseline.py [corner|edge|pair|overlap ...]
"""
import sys
import time
from math import pi

import numpy as np

import exact
from harness import Sheet, arc, disc, half, loop, quarter, refine_run

A, R = 100e-6, 20e-3
PITCHES = (20, 10, 5, 2)
MODES = (("adaptive", 0.02, 4), ("fine", 0.005, 8))
want = sys.argv[1:] or ["corner", "edge", "pair", "overlap"]


def run(shape, contacts, lands, measure, ref, grounded, **kw):
    """Errors of measure(z) against ref for uniform pitches and for the two refinement modes."""
    out = []
    for p in PITCHES:
        t = time.perf_counter()
        s = Sheet(shape, p * A, contacts, lands, **kw)
        z, _ = s.impedance(grounded)
        out.append((f"h={p}a", measure(z) - ref, s.vertices, time.perf_counter() - t))
    for name, tol, passes in MODES:
        for p in (20, 10):
            t = time.perf_counter()
            for step, s, z, change, done in refine_run(shape, p * A, contacts, lands, grounded, tol, passes, **kw):
                pass
            out.append((f"{name} from {p}a ({step}p{'' if done else '!'})", measure(z) - ref, s.vertices, time.perf_counter() - t))
    return out


def show(title, ref, rows):
    print(f"{title}: reference {ref:.5f} sq")
    for label, err, n, t in rows:
        print(f"    {label:26s} error {err:+.4f} sq = {100*err/ref:+6.2f} %   vertices {n:6d}  {t:5.2f} s")
    sys.stdout.flush()


if "corner" in want:
    print("== A. land in a right-angle corner, g radii from both edges (quarter disc). Z11 to the far arc")
    for g in (1.25, 1.5, 2, 3, 5):
        c = np.array([(g * A, g * A)])
        ref, res = exact.solve([complex(*c[0])], [A], "quarter", R, 60)
        pts = exact.points_only([complex(*c[0])], [A], "quarter", R)
        rows = run(quarter(R), c, [A], lambda z: z[0, 0], ref[0, 0], arc(R))
        show(f"corner g={g} (point sources + images: {pts[0,0]-ref[0,0]:+.4f} sq, residual {res:.0e})", ref[0, 0], rows)

if "edge" in want:
    print("== B. land g radii from a straight open edge (half disc). Z11 to the far arc")
    for g in (0.5, 1.0, 1.25, 1.5, 2.0, 3.0):
        c = np.array([(1.3e-3, g * A)])
        if g > 1:
            ref, res = exact.solve([complex(*c[0])], [A], "half", R, 80)
            ref = ref[0, 0]
        else:
            # land and image are one conductor of capacity cap * a: two sources in the grounded disc
            cap = exact.union_capacity(2 * g)
            ref = 0.0
            for source, size in ((c[0], A), (c[0] * (1, -1), cap * cap * A)):
                inverse = R * R * source / (source @ source)
                ref += np.log(np.linalg.norm(source) * np.linalg.norm(c[0] - inverse) / (R * size)) / (2 * pi)
        rows = run(half(R), c, [A], lambda z: z[0, 0], ref, arc(R))
        show(f"edge g={g}", ref, rows)

CENTRE = np.array((2.6e-3, -1.4e-3))
DIRECTION = np.array((np.cos(0.5), np.sin(0.5)))

if "pair" in want:
    print("== C. two lands, centre spacing d radii (disc). loop = +1/-1 between them; alone = one driven, the other floating;")
    print("      common = both tied together to the far arc")
    for d in (2.5, 3, 4, 5, 7, 10):
        c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
        ref, res = exact.solve(c[:, 0] + 1j * c[:, 1], [A, A], "disc", R, 60)
        pts = exact.points_only(c[:, 0] + 1j * c[:, 1], [A, A], "disc", R)
        common = lambda z: 1 / np.linalg.inv(z).sum()
        for name, f in (("loop", lambda z: loop(z, 0, 1)), ("alone", lambda z: z[0, 0]), ("common", common)):
            rows = run(disc(R), c, [A, A], f, f(ref), arc(R))
            show(f"pair d={d} {name} (point sources: {f(pts)-f(ref):+.4f} sq, residual {res:.0e})", f(ref), rows)

if "overlap" in want:
    print("== D. two overlapping lands (circles cross, centres outside each other), physically one conductor.")
    print("      alone = Z11 against the union as one equipotential; loop = +1/-1 between the two (exact: 0)")
    for d in (1.2, 1.5, 1.8):
        c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
        cap = exact.union_capacity(d) * A
        ref = np.log((R * R - CENTRE @ CENTRE) / (R * cap)) / (2 * pi)
        rows = run(disc(R), c, [A, A], lambda z: z[0, 0], ref, arc(R))
        show(f"overlap d={d} alone", ref, rows)
        rows = run(disc(R), c, [A, A], lambda z: loop(z, 0, 1) + ref, ref, arc(R))
        show(f"overlap d={d} loop (error = the spurious loop itself, % of the union value)", ref, rows)
