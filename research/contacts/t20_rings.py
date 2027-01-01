"""Candidate (b): explicitly meshed lands (n tied vertices on the land circle, `count` graded rings at a q^k)
against (a) the v0.4.0 rule, on the weak cases. Errors in milli-squares against exact.py.

b1 = rings, no contact rule.  b2 = rings and the v0.4.0 rule on top (wells() accepts lands of several vertices).
Columns: uniform pitch 20a, 10a, 5a, 2a, then the program's refinement loop from 20a (adaptive, fine).
usage: python t20_rings.py [corner|edge|pair|overlap ...]
"""
import sys
import time
from math import pi

import numpy as np

import exact
from harness import Sheet, arc, disc, half, loop, quarter, refine_run

A, R = 100e-6, 20e-3
want = sys.argv[1:] or ["corner", "edge", "pair", "overlap"]
VARIANTS = [("a  v0.4.0 rule", {})]
RINGS = ((6, 2.0, 0), (8, 2.0, 0), (12, 2.0, 0), (6, 2.0, 1), (8, 2.0, 1), (12, 1.6, 1), (8, 2.0, 2), (12, 1.6, 2))
if "few" in sys.argv:
    RINGS = ((8, 2.0, 0), (12, 2.0, 0), (8, 2.0, 1), (12, 1.6, 2))
for n, q, count in RINGS:
    VARIANTS.append((f"b1 n={n} rings={count} q={q}", {"ring": (n, q, count), "rule": "none"}))
    VARIANTS.append((f"b2 n={n} rings={count} q={q}", {"ring": (n, q, count), "rule": "wells"}))


def table(title, shape, contacts, lands, measure, ref, grounded):
    """`measure` and `ref` may be dicts of several quantities taken from the same meshes."""
    if not isinstance(measure, dict):
        measure, ref = {"": measure}, {"": ref}
    names = list(measure)
    rows = {k: [] for k in names}
    base = None
    for label, kw in VARIANTS:
        cells, verts = {k: [] for k in names}, []
        for p in (20, 10, 5, 2):
            t = time.perf_counter()
            try:
                s = Sheet(shape, p * A, contacts, lands, **kw)
                z, _ = s.impedance(grounded)
                for k in names:
                    cells[k].append(f"{1e3*(measure[k](z)-ref[k]):+7.1f}")
                verts.append(s.vertices)
            except Exception as exc:  # a mesh that cannot be built is a result too
                for k in names:
                    cells[k].append(f"{'fail':>7s}")
                verts.append(0)
                print("      ", label, p, type(exc).__name__, str(exc)[:80])
            if p == 20:
                t20 = time.perf_counter() - t
        if base is None:
            base = verts
        ada = {k: [] for k in names}
        size = []
        for tol, passes in ((0.02, 4), (0.005, 8)):
            try:
                for step, s, z, change, done in refine_run(shape, 20 * A, contacts, lands, grounded, tol, passes, **kw):
                    pass
                for k in names:
                    ada[k].append(f"{1e3*(measure[k](z)-ref[k]):+7.1f}({step}{'' if done else '!'})")
                size.append(s.vertices)
            except Exception as exc:
                for k in names:
                    ada[k].append(f"{'fail':>10s}")
                size.append(0)
                print("      ", label, "refine", type(exc).__name__, str(exc)[:80])
        extra = (verts[0] - base[0]) / len(contacts)
        for k in names:
            rows[k].append(f"    {label:24s} {' '.join(cells[k])} | {ada[k][0]:>12s} {ada[k][1]:>12s} | {extra:+6.1f}   {1e3*t20:5.1f} ms  {size[0]}/{size[1]}")
    for k in names:
        print(f"{title} {k}: reference {ref[k]:.5f} sq   [errors in 1e-3 sq]")
        print(f"    {'variant':24s} {'h=20a':>7s} {'10a':>7s} {'5a':>7s} {'2a':>7s} | {'adaptive':>12s} {'fine':>12s} | +vert/land  time(20a) adaptive-vertices")
        print("\n".join(rows[k]))
    sys.stdout.flush()


if "corner" in want:
    for g in (1.25, 1.5, 2, 3):
        c = np.array([(g * A, g * A)])
        ref, _ = exact.solve([complex(*c[0])], [A], "quarter", R, 60)
        table(f"A corner g={g} Z11", quarter(R), c, [A], lambda z: z[0, 0], ref[0, 0], arc(R))

if "edge" in want:
    for g in (0.5, 1.25, 2.0):
        c = np.array([(1.3e-3, g * A)])
        if g > 1:
            ref = exact.solve([complex(*c[0])], [A], "half", R, 80)[0][0, 0]
        else:
            cap = exact.union_capacity(2 * g)
            ref = 0.0
            for source, size in ((c[0], A), (c[0] * (1, -1), cap * cap * A)):
                inverse = R * R * source / (source @ source)
                ref += np.log(np.linalg.norm(source) * np.linalg.norm(c[0] - inverse) / (R * size)) / (2 * pi)
        table(f"B edge g={g} Z11", half(R), c, [A], lambda z: z[0, 0], ref, arc(R))

CENTRE = np.array((2.6e-3, -1.4e-3))
DIRECTION = np.array((np.cos(0.5), np.sin(0.5)))

if "pair" in want:
    for d in (2.5, 3, 4, 5, 7):
        c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
        ref, _ = exact.solve(c[:, 0] + 1j * c[:, 1], [A, A], "disc", R, 60)
        common = lambda z: 1 / np.linalg.inv(z).sum()
        table(f"C pair d={d}", disc(R), c, [A, A], {"loop": lambda z: loop(z, 0, 1), "alone": lambda z: z[0, 0], "common": common},
              {"loop": loop(ref, 0, 1), "alone": ref[0, 0], "common": common(ref)}, arc(R))

if "overlap" in want:
    for d in (1.2, 1.5, 1.8):
        c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
        cap = exact.union_capacity(d) * A
        ref = np.log((R * R - CENTRE @ CENTRE) / (R * cap)) / (2 * pi)
        table(f"D overlap d={d}", disc(R), c, [A, A], {"alone (union as one conductor)": lambda z: z[0, 0], "spurious loop (+ref)": lambda z: loop(z, 0, 1) + ref},
              {"alone (union as one conductor)": ref, "spurious loop (+ref)": ref}, arc(R))
