"""Candidate (c): the cluster rule (cluster.py) against (a) the v0.4.0 rule, on the weak cases. Errors in 1e-3 sq.

c1 = per land, self term only, outer ring held at the field of the land as a disc with all local mirror images
     and with its neighbours as floating discs                                   ("wells with more images")
c2 = joint patch of the cluster, superposition of the logarithmic fields of point sources (and point images)
c3 = joint patch of the cluster, equipotential discs (multipoles) with their images
The local model is the infinite plane / half plane / quadrant; the far rim at R = 20 mm is left to the mesh.
Columns: uniform pitch 20a, 10a, 5a, 2a, then the program's refinement loop from 20a with the patch exempt.
usage: python t30_cluster.py [corner|edge|pair|row ...]
"""
import sys
import time
from math import pi

import numpy as np

import exact
from cluster import correction
from harness import Sheet, arc, disc, half, laplacian, loop, quarter, refine_run

A, R = 100e-6, 20e-3
want = sys.argv[1:] or ["corner", "edge", "pair"]
ORDER = 24


def rule(kind, domain, origin=0j, frame=1 + 0j, rings=3):
    def post(sheet):
        c = ((sheet.points[sheet.pins] @ (1, 1j)) - origin) * frame
        model = exact.Model(c, sheet.lands, domain, np.inf, ORDER, polarised=kind != "c2")
        return correction(laplacian(sheet), sheet.points, sheet.pins, model, rings, origin, frame, self_only=kind == "c1")
    return post


def table(title, shape, contacts, lands, measure, ref, grounded, domain, origin=0j, frame=1 + 0j):
    names = list(measure)
    rows = {k: [] for k in names}
    variants = [("a  v0.4.0 rule", {}, None)] + [(f"{k} cluster rule", {"rule": "none"}, rule(k, domain, origin, frame)) for k in ("c1", "c2", "c3")]
    for label, kw, post in variants:
        cells = {k: [] for k in names}
        for p in (20, 10, 5, 2):
            t = time.perf_counter()
            s = Sheet(shape, p * A, contacts, lands, **kw)
            z, _ = s.impedance(grounded)
            if post:
                z = z + post(s)[0]
            if p == 20:
                t20 = time.perf_counter() - t
            for k in names:
                cells[k].append(f"{1e3*(measure[k](z)-ref[k]):+7.1f}")
        ada = {k: [] for k in names}
        size = []
        for tol, passes in ((0.02, 4), (0.005, 8)):
            for step, s, z, change, done in refine_run(shape, 20 * A, contacts, lands, grounded, tol, passes, post=post, **kw):
                pass
            for k in names:
                ada[k].append(f"{1e3*(measure[k](z)-ref[k]):+7.1f}({step}{'' if done else '!'})")
            size.append(s.vertices)
        for k in names:
            rows[k].append(f"    {label:20s} {' '.join(cells[k])} | {ada[k][0]:>12s} {ada[k][1]:>12s} | {1e3*t20:5.1f} ms  {size[0]}/{size[1]}")
    for k in names:
        print(f"{title} {k}: reference {ref[k]:.5f} sq   [errors in 1e-3 sq]")
        print(f"    {'variant':20s} {'h=20a':>7s} {'10a':>7s} {'5a':>7s} {'2a':>7s} | {'adaptive':>12s} {'fine':>12s} | time(20a) vertices adaptive/fine")
        print("\n".join(rows[k]))
    sys.stdout.flush()


if "corner" in want:
    for g in (1.25, 1.5, 2, 3):
        c = np.array([(g * A, g * A)])
        ref, _ = exact.solve([complex(*c[0])], [A], "quarter", R, 60)
        table(f"A corner g={g}", quarter(R), c, [A], {"Z11": lambda z: z[0, 0]}, {"Z11": ref[0, 0]}, arc(R), "quarter")

if "edge" in want:
    for g in (1.25, 2.0):
        c = np.array([(1.3e-3, g * A)])
        ref = exact.solve([complex(*c[0])], [A], "half", R, 80)[0][0, 0]
        table(f"B edge g={g}", half(R), c, [A], {"Z11": lambda z: z[0, 0]}, {"Z11": ref}, arc(R), "half")

CENTRE = np.array((2.6e-3, -1.4e-3))
DIRECTION = np.array((np.cos(0.5), np.sin(0.5)))
common = lambda z: 1 / np.linalg.inv(z).sum()

if "pair" in want:
    for d in (2.5, 3, 4, 5, 7):
        c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
        ref, _ = exact.solve(c[:, 0] + 1j * c[:, 1], [A, A], "disc", R, 60)
        table(f"C pair d={d}", disc(R), c, [A, A], {"loop": lambda z: loop(z, 0, 1), "alone": lambda z: z[0, 0], "common": common},
              {"loop": loop(ref, 0, 1), "alone": ref[0, 0], "common": common(ref)}, arc(R), "disc")

if "row" in want:
    # a pair next to a straight edge and a pair in a corner: neighbours and images together
    for g, d in ((1.5, 3), (2, 4)):
        c = np.array([(1.3e-3, g * A), (1.3e-3 + d * A, g * A)])
        ref, _ = exact.solve(c[:, 0] + 1j * c[:, 1], [A, A], "half", R, 60)
        table(f"E pair d={d} at g={g} from an edge", half(R), c, [A, A], {"loop": lambda z: loop(z, 0, 1), "alone": lambda z: z[0, 0], "common": common},
              {"loop": loop(ref, 0, 1), "alone": ref[0, 0], "common": common(ref)}, arc(R), "half")
        c = np.array([(g * A, g * A), (g * A + d * A, g * A)])
        ref, _ = exact.solve(c[:, 0] + 1j * c[:, 1], [A, A], "quarter", R, 60)
        table(f"E pair d={d} at g={g} in a corner", quarter(R), c, [A, A], {"loop": lambda z: loop(z, 0, 1), "alone": lambda z: z[0, 0], "common": common},
              {"loop": loop(ref, 0, 1), "alone": ref[0, 0], "common": common(ref)}, arc(R), "quarter")
