"""Candidate c7: polarisability of the land as a rank-2 term in the stiffness (harness.dipoles), on top of the
v0.4.0 rule ("a+c7": with the repository's image-distance fit, which already holds the polarisation by the own
image at a straight edge; "p+c7": wells() with that fit switched off, so that the term is the only model of it).
Errors in 1e-3 sq against exact.py. usage: python t35_dipole.py [single|corner|edge|pair ...]
"""
import sys
import time

import numpy as np

import exact
from harness import Sheet, arc, disc, half, loop, quarter, refine_run

A, R = 100e-6, 20e-3
want = sys.argv[1:] or ["single", "corner", "edge", "pair"]
VARIANTS = [("a  v0.4.0 rule", {}), ("p  no image fit", {"rule": "plain"}), ("a+c7", {"dipole": True}), ("p+c7", {"rule": "plain", "dipole": True})]
common = lambda z: 1 / np.linalg.inv(z).sum()


def table(title, shape, contacts, lands, measure, ref, grounded, variants=VARIANTS):
    names = list(measure)
    rows = {k: [] for k in names}
    for label, kw in variants:
        cells = {k: [] for k in names}
        for p in (20, 10, 5, 2):
            t = time.perf_counter()
            s = Sheet(shape, p * A, contacts, lands, **kw)
            z, _ = s.impedance(grounded)
            if p == 20:
                t20 = time.perf_counter() - t
            for k in names:
                cells[k].append(f"{1e3*(measure[k](z)-ref[k]):+7.1f}")
        ada = {k: [] for k in names}
        size = []
        for tol, passes in ((0.02, 4), (0.005, 8)):
            for step, s, z, change, done in refine_run(shape, 20 * A, contacts, lands, grounded, tol, passes, **kw):
                pass
            for k in names:
                ada[k].append(f"{1e3*(measure[k](z)-ref[k]):+7.1f}({step}{'' if done else '!'})")
            size.append(s.vertices)
        for k in names:
            rows[k].append(f"    {label:16s} {' '.join(cells[k])} | {ada[k][0]:>12s} {ada[k][1]:>12s} | {1e3*t20:5.1f} ms  {size[0]}/{size[1]}")
    for k in names:
        print(f"{title} {k}: reference {ref[k]:.5f} sq   [errors in 1e-3 sq]")
        print(f"    {'variant':16s} {'h=20a':>7s} {'10a':>7s} {'5a':>7s} {'2a':>7s} | {'adaptive':>12s} {'fine':>12s} | time(20a) vertices adaptive/fine")
        print("\n".join(rows[k]))
    sys.stdout.flush()


if "single" in want:
    # one land far from everything: the term must do nothing (spurious polarisation by an irregular mesh)
    rng = np.random.default_rng(3)
    worst = {label: 0.0 for label, _ in VARIANTS}
    for trial in range(12):
        c = rng.uniform(-9e-3, 9e-3, 2)
        ref = np.arccosh((R * R + A * A - c @ c) / (2 * A * R)) / (2 * np.pi)
        for label, kw in VARIANTS:
            for p in (20, 10, 5, 2, 1.3):
                z, _ = Sheet(disc(R), p * A, c[None], [A], **kw).impedance(arc(R))
                worst[label] = max(worst[label], abs(z[0, 0] - ref))
    print("single land at 12 random places, pitch 20a .. 1.3a: largest |error| in 1e-3 sq:", {k: round(1e3 * v, 2) for k, v in worst.items()})

if "corner" in want:
    for g in (1.25, 1.5, 2, 3):
        c = np.array([(g * A, g * A)])
        ref, _ = exact.solve([complex(*c[0])], [A], "quarter", R, 60)
        table(f"A corner g={g}", quarter(R), c, [A], {"Z11": lambda z: z[0, 0]}, {"Z11": ref[0, 0]}, arc(R))

if "edge" in want:
    for g in (1.25, 2.0):
        c = np.array([(1.3e-3, g * A)])
        ref = exact.solve([complex(*c[0])], [A], "half", R, 80)[0][0, 0]
        table(f"B edge g={g}", half(R), c, [A], {"Z11": lambda z: z[0, 0]}, {"Z11": ref}, arc(R))

CENTRE = np.array((2.6e-3, -1.4e-3))
DIRECTION = np.array((np.cos(0.5), np.sin(0.5)))
if "pair" in want:
    for d in (2.5, 3, 4, 5, 7):
        c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
        ref, _ = exact.solve(c[:, 0] + 1j * c[:, 1], [A, A], "disc", R, 60)
        table(f"C pair d={d}", disc(R), c, [A, A], {"loop": lambda z: loop(z, 0, 1), "alone": lambda z: z[0, 0], "common": common},
              {"loop": loop(ref, 0, 1), "alone": ref[0, 0], "common": common(ref)}, arc(R), [VARIANTS[0], VARIANTS[2]])
