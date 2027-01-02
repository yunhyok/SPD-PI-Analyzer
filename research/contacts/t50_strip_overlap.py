"""E. Two lands on a strip of copper 3, 4, 6 land radii wide (0.3 mm copper for a 0.1 mm land): loop between them.
   Reference: exact.strip_loop (closed-form images of both edges, multipoles), checked below against a wide strip.
D. Overlapping lands merged into one land of the radius of equal logarithmic capacity (candidate m).
Errors in 1e-3 sq.  usage: python t50_strip_overlap.py [strip|overlap]
"""
import sys
import time
from math import pi

import numpy as np
import shapely as sh

import exact
from harness import Sheet, arc, disc, loop, refine_run

A, R = 100e-6, 20e-3
want = sys.argv[1:] or ["strip", "overlap"]


def table(title, shape, contacts, lands, measure, ref, grounded, variants, drives=None):
    names = list(measure)
    print(f"{title}   [errors in 1e-3 sq]")
    print(f"    {'variant':22s} {'measure':8s} {'h=20a':>8s} {'10a':>8s} {'5a':>8s} {'2a':>8s} | {'adaptive':>13s} {'fine':>13s} | +vert/land time(20a) vertices 20a / adaptive / fine")
    base = None
    for label, kw in variants:
        kw = dict(kw)
        own = kw.pop("contacts", None)
        cc, ll, mm = (contacts, lands, measure) if own is None else own
        cells = {k: [] for k in names}
        verts = []
        for p in (20, 10, 5, 2):
            t = time.perf_counter()
            try:
                s = Sheet(shape, p * A, cc, ll, **kw)
                z, _ = s.impedance(grounded)
                for k in names:
                    cells[k].append(f"{1e3*(mm[k](z)-ref[k]):+8.1f}")
                verts.append(s.vertices)
            except Exception as exc:
                for k in names:
                    cells[k].append(f"{'fail':>8s}")
                verts.append(0)
                print("      ", label, p, type(exc).__name__, str(exc)[:90])
            if p == 20:
                t20 = time.perf_counter() - t
        base = base or verts
        ada = {k: [] for k in names}
        size = []
        for tol, passes in ((0.02, 4), (0.005, 8)):
            try:
                for step, s, z, change, done in refine_run(shape, 20 * A, cc, ll, grounded, tol, passes, drives=drives if own is None else None, **kw):
                    pass
                for k in names:
                    ada[k].append(f"{1e3*(mm[k](z)-ref[k]):+8.1f}({step}{'' if done else '!'})")
                size.append(s.vertices)
            except Exception as exc:
                for k in names:
                    ada[k].append("fail")
                size.append(0)
                print("      ", label, "refine", type(exc).__name__, str(exc)[:90])
        for k in names:
            print(f"    {label:22s} {k:8s} {' '.join(cells[k])} | {ada[k][0]:>13s} {ada[k][1]:>13s} | {(verts[0]-base[0])/len(contacts):+5.1f}  {1e3*t20:6.1f} ms  {verts[0]} / {size[0]} / {size[1]}")
    sys.stdout.flush()


if "strip" in want:
    # check of the reference: a very wide strip is the plane, acosh(d / 2a) / pi
    wide, res = exact.strip_loop(4000.0, [-2.5 + 2000j, 2.5 + 2000j], [1, 1], 30)
    print(f"reference check: strip 4000 a wide, pair d = 5 a: {wide:.6f} against the plane {np.arccosh(2.5)/pi:.6f} (residual {res:.0e})")
    for width, offset in ((3, 0.5), (4, 0.5), (6, 0.5), (6, 0.25)):
        span = 30.0
        c = np.array([(-span / 2, offset * width), (span / 2, offset * width)])
        out = [exact.strip_loop(width, c[:, 0] + 1j * c[:, 1], [1, 1], order) for order in (20, 40)]
        ref = out[1][0]
        shape = sh.box(-45 * A, 0, 45 * A, width * A)
        variants = [("a  v0.4.0 rule", {}), ("b1 n=8 ring, no rule", {"ring": (8, 2.0, 0), "rule": "none"}),
                    ("b2 n=8 ring + rule", {"ring": (8, 2.0, 0)}), ("b2 n=12 ring + rule", {"ring": (12, 2.0, 0)}),
                    ("a+c7 dipole term", {"dipole": True}), ("p+c7 (no image fit)", {"rule": "plain", "dipole": True})]
        table(f"E strip {width} a wide, lands 30 a apart at {offset} of the width: reference loop {ref:.5f} sq (order 20: {out[0][0]-ref:+.1e}, residual {out[1][1]:.0e}; "
              f"plain strip between the centres {span/width:.3f} sq)", shape, c * A, [A, A], {"loop": lambda z: loop(z, 0, 1)}, {"loop": ref}, None, variants,
              drives=np.array([[1.0], [-1.0]]))  # the port is the loop between the two lands

if "overlap" in want:
    CENTRE = np.array((2.6e-3, -1.4e-3))
    DIRECTION = np.array((np.cos(0.5), np.sin(0.5)))
    for d in (1.2, 1.5, 1.8, 1.95):
        c = np.array([CENTRE - 0.5 * d * A * DIRECTION, CENTRE + 0.5 * d * A * DIRECTION])
        cap = exact.union_capacity(d) * A
        ref = np.log((R * R - CENTRE @ CENTRE) / (R * cap)) / (2 * pi)
        area = np.sqrt(sh.union_all(sh.buffer(sh.points(c), A)).area / pi)
        one = lambda z: z[0, 0]
        merged = lambda radius: {"contacts": (CENTRE[None], np.array([radius]), {"alone": one, "loop": lambda z: 0.0 * z[0, 0] + ref})}
        table(f"D overlap d={d} a: union as one conductor {ref:.5f} sq (capacity radius {cap/A:.4f} a, equal-area radius {area/A:.4f} a -> {1e3*np.log(cap/area)/(2*pi):+.1f}e-3 sq)",
              disc(R), c, [A, A], {"alone": one, "loop": lambda z: loop(z, 0, 1) + ref}, {"alone": ref, "loop": ref}, arc(R),
              [("a  v0.4.0 rule", {}), ("m  merged, capacity", merged(cap)), ("m  merged, equal area", merged(area))])
