"""BGA-like array: N x N lands of one net on one sheet (radius a, pitch p), in the disc R = 20 mm.
Reference: exact.solve (multipoles, all lands equipotential discs). Errors in 1e-3 sq.
Measures: alone = Z of the centre land, the others carry no current; loop = centre land against its neighbour;
common = all lands tied and driven together; worst = the largest |error| of any loop between two lands.
usage: python t40_array.py [N] [p/a ...]
"""
import sys
import time

import numpy as np

import exact
from cluster import correction
from harness import Sheet, arc, disc, laplacian, loop, refine_run

A, R = 100e-6, 20e-3
N = int(sys.argv[1]) if len(sys.argv) > 1 else 5
ratios = [float(x) for x in sys.argv[2:]] or [3.2, 4, 6.5, 10]
CENTRE = np.array((2.6e-3, -1.4e-3))
common = lambda z: 1 / np.linalg.inv(z).sum()


def loops(z):
    d = np.diag(z)
    return d[:, None] + d[None, :] - z - z.T


def rule(kind, rings=3, order=8):
    def post(sheet):
        c = sheet.points[sheet.pins] @ (1, 1j)
        if kind == "c4":  # joint patch of point sources, then the analytic polarisation of the cluster
            dz, inside = correction(laplacian(sheet), sheet.points, sheet.pins, exact.Model(c, sheet.lands, "disc", np.inf, order, False), rings)
            return dz + exact.Model(c, sheet.lands, "disc", np.inf, order).z - exact.points_only(c, sheet.lands), inside
        return correction(laplacian(sheet), sheet.points, sheet.pins, exact.Model(c, sheet.lands, "disc", np.inf, order, kind != "c2"), rings)
    return post


VARIANTS = [
    ("a  v0.4.0 rule", {}, None),
    ("a+c7 dipole term", {"dipole": True}, None),
    ("b2 n=8 ring + rule", {"ring": (8, 2.0, 0)}, None),
    ("b2 n=8 2 rings + rule", {"ring": (8, 2.0, 1)}, None),
    ("c2 joint, points", {"rule": "none"}, rule("c2")),
    ("c3 joint, discs", {"rule": "none"}, rule("c3")),
    ("c4 c2 + polarisation", {"rule": "none"}, rule("c4")),
]

for ratio in ratios:
    p = ratio * A
    grid = (np.arange(N) - (N - 1) / 2) * p
    c = CENTRE + np.array([(x, y) for y in grid for x in grid])
    lands = np.full(len(c), A)
    t = time.perf_counter()
    ref, res = exact.solve(c[:, 0] + 1j * c[:, 1], lands, "disc", R, 16)
    pts = exact.points_only(c[:, 0] + 1j * c[:, 1], lands, "disc", R)
    mid = (N * N) // 2
    measure = {"alone": lambda z: z[mid, mid], "loop": lambda z: loop(z, mid, mid + 1), "common": common,
               "worst": None}
    refs = {k: f(ref) for k, f in measure.items() if f}
    print(f"array {N}x{N} p/a={ratio}: reference alone {refs['alone']:.4f} loop {refs['loop']:.4f} common {refs['common']:.4f} sq "
          f"(rim residual {res:.0e}, {time.perf_counter()-t:.1f} s); point sources without polarisation: "
          f"alone {1e3*(pts[mid,mid]-refs['alone']):+.1f} loop {1e3*(loop(pts,mid,mid+1)-refs['loop']):+.1f} common {1e3*(common(pts)-refs['common']):+.1f} "
          f"worst {1e3*abs(loops(pts)-loops(ref)).max():.1f}")
    print(f"    {'variant':22s} {'measure':7s} {'h=20a':>7s} {'10a':>7s} {'5a':>7s} {'2a':>7s} | {'adaptive':>12s} {'fine':>12s} | +vert/land time(20a) vertices adaptive/fine")
    base = None
    for label, kw, post in VARIANTS:
        cells = {k: [] for k in measure}
        verts = []
        for h in (20, 10, 5, 2):
            t = time.perf_counter()
            s = Sheet(disc(R), h * A, c, lands, **kw)
            z, _ = s.impedance(arc(R))
            if post:
                z = z + post(s)[0]
            if h == 20:
                t20 = time.perf_counter() - t
            verts.append(s.vertices)
            for k in measure:
                value = abs(loops(z) - loops(ref)).max() if k == "worst" else measure[k](z) - refs[k]
                cells[k].append(f"{1e3*value:+7.1f}")
        base = base or verts
        ada = {k: [] for k in measure}
        size = []
        for tol, passes in ((0.02, 4), (0.005, 8)):
            for step, s, z, change, done in refine_run(disc(R), 20 * A, c, lands, arc(R), tol, passes, post=post, **kw):
                pass
            for k in measure:
                value = abs(loops(z) - loops(ref)).max() if k == "worst" else measure[k](z) - refs[k]
                ada[k].append(f"{1e3*value:+7.1f}({step}{'' if done else '!'})")
            size.append(s.vertices)
        for k in measure:
            print(f"    {label:22s} {k:7s} {' '.join(cells[k])} | {ada[k][0]:>12s} {ada[k][1]:>12s} | {(verts[0]-base[0])/len(c):+5.1f}  {1e3*t20:6.1f} ms  {size[0]}/{size[1]}")
        sys.stdout.flush()
