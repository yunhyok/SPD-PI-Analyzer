"""Cost at scale: N x N lands (radius a = 100 um, pitch 6.5 a) on one sheet, mesh pitch 20 a and 5 a.
  mesh     triangulate + ties + matrix without a contact rule (harness.Sheet rule="none")
  wells    extra time of the v0.4.0 rule (rule="wells" minus rule="none")
  dipoles  closed-form polarisation matrix of all lands (t80.dipole_matrix: one dense 2N x 2N solve)
  c4       joint patch of point sources + analytic polarisation by multipoles of order 8 (cluster.correction + exact.Model)
Times are single runs on a shared machine (one thread): read them as orders of magnitude.
"""
import sys
import time

import numpy as np

import exact
from cluster import correction
from harness import Sheet, disc, laplacian
from t80_dipole_formula import dipole_matrix

A, R = 100e-6, 20e-3
CENTRE = np.array((2.6e-3, -1.4e-3))
print(f"{'lands':>6s} {'h/a':>4s} {'vertices':>8s} {'mesh s':>8s} {'wells s':>8s} {'ms/land':>8s} {'dipoles s':>9s} {'c4 s':>8s}")
for n in [int(x) for x in sys.argv[1:]] or [5, 10, 20, 32]:
    grid = (np.arange(n) - (n - 1) / 2) * 6.5 * A
    c = CENTRE + np.array([(x, y) for y in grid for x in grid])
    lands = np.full(len(c), A)
    t = time.perf_counter()
    dipole_matrix(c, lands)
    t_dip = time.perf_counter() - t
    for h in (20, 5):
        t = time.perf_counter()
        s0 = Sheet(disc(R), h * A, c, lands, rule="none")
        t_none = time.perf_counter() - t
        t = time.perf_counter()
        s1 = Sheet(disc(R), h * A, c, lands)
        t_wells = time.perf_counter() - t - t_none
        t_c4 = float("nan")
        if len(c) <= 100:
            z = c @ (1, 1j)
            t = time.perf_counter()
            correction(laplacian(s0), s0.points, s0.pins, exact.Model(z, lands, "disc", np.inf, 8, False), 3)
            exact.Model(z, lands, "disc", np.inf, 8).z
            t_c4 = time.perf_counter() - t
        print(f"{len(c):6d} {h:4d} {s1.vertices:8d} {t_none:8.3f} {t_wells:8.3f} {1e3*t_wells/len(c):8.2f} {t_dip:9.3f} {t_c4:8.2f}")
        sys.stdout.flush()
