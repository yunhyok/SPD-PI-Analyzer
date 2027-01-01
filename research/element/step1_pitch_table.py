"""Step 1: pitch that mesh.planar / mesh.triangulate use, in wavelengths, and the lumped-mass dispersion there.

size  = min(2 mm, lambda / 36)                       mesh.spacing  (mesh.py:291-293)
pitch = max(10 um, min(size, sqrt(area / 270)))      mesh.planar   (mesh.py:319), a sheet with contacts
h     = max(pitch, sqrt(bbox area / 30000), maxdim / 30000)   mesh.triangulate (mesh.py:28)
Dispersion of the square-grid P1 mesh with lumped mass (measured, out/eig_diagonals.txt): the resonance
of an axis-aligned wave is low by 1.10 * (2 pi h / lambda)^2 / 24 (1.00 with one diagonal direction).
Worst flank error of |Z| near a resonance of quality Q: Q * shift (Lorentzian, derived in the report).
"""
from math import pi, sqrt
MU, EPS = 4e-7 * pi, 8.8541878128e-12
print(__doc__)
print(f"{'plane [mm]':>12} {'er':>4} {'f top':>7} {'lambda':>8} {'lam/36':>7} {'h used':>7} {'lambda/h':>8} {'cap?':>5} {'shift at f top':>14} {'flank err Q=35':>14} {'Q=150':>7}")
for (a, b) in ((30, 20), (60, 40), (100, 100), (165, 104), (200, 150), (250, 180), (300, 200), (420, 300)):
    for er in (4.0, 3.4):
        for f in (1e9, 2e9, 3e9, 5e9, 6e9, 10e9, 20e9):
            if er != 4.0 and f not in (5e9, 10e9, 20e9):
                continue
            lam = 1 / (f * sqrt(MU * EPS * er))
            size = min(2e-3, lam / 36)
            area = a * b * 1e-6
            pitch = max(10e-6, min(size, sqrt(area / 270)))
            h = max(pitch, sqrt(area / 30000), max(a, b) * 1e-3 / 30000)
            capped = area > 30000 * size**2
            shift = 1.10 * (2 * pi * h / lam) ** 2 / 24
            print(f"{a:>5}x{b:<6} {er:>4} {f / 1e9:>5.0f}G {lam * 1e3:>7.2f}m {size * 1e3:>6.3f}m {h * 1e3:>6.3f}m {lam / h:>8.1f} {'yes' if capped else 'no':>5} {-100 * shift:>13.3f}% {100 * 35 * shift:>13.1f}% {100 * 150 * shift:>6.1f}%")
