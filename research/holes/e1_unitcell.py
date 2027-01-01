"""E1: effective sheet conductance of hole arrays, exact (two-sided P1 bounds) against the rules.

  area rule      (1 - phi)                  what apertures.local_fill + mesh.planar apply to the stiffness
  Maxwell Garnett (1 - phi) / (1 + phi)      two-dimensional Clausius-Mossotti / Hashin-Shtrikman upper bound
  Rayleigh        1 - 2 phi / (1 + phi - c phi^m), (c, m) = (0.305827, 4) square, (0.075422, 6) hexagonal
                  (coefficients as quoted from Perrins, McKenzie, McPhedran 1979; checked here numerically)

usage: python e1_unitcell.py lattice | random
"""

import sys
from math import pi, sqrt

import numpy as np
from scipy.spatial import cKDTree

from cell2d import bounds

S3 = sqrt(3.0)


def row(label, phi, lo, up, n, extra=""):
    mid = 0.5 * (lo + up)
    area, mg = 1 - phi, (1 - phi) / (1 + phi)
    print(f"{label:34s} phi {phi:.4f} | exact {lo:.5f}..{up:.5f} | area rule {area:.4f} ({100 * (area / mid - 1):+6.1f}% G, "
          f"{100 * (mid / area - 1):+6.1f}% R) | Maxwell Garnett {mg:.4f} ({100 * (mg / mid - 1):+6.2f}% G, "
          f"{100 * (mid / mg - 1):+6.2f}% R) {extra}| {n} vertices", flush=True)


def lattices():
    print("# regular lattices, quarter cells with mirror conditions; error of a rule = rule / exact - 1")
    for phi in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7):
        r = sqrt(phi / pi)
        lo, up, n = bounds(0.5, 0.5, [(0, 0, r)], 0.006, n=256)
        ray = 1 - 2 * phi / (1 + phi - 0.305827 * phi**4)
        row("square", phi, lo, up, n, f"| Rayleigh {ray:.5f} ({100 * (ray / (0.5 * (lo + up)) - 1):+.3f}%) ")
    for phi in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8):
        r = sqrt(phi * S3 / (2 * pi))
        ray = 1 - 2 * phi / (1 + phi - 0.075422 * phi**6)
        lo, up, n = bounds(0.5, S3 / 2, [(0, 0, r), (0.5, S3 / 2, r)], 0.006, n=256)
        row("hexagonal, current along a row", phi, lo, up, n, f"| Rayleigh {ray:.5f} ({100 * (ray / (0.5 * (lo + up)) - 1):+.3f}%) ")
        lo, up, n = bounds(S3 / 2, 0.5, [(0, 0, r), (S3 / 2, 0.5, r)], 0.006, n=256)
        row("hexagonal, current across rows", phi, lo, up, n, f"| Rayleigh {ray:.5f} ({100 * (ray / (0.5 * (lo + up)) - 1):+.3f}%) ")


def rsa(rng, side, r, count, gap, tries=400000):
    """Random sequential addition of equal discs fully inside the box."""
    pts = []
    margin = r + gap / 2
    cell = 2 * r + gap
    grid = {}
    for _ in range(tries):
        if len(pts) == count:
            break
        p = rng.uniform(margin, side - margin, 2)
        i, j = int(p[0] / cell), int(p[1] / cell)
        ok = True
        for a in (i - 1, i, i + 1):
            for b in (j - 1, j, j + 1):
                for q in grid.get((a, b), ()):
                    if (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 < cell * cell:
                        ok = False
        if ok:
            grid.setdefault((i, j), []).append(p)
            pts.append(p)
    return np.array(pts)


def both(label, side, holes, size, n=32):
    """Conductance along x and along y (transposed sample) of the same pattern."""
    holes = np.asarray(holes, float)
    # A hole on an edge of the box is cut by the mirror line, so only its part inside counts.
    from cell2d import domain
    phi = 1 - domain(side, side, holes, n).area / side**2
    out = []
    for flip in (False, True):
        h = holes[:, [1, 0, 2]] if flip else holes
        lo, up, nv = bounds(side, side, h, size, n=n)
        out.append((lo, up))
    (lx, ux), (ly, uy) = out
    row(label + " x", phi, lx, ux, nv, f"| {len(holes)} holes ")
    row(label + " y", phi, ly, uy, nv, f"| {len(holes)} holes ")
    return phi, 0.25 * (lx + ux + ly + uy)


def randoms(group):
    print("# random and clustered patterns in a mirror-periodic square sample; unit = lattice pitch or mean spacing")
    rng = np.random.default_rng(20270101 + group)
    summary = []
    # 1. Random sequential addition, equal radii.
    side = 14.0
    for phi in (0.05, 0.1, 0.2, 0.3, 0.4) if group == 1 else ():
        for seed in range(2):
            r = 0.3
            count = int(round(phi * side**2 / (pi * r * r)))
            pts = rsa(rng, side, r, count, 0.12 * r)
            holes = np.column_stack((pts, np.full(len(pts), r)))
            summary.append(("rsa", *both(f"random (RSA) #{seed}", side, holes, r / 6)))
    # 2. Square lattice with random vacancies (BGA field with missing antipads), r / pitch = 0.3568 -> phi_lattice 0.4.
    m = 12
    for r, keep in ((0.3568, 0.75), (0.3568, 0.5), (0.3568, 0.25), (0.2523, 0.5)) if group == 2 else ():
        for seed in range(2):
            sites = [(i, j) for i in range(m + 1) for j in range(m + 1) if rng.random() < keep]
            holes = np.array([(i, j, r) for i, j in sites], float)
            summary.append(("vacancy", *both(f"lattice r/p {r:.2f}, {int(keep * 100)}% kept #{seed}", float(m), holes, r / 6)))
    # 3. Close pairs (two antipads with a web of 0.2 r), random orientation.
    for phi in (0.1, 0.2, 0.3) if group == 3 else ():
        r = 0.3
        pair = 2.2 * r
        count = int(round(phi * side**2 / (2 * pi * r * r)))
        big = rsa(rng, side, r + pair / 2, count, 0.15 * r)
        ang = rng.uniform(0, pi, len(big))
        d = 0.5 * pair * np.column_stack((np.cos(ang), np.sin(ang)))
        pts = np.vstack((big + d, big - d))
        holes = np.column_stack((pts, np.full(len(pts), r)))
        summary.append(("pairs", *both("close pairs, web 0.2 r", side, holes, r / 6)))
    # 4. Blocks: 3 x 3 groups of a dense lattice (phi 0.4 inside) in a chessboard with solid copper.
    for r in (0.3568, 0.2523) if group == 3 else ():
        holes = [(i, j, r) for i in range(m + 1) for j in range(m + 1) if ((i // 3) + (j // 3)) % 2 == 0]
        summary.append(("blocks", *both(f"chessboard of 3x3 blocks r/p {r:.2f}", float(m), np.array(holes, float), r / 6)))
    # 5. Rows: every third row of a dense lattice (anisotropic on purpose).
    for r in (0.3568, 0.45) if group == 3 else ():
        holes = [(i, j, r) for i in range(m + 1) for j in range(0, m + 1, 3)]
        summary.append(("rows", *both(f"rows along x, pitch 1 x 3, r/p {r:.2f}", float(m), np.array(holes, float), r / 6)))
    print("# summary: mean of x and y against the rules (isotropic part)")
    for kind, phi, g in summary:
        print(f"  {kind:8s} phi {phi:.4f} exact {g:.4f} area {1 - phi:.4f} ({100 * ((1 - phi) / g - 1):+6.1f}%)  "
              f"MG {(1 - phi) / (1 + phi):.4f} ({100 * ((1 - phi) / (1 + phi) / g - 1):+6.2f}%)")


if __name__ == "__main__":
    lattices() if sys.argv[1] == "lattice" else randoms(int(sys.argv[2]))
