"""E5: what one hole in one plane of a pair does in 3-D (isolated hole, axisymmetric P1, own code).

(rho, z) half plane, lengths in mm. Bottom plane z = 0 solid; perforated plate g < z < g + t for rho > r;
space above up to a lid (a solid plane, or far away) at z = g + t + g2; optional via barrel rho < a from the
bottom plane to the lid.

magnetic (high-frequency limit, B.n = 0 on all copper): H = -grad(psi(rho, z) cos(phi)),
    energy W = pi * int (psi_rho^2 + psi_z^2 + psi^2 / rho^2) rho drho dz,
    psi = -rho at rho = R below the plate (unit field in the pair) and eta * rho above it (eta = 0: no net
    current in the space above; eta = 1 with g2 = g: the plate feeds two equal pairs).
    L / L0 = W / W0, W0 = pi R^2 (g + eta^2 g2). With the circular-cell relation L/L0 = (1 + s c)/(1 - s c),
    c = r^2 / R^2:  s = 1 is the cut-out hole of the 2-D model ("no pair under the hole").
electric: u = 1 on the plate, 0 on the bottom plane, the barrel and (if it is a plane) the lid.
    m = capacitance missing because of the hole, in units of eps pi r^2 / g (geometric rule: m = 1).

usage: python axi.py            (self-check and tables, out/e5_axi.txt)
"""

import sys
from math import log1p, pi

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import splu

from cell2d import mesh_polygon

Q = ((0.445948490915965, 0.223381589678011), (0.091576213509771, 0.109951743655322))   # Dunavant, degree 4


def mesh(r, g, t, g2, a, big, level):
    top = g + t + g2
    poly = sh.Polygon([(a, 0), (big, 0), (big, g), (r, g), (r, g + t), (big, g + t), (big, top), (a, top)])
    fine = min(g, r, t * 2, (r - a) if a else r) / (12 * level)
    coarse = min(g / 5, r / 5) / level

    def sizing(xy):
        d = np.minimum(np.hypot(xy[:, 0] - r, xy[:, 1] - g), np.hypot(xy[:, 0] - r, xy[:, 1] - g - t))
        far = np.where(xy[:, 1] > g + t, np.maximum(coarse, 0.12 * (xy[:, 1] - g - t) + coarse), coarse)
        return np.minimum(far, fine + 0.18 * d)

    return mesh_polygon(poly, coarse * 4, sizing=sizing, passes=40)


def forms(p, tri, mode):
    c = p[tri]
    b = np.roll(c[:, :, 1], -1, 1) - np.roll(c[:, :, 1], 1, 1)
    d = np.roll(c[:, :, 0], 1, 1) - np.roll(c[:, :, 0], -1, 1)
    area = 0.5 * ((c[:, 1, 0] - c[:, 0, 0]) * (c[:, 2, 1] - c[:, 0, 1]) - (c[:, 2, 0] - c[:, 0, 0]) * (c[:, 1, 1] - c[:, 0, 1]))
    rho = c[:, :, 0].mean(axis=1)
    local = (b[:, :, None] * b[:, None, :] + d[:, :, None] * d[:, None, :]) * (rho / (4 * area))[:, None, None]
    if mode:
        for at, weight in Q:
            for k in range(3):
                lam = np.full(3, at)
                lam[k] = 1 - 2 * at
                local += np.outer(lam, lam)[None] * (weight * area / (c[:, :, 0] @ lam))[:, None, None]
    i = np.repeat(tri, 3, axis=1).ravel()
    j = np.tile(tri, (1, 3)).ravel()
    return sparse.csr_matrix((local.ravel(), (i, j)), shape=(len(p), len(p)))


def solve(k, value, fixed):
    x = value.copy()
    free = ~fixed
    x[free] = splu(k[free][:, free].tocsc()).solve(-(k[free][:, fixed] @ value[fixed]))
    return x


def hole(r, g, t=0.002, g2=None, a=0.0, eta=0.0, lid=False, level=1):
    """Returns s (magnetic), L/L0 at the cell's own fraction, m (electric), the program's m, vertices."""
    big = max(4 * r, r + 4 * g)
    g2 = max(4 * r, 4 * g) if g2 is None else g2
    top = g + t + g2
    p, tri = mesh(r, g, t, g2, a, big, level)
    tol = 1e-9
    rho, z = p.T
    wall = abs(rho - big) < tol
    k = forms(p, tri, 1)
    fixed = wall | ((rho < tol) if not a else np.zeros(len(p), bool))
    value = np.where(wall & (z <= g + tol), -rho, np.where(wall, eta * rho, 0.0))
    psi = solve(k, value, fixed)
    ratio = psi @ (k @ psi) / (big**2 * (g + eta**2 * g2) - 0.0)
    c = r * r / big**2
    s = (ratio - 1) / ((ratio + 1) * c)
    k0 = forms(p, tri, 0)
    plate = (rho >= r - tol) & (z >= g - tol) & (z <= g + t + tol) & ((abs(z - g) < tol) | (abs(z - g - t) < tol) | (abs(rho - r) < tol))
    ground = (z < tol) | ((rho < a + tol) if a else np.zeros(len(p), bool)) | ((z > top - tol) if lid else np.zeros(len(p), bool))
    u = solve(k0, plate.astype(float), plate | ground)
    cap = 2 * (u @ (k0 @ u))                                   # C / (pi eps), plate to everything grounded
    solid = big**2 / g + (big**2 / g2 if lid else 0.0)
    missing = (solid - cap) * g / r**2
    inset = lambda gap: gap / pi * log1p(pi * r / gap)
    program = (1 - inset(g) / r) ** 2 + ((1 - inset(g2) / r) ** 2 * g / g2 if lid else 0.0)
    return s, ratio, missing, program, len(p)


def main():
    out = open(__file__.replace("axi.py", "out/e5_axi.txt"), "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")

    # self-check: no hole at all (r tiny is not possible here), so check the solid limit through a plugged mesh:
    p, tri = mesh_polygon(sh.box(0, 0, 1, 0.1), 0.02)
    k = forms(p, tri, 1)
    wall = abs(p[:, 0] - 1) < 1e-9
    psi = solve(k, np.where(wall, -p[:, 0], 0.0), wall | (p[:, 0] < 1e-9))
    check = psi @ (k @ psi) / 0.1
    assert abs(check - 1) < 1e-9, check
    say(f"self-check, solid pair: W/W0 = {check:.12f} (uniform field reproduced exactly)")
    r = 0.25
    say("\nTable 1. Plate of negligible thickness (2 um), nothing above: s against r/g; two mesh levels")
    say("  r/g    s (level 1)  s (level 2)  vertices   small-hole limit 2r/(3 pi g)   m electric (level 2)   program m")
    for x in (0.5, 1, 2, 2.5, 4, 5, 8, 10, 16, 32):
        s1 = hole(r, r / x)[0]
        s2, _, m, prog, n = hole(r, r / x, level=2)
        say(f"  {x:4.1f}   {s1:.4f}       {s2:.4f}       {n:7d}    {2 * x / (3 * pi):.4f}                         {m:.4f}                 {prog:.4f}")
    say("\nTable 2. Plate thickness t, nothing above (level 2): s and m")
    say("  r/g    t = 2 um        t = 18 um       t = 35 um")
    for x in (1, 2.5, 5, 10):
        row = [hole(r, r / x, t=t, level=2) for t in (0.002, 0.018, 0.035)]
        say(f"  {x:4.1f}   " + "   ".join(f"s {q[0]:.3f} m {q[2]:.3f}" for q in row))
    say("\nTable 3. A second plane above at g2 = g, t = 18 um (level 2)")
    say("  r/g    lid, no current above: s, m (program m)      plate feeds both pairs (eta = 1): s per pair")
    for x in (1, 2.5, 5, 10):
        one = hole(r, r / x, t=0.018, g2=r / x, lid=True, level=2)
        two = hole(r, r / x, t=0.018, g2=r / x, lid=True, eta=1.0, level=2)
        say(f"  {x:4.1f}   s {one[0]:.3f}  m {one[2]:.3f} ({one[3]:.3f})                      s {two[0]:.3f}")
    say("\nTable 4. Via barrel of radius a = r/2 through the hole, from the bottom plane to a plane at g2 = g, t = 18 um (level 2)")
    say("  r/g    s (L/L0 relative to the pair without barrel)   m (program m, which ignores the barrel)   no barrel, same lid: s, m")
    for x in (1, 2.5, 5, 10):
        with_barrel = hole(r, r / x, t=0.018, g2=r / x, a=r / 2, lid=True, level=2)
        without = hole(r, r / x, t=0.018, g2=r / x, lid=True, level=2)
        say(f"  {x:4.1f}   s {with_barrel[0]:+.3f}                                        m {with_barrel[2]:+.3f} ({with_barrel[3]:.3f})                          s {without[0]:.3f}  m {without[2]:.3f}")


if __name__ == "__main__":
    main()
