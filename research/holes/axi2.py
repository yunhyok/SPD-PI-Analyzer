"""E5b: isolated hole, axisymmetric P1 (functions of axi.py): high-frequency loss and stack variants.

Adds to axi.py the surface loss of the high-frequency current pattern,
    P = Rs * integral |H_tangential|^2 dS over all copper = Rs * pi * integral (psi_s^2 + psi^2 / rho^2) rho ds,
relative to the solid pair. kappa = (P - P0) / (2 pi r^2) is the extra loss in units of what the two faces
under the hole's own area dissipate in a solid pair. The cut-out hole of the 2-D sheet model has kappa = 2
(resistance factor (1 + c) / (1 - c) on both faces), the area rule kappa = 1, and the shipped rule
(area rule times the crowding factor 2 - f) about 2. Needs a plate of finite thickness: at a knife edge the
loss integral diverges.

usage: python axi2.py     (out/e5b_axi2.txt)
"""

from math import pi

import numpy as np
from scipy import sparse

from axi import forms, mesh, solve
from cell2d import rim_edges

GAUSS = ((0.5 - 0.5 / 3**0.5, 0.5), (0.5 + 0.5 / 3**0.5, 0.5))


def hole(r, g, t, g2=None, eta=0.0, lid=False, a=0.0, level=2):
    """s (magnetic), kappa (loss), vertices. Geometry as axi.hole."""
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
    ratio = psi @ (k @ psi) / (big**2 * (g + eta**2 * g2))
    c = r * r / big**2
    s = (ratio - 1) / ((ratio + 1) * c)
    # Loss over the copper faces of the boundary.
    edges = rim_edges(p, tri)
    mid = p[edges].mean(axis=1)
    copper = (mid[:, 1] < tol) | ((mid[:, 0] > r - tol) & (mid[:, 1] > g - tol) & (mid[:, 1] < g + t + tol))
    if lid:
        copper |= mid[:, 1] > top - tol
    if a:
        copper |= mid[:, 0] < a + tol
    copper &= abs(mid[:, 0] - big) > tol
    e = edges[copper]
    d = p[e[:, 1]] - p[e[:, 0]]
    length = np.linalg.norm(d, axis=1)
    slope = (psi[e[:, 1]] - psi[e[:, 0]]) / length
    loss = 0.0
    for at, weight in GAUSS:
        rr = p[e[:, 0], 0] + at * d[:, 0]
        pp = psi[e[:, 0]] + at * (psi[e[:, 1]] - psi[e[:, 0]])
        loss += float((weight * length * (slope**2 + (pp / rr) ** 2) * rr).sum())
    solid = 2 * big**2 * (1 + eta**2)                               # two faces below; two above when driven
    kappa = (loss - solid) / (2 * r * r)
    return s, kappa, len(p)


def main():
    out = open(__file__.replace("axi2.py", "out/e5b_axi2.txt"), "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")
        out.flush()

    # Self-check of the loss integral on a solid pair: P / P0 = 1.
    from cell2d import mesh_polygon
    import shapely as sh
    p, tri = mesh_polygon(sh.box(0, 0, 1, 0.1), 0.02)
    k = forms(p, tri, 1)
    wall = abs(p[:, 0] - 1) < 1e-9
    psi = solve(k, np.where(wall, -p[:, 0], 0.0), wall | (p[:, 0] < 1e-9))
    e = rim_edges(p, tri)
    mid = p[e].mean(axis=1)
    e = e[(mid[:, 1] < 1e-9) | (mid[:, 1] > 0.1 - 1e-9)]
    d = p[e[:, 1]] - p[e[:, 0]]
    length = np.linalg.norm(d, axis=1)
    slope = (psi[e[:, 1]] - psi[e[:, 0]]) / length
    total = sum(float((w * length * (slope**2 + ((psi[e[:, 0]] + at * (psi[e[:, 1]] - psi[e[:, 0]])) / (p[e[:, 0], 0] + at * d[:, 0])) ** 2)
                       * (p[e[:, 0], 0] + at * d[:, 0])).sum()) for at, w in GAUSS)
    assert abs(total / 2 - 1) < 1e-9, total
    say(f"self-check, solid pair: loss / (2 pi R^2 Rs) = {total / 2:.12f}")
    r = 0.25
    say("\nTable 1. Nothing above the plate: s and kappa against r/g and the plate thickness (mesh levels 2 and 3)")
    say("  r/g    t um   s (2)    s (3)    kappa (2)  kappa (3)   vertices (3)   | s = x/(x+A): A")
    for x in (1, 2.5, 5, 10):
        for t in (0.018, 0.035):
            s2, k2, _ = hole(r, r / x, t)
            s3, k3, n = hole(r, r / x, t, level=3)
            say(f"  {x:4.1f}   {t * 1e3:3.0f}    {s2:.4f}   {s3:.4f}   {k2:.3f}      {k3:.3f}       {n:7d}        | {x * (1 - s3) / s3:.2f}")
    say("\nTable 2. A solid plane above at g2 (t = 18 um, level 2). passive: eta = 0; driven: eta = g/g2.")
    say("  r/g   g2/g | passive: s   kappa   2-D limit of s: g2/(g+g2) | driven: s   kappa (4 faces; cut-out 2-D: 2 (1 + eta^2))")
    for x in (1, 2.5, 5, 10):
        for ratio in (1.0, 3.0):
            g = r / x
            s0, k0, _ = hole(r, g, 0.018, g2=ratio * g, lid=True)
            s1, k1, _ = hole(r, g, 0.018, g2=ratio * g, lid=True, eta=1 / ratio)
            say(f"  {x:4.1f}  {ratio:3.0f}   |          {s0:.3f}  {k0:.3f}   {ratio / (1 + ratio):.3f}                     |         {s1:.3f}  {k1:.3f}  ({2 * (1 + 1 / ratio**2):.2f})")
    say("\nTable 3. Via barrel of radius a through the hole, bottom plane to the plane above at g2 = g (t = 18 um, passive, level 2)")
    say("  r/g   a/r  | s       kappa")
    for x in (1, 2.5, 5, 10):
        for frac in (0.3, 0.5):
            s0, k0, _ = hole(r, r / x, 0.018, g2=r / x, lid=True, a=frac * r)
            say(f"  {x:4.1f}  {frac:.1f}  | {s0:+.3f}  {k0:+.3f}")


if __name__ == "__main__":
    main()
