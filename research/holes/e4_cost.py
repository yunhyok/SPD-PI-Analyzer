"""E4: what an explicitly meshed hole costs. Square lattice, one cell, current along x.

Area-preserving regular n-gons (vertex or edge midpoint on the x axis) on Triangle meshes of falling size.
Columns: triangles per hole, then the P1 conductance of the program's kind (primal, conforming: an upper bound
for the polygon) against the exact value for round holes (lattice formula of Perrins et al. as coded in
refs/thermoelectric/effective_medium.py, checked against the two-sided bounds of E1), and the two-sided
bounds on a fine mesh of the same polygon, which separate the error of the shape from the error of the mesh.
usage: python e4_cost.py      (out/e4_cost.txt)
"""

from math import pi

import numpy as np

import cell2d


def exact(phi):
    far = 0.305827 * phi**4 / (1 - 1.402958 * phi**8) + 0.013362 * phi**8
    return 1 - 2 * phi / (1 + phi - far)


def main():
    out = open(__file__.replace("e4_cost.py", "out/e4_cost.txt"), "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")
        out.flush()

    p = 1.0
    for phi in (0.196, 0.349):
        r = np.sqrt(phi / pi) * p
        g0 = exact(phi)
        say(f"\nphi = {phi} (r / pitch = {r:.3f}); exact conductance for round holes {g0:.5f}; area rule {100 * ((1 - phi) / g0 - 1):+.1f} %, "
            f"Maxwell Garnett {100 * ((1 - phi) / (1 + phi) / g0 - 1):+.2f} %")
        say("  n-gon  phase    shape alone: bounds on a fine mesh, error of G   | mesh size / pitch: triangles per hole, error of the P1 conductance (G) in %")
        for n, phases in ((6, (0.0, pi / 6)), (8, (0.0, pi / 8)), (12, (0.0,)), (16, (0.0,)), (32, (0.0,))):
            for phase in phases:
                hole = [(p / 2, p / 2, r)]
                lo, up, nv = cell2d.bounds(p, p, hole, p / 80, n=n, phase=phase)
                row = f"  {n:3d}    {'vertex' if phase == 0 else 'edge  '}   {lo:.5f} .. {up:.5f}  {100 * (0.5 * (lo + up) / g0 - 1):+6.2f} %          |"
                for size in (2.0, 0.5, 0.25, 0.125, 0.0625):
                    poly = cell2d.domain(p, p, hole, n, phase)
                    points, faces = cell2d.mesh_polygon(poly, size * p)
                    k, _ = cell2d.stiffness(points, faces)
                    x = points[:, 0]
                    fixed = (x < 1e-9) | (x > p - 1e-9)
                    g = cell2d.dirichlet_energy(k, np.where(x > p - 1e-9, 1.0, 0.0), fixed)[0]
                    row += f"  {size:g}: {len(faces):5d} {100 * (g / g0 - 1):+6.2f}"
                say(row)
    say("\nProjection to 150,000 holes (triangles per hole from the board runs of E2, out/e2_band.txt):")
    for label, per in (("hexagon, uniform mesh", 7.3), ("hexagon, adaptive", 41), ("16-gon + rings, uniform (shipped shape)", 100),
                       ("16-gon + rings, adaptive", 281), ("16-gon + rings, fine (reference)", 380)):
        say(f"  {label:42s} {per:6.1f} triangles per hole -> {per * 150000 / 1e6:5.1f} million triangles")


if __name__ == "__main__":
    main()
