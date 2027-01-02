"""Electrostatic unit cell: how much capacitance does a round hole in one plate of a plate pair remove?

One cell of a square array of holes (pitch p, radius r) in the lower plate of a pair at distance h filled with er;
below the holed plate is air of depth `depth`.  Side walls: symmetry (natural boundary).  Scalar potential, H1 elements.
Result eta = (C without hole - C with hole) / (er eps0 pi r^2 / h): 1 means "the hole removes its whole area"
(what a 2.5-D program does when it meshes the hole), smaller means the rim still collects field.

usage: hole_static.py [r=0.25] [pitch=0.8] [h=0.1] [er=4] [depth=2]      (mm)
"""
import sys
import numpy as np
import ngsolve as ng
from netgen.occ import Axis, Box, Circle, Face, Glue, OCCGeometry, Pnt, Wire, Z

EPS0 = 8.8541878128e-12


def capacitance(r, pitch, h, er, depth, rim, order, hole=True):
    diel = Box(Pnt(0, 0, 0), Pnt(pitch, pitch, h))
    air = Box(Pnt(0, 0, -depth), Pnt(pitch, pitch, 0))
    diel.mat("diel")
    air.mat("air")
    parts = [diel, air]
    if hole:
        disc = Face(Wire(Circle(Pnt(pitch / 2, pitch / 2, 0), Z, r)))
        parts.append(disc)
    shape = Glue(parts)
    for face in shape.faces:
        c = face.center
        if abs(c.z - h) < 1e-9:
            face.name = "p"
        elif abs(c.z) < 1e-9:
            disc_like = hole and abs(face.mass - np.pi * r * r) < 0.02 * np.pi * r * r
            face.name = "hole" if disc_like else "g"
            if disc_like:
                for edge in face.edges:
                    edge.maxh = rim
    mesh = ng.Mesh(OCCGeometry(shape).GenerateMesh(maxh=pitch / 4, grading=0.25))
    mesh.Curve(3)
    names = set(mesh.GetBoundaries())
    assert {"p", "g"} <= names and (not hole or "hole" in names), names
    area_g = ng.Integrate(ng.CF(1), mesh, ng.BND, definedon=mesh.Boundaries("g"))
    fes = ng.H1(mesh, order=order, dirichlet="p|g")
    u, v = fes.TnT()
    eps = mesh.MaterialCF({"diel": er, "air": 1.0})
    a = ng.BilinearForm(eps * ng.grad(u) * ng.grad(v) * ng.dx).Assemble()
    gf = ng.GridFunction(fes)
    gf.Set(ng.CF(1), definedon=mesh.Boundaries("p"))
    res = -(a.mat * gf.vec)
    gf.vec.data += a.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky") * res
    energy = ng.Integrate(eps * ng.grad(gf) * ng.grad(gf), mesh)  # = C / eps0 for 1 V, in mm
    return EPS0 * 1e-3 * energy, fes.ndof, area_g


if __name__ == "__main__":
    a = {"r": 0.25, "pitch": 0.8, "h": 0.1, "er": 4.0, "depth": 2.0}
    a.update({k: float(v) for k, v in (s.split("=") for s in sys.argv[1:])})
    r, pitch, h, er, depth = (a[k] for k in ("r", "pitch", "h", "er", "depth"))
    ideal = EPS0 * 1e-3 * er * pitch * pitch / h
    c0, n0, _ = capacitance(r, pitch, h, er, depth, 0.05, 2, hole=False)
    print(f"cell {pitch} x {pitch} mm, h {h}, er {er}, hole r {r}, air below {depth} mm")
    print(f"no hole: C {c0 * 1e15:.4f} fF  (er eps0 A / h = {ideal * 1e15:.4f} fF, ratio {c0 / ideal:.6f})")
    full = EPS0 * 1e-3 * er * np.pi * r * r / h
    for order, rim in ((2, 0.05), (2, 0.02), (3, 0.02), (3, 0.01), (4, 0.01)):  # (4, 0.005) needs more than 10 GB: do not add it
        c1, n, area = capacitance(r, pitch, h, er, depth, rim, order)
        eta = (ideal - c1) / full
        inset = r * (1 - np.sqrt(eta))
        print(f"order {order} rim {rim:5.3f} mm: unknowns {n:7d}  plate area {area:.5f} (exact {pitch * pitch - np.pi * r * r:.5f})  C {c1 * 1e15:.4f} fF  eta {eta:.4f}  equivalent inset {inset:.4f} mm = {inset / h:.3f} h")
    inset = h / np.pi * np.log1p(np.pi * r / h)
    print(f"program formula (apertures.electric_fill): inset {inset:.4f} mm -> eta {(1 - inset / r) ** 2:.4f}")
