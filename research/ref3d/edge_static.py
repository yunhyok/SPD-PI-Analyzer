"""Electrostatic cross-section: fringing capacitance of the edge of a plate over a wider ground plate (2-D, adaptive).

Half cross-section (symmetry at the plate centre): plate of width w at height h, ground plate and dielectric reach
`over` beyond the plate edge, air around; optionally a second dielectric layer of thickness `cover` above the plate
(the Top-P layer of the via-fed boards).  Potential 1 on the plate, 0 on the ground, no flux through the far boundary
(a two-conductor capacitance).  Prints the excess over the parallel-plate value as a length ("how far the plate would
have to be extended") and the estimate for the 14 x 8 mm plate of the test boards.

usage: edge_static.py [h=0.1] [er=4] [over=1] [cover=0]      (mm)
"""
import sys
import numpy as np
import ngsolve as ng
from netgen.occ import Glue, OCCGeometry, Rectangle, WorkPlane

EPS0 = 8.8541878128e-12


def excess(w, h, er, over, cover, far=60.0, order=3, rounds=22):
    wp = WorkPlane()
    half = w / 2
    under_out = wp.MoveTo(-over, 0).Rectangle(over, h).Face()
    under_in = wp.MoveTo(0, 0).Rectangle(half, h).Face()
    parts = [under_out, under_in]
    under_out.faces.name = under_in.faces.name = "diel"
    if cover:
        top = wp.MoveTo(-over, h).Rectangle(over + half, cover).Face()
        top.faces.name = "diel"
        parts.append(top)
    air = wp.MoveTo(-far, -far).Rectangle(far + half, 2 * far).Face()
    air.faces.name = "air"
    shape = Glue(parts + [air - sum(parts[1:], parts[0])])
    for edge in shape.edges:
        c = edge.center
        if abs(c.y) < 1e-9 and -over - 1e-9 < c.x < half + 1e-9:
            edge.name = "g"
        elif abs(c.y - h) < 1e-9 and 0 < c.x < half:
            edge.name = "p"
        else:
            edge.name = "other"
    mesh = ng.Mesh(OCCGeometry(shape, dim=2).GenerateMesh(maxh=far / 4, grading=0.3))
    assert {"p", "g"} <= set(mesh.GetBoundaries()), mesh.GetBoundaries()
    fes = ng.H1(mesh, order=order, dirichlet="p|g")
    gf = ng.GridFunction(fes)
    flux_space = ng.HDiv(mesh, order=order - 1)
    gflux = ng.GridFunction(flux_space)
    eps = mesh.MaterialCF({"diel": er, "air": 1.0})
    rows = []
    for _ in range(rounds):
        fes.Update()
        gf.Update()
        u, v = fes.TnT()
        a = ng.BilinearForm(eps * ng.grad(u) * ng.grad(v) * ng.dx).Assemble()
        gf.vec[:] = 0
        gf.Set(ng.CF(1), definedon=mesh.Boundaries("p"))
        gf.vec.data += a.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky") * (-(a.mat * gf.vec)).Evaluate()
        integral = ng.Integrate(eps * ng.grad(gf) * ng.grad(gf), mesh)  # C' / eps0 of the half section
        rows.append((fes.ndof, (integral - er * half / h) * h / er))
        print(f"    w {w} unknowns {fes.ndof} extension {rows[-1][1]:.5f} mm", flush=True)
        if fes.ndof > 120000:  # enough: the extension has settled to four digits long before
            break
        flux_space.Update()
        gflux.Update()
        flux = eps * ng.grad(gf)
        gflux.Set(flux)
        err = ng.Integrate(1 / eps * (flux - gflux) * (flux - gflux), mesh, ng.VOL, element_wise=True)
        top = max(err)
        for el in mesh.Elements():
            mesh.SetRefinementFlag(el, err[el.nr] > 0.25 * top)
        mesh.Refine()
    return rows


if __name__ == "__main__":
    a = {"h": 0.1, "er": 4.0, "over": 1.0, "cover": 0.0}
    a.update({k: float(v) for k, v in (s.split("=") for s in sys.argv[1:])})
    h, er, over, cover = (a[k] for k in ("h", "er", "over", "cover"))
    print(f"h {h} mm, er {er}, ground and dielectric {over} mm beyond the plate edge, cover layer {cover} mm")
    ext = {}
    for w in (8.0, 14.0):
        rows = excess(w, h, er, over, cover)
        print(f"plate width {w} mm: edge extension in mm by refinement round (unknowns): " + ", ".join(f"{d:.5f} ({n})" for n, d in rows[-5:]))
        ext[w] = rows[-1][1]
    area, per = 14.0 * 8.0, None
    c_pp = EPS0 * 1e-3 * er * area / h * 1e12
    c = EPS0 * 1e-3 * er * (area + 2 * 14.0 * ext[8.0] + 2 * 8.0 * ext[14.0]) / h * 1e12
    print(f"14 x 8 mm plate: parallel-plate {c_pp:.3f} pF, with the edge extensions {ext[8.0] / h:.3f} h (long edges) and {ext[14.0] / h:.3f} h (short edges): {c:.3f} pF ({100 * (c / c_pp - 1):+.2f} %), corners neglected")
