"""Mesh and unknown count of a board without solving: count.py board margin order [key=value ...]"""
import sys
import ngsolve as ng
from boards import ALL
from fem3d import build

name, margin, order = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
h = {k: float(v) for k, v in (a.split("=") for a in sys.argv[4:])}
stretch = h.pop("stretch", 5.0)
mesh, info, _ = build(ALL[name](), stretch, h, margin, verbose=False)
mats = sorted(set(mesh.GetMaterials()))
fes = ng.HCurl(mesh, order=order, complex=True, dirichlet="pec", definedon=mesh.Materials("|".join(m for m in mats if m != "metal")))
per = {m: sum(1 for el in mesh.Elements(ng.VOL) if el.mat == m) for m in mats}
print(name, "margin", margin, "order", order, h, "stretch", stretch, "-> tets", mesh.ne, "free dofs", sum(fes.FreeDofs()), "mesh s", info["mesh_seconds"], per)
