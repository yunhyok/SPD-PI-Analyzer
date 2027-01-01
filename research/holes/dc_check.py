"""What does the program's DC loop resistance of a solid two-plane board consist of? Independent P1 reference."""
import numpy as np, shapely as sh, hb
from math import pi
from cell2d import mesh_polygon, stiffness, dirichlet_energy, ngon

def squares(box, a_xy, b_xy, land, h=0.25, n=48):
    poly = sh.box(*box)
    discs = [ngon(x, y, land, n) for x, y in (a_xy, b_xy)]
    cut = poly.difference(sh.union_all(discs))
    def sizing(xy):
        d = np.minimum(np.hypot(*(xy - a_xy).T), np.hypot(*(xy - b_xy).T)) - land
        return np.minimum(h, 2 * pi * land / n + 0.2 * np.maximum(d, 0))
    pts, tri = mesh_polygon(cut, h, sizing=sizing, passes=30)
    k, area = stiffness(pts, tri)
    da = np.hypot(*(pts - a_xy).T) < land * 1.02
    db = np.hypot(*(pts - b_xy).T) < land * 1.02
    g = dirichlet_energy(k, np.where(da, 1.0, 0.0), da | db)[0]
    return 1 / g, len(pts)

text, _ = hb.band(short=True, holes=False)
path = hb.write("solid_short", text)
hz = np.array([1.0e3, 1.0e4])
for mesh in ("uniform", "adaptive", "fine"):
    r = hb.run(path, hz, mesh)
    print(f"program {mesh:9s}: R(1 kHz) = {r.z[0,0,0].real*1e3:.4f} mOhm, cells {hb.cells(r)}")
rs = 1 / (18e-6 * 5.8e7) * 1e3
sp, n1 = squares((1, 1, 39, 19), np.array((6.0, 10.0)), np.array((34.0, 10.0)), 0.1)
sg, n2 = squares((0, 0, 40, 20), np.array((6.8, 10.0)), np.array((34.8, 10.0)), 0.1)
via_p = 126.5e-6 / (5.8e7 * pi * 1e-8) * 1e3
via_g = 244.5e-6 / (5.8e7 * pi * 1e-8) * 1e3
print(f"sheet {rs:.4f} mOhm/sq; power plane {sp:.4f} sq ({n1} vertices), GND plane {sg:.4f} sq ({n2}); vias 2 x {via_p:.4f} + 2 x {via_g:.4f} mOhm; capacitor 0.001")
fixed = 2 * via_p + 2 * via_g + 0.001
print(f"  P + G         : {fixed + rs * (sp + sg):.4f} mOhm")
print(f"  2 P + G       : {fixed + rs * (2 * sp + sg):.4f} mOhm")
print(f"  2 P           : {fixed + rs * (2 * sp):.4f} mOhm")
