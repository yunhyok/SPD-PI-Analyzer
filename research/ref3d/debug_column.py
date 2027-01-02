"""Why is the column port wrong?  Closed 6 x 4 mm plate pair, gap port against column port (tiny runs)."""
import sys
import numpy as np
from boards import cavity
from fem3d import solve

f = np.array([0.05, 1.0])
expect = 1 / (2j * np.pi * f * 1e9 * 8.8541878128e-12 * 4 * 24e-6 / 1e-4)
print("expected 1/(jwC):", np.round(expect, 3))
variants = sys.argv[1:] or ["gap", "column", "column_straight"]
for name in variants:
    b = cavity(True, (2.0, 1.5, 0.08, 0.08), (6.0, 4.0))
    kw = {}
    if name.startswith("column"):
        b["ports"] = [{"kind": "column", "x": 2.0, "y": 1.5, "r": 0.04, "from": "P", "to": "G"}]
    if name == "column_nostretch":
        kw["stretch"] = 1.0
    z, info = solve(b, f, order=2, h={"plane": 1.0, "port": 0.04, "rim": 1.0}, tol=1e-6, checks=0, threads=1, verbose=False, **kw)
    print(name, "dofs", info["dofs"], "Z:", np.round(z[:, 0, 0], 3), "ratio to expected:", np.round((z[:, 0, 0] / expect).real, 4))
