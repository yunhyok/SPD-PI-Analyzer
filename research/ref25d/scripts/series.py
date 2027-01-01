"""python series.py [CASE...]: the analytic series for the cases whose exact 2.5D answer is a stack of
rectangles of one outline (all but f), saved as out/series_CASE.npz with the ports in the order of cases.py.

a, b, c: one plane pair (cavity.zcavity).  Copper that faces nothing carries no current in the 2.5D
         model, so (b) is the 40 x 30 mm power sheet and (c) the 40 x 50 mm overlap.
d, e, g: three sheets of one outline (cavity.zstack), every port of the case, those of the vias too.
"""
import sys, time
import numpy as np
import cases
sys.path.insert(0, cases.ROOT)
from cavity import zcavity, zstack

PAIR = {"a": cases.FULL, "b": (10, 10, 40, 30), "c": (0, 0, 40, 50)}
for name in sys.argv[1:] or "abcdeg":
    began = time.perf_counter()
    case = cases.CASES[name]
    blocks = np.array_split(cases.F, 6)  # keeps the arrays of the single sum under 0.3 GB
    if name in PAIR:
        x0, y0, w, h = PAIR[name]
        ports = [((x - x0) * 1e-3, (y - y0) * 1e-3, cases.RADIUS) for _, x, y, _, _ in case["ports"]]
        z = [zcavity(f, w * 1e-3, h * 1e-3, cases.D, cases.ER, cases.TAND, ports, (cases.T,) * 2, (cases.SIGMA,) * 2) for f in blocks]
    else:
        assert all(add == [cases.FULL] and not cut for _, add, cut in case["layers"])
        count = len(case["layers"])
        ports = [(x * 1e-3, y * 1e-3, cases.RADIUS, plus, minus) for _, x, y, plus, minus in case["ports"]]
        z = [zstack(f, 0.08, 0.05, [(cases.T, cases.SIGMA)] * count, [(cases.D, cases.ER, cases.TAND)] * (count - 1), ports) for f in blocks]
    z = np.concatenate(z)
    np.savez(f"{cases.ROOT}/out/series_{name}.npz", f=cases.F, z=z, seconds=time.perf_counter() - began)
    print(f"series {name}: {z.shape}, {time.perf_counter() - began:.0f} s", flush=True)
