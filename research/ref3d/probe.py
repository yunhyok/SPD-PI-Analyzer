"""Mesh size and direct-solve time of a board: probe.py board margin inverse [key=value mesh sizes]"""
import sys, time
import numpy as np
from boards import ALL
from fem3d import solve

name, margin, inverse = sys.argv[1], float(sys.argv[2]), sys.argv[3]
h = {k: float(v) for k, v in (a.split("=") for a in sys.argv[4:])}
order = int(h.pop("order", 2))
b = ALL[name]()
t0 = time.time()
z, info = solve(b, np.array([0.05, 5.0, 10.0]), order=order, margin=margin, h=h, inverse=inverse, checks=0)
print(name, "margin", margin, inverse, "tets", info["tets"], "dofs", info["dofs"], "s/solve", info["seconds_per_solve"], "rss", info["peak_rss_gb"], "total", round(time.time() - t0, 1))
print("Z11:", z[:, 0, 0])
