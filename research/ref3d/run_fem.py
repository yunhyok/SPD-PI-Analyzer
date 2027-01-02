"""3-D FEM reference of a board of boards.py.

usage: run_fem.py board tag [key=value ...]
  mesh sizes (mm): plane rim via port air grading curv     solver: order margin stretch tol checks fmin fmax
  board: width (port strip width of the via-fed boards), kappa (S/m: conductivity loss instead of tand)
writes out/fem_<board>_<tag>.npz (f_ghz, z, info, args) and prints one summary line.
"""
import json, sys, time
import numpy as np
from boards import ALL, F_GHZ
from fem3d import solve

DEFAULT = {"order": 2, "margin": 12.0, "stretch": 5.0, "tol": 3e-3, "checks": 2, "fmin": 0.0, "fmax": 12.0,
           "plane": 1.5, "rim": 0.5, "via": 0.1, "port": 0.15, "air": 5.0, "grading": 0.8, "curv": 0.5}
MESH = ("plane", "rim", "via", "port", "air", "grading", "curv")

if __name__ == "__main__":
    name, tag = sys.argv[1], sys.argv[2]
    given = {k: float(v) for k, v in (s.split("=") for s in sys.argv[3:])}
    a = DEFAULT | given
    board = ALL[name](width=a["width"]) if "width" in a else ALL[name]()
    if "kappa" in a:
        board["kappa"], board["tand"] = a["kappa"], 0.0
    f = F_GHZ[(F_GHZ <= a["fmax"] + 1e-9) & (F_GHZ >= a["fmin"] - 1e-9)]
    t0 = time.time()
    z, info = solve(board, f, order=int(a["order"]), stretch=a["stretch"], margin=a["margin"], tol=a["tol"], checks=int(a["checks"]),
                    h={k: a[k] for k in MESH})
    np.savez(f"out/fem_{name}_{tag}.npz", f_ghz=f, z=z, info=json.dumps(info), args=json.dumps(a))
    w = 2 * np.pi * f[0] * 1e9
    print(f"DONE {name} {tag} {given}: tets {info['tets']} dofs {info['dofs']} snapshots {len(info['snapshots'])} s/solve {info['seconds_per_solve']} "
          f"rss {info['peak_rss_gb']} GB total {time.time() - t0:.0f} s check {info['sweep_check_max_rel']:.1e} C(50MHz) {-1 / (w * z[0, 0, 0].imag) * 1e12:.4f} pF", flush=True)
