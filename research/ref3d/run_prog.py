"""SPD PI Analyzer on a board of boards.py.

usage: run_prog.py board mode [sigma=1e12] [extend=0]     mode: uniform | adaptive | fine
  sigma   copper conductivity in S/m (1e12 stands for the perfect conductor of the 3-D model)
  extend  mm by which every copper box of a power layer (net V) is grown on all four sides before the run:
          an experiment on the missing edge fringing field, the program itself is not changed
Runs the unmodified package of the repository; writes out/prog_<board>_<mode>[_s<sigma>][_x<extend>].npz.
"""
import json, sys, time
from pathlib import Path
import numpy as np

import os

# REF3D_PROG: another copy of the package (experiments on a scratch copy); REF3D_TAG: suffix of the output name
sys.path.insert(0, os.environ.get("REF3D_PROG", "/home/user/SPD-PI-Analyzer"))
from pi_analyzer.api import analyze  # noqa: E402
from boards import ALL, F_GHZ  # noqa: E402
from spd import to_spd  # noqa: E402

name, mode = sys.argv[1], sys.argv[2]
sigma = float(sys.argv[3]) if len(sys.argv) > 3 else 1e12
extend = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
here = Path(__file__).parent
board = ALL[name]()
tag = ("" if sigma == 1e12 else f"_s{sigma:g}") + (f"_x{extend:g}" if extend else "") + os.environ.get("REF3D_TAG", "")
if extend:
    for layer in board["layers"]:
        if layer["net"] == "V":
            assert all(spec[0] == "box" for spec in layer["copper"])
            layer["copper"] = [["box", x - extend, y - extend, w + 2 * extend, h + 2 * extend] for _, x, y, w, h in layer["copper"]]
path = here / "out" / f"{name}{tag}.spd"
path.write_text(to_spd(board, sigma), encoding="ascii")
t0 = time.time()
r = analyze(path, F_GHZ * 1e9, backend="cpu", workers=1, mesh=mode)
np.savez(here / "out" / f"prog_{name}_{mode}{tag}.npz", f_ghz=F_GHZ, z=r.z, details=json.dumps(list(r.details), ensure_ascii=False), warnings=json.dumps(list(r.warnings), ensure_ascii=False), seconds=time.time() - t0)
print(name, mode, "sigma", sigma, "extend", extend, "seconds", round(time.time() - t0, 1), "z shape", r.z.shape)
for line in r.details:
    print("  detail:", line)
for line in r.warnings:
    print("  warning:", line)
