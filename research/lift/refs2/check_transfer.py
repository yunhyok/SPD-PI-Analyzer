"""Transfer impedance between two nets, 100 kHz to 100 MHz, where run_mlplane.py and exact2.py differ most.

mlplane.py with the GND vias inside the matrix loses it to rounding (their 1e3 S against w C = 1e-4 S). Here the vias
are ports of the bare sheets, closed afterwards on the same resistance.

    python check_transfer.py [NAME ..]      -> out/check_transfer.txt
"""
import sys

sys.dont_write_bytecode = True
import numpy as np

import sys as _s, os as _o; _s.path += [_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../..", k) for k in ("multilayer", "ref25d")]  # cases, boards, exact25d, mlplane
import cases
from boards2 import sheet_at
from cases2 import TODO2
from mlplane import connect
from run_mlplane import convert

hz = np.array([1e5, 1e6, 1e7, 1e8])
out = open("out/check_transfer.txt", "w")
for name in sys.argv[1:] or ("split", "core", "seven"):
    b = TODO2[name]()
    bare = convert(dict(b, ties=()))
    loads = []
    for x, y, la, lb, radius in b["ties"]:
        loads.append((len(bare.ports), convert(dict(b, ties=[(x, y, la, lb, radius)])).branches[0][2](0.0)))
        bare.port("T", x, y, cases.LAND, sheet_at(b, x, y, la), sheet_at(b, x, y, lb))
    n = len(b["ports"])
    z = connect(bare.solve(hz, 0.3e-3, 16, mass="mixed"), range(n), loads=loads)
    with np.load(f"out/x_{name}.npz") as d:
        pick = [abs(d["hz"] - f).argmin() for f in hz]
        r = d["z"][pick]
    inside = np.load(f"out/ml_{name}.npz")["z"][pick]
    for k, f in enumerate(hz):
        for i in range(n):
            for j in range(i + 1, n):
                for to in (sys.stdout, out):
                    print(f"{name} {f:.0e} Hz Z{i + 1}{j + 1} uohm: exact2 {1e6 * r[k, i, j]:.4f} | mlplane, vias as closed ports {1e6 * z[k, i, j]:.4f}, {100 * abs(z[k, i, j] / r[k, i, j] - 1):.2f} % | vias in the matrix {1e6 * inside[k, i, j]:.3f} {1e6 * inside[k, j, i]:.3f}", file=to, flush=True)
