"""How far rounding moved the fourteen references in research/lift/ref (exact25d.py, one solve, no refinement).

    python check_old.py REFDIR      -> out/check_old.txt
Columns (100 kHz, 300 kHz, 1 MHz, 10 MHz, 1 GHz): largest |dZij| / sqrt(|Zii Zjj|), and the closed loop (port 2 on 1 mohm), in percent.
"""
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402

import sys as _s, os as _o; _s.path += [_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../..", k) for k in ("multilayer", "ref25d")]  # cases, boards, exact25d, mlplane
import cases  # noqa: E402
from exact2 import Model  # noqa: E402
from run_mlplane import loop  # noqa: E402

with open("out/check_old.txt", "w") as out:
    for file in sorted(os.listdir(sys.argv[1])):
        name = file[4:-4]
        d = np.load(f"{sys.argv[1]}/{file}")
        pick = [abs(d["hz"] - f).argmin() for f in (1e5, 3e5, 1e6, 1e7, 1e9)]
        r = Model(cases.TODO[name](), cases.H).solve(d["hz"][pick])
        z = d["z"][pick]
        size = np.sqrt(abs(np.einsum("fii->fi", r)))
        scaled = (100 * abs(z - r) / (size[:, :, None] * size[:, None, :])).max(axis=(1, 2))
        text = f"{name:7s} matrix " + " ".join(f"{e:9.2e}" for e in scaled) + "  loop " + " ".join(f"{e:9.2e}" for e in 100 * abs(loop(z) - loop(r)) / abs(loop(r)))
        text += "  |dZ12| / |Z12| " + " ".join(f"{e:9.2e}" for e in 100 * abs(z - r)[:, 0, 1] / abs(r[:, 0, 1]))
        print(text, flush=True)
        print(text, file=out, flush=True)
