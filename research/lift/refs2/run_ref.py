"""The exact references of the boards of cases2.py, in the format of research/lift/ref (arrays hz and z).

    python run_ref.py [NAME ..]      -> ref/ref_NAME.npz, 61 logarithmic points, 100 kHz to 3 GHz; skips what exists
"""
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402

import sys as _s, os as _o; _s.path += [_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../..", k) for k in ("multilayer", "ref25d")]  # cases, boards, exact25d, mlplane
from cases import H  # noqa: E402
from cases2 import TODO2  # noqa: E402
from exact2 import Model  # noqa: E402

for name in sys.argv[1:] or TODO2:
    path = f"ref/ref_{name}.npz"
    if os.path.exists(path):
        continue
    t, hz = time.time(), np.geomspace(1e5, 3e9, 61)
    m = Model(TODO2[name](), H)
    z = m.solve(hz)
    np.savez(path, hz=hz, z=z)
    print(f"{name}: {m.free.sum()} unknowns, {time.time() - t:.0f} s, asymmetry {abs(z - z.transpose(0, 2, 1)).max():.1e} ohm", flush=True)
