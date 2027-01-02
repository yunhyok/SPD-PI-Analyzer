"""Convergence of the resolved-land reference of t60 on one board: scales given on the command line."""
import sys
import time

import numpy as np

import harness  # noqa: F401  (base/ first on sys.path)
import vb
import vh

HZ = np.array([1e5, 2e8])
name = sys.argv[1]
path = vh.write(name, vb.ALL[name]()[0])
run = vh.Runner()
for scale in map(float, sys.argv[2:]):
    t = time.perf_counter()
    r = run.run(path, HZ, None, scale, (1.0, 0), rings=True)
    z = np.einsum("fii->fi", r.z)
    print(f"{name} ref scale {scale}: R mOhm {np.round(z[0].real*1e3, 4)} L pH {np.round(z[1].imag/(2*np.pi*HZ[1])*1e12, 2)} cells {vh.cells(r)} {time.perf_counter()-t:.0f} s", flush=True)
