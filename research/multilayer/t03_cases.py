"""Cases (ii), (iii), (v): v0.4.0 and the contact-form prototype against the exact 2.5D reference.

python t03_cases.py name [name ..]  ->  out/t03_<name>.txt, out/ref_<name>.npz, out/pkg_<name>.npz
Run `python run_proto.py name` first to include the prototype.
"""
import os
import sys
import time

import numpy as np

import cases
from exact25d import Model
from run_pkg import run

BANDS = [(1e5, 1e7), (1e7, 1e8), (1e8, 1e9), (1e9, 3e9)]

if __name__ == "__main__":
    hz = np.geomspace(1e5, 3e9, int(os.environ.get("POINTS", 121)))
    for name in sys.argv[1:]:
        b = cases.TODO[name]()
        out = open(f"out/t03_{name}.txt", "w")

        def say(*a):
            print(*a)
            print(*a, file=out, flush=True)

        if os.path.exists(f"out/ref_{name}.npz"):
            ref = np.load(f"out/ref_{name}.npz")["z"]
        else:
            t = time.time()
            m = Model(b, cases.H)
            ref = m.solve(hz)
            say(f"{name}: reference {m.free.sum()} unknowns, {time.time() - t:.0f} s")
            np.savez(f"out/ref_{name}.npz", hz=hz, z=ref)
        rows = {}
        for mesh in ("uniform", "adaptive", "fine"):
            r, t = run(f"c_{name}", b, hz, mesh)
            rows[f"v0.4.0 {mesh}"] = r.z
            if mesh == "adaptive":
                say("   ", [d for d in r.details if "삼각형" in d or "적응형" in d])
                say("   ", [w for w in r.warnings if "GND" not in w and "2.5D" not in w and "주파수 설정" not in w])
        np.savez(f"out/pkg_{name}.npz", hz=hz, **{k.split()[-1]: v for k, v in rows.items()})
        if os.path.exists(f"out/proto_{name}.npz"):
            p = np.load(f"out/proto_{name}.npz")
            rows["prototype tree, modal rule"] = p["rule"]
            rows["prototype tree, contact form"] = p["contact"]
        for label, z in rows.items():
            say(f"{name}: {label:30s} {cases.stats(z, ref)}")
            for lo, hi in BANDS:
                say(f"      {lo:.0e}-{hi:.0e} Hz {'':14s} {cases.stats(z, ref, hz, (lo, hi))}")
        for f in (3e7, 3e8):
            k = abs(hz - f).argmin()
            say(f"   Z11 at {hz[k]:.3e} Hz: reference {ref[k, 0, 0]:.5f}" + "".join(f" | {label.split(',')[-1].strip()} {z[k, 0, 0]:.5f}" for label, z in rows.items() if "uniform" not in label and "fine" not in label))
