"""Case (i): one power sheet over one GND sheet, ports between plane nodes. v0.4.0 against the exact 2.5D reference.

python t02_case_i.py  ->  out/t02_case_i.txt, out/t02_case_i.npz
"""
import time

import numpy as np

import cases
from exact25d import Model
from run_pkg import run

if __name__ == "__main__":
    out = open("out/t02_case_i.txt", "w")

    def say(*a):
        print(*a)
        print(*a, file=out, flush=True)

    hz = np.geomspace(1e5, 3e9, 121)
    bands = [(1e5, 1e7), (1e7, 1e8), (1e8, 1e9), (1e9, 3e9)]
    save = {"hz": hz}
    for gap in (0.1e-3, 0.05e-3, 0.4e-3):
        b = cases.two(gap)
        t = time.time()
        ref = Model(b, cases.H).solve(hz)
        say(f"gap {gap * 1e3:g} mm: reference {time.time() - t:.0f} s")
        save[f"ref_{gap}"] = ref
        for mesh in ("uniform", "adaptive", "fine"):
            r, t = run(f"i_{gap * 1e6:.0f}", b, hz, mesh)
            save[f"{mesh}_{gap}"] = r.z
            say(f"  {mesh:9s} {t:5.1f} s  {cases.stats(r.z, ref)}")
            for lo, hi in bands:
                say(f"      {lo:.0e}-{hi:.0e} Hz  {cases.stats(r.z, ref, hz, (lo, hi))}")
            if mesh == "adaptive":
                say("     ", [d for d in r.details if "삼각형" in d or "적응형" in d])
        # Signed difference of the loop impedance at 30 MHz, where the plane is a capacitor plus a spreading inductance.
        k = abs(hz - 3e7).argmin()
        say(f"  at {hz[k]:.3e} Hz  Z11 reference {ref[k, 0, 0]:.5f}  adaptive {save[f'adaptive_{gap}'][k, 0, 0]:.5f}")
    np.savez("out/t02_case_i.npz", **save)
