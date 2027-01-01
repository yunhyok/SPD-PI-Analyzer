"""v0.4.0 with the impedance of the GND sheets scaled by 1e-6 (r and ell in mesh.planar): a test of the statement
that for a power sheet over ONE GND sheet the GND sheet operator is counted twice (it is already in the rail
operator), and that between two GND sheets it stands in for the odd (GND-GND cavity) mode.

Expected from the derivation: exact for (i) and for the larger GND sheets of t12 with any number of standing
waves; too little inductance in the sandwiches (the odd mode is shorted); no cure for (iii) (homogenised gap).
The same switch was tried by track ref25d on its own boards (ref25d/variant_gnd0, out/compare_b.md, compare_c.md).

VARIANT=variant_g0 python t14_gnd_zero.py  ->  out/t14_gnd_zero.txt, out/varg0.npz
"""
import os

import numpy as np

import cases
from run_pkg import run
from t05_summary import BANDS, errors

if __name__ == "__main__":
    assert os.environ.get("VARIANT") == "variant_g0", "run with VARIANT=variant_g0"
    out = open("out/t14_gnd_zero.txt", "w")

    def say(*a):
        print(*a)
        print(*a, file=out, flush=True)

    def row(label, z, ref, hz):
        cells = []
        for bnd in BANDS:
            e = errors(z, ref, hz, bnd)
            cells.append(f"{e[0]:7.2f}/{e[1]:7.1f} {e[2]:6.2f}/{e[3]:6.1f}")
        say(f"{label:34s} " + " | ".join(cells))

    say("percent against the exact solution: " + " | ".join(f"{lo:.0e}-{hi:.0e}" for lo, hi in BANDS) + " (Zii med/P90, Zij med/P90)")
    d = np.load("out/t02_case_i.npz")
    hz, ref = d["hz"], d["ref_0.0001"]
    old = np.load("out/pkg_ig.npz")
    save = {}
    for scale in (1.0, 3.0):
        grow = (scale - 1) / 2
        box = (-grow * cases.W, -grow * cases.HH, (1 + grow) * cases.W, (1 + grow) * cases.HH)
        b = cases.two()
        b["sheets"] = [("P", 0, [cases.FULL], []), ("G", 1, [box], [])]
        r, _ = run(f"g0_ig_{scale:g}", b, hz, "adaptive")
        save[f"ig_{scale:g}"] = r.z
        row(f"(i) GND/power area {scale * scale:4.2f}: v0.4.0", old[f"adaptive_{scale:g}"], ref, hz)
        row(f"(i) GND/power area {scale * scale:4.2f}: GND Z = 0", r.z, ref, hz)
    w = None
    for name in ("ii0", "ii4", "ii12", "iinear", "iia", "iib", "v12", "vt", "iii", "iiih", "iiib", "vi", "iv"):
        ref = np.load(f"out/ref_{name}.npz")
        pkg = np.load(f"out/pkg_{name}.npz")["adaptive"]
        try:
            r, _ = run(f"g0_{name}", cases.TODO[name](), ref["hz"], "adaptive")
        except Exception as exc:  # a floating GND sheet may leave the GND network without a solution
            say(f"{name}: GND Z = 0 failed: {type(exc).__name__}: {exc}")
            continue
        row(f"{name}: v0.4.0", pkg, ref["z"], ref["hz"])
        row(f"{name}: GND Z = 0", r.z, ref["z"], ref["hz"])
        save[name] = r.z
        hz = ref["hz"]
        k = abs(hz - 1e8).argmin()
        w = 2 * np.pi * hz[k]
        k0 = 0
        c = lambda zz: -1 / (2 * np.pi * hz[k0] * zz[k0, 0, 0].imag)  # noqa: E731, B023
        ind = lambda zz: 1e12 * (zz[k, 0, 0].imag + 1 / (w * c(zz))) / w  # noqa: E731, B023
        say(f"    L11 at {hz[k] / 1e6:.0f} MHz (Im Z + 1/(w C), C from 100 kHz): exact {ind(ref['z']):.1f} pH, v0.4.0 {ind(pkg):.1f} pH, GND Z = 0 {ind(r.z):.1f} pH")
    np.savez("out/varg0.npz", **save)
