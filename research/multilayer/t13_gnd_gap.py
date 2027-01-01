"""Candidate F: the gap of a GND sheet averaged over the copper that faces another sheet, not over the whole sheet.

variant_f/pi_analyzer differs from v0.4.0 (variant/) in geometry.pair_planes only (diff shows 7 lines).
Boards: case (i) with a larger GND sheet (t12), and the other cases as a regression (must not change where a GND
sheet is faced everywhere).

VARIANT=variant_f python t13_gnd_gap.py  ->  out/t13_gnd_gap.txt, out/varf.npz   (reads out/pkg_*.npz, out/ref_*.npz, out/t02_case_i.npz, out/pkg_ig.npz)
"""
import os

import numpy as np

import cases
from run_pkg import run
from t05_summary import BANDS, errors

if __name__ == "__main__":
    assert os.environ.get("VARIANT") == "variant_f", "run with VARIANT=variant_f"
    out = open("out/t13_gnd_gap.txt", "w")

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
    for scale in (1.0, 1.5, 2.0, 3.0):
        grow = (scale - 1) / 2
        box = (-grow * cases.W, -grow * cases.HH, (1 + grow) * cases.W, (1 + grow) * cases.HH)
        b = cases.two()
        b["sheets"] = [("P", 0, [cases.FULL], []), ("G", 1, [box], [])]
        r, _ = run(f"f_ig_{scale:g}", b, hz, "adaptive")
        save[f"ig_{scale:g}"] = r.z
        row(f"GND/power area {scale * scale:4.2f}: v0.4.0", old[f"adaptive_{scale:g}"], ref, hz)
        row(f"GND/power area {scale * scale:4.2f}: candidate F", r.z, ref, hz)
    for name in ("ii12", "iia", "iib", "v12", "vt", "iii", "iiib", "vi", "iv"):
        ref = np.load(f"out/ref_{name}.npz")
        pkg = np.load(f"out/pkg_{name}.npz")["adaptive"]
        r, _ = run(f"f_{name}", cases.TODO[name](), ref["hz"], "adaptive")
        save[name] = r.z
        change = abs(r.z - pkg).max() / abs(pkg).max()
        row(f"{name}: v0.4.0", pkg, ref["z"], ref["hz"])
        row(f"{name}: candidate F", r.z, ref["z"], ref["hz"])
        say(f"    largest |Z_F - Z_v0.4.0| / largest |Z_v0.4.0| = {change:.1e}")
    np.savez("out/varf.npz", **save)
