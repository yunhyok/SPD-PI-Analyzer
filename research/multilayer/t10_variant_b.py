"""Contact form of the prototype tree with the GND sheet inductance changed (variant_b, a copy of main/waves/exact2).

variant_b/pi_analyzer differs from the prototype in two switches (diff -r shows 4 lines):
  mesh.GND_HALF      0.5 -> a GND sheet carries mu0 * gap / 2 (as shipped);  0.0 -> mu0 * gap
  geometry.GND_VIA_L True -> a GND via has its lumped inductance (as shipped); False -> resistance only
t09 predicts from the lattice alone that the contact form with mu0 * gap and resistive ties is exact in the
symmetric sandwich but for the capacitance between the two GND sheets.  This runs it in the package code.

python t10_variant_b.py [case ..]  ->  out/t10_variant_b.txt, out/varb_<case>.npz
"""
from __future__ import annotations

import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "variant_b"))
sys.path.insert(0, HERE)

import numpy as np  # noqa: E402

import boards  # noqa: E402
import cases  # noqa: E402
from pi_analyzer import adapt, geometry, mesh  # noqa: E402
from pi_analyzer.api import analyze  # noqa: E402
from t05_summary import BANDS, errors  # noqa: E402

VARIANTS = {
    "as prototyped (mu d/2, via L)": (0.5, True),
    "mu d/2, ties resistive": (0.5, False),
    "mu d, via L": (0.0, True),
    "mu d, ties resistive": (0.0, False),
}


def run(name, board, hz, half, via_l, passes=3):
    path = os.path.join(HERE, "boards", f"varb_{name}.spd")
    with open(path, "w", encoding="ascii") as f:
        f.write(boards.spd(board))
    adapt.MODES["fixed"] = (0.0, passes)
    mesh.EXACT, mesh.IMAGES, mesh.GND_HALF, geometry.GND_VIA_L = True, {}, half, via_l
    return analyze(path, hz, backend="cpu", workers=1, mesh="fixed")


if __name__ == "__main__":
    names = sys.argv[1:] or ["i", "v12", "ii4", "ii12", "iinear", "vt"]
    out = open(os.path.join(HERE, "out", "t10_variant_b.txt"), "a")

    def say(*a):
        print(*a)
        print(*a, file=out, flush=True)

    say("percent against the exact 2.5D solution; columns as in t05: " + " | ".join(f"{lo:.0e}-{hi:.0e}" for lo, hi in BANDS) + " (Zii med/P90, Zij med/P90)")
    for name in names:
        b = cases.TODO[name]()
        if name == "i":
            d = np.load(os.path.join(HERE, "out", "t02_case_i.npz"))
            hz, ref = d["hz"], d["ref_0.0001"]
        else:
            d = np.load(os.path.join(HERE, "out", f"ref_{name}.npz"))
            hz, ref = d["hz"], d["z"]
        old = np.load(os.path.join(HERE, "out", f"proto_{name}.npz"))["contact"]
        save = {"hz": hz}
        for label, (half, via_l) in VARIANTS.items():
            t = time.time()
            z = run(name, b, hz, half, via_l).z
            save[label] = z
            cells = []
            for band in BANDS:
                e = errors(z, ref, hz, band)
                cells.append(f"{e[0]:7.2f}/{e[1]:7.1f} {e[2]:6.2f}/{e[3]:6.1f}")
            say(f"{name:7s} {label:30s} " + " | ".join(cells) + f"   {time.time() - t:.1f} s")
            if half == 0.5 and via_l:
                say(f"        (same as out/proto_{name}.npz: largest |dZ| / |Z| = {abs(z - old).max() / abs(old).max():.1e})")
        np.savez(os.path.join(HERE, "out", f"varb_{name}.npz"), **save)
