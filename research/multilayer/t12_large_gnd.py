"""Case (i) with a GND sheet larger than the power sheet: the normal situation on a board.

The power sheet and the ports are those of case (i); the GND sheet is the same rectangle scaled about its
centre (area ratio 1, 2.25, 4, 9).  In the 2.5D model GND copper that faces nothing is inert, so the exact
solution is that of case (i) (out/t02_case_i.npz, ref_0.0001) for every ratio.

pair_planes gives a sheet one gap for its whole area: gap = sheet area / sum(overlap area / distance), so
the GND sheet gets gap = ratio * d and mesh.planar gives it mu0 * ratio * d / 2 per square.  t08 showed
that the deviation of v0.4.0 in case (i) is Z_G times a fixed number of squares, so it should grow with
the ratio.  This runs the untouched v0.4.0 copy (variant/).

python t12_large_gnd.py  ->  out/t12_large_gnd.txt, out/pkg_ig.npz
"""
import numpy as np

import cases
from run_pkg import run
from t05_summary import BANDS, errors
from t08_modal_term import MU, z_gnd

if __name__ == "__main__":
    out = open("out/t12_large_gnd.txt", "w")

    def say(*a):
        print(*a)
        print(*a, file=out, flush=True)

    d = np.load("out/t02_case_i.npz")
    hz, ref = d["hz"], d["ref_0.0001"]
    w = 2 * np.pi * hz
    band = (hz > 6e6) & (hz < 3e8)
    cap = 8.8541878128e-12 * 4.0 * cases.W * cases.HH / 1e-4
    say("percent against the exact solution: " + " | ".join(f"{lo:.0e}-{hi:.0e}" for lo, hi in BANDS) + " (Zii med/P90, Zij med/P90)")
    save = {"hz": hz}
    for scale in (1.0, 1.5, 2.0, 3.0):
        grow = (scale - 1) / 2
        box = (-grow * cases.W, -grow * cases.HH, (1 + grow) * cases.W, (1 + grow) * cases.HH)
        b = cases.two()
        b["sheets"] = [("P", 0, [cases.FULL], []), ("G", 1, [box], [])]
        r, t = run(f"ig_{scale:g}", b, hz, "adaptive")
        save[f"adaptive_{scale:g}"] = r.z
        cells = []
        for bnd in BANDS:
            e = errors(r.z, ref, hz, bnd)
            cells.append(f"{e[0]:7.2f}/{e[1]:7.1f} {e[2]:6.2f}/{e[3]:6.1f}")
        say(f"GND area / power area = {scale * scale:4.2f}: " + " | ".join(cells) + f"   {t:.1f} s")
        x = (r.z - ref)[band] / z_gnd(hz, 1e-4)[band, None, None]
        k = abs(hz - 1e8).argmin()
        ind = lambda zz: 1e12 * (zz[k, 0, 0].imag + 1 / (w[k] * cap)) / w[k]  # noqa: E731, B023
        say(
            f"      (Z - Z_exact) / (Zss + j w mu0 d / 2), 6-300 MHz median: 11 {np.median(x[:, 0, 0].real):.3f}, 22 {np.median(x[:, 1, 1].real):.3f}, 12 {np.median(x[:, 0, 1].real):.3f} squares;"
            f" L11 at {hz[k] / 1e6:.0f} MHz: exact {ind(ref):.1f} pH, v0.4.0 {ind(r.z):.1f} pH"
        )
        say("      " + " ".join(s for s in r.details if "GND" in s)[:160])
    np.savez("out/pkg_ig.npz", **save)
    say(f"for scale: mu0 d / 2 = {MU * 1e-4 / 2 * 1e12:.1f} pH per square at d = 0.1 mm")
