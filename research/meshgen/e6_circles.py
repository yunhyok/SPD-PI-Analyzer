"""E6: resolved circular antipads are polygons. Inscribed 16-gon (v0.4.0) against an equal-area 16-gon,
and against 32- and 64-gons, on the 'holes' board (30 antipads r 0.25 mm, pitch 0.8 mm, all resolved).
Shorted loop across the hole lattice: R at 1 kHz, L at 1 MHz and 100 MHz. Same generator, same scales."""

from math import pi, sin

import numpy as np
import shapely as sh
from scipy.spatial import cKDTree

import lib
import pi_analyzer.mesh as M
from e2_pipeline import HZ_S, shorted
from pi_analyzer.layout import _shape, record

ORIGINAL = M.perforate


def perforate_with(quad_segs, equal_area):
    n = 4 * quad_segs
    grow = np.sqrt(pi / (n / 2 * sin(2 * pi / n))) if equal_area else 1.0

    def perforate(sheet, terminals, data):  # copy of apertures.perforate with the circle changed
        small = sheet.apertures
        if not len(small):
            return sheet.shape, small, 0
        radius = np.sqrt(small[:, 2] / pi)
        if len(terminals):
            dist = cKDTree(terminals).query(small[:, :2])[0]
            priority = dist / np.maximum(radius, 1e-12)
        else:
            priority = 1 / np.maximum(radius, 1e-12)
        limit = min(len(small), max(32, min(400, 8 * len(terminals))))
        order = np.argsort(priority, kind="stable")
        chosen = order[:limit]
        voids = []
        for i in chosen:
            line = record(data, int(small[i, 3]))
            if line[:6].lower() == "circle":
                hole = sh.Point(*small[i, :2]).buffer(radius[i] * grow, quad_segs=quad_segs)
            else:
                hole = _shape(line).simplify(radius[i] * 0.03)
            voids.append(hole)
        cut = sheet.shape.difference(sh.union_all(voids))
        return cut, small[order[limit:]], len(chosen)

    return perforate


def main():
    text = shorted("holes")
    # Self-check: the copy with the shipped settings reproduces the shipped function.
    M.perforate = perforate_with(4, False)
    a, _ = lib.analyze(text, HZ_S, lib.make(), passes=0, name="e6_holes")
    M.perforate = ORIGINAL
    b, _ = lib.analyze(text, HZ_S, lib.make(), passes=0, name="e6_holes")
    assert np.array_equal(a.z, b.z), "the copy of perforate differs from the shipped one"
    print("copy of perforate reproduces the shipped result: True")
    rows = {}
    for label, segs, equal in (("16-gon inscribed (v0.4.0)", 4, False), ("16-gon equal area", 4, True), ("32-gon inscribed", 8, False),
                               ("32-gon equal area", 8, True), ("64-gon inscribed", 16, False), ("64-gon equal area", 16, True)):
        n = 4 * segs
        grow = np.sqrt(pi / (n / 2 * sin(2 * pi / n))) if equal else 1.0
        area = n / 2 * sin(2 * pi / n) * grow**2 / pi
        for scale in (1.0, 0.9, 0.5, 0.45, 0.25):
            M.perforate = perforate_with(segs, equal)
            log = []
            try:
                res, seconds = lib.analyze(text, HZ_S, lib.make(scale=scale, log=log), passes=0, name="e6_holes")
            finally:
                M.perforate = ORIGINAL
            v = res.z[:, 0, 0]
            vp = max(len(c["points"]) for c in log)
            rows[label, scale] = (v[0].real, v[1].imag / (2 * pi * HZ_S[1]), v[2].imag / (2 * pi * HZ_S[2]), vp, seconds, area)
            print(f"{label:26s} polygon/circle area {area:.4f} scale {scale:4.2f} V {vp:6d} R {v[0].real * 1e3:.5f} mOhm "
                  f"L1M {v[1].imag / (2 * pi * HZ_S[1]) * 1e12:.3f} pH L100M {v[2].imag / (2 * pi * HZ_S[2]) * 1e12:.3f} pH  {seconds:.2f} s", flush=True)
    ref = np.mean([rows["64-gon equal area", s][:3] for s in (0.5, 0.45, 0.25)], axis=0)
    print("\nmean over the scales 0.5, 0.45, 0.25 against the 64-gon of equal area (same model, finer polygon):")
    for label in dict.fromkeys(k[0] for k in rows):
        m = np.mean([rows[label, s][:3] for s in (0.5, 0.45, 0.25)], axis=0)
        print(f"  {label:26s} R {100 * (m[0] / ref[0] - 1):+.3f} %  L1M {100 * (m[1] / ref[1] - 1):+.3f} %  L100M {100 * (m[2] / ref[2] - 1):+.3f} %")
    f = pi * 0.25**2 / 0.8**2
    print(f"\nhole fraction f = {f:.3f}; first-order estimate for a lattice, sigma_eff/sigma = (1-f)/(1+f):"
          f" an area deficit of 2.55 % of the holes changes the sheet resistance of the lattice by {100 * (-2 * 0.0255 * f / (1 - f * f)):+.2f} %")


if __name__ == "__main__":
    main()
