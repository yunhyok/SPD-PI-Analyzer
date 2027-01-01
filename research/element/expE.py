"""Experiment E: a plane that is large for its top frequency, where triangulate() caps the grid at 30,000 points.

Plate A x B mm, er 4, FR4 loss (tand 0.02, 0.1 mm), three ring ports of radius 0.1 mm, top frequency FTOP.
mesh.spacing asks for lambda/36; the cap gives h = sqrt(A * B / 30000). Standalone P1 solver on the
repository mesh and contact rule (elem.Sheet); reference: analytic ring-port series.

usage: expE.py A_MM B_MM FTOP_GHZ [LOSS]
"""
import os
import sys
import time
from math import sqrt

import numpy as np
import shapely as sh

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
from analytic import EPS, MU, impedance, sheet_admittances  # noqa: E402
from elem import Sheet, stats  # noqa: E402

LOSS = {"fr4": (0.02, 1e-4), "low": (0.002, 2e-4)}


def main(a_mm, b_mm, ftop_ghz, loss="fr4"):
    a, b, ftop, er = float(a_mm) * 1e-3, float(b_mm) * 1e-3, float(ftop_ghz) * 1e9, 4.0
    tand, d = LOSS[loss]
    lam = 1 / (ftop * sqrt(MU * EPS * er))
    size = min(2e-3, lam / 36)
    ports = [(0.217 * a, 0.225 * b, 1e-4), (0.683 * a, 0.675 * b, 1e-4), (0.875 * a, 0.2875 * b, 1e-4)]
    began = time.time()
    sheet = Sheet(sh.box(0, 0, a, b), size, ports)
    edge = np.linalg.norm(sheet.points[sheet.faces] - np.roll(sheet.points[sheet.faces], 1, axis=1), axis=2)
    h = sqrt(a * b / (len(sheet.faces) / 2))
    print(f"== plate {a_mm} x {b_mm} mm, er {er}, loss {loss}, top {ftop_ghz} GHz: lambda {lam * 1e3:.2f} mm, asked pitch lambda/36 = {size * 1e3:.3f} mm, "
          f"mesh {sheet.n} nodes, {len(sheet.faces)} triangles, pitch {h * 1e3:.3f} mm = lambda/{lam / h:.1f}, plate {a / lam:.1f} x {b / lam:.1f} wavelengths "
          f"(mesh {time.time() - began:.0f} s)")
    hz = np.r_[np.linspace(0.5 * ftop, ftop, 61), np.geomspace(0.01 * ftop, 0.5 * ftop, 22)[:-1]]
    top, low = np.arange(61), np.arange(61, len(hz))
    quarter = np.flatnonzero(hz[:61] >= 0.75 * ftop)
    ys, yc = sheet_admittances(hz, 18e-6, 5.8e7, d, er, tand)
    ref = impedance(hz, a, b, ports, ys, yc)
    print("   mass         band                         |Z| error %: self median / P90 / max ; transfer median / P90 / max")
    masses = (("lumped", 1.0), ("5/8 lumped", 0.625), ("50/50", 0.5))
    if os.environ.get("MASSES"):  # e.g. MASSES=0.55 for one more lumped share
        masses = tuple((f"{float(x):g} lumped", float(x)) for x in os.environ["MASSES"].split(","))
    if os.environ.get("PATTERN"):  # e.g. PATTERN=0.4,0.433: the pattern blend of expH.py instead (marked by a negative share)
        masses = tuple((f"pattern {float(x):g}", -float(x)) for x in os.environ["PATTERN"].split(","))
    for name, alpha in masses:
        began = time.time()
        if alpha < 0:
            from expH import pattern_mass

            sheet.mass = lambda _share, m=pattern_mass(sheet.points, sheet.faces, sheet.areas, -alpha)[0]: m
        z = sheet.impedance(ys, yc, abs(alpha))
        for band, idx in (("0.5-1.0 f_top (61 lin)", top), ("0.75-1.0 f_top", quarter), ("0.01-0.5 f_top (21 log)", low)):
            rows = []
            for pairs in ([(0, 0), (1, 1), (2, 2)], [(1, 0), (2, 0), (2, 1)]):
                s = np.array([stats(z[idx], ref[idx], i, j) for i, j in pairs])
                rows.append((np.median(s[:, 0]), s[:, 1].max(), s[:, 2].max()))
            print(f"   {name:12s} {band:28s} {rows[0][0]:7.3f} / {rows[0][1]:7.3f} / {rows[0][2]:7.2f} ; {rows[1][0]:7.3f} / {rows[1][1]:7.3f} / {rows[1][2]:8.2f}"
                  + (f"   ({time.time() - began:.0f} s)" if band.startswith("0.5") else ""), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
