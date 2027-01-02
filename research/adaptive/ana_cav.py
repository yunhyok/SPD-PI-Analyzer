"""Plain cavities against the mesh-independent series (cavity_exact.py): python ana_cav.py board [keys=cur,u_scale]

Per mesh of each run: transfer impedance error against the series over the band (median, P90, max of |dZij|/|Zij|),
the largest frequency error of a peak or valley of |Z12| (percent; negative = the mesh resonates lower), and the
1D lumped-mass estimate -(k h)^2 / 24 at the top frequency for a mesh of that many cells (h = sqrt(2 area / cells) is
the edge of a right triangle pair; the start pitch of the program is the grid step).
Also: the deep references against the series, which says how far the "true errors" of this report can be trusted.
"""
import sys

import numpy as np

import ana
import h
from cavity_exact import exact

name = sys.argv[1]
keys = sys.argv[2].split(",") if len(sys.argv) > 2 else ["cur", "u_scale"]
case = h.load(name)
hz = h.sweep(case, 361, probes=True)
ze, info = exact(case, hz)
n = ze.shape[1]
off = ~np.eye(n, dtype=bool)
area = info["a"] * info["b"]
er = 4.0
lam = 3e8 / np.sqrt(er) / hz[-1]


def shift(z):
    """Largest signed frequency error of an extremum of |Z12| against the series, in percent."""
    a, b = ana.extrema(abs(z[:, 0, 1])), ana.extrema(abs(ze[:, 0, 1]))
    lf = np.log(hz)
    worst, count = 0.0, 0
    for kb, sb, hb in b:
        near = [(abs(ka - kb), ka) for ka, sa, ha in a if sa == sb and abs(ka - kb) <= 3]
        if near:
            ka = min(near)[1]
            d = 100 * np.expm1(np.interp(ka, np.arange(len(hz)), lf) - np.interp(kb, np.arange(len(hz)), lf))
            count += 1
            if abs(d) > abs(worst):
                worst = d
    return worst, count, len(b)


def line(z):
    e = 100 * abs(z[:, off] - ze[:, off]) / abs(ze[:, off])
    s, c, t = shift(z)
    return f"{np.median(e):8.4f} {np.percentile(e, 90):8.3f} {e.max():8.2f} | {s:+8.4f} ({c}/{t})"


print(f"{name}: {info['a'] * 1e3:.0f} x {info['b'] * 1e3:.0f} mm, top {hz[-1] / 1e9:g} GHz, wavelength {lam * 1e3:.2f} mm, 1/tan d about {1 / case_loss if (case_loss := {'cavity': 0.02, 'cavlow': 0.002, 'cav3': 0.02}[name]) else 0:.0f}")
print("deep references against the series:   transfer error % median P90 max | worst resonance shift % (matched)")
for level in (2, 4, 8):
    try:
        zr, rc, _ = ana.load_ref(name, level)
    except FileNotFoundError:
        continue
    print(f"  pitch/{level} + 4 passes {rc:7d} cells:     {line(zr)}")
for key in keys:
    try:
        d, r = ana.load_run(name, key)
    except FileNotFoundError:
        continue
    cells, z = d[f"cells_{r}"], d[f"z_{r}"]
    ch = d[f"change_{r}"]
    print(f"run {key}:   p  cells  lambda/h  change% | transfer error % median P90 max | worst resonance shift % (matched) | 1D estimate -(kh)^2/24 %")
    for p in range(len(cells)):
        hh = np.sqrt(2 * area / cells[p])
        est = -100 * (2 * np.pi * hh / lam) ** 2 / 24
        print(f"            {p:2d} {cells[p]:6d} {lam / hh:7.1f} {100 * ch[p]:8.3f} | {line(z[p])} | {est:+.4f}")
