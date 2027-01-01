"""Poles, peaks and static C of several runs of the same plate pair side by side.
usage: xcheck3.py label=path.npz [label=path.npz ...]   (first one is the reference of the percentages)"""
import sys
import numpy as np
from metrics import poles

WINDOWS = ((4.9, 5.7, "(1,0)"), (8.4, 9.7, "(0,1)"), (10.0, 11.2, "(1,1)"))
rows = []
for item in sys.argv[1:]:
    label, path = item.rsplit("=", 1)
    d = np.load(path)
    f = d["f_ghz"]
    z = d["z"].reshape(len(f), -1)[:, 0]
    w = 2 * np.pi * f * 1e9
    k = int(np.argmin(abs(f - 0.05)))
    row = {"label": label, "C": (1 / z[k]).imag / w[k] * 1e12, "modes": []}
    for lo, hi, name in WINDOWS:
        fit = poles(f, z.reshape(-1, 1, 1), lo, hi)
        sel = (f > lo) & (f < hi)
        row["modes"].append((fit[0][0], fit[0][1], abs(z[sel]).max()) if fit and sel.any() else None)
    rows.append(row)
ref = rows[0]
for row in rows:
    text = f"{row['label']:26s} C(50 MHz) {row['C']:.3f} pF ({100 * (row['C'] / ref['C'] - 1):+.2f} %)"
    for (lo, hi, name), m, r in zip(WINDOWS, row["modes"], ref["modes"]):
        if m and r:
            text += f" | {name} {m[0]:.4f} GHz ({100 * (m[0] / r[0] - 1):+.2f} %) Q {m[1]:.2f} ({100 * (m[1] / r[1] - 1):+.1f} %) peak {m[2]:.2f} ({100 * (m[2] / r[2] - 1):+.1f} %)"
    print(text)
