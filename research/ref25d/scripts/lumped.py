"""python lumped.py: loop L (10 MHz), R (100 kHz) and the first parallel resonance of every view with a closed
port, and the largest peak above 100 MHz of every view; exact value, then the program as a ratio to it."""
import os
import numpy as np
import cases
import compare

f = cases.F
w = 2 * np.pi * f
at = int(np.argmin(abs(f - 1e7)))
high = f > 1e8


def first(m):
    """(frequency in MHz, height) of the first local maximum of |Z| above 30 MHz."""
    for n in range(1, len(f) - 1):
        if f[n] > 3e7 and m[n] > m[n - 1] and m[n] >= m[n + 1]:
            return f[n] / 1e6, m[n]
    return np.nan, np.nan


COLS = [("uniform", "prog_{}_uniform"), ("adaptive", "prog_{}_adaptive"), ("fine", "prog_{}_fine"), ("GND sheet Z = 0, adaptive", "prog0_{}_adaptive")]
print("| case | view | port | quantity | exact 2.5D | " + " | ".join(c for c, _ in COLS) + " |")
print("|---|---|---|---|---|" + "---|" * len(COLS))
for name, case in cases.CASES.items():
    series = os.path.exists(f"{cases.ROOT}/out/series_{name}.npz")
    base = compare.load("series_{}" if series else "ref_{}", name)
    for title, view in case["views"].items():
        ours = compare.seen(base, view)
        names = [case["ports"][k][0] for k in view["keep"]]
        closed = bool(view.get("loads"))
        for k in dict.fromkeys(e[0][0] for g, e in view["groups"].items() if g.startswith("self")):
            rows = [("peak above 100 MHz, ohm", lambda z: abs(z[:, k, k])[high].max()),
                    ("its frequency, MHz", lambda z: f[high][np.argmax(abs(z[:, k, k])[high])] / 1e6)]
            if closed:
                rows = [("L at 10 MHz, pH", lambda z: z[at, k, k].imag / w[at] * 1e12), ("R at 100 kHz, mohm", lambda z: z[0, k, k].real * 1e3),
                        ("first peak above 30 MHz, MHz (grid step 5.9 %)", lambda z: first(abs(z[:, k, k]))[0]), ("its height, ohm", lambda z: first(abs(z[:, k, k]))[1])] + rows
            for quantity, read in rows:
                v0 = read(ours)
                cells = [f"{read(compare.seen(compare.load(tag, name), view)) / v0:.3f}" for _, tag in COLS]
                print(f"| {name} | {title} | {names[k]} | {quantity} | {v0:.4g} | " + " | ".join(cells) + " |")
