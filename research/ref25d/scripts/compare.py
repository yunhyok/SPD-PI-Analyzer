"""python compare.py CASE [BASE]: the program and the reference meshes against the best reference.

BASE = series (exact 2.5D answer, cases a-e and g) or ref (mlplane, h 0.5 mm; the only one for f);
default: series where it exists.  Difference = |Z - Zbase| / |Zbase| of each matrix entry at each
frequency (complex difference), in percent; median / P90 / max over the entries of a group and the
181 log-spaced frequencies falling in a band.  Rows:

    v0.4.0 uniform | adaptive | fine     pi_analyzer v0.4.0 (unmodified copy), the three mesh modes
    v0.4.0, GND sheet Z = 0, ...         the same with r and ell of the GND sheet x 1e-6 (diagnostic)
    mlplane h 0.5 | h 1 | h 0.35         the reference FEM: shows how far the base itself is known
    series                               only when BASE = ref
"""
import os, sys
import numpy as np
import cases
sys.path.insert(0, cases.ROOT)
from mlplane import connect

BANDS = [("0.1-10 MHz", 1e5, 1e7), ("10-100 MHz", 1e7, 1e8), ("0.1-1 GHz", 1e8, 1e9), ("1-3 GHz", 1e9, 3.01e9)]
ROWS = [("v0.4.0 uniform", "prog_{}_uniform"), ("v0.4.0 adaptive", "prog_{}_adaptive"), ("v0.4.0 fine", "prog_{}_fine"),
        ("v0.4.0, GND sheet Z = 0, uniform", "prog0_{}_uniform"), ("v0.4.0, GND sheet Z = 0, adaptive", "prog0_{}_adaptive"),
        ("mlplane h 0.5 mm", "ref_{}"), ("mlplane h 1 mm", "refc_{}"), ("mlplane h 0.35 mm, ring 48", "reff_{}"), ("series", "series_{}")]
f = cases.F


def load(tag, name):
    path = f"{cases.ROOT}/out/{tag.format(name)}.npz"
    return np.load(path)["z"] if os.path.exists(path) else None


def seen(z, view):
    keep = list(view["keep"])
    if view.get("links") or view.get("loads"):
        return connect(z, keep, view.get("links", ()), view.get("loads", ()))
    return z[:, keep][:, :, keep]


def number(v):
    return f"{v:.2g}" if v < 0.1 else f"{v:.3g}" if v < 1e4 else f"{v:.1e}"


def stats(z, base, view, entries):
    """[(median, P90, max)] per band of the relative difference in percent."""
    rows, cols = zip(*entries)
    rel = 100 * abs(seen(z, view)[:, rows, cols] - base[:, rows, cols]) / abs(base[:, rows, cols])
    return [(np.median(p), np.percentile(p, 90), p.max()) for p in (rel[(f >= lo) & (f < hi)] for _, lo, hi in BANDS)]


def main(name, base_tag):
    case = cases.CASES[name]
    base = load(base_tag + "_{}", name)
    print(f"### Case ({name}): {case['title']}\n")
    print(f"Base: `out/{base_tag}_{name}.npz` ({'analytic series' if base_tag == 'series' else 'mlplane'}); "
          "|Z - Zbase| / |Zbase| in percent, median / P90 / max.\n")
    print("| view | entries | median abs(Zbase), ohm | against the base | " + " | ".join(b[0] for b in BANDS) + " |")
    print("|---|---|---|---|" + "---|" * len(BANDS))
    for title, view in case["views"].items():
        ours = seen(base, view)
        for group, entries in view["groups"].items():
            rows, cols = zip(*entries)
            size = " / ".join(f"{np.median(abs(ours[(f >= lo) & (f < hi)][:, rows, cols])):.2g}" for _, lo, hi in BANDS)
            for label, tag in ROWS:
                z = load(tag, name)
                if z is None or tag.startswith(base_tag + "_"):
                    continue
                cells = [" / ".join(number(v) for v in band) for band in stats(z, ours, view, entries)]
                print(f"| {title} | {group} | {size} | {label} | " + " | ".join(cells) + " |")

    print("\nLumped readings at the first port of each self group (base value, then each as a ratio to it):\n")
    shown = [(label, load(tag, name)) for label, tag in ROWS[:5] + ROWS[5:6]]
    shown = [(label, z) for label, z in shown if z is not None and not (base_tag == "ref" and label.startswith("mlplane h 0.5"))]
    print("| view | port | quantity | base | " + " | ".join(label for label, _ in shown) + " |")
    print("|---|---|---|---|" + "---|" * len(shown))
    w = 2 * np.pi * f
    at = int(np.argmin(abs(f - 1e7)))
    high = f > 1e8
    for title, view in case["views"].items():
        ours = seen(base, view)
        names = [case["ports"][k][0] for k in view["keep"]]
        for k in dict.fromkeys(entries[0][0] for group, entries in view["groups"].items() if group.startswith("self")):
            readings = [("C from Im Z at 100 kHz, nF", lambda z: -1 / (w[0] * z[0, k, k].imag) * 1e9),
                        ("Re Z at 100 kHz, mohm", lambda z: z[0, k, k].real * 1e3),
                        ("L from Im Z at 10 MHz, pH", lambda z: z[at, k, k].imag / w[at] * 1e12),
                        ("largest abs(Z) above 100 MHz, ohm", lambda z: abs(z[:, k, k])[high].max()),
                        ("frequency of that peak, MHz", lambda z: f[high][np.argmax(abs(z[:, k, k])[high])] / 1e6)]
            for quantity, read in readings:
                v0 = read(ours)
                print(f"| {title} | {names[k]} | {quantity} | {v0:.5g} | " + " | ".join(f"{read(seen(z, view)) / v0:.4f}" for _, z in shown) + " |")
    print()


if __name__ == "__main__":
    name = sys.argv[1]
    have = os.path.exists(f"{cases.ROOT}/out/series_{name}.npz")
    main(name, sys.argv[2] if len(sys.argv) > 2 else "series" if have else "ref")
