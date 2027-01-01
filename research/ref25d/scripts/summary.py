"""python summary.py: one condensed table over all cases from the same numbers as compare.py.

Cell = the four bands (0.1-10 MHz / 10-100 MHz / 0.1-1 GHz / 1-3 GHz) of one statistic (median or
max) of |Z - Zbase| / |Zbase| in percent.  Base: analytic series (a-e, g), mlplane h 0.5 mm (f).
"""
import os, sys
import numpy as np
import cases
import compare

COLUMNS = [("uniform", "prog_{}_uniform"), ("adaptive", "prog_{}_adaptive"), ("fine", "prog_{}_fine"),
           ("GND sheet Z = 0, adaptive", "prog0_{}_adaptive"), ("mlplane", None)]
for pick, label in ((0, "median"), (2, "max")):
    print(f"\n{label} of |Z - Zbase| / |Zbase|, percent, in 0.1-10 MHz / 10-100 MHz / 0.1-1 GHz / 1-3 GHz\n")
    print("| case | view | entries | " + " | ".join(c for c, _ in COLUMNS) + " |")
    print("|---|---|---|" + "---|" * len(COLUMNS))
    for name, case in cases.CASES.items():
        series = os.path.exists(f"{cases.ROOT}/out/series_{name}.npz")
        base = compare.load("series_{}" if series else "ref_{}", name)
        for title, view in case["views"].items():
            ours = compare.seen(base, view)
            for group, entries in view["groups"].items():
                cells = []
                for column, tag in COLUMNS:
                    z = compare.load(tag or ("ref_{}" if series else "reff_{}"), name)
                    cells.append("-" if z is None else " / ".join(compare.number(b[pick]) for b in compare.stats(z, ours, view, entries)))
                print(f"| {name} | {title} | {group} | " + " | ".join(cells) + " |")
print("\nmlplane column: h 0.5 mm against the series (a-e, g); for f the h 0.35 mm, ring 48 mesh against the h 0.5 mm base.")
