"""E10: vertices, passes, largest angle and time of the rings at marked re-entrant corners against v0.4.0.

    python research/meshgen/e10_cost.py > research/meshgen/out/e10_cost.txt

Reads out/e3_<board>.pkl (v0.4.0, "adaptive" and "fine") and out/e10_<board>.pkl (rings, "mk_..."), which are not in
the repository.  Means over the four scales 1, 0.94, 0.88 and 0.82; short: L and R run, open: peak run.
"""

import pickle
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "out"
SCALES = (1.0, 0.94, 0.88, 0.82)

runs = {path.stem[4:]: pickle.loads(path.read_bytes()) for path in sorted(OUT.glob("e10_*.pkl"))}
print(f"runs with rings: {sum(map(len, runs.values()))}, failed: {sum('error' in r for board in runs.values() for r in board.values())}")
print("board, mode, run: power vertices v0.4.0 -> rings | passes per scale | largest angle (deg) | time ratio (one thread, shared machine)")
for board in ("neck", "field", "slot", "L", "sq"):
    data = pickle.loads((OUT / f"e3_{board}.pkl").read_bytes()) | runs[board]
    for mode in ("adaptive", "fine"):
        for case, name in (("S", "short"), ("O", "open")):
            old, new = ([data[case, prefix + mode, s] for s in SCALES] for prefix in ("", "mk_"))
            size, passes, angle, time = (
                [f(row) for row in (old, new)]
                for f in (
                    lambda row: np.mean([r["Vp"] for r in row]),
                    lambda row: " ".join(str(r["passes"]) for r in row),
                    lambda row: max(r["max_angle"] for r in row),
                    lambda row: np.mean([r["total_s"] for r in row]),
                )
            )
            print(f"{board:5s} {mode:8s} {name:5s} {size[0]:7.1f} -> {size[1]:7.1f} | {passes[0]} -> {passes[1]} | {angle[0]:.1f} -> {angle[1]:.1f} | {time[1] / time[0]:.2f}")
