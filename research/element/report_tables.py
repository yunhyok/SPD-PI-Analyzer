"""Compact markdown tables of experiment B (pipeline) from the saved runs, for REPORT.md.

usage: report_tables.py BOARD REFERENCE_KEY [BAND ...]
REFERENCE_KEY: "analytic" or "PITCH,MASS,MESH" of a saved pipeline run (e.g. "0.4,0.5,fixed").
"""
import glob
import os
import sys

import numpy as np

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
from expB import CAVITY_PORTS, FTOP, HZ, errors  # noqa: E402


def load(board):
    runs = {}
    for path in sorted(glob.glob(f"{HERE}/out/expB_{board}_*.npz")):
        key = path.split(f"expB_{board}_")[1][:-4].split("_")
        modes = next((k[1:] for k in key[5:] if k.startswith("m")), "5")
        runs[(float(key[0]), float(key[1]), key[2], key[3], key[4], int(modes))] = np.load(path)
    return runs


def main(board, ref_key, *bands):
    runs = load(board)
    lin = np.isin(HZ, np.linspace(1e9, FTOP, 181))
    all_bands = {"1-10": lin, "5-10": lin & (HZ >= 5e9), "0.1-1": HZ <= 1e9}
    bands = bands or ("1-10", "5-10")
    if ref_key == "analytic":
        from analytic import impedance, sheet_admittances

        d, tand = (1e-4, 0.02) if board == "cavity" else (2e-4, 0.002)
        ys, yc = sheet_admittances(HZ, 18e-6, 5.8e7, d, 4.0, tand)
        ref = impedance(HZ, 0.060, 0.040, [(x * 1e-3, y * 1e-3, 40e-6) for x, y in CAVITY_PORTS], ys, yc)
        kinds = ("transfer",)
    else:
        pitch, mass, mesh = ref_key.split(",")
        ref = runs[(float(pitch), float(mass), "lumped", "square", mesh, 5)]["z"]
        kinds = ("self", "transfer")
    head = "| lattice | mesh | pitch | lumped part | modes | unknowns | " + " | ".join(f"{b} GHz {k} med/P90/max" for b in bands for k in kinds) + " |"
    print(head)
    print("|" + "---|" * (head.count("|") - 1))
    order = sorted(runs, key=lambda k: (k[5], k[4], k[3], -k[0], -k[1], k[2]))
    for key in order:
        if key[2] != os.environ.get("MODAL", "lumped"):  # MODAL=pattern shows the runs of expH
            continue
        r = runs[key]
        cells = []
        for b in bands:
            e = errors(r["z"], ref, all_bands[b], kinds)
            cells += [" / ".join(f"{x:.2f}" for x in e[i:i + 3]) for i in range(0, len(e), 3)]
        print(f"| {key[3]} | {key[4]} | x{key[0]:g} | {key[1]:g} | {key[5]} | {int(r['ix_unknowns'])} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main(*sys.argv[1:])
