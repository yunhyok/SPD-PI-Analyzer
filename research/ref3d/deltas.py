"""Change of each board variant relative to a_plain, in 3-D and in the program: the port loop cancels in the difference.

usage: deltas.py [fem tag of a_plain=base] [variant=tag ...]     e.g. deltas.py fine c_gslot=fine
"""
import sys
import numpy as np
from metrics import features, poles


def row(path):
    d = np.load(path)
    f, z = d["f_ghz"], d["z"]
    a, b, c = (features(f, z[:, i, j]) for i, j in ((0, 0), (1, 1), (1, 0)))
    first = a["peaks"][0][0]
    return {"C": a["C_pF"], "L11": a["L_pH"], "L22": b["L_pH"], "M21": c["L_pH"], "f1": poles(f, z, 0.94 * first, 1.06 * first)[0][0]}


if __name__ == "__main__":
    tags = {"a_plain": sys.argv[1] if len(sys.argv) > 1 else "base"} | dict(a.split("=") for a in sys.argv[2:])
    print("| board | source | C pF | dC % | first pole GHz | d f1 % | dL11 pH | dL22 pH | dM21 pH |")
    print("|---|---|---|---|---|---|---|---|---|")
    base = {}
    for board in ("a_plain", "c_gslot", "c_pslot", "d_antipads"):
        for source, path in (("3-D FEM", f"out/fem_{board}_{tags.get(board, 'base')}.npz"), ("program adaptive", f"out/prog_{board}_adaptive.npz"), ("program uniform", f"out/prog_{board}_uniform.npz")):
            try:
                r = row(path)
            except FileNotFoundError:
                continue
            if board == "a_plain":
                base[source] = r
                print(f"| {board} | {source} | {r['C']:.3f} | - | {r['f1']:.4f} | - | ({r['L11']:.1f}) | ({r['L22']:.1f}) | ({r['M21']:.1f}) |")
            else:
                b = base[source]
                print(f"| {board} | {source} | {r['C']:.3f} | {100 * (r['C'] / b['C'] - 1):+.2f} | {r['f1']:.4f} | {100 * (r['f1'] / b['f1'] - 1):+.2f} | {r['L11'] - b['L11']:+.1f} | {r['L22'] - b['L22']:+.1f} | {r['M21'] - b['M21']:+.1f} |")
