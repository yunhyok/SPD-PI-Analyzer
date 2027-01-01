"""Cost of one sparse LU of the shared-unknown multilayer system against the number of sheets.

Stacks of N full sheets (GND, power, GND, power, ...; each power sheet its own net), 0.1 mm apart.
python t15_cost_layers.py  ->  out/t15_cost_layers.txt   (same factorisation call as t04_cost.py)
"""
import sys

import cases
from t04_cost import one


def stack(n):
    names = [("G", f"G{k}") if k % 2 == 0 else (f"P{k}", f"P{k}") for k in range(n)]
    return dict(
        layers=[(layer, cases.T) for _, layer in names],
        gaps=[0.1e-3] * (n - 1),
        sheets=[(net, k, [cases.FULL], []) for k, (net, _) in enumerate(names)],
        ports=[(cases.P1[0], cases.P1[1], 1, 0)],
    )


if __name__ == "__main__":
    todo = [(2, 2), (4, 2), (8, 2), (12, 2), (6, 1)] if len(sys.argv) < 2 else [tuple(map(int, a.split(":"))) for a in sys.argv[1:]]
    with open("out/t15_cost_layers.txt", "a") as f:
        for n, coarse in todo:
            r = one(f"{n} sheets, {cases.NX // coarse} x {cases.NY // coarse} cells", stack(n), cases.H * coarse)
            print(r)
            print(r, file=f, flush=True)
