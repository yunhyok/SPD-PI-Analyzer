"""Where the two reference codes differ by more than 1 %: is it a resonance at a slightly different frequency?

For every such frequency the slope dZ/dlnf of the exact2 solution is taken from two more solves (f +- 0.05 %) and the
one real shift s with the least squares of Z_mlplane - Z_exact2 - s dZ/dlnf is found. Small s and a small rest: yes.
"matrix", "transfer" and "loop" are the three differences of run_mlplane.py ("scaled" is "matrix" here).

    python check_shift.py [NAME ..]      -> out/shift.txt, from the mlplane solutions with 32 nodes a ring
"""
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402

import sys as _s, os as _o; _s.path += [_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../..", k) for k in ("multilayer", "ref25d")]  # cases, boards, exact25d, mlplane
import cases  # noqa: E402
from cases2 import TODO2  # noqa: E402
from exact2 import Model  # noqa: E402
from run_mlplane import compare, loop, one_net  # noqa: E402

STEP = 5e-4
open("out/shift.txt", "w").close()
for name in sys.argv[1:] or TODO2:
    b = TODO2[name]()
    with np.load(f"out/x_{name}.npz") as d, np.load(f"out/ml_h0.3_32_{name}.npz") as e:
        hz, r, z = d["hz"], d["z"], e["z"]
    rows = compare(z, r, b)
    todo = np.flatnonzero(np.nanmax([*rows.values()], axis=0) > 1)
    if not len(todo):
        continue
    m = Model(b, cases.H)
    low, high = (m.solve(hz[todo] * (1 + s * STEP)) for s in (-1, 1))
    for k, a, c in zip(todo, low, high):
        line = f"{name:7s} {hz[k] / 1e6:6g} MHz"
        zr = r[k]
        size = np.sqrt(abs(np.outer(np.diag(zr), np.diag(zr))))
        use = ~np.eye(len(zr), dtype=bool) & (abs(zr) > 1e-6 * size)
        views = {"matrix": lambda v: (v / size).ravel()}
        if use.any():
            views["transfer"] = lambda v: v[use] / abs(zr[use])
        if one_net(b):
            views["loop"] = lambda v: loop(v[None]) / abs(loop(zr[None]))
        for what, view in views.items():
            g, t = (view(c) - view(a)) / (2 * STEP), view(z[k]) - view(zr)
            s = (g.conj() @ t).real / (abs(g) ** 2).sum()
            line += f" | {what} {100 * abs(t).max():6.3f} % = shift {100 * s:+.3f} % of the frequency, rest {100 * abs(t - s * g).max():.3f} %"
        print(line, flush=True)
        with open("out/shift.txt", "a") as f:
            f.write(line + "\n")
