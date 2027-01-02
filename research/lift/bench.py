"""One source tree against the exact 2.5D references, ports open and port 2 closed on 1 mohm.

    python research/lift/bench.py TREE OUT.npz [--mesh adaptive] [--only i,ii12]   solves every board with the tree
    python research/lift/bench.py table OUT.npz [OUT2.npz ...]                     prints the error table

Boards: research/multilayer/cases.py (40.30 x 30.23 mm, ports between two planes at one place).  References:
ref/ref_NAME.npz, computed by research/multilayer/exact25d.py.  Boards with a wider GND (ig15, ig2, ig3: area
x2.25, x4, x9) reuse the reference of `i`, because in the exact 2.5D equations copper that faces nothing carries
no current.
"""

import os
import sys
import tempfile
import time
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "multilayer"))
import numpy as np  # noqa: E402

BANDS = [(1e5, 1e7), (1e7, 1e8), (1e8, 1e9), (1e9, 3.0001e9)]
R = 1e-3


def wide(f):
    from cases import FULL, HH, W, two

    b = two()
    mx, my = W * (f - 1) / 2, HH * (f - 1) / 2
    b["sheets"] = [("P", 0, [FULL], []), ("G", 1, [(-mx, -my, W + mx, HH + my)], [])]
    return b


def todo():
    import cases

    t = dict(cases.TODO)
    for name, f in (("ig15", 1.5), ("ig2", 2.0), ("ig3", 3.0)):
        t[name] = lambda f=f: wide(f)
    return {name: make for name, make in t.items() if known(name).exists()}


def known(name):
    return HERE / "ref" / f"ref_{'i' if name.startswith('ig') else name}.npz"


def ref(name):
    d = np.load(known(name))
    return d["hz"], d["z"]


def closed(z):
    return z[:, 0, 0] - z[:, 0, 1] * z[:, 1, 0] / (z[:, 1, 1] + R)


def cells(z, r, hz):
    o = 100 * abs(abs(np.einsum("fii->fi", z)) / abs(np.einsum("fii->fi", r)) - 1)
    c = 100 * abs(closed(z) - closed(r)) / abs(closed(r))
    row = []
    for e in (o, c):
        for lo, hi in BANDS:
            k = (hz >= lo) & (hz < hi)
            row.append((np.median(e[k]), np.percentile(e[k], 90)))
    k = abs(hz - 1e6).argmin()
    a, b = closed(z)[k], closed(r)[k]
    w = 2 * np.pi * hz[k]
    return row, (1e3 * a.real, 1e3 * b.real, 1e12 * a.imag / w, 1e12 * b.imag / w)


def table(paths):
    for path in paths:
        d = np.load(path)
        print(f"== {os.path.basename(path)}")
        print("   median/P90 in 0.1-10, 10-100 MHz, 0.1-1, 1-3 GHz: open |Zii| %, then |dZ|/|Z| % with port 2 on 1 mohm; loop R (mohm) and L (pH) at 1 MHz, exact in ()")
        for name in d.files:
            if name.startswith("t_"):
                continue
            hz, r = ref(name)
            row, (ra, rb, la, lb) = cells(d[name], r, hz)
            part = [" ".join(f"{m:6.2f}/{p:6.1f}" for m, p in row[k : k + 4]) for k in (0, 4)]
            print(f"{name:7s} open {part[0]}  closed {part[1]}  R {ra:6.3f}({rb:6.3f}) L {la:6.1f}({lb:6.1f})")


def main():
    if sys.argv[1] == "table":
        return table(sys.argv[2:])
    tree, out = os.path.abspath(sys.argv[1]), sys.argv[2]
    mesh = sys.argv[sys.argv.index("--mesh") + 1] if "--mesh" in sys.argv else "adaptive"
    only = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else None
    sys.path.insert(0, tree)
    import boards
    import pi_analyzer
    from pi_analyzer.api import analyze

    assert pi_analyzer.__file__.startswith(tree), pi_analyzer.__file__
    got = {}
    with tempfile.TemporaryDirectory() as folder:
        for name, make in todo().items():
            if only and name not in only:
                continue
            hz, _ = ref(name)
            path = Path(folder) / f"{name}.spd"
            path.write_text(boards.spd(make()), encoding="ascii")
            t = time.time()
            try:
                r = analyze(path, hz, backend="cpu", workers=1, mesh=mesh)
            except Exception as error:  # a variant may not solve every board; the table then lacks it
                print(name, "FAILED", type(error).__name__, error)
                continue
            got[name] = r.z
            got["t_" + name] = time.time() - t
            print(name, f"{time.time() - t:.1f} s", "warnings", len(r.warnings), flush=True)
    np.savez(out, **got)


if __name__ == "__main__":
    main()
