"""Second solution of the boards whose 2.5D reference had no independent check.

    python research/multilayer/other_reference.py <copy of v0.4.0> <copy with variant_d.diff> [board ...] > research/multilayer/out/other_reference.txt

exact25d.py (square lattice, point sources) against research/ref25d/mlplane.py (triangles, round contacts of the land
radius).  Both solve the same 2.5D equations; mesh, contacts, elimination and code are different.  "open" hides the
resistance and the inductance below the first resonance, "closed" (port 2 on 1 mohm, t16_loaded.py) shows them.  All
boards take about 7 minutes on one thread.
"""
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import shapely

import boards
import cases
from exact25d import Model
from t05_summary import BANDS, errors
from t16_loaded import cells

sys.path.append(str(Path(__file__).resolve().parents[1] / "ref25d"))
from mlplane import Board  # noqa: E402

HZ = np.geomspace(1e5, 3e9, 121)[np.r_[3:120:4, 120]]  # points of the stored references, with 1.0 MHz and the top
NAMES = ("i", "iii", "iiic", "iiib", "v12", "vt", "vi", "iv")


def second(b, h):
    """A board of cases.py solved by mlplane.py with triangles of size h."""
    m = Board()
    for k, (name, t) in enumerate(b["layers"]):
        m.copper(name, t, boards.SIGMA)
        if k < len(b["gaps"]):
            m.dielectric(b["gaps"][k], boards.ER, boards.TAND)
    at = {layer: m.sheet(b["layers"][layer][0], shapely.union_all([shapely.box(*box) for box in plus])) for _, layer, plus, _ in b["sheets"]}
    for k, (x, y, p, q) in enumerate(b["ports"]):
        m.port(f"P{k}", x, y, cases.LAND, at[p], at[q])
    for x, y, p, q, r in b.get("ties", ()):
        length = sum(b["gaps"][p:q]) + sum(t for _, t in b["layers"][p + 1 : q])
        m.branch(x, y, r, at[p], at[q], lambda w, ohm=length / (boards.SIGMA * np.pi * r**2): ohm)
    info = {}
    return m.solve(HZ, h, ntheta=12, info=info), info["unknowns"]


def package(tree, b):
    for name in [n for n in sys.modules if n.split(".")[0] == "pi_analyzer"]:
        del sys.modules[name]
    sys.path.insert(0, tree)
    from pi_analyzer.api import analyze

    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "board.spd"
        path.write_text(boards.spd(b), encoding="ascii")
        z = analyze(path, HZ, backend="cpu", workers=1, mesh="adaptive").z
    sys.path.pop(0)
    return z


def row(label, z, ref, loop):
    bands = ("{:.2f}/{:.1f} {:.2f}/{:.1f}".format(*errors(z, ref, HZ, band)) for band in BANDS)
    print(f"  {label:50s} open   " + " | ".join(f"{c:24s}" for c in bands).rstrip(), flush=True)
    if loop:
        print(f"  {'':50s} closed " + cells(z, ref, HZ), flush=True)


if __name__ == "__main__":
    trees, names = sys.argv[1:3], sys.argv[3:] or NAMES
    print(f"percent in the bands {', '.join(f'{lo:.0e}-{hi:.0e}' for lo, hi in BANDS)} Hz, {len(HZ)} points; open: |Zii| median/P90 and Zij median/P90, closed: median/P90")
    for name in names:
        b, loop = cases.TODO[name](), name != "iv"  # iv: two power nets, no loop from port to port
        t = time.time()
        first = Model(b, cases.H).solve(HZ)
        print(f"{name}: lattice {time.time() - t:.0f} s")
        for h in (0.4e-3, 0.25e-3) if len(b["layers"]) < 4 else (0.4e-3,):  # four sheets: the finer mesh takes minutes
            t = time.time()
            z, unknowns = second(b, h)
            row(f"triangles {h * 1e3:g} mm ({unknowns} unknowns, {time.time() - t:.0f} s) - lattice", z, first, loop)
        for label, tree in zip(("v0.4.0", "candidate D"), trees):
            p = package(tree, b)
            row(f"{label} - lattice", p, first, loop)
            row(f"{label} - triangles", p, z, loop)
