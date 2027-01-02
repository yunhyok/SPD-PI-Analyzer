"""Candidates F and D and single changes of v0.4.0 against the 3-D solutions.

    python research/ref3d/candidates.py <copy of v0.4.0> <with variant_f.diff> <with variant_d.diff> <with variant_g0.diff> > research/ref3d/out/candidates.txt

1. The six boards of out/compare_*.md.  "aligned" as in compare.py: the low-frequency self inductance of the 3-D port
   (with its strap, where it has vias) is put in series with the port of the program.
2. b_stitched with one change at a time: does any of them bring back the 3-D poles at 6.434 and 7.126 GHz?
Reads out/fem_*.npz of fem3d.py, which are not in the repository.
"""
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

from boards import ALL, F_GHZ
from compare import load, summary
from metrics import difference
from spd import to_spd

OUT = Path(__file__).resolve().parent / "out"
REFERENCES = {"cavity_col": "c1", "a_plain": "fine", "b_stitched": "base", "c_gslot": "fine", "c_pslot": "base", "d_antipads": "c1"}
WAVES = ("fields.py", "count = min(n - 1, 5, 1 + int(5 * extent / wavelength))", "count = min(n - 1, {})")
VIA = "ell = MU * distance / (2 * pi) * (factor or log1p(0.25e-3 / outer))"
GND_VIA = ("geometry.py", VIA, VIA + " * ({} if g.is_ground else 1)")


def program(tree, board, change=None, value=None):
    """Port impedances of the board from a copy of the package at `tree`, one source line changed if asked."""
    with tempfile.TemporaryDirectory() as folder:
        shutil.copytree(Path(tree) / "pi_analyzer", Path(folder) / "pi_analyzer", ignore=shutil.ignore_patterns("__pycache__"))
        if change:
            path = Path(folder) / "pi_analyzer" / change[0]
            text = path.read_text(encoding="utf-8")
            assert text.count(change[1]) == 1, change[0]
            path.write_text(text.replace(change[1], change[2].format(value)), encoding="utf-8")
        for name in [n for n in sys.modules if n.split(".")[0] == "pi_analyzer"]:
            del sys.modules[name]
        sys.path.insert(0, folder)
        from pi_analyzer.api import analyze

        path = Path(folder) / "board.spd"
        path.write_text(to_spd(ALL[board](), 1e12), encoding="ascii")
        z = analyze(path, F_GHZ * 1e9, backend="cpu", workers=1, mesh="adaptive").z
        sys.path.pop(0)
    return {"f_ghz": F_GHZ, "z": z}


def poles(s, top=11.0):
    return ", ".join(f"{f:.3f}" for f, _ in s["poles"] if f < top)


v040, f, d, g0 = sys.argv[1:5]
print("1. 3-D boards: L11 / L22 (pH) | poles (GHz) | difference of |Z| from the 3-D solution, median / P90 (%): Z11 | Z21 | Z11 aligned")
for board, run in REFERENCES.items():
    ref = load(OUT / f"fem_{board}_{run}.npz")
    target = summary(ref)
    n = len(ref["f_ghz"])
    print(f"{board} (fem_{board}_{run}): 3-D {target['Z11']['L_pH']:.1f} / {target['Z22']['L_pH']:.1f} | {poles(target)}")
    for label, tree in (("v0.4.0", v040), ("F", f), ("D", d), ("GND sheet off", g0)):
        curve = program(tree, board)
        s = summary(curve)
        z, hz = curve["z"][:n], ref["f_ghz"] * 1e9
        assert np.allclose(curve["f_ghz"][:n], ref["f_ghz"])
        aligned = z.copy()
        aligned[:, 0, 0] += 2j * np.pi * hz * (target["Z11"]["L_pH"] - s["Z11"]["L_pH"]) * 1e-12
        as_is, fixed = difference(ref["f_ghz"], z, ref["z"]), difference(ref["f_ghz"], aligned, ref["z"])
        cells = (f"{100 * e['all'][0]:.2f} / {100 * e['all'][1]:.2f}" for e in (as_is["Z11"], as_is["Z21"], fixed["Z11"]))
        print(f"   {label:13s} {s['Z11']['L_pH']:.1f} / {s['Z22']['L_pH']:.1f} | {poles(s)} | " + " | ".join(cells), flush=True)

target = summary(load(OUT / "fem_b_stitched_base.npz"))
print(f"2. b_stitched, one change at a time: poles | peaks of |Z11| (GHz).  3-D: {poles(target)}")
for label, *what in (
    ("v0.4.0", v040),
    ("20 standing waves", v040, WAVES, 20),
    ("60 standing waves", v040, WAVES, 60),
    ("inductance of the GND vias x 0.001", v040, GND_VIA, 0.001),
    ("inductance of the GND vias x 0.5", v040, GND_VIA, 0.5),
    ("inductance of the GND vias x 2", v040, GND_VIA, 2),
    ("GND sheet off", g0),
    ("F", f),
    ("D", d),
    ("D, 60 standing waves", d, WAVES, 60),
    ("D, inductance of the GND vias x 0.5", d, GND_VIA, 0.5),
    ("D, inductance of the GND vias x 2", d, GND_VIA, 2),
):
    s = summary(program(what[0], "b_stitched", *what[1:]))
    print(f"   {label:36s} {poles(s)} | " + ", ".join(f"{x:.3f}" for x, _ in s["Z11"]["peaks"] if x < 11), flush=True)
