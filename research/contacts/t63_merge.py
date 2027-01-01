"""Pipeline level, candidate (m): lands whose circles overlap become one land (variant_m/pi_analyzer/mesh.py, out/variant_m.diff).
  m area      merged, radius of the disc of the union's area (the rule v0.4.0 already uses for lands that share a vertex)
  m capacity  merged, closed-form capacity radius for a group of two lands (t06_union_unequal.py), area otherwise
Reference as in t60: every land resolved by 48 vertices per ring, wells() off, uniform mesh at scale 0.25. It shares the
2.5D model and the solver; only the contact model and the mesh differ. R at 100 kHz, L at 200 MHz.
usage: python t63_merge.py [board ...]     (default: overlap, and corner as a control without overlapping lands)
"""
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE / "variant_m"))

import numpy as np  # noqa: E402

import vb  # noqa: E402
import vh  # noqa: E402
from pi_analyzer import mesh  # noqa: E402

assert "variant_m" in mesh.__file__
HZ = np.array([1e5, 2e8])
once = (1.0, 0)


def values(r):
    z = np.einsum("fii->fi", r.z)
    return z[0].real * 1e3, z[1].imag / (2 * np.pi * HZ[1]) * 1e12  # mOhm, pH


run = vh.Runner()
for name in sys.argv[1:] or ["overlap", "corner"]:
    text, _ = vb.ALL[name]()
    path = vh.write(name, text)
    rows = []
    for label, merge, cap, wells_off, mode, scale in (
        ("ref 0.25", False, False, True, once, 0.25),
        ("a first mesh", False, False, False, once, 1.0), ("a adaptive", False, False, False, "adaptive", 1.0), ("a fine", False, False, False, "fine", 1.0),
        ("m area first mesh", True, False, False, once, 1.0), ("m area adaptive", True, False, False, "adaptive", 1.0), ("m area fine", True, False, False, "fine", 1.0),
        ("m capacity first mesh", True, True, False, once, 1.0), ("m capacity adaptive", True, True, False, "adaptive", 1.0), ("m capacity fine", True, True, False, "fine", 1.0),
    ):
        mesh.MERGE, mesh.CAPACITY = merge, cap
        t = time.perf_counter()
        r = run.run(path, HZ, mode if isinstance(mode, str) else None, scale, None if isinstance(mode, str) else mode, rings=wells_off)
        rows.append((label, *values(r), vh.cells(r), vh.passes(r), vh.told(r), time.perf_counter() - t))
    ref_r, ref_l = rows[0][1], rows[0][2]
    print(f"{name}: ports {len(ref_r)}; reference R [mOhm] {np.round(ref_r, 3)}  L [pH] {np.round(ref_l, 1)}")
    for label, res, ind, cells, passes, told, seconds in rows:
        er, el = 100 * (res / ref_r - 1), 100 * (ind / ref_l - 1)
        print(f"  {label:22s} R % " + " ".join(f"{x:+6.2f}" for x in er) + "   L % " + " ".join(f"{x:+6.2f}" for x in el)
              + f"  | cells {cells[0]}+{cells[1]} passes {passes}{' (tolerance not reached)' if told else ''} {seconds:.1f} s")
    sys.stdout.flush()
