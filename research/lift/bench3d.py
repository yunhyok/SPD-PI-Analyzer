"""One source tree against the 3-D finite element references of research/ref3d.

    python research/lift/bench3d.py TREE [MESH]

References: ref3d/fem_NAME_TAG.npz (the mesh research/ref3d takes as its reference for each board; d_antipads c1 has
sound circles but is coarser than base elsewhere).  The self inductance of a port fed by vias contains the strap of
the 3-D port; it is aligned before |Z| is compared, the boards with a port between the planes (cavity_col) are
compared as they are.
"""

import os
import sys
import tempfile
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
TREE = os.path.abspath(sys.argv[1])
sys.path[:0] = [TREE, str(HERE.parent / "ref3d")]
import numpy as np  # noqa: E402
from boards import ALL, F_GHZ  # noqa: E402
from metrics import difference, features, poles  # noqa: E402
from spd import to_spd  # noqa: E402

import pi_analyzer  # noqa: E402
from pi_analyzer.api import analyze  # noqa: E402

assert pi_analyzer.__file__.startswith(TREE)
TAGS = {"cavity_col": "c1", "a_plain": "fine", "b_stitched": "base", "c_gslot": "fine", "c_pslot": "base", "d_antipads": "c1"}


def summary(f, z):
    out = {k: features(f, z[:, i, j]) for k, i, j in (("Z11", 0, 0), ("Z22", 1, 1), ("Z21", 1, 0))}
    found = []
    for fp, _ in sorted(p for key in ("Z11", "Z22") for p in out[key]["peaks"]):
        if fp < 11.3 and not any(abs(fp / q[0] - 1) < 0.03 for q in found):
            fit = poles(f, z, 0.94 * fp, 1.06 * fp)
            if fit and abs(fit[0][0] / fp - 1) < 0.03:
                found.append((float(fit[0][0]), float(fit[0][1])))
    out["poles"] = found
    return out


def main():
    mesh = sys.argv[2] if len(sys.argv) > 2 else "adaptive"
    print(f"mesh {mesh}; in () the 3-D value, for poles the deviation of Q")
    for name, tag in TAGS.items():
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / f"{name}.spd"
            path.write_text(to_spd(ALL[name](), 1e12), encoding="ascii")
            z = analyze(path, F_GHZ * 1e9, backend="cpu", workers=1, mesh=mesh).z
        d = np.load(HERE / "ref3d" / f"fem_{name}_{tag}.npz")
        f, zr = d["f_ghz"], d["z"]
        z = z[: len(f)]
        a, b = summary(f, z), summary(f, zr)
        cells = []
        for p, q in a["poles"]:
            c, qb = min(b["poles"], key=lambda t: abs(t[0] - p))
            cells.append(f"{100 * (p / c - 1):+.2f} ({100 * (q / qb - 1):+.0f})")
        heights = [f"{100 * (a[k]['peaks'][0][1] / b[k]['peaks'][0][1] - 1):+.0f}" for k in ("Z11", "Z22", "Z21")]
        w = 2 * np.pi * f * 1e9
        al = z.copy()
        if name != "cavity_col":
            for k, key in enumerate(("Z11", "Z22")):
                al[:, k, k] += 1j * w * (b[key]["L_pH"] - a[key]["L_pH"]) * 1e-12
        e = difference(f, al, zr)
        show = lambda row: " ".join(f"{100 * row[k][0]:5.1f}/{100 * row[k][1]:5.0f}" for k in ("0-1", "1-6", "6-12.5"))
        henry = "  ".join(f"{t} {a[k]['L_pH']:6.1f}({b[k]['L_pH']:6.1f})" for t, k in (("L11", "Z11"), ("L22", "Z22"), ("M", "Z21")))
        print(f"{name:11s} C {100 * (a['Z21']['C_pF'] / b['Z21']['C_pF'] - 1):+5.2f}%  {henry}  poles {', '.join(cells)}  first peak {' '.join(heights)} %")
        print(f"{'':11s} |Z| deviation %, median/P90 in 0-1, 1-6, 6-12 GHz: Z11 {show(e['Z11'])}   Z22 {show(e['Z22'])}   Z21 {show(e['Z21'])}", flush=True)


main()
