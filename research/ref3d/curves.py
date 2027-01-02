"""Features of every saved curve and the deviations that docs/method-research/ref3d.md quotes, as one text table.

    python research/ref3d/curves.py > research/ref3d/out/curves.txt

Reads out/*.npz of fem3d.py, cavity.py and run_prog.py.  Those binary files are not in the repository, so the
text output is kept there.  "aligned" adds the difference of the low-frequency self inductances in series with the
program ports, as compare.py does: the strap of the 3-D port is outside the 2.5-D model.
"""

from pathlib import Path

import numpy as np

from compare import load, summary
from metrics import difference

OUT = Path(__file__).resolve().parent / "out"
PAIRS = [  # curve, reference, aligned as well
    ("prog_cavity_col_uniform", "series_cavity_col_closed", False),
    ("prog_cavity_col_adaptive", "series_cavity_col_closed", False),
    ("prog_cavity_col_adaptive_F", "series_cavity_col_closed", False),
    ("prog_cavity_col_uniform_gs0.001", "series_cavity_col_closed", False),
    ("prog_cavity_col_adaptive_gs0.001", "series_cavity_col_closed", False),
    ("prog_cavity_col_adaptive", "fem_cavity_col_c1", False),
    ("prog_cavity_col_adaptive_F", "fem_cavity_col_c1", False),
    ("prog_cavity_col_adaptive_gs0.001", "fem_cavity_col_c1", False),
    ("prog_a_plain_adaptive", "fem_a_plain_fine", True),
    ("prog_a_plain_adaptive_gs0.001", "fem_a_plain_fine", True),
    ("prog_a_plain_adaptive_x0.124", "fem_a_plain_fine", True),
    ("prog_a_swap_adaptive", "fem_a_plain_fine", True),
    ("prog_c_gslot_adaptive", "fem_c_gslot_fine", True),
    ("prog_c_gslot_adaptive_gs0.001", "fem_c_gslot_fine", True),
    ("series_cavity_small_closed", "fem_cavity_small_m12", False),
]

curves = {path.stem: load(path) for path in sorted(OUT.glob("*.npz")) if path.stem.startswith(("fem_", "prog_", "series_"))}
# Not the runs with a conductivity loss (out/xcheck_*.txt) and not the runs around one peak (out/margin_table.md).
curves = {name: curve for name, curve in curves.items() if not name.endswith("_kappa") and curve["f_ghz"][0] < 0.1}
found = {name: summary(curve) for name, curve in curves.items()}
print("1. C (pF, 50 MHz) and low-frequency L (pH) of Z11, of Z22 and Z21 with two ports | peaks of |Z11| GHz (ohm) | poles GHz (Q)")
for name, s in found.items():
    own = " ".join(f"{key[1:]} C {s[key]['C_pF']:.3f} L {s[key]['L_pH']:.1f}" for key in ("Z11", "Z22", "Z21") if key in s)
    peaks = ", ".join(f"{f:.3f} ({z:.2f})" for f, z in s["Z11"]["peaks"][:3])
    print(f"{name:34s} {own} | {peaks} | {', '.join(f'{f:.4f} ({q:.2f})' for f, q in s['poles'])}")
print("\n2. ||Z| / |Z reference| - 1| in %, median / P90 / maximum: 0.05 to 12 GHz | below 1 GHz | 1 to 6 GHz | from 6 GHz")
for name, ref, align in PAIRS:
    a, b = curves[name], curves[ref]
    n = min(len(a["f_ghz"]), len(b["f_ghz"]))
    f, z = b["f_ghz"][:n], a["z"][:n].copy()
    print(f"{name} against {ref}")
    for label in ("as it is", "aligned") if align else ("as it is",):
        if label == "aligned":
            for k, key in enumerate(("Z11", "Z22")):
                z[:, k, k] += 2j * np.pi * f * 1e9 * (found[ref][key]["L_pH"] - found[name][key]["L_pH"]) * 1e-12
        for key, row in difference(f, z, b["z"][:n]).items():
            if label == "as it is" or key != "Z21":
                print(f"   {label:8s} {key} " + " | ".join(" / ".join(f"{100 * v:.2f}" for v in row[band][:3]) for band in ("all", "0-1", "1-6", "6-12.5")))
