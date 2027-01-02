"""Two odd results of E6 and E8 on the board bga: equal HOLES_CORE rows, and "split 1,1" that is not the MG row.

    python research/holes/e6_e8_check.py > research/holes/out/e6_e8_check.txt

Needs research/holes/variant (v0.4.0 with patches/variant.diff applied), as e6_deposit.py and e8_split.py.
"""

import tempfile
from pathlib import Path

import e2_boards as e2
import hb
import numpy as np
from pi_analyzer import mesh

text, xy = hb.bga(short=True)
port = np.array([float(v[2:-2]) for v in text.split("Node1::V ")[1].split(" Layer")[0].replace(" = ", "=").split()])
hole = np.hypot(*(xy - port).T).min()
near, plain = [], mesh.local_fill


def spy(points, faces, areas, holes):
    """Distance (mm) from the port via to the nearest triangle centroids of the perforated power sheet."""
    if len(holes) > 100:
        near.append(np.sort(np.hypot(*(points[faces].mean(axis=1) * 1e3 - port).T))[:4])
    return plain(points, faces, areas, holes)


mesh.local_fill = spy
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder) / "bga_short.spd"
    path.write_text(text, encoding="ascii")
    print(f"1. HOLES_CORE c takes the triangles whose centroid is closer to the port via than {hole:.3f} mm - c x 0.25 mm")
    print("   (MG, no crowding, no hole cut, kernel 1.5; R(1 kHz); centroids of the last mesh)")
    for mode in ("adaptive", "fine"):
        for core in (None, "1.0", "0.5", "0.0"):
            near.clear()
            r = hb.run(path, e2.HZ, mode, rule="mg", crowd="off", limit=0, deposit="kde1.5", core=core)
            bound = "" if core is None else f"bound {hole - 0.25 * float(core):.3f} mm, "
            print(f"   {mode:8s} core {core or 'off':4s} R {r.z[0, 0, 0].real * 1e3:.5f} mOhm, power triangles {hb.cells(r)[0]:,}, passes {hb.passes(r)}, {bound}centroids at {' '.join(f'{d:.3f}' for d in near[-1])} mm", flush=True)
    solid = Path(folder) / "bga_solid.spd"
    solid.write_text(hb.bga(short=True, holes=False)[0], encoding="ascii")
    full = hb.run(solid, e2.HZ, "adaptive").z[0, 0, 0].real
    print("\n2. split s 1, h 1 must equal the MG rule: R(1 kHz) over the board without holes (adaptive mesh of the solid board)")
    for passes in (None, 2, 3, 4):
        cells = []
        for label, env in (("MG, no crowding", {"rule": "mg"}), ("split 1,1", {"split": "1,1"})):
            r = hb.run(path, e2.HZ, "adaptive", spec=passes and (1e-12, passes), crowd="off", **env)
            cells.append(f"{label} {r.z[0, 0, 0].real / full:.4f} ({hb.cells(r)[0]:,} triangles, passes {hb.passes(r)})")
        print(f"   {f'{passes} passes' if passes else 'adaptive':9s} {' | '.join(cells)}", flush=True)
