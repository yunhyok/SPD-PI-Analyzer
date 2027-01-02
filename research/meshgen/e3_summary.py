"""Compact table of E3 (+E8 dr) against the best reference of every board (all references: same 2.5D model).

neck, slot, field, L: E3 ref_corner.  plate, web14: E2 ref_tri.  holes: R of the locally fine reference of E9
(40 um within 2 mm of the contacts, 5.28082 mOhm = E2 ref_tri + 0.985 %); its peak frequencies are those of ref_tri.
"""
import pickle
import sys
import warnings

import numpy as np

import lib
from e2_report import shifts
from e3_graded import ENSEMBLE

warnings.simplefilter("ignore")
KEYS = ["u", "odt5", "tri", "tri20", "cdt25", "q20", "dr20", "gk", "gc4", "gc6n16", "trigc4", "trigc6", "a1", "a2", "a4", "adaptive", "gc4_adaptive",
        "gc6n16_adaptive", "mk_a2", "mk_adaptive", "fine", "mk_fine", "q20_adaptive", "cdt25_adaptive", "tri_adaptive"]
for name in sys.argv[1:]:
    data = pickle.loads((lib.R / "out" / f"e3_{name}.pkl").read_bytes())
    for more in (lib.R / "out" / f"e8_{name}.pkl", lib.R / "out" / f"e10_{name}.pkl"):
        if more.exists():
            data.update(pickle.loads(more.read_bytes()))
    if name in ("neck", "slot", "field", "L", "sq"):
        rs, ro, label = data["S", "ref_corner", 0.0], data["O", "ref_corner", 0.0], "E3 ref_corner"
        if ("S", "ref_corner_b", 0.0) in data and "error" not in data["S", "ref_corner_b", 0.0]:
            label += f" (Vp {rs['Vp']}; ref_corner_b {100 * (data['S', 'ref_corner_b', 0.0]['R'] / rs['R'] - 1):+.3f} %)"
    else:
        e2 = pickle.loads((lib.R / "out" / f"e2_{name}.pkl").read_bytes())
        rs, ro, label = e2["S", "ref_tri", 0.0], e2["O", "ref_tri", 0.0], "E2 ref_tri"
    r_ref = 5.28082e-3 if name == "holes" else rs["R"]
    if name == "holes":
        label = "E9 local reference for R (E2 ref_tri + 0.985 %), E2 ref_tri for the peaks"
    print(f"\n{name}: reference {label}")
    print(f"  {'variant':16s} ok/fail    Vp pass |  R err % mean   min   max | peak shift % mean  max | worst angles | mesh ms  total s")
    for key in KEYS:
        rows = [data.get(("S", key, s)) for s in ENSEMBLE]
        rows_o = [data.get(("O", key, s)) for s in ENSEMBLE]
        if all(r is None for r in rows):
            continue
        bad = sum(1 for r in rows + rows_o if r is not None and "error" in r)
        rows = [r for r in rows if r is not None and "error" not in r]
        rows_o = [r for r in rows_o if r is not None and "error" not in r]
        if not rows:
            print(f"  {key:16s} 0/{bad}  all runs failed")
            continue
        e = np.array([100 * (r["R"] / r_ref - 1) for r in rows])
        sh = np.concatenate([shifts(r["z"][:, 0], ro["z"][:, 0]) for r in rows_o]) * 100 if rows_o else np.array([np.nan])
        print(f"  {key:16s} {len(rows) + len(rows_o)}/{bad}   {np.mean([r['Vp'] for r in rows]):6.0f} {np.mean([r['passes'] for r in rows]):4.1f} | "
              f"{e.mean():+8.3f} {e.min():+7.3f} {e.max():+7.3f} | {np.nanmean(abs(sh)):8.3f} {np.nanmax(abs(sh)):7.3f} | "
              f"{min(r['min_angle'] for r in rows):5.1f} {max(r['max_angle'] for r in rows):6.1f} | {1e3 * np.mean([r['mesh_s'] for r in rows]):7.1f} {np.mean([r['total_s'] for r in rows]):6.2f}")
