"""E9: the three shipped modes with the shipped generator, and a locally fine reference for the holes board.

usage: e9_modes.py modes BOARD...   -> out/e9_modes.pkl (resumable), lines on stdout
       e9_modes.py local BOARD      -> references that are fine only around the contacts (Triangle q30)

modes: 'uniform' is the v0.3.0 mesh and contact rule, 'adaptive' the default, 'fine'. Errors against E2 ref_tri
(same model, uniform 35k mesh) and, where E3 made it, against ref_corner.
local: the size is `fine` within `reach` of a contact and grows by `slope` per unit distance beyond, so that the
three vertex rings of the contact rule lie in a uniform zone. It asks whether the uniform references are resolved
around the ports: the adaptive loop ends about 1 % above them on the holes board.
"""

import pickle
import sys
import time

import numpy as np
import shapely as sh
from scipy.spatial import cKDTree

import lib
from e2_pipeline import save
from e2_report import shifts
from e3_graded import guarded


def modes(names):
    path = lib.R / "out" / "e9_modes.pkl"
    data = pickle.loads(path.read_bytes()) if path.exists() else {}
    budget = time.perf_counter() + 100
    for name in names:
        e2 = pickle.loads((lib.R / "out" / f"e2_{name}.pkl").read_bytes())
        e3p = lib.R / "out" / f"e3_{name}.pkl"
        e3 = pickle.loads(e3p.read_bytes()) if e3p.exists() else {}
        refs = {"ref_tri": (e2["S", "ref_tri", 0.0], e2["O", "ref_tri", 0.0])}
        if ("S", "ref_corner", 0.0) in e3 and "error" not in e3["S", "ref_corner", 0.0]:
            refs["ref_corner"] = (e3["S", "ref_corner", 0.0], e3["O", "ref_corner", 0.0])
        for mode in ("uniform", "adaptive", "fine"):
            for variant in ("S", "O"):
                tag = (name, mode, variant)
                if tag not in data:
                    if time.perf_counter() > budget:
                        save(path, data)
                        print("budget reached, run again", flush=True)
                        return 3
                    data[tag] = guarded(name, variant, lambda log: lib.make(log=log), mode)
            s, o = data[name, mode, "S"], data[name, mode, "O"]
            if "error" in s or "error" in o:
                print(f"{name:6s} {mode:8s} FAILED {s.get('error')} {o.get('error')}", flush=True)
                continue
            cells = []
            for label, (rs, ro) in refs.items():
                shift = 100 * np.nanmax(abs(shifts(o["z"][:, 0], ro["z"][:, 0])))
                cells.append(f"vs {label}: R {100 * (s['R'] / rs['R'] - 1):+.3f} % L1M {100 * (s['L1'] / rs['L1'] - 1):+.3f} % "
                             f"L100M {100 * (s['L100'] / rs['L100'] - 1):+.3f} % peak shift {shift:.3f} %")
            print(f"{name:6s} {mode:8s} Vp {s['Vp']:6d} passes {s['passes']} (S) {o['passes']} (O) total {s['total_s']:.2f} s / {o['total_s']:.2f} s | " + " | ".join(cells), flush=True)
        save(path, data)
    save(path, data)
    print("complete", flush=True)
    return 0


def local_size(fine, reach, slope):
    def size(xy, h, polygon, contacts):
        if not len(contacts):
            return np.full(len(xy), h)
        d = cKDTree(contacts).query(xy)[0]
        return np.minimum(h, fine + slope * np.maximum(d - reach, 0.0))

    return size


def hole_size(fine, reach, slope):
    """Edge length `fine` within `reach` of a hole boundary, growing by `slope` per unit distance beyond."""
    def size(xy, h, polygon, contacts):
        rings = [r for g in getattr(polygon, "geoms", [polygon]) for r in g.interiors]
        if not rings:
            return np.full(len(xy), h)
        dense = np.vstack([sh.get_coordinates(sh.segmentize(sh.LineString(r.coords), fine / 2)) for r in rings])
        d = cKDTree(dense).query(xy)[0]
        return np.minimum(h, fine + slope * np.maximum(d - reach, 0.0))

    return size


def webs(name):
    """References (Triangle q30) that are fine along the hole boundaries: are the uniform references resolved in the webs?"""
    e2 = pickle.loads((lib.R / "out" / f"e2_{name}.pkl").read_bytes())
    ref = e2["S", "ref_tri", 0.0]
    print(f"{name}: E2 ref_tri Vp {ref['Vp']} R {ref['R'] * 1e3:.5f} mOhm")
    for scale, fine, reach, slope in ((0.3, 60e-6, 0.25e-3, 0.25), (0.3, 40e-6, 0.25e-3, 0.25), (0.3, 28e-6, 0.25e-3, 0.25), (0.3, 28e-6, 0.5e-3, 0.25),
                                      (0.16, 28e-6, 0.25e-3, 0.25)):
        row = guarded(name, "S", lambda log: lib.make_triangle(30, scale=scale, size=hole_size(fine, reach, slope), log=log), 0)
        if "error" in row:
            print(f"  scale {scale} fine {fine * 1e6:.0f} um reach {reach * 1e3:.2f} mm slope {slope}: FAILED {row['error']}", flush=True)
            continue
        print(f"  scale {scale} fine {fine * 1e6:.0f} um within {reach * 1e3:.2f} mm of a hole boundary, slope {slope}: Vp {row['Vp']:6d} Vg {row['Vg']:6d} "
              f"R {row['R'] * 1e3:.5f} mOhm ({100 * (row['R'] / ref['R'] - 1):+.3f} %) L1M {100 * (row['L1'] / ref['L1'] - 1):+.3f} % "
              f"L100M {100 * (row['L100'] / ref['L100'] - 1):+.3f} % | {row['total_s']:.1f} s", flush=True)


def local(name):
    e2 = pickle.loads((lib.R / "out" / f"e2_{name}.pkl").read_bytes())
    ref = e2["S", "ref_tri", 0.0]
    print(f"{name}: E2 ref_tri Vp {ref['Vp']} R {ref['R'] * 1e3:.5f} mOhm")
    for scale, fine, reach, slope in ((0.3, 100e-6, 1.0e-3, 0.25), (0.3, 60e-6, 1.0e-3, 0.25), (0.3, 40e-6, 1.0e-3, 0.25), (0.3, 40e-6, 2.0e-3, 0.15),
                                      (0.16, 40e-6, 2.0e-3, 0.15), (0.3, 28e-6, 1.2e-3, 0.2)):
        row = guarded(name, "S", lambda log: lib.make_triangle(30, scale=scale, size=local_size(fine, reach, slope), log=log), 0)
        if "error" in row:
            print(f"  scale {scale} fine {fine * 1e6:.0f} um reach {reach * 1e3:.1f} mm slope {slope}: FAILED {row['error']}", flush=True)
            continue
        print(f"  scale {scale} fine {fine * 1e6:.0f} um within {reach * 1e3:.1f} mm of a contact, slope {slope}: Vp {row['Vp']:6d} Vg {row['Vg']:6d} "
              f"R {row['R'] * 1e3:.5f} mOhm ({100 * (row['R'] / ref['R'] - 1):+.3f} %) L1M {100 * (row['L1'] / ref['L1'] - 1):+.3f} % "
              f"L100M {100 * (row['L100'] / ref['L100'] - 1):+.3f} % | {row['total_s']:.1f} s", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "modes":
        sys.exit(modes(sys.argv[2:]))
    (webs if sys.argv[1] == "webs" else local)(sys.argv[2])
