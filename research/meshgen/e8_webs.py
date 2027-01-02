"""E8: (a) where the error of the thin-web board sits; (b) the numpy Delaunay refinement of dr.py in the pipeline.

usage: e8_webs.py attrib                     -> lines on stdout (web14, shorted loop, passes 0)
       e8_webs.py dr BOARD [key-prefix ...]  -> out/e8_BOARD.pkl (resumable), lines on stdout
       e8_webs.py robust                     -> the awkward outlines of E4 with dr20

(a) Seeds are put only into one region of the power sheet of web14, on a 45 um lattice:
      W  the 17 webs between neighbouring holes      E  the two webs between the end holes and the plate edge
      H  the rest of a 0.3 mm margin around the holes C  2 mm around the two contacts (lattice h / 4)
    R then shows which region the start mesh resolves badly. Reference: E2 ref_tri (same model, 35k vertices).
(b) Keys: drA = circumcentre refinement to A degrees on the repository generator, passes 0; drAaK with K
    adaptive passes; drA_adaptive with the shipped mode. Scales: the ensemble and the coarse ladder of E3.
"""

import pickle
import sys
import time

import numpy as np
import shapely as sh
from scipy.spatial import cKDTree

import dr
import lib
from e2_pipeline import HZ_S, save, shorted
from e3_graded import COARSE, ENSEMBLE, guarded

MM = 1e-3
YS = (1.49 + np.arange(18)) * MM
RADIUS = 0.43 * MM


def region_seeds(which, s=45e-6):
    def seeds(polygon, h, contacts, clear):
        if not len(polygon.interiors):  # the GND sheet
            return np.empty((0, 2))
        x, y = np.meshgrid(np.arange(14 * MM, 16 * MM, s), np.arange(1 * MM, 19 * MM, s))
        p = np.column_stack((x.ravel(), y.ravel()))
        d = cKDTree(np.column_stack((np.full(18, 15 * MM), YS))).query(p)[0] - RADIUS
        mid = YS[:-1] + 0.5 * MM
        web = (np.abs(p[:, 0] - 15 * MM) < 0.40 * MM) & (np.abs(p[:, 1][:, None] - mid[None, :]).min(axis=1) < 0.30 * MM)
        edge = (np.abs(p[:, 0] - 15 * MM) < 0.50 * MM) & ((p[:, 1] < YS[0]) | (p[:, 1] > YS[-1]))
        keep = np.zeros(len(p), bool)
        if "W" in which:
            keep |= web
        if "E" in which:
            keep |= edge
        if "H" in which:
            keep |= (d < 0.30 * MM) & ~web & ~edge
        p = p[keep & (d > 0.4 * s)]
        p = p[sh.contains_xy(polygon, *p.T)]
        p = p[sh.distance(sh.points(p), polygon.boundary) > 0.4 * s]
        if "C" in which:
            q = h / 4
            gx, gy = np.meshgrid(np.arange(-2 * MM, 2 * MM, q), np.arange(-2 * MM, 2 * MM, q))
            ring = np.column_stack((gx.ravel(), gy.ravel())) + q / 2
            ring = ring[np.linalg.norm(ring, axis=1) > 1.6 * clear.max()]
            p = np.vstack([p] + [c + ring for c in contacts])
        return p

    return seeds


def attrib():
    e2 = pickle.loads((lib.R / "out" / "e2_web14.pkl").read_bytes())
    ref = e2["S", "ref_tri", 0.0]
    print(f"reference E2 ref_tri: Vp {ref['Vp']} R {ref['R'] * 1e3:.5f} mOhm L1M {ref['L1'] * 1e12:.3f} pH L100M {ref['L100'] * 1e12:.3f} pH")
    text = shorted("web14")
    for scale in (1.0, 0.88):
        base = None
        for which in ("", "W", "E", "H", "WE", "WEH", "C", "WEHC"):
            log = []
            gen = lib.make(scale=scale, graded=region_seeds(which) if which else None, log=log)
            result, seconds = lib.analyze(text, HZ_S, gen, passes=0, name="e8_web14_S")
            z = result.z[:, 0, 0]
            r, l1, l100 = z[0].real, z[1].imag / (2 * np.pi * HZ_S[1]), z[2].imag / (2 * np.pi * HZ_S[2])
            power = [c for c in log if len(c["polygon"].interiors)][-1]
            q = lib.quality(power["points"], power["faces"])
            base = base or (r, l1, l100)
            print(f"scale {scale:4.2f} seeds in {which or '-':5s} Vp {len(power['points']):6d} angles {q['min_angle']:5.1f}-{q['max_angle']:5.1f} "
                  f">150deg {q['gt150']:3d} | R {r * 1e3:.5f} mOhm ({100 * (r / ref['R'] - 1):+.3f} % of ref, {100 * (r / base[0] - 1):+.3f} % of the start mesh) "
                  f"L1M {100 * (l1 / ref['L1'] - 1):+.3f} % L100M {100 * (l100 / ref['L100'] - 1):+.3f} % | {seconds:.2f} s", flush=True)


def variants():
    out = {}
    for s in ENSEMBLE + COARSE:
        for angle in (15, 20, 25):
            out[f"dr{angle}", s] = (lambda log, s=s, a=angle: dr.with_circumcentres(lib.make(scale=s), a, log=log), 0)
    for s in ENSEMBLE:
        out["dr20a1", s] = (lambda log, s=s: dr.with_circumcentres(lib.make(scale=s), 20, log=log), 1)
        out["dr20_adaptive", s] = (lambda log, s=s: dr.with_circumcentres(lib.make(scale=s), 20, log=log), "adaptive")
        out["dr20c3", s] = (lambda log, s=s: dr.with_circumcentres(lib.make(scale=s), 20, cap=0.3, log=log), 0)
    return out


def run_dr(name, wanted):
    path = lib.R / "out" / f"e8_{name}.pkl"
    data = pickle.loads(path.read_bytes()) if path.exists() else {}
    budget = time.perf_counter() + 100
    for (key, s), (gen, passes) in variants().items():
        if wanted and not any(key.startswith(w) for w in wanted):
            continue
        for variant in ("S", "O"):
            tag = (variant, key, s)
            if tag in data:
                continue
            if time.perf_counter() > budget:
                save(path, data)
                print("budget reached, run again", flush=True)
                return 3
            row = guarded(name, variant, gen, passes)
            data[tag] = row
            if "error" in row:
                print(f"{name} {variant} {key:14s} {s:5.2f} FAILED {row['error']}", flush=True)
                continue
            extra = f"R {row['R'] * 1e3:.5f} mOhm" if variant == "S" else ""
            print(f"{name} {variant} {key:14s} {s:5.2f} Vp {row['Vp']:6d} passes {row['passes']} angles {row['min_angle']:5.1f}-{row['max_angle']:5.1f} "
                  f"mesh {row['mesh_s'] * 1e3:8.1f} ms total {row['total_s']:6.2f} s  {extra}", flush=True)
        save(path, data)
    save(path, data)
    print("complete", flush=True)
    return 0


def robust():
    import e4_robust

    gens = {"current": lambda log: lib.make(log=log), "dr20": lambda log: dr.with_circumcentres(lib.make(), 20, log=log)}
    fails = {k: 0 for k in gens}
    for label, (polygon, contacts) in e4_robust.cases().items():
        cells = []
        for key, factory in gens.items():
            pitch = max(10e-6, min(1.388e-3, np.sqrt(polygon.area / 270)))
            text, q, seconds = e4_robust.attempt(factory, polygon, contacts, pitch)
            fails[key] += q is None
            cells.append(f"{text[:40]:40s} {1e3 * seconds:7.0f}ms")
        print(f"{label[:46]:46s} | " + " | ".join(cells), flush=True)
    print("failures:", fails)


if __name__ == "__main__":
    if sys.argv[1] == "attrib":
        attrib()
    elif sys.argv[1] == "robust":
        robust()
    else:
        sys.exit(run_dr(sys.argv[2], sys.argv[3:]))
