"""Tables from out/e3_BOARD.pkl (e3_graded.py) and, if there, out/e8_BOARD.pkl (e8_webs.py dr).

Reference (same 2.5D model, finer mesh): boards with re-entrant corners use E3 ref_corner (Triangle q30 graded
to h/128 at the corners, contacts left alone); the others use E2 ref_tri (uniform, 35k vertices). The other fine
meshes are listed next to it, so that the spread of the references shows what a difference can mean.
"""

import pickle
import sys

import numpy as np

import lib
from e2_report import band, shifts
from e3_graded import COARSE, ENSEMBLE, LADDER

ORDER = ["u", "odt5", "tri", "tri20", "cdt25", "q15", "q20", "q25", "dr15", "dr20", "dr25", "dr20c3", "gk", "gc2", "gc4", "gc6", "gc4n12", "gc4n16", "gc6n16", "gc8r7n12", "gc12r7n16", "gkc2", "gkc4", "gkc6",
         "trigc2", "trigc4", "trigc6", "trig2", "trig4", "trig6",
         "a1", "a2", "a3", "a4", "gc4a1", "gkc4a1", "gkc4a2", "q20a1", "q20a2", "dr20a1", "adaptive", "gc4_adaptive", "gc6n16_adaptive", "gc8r7n12_adaptive", "gkc4_adaptive", "q20_adaptive",
         "dr20_adaptive", "tri_adaptive", "cdt25_adaptive", "odt5_adaptive", "fine"]
CORNERED = ("L", "slot", "neck", "field")
EQUAL = ["u", "a1", "a2", "q20", "dr15", "dr20", "dr25", "tri20", "tri", "cdt25", "gc4", "gkc4"]


def main():
    for name in sys.argv[1:]:
        data = pickle.loads((lib.R / "out" / f"e3_{name}.pkl").read_bytes())
        more = lib.R / "out" / f"e8_{name}.pkl"
        if more.exists():
            data.update(pickle.loads(more.read_bytes()))
        e2 = pickle.loads((lib.R / "out" / f"e2_{name}.pkl").read_bytes())
        print(f"\n================ {name} ================")
        good = lambda r: r is not None and "error" not in r  # noqa: E731
        if name in CORNERED and good(data.get(("S", "ref_corner", 0.0))):
            ref_s, ref_o = data["S", "ref_corner", 0.0], data["O", "ref_corner", 0.0]
            print("reference: E3 ref_corner (Triangle q30, h/128 at the re-entrant corners, contacts left alone)")
        else:
            ref_s, ref_o = e2["S", "ref_tri", 0.0], e2["O", "ref_tri", 0.0]
            print("reference: E2 ref_tri (Triangle q30, uniform, scale 0.11)")
        print("fine meshes of the same model against that reference:")
        for label, row in (("E3 ref_corner (corners h/128)", data.get(("S", "ref_corner", 0.0))), ("E3 ref_corner_b (corners h/64)", data.get(("S", "ref_corner_b", 0.0))),
                           ("E3 ref_graded (corners + contacts)", data.get(("S", "ref_graded", 0.0))), ("E3 ref_graded_b", data.get(("S", "ref_graded_b", 0.0))),
                           ("E2 ref_tri (uniform, scale 0.11)", e2.get(("S", "ref_tri", 0.0))), ("E2 ref_tri_b (uniform, 0.16)", e2.get(("S", "ref_tri_b", 0.0))),
                           ("E2 ref_current (uniform, 0.08)", e2.get(("S", "ref_current", 0.0))), ("E2 ref_current_b (uniform, 0.12)", e2.get(("S", "ref_current_b", 0.0)))):
            if not good(row):
                print(f"  {label:36s} missing {row}")
                continue
            print(f"  {label:36s} Vp {row['Vp']:6d} R {row['R'] * 1e3:.5f} mOhm ({100 * (row['R'] / ref_s['R'] - 1):+.3f} %) "
                  f"L1M {row['L1'] * 1e12:.3f} pH ({100 * (row['L1'] / ref_s['L1'] - 1):+.3f} %) L100M {row['L100'] * 1e12:.3f} pH ({100 * (row['L100'] / ref_s['L100'] - 1):+.3f} %)")

        def err(row):
            return np.array([100 * (row[q] / ref_s[q] - 1) for q in ("R", "L1", "L100")])

        def ocell(o):
            if not good(o):
                return "       -      - |        -"
            b = band(o["z"][:, 0], ref_o["z"][:, 0])
            sh_ = shifts(o["z"][:, 0], ref_o["z"][:, 0])
            return f"{100 * b[1]:8.3f} {100 * b[2]:6.2f} | {100 * np.nanmax(abs(sh_)):8.3f}"

        print("\n  uniform start mesh of v0.4.0 at a ladder of scales (passes 0): the error-against-N curve")
        print(f"  {'scale':>6s} {'Vp':>6s} {'Vg':>6s} | {'R %':>8s} {'L1M %':>8s} {'L100M %':>8s} | |Z11| P90 % max % | peak shift % | total s")
        curve = []
        for s in LADDER:
            row, o = data.get(("S", "u", s)), data.get(("O", "u", s))
            if not good(row):
                continue
            e = err(row)
            curve.append((row["Vp"], abs(e[0])))
            print(f"  {s:6.3f} {row['Vp']:6d} {row['Vg']:6d} | {e[0]:+8.3f} {e[1]:+8.3f} {e[2]:+8.3f} | {ocell(o)} | {row['total_s']:.2f}")
        curve = np.array(sorted(curve))
        slope, icpt = np.polyfit(np.log(curve[:, 0]), np.log(np.maximum(curve[:, 1], 1e-6)), 1)
        print(f"  fit of the ladder: |R error| ~ N^{slope:.2f}")

        def equivalent(e_abs):
            """Vertices of the uniform mesh with the same |R error| (fit of the ladder); meaningless if the fit is flat."""
            return np.exp((np.log(max(e_abs, 1e-6)) - icpt) / slope) if slope < -0.2 else np.nan

        print(f"\n  ensemble of scales {ENSEMBLE}")
        print(f"  {'variant':14s} runs {'Vp':>6s} {'Vg':>6s} pass | R err% mean|.| max|.|  mean | L1M mean|.|  mean | L100M mean|.|  mean |"
              f" |Z11| P90  max % | peak shift mean|.| max|.| % | uniform Vp for the same |R err| (gain) | angle min max | mesh ms total s")
        for key in ORDER:
            rows = [data.get(("S", key, s)) for s in ENSEMBLE]
            rows_o = [data.get(("O", key, s)) for s in ENSEMBLE]
            if all(r is None for r in rows):
                continue
            fails = [r["error"] for r in rows + rows_o if r is not None and "error" in r]
            rows = [r for r in rows if good(r)]
            rows_o = [r for r in rows_o if good(r)]
            if not rows:
                print(f"  {key:14s} all {len(fails)} runs failed: {fails[0][:90]}")
                continue
            e = np.array([err(r) for r in rows])
            vp = np.mean([r["Vp"] for r in rows])
            if rows_o:
                b = np.array([band(r["z"][:, 0], ref_o["z"][:, 0]) for r in rows_o]) * 100
                sh_ = np.concatenate([shifts(r["z"][:, 0], ref_o["z"][:, 0]) for r in rows_o]) * 100
                cell = f"{b[:, 1].mean():6.3f} {b[:, 2].mean():6.2f} | {np.nanmean(abs(sh_)):6.3f} {np.nanmax(abs(sh_)):6.3f}"
            else:
                cell = "     -      - |      -      -"
            eq = equivalent(np.abs(e[:, 0]).mean())
            print(f"  {key:14s} {len(rows):4d} {vp:6.0f} {np.mean([r['Vg'] for r in rows]):6.0f} {np.mean([r['passes'] for r in rows]):4.1f} | "
                  f"{np.abs(e[:, 0]).mean():6.3f} {np.abs(e[:, 0]).max():6.3f} {e[:, 0].mean():+7.3f} | {np.abs(e[:, 1]).mean():6.3f} {e[:, 1].mean():+7.3f} | "
                  f"{np.abs(e[:, 2]).mean():6.3f} {e[:, 2].mean():+7.3f} | {cell} | {eq:9.0f} ({eq / vp:6.1f}x) | "
                  f"{min(r['min_angle'] for r in rows):5.1f} {max(r['max_angle'] for r in rows):6.1f} | "
                  f"{1e3 * np.mean([r['mesh_s'] for r in rows]):7.1f} {np.mean([r['total_s'] for r in rows]):6.2f}" + (f" | fails {len(fails)}: {fails[0][:60]}" if fails else ""))

        print("\n  EQUAL vertex count: every run of a variant (coarse ladder and ensemble), sorted by the vertices of the power sheet")
        print("  each cell: Vp: R error % / peak shift %")
        for key in EQUAL:
            cells = []
            for s in sorted(set(COARSE + ENSEMBLE + (LADDER if key == "u" else []))):
                row, o = data.get(("S", key, s)), data.get(("O", key, s))
                if not good(row):
                    continue
                shift = 100 * np.nanmax(abs(shifts(o["z"][:, 0], ref_o["z"][:, 0]))) if good(o) else np.nan
                cells.append((row["Vp"], f"{row['Vp']}: {err(row)[0]:+.3f}/{shift:.2f}"))
            if cells:
                print(f"  {key:6s} " + "  ".join(c for _, c in sorted(cells)))


if __name__ == "__main__":
    main()
