"""Tables from out/e2_BOARD.pkl (written by e2_pipeline.py).

Reference of every number: the same pipeline on a much finer mesh (same 2.5D model, same contact rule).
Primary reference 'ref_tri' (Triangle, finest); the other three fine runs give the uncertainty of it.
"""

import pickle
import sys

import numpy as np

import lib
from e2_pipeline import GENERATORS, HZ_BAND, HZ_O, HZ_PEAK, SCALES_A, SCALES_B, SCALES_C

BAND = np.searchsorted(HZ_O, HZ_BAND)
PEAK = np.searchsorted(HZ_O, HZ_PEAK)
REFS = ("ref_tri", "ref_tri_b", "ref_current", "ref_current_b")


def peaks(z):
    """Frequencies of the local maxima of |z| on the linear grid, by a parabola through three points."""
    a = np.log(np.abs(z[PEAK]))
    f = HZ_PEAK
    i = np.flatnonzero((a[1:-1] > a[:-2]) & (a[1:-1] >= a[2:])) + 1
    # Keep the pronounced ones: at least 5 % above both neighbours 20 steps away.
    out = []
    for k in i:
        lo, hi = max(k - 20, 0), min(k + 20, len(a) - 1)
        if a[k] - max(a[lo], a[hi]) < np.log(1.05):
            continue
        d = (a[k - 1] - a[k + 1]) / (2 * (a[k - 1] - 2 * a[k] + a[k + 1]))
        out.append(f[k] + d * (f[1] - f[0]))
    return np.array(out)


def shifts(z, ref):
    p, q = peaks(z), peaks(ref)
    if not len(p) or not len(q):
        return np.array([np.nan])
    j = np.abs(p[None, :] - q[:, None]).argmin(axis=1)
    s = p[j] / q - 1
    return np.where(np.abs(s) < 0.05, s, np.nan)


def band(z, ref):
    d = np.abs(np.abs(z[BAND]) - np.abs(ref[BAND])) / np.abs(ref[BAND])
    return np.median(d), np.percentile(d, 90), d.max()


def main():
    names = sys.argv[1:]
    grand = {}
    for name in names:
        data = pickle.loads((lib.R / "out" / f"e2_{name}.pkl").read_bytes())
        ref_s = data["S", "ref_tri", 0.0]
        ref_o = data["O", "ref_tri", 0.0]
        print(f"\n================ {name} ================")
        print("fine runs (S: shorted loop; O: open, band 100 kHz..3 GHz):")
        for key in REFS:
            s, o = data.get(("S", key, 0.0)), data.get(("O", key, 0.0))
            if s is None or "error" in s:
                print(f"  {key:14s} missing {s}")
                continue
            line = (f"  {key:14s} Vp {s['Vp']:6d} Vg {s['Vg']:6d} R {s['R'] * 1e3:.5f} mOhm ({100 * (s['R'] / ref_s['R'] - 1):+.3f}%) "
                    f"L1M {s['L1'] * 1e12:.3f} pH ({100 * (s['L1'] / ref_s['L1'] - 1):+.3f}%) L100M {s['L100'] * 1e12:.3f} pH ({100 * (s['L100'] / ref_s['L100'] - 1):+.3f}%)")
            if o is not None and "error" not in o:
                b = band(o["z"][:, 0], ref_o["z"][:, 0])
                sh = shifts(o["z"][:, 0], ref_o["z"][:, 0])
                line += f" | |Z11| band med/P90/max {100 * b[0]:.3f}/{100 * b[1]:.3f}/{100 * b[2]:.2f}% | peak shift max {100 * np.nanmax(abs(sh)):.3f}% of {len(sh)} | mesh {s['mesh_s']:.2f}s total {s['total_s']:.1f}s"
            print(line)
        pk = peaks(ref_o["z"][:, 0])
        print(f"  reference peaks of |Z11| (GHz): {np.round(pk / 1e9, 4).tolist()}")
        print(f"\n  {'generator':15s} {'level':5s} {'Vp':>6s} {'Vg':>6s} | R err% mean|.| max|.| mean | L1M mean|.| max|.| mean | L100M mean|.| max|.| mean |"
              f" |Z11| med  P90   max  (means over the ensemble, %) | peak shift mean|.| max|.| % | mesh ms  total s | fails")
        for key in GENERATORS:
            for level, scales in (("A", SCALES_A), ("B", SCALES_B), ("C", SCALES_C)):
                rows_s = [data.get(("S", key, s)) for s in scales]
                rows_o = [data.get(("O", key, s)) for s in scales]
                fails = sum(1 for r in rows_s + rows_o if r is not None and "error" in r)
                rows_s = [r for r in rows_s if r is not None and "error" not in r]
                rows_o = [r for r in rows_o if r is not None and "error" not in r]
                if not rows_s:
                    if fails:
                        print(f"  {key:15s} {level:5s} all {fails} runs failed")
                    continue
                e = {q: np.array([100 * (r[q] / ref_s[q] - 1) for r in rows_s]) for q in ("R", "L1", "L100")}
                cells = " | ".join(f"{np.abs(e[q]).mean():6.3f} {np.abs(e[q]).max():6.3f} {e[q].mean():+6.3f}" for q in ("R", "L1", "L100"))
                if rows_o:
                    b = np.array([band(r["z"][:, 0], ref_o["z"][:, 0]) for r in rows_o]) * 100
                    sh = np.concatenate([shifts(r["z"][:, 0], ref_o["z"][:, 0]) for r in rows_o]) * 100
                    ocell = f"{b[:, 0].mean():6.3f} {b[:, 1].mean():6.3f} {b[:, 2].mean():6.2f} | {np.nanmean(abs(sh)):6.3f} {np.nanmax(abs(sh)):6.3f}"
                else:
                    b, sh = np.full((1, 3), np.nan), np.array([np.nan])
                    ocell = "      -      -      - |      -      -"
                vp = np.mean([r["Vp"] for r in rows_s])
                vg = np.mean([r["Vg"] for r in rows_s])
                ms = 1e3 * np.mean([r["mesh_s"] for r in rows_s])
                tot = np.mean([r["total_s"] for r in rows_s])
                print(f"  {key:15s} {level:5s} {vp:6.0f} {vg:6.0f} | {cells} | {ocell} | {ms:7.1f} {tot:6.2f} | {fails}")
                grand.setdefault((key, level), []).append(
                    (name, vp, np.abs(e["R"]).mean(), np.abs(e["L1"]).mean(), np.abs(e["L100"]).mean(), b[:, 0].mean(), b[:, 1].mean(), b[:, 2].mean(),
                     np.nanmean(abs(sh)), ms)
                )
    if len(names) > 1:
        print("\n================ ALL BOARDS: mean over boards of the ensemble means ================")
        print(f"  {'generator':15s} {'level':5s} boards {'Vp':>7s} | mean|err| %: R      L1M    L100M | |Z11| band med   P90    max | peak shift | mesh ms")
        for (key, level), rows in grand.items():
            a = np.array([r[1:] for r in rows], float)
            m = np.nanmean(a, axis=0)
            print(f"  {key:15s} {level:5s} {len(rows):6d} {m[0]:7.0f} | {m[1]:17.3f} {m[2]:6.3f} {m[3]:6.3f} | {m[4]:14.3f} {m[5]:6.3f} {m[6]:6.2f} | {m[7]:10.3f} | {m[8]:7.1f}")


if __name__ == "__main__":
    main()
