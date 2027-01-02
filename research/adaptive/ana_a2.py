"""Whole program, shipped modes, with shift-robust measures. python ana_a2.py [board,..]

Data: out/a_<board>.npz (exp_a_full.py). Reference: start pitch / 8 (or the deepest stored), no grid cap, floor 5 um,
4 indicator passes of both loops; it shares model, contact rule and code with what is tested.
Measures as in ana_stop2.py (band / away / low in the Frobenius norm of the stop rule, p90 of self |Z|, resh, resf),
plus trel = P90 of |dZij| / |Zij| over all transfer entries.
"""
import glob, pathlib, sys
import numpy as np
import ana, h

names = sys.argv[1].split(",") if len(sys.argv) > 1 else sorted(pathlib.Path(p).stem[2:] for p in glob.glob(str(h.OUT / "a_*.npz")))
MEAS = ("band", "away", "low", "p90", "trel", "resh", "resf")


def measures(z, ref, hz, near):
    e = np.linalg.norm(z - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2))
    d = abs(abs(np.einsum("fii->fi", z)) / abs(np.einsum("fii->fi", ref)) - 1)
    rf, rh, _, _ = ana.resonance_errors(z, ref, hz)
    n = z.shape[1]
    off = ~np.eye(n, dtype=bool)
    t = np.percentile((abs(z - ref) / abs(ref))[:, off], 90) if n > 1 else np.nan
    return dict(band=e.max(), away=e[~near].max(), low=e[hz < 0.01 * hz[-1]].max(), p90=np.percentile(d, 90), trel=t, resh=rh / 100, resf=rf / 100)


def main():
    rows = []
    print("board      ports mode     end     power passes / last change %   GND passes / last change % | error %: " + " ".join(f"{k:>7s}" for k in MEAS) + " | reference resolution %: " + " ".join(f"{k:>6s}" for k in MEAS) + " | cells power+GND (start -> end)")
    for name in names:
        d = np.load(h.OUT / f"a_{name}.npz")
        lv = sorted(int(k[3:]) for k in d.files if k.startswith("ref") and not k.endswith("_cells"))
        ref, hz = d[f"ref{lv[-1]}"], d["hz"]
        near = np.zeros(len(hz), bool)
        for i in range(ref.shape[1]):
            for k, s, _ in ana.extrema(abs(ref[:, i, i])):
                near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True
        res = measures(d[f"ref{lv[-2]}"], ref, hz, near)
        start = d["cells_both"][0]
        for mode, tol in (("adaptive", 0.02), ("fine", 0.005)):
            m = measures(d[f"z_{mode}"], ref, hz, near)
            st = {}
            for loop in ("rail", "GND"):
                sel = (d["hist_series"] == mode) & ((d["hist_loop"] == "GND") == (loop == "GND"))
                steps, ch = d["hist_step"][sel], d["hist_change"][sel]
                st[loop] = (int(steps.max()) if len(steps) else 0, float(ch[np.argmax(steps)]) if len(steps) else np.nan)
            warned = bool(d[f"warned_{mode}"])
            rows.append((name, mode, tol, warned, m, res))
            print(f"{name:10s} {ref.shape[1]:3d}  {mode:8s} {'LIMIT ' if warned else 'ok    '}  {st['rail'][0]:2d} / {100 * st['rail'][1]:7.3f}                 {st['GND'][0]:2d} / {100 * st['GND'][1]:7.3f}              |          " + " ".join(f"{100 * m[k]:7.3f}" for k in MEAS) + " |                         " + " ".join(f"{100 * res[k]:6.3f}" for k in MEAS) + f" | {int(start[0])}+{int(start[1])} -> {int(d[f'cells_{mode}'][0])}+{int(d[f'cells_{mode}'][1])}")

    for mode, tol in (("adaptive", 0.02), ("fine", 0.005)):
        print(f"\n{mode} (tolerance {100 * tol:g} %):")
        for label, warned in (("settled", False), ("limit  ", True)):
            g = [r for r in rows if r[1] == mode and r[3] == warned]
            if not g:
                continue
            line = f"  {label} n={len(g):2d} | "
            for k in ("band", "away", "low", "p90", "trel", "resh"):
                v = np.array([r[4][k] for r in g])
                over = sum(1 for r in g if r[4][k] > max(tol, 2 * r[5][k]))
                line += f"{k}: median {100 * np.nanmedian(v):.2f} max {100 * np.nanmax(v):.2f} over tol {over} | "
            print(line)


if __name__ == "__main__":
    main()
