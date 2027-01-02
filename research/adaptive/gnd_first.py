"""First change read by the power loop and by the GND loop, shipped 'fine' mode (history in out/a_<board>.npz).

python gnd_first.py      (output: out/gnd_first_change.txt)
"""
import glob, pathlib
import numpy as np

rows = []
for p in sorted(glob.glob(str(pathlib.Path(__file__).resolve().parent / "out" / "a_*.npz"))):
    d = np.load(p)
    name = pathlib.Path(p).stem[2:]
    sel = d["hist_series"] == "fine"
    loop, step, ch = d["hist_loop"][sel], d["hist_step"][sel], d["hist_change"][sel]
    g = loop == "GND"

    def first(mask):
        m = mask & (step == 1)
        return float(ch[m][0]) if m.any() else float("nan")

    fp, fg = first(~g), first(g)
    rows.append((name, fp, fg, int(step[~g].max()), int(step[g].max())))
    print(f"{name:10s} power: first change {100 * fp:7.3f} % passes {rows[-1][3]} | GND: first change {100 * fg:6.3f} % passes {rows[-1][4]} | ratio {fp / fg:7.1f}")
r = np.array([a[1] / a[2] for a in rows])
print(f"ratio power/GND first change: min {r.min():.1f} P10 {np.percentile(r, 10):.1f} median {np.median(r):.1f} P90 {np.percentile(r, 90):.1f} max {r.max():.1f}")
print(f"first GND change %: min {100 * min(a[2] for a in rows):.3f} median {100 * np.median([a[2] for a in rows]):.3f} max {100 * max(a[2] for a in rows):.3f}")
print(f"first power change %: min {100 * min(a[1] for a in rows):.3f} median {100 * np.median([a[1] for a in rows]):.3f} max {100 * max(a[1] for a in rows):.3f}")
