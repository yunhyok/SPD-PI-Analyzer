"""Direct test of the pass limit in the shipped program: adapt.MODES["adaptive"] = (0.02, N), nothing else changed.

python exp_limit.py [board,..] [limits=4,6,8,12]

The program itself runs (api.analyze through h.full, budget as shipped, GND loop with its own criterion); only the
pass limit of the 2 % mode is another number (set in memory, the repository is not touched).
Reference: the deepest stored one of exp_a_full.py (start pitch / 8, same model and code). Measures: ana_a2.measures.
Check: limit 4 must reproduce the stored shipped "adaptive" run.
Saved: out/lim_<board>.npz
"""
import glob, pathlib, sys
import numpy as np
import ana, h
from ana_a2 import measures

names = sys.argv[1].split(",") if len(sys.argv) > 1 else sorted(pathlib.Path(p).stem[2:] for p in glob.glob(str(h.OUT / "a_*.npz")))
limits = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [4, 6, 8, 12]
MEAS = ("p90", "away", "low", "trel", "band")
rows = []
for name in names:
    d = np.load(h.OUT / f"a_{name}.npz")
    lv = sorted(int(k[3:]) for k in d.files if k.startswith("ref") and not k.endswith("_cells"))
    ref, hz = d[f"ref{lv[-1]}"], d["hz"]
    near = np.zeros(len(hz), bool)
    for i in range(ref.shape[1]):
        for k, s, _ in ana.extrema(abs(ref[:, i, i])):
            near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True
    res = measures(d[f"ref{lv[-2]}"], ref, hz, near)
    case = h.load(name)
    assert np.allclose(h.sweep(case, len(hz)), hz)
    start = d["cells_both"][0].sum()
    out = {"hz": hz}
    for n in limits:
        r, history, seconds = h.full(case, hz, spec=(0.02, n))
        warned = any("세분화 한도" in w for w in r.warnings)
        cells = np.array(h.cells(r))
        steps = {}
        for k, s, c, ch in history:
            steps[k] = (s, ch)
        if n == 4:
            same = abs(r.z - d["z_adaptive"]).max() / abs(d["z_adaptive"]).max()
            assert same < 1e-9, (name, same)
        m = measures(r.z, ref, hz, near)
        out[f"z_{n}"], out[f"cells_{n}"], out[f"cpu_{n}"], out[f"warned_{n}"] = r.z, cells, seconds, warned
        rows.append((name, n, warned, cells.sum() / start, seconds, m, res, cells))
        print(f"{name:10s} limit {n:2d} {'LIMIT ' if warned else 'ok    '} cells {int(cells[0]):6d}+{int(cells[1]):6d} ({cells.sum() / start:5.2f}x) cpu {seconds:5.2f}s | " + " ".join(f"{k} {100 * m[k]:6.3f}" for k in MEAS) + " | passes/last change: " + " ".join(f"{k}:{s}@{'-' if ch is None else f'{100 * ch:.2f}%'}" for k, (s, ch) in steps.items()), flush=True)
    np.savez(h.OUT / f"lim_{name}.npz", **out)

print(f"\n{len(names)} boards; error in percent, median (max) over boards; 'over' = runs that ended as settled with the error above max(2 %, 2 x reference resolution)")
print("limit | settled limit | cells end/start: median max | CPU s: median sum | " + " | ".join(f"{k:>14s}" for k in MEAS) + " | settled over: " + " ".join(MEAS[:4]))
for n in limits:
    g = [r for r in rows if r[1] == n]
    ratio = np.array([r[3] for r in g]); cpu = np.array([r[4] for r in g])
    line = f"{n:5d} | {sum(not r[2] for r in g):7d} {sum(r[2] for r in g):5d} | {np.median(ratio):17.2f} {ratio.max():5.2f} | {np.median(cpu):12.2f} {cpu.sum():6.1f} | "
    line += " | ".join(f"{100 * np.nanmedian([r[5][k] for r in g]):6.3f} ({100 * np.nanmax([r[5][k] for r in g]):5.2f})" for k in MEAS)
    line += " | " + " ".join(f"{sum(1 for r in g if not r[2] and r[5][k] > max(0.02, 2 * r[6][k])):4d}" for k in MEAS[:4])
    line += " | at the limit: " + " ".join(r[0] for r in g if r[2])
    print(line)
