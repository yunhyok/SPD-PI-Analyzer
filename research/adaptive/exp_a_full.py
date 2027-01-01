"""Experiment A (task 3a, whole program): passes 0..P at a fixed count, against deep references.

python exp_a_full.py board[,board...] [P=8] [points=361] [levels=2,4,8] [refpasses=4] [deep=6]

Saved per board in out/a_<board>.npz:
  hz
  z_both[p]   both loops with exactly p passes (MODES = (0.0, p), triangle budget lifted)
  z_rail[p]   power loop with p passes, GND with `deep` passes
  z_gnd[p]    GND loop with p passes, power with `deep` passes
  cells_*[p]  (power, GND) triangles
  hist_*      what each loop reported: (series, p, loop, step, cells, change)
  ref<k>      start pitch / k, grid cap lifted, floor 5 um, `refpasses` indicator passes of both loops
  z_adaptive, z_fine   the shipped modes as they are (budget on)
The references share the model, the contact rule and the code with what is tested: they measure
discretisation error only.
"""
import inspect
import sys

import numpy as np

import h
from h import adapt, mesh

names = sys.argv[1].split(",")
P = int(sys.argv[2]) if len(sys.argv) > 2 else 8
points = int(sys.argv[3]) if len(sys.argv) > 3 else 361
levels = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [2, 4, 8]
refpasses = int(sys.argv[5]) if len(sys.argv) > 5 else 4
deep = int(sys.argv[6]) if len(sys.argv) > 6 else 6


def uncapped():
    """No cap of 30,000 grid points per outline, for the references only."""
    src = inspect.getsource(h.TRI0).replace("/ 30000), max(xmax - xmin, ymax - ymin) / 30000)", "/ 40000000), 0)")
    assert "40000000" in src
    ns = dict(mesh.__dict__)
    exec(compile(src, "<triangulate without cap>", "exec"), ns)
    return ns["triangulate"]


def last_changes(history):
    loops = list(dict.fromkeys(x[0] for x in history))
    return {k: [x for x in history if x[0] == k][-1] for k in loops}


for name in names:
    case = h.load(name)
    hz = h.sweep(case, points)
    out = {"hz": hz}
    rows = []
    # The shipped modes first, with the budget as it is.
    for mode in ("adaptive", "fine"):
        r, history, seconds = h.full(case, hz, mode=mode)
        out[f"z_{mode}"] = r.z
        out[f"cells_{mode}"] = np.array(h.cells(r))
        out[f"cpu_{mode}"] = seconds
        out[f"warned_{mode}"] = any("세분화 한도" in w for w in r.warnings)
        rows += [(mode, -1, k, s, c, np.nan if ch is None else ch) for k, s, c, ch in history]
        print(
            f"{name:9s} {mode:8s} cells {h.cells(r)} {seconds:5.1f}s "
            + " ".join(f"{k}:{'-' if v[3] is None else f'{100 * v[3]:.3f}%'}@{v[1]}" for k, v in last_changes(history).items())
            + f" {h.flags(r)}",
            flush=True,
        )
    h.lift_budget()
    try:
        for series, spec in (("both", lambda p: ((0.0, p), (0.0, p))), ("rail", lambda p: ((0.0, p), (0.0, deep))), ("gnd", lambda p: ((0.0, deep), (0.0, p)))):
            zs, cells, cpu = [], [], []
            for p in range(P + 1):
                rail, gnd = spec(p)
                r, history, seconds = h.full(case, hz, spec=(0.0, 1), rail=rail, gnd=gnd)
                zs.append(r.z)
                cells.append(h.cells(r))
                cpu.append(seconds)
                rows += [(series, p, k, s, c, np.nan if ch is None else ch) for k, s, c, ch in history]
                extra = [w for w in h.flags(r) if "세분화 한도" not in w]
                print(
                    f"{name:9s} {series:5s} p={p} cells {cells[-1][0]:7,}+{cells[-1][1]:7,} {seconds:6.1f}s last "
                    + " ".join(f"{k}:{'-' if v[3] is None else f'{100 * v[3]:.3f}%'}@{v[1]}" for k, v in last_changes(history).items())
                    + (f" | {extra}" if extra else ""),
                    flush=True,
                )
            out[f"z_{series}"] = np.array(zs)
            out[f"cells_{series}"] = np.array(cells)
            out[f"cpu_{series}"] = np.array(cpu)
        # References: finer start, deeper floor, no cap.
        tri = uncapped()
        keep_floor = adapt.FLOOR, adapt.bisect.__defaults__
        adapt.FLOOR = 5e-6
        adapt.bisect.__defaults__ = (5e-6,)
        h.TRI0, old = tri, h.TRI0
        try:
            for k in levels:
                r, history, seconds = h.full(case, hz, spec=(0.0, refpasses), scale=1.0 / k)
                out[f"ref{k}"] = r.z
                out[f"ref{k}_cells"] = np.array(h.cells(r))
                extra = [w for w in h.flags(r) if "세분화 한도" not in w]
                print(f"{name:9s} ref{k} cells {h.cells(r)} {seconds:.1f}s {extra}", flush=True)
        finally:
            h.TRI0 = old
            adapt.FLOOR, adapt.bisect.__defaults__ = keep_floor
    finally:
        h.restore_budget()
    out["hist_series"] = np.array([r[0] for r in rows])
    out["hist_p"] = np.array([r[1] for r in rows])
    out["hist_loop"] = np.array([r[2] for r in rows])
    out["hist_step"] = np.array([r[3] for r in rows])
    out["hist_cells"] = np.array([r[4] for r in rows])
    out["hist_change"] = np.array([r[5] for r in rows])
    np.savez(h.OUT / f"a_{name}.npz", **out)
    if len(levels) > 1:
        a, b = out[f"ref{levels[-1]}"], out[f"ref{levels[-2]}"]
        e = h.errors(b, a)
        print(f"{name:9s} ref{levels[-2]} against ref{levels[-1]}: self |Z| med/P90/max % {h.fmt(e['self_mag'])}" + (f" | transfer {h.fmt(e['trans'])}" if "trans" in e else ""), flush=True)

import resource

print(f"max RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MiB", flush=True)
