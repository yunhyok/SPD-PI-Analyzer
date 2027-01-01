"""Experiment D: replay of the program's stop rule, pass limits and triangle budget on marking variants.

python ana_mark.py board,board,... variant,variant,... [level=8]

For every variant the program's own rule is replayed on the variant's sequence of meshes and changes, for
(2 %, limit) and (0.5 %, limit) with several pass limits, with the triangle budget of the program. Reported over the
boards: how the runs end, the cells at the end relative to the start, and the errors at the end (band, against the
deep reference): median over boards of self |Z| P90 and of the Frobenius maximum.
"""
import sys

import numpy as np

import ana
import h

names = sys.argv[1].split(",")
keys = sys.argv[2].split(",")
level = int(sys.argv[3]) if len(sys.argv) > 3 else 8
data = {}
for name in names:
    ref, rc, hz = ana.load_ref(name, level)
    idx = ana.probe_idx(hz)
    for key in keys:
        try:
            d, r = ana.load_run(name, key)
        except FileNotFoundError:
            continue
        z, cells = d[f"z_{r}"], d[f"cells_{r}"]
        pe = ana.pass_errors(z, ref)
        data[name, key] = dict(cells=cells, change=ana.change_at(z, idx), eb=100 * ana.frob_error(z, ref), p90=np.array([e["self_mag"][1] for e in pe]), cpu=np.cumsum(d[f"cpu_{r}"]))
print("variant    tol  limit | settled limit budget data-end | cells at end / start: median max | self P90 % median max | Frobenius band max % median max | passes median | CPU s of the loop median")
for tol, limits in ((0.02, (4, 6, 8, 12)), (0.005, (8, 12, 16))):
    for key in keys:
        for limit in limits:
            n = {"settled": 0, "limit": 0, "budget": 0, "end of data": 0}
            grow, p90, eb, ps, cpu = [], [], [], [], []
            for name in names:
                if (name, key) not in data:
                    continue
                b = data[name, key]
                p, why = ana.replay(b["cells"], b["change"], tol, limit)
                n[why] += 1
                grow.append(b["cells"][p] / b["cells"][0]); p90.append(b["p90"][p]); eb.append(b["eb"][p]); ps.append(p); cpu.append(b["cpu"][p])
            if not grow:
                continue
            print(f"{key:9s} {100 * tol:4.1f}% {limit:4d}  |  {n['settled']:4d} {n['limit']:5d} {n['budget']:5d} {n['end of data']:6d}    |        {np.median(grow):5.2f} {np.max(grow):6.2f}       |   {np.median(p90):6.3f} {np.max(p90):6.3f}   |      {np.median(eb):6.2f} {np.max(eb):7.2f}       |   {np.median(ps):4.1f}   | {np.median(cpu):6.2f}")
        print()
