"""Whole program: replay of stop policies of the power loop. python ana_a3.py [board,..]

Data: out/a_<board>.npz. The power loop's own changes and cells per pass are replayed with a rule, a tolerance and a
pass limit (triangle budget of the program on); the result taken is z_both[p*]: the whole program with exactly p*
passes of BOTH loops (so GND gets p* passes too; the shipped GND loop stops after 1-2 passes by its own rule, and
GND passes change the result little: see out/ana_a_all.txt). Reference: start pitch / 8 (deepest stored), same model.
Measures as in ana_a2.py. 'over' = runs that end as settled with the measure above max(tolerance, 2 x reference resolution).
"""
import glob, pathlib, sys
import numpy as np
import ana, h
from ana_a2 import measures

names = sys.argv[1].split(",") if len(sys.argv) > 1 else sorted(pathlib.Path(p).stem[2:] for p in glob.glob(str(h.OUT / "a_*.npz")))
KEYS = ("p90", "away", "low", "trel", "band")
B = {}
for name in names:
    d = np.load(h.OUT / f"a_{name}.npz")
    lv = sorted(int(k[3:]) for k in d.files if k.startswith("ref") and not k.endswith("_cells"))
    ref, hz = d[f"ref{lv[-1]}"], d["hz"]
    near = np.zeros(len(hz), bool)
    for i in range(ref.shape[1]):
        for k, s, _ in ana.extrema(abs(ref[:, i, i])):
            near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True
    res = measures(d[f"ref{lv[-2]}"], ref, hz, near)
    P = len(d["z_both"]) - 1
    sel = (d["hist_series"] == "both") & (d["hist_p"] == P) & (d["hist_loop"] != "GND")
    order = np.argsort(d["hist_step"][sel])
    cells, change = d["hist_cells"][sel][order], d["hist_change"][sel][order]
    assert len(cells) == P + 1, (name, len(cells))
    m = [measures(z, ref, hz, near) for z in d["z_both"]]
    B[name] = dict(cells=cells, change=change, m=m, res=res, total=d["cells_both"].sum(axis=1))
print(f"{len(B)} boards: " + " ".join(B))
print("rule          tol  limit | settled limit budget | cells (power+GND) end/start median max | error at end %, median (max):  p90            away             low            trel            band      | settled runs over tolerance: p90 away low trel | boards at the limit")
for tol, limit in ((0.02, 4), (0.02, 6), (0.02, 8), (0.01, 8), (0.005, 8)):
    for rule in ("program", "one", "extrapolated", "two_extrapolated"):
        n = {"settled": 0, "limit": 0, "budget": 0, "end of data": 0}
        grow, errs, over, lim = [], [], np.zeros(4, int), []
        for name, b in B.items():
            p, why = ana.replay(b["cells"], b["change"], tol, limit, rule)
            n[why] += 1
            grow.append(b["total"][p] / b["total"][0])
            errs.append([100 * b["m"][p][k] for k in KEYS])
            if why == "settled":
                for j, k in enumerate(KEYS[:4]):
                    over[j] += b["m"][p][k] > max(tol, 2 * b["res"][k])
            else:
                lim.append(name)
        errs = np.array(errs)
        print(f"{rule:13s} {100 * tol:3.1f}% {limit:3d}  |  {n['settled']:4d} {n['limit']:5d} {n['budget'] + n['end of data']:5d}   |          {np.median(grow):5.2f} {np.max(grow):6.2f}               |                       "
              + "  ".join(f"{np.nanmedian(errs[:, c]):6.3f} ({np.nanmax(errs[:, c]):6.2f})" for c in range(5)) + f" |        {over[0]:2d} {over[1]:3d} {over[2]:3d} {over[3]:3d}           | " + " ".join(lim))
    print()
