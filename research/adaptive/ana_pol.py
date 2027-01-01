"""Policies = (marking variant, stop rule, tolerance, pass limit): how they end, what they cost, what error they leave.

python ana_pol.py board,board,... variant,variant,... [rules=program,extrapolated] [detail]

Every variant run (out/r_<board>_<variant>.npz) is a sequence of meshes with the band response of each; a stop rule
is replayed on its own changes at the six probes, with the program's triangle budget. Reference: deepest stored level.
Cost: measured CPU seconds of mesh generation + probe solves of all meshes up to the end (single thread, small boards),
and the model cost sum(cells^1.5) over those meshes relative to the start mesh (sparse LU of a planar mesh).
Errors at the end (percent): p90 = P90 of self |Z| error; away = Frobenius maximum away from resonance extrema;
low = Frobenius maximum below 1 % of the top frequency; band = Frobenius maximum over the band.
"""
import glob, pathlib, sys
import numpy as np
import ana, h

names = sys.argv[1].split(",")
keys = sys.argv[2].split(",")
rules = sys.argv[3].split(",") if len(sys.argv) > 3 else ["program", "extrapolated"]
detail = len(sys.argv) > 4
data = {}
for name in names:
    lv = sorted(int(pathlib.Path(q).stem.split("_")[-2]) for q in glob.glob(str(h.OUT / f"rref_{name}_*_4.npz")))
    ref, rc, hz = ana.load_ref(name, lv[-1])
    ref2 = ana.load_ref(name, lv[-2])[0] if len(lv) > 1 else None
    idx = ana.probe_idx(hz)
    near = np.zeros(len(hz), bool)
    for i in range(ref.shape[1]):
        for k, s, _ in ana.extrema(abs(ref[:, i, i])):
            near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True

    def meas(z):
        e = 100 * np.linalg.norm(z - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2))
        d = 100 * abs(abs(np.einsum("fii->fi", z)) / abs(np.einsum("fii->fi", ref)) - 1)
        return e.max(), e[~near].max(), e[hz < 0.01 * hz[-1]].max(), np.percentile(d, 90)

    floor = meas(ref2) if ref2 is not None else (0, 0, 0, 0)
    for key in keys:
        try:
            d, r = ana.load_run(name, key)
        except FileNotFoundError:
            continue
        z, cells = d[f"z_{r}"], d[f"cells_{r}"]
        if z.shape[1] != len(hz):
            continue
        m = np.array([meas(zp) for zp in z])
        data[name, key] = dict(cells=cells, change=ana.change_at(z, idx), m=m, cpu=np.cumsum(d[f"cpu_{r}"]), work=np.cumsum((cells / cells[0]) ** 1.5), floor=floor)

print("variant    rule          tol  limit | settled limit budget end | cells end/start med max | passes med | CPU s med | LU work med | error at end %, median (max) over boards: p90           away            low            band      | settled runs over tol: p90 away low")
for tol, limits in ((0.02, (4, 6, 8)), (0.005, (8, 12))):
    for key in keys:
        for rule in rules:
            for limit in limits:
                n = {"settled": 0, "limit": 0, "budget": 0, "end of data": 0}
                grow, ps, cpu, work, errs, over = [], [], [], [], [], np.zeros(3, int)
                for name in names:
                    if (name, key) not in data:
                        continue
                    b = data[name, key]
                    p, why = ana.replay(b["cells"], b["change"], tol, limit, rule)
                    n[why] += 1
                    grow.append(b["cells"][p] / b["cells"][0]); ps.append(p); cpu.append(b["cpu"][p]); work.append(b["work"][p])
                    errs.append(b["m"][p])
                    if why == "settled":
                        for j, col in enumerate((3, 1, 2)):
                            over[j] += b["m"][p][col] > max(100 * tol, 2 * b["floor"][col])
                if not grow:
                    continue
                errs = np.array(errs)
                print(f"{key:10s} {rule:13s} {100 * tol:3.1f}% {limit:3d}  |  {n['settled']:4d} {n['limit']:5d} {n['budget']:5d} {n['end of data']:4d}  |      {np.median(grow):5.2f} {np.max(grow):6.2f}     |   {np.median(ps):4.1f}     |  {np.median(cpu):6.2f}   |   {np.median(work):6.1f}    |                           "
                      + "  ".join(f"{np.median(errs[:, c]):6.3f} ({errs[:, c].max():6.2f})" for c in (3, 1, 2, 0)) + f" |      {over[0]:2d} {over[1]:3d} {over[2]:3d}")
        print()
