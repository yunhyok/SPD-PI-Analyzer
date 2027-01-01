"""Run-time form of the a priori phase-error estimate: slope from the run's own sweep, not from the reference.

python ana_disp2.py board,board,... [key=cur]

est_p(f) = 0.037 (k(f) h)^2 * ||dZ_p / d ln f||_F / ||Z_p||_F, with Z_p the band response of pass p itself (the
program has it for free on its final mesh: it is the sweep it delivers) and h the bulk size of the START mesh.
bound_p  = max(change_p / growth_p, max of est_p)      (what the program could print next to its result)
Compared with the measured error against the deepest reference (Frobenius norm of the stop rule):
   at the six probes:   max measured / max(change/growth, max est over the probes)
   away from extrema:   max measured / max(change/growth, max est over those points)
   whole band:          max measured / max(change/growth, max est over the band)
The same with the slope of the reference sweep (ana_disp.py) is printed for comparison.
"""
import glob, pathlib, sys
import numpy as np
import ana, h

C, ER, C0 = 0.037, 4.0, 299792458.0
names = sys.argv[1].split(",")
key = sys.argv[2] if len(sys.argv) > 2 else "cur"
rows = []
for name in names:
    case = h.load(name)
    graph = h.graph_at(case, case.jobs[0], {})
    area = np.concatenate([0.5 * abs((m[0][m[1][:, 1]] - m[0][m[1][:, 0]])[:, 0] * (m[0][m[1][:, 2]] - m[0][m[1][:, 0]])[:, 1]
                                       - (m[0][m[1][:, 1]] - m[0][m[1][:, 0]])[:, 1] * (m[0][m[1][:, 2]] - m[0][m[1][:, 0]])[:, 0]) for m in graph.meshes])
    hh = np.sqrt(2 * np.sum(area * area) / np.sum(area))
    lv = sorted(int(pathlib.Path(q).stem.split("_")[-2]) for q in glob.glob(str(h.OUT / f"rref_{name}_*_4.npz")))
    ref, rc, hz = ana.load_ref(name, lv[-1])
    d, r = ana.load_run(name, key)
    z, cells = d[f"z_{r}"], d[f"cells_{r}"]
    idx = np.array(ana.probe_idx(hz))
    change = ana.change_at(z, idx)
    uq, first, back = np.unique(np.round(np.log(hz), 9), return_index=True, return_inverse=True)

    def slope(zz):
        return (np.linalg.norm(np.gradient(zz[first], uq, axis=0), axis=(1, 2)) / np.linalg.norm(zz[first], axis=(1, 2)))[back]

    k = 2 * np.pi * hz * np.sqrt(ER) / C0
    near = np.zeros(len(hz), bool)
    for i in range(ref.shape[1]):
        for kk, s, _ in ana.extrema(abs(ref[:, i, i])):
            near[max(int(round(kk)) - 3, 0): int(round(kk)) + 4] = True
    e = np.array([np.linalg.norm(zp - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2)) for zp in z])
    est_ref = C * (k * hh) ** 2 * slope(ref)
    res = np.linalg.norm(ana.load_ref(name, lv[-2])[0] - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2)) if len(lv) > 1 else np.zeros(len(hz))
    for p in range(1, min(len(cells), 7)):
        est = C * (k * hh) ** 2 * slope(z[p])
        g = min(1.0, cells[p] / cells[p - 1] - 1)
        cg = change[p] / g
        rows.append(dict(name=name, p=p, cg=cg,
                         probes=(e[p, idx].max(), est[idx].max(), est_ref[idx].max(), res[idx].max()),
                         away=(e[p, ~near].max(), est[~near].max(), est_ref[~near].max(), res[~near].max()),
                         band=(e[p].max(), est.max(), est_ref.max(), res.max())))
    est1 = C * (k * hh) ** 2 * slope(z[min(2, len(cells) - 1)])
    print(f"{name:9s} h {hh * 1e6:5.0f} um | pass 2: max estimate (own slope) probes {100 * est1[idx].max():6.3f} away {100 * est1[~near].max():6.3f} band {100 * est1.max():6.3f} % | with the reference slope {100 * est_ref[idx].max():6.3f} {100 * est_ref[~near].max():6.3f} {100 * est_ref.max():6.3f} % | measured {100 * e[min(2, len(cells) - 1), idx].max():6.3f} {100 * e[min(2, len(cells) - 1), ~near].max():6.3f} {100 * e[min(2, len(cells) - 1)].max():6.3f} %")

print("\nmeasured error / bound, passes 1..6 of all boards (only cases where the measured error is above twice the reference resolution)")
print("measure  bound                                   n   median   P90    max   share above 1   share above 2")
for m in ("probes", "away", "band"):
    for label, f in (("change/growth alone", lambda r, m: r["cg"]),
                     ("max(change/growth, estimate, own slope)", lambda r, m: max(r["cg"], r[m][1])),
                     ("max(change/growth, estimate, ref slope)", lambda r, m: max(r["cg"], r[m][2])),
                     ("estimate alone, own slope", lambda r, m: r[m][1])):
        q = np.array([r[m][0] / f(r, m) for r in rows if r[m][0] > 2 * r[m][3]])
        print(f"{m:7s}  {label:38s} {len(q):3d}  {np.median(q):6.2f} {np.percentile(q, 90):6.2f} {q.max():6.2f}   {np.mean(q > 1):6.2f}          {np.mean(q > 2):6.2f}")
print("\nper pass, probes, max(change/growth, estimate with own slope): median and max of measured / bound")
for p in range(1, 7):
    q = np.array([r["probes"][0] / max(r["cg"], r["probes"][1]) for r in rows if r["p"] == p])
    print(f"  pass {p}: n={len(q):2d} median {np.median(q):5.2f} max {q.max():5.2f}")
