"""Is the error that the stop rule misses the dispersion (phase) error of the lumped-mass P1 element?

python ana_disp.py board,board,... [key=cur]

A priori estimate of the error of Z at frequency f on a mesh of bulk size h (nothing but the start pitch and the
slope of the response are needed):
      shift(f) = C (k(f) h)^2,  C = 0.037  (measured for the program's triangulation in disp.py; 1D theory 1/24 = 0.0417)
      est(f)   = shift(f) * || dZ / d ln f ||_F / || Z ||_F
k = 2 pi f sqrt(er) / c0 with er = 4 (all boards of this track), h = sqrt(2 * mean face area) of the START mesh
(area-weighted over the sheets), slope by differences on the deepest reference sweep.
Compared with the measured error (against the deepest reference, Frobenius norm of the stop rule) at the six probes.
The slope is under-resolved at sharp peaks (sweep step about 2.9 %), so only the probes and the 'away' points are used.
"""
import glob, pathlib, sys
import numpy as np
import ana, h

C, ER, C0 = 0.037, 4.0, 299792458.0
names = sys.argv[1].split(",")
key = sys.argv[2] if len(sys.argv) > 2 else "cur"
rows = []
print("board      h um  lambda/h top | top probe: slope  est %  | measured error % at the top probe, pass 0 1 2 3 4 .. last            | change % read by the rule at passes 1..4      | all probes, pass 2: max measured / max est")
for name in names:
    case = h.load(name)
    job = case.jobs[0]
    graph = h.graph_at(case, job, {})
    area = np.concatenate([0.5 * abs((m[0][m[1][:, 1]] - m[0][m[1][:, 0]])[:, 0] * (m[0][m[1][:, 2]] - m[0][m[1][:, 0]])[:, 1]
                                       - (m[0][m[1][:, 1]] - m[0][m[1][:, 0]])[:, 1] * (m[0][m[1][:, 2]] - m[0][m[1][:, 0]])[:, 0]) for m in graph.meshes])
    hh = np.sqrt(2 * np.sum(area * area) / np.sum(area))  # area-weighted mean face area
    lv = sorted(int(pathlib.Path(q).stem.split("_")[-2]) for q in glob.glob(str(h.OUT / f"rref_{name}_*_4.npz")))
    ref, rc, hz = ana.load_ref(name, lv[-1])
    d, r = ana.load_run(name, key)
    z, cells = d[f"z_{r}"], d[f"cells_{r}"]
    idx = np.array(ana.probe_idx(hz))
    change = ana.change_at(z, idx)
    # A probe can coincide with a sweep point (to rounding): differences on the distinct frequencies only.
    uq, first, back = np.unique(np.round(np.log(hz), 9), return_index=True, return_inverse=True)
    slope = (np.linalg.norm(np.gradient(ref[first], uq, axis=0), axis=(1, 2)) / np.linalg.norm(ref[first], axis=(1, 2)))[back]
    k = 2 * np.pi * hz * np.sqrt(ER) / C0
    est = C * (k * hh) ** 2 * slope
    e = np.array([np.linalg.norm(zp - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2)) for zp in z])
    top = idx[np.argmax(hz[idx])]
    ps = [p for p in (0, 1, 2, 3, 4) if p < len(cells)] + [len(cells) - 1]
    rows.append((name, est[top], e[:, top], est[idx].max(), e[:, idx].max(axis=1), change, cells))
    print(f"{name:9s} {hh*1e6:6.0f}   {2*np.pi/(k[-1]*hh):6.1f}     |      {slope[top]:6.1f} {100*est[top]:7.3f}  |   " + " ".join(f"{100*e[p, top]:6.3f}" for p in ps) + f"  (cells {cells[0]} -> {cells[-1]})"
          + "  | " + " ".join(f"{100*change[p]:6.3f}" for p in range(1, min(5, len(cells)))) + f"  |  {100*e[2, idx].max():6.3f} / {100*est[idx].max():6.3f} = {e[2, idx].max()/est[idx].max():5.2f}")
print("\nratio measured error at the top probe / estimate, per pass (median, min, max over boards):")
for p in range(0, 7):
    q = np.array([r[2][p] / r[1] for r in rows if p < len(r[2])])
    print(f"  pass {p}: n={len(q):2d} median {np.median(q):5.2f}  min {q.min():5.2f}  max {q.max():5.2f}")
print("ratio measured error at the top probe / change read by the rule (six probes), per pass:")
for p in range(1, 7):
    q = np.array([r[2][p] / r[5][p] for r in rows if p < len(r[2])])
    print(f"  pass {p}: n={len(q):2d} median {np.median(q):5.2f}  min {q.min():5.2f}  max {q.max():5.2f}")
print("ratio max measured error over the six probes / max(change / growth, max estimate over the six probes), per pass:")
for p in range(1, 7):
    q = []
    for r in rows:
        if p < len(r[4]):
            g = min(1.0, r[6][p] / r[6][p - 1] - 1)
            q.append(r[4][p] / max(r[5][p] / g, r[3]))
    q = np.array(q)
    print(f"  pass {p}: n={len(q):2d} median {np.median(q):5.2f}  min {q.min():5.2f}  max {q.max():5.2f}")
print("same with change / growth alone (the extrapolation the program's rule contains):")
for p in range(1, 7):
    q = []
    for r in rows:
        if p < len(r[4]):
            g = min(1.0, r[6][p] / r[6][p - 1] - 1)
            q.append(r[4][p] / (r[5][p] / g))
    q = np.array(q)
    print(f"  pass {p}: n={len(q):2d} median {np.median(q):5.2f}  min {q.min():5.2f}  max {q.max():5.2f}")
