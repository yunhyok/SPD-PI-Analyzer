"""Post-hoc selection rule for a global step: estimate (own slope, pass 1, max over the six probes) against
change/growth of pass 1. python sel_rule.py board,..   Output: which boards the rule selects, and what the global
step (g_071) did on each at equal triangles (ratio to the program's loop, away / band max / p90 at 2x and 4x).
"""
import glob, pathlib, sys
import numpy as np
import ana, h

C, ER, C0 = 0.037, 4.0, 299792458.0
for name in sys.argv[1].split(","):
    case = h.load(name)
    graph = h.graph_at(case, case.jobs[0], {})
    area = np.concatenate([0.5 * abs((m[0][m[1][:, 1]] - m[0][m[1][:, 0]])[:, 0] * (m[0][m[1][:, 2]] - m[0][m[1][:, 0]])[:, 1]
                                       - (m[0][m[1][:, 1]] - m[0][m[1][:, 0]])[:, 1] * (m[0][m[1][:, 2]] - m[0][m[1][:, 0]])[:, 0]) for m in graph.meshes])
    hh = np.sqrt(2 * np.sum(area * area) / np.sum(area))
    d, r = ana.load_run(name, "cur")
    z, cells = d[f"z_{r}"], d[f"cells_{r}"]
    lv = sorted(int(pathlib.Path(q).stem.split("_")[-2]) for q in glob.glob(str(h.OUT / f"rref_{name}_*_4.npz")))
    _, _, hz = ana.load_ref(name, lv[-1])
    idx = np.array(ana.probe_idx(hz))
    change = ana.change_at(z, idx)
    uq, first, back = np.unique(np.round(np.log(hz), 9), return_index=True, return_inverse=True)
    slope = (np.linalg.norm(np.gradient(z[1][first], uq, axis=0), axis=(1, 2)) / np.linalg.norm(z[1][first], axis=(1, 2)))[back]
    k = 2 * np.pi * hz * np.sqrt(ER) / C0
    est = (C * (k * hh) ** 2 * slope)[idx].max()
    cg = change[1] / min(1.0, cells[1] / cells[0] - 1)
    print(f"{name:9s} estimate {100 * est:6.2f} %  change/growth of pass 1 {100 * cg:6.2f} %  ratio {est / cg:6.2f}  -> {'GLOBAL STEP' if est > cg else 'keep'}")
