"""The band response through reduce.project against sparse direct solves, on start and refined meshes."""
import sys, time
import numpy as np
import h, rail
for name in sys.argv[1].split(","):
    case = h.load(name)
    hz = h.sweep(case, 361)
    pick = np.unique(np.r_[np.arange(0, 361, 24), 360, 359, 350, 340])
    for job in case.jobs:
        graphs = {}
        hist = h.rail_loop(case, job, 5, budget=None, on_graph=lambda s, g: graphs.__setitem__(s, g))
        for s in (0, 5):
            t = time.process_time(); z, warned = rail.zsweep(graphs[s], hz, case.circuit); t1 = time.process_time() - t
            t = time.process_time(); zd = h.zband(graphs[s], hz[pick], case.circuit); t2 = (time.process_time() - t) / len(pick) * len(hz)
            e = abs(z[pick] - zd) / np.sqrt(abs(np.einsum('fii->fi', zd))[:, :, None] * abs(np.einsum('fii->fi', zd))[:, None, :])
            print(f"{name:9s} {job.name} pass {s} cells {hist[s].cells:6d}: ROM {t1:.2f}s (361 direct would take {t2:.1f}s) max |dZij|/sqrt(ZiiZjj) at {len(pick)} points {e.max():.1e} warned {warned}", flush=True)
