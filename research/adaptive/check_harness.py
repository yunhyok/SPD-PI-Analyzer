"""The harness against the program: the same meshes, the same reported changes, the same impedance.

python check_harness.py board[,board...]
"""
import sys
import time

import numpy as np

import h
from h import red

for name in sys.argv[1].split(","):
    case = h.load(name)
    band = h.solver_band(*case.band)
    models = {k: m.impedance(band) for k, m in case.circuit.models.items()}
    for job in case.jobs:
        seen = []
        t = time.process_time()
        graph, info = red.refined(job, band, models, 0.0, 6, 1, note=lambda s, c, ch: seen.append((s, c, ch)))
        t1 = time.process_time() - t
        t = time.process_time()
        mine = h.rail_loop(case, job, 6)
        t2 = time.process_time() - t
        same = len(seen) == len(mine) and all(
            a[1] == b.cells and (a[2] is None) == (b.change is None) and (a[2] is None or abs(a[2] - b.change) <= 1e-12 * abs(a[2]))
            for a, b in zip(seen, mine)
        )
        # Rail.z against _probe on the last mesh at the program's probes.
        f = band[h.probe_indices(band, red.PROBES)]
        local = {k: m.impedance(f) for k, m in case.circuit.models.items()}
        z0 = red._probe(graph, f, local, 1, red.halted)[2]
        g2 = h.graph_at(case, job, mine[-1].seeds)
        t = time.process_time()
        z1 = h.zband(g2, f, case.circuit)
        t3 = time.process_time() - t
        dz = np.abs(z1 - z0).max() / np.abs(z0).max()
        print(
            f"{name:9s} rail {job.name} ports {len(job.ports)} | program: passes {info[0]} cells {[s[1] for s in seen]} "
            f"changes% {[None if s[2] is None else round(100 * s[2], 3) for s in seen]} ({t1:.1f}s) | harness identical: {same} ({t2:.1f}s) "
            f"| Rail.z vs _probe max rel diff {dz:.1e} ({t3 / len(f) * 1e3:.0f} ms per frequency at {mine[-1].cells} cells)",
            flush=True,
        )
