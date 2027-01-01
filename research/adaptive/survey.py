"""Start meshes of all candidate boards: rails, ports, cells, and what the shipped modes do."""
import sys, time
import numpy as np
import h, boards, vb
names = sys.argv[1].split(",") if len(sys.argv) > 1 else [*boards.ALL, *vb.ALL]
for name in names:
    try:
        case = h.load(name)
    except Exception as exc:
        print(name, "FAILED", exc); continue
    hz = h.sweep(case, 61)
    row = [f"{name:10s} band {case.band[1]:.0e} ports {len(case.circuit.ports)} parts {len(case.circuit.parts)} rails {[ (j.name, len(j.ports)) for j in case.jobs]}"]
    for mode in ("adaptive", "fine"):
        t = time.process_time()
        try:
            r, hist, sec = h.full(case, hz, mode=mode)
        except Exception as exc:
            row.append(f"{mode} FAILED {exc}"); continue
        start = {k: next(x[2] for x in hist if x[0] == k) for k in dict.fromkeys(x[0] for x in hist)}
        line = [d for d in r.details if d.startswith("적응형 메시")]
        row.append(f"{mode}: start {start} end {h.cells(r)} {sec:.1f}s warned={any('세분화 한도' in w for w in r.warnings)} {line[0].split('목표 변화')[1] if line else ''}")
    print(" | ".join(row), flush=True)
