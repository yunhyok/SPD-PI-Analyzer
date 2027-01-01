"""Cost of a pass: mesh + probe solves against reduced model + band sweep. python cost.py board[,..] variant[,..]

From out/r_<board>_<variant>.npz: cpu_r[p] = CPU seconds of mesh generation and probe solves of pass p (single thread),
rom_r[p] = CPU seconds of the program's reduced model (reduce.project) and the sweep on mesh p, nprobe = probes read.
"""
import sys
import numpy as np
import ana, h
for name in sys.argv[1].split(","):
    for key in sys.argv[2].split(","):
        try:
            d, r = ana.load_run(name, key)
        except FileNotFoundError:
            continue
        cells, cpu = d[f"cells_{r}"], d[f"cpu_{r}"]
        rom = d[f"rom_{r}"] if f"rom_{r}" in d.files else None
        npb = d[f"nprobe_{r}"] if f"nprobe_{r}" in d.files else None
        print(f"{name:9s} {key:9s} cells {cells[0]:6d} -> {cells[-1]:6d} | passes {len(cells) - 1:2d} | mesh+probes s: first {cpu[0]:6.2f} last {cpu[-1]:6.2f} sum {cpu.sum():7.2f}"
              + (f" | ROM+sweep s: first {rom[0]:6.2f} last {rom[-1]:6.2f} sum {rom.sum():7.2f} | ROM/(mesh+probes) per pass median {np.median(rom / np.maximum(cpu, 1e-9)):5.2f}" if rom is not None and len(rom) == len(cpu) else "")
              + (f" | probes per pass {int(np.median(npb))}" if npb is not None else ""))
