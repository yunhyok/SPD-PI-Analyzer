"""python run_reference.py CASE [h_mm ntheta mass surface tag first last]: mlplane on a case."""
import sys, time
import numpy as np
import cases
sys.path.insert(0, cases.ROOT)

name = sys.argv[1]
h, ntheta, mass, surface, tag = (sys.argv[2:7] + ["0.5", "32", "mixed", "coupled", "ref"][len(sys.argv) - 2:])[:5]
first, last = (int(v) for v in sys.argv[7:9]) if len(sys.argv) > 8 else (0, len(cases.F))
info, began = {}, time.perf_counter()
z = cases.board(name).solve(cases.F[first:last], float(h) * 1e-3, int(ntheta), mass, surface, info=info)
seconds = time.perf_counter() - began
part = "" if (first, last) == (0, len(cases.F)) else f"_{first}_{last}"
np.savez(f"{cases.ROOT}/out/{tag}_{name}{part}.npz", f=cases.F[first:last], z=z, seconds=seconds, **{k: str(v) for k, v in info.items()})
print(f"{name} {tag}{part}: h {h} mm, ring {ntheta}, {mass}, {surface}: {info}, {seconds:.1f} s")
