import os, sys, time
os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("OMP_NUM_THREADS","1"); sys.dont_write_bytecode=True
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from cases3 import TODO3
HERE=os.path.dirname(os.path.abspath(__file__))
def one(name):
    from cases import H
    from exact2 import Model
    t, hz = time.time(), np.geomspace(1e5, 3e9, 31)
    m = Model(TODO3[name](), H); z = m.solve(hz)
    np.savez(f"{HERE}/ref/ref_{name}.npz", hz=hz, z=z)
    return f"{name}: {m.free.sum()} unknowns, {time.time()-t:.0f} s"
if __name__=="__main__":
    todo=[n for n in (sys.argv[1:] or TODO3) if not os.path.exists(f"{HERE}/ref/ref_{n}.npz")]
    with ProcessPoolExecutor(3) as pool:
        for line in pool.map(one, todo): print(line, flush=True)
