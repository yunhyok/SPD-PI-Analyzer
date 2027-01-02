"""Boards with the GND pin beside the power pin, program against the exact modal solution: python pins_apart.py TREE [TREE ..]"""
import os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
M = HERE + "/modal"
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, M)
trees = {os.path.basename(t): os.path.abspath(t) for t in sys.argv[1:]}
here = os.getcwd()
os.chdir(M)
import numpy as np, own3, pins
from mk import meas, package
from concurrent.futures import ProcessPoolExecutor
hz = own3.hz
CACHE = HERE + "/own/exact_pins.npz"
def ref(name): return own3.ref(own3.B[name], hz)
def prog(item):
    label, tree = item
    got = package(tree, own3.B, hz, os.path.join(tempfile.mkdtemp(), f"got_{label}.npz"), os.environ.get("MESH", "adaptive"))
    return {k: got[k] for k in got.files}
if __name__ == "__main__":
    with ProcessPoolExecutor(3) as pool:
        if not os.path.exists(CACHE):
            np.savez(CACHE, **dict(zip(own3.B, pool.map(ref, own3.B))))
        got = dict(zip(trees, pool.map(prog, trees.items())))
    exact = np.load(CACHE)
    for name in own3.B:
        r = exact[name]; m = meas(r, r, hz)
        print(f"{name:12s} exact {'':92s} R {m[1][0]:7.3f} L {m[1][1]:7.1f}")
        for k in trees:
            if name not in got[k]: print(f"{'':12s} {k} -"); continue
            m = meas(got[k][name], r, hz); s = "  ".join(" ".join(f"{a:6.2f}/{p:5.0f}" for a, p in m[0][i:i + 4]) for i in (0, 4))
            print(f"{'':12s} {k:5s} {s}  R {m[1][0]:7.3f} L {m[1][1]:7.1f}")
