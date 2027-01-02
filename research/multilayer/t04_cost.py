"""Cost of one sparse LU of the shared-unknown multilayer system (structured-grid reference) against its size.

python t04_cost.py  ->  out/t04_cost.txt
The factor is scipy's SuperLU with the ordering the package itself uses (reduce.py:67).
"""
import resource
import time

import numpy as np
from scipy.sparse.linalg import splu

import cases
from exact25d import Model


def one(label, board, h, f=1e9):
    m = Model(board, h)
    w = 2 * np.pi * f
    a = None
    for coefficient, matrix in m.system(np.array([f])):
        a = coefficient[0] * matrix if a is None else a + coefficient[0] * matrix
    keep = np.flatnonzero(m.free)
    a = a.tocsr()[keep][:, keep].tocsc()
    t = time.time()
    lu = splu(a, permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True})
    t = time.time() - t
    fill = lu.L.nnz + lu.U.nnz
    return f"{label:34s} unknowns {a.shape[0]:7d}  nnz(A) {a.nnz:8d}  nnz(L+U) {fill:9d}  fill/unknown {fill / a.shape[0]:6.1f}  factor {t:6.2f} s  factors {fill * 16 / 2**20:7.0f} MiB  peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:6.0f} MiB"


if __name__ == "__main__":
    rows = [
        one("2 sheets, 200 x 150 cells", cases.two(), cases.H),
        one("3 sheets, 200 x 150 cells", cases.sandwich(ties=cases.STITCH12), cases.H),
        one("4 sheets, 200 x 150 cells", cases.two_power(ties=cases.STITCH12), cases.H),
        one("2 sheets, 400 x 300 cells", cases.two(), cases.H / 2),
        one("3 sheets, 400 x 300 cells", cases.sandwich(ties=cases.STITCH12), cases.H / 2),
    ]
    with open("out/t04_cost.txt", "w") as f:
        for r in rows:
            print(r)
            print(r, file=f)
