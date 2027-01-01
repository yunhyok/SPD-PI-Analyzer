"""Candidate C (per-region gap and capacitance) bounded without writing it: in the exact 2.5D model the part of a
power sheet that faces nothing carries no current, so C applied to case (iii) must return what the package returns
for the board with that part removed (iiic).  Both are compared with the exact reference of (iii).

python run_proto.py iiic; python t07_region.py  ->  out/t07_region.txt
"""
import numpy as np

import cases
from exact25d import Model
from run_pkg import run
from t05_summary import row

if __name__ == "__main__":
    ref = np.load("out/ref_iii.npz")
    hz, exact = ref["hz"], ref["z"]
    cut = Model(cases.TODO["iiic"](), cases.H).solve(hz)
    lines = [f"exact (iiic) against exact (iii): largest |dZ| / |Z| = {abs(cut - exact).max() / abs(exact).max():.2e} (the uncovered part is inert in the 2.5D model)"]
    lines.append(row("iii: v0.4.0 adaptive", np.load("out/pkg_iii.npz")["adaptive"], exact, hz))
    lines.append(row("iiic: v0.4.0 adaptive", run("c_iiic", cases.TODO["iiic"](), hz, "adaptive")[0].z, exact, hz))
    p = np.load("out/proto_iiic.npz")
    lines.append(row("iiic: prototype modal rule", p["rule"], exact, hz))
    lines.append(row("iiic: contact form", p["contact"], exact, hz))
    with open("out/t07_region.txt", "w") as f:
        for line in lines:
            print(line)
            print(line, file=f)
