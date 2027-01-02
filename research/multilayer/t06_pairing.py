"""Candidate D (pairing across the empty part of intermediate layers) in a copy of the package.

VARIANT=variant_d python t06_pairing.py  ->  out/t06_pairing.txt
variant_d differs from v0.4.0 only in geometry.pair_planes (see `diff -r variant variant_d`).
"""
import numpy as np

import cases
from run_pkg import run
from t05_summary import row

if __name__ == "__main__":
    out = open("out/t06_pairing.txt", "w")
    for name in ("iiib", "i", "ii12", "iii", "v12", "vi"):
        r = np.load(f"out/ref_{name}.npz") if name != "i" else None
        hz = r["hz"] if r is not None else np.load("out/t02_case_i.npz")["hz"]
        ref = r["z"] if r is not None else np.load("out/t02_case_i.npz")["ref_0.0001"]
        base = np.load(f"out/pkg_{name}.npz")["adaptive"] if name != "i" else np.load("out/t02_case_i.npz")["adaptive_0.0001"]
        z = run(f"d_{name}", cases.TODO[name](), hz, "adaptive")[0].z
        for line in (
            row(f"{name}: v0.4.0 adaptive", base, ref, hz),
            row(f"{name}: candidate D", z, ref, hz),
            f"{name}: largest |Z_D - Z_v0.4.0| / |Z_v0.4.0| = {100 * abs(z - base).max() / abs(base).max():.3g} % of the largest entry; median relative change {100 * np.median(abs(z - base) / abs(base)):.3g} %",
        ):
            print(line)
            print(line, file=out, flush=True)
