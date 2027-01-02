"""Is the structured-grid reference right? Two sheets against the analytic cavity series.

python t01_reference_check.py  ->  out/t01_reference_check.txt
"""
import sys
import time

import numpy as np

import boards
from exact25d import MU, REQ, Model, cavity_series, slab

LAND = 40e-6
H = LAND / REQ  # 201.49 um
W, HH = 200 * H, 150 * H
PORTS = [(40 * H, 45 * H), (144 * H, 104 * H)]


def board(gap=0.1e-3):
    return dict(
        layers=[("P", 18e-6), ("G", 18e-6)],
        gaps=[gap],
        sheets=[("P", 0, [(0, 0, W, HH)], []), ("G", 1, [(0, 0, W, HH)], [])],
        ports=[(x, y, 0, 1) for x, y in PORTS],
    )


def rel(a, b):
    return abs(a - b) / np.sqrt(abs(np.einsum("fii->fi", b))[:, :, None] * abs(np.einsum("fii->fi", b))[:, None, :])


if __name__ == "__main__":
    out = open("out/t01_reference_check.txt", "w")

    def say(*a):
        print(*a)
        print(*a, file=out, flush=True)

    hz = np.geomspace(1e5, 3e9, 61)
    b = board()
    t = time.time()
    zs = cavity_series(W, HH, 0.1e-3, PORTS, hz, LAND)
    say(f"series {time.time() - t:.1f} s")
    t = time.time()
    m = Model(b, H)
    z1 = m.solve(hz)
    say(f"grid h = {H * 1e6:.2f} um, {m.ndof} dofs, {time.time() - t:.1f} s")
    e = rel(z1, zs)
    say(f"grid h against series: |dZij|/sqrt(ZiiZjj) median {np.median(e):.2e} P90 {np.percentile(e, 90):.2e} max {e.max():.2e}")
    d = abs(abs(z1[:, 0, 0]) / abs(zs[:, 0, 0]) - 1)
    say(f"   |Z11| relative: median {np.median(d):.2e} max {d.max():.2e} at {hz[d.argmax()]:.3e} Hz")
    # Half pitch with the analytic correction of the self term: the node is then a land of 0.5 * LAND.
    t = time.time()
    sub = np.arange(0, len(hz), 4)
    m2 = Model(b, H / 2)
    z2 = m2.solve(hz[sub])
    w = 2 * np.pi * hz[sub]
    zsq = 1j * w * MU * 0.1e-3 + 2 * slab(w, 5.8e7, 18e-6)[0]
    z2c = z2 + (zsq * np.log(0.5) / (2 * np.pi))[:, None, None] * np.eye(2)
    say(f"grid h/2: {m2.ndof} dofs, {time.time() - t:.1f} s")
    e2 = rel(z2c, zs[sub])
    say(f"grid h/2 (self term corrected to the land) against series: median {np.median(e2):.2e} max {e2.max():.2e}")
    e3 = rel(z1[sub], z2c)
    say(f"grid h against grid h/2 corrected: median {np.median(e3):.2e} max {e3.max():.2e}")
    # Low-frequency values: capacitance and loop inductance of port 1.
    c_exact = 8.8541878128e-12 * 4 * W * HH / 0.1e-3
    say(f"C from Z11 at 100 kHz: grid {-1 / (2 * np.pi * hz[0] * z1[0, 0, 0].imag):.6e} F, series {-1 / (2 * np.pi * hz[0] * zs[0, 0, 0].imag):.6e} F, eps A / d {c_exact:.6e} F")
    for f in (1e7, 3e7):
        k = abs(hz - f).argmin()
        wk = 2 * np.pi * hz[k]
        for name, z in (("grid", z1), ("series", zs)):
            ind = (z[k, 0, 0].imag + 1 / (wk * c_exact)) / wk
            say(f"   {hz[k]:.3e} Hz {name}: L11 = {ind * 1e12:.3f} pH, R11 = {z[k, 0, 0].real * 1e3:.4f} mohm")
    np.savez("out/t01_reference_check.npz", hz=hz, grid=z1, series=zs)
