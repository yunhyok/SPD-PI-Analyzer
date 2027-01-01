"""Experiment A: mass treatment of P1 on the repository mesh and on an equilateral lattice.

Rectangular plane pair 60 x 40 mm, er = 4, three ring ports of radius 0.1 mm, top frequency 10 GHz.
Reference: analytic.impedance (exact solution of the continuous model, checked in out/check_fine.txt).
Under test: elem.Sheet = pi_analyzer.mesh.triangulate + pi_analyzer.mesh.wells (v0.4.0 start mesh and
contact rule) with the mass alpha * lumped + (1 - alpha) * consistent.

usage: expA.py LATTICE N LOSS [SCALE [MASSES]]   LATTICE square|hex, N = wavelengths/pitch at 10 GHz,
                                          LOSS fr4|low, SCALE multiplies the pitch (hex: 1.0746 = same node density),
                                          MASSES = comma-separated subset of the names in ALPHAS (one process under 3 minutes)
"""
import json
import sys
import time
from math import pi, sqrt

import numpy as np
import shapely as sh

sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/research/element")
from analytic import EPS, MU, impedance, modes, sheet_admittances  # noqa: E402
from elem import Sheet, stats  # noqa: E402

A, B, ER, FTOP = 0.060, 0.040, 4.0, 1e10
PORTS = [(0.013, 0.009, 1e-4), (0.041, 0.027, 1e-4), (0.0525, 0.0115, 1e-4)]
LOSS = {"fr4": (0.02, 1e-4), "low": (0.002, 2e-4)}
ALPHAS = {"lumped": 1.0, "consistent": 0.0, "50/50": 0.5, "5/8 lumped": 0.625, "0.55 lumped": 0.55, "0.575 lumped": 0.575}


def main(lattice, n, loss, scale=1.0, masses=None):
    began = time.time()
    alphas = {k: v for k, v in ALPHAS.items() if masses is None or k in masses.split(",")}
    tag = "" if masses is None else "_" + masses.replace("/", "-").replace(" ", "").replace(",", "+")
    lam = 1 / (FTOP * sqrt(MU * EPS * ER))
    h = scale * lam / n
    tand, d = LOSS[loss]
    sheet = Sheet(sh.box(0, 0, A, B), h, PORTS, lattice)
    pts, tri = sheet.points, sheet.faces
    e = np.linalg.norm(pts[tri] - np.roll(pts[tri], 1, axis=1), axis=2)
    result = {"lattice": lattice, "n": n, "loss": loss, "scale": scale, "pitch_mm": h * 1e3,
              "nodes": int(sheet.n), "triangles": int(len(tri)), "per_wavelength": lam / h,
              "mean_edge_mm": float(e.mean() * 1e3), "squares": sheet.squares.tolist(), "eigen": {}, "z": {}}
    print(f"== {lattice} lattice, pitch {h * 1e3:.4f} mm = lambda(10 GHz)/{lam / h:.1f}, {sheet.n} nodes, {len(tri)} triangles, "
          f"loss {loss} (tand {tand}, d {d * 1e3} mm); contact squares {np.round(sheet.squares, 4)}")
    if lattice == "square":
        # which diagonal Delaunay took in the right-angled cells
        v = pts[tri]
        edges = np.roll(v, -1, axis=1) - v
        longest = edges[np.arange(len(tri)), np.argmax(np.linalg.norm(edges, axis=2), axis=1)]
        diag = np.abs(np.abs(longest[:, 0]) - np.abs(longest[:, 1])) < 1e-9 * h
        up = (longest[diag, 0] * longest[diag, 1] > 0).mean() if diag.any() else float("nan")
        result["diag_up_share"] = float(up)
        print(f"   right-angled cells: {diag.mean() * 100:.1f}% of the triangles, diagonal '/' in {100 * up:.1f}% of them")
    exact = modes(A, B, ER, FTOP)
    fx = np.array([f for f, _, _ in exact])
    print(f"   {len(exact)} cavity modes below 10 GHz; relative error of the discrete resonance frequencies [%]")
    print("   mass          max|err|   mean err   err of the top mode   worst mode (m,n)   axis modes max   other modes max")
    axis = np.array([m == 0 or k == 0 for _, m, k in exact])
    for name, alpha in alphas.items():
        k2 = sheet.eigen(len(exact), alpha)
        fh = np.sqrt(np.maximum(k2, 0)) / (2 * pi * sqrt(MU * EPS * ER))
        err = 100 * (fh / fx - 1)
        worst = int(np.argmax(abs(err)))
        result["eigen"][name] = {"err_percent": err.tolist(), "max": float(abs(err).max()), "mean": float(err.mean())}
        print(f"   {name:11s} {abs(err).max():9.4f}  {err.mean():+9.4f}  {err[-1]:+9.4f}              "
              f"({exact[worst][1]},{exact[worst][2]}) {exact[worst][0] / 1e9:5.2f} GHz   {abs(err[axis]).max():9.4f}   {abs(err[~axis]).max():9.4f}")
    result["modes"] = [(f, m, k) for f, m, k in exact]
    bands = {"log 0.1-10 GHz (201)": np.geomspace(1e8, 1e10, 201), "linear 1-10 GHz (301)": np.linspace(1e9, 1e10, 301),
             "linear 5-10 GHz (subset)": None}
    hz = np.r_[bands["log 0.1-10 GHz (201)"], bands["linear 1-10 GHz (301)"]]
    ys, yc = sheet_admittances(hz, 18e-6, 5.8e7, d, ER, tand)
    ref = impedance(hz, A, B, PORTS, ys, yc)
    sel = {"log 0.1-10 GHz (201)": np.arange(201), "linear 1-10 GHz (301)": np.arange(201, 502),
           "linear 5-10 GHz (subset)": 201 + np.flatnonzero(bands["linear 1-10 GHz (301)"] >= 5e9)}
    for name, alpha in alphas.items():
        z = sheet.impedance(ys, yc, alpha)
        recip = np.max(abs(z - z.transpose(0, 2, 1))) / np.max(abs(z))
        passive = min(np.linalg.eigvalsh((zz + zz.conj().T) / 2).min() for zz in z)
        result["z"][name] = {"reciprocity": float(recip), "min_eig_re": float(passive)}
        for band, idx in sel.items():
            rows = {}
            for key, pairs in (("self", [(0, 0), (1, 1), (2, 2)]), ("transfer", [(1, 0), (2, 0), (2, 1)])):
                s = np.array([stats(z[idx], ref[idx], i, j) for i, j in pairs])
                rows[key] = {"median": float(np.median(s[:, 0])), "p90": float(s[:, 1].max()), "max": float(s[:, 2].max())}
            result["z"][name][band] = rows
            print(f"   {name:11s} {band:26s} |Z| error %  self: median {rows['self']['median']:.3f} P90 {rows['self']['p90']:.3f} max {rows['self']['max']:.2f}"
                  f"   transfer: median {rows['transfer']['median']:.3f} P90 {rows['transfer']['p90']:.3f} max {rows['transfer']['max']:.2f}")
        print(f"   {name:11s} reciprocity {recip:.1e}, smallest eigenvalue of Re Z {passive:.3e} ohm")
    result["seconds"] = time.time() - began
    print(f"   {result['seconds']:.0f} s")
    with open(f"/tmp/claude-0/s/861341289722/scratchpad/research/element/out/expA_{lattice}_{n}_{loss}_{scale:g}{tag}.json", "w") as f:
        json.dump(result, f)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else 1.0, sys.argv[5] if len(sys.argv) > 5 else None)
