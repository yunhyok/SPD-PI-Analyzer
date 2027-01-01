"""Mesh-independent reference for the transfer impedances of the plain rectangular cavities (boards cavity, cavlow, cav3).

The rail model of the program on one rectangular sheet a x b with open edges is
    -div(y grad v) + s v = I delta(x - x_j),   y = sheet admittance per square,  s = j w C' (1 - j tan d),
with y(w) and s(w) taken from the program's own graph (reduce.admittance of the sheet key over r, and the sum of
its capacitance stamps over the area). Expanding in cos(m pi x / a) and solving the ordinary equation in y in
closed form gives, for two points with different y,
    Zij = sum_m  d_m / (a y G_m)  cos(m pi x_i / a) cos(m pi x_j / a)  cosh(G_m y_<) cosh(G_m (b - y_>)) / sinh(G_m b),
    G_m = sqrt(s / y + (m pi / a)^2),   d_0 = 1, d_m = 2.
The terms fall like exp(-G_m |y_i - y_j|). A transfer impedance does not depend on how the ports are attached,
so this is an exact value of the model for Zij (i != j), independent of any mesh and of the contact rule.

python cavity_exact.py board      -> out/exact_<board>.npz (hz, z[f, i, j] with nan on the diagonal)
"""
import sys

import numpy as np

import h
from h import red


SITES = {"cavity": [(2, 10), (29, 6)], "cavlow": [(2, 10), (29, 6)], "cav3": [(5, 7), (31, 22), (52, 40)]}


def exact(case, hz, terms=4000):
    job = case.jobs[0]
    graph = h.graph_at(case, job, {})
    (points, faces, cot, fraction, ids, key, r, _), = graph.meshes
    a, b = np.ptp(points[:, 0]), np.ptp(points[:, 1])
    x0, y0 = points[:, 0].min(), points[:, 1].min()
    (ckey, rows), = [(k, v) for k, v in graph.edges.items() if k[0] == "cap"]
    rows = np.asarray(rows, float)
    cap = rows[rows[:, 1] == 0, 2].sum() / (a * b)
    assert np.allclose(fraction, 1.0)
    # Port positions as the board defines them (boards.py), relative to the corner of the plate.
    xy = np.array(SITES[case.name], float) * 1e-3
    assert abs(x0) < 1e-9 and abs(y0) < 1e-9
    n = len(xy)
    jw = 2j * np.pi * hz
    y = red.admittance(key, jw, {}) / r
    s = red.admittance(ckey, jw, {}) * cap
    m = np.arange(terms)[:, None]
    dm = np.where(m == 0, 1.0, 2.0)
    G = np.sqrt(s / y + (m * np.pi / a) ** 2)  # [m, f], principal root: positive real part
    z = np.full((len(hz), n, n), np.nan, complex)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            lo, hi = sorted((xy[i, 1], xy[j, 1]))
            assert hi - lo > 1e-4, "ports at the same y: use the expansion in the other direction"
            # cosh(G lo) cosh(G (b - hi)) / sinh(G b) without overflow
            e = np.exp(-G * (hi - lo)) + np.exp(-G * (hi + lo)) + np.exp(-G * (2 * b - hi - lo)) + np.exp(-G * (2 * b - hi + lo))
            kern = e / (2 * (1 - np.exp(-2 * G * b)))
            term = dm / (a * y * G) * np.cos(m * np.pi * xy[i, 0] / a) * np.cos(m * np.pi * xy[j, 0] / a) * kern
            z[:, i, j] = term.sum(axis=0)
            tail = abs(term[-50:]).sum(axis=0).max() / abs(z[:, i, j]).min()
            assert tail < 1e-9, tail
    return z, dict(a=a, b=b, cap=cap, r=r, key=key, xy=xy)


if __name__ == "__main__":
    name = sys.argv[1]
    case = h.load(name)
    hz = h.sweep(case, 361, probes=True)
    z, info = exact(case, hz)
    np.savez(h.OUT / f"exact_{name}.npz", hz=hz, z=z)
    print(name, {k: (v if not isinstance(v, np.ndarray) else v.round(6).tolist()) for k, v in info.items()})
    # Against the start mesh (direct solves at 40 frequencies), transfer entries only.
    graph = h.graph_at(case, case.jobs[0], {})
    pick = np.unique(np.r_[np.arange(0, len(hz), 9), len(hz) - 1])
    zd = h.zband(graph, hz[pick], case.circuit)
    off = ~np.eye(z.shape[1], dtype=bool)
    e = abs(zd[:, off] - z[pick][:, off]) / abs(z[pick][:, off])
    print(f"start mesh {graph.cells} cells against the series, |dZij|/|Zij| at {len(pick)} frequencies: below 100 MHz max {100 * e[hz[pick] < 1e8].max():.4f}%  median {100 * np.median(e):.4f}%  max {100 * e.max():.2f}% at {hz[pick][np.argmax(e.max(axis=1))] / 1e9:.3f} GHz")
