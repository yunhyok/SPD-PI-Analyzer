"""Experiment C: quadratic elements (P2, scikit-fem 13.1) against P1 with the repository contact rule.

Same cavity as experiment A (60 x 40 mm, er 4, ring ports of radius 0.1 mm, top frequency 10 GHz).
P2 uses the consistent mass and a point current at a mesh vertex. Its logarithmic self term is
corrected with the same kind of rule as mesh.wells, recomputed for P2: the discrete problem on the
degrees of freedom within `reach` element sizes of the contact is solved with the surrounding ones
held at -ln(r / rho) / 2 pi, and the land potential found there is removed ("P2 + rule").

Part 1  resonance frequencies per degree of freedom
Part 2  |Z| error over the band per degree of freedom (FR4 loss)
Part 3  contact-dominated case: loop squares between two lands at 1 MHz (static kernel), for an
        isolated pair and for a pair 0.5 mm apart

usage: expC.py PART
"""
import os
import sys
import time
from math import pi, sqrt

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/literature/dl/x_skfem")
from skfem import Basis, ElementTriP2, MeshTri  # noqa: E402
from skfem.models.poisson import laplace, mass  # noqa: E402

from analytic import EPS, MU, impedance, modes, sheet_admittances  # noqa: E402
from elem import Sheet, pm, stats  # noqa: E402

A, B, ER, FTOP = 0.060, 0.040, 4.0, 1e10
PORTS = [(0.013, 0.009, 1e-4), (0.041, 0.027, 1e-4), (0.0525, 0.0115, 1e-4)]
LAM = 1 / (FTOP * sqrt(MU * EPS * ER))


class Quadratic:
    def __init__(self, polygon, h, ports, reach=2.5, lattice="square"):
        pm.LATTICE = lattice
        try:
            contacts = np.array([p[:2] for p in ports], float)
            lands = np.array([p[2] for p in ports], float)
            points, faces, _, pins = pm.triangulate(polygon, h, contacts, None, 1.25 * lands)
        finally:
            pm.LATTICE = "square"
        mesh = MeshTri(points.T.copy(), faces.T.copy())
        basis = Basis(mesh, ElementTriP2())
        self.k = laplace.assemble(basis).tocsc()
        self.m = mass.assemble(basis).tocsc()
        self.n = self.k.shape[0]
        self.xy = basis.doflocs.T
        self.pins = basis.nodal_dofs[0, pins]
        assert np.allclose(self.xy[self.pins], contacts)
        self.vertices, self.triangles = len(points), len(faces)
        self.squares = np.array([self.rule(p, rho, reach * h) for p, rho in zip(self.pins, lands)])

    def rule(self, p, rho, radius):
        d = np.linalg.norm(self.xy - self.xy[p], axis=1)
        inner = d < radius
        k = self.k.tocsr()
        touch = np.zeros(self.n, bool)
        touch[k[np.flatnonzero(inner)].indices] = True
        outer = touch & ~inner
        ids = np.flatnonzero(inner | outer)
        sub = k[ids][:, ids].toarray()
        fixed = outer[ids]
        rhs = np.zeros(len(ids))
        rhs[np.searchsorted(ids, p)] = 1.0
        held = -np.log(np.maximum(d[ids], 1e-300) / rho) / (2 * pi)
        rhs[~fixed] -= sub[~fixed][:, fixed] @ held[fixed]
        v = np.linalg.solve(sub[~fixed][:, ~fixed], rhs[~fixed])
        return -v[np.searchsorted(ids[~fixed], p)]

    def impedance(self, ys, yc, rule=True):
        rhs = np.zeros((self.n, len(self.pins)), complex)
        rhs[self.pins, np.arange(len(self.pins))] = 1.0
        z = np.empty((len(ys), len(self.pins), len(self.pins)), complex)
        extra = np.diag(self.squares) if rule else 0.0
        for f, (s, c) in enumerate(zip(ys, yc)):
            v = splu((self.k + (c / s) * self.m).tocsc()).solve(rhs)
            z[f] = (v[self.pins] + extra) / s
        return z

    def eigen(self, count):
        scale = self.n / self.m.sum()
        values = eigsh(self.k, k=count + 1, M=(self.m * scale).tocsc(), sigma=-1e-6, which="LM", return_eigenvectors=False)
        return np.sort(values)[1:] * scale


def part1():
    exact = modes(A, B, ER, FTOP)
    fx = np.array([f for f, _, _ in exact])
    print("Part 1: resonance frequencies, 40 modes below 10 GHz on 60 x 40 mm; max |relative error| in percent")
    print("  P1 pitch = lambda/N; P2 pitch = 2 lambda/N (about the same number of unknowns)")
    print("     N |  P1 unknowns  lumped    50/50  | P2 unknowns (vertices)  consistent | P1 hex 50/50 unknowns  error")
    poly = sh.box(0, 0, A, B)
    for n in (36, 20, 12, 8):
        h = LAM / n
        s = Sheet(poly, h, PORTS)
        e1 = [100 * np.abs(np.sqrt(s.eigen(len(exact), a)) / (2 * pi * sqrt(MU * EPS * ER)) / fx - 1).max() for a in (1.0, 0.5)]
        q = Quadratic(poly, 2 * h, PORTS)
        e2 = 100 * np.abs(np.sqrt(q.eigen(len(exact))) / (2 * pi * sqrt(MU * EPS * ER)) / fx - 1).max()
        x = Sheet(poly, 1.0746 * h, PORTS, "hex")
        e3 = 100 * np.abs(np.sqrt(x.eigen(len(exact), 0.5)) / (2 * pi * sqrt(MU * EPS * ER)) / fx - 1).max()
        print(f"  {n:4d} | {s.n:8d}   {e1[0]:8.4f} {e1[1]:8.4f} | {q.n:8d} ({q.vertices:6d})   {e2:9.5f}  | {x.n:8d}  {e3:9.5f}", flush=True)


def part2():
    tand, d = 0.02, 1e-4
    hz = np.r_[np.geomspace(1e8, 1e10, 201), np.linspace(1e9, 1e10, 301)]
    sel = {"log 0.1-10 GHz": np.arange(201), "lin 1-10 GHz": np.arange(201, 502), "lin 5-10 GHz": 201 + np.flatnonzero(np.linspace(1e9, 1e10, 301) >= 5e9)}
    if os.environ.get("P2ONLY"):  # one P2 pass over the linear band only: the fine mesh does not fit in 3 minutes otherwise
        hz = np.linspace(1e9, 1e10, 301)
        sel = {"lin 1-10 GHz": np.arange(301), "lin 5-10 GHz": np.flatnonzero(hz >= 5e9)}
    ys, yc = sheet_admittances(hz, 18e-6, 5.8e7, d, ER, tand)
    ref = impedance(hz, A, B, PORTS, ys, yc)
    poly = sh.box(0, 0, A, B)
    print("Part 2: |Z| error in percent against the analytic series, FR4 loss; self = three ports, transfer = three pairs")

    def show(label, unknowns, z, seconds):
        for band, idx in sel.items():
            rows = []
            for pairs in ([(0, 0), (1, 1), (2, 2)], [(1, 0), (2, 0), (2, 1)]):
                s = np.array([stats(z[idx], ref[idx], i, j) for i, j in pairs])
                rows.append((np.median(s[:, 0]), s[:, 1].max(), s[:, 2].max()))
            print(f"  {label:34s} {unknowns:7d} unknowns {band:15s} self median {rows[0][0]:6.3f} P90 {rows[0][1]:6.3f} max {rows[0][2]:6.2f}"
                  f" | transfer median {rows[1][0]:6.3f} P90 {rows[1][1]:6.3f} max {rows[1][2]:7.2f}   ({seconds:.0f} s)", flush=True)

    for n in (int(x) for x in sys.argv[2:] or (20, 12, 8)):
        h = LAM / n
        began = time.time()
        s = Sheet(poly, h, PORTS)
        if not os.environ.get("P2ONLY"):
            z = s.impedance(ys, yc, 1.0)
            show(f"P1 lumped + wells, lambda/{n}", s.n, z, time.time() - began)
            began = time.time()
            z = s.impedance(ys, yc, 0.5)
            show(f"P1 50/50 + wells, lambda/{n}", s.n, z, time.time() - began)
        began = time.time()
        q = Quadratic(poly, 2 * h, PORTS)
        z = q.impedance(ys, yc)
        show(f"P2 + rule, pitch 2 lambda/{n}", q.n, z, time.time() - began)
        print(f"     P2 rule squares {np.round(q.squares, 4)}; P1 rule squares {np.round(s.squares, 4)}")
        if os.environ.get("P2ONLY"):
            continue
        z = q.impedance(ys, yc, rule=False)
        show(f"P2 without rule, pitch 2 lambda/{n}", q.n, z, 0)


def part3():
    """Loop squares between two lands: Re[(Z11 + Z22 - 2 Z12) Ys] at 1 MHz, which is the static kernel."""
    hz = np.array([1e6])
    ys, yc = sheet_admittances(hz, 18e-6, 5.8e7, 1e-4, ER, 0.02)
    poly = sh.box(0, 0, A, B)
    pairs = {"isolated pair, 33 mm apart": [(0.013, 0.009, 1e-4), (0.041, 0.027, 1e-4)],
             "close pair, 0.5 mm apart (5 land radii)": [(0.0300, 0.0200, 1e-4), (0.0305, 0.0200, 1e-4)],
             "close pair, 1.0 mm apart": [(0.0300, 0.0200, 1e-4), (0.0310, 0.0200, 1e-4)]}
    print("Part 3: loop squares between two lands of radius 0.1 mm at 1 MHz (ring-port series = reference)")
    for label, ports in pairs.items():
        ref = impedance(hz, A, B, ports, ys, yc)
        loop = lambda z: ((z[0, 0, 0] + z[0, 1, 1] - 2 * z[0, 0, 1]) * ys[0]).real  # noqa: E731
        exact = loop(ref)
        print(f"  {label}: exact {exact:.5f} squares")
        print("      pitch [mm] | P1 unknowns  raw     +wells  | P2 unknowns  raw     +rule   | error in percent of the exact loop squares")
        for h in (2e-3, 1e-3, 0.5e-3, 0.25e-3):
            row = []
            s_raw = Sheet(poly, h, ports, rule=False)
            s = Sheet(poly, h, ports)
            row.append((s.n, 100 * (loop(s_raw.impedance(ys, yc)) / exact - 1), 100 * (loop(s.impedance(ys, yc)) / exact - 1)))
            q = Quadratic(poly, 2 * h, ports)
            row.append((q.n, 100 * (loop(q.impedance(ys, yc, rule=False)) / exact - 1), 100 * (loop(q.impedance(ys, yc)) / exact - 1)))
            print(f"      {h * 1e3:5.2f} (P2 {2 * h * 1e3:4.2f}) | {row[0][0]:7d} {row[0][1]:+8.2f} {row[0][2]:+8.2f} | {row[1][0]:7d} {row[1][1]:+8.2f} {row[1][2]:+8.2f} |"
                  f"  squares P1 {np.round(s.squares, 3)} P2 {np.round(q.squares, 3)}", flush=True)


def part4():
    """Cost at equal unknowns: entries of the system matrix, and time of one complex factorisation and 3 solves."""
    ys, yc = sheet_admittances(np.array([7.3e9]), 18e-6, 5.8e7, 1e-4, ER, 0.02)
    g2 = yc[0] / ys[0]
    poly = sh.box(0, 0, A, B)
    print("Part 4: cost of one frequency (SuperLU through scipy splu, one thread), 60 x 40 mm plate")
    print("     N | element         unknowns  nonzeros  per row | factor + 3 solves [ms], best of 5 | fill: nonzeros of L + U")
    for n in (36, 20, 12):
        h = LAM / n
        s = Sheet(poly, h, PORTS)
        q = Quadratic(poly, 2 * h, PORTS)
        for label, k, m, size in (("P1 lumped", s.k, s.mass(1.0), s.n), ("P1 50/50", s.k, s.mass(0.5), s.n), ("P2 consistent", q.k, q.m, q.n)):
            a = (k + g2 * m).tocsc()
            rhs = np.zeros((size, 3), complex)
            rhs[:3] = np.eye(3)
            best, fill = 1e9, 0
            for _ in range(5):
                began = time.perf_counter()
                lu = splu(a)
                lu.solve(rhs)
                best = min(best, time.perf_counter() - began)
                fill = lu.L.nnz + lu.U.nnz
            print(f"  {n:4d} | {label:14s} {size:8d} {a.nnz:9d} {a.nnz / size:7.2f} | {best * 1e3:10.1f} | {fill:9d}", flush=True)


if __name__ == "__main__":
    {"1": part1, "2": part2, "3": part3, "4": part4}[sys.argv[1]]()
