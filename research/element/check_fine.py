"""Check of analytic.impedance against a very fine P1 FEM that meshes the ring ports themselves.

The mesh has a vertex ring of 32 points on every port circle (radius rho), graded rings inside and
outside it, and a fine square grid elsewhere. The ring current is uniform (1/32 A per ring vertex) and
the voltage is the ring average, which is the port definition of the series. No contact rule is used,
and the mass is consistent (second order with the smallest constant on graded meshes is not needed
here: both masses are run and must converge to the same value).
"""
import sys
import time
from math import pi

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.spatial import Delaunay, cKDTree

sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/research/element")
from analytic import impedance, sheet_admittances  # noqa: E402

A, B = 0.060, 0.040
PORTS = [(0.013, 0.009, 1e-4), (0.041, 0.027, 1e-4), (0.0525, 0.0115, 1e-4)]


def mesh(h, q=1.18):
    """Square grid of pitch h with a polar mesh around every port: rings rho * q**k with a tangential
    spacing equal to the radial one, out to where that spacing reaches h."""
    xs, ys = np.arange(0, A + h / 2, h), np.arange(0, B + h / 2, h)
    grid = np.array([(x, y) for x in np.linspace(0, A, len(xs)) for y in np.linspace(0, B, len(ys))])
    rings, ring_ids = [], []
    keep = np.ones(len(grid), bool)
    tree = cKDTree(grid)
    count = int(8 * np.ceil(2 * pi / (q - 1) / 8))
    for x, y, rho in PORTS:
        radii = [rho / q**k for k in range(int(np.log(2.5) / np.log(q)), 0, -1)] + [rho]
        while radii[-1] * (q - 1) < h:
            radii.append(radii[-1] * q)
        keep[tree.query_ball_point((x, y), radii[-1] + 0.6 * h)] = False
        rings.append(np.array([[x, y]]))
        for k, r in enumerate(radii):
            t = (np.arange(count) + 0.5 * (k % 2)) * 2 * pi / count
            rings.append(np.column_stack((x + r * np.cos(t), y + r * np.sin(t))))
        inner = radii[0]
        while inner * 2 * pi / count * 4 > 1e-6 and len(rings[-1]) and inner > radii[0] / 64:
            # coarsen towards the centre, where the field of a ring source is flat
            inner /= 2
            sub = max(8, int(count * inner / radii[0]))
            t = np.arange(sub) * 2 * pi / sub
            rings.append(np.column_stack((x + inner * np.cos(t), y + inner * np.sin(t))))
            if sub == 8:
                break
    pts = np.vstack((grid[keep], *rings))
    tri = Delaunay(pts).simplices
    u, v = pts[tri[:, 1]] - pts[tri[:, 0]], pts[tri[:, 2]] - pts[tri[:, 0]]
    area = 0.5 * abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    tri, area = tri[area > 1e-18], area[area > 1e-18]
    tree = cKDTree(pts)
    for x, y, rho in PORTS:
        ids = np.array(tree.query_ball_point((x, y), rho * 1.0001))
        d = np.linalg.norm(pts[ids] - (x, y), axis=1)
        ring_ids.append(ids[abs(d - rho) < 1e-9])
        assert len(ring_ids[-1]) == count, (len(ring_ids[-1]), count)
    return pts, tri, area, ring_ids


def assemble(pts, tri, area):
    n = len(pts)
    p = pts[tri]
    e = np.roll(p, -1, axis=1) - p
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * area[:, None])
    ia, ib = np.roll(tri, -1, axis=1).ravel(), np.roll(tri, 1, axis=1).ravel()
    adj = sparse.coo_matrix((cot.ravel(), (ia, ib)), shape=(n, n)).tocsr()
    adj = adj + adj.T
    k = sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj
    lumped = np.bincount(tri.ravel(), np.repeat(area / 3, 3), minlength=n)
    off = sparse.coo_matrix((np.repeat(area / 12, 3), (ia, ib)), shape=(n, n)).tocsr()
    off = off + off.T
    cons = sparse.diags(lumped - np.asarray(off.sum(axis=1)).ravel()) + off
    return k.tocsc(), sparse.diags(lumped).tocsc(), cons.tocsc()


def main():
    hz = np.array([1e8, 1.0e9, 2.6e9, 4.55e9, 7.3e9, 1.0e10])
    cases = {"fr4 tand=0.02 d=0.1mm": (0.02, 1e-4), "low loss tand=0.002 d=0.2mm": (0.002, 2e-4)}
    for label, (tand, d) in cases.items():
        ys, yc = sheet_admittances(hz, 18e-6, 5.8e7, d, 4.0, tand)
        ref = impedance(hz, A, B, PORTS, ys, yc)
        print(label)
        print("  frequencies [GHz]", hz / 1e9)
        print("  analytic |Z11| ", np.abs(ref[:, 0, 0]), "\n  analytic |Z21| ", np.abs(ref[:, 1, 0]))
        for h, q in ((0.4e-3, 1.18), (0.2e-3, 1.18), (0.2e-3, 1.09), (0.2e-3, 1.045), (0.1e-3, 1.045)):
            if h < 0.15e-3 and not label.startswith("fr4"):
                continue
            began = time.time()
            pts, tri, area, rings = mesh(h, q)
            k, ml, mc = assemble(pts, tri, area)
            load = np.zeros((len(pts), len(PORTS)))
            for j, ids in enumerate(rings):
                load[ids, j] = 1 / len(ids)
            for name, m in (("lumped", ml), ("50/50", 0.5 * (ml + mc))):
                z = np.array([load.T @ splu((k + (c / s) * m).tocsc()).solve(load.astype(complex)) / s for s, c in zip(ys, yc)])
                err = np.abs(z - ref) / np.abs(ref)
                print(f"  h={h * 1e3:.2f}mm q={q} ring={len(rings[0])} nodes={len(pts):7d} {name:7s} |dZ|/|Z| self, max of 3 ports: "
                      + " ".join(f"{x:.1e}" for x in err[:, [0, 1, 2], [0, 1, 2]].max(axis=1))
                      + " | transfer 21,31: " + " ".join(f"{x:.1e}" for x in np.maximum(err[:, 1, 0], err[:, 2, 0])), flush=True)
            print(f"    ({time.time() - began:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
