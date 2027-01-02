"""E10: graded rings at the re-entrant corners that the adaptive loop marks (the choice a posteriori, the grading a priori).

The shipped loop bisects the marked faces once per pass, so a singular corner gains one level per pass and the
'adaptive' mode (4 passes) stops before the corner is resolved (neck, field: R -1.0 %, limit reached).
Here a re-entrant corner (sum of the face angles at a boundary vertex above 225 degrees) that touches a marked face
also receives `count` points per full circle on `depth` circles of radii rho / 2**j, rho = smallest height of an
incident face above the corner (so that every point lies inside the incident faces). Nothing else changes:
reduce.refine is replaced at run time, the private copy of the package is not edited.

usage: e10_marked.py BOARD...   -> out/e10_BOARD.pkl, keys (S|O, mk_adaptive | mk_a2 | mk_fine, scale)
       e10_marked.py check      -> self-check of corner_rings on an L shape
"""

import pickle
import sys
import time

import numpy as np

import lib
from e2_pipeline import save
from e3_graded import ENSEMBLE, guarded

import pi_analyzer.adapt as adapt  # noqa: E402
import pi_analyzer.reduce as reduce_  # noqa: E402


def corner_rings(mesh, chosen, depth=3, count=8, least=225.0, floor=adapt.FLOOR):
    points, faces = mesh[0], mesh[1]
    p = points[faces]
    e1, e2 = np.roll(p, -1, axis=1) - p, np.roll(p, 1, axis=1) - p
    angle = np.abs(np.arctan2(e1[..., 0] * e2[..., 1] - e1[..., 1] * e2[..., 0], (e1 * e2).sum(-1)))
    total = np.bincount(faces.ravel(), angle.ravel(), minlength=len(points))
    reentrant = (total > np.radians(least)) & (total < 2 * np.pi - 1e-6)
    marked = faces[chosen]
    out = []
    for v in np.unique(marked[reentrant[marked]]):
        fan = p[(faces == v).any(axis=1)]
        a, b = (fan[np.any(fan != points[v], axis=2)].reshape(-1, 2, 2) - points[v]).transpose(1, 0, 2)
        cross = np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
        rho = (cross / np.linalg.norm(a - b, axis=1)).min()
        phi = (np.arange(count) + 0.5) * 2 * np.pi / count
        unit = np.column_stack((np.cos(phi), np.sin(phi)))
        # A direction is in the copper if it lies between the two edges of an incident face.
        s = (unit[:, None, 0] * b[None, :, 1] - unit[:, None, 1] * b[None, :, 0]) * np.sign(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
        t = (a[None, :, 0] * unit[:, None, 1] - a[None, :, 1] * unit[:, None, 0]) * np.sign(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
        inside = ((s > 0) & (t > 0)).any(axis=1)
        for j in range(1, depth + 1):
            radius = rho / 2**j
            if radius >= floor:
                out.append(points[v] + radius * unit[inside])
    return np.vstack(out).round(12) if out else np.empty((0, 2))


def refine(seeds, meshes, fields, scales):
    etas = [adapt.indicators(mesh, volts, scale) for mesh, volts, scale in zip(meshes, fields, scales)]
    if not all(np.isfinite(eta).all() for eta in etas):
        return None
    grown = 0
    for index, (mesh, chosen) in enumerate(zip(meshes, adapt.mark(etas))):
        points = np.vstack((adapt.bisect(mesh, chosen).reshape(-1, 2), corner_rings(mesh, chosen)))
        if len(points):
            points = np.unique(points, axis=0)
            seeds[index] = np.vstack((seeds[index], points)) if index in seeds else points
            grown += len(points)
    return grown


def check():
    import shapely as sh

    L = sh.Polygon([(0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)])
    pts, faces, area, _ = lib.make()(L, 0.2, np.array([[0.4, 0.4]]), None, np.array([0.01]))
    corner = np.argmin(np.linalg.norm(pts - (1, 1), axis=1))
    chosen = (faces == corner).any(axis=1)
    ring = corner_rings((pts, faces), chosen, floor=0.0)
    assert len(ring) == 3 * 6, len(ring)                      # 270 degrees of copper: 6 of 8 directions, 3 circles
    assert sh.contains_xy(L, *ring.T).all()
    assert not len(corner_rings((pts, faces), np.zeros(len(faces), bool)))
    other = np.argmin(np.linalg.norm(pts - (2, 1), axis=1))   # a convex corner gets nothing
    assert not len(corner_rings((pts, faces), (faces == other).any(axis=1)))
    print("corner_rings self-check passed:", len(ring), "points, radii", np.unique(np.linalg.norm(ring - (1, 1), axis=1).round(6)))


def main():
    if sys.argv[1] == "check":
        return check()
    reduce_.refine = refine
    budget = time.perf_counter() + 100
    for name in sys.argv[1:]:
        path = lib.R / "out" / f"e10_{name}.pkl"
        data = pickle.loads(path.read_bytes()) if path.exists() else {}
        for key, passes in (("mk_adaptive", "adaptive"), ("mk_a2", 2), ("mk_fine", "fine")):
            for s in ENSEMBLE:
                for variant in ("S", "O"):
                    tag = (variant, key, s)
                    if tag in data:
                        continue
                    if time.perf_counter() > budget:
                        save(path, data)
                        print("budget reached, run again", flush=True)
                        return 3
                    data[tag] = row = guarded(name, variant, lambda log, s=s: lib.make(scale=s, log=log), passes)
                    print(name, variant, key, s, row.get("error") or f"Vp {row['Vp']} passes {row['passes']} angles {row['min_angle']:.1f}-{row['max_angle']:.1f} total {row['total_s']:.2f} s", flush=True)
        save(path, data)
    print("complete", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
