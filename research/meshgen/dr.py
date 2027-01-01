"""A Delaunay refinement written with numpy on top of the repository generator (prototype, research).

The generator of v0.4.0 already takes `seeds` (free vertices). The wrapper triangulates, takes the faces whose
smallest angle is below `angle`, and gives the generator their circumcentres as further seeds, round after
round (Chew / Ruppert insert the circumcentre of a skinny triangle; the boundary is left as the generator made
it, so a circumcentre that falls outside the copper or next to an edge is not used and the face stays).

Limits that make it stop: `rounds`, a floor on the shortest edge of a face that may be refined, and a cap on
the number of added points relative to the first mesh. Every round runs the whole generator again.
"""

import time

import numpy as np
import shapely as sh
from scipy.spatial import cKDTree

import lib


def candidates(points, faces, areas, polygon, angle, floor, gap=0.3):
    """Circumcentres of the faces below `angle`, largest circumradius first, no two closer than 0.7 radii."""
    p = points[faces]
    ln = np.linalg.norm(np.roll(p, -1, axis=1) - p, axis=2)
    rad = ln.prod(axis=1) / (4 * areas)
    short = ln.min(axis=1)
    bad = (short < 2 * rad * np.sin(np.radians(angle))) & (short > floor)  # sin(smallest angle) = shortest / 2R
    if not bad.any():
        return np.empty((0, 2)), 0
    cc = lib._circumcentres(points, faces[bad])[0]
    rad = rad[bad]
    ok = np.isfinite(cc).all(axis=1)
    ok[ok] = sh.contains_xy(polygon, *cc[ok].T)
    ok[ok] = sh.distance(sh.points(cc[ok]), polygon.boundary) > gap * rad[ok]
    cc, rad = cc[ok], rad[ok]
    order = np.argsort(-rad, kind="stable")
    cc, rad = cc[order], rad[order]
    taken = np.ones(len(cc), bool)
    for i, near in enumerate(cKDTree(cc).query_ball_point(cc, 0.7 * rad)):
        if taken[i]:
            for j in near:
                if j > i:
                    taken[j] = False
    return cc[taken], int(bad.sum())


def with_circumcentres(gen, angle=20.0, rounds=12, floor=20e-6, cap=1.0, log=None):
    def triangulate(polygon, pitch, contacts, seeds=None, clear=None):
        began = time.perf_counter()
        plain = seeds is None and clear is None
        out = gen(polygon, pitch, contacts) if plain else gen(polygon, pitch, contacts, seeds, clear)
        first = len(out[0])
        extra = np.empty((0, 2))
        done, left = 0, 0
        for done in range(1, rounds + 1):
            new, left = candidates(out[0], out[1], out[2], polygon, angle, floor)
            room = int(cap * first) - len(extra)
            if not len(new) or room <= 0:
                done -= 1
                break
            extra = np.vstack((extra, new[:room]))
            out = gen(polygon, pitch, contacts, extra if seeds is None else np.vstack((seeds, extra)), clear)
        if log is not None:
            log.append(lib.record(polygon, pitch, contacts, seeds, clear, out, time.perf_counter() - began, None,
                                  {"quality_rounds": done, "quality_seeds": len(extra), "bad_left": left}))
        return out

    return triangulate


def selfcheck():
    """A disc with a fine rim (needles to the coarse interior): the refinement must lift the smallest angle."""
    disc = sh.Point(0, 0).buffer(5e-3, quad_segs=90)
    plain = lib.make()(disc, 1.3e-3, np.array([[0.0, 0.0]]), np.empty((0, 2)), np.array([125e-6]))
    fine = with_circumcentres(lib.make(), 20)(disc, 1.3e-3, np.array([[0.0, 0.0]]), np.empty((0, 2)), np.array([125e-6]))
    a, b = lib.quality(plain[0], plain[1]), lib.quality(fine[0], fine[1])
    assert abs(fine[2].sum() - disc.area) < 1e-9 * disc.area
    assert b["min_angle"] > a["min_angle"] and b["min_angle"] > 15, (a["min_angle"], b["min_angle"])
    return a["vertices"], a["min_angle"], a["max_angle"], b["vertices"], b["min_angle"], b["max_angle"]


if __name__ == "__main__":
    print("disc with a fine rim: V, min angle, max angle before and after:", selfcheck())
