"""E1: what the triangulation does to the cavity resonances of a rectangle (analytic reference).

The stiffness (cotangent weights) and the LUMPED mass are assembled exactly as mesh.planar does. The
eigenvalues of K phi = k^2 M phi are compared with k_mn^2 = pi^2 ((m/a)^2 + (n/b)^2) of a 40 x 20 mm plate
with open (magnetic wall) edges. Every generator is tuned to the same number of vertices.
The reference is analytic and independent of every generator.
"""

import sys
import time
from math import pi

import numpy as np
import shapely as sh
from scipy.linalg import eigh

import lib

A, B = 40e-3, 20e-3
RECT = sh.box(0, 0, A, B)
NONE = np.empty((0, 2))


def assemble(points, faces, areas):
    corners = points[faces]
    e = np.roll(corners, -1, axis=1) - corners
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
    ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    n = len(points)
    k = np.zeros((n, n))
    w = cot.ravel()
    np.add.at(k, (ia, ia), w)
    np.add.at(k, (ib, ib), w)
    np.add.at(k, (ia, ib), -w)
    np.add.at(k, (ib, ia), -w)
    mass = np.bincount(faces.ravel(), np.repeat(areas / 3, 3), minlength=n)
    return k, mass


def analytic(count):
    m, n = np.meshgrid(np.arange(0, 40), np.arange(0, 40))
    k2 = pi**2 * ((m / A) ** 2 + (n / B) ** 2)
    order = np.argsort(k2.ravel())[1 : count + 1]
    return k2.ravel()[order], list(zip(m.ravel()[order], n.ravel()[order]))


def tuned(factory, target, pitch, lo=0.3, hi=3.0):
    """Scale of the generator that gives `target` vertices (bisection on a monotone count)."""
    best = None
    for _ in range(40):
        mid = sqrt_mid(lo, hi)
        out = factory(mid)(RECT, pitch, NONE, NONE, np.empty(0))
        n = len(out[0])
        if best is None or abs(n - target) < abs(best[0] - target):
            best = (n, mid, out)
        if abs(n - target) <= 0.004 * target:
            break
        if n > target:
            lo = mid
        else:
            hi = mid
    return best


def sqrt_mid(lo, hi):
    return (lo * hi) ** 0.5


GENERATORS = {
    "a current (square grid)": lambda s: lib.make(scale=s),
    "b hex lattice": lambda s: lib.make("hex", scale=s),
    "c square + 5 ODT": lambda s: lib.make("square", "odt", 5, scale=s),
    "c square + 20 ODT": lambda s: lib.make("square", "odt", 20, scale=s),
    "c square + 5 Lloyd": lambda s: lib.make("square", "lloyd", 5, scale=s),
    "c square + 20 Lloyd": lambda s: lib.make("square", "lloyd", 20, scale=s),
    "c square + 5 CPT": lambda s: lib.make("square", "cpt", 5, scale=s),
    "c hex + 5 ODT": lambda s: lib.make("hex", "odt", 5, scale=s),
    "d Triangle pq30a (CDT+Ruppert)": lambda s: lib.make_triangle(30, scale=s),
    "d Triangle pq20a": lambda s: lib.make_triangle(20, scale=s),
    "d Triangle pq33a, free boundary": lambda s: lib.make_triangle(33, scale=s, segment_h=False),
    "e Gmsh 6 frontal-Delaunay": lambda s: lib.make_gmsh(6, scale=s),
    "e Gmsh 5 Delaunay": lambda s: lib.make_gmsh(5, scale=s),
    "e Gmsh 1 MeshAdapt": lambda s: lib.make_gmsh(1, scale=s),
}


def main():
    modes = 24
    k2, labels = analytic(modes)
    print("analytic modes (m,n):", labels)
    for pitch in (1.0e-3, 0.5e-3):
        base = lib.make()(RECT, pitch, NONE, NONE, np.empty(0))
        target = len(base[0])
        kmax = np.sqrt(k2[-1])
        print(f"\npitch {pitch * 1e3:g} mm, target {target} vertices; highest of the {modes} modes has {2 * pi / kmax / pitch:.1f} grid steps per wavelength,"
              f" the first {2 * pi / np.sqrt(k2[0]) / pitch:.0f}")
        print(f"{'generator':34s} {'V':>6s} {'F':>6s} {'scale':>6s} | rel. frequency error: mode1 (1,0)   mean of 24   worst of 24   rms | min angle  max angle  neg.cot(int/bnd) | gen ms")
        for name, factory in GENERATORS.items():
            try:
                began = time.perf_counter()
                n, scale, out = tuned(factory, target, pitch)
                began = time.perf_counter()
                factory(scale)(RECT, pitch, NONE, NONE, np.empty(0))
                ms = (time.perf_counter() - began) * 1e3
            except Exception as exc:  # noqa: BLE001
                print(f"{name:34s} FAILED {type(exc).__name__}: {exc}")
                continue
            points, faces, areas, _ = out
            k, mass = assemble(points, faces, areas)
            lam = eigh(k, np.diag(mass), eigvals_only=True, subset_by_index=[1, modes])
            err = np.sqrt(lam / k2) - 1
            q = lib.quality(points, faces)
            print(f"{name:34s} {len(points):6d} {len(faces):6d} {scale:6.3f} | {err[0]:+.3e}  {err.mean():+.3e}  {err[np.argmax(abs(err))]:+.3e}  {np.sqrt((err**2).mean()):.3e} |"
                  f" {q['min_angle']:6.2f} {q['max_angle']:7.2f}  {q['neg_interior']:3d}/{q['neg_boundary']:3d} | {ms:7.1f}", flush=True)


if __name__ == "__main__":
    main()
