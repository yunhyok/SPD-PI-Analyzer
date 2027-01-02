"""E7: what the largest and the smallest angle do to the P1 / lumped-mass sheet operator (controlled test).

Same rectangle as E1 (40 x 20 mm, open edges), analytic resonances k_mn^2 = pi^2 ((m/a)^2 + (n/b)^2).
Two families of meshes with the SAME vertex count and the same anisotropy of the point lattice (spacing
hx along x, hy along y, hx / hy = s):
  'right'  rows aligned: every cell is cut into two right triangles. Smallest angle atan(1/s), largest 90.
  'cap'    every other row shifted by hx / 2: isosceles triangles with the base hx on a row and the apex on
           the next row. Largest angle 2 atan(s / 2) -> 180 degrees, smallest atan(2 / s).
Both have small angles of the same size. Only 'cap' has large ones (Babuska and Aziz's situation).
Stiffness with cotangent weights and lumped mass exactly as mesh.planar builds them. Reference: analytic.

Also: condition number of the lumped-mass-scaled stiffness (largest eigenvalue times a^2), which is what
a small angle costs.
"""

from math import atan, degrees, pi

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

A, B = 40e-3, 20e-3
MODES = 12


def assemble(points, faces):
    p = points[faces]
    u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    areas = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    e = np.roll(p, -1, axis=1) - p
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
    ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    n = len(points)
    w = cot.ravel()
    k = sparse.coo_matrix((np.r_[w, w, -w, -w], (np.r_[ia, ib, ia, ib], np.r_[ia, ib, ib, ia])), shape=(n, n)).tocsc()
    mass = np.bincount(faces.ravel(), np.repeat(areas / 3, 3), minlength=n)
    ang = np.degrees(np.arccos(np.clip(-(e * np.roll(e, 1, axis=1)).sum(axis=2)
                                       / (np.linalg.norm(e, axis=2) * np.linalg.norm(np.roll(e, 1, axis=1), axis=2)), -1, 1)))
    return k, mass, ang, areas


def lattice(nx, ny, kind):
    """(nx + 1) x (ny + 1) points; 'cap' shifts every other row by half a cell and adds the two end points."""
    hx, hy = A / nx, B / ny
    pts, rows = [], []
    for j in range(ny + 1):
        if kind == "cap" and j % 2:
            x = np.r_[0.0, (np.arange(nx) + 0.5) * hx, A]
        else:
            x = np.arange(nx + 1) * hx
        rows.append(len(pts) + np.arange(len(x)))
        pts.extend(np.column_stack((x, np.full(len(x), j * hy))))
    pts = np.array(pts)
    faces = []
    for j in range(ny):
        lo, hi = rows[j], rows[j + 1]
        if kind == "right":
            for i in range(nx):
                faces += [(lo[i], lo[i + 1], hi[i + 1]), (lo[i], hi[i + 1], hi[i])]
        else:
            # Merge the two rows by x: a strip between two monotone chains.
            a, b = (lo, hi)
            i = k = 0
            while i < len(a) - 1 or k < len(b) - 1:
                # advance on the chain whose next point is further left
                if k == len(b) - 1 or (i < len(a) - 1 and pts[a[i + 1], 0] <= pts[b[k + 1], 0]):
                    faces.append((a[i], a[i + 1], b[k]))
                    i += 1
                else:
                    faces.append((a[i], b[k + 1], b[k]))
                    k += 1
    return pts, np.array(faces)


def analytic(count):
    m, n = np.meshgrid(np.arange(0, 40), np.arange(0, 40))
    k2 = pi**2 * ((m / A) ** 2 + (n / B) ** 2)
    order = np.argsort(k2.ravel())[1 : count + 1]
    return k2.ravel()[order]


def errors(points, faces):
    k, mass, ang, areas = assemble(points, faces)
    d = sparse.diags(1 / np.sqrt(mass))
    s = (d @ k @ d).tocsc()
    lam = eigsh(s, k=MODES + 1, sigma=-1.0, which="LM", return_eigenvectors=False)
    lam = np.sort(lam)[1:]
    top = eigsh(s, k=1, which="LA", return_eigenvectors=False)[0]
    err = np.sqrt(lam / analytic(MODES)) - 1
    return err, ang, top, areas


def main():
    k2 = analytic(MODES)
    print(f"plate {A * 1e3:g} x {B * 1e3:g} mm, first {MODES} modes, highest k = {np.sqrt(k2[-1]):.1f} rad/m (wavelength {2 * pi / np.sqrt(k2[-1]) * 1e3:.1f} mm)")
    print("the number of vertices is the same in every row of the table (about 3,300); only the cell shape changes\n")
    print(f"{'hx/hy':>6s} {'nx':>4s} {'ny':>4s} {'kind':>6s} {'V':>6s} | {'min angle':>9s} {'max angle':>9s} | rel. frequency error: mode (1,0)   mode (0,1)   worst of {MODES}   rms | lambda_max a^2 (conditioning)")
    total = 3200
    for s in (1, 2, 4, 8, 16, 32, 64):
        # hx / hy = s with nx * ny = total: nx = sqrt(total * (A/B) / s)
        nx = max(2, int(round(np.sqrt(total * (A / B) / s))))
        ny = max(2, int(round(total / nx)))
        ny += ny % 2
        for kind in ("right", "cap"):
            pts, faces = lattice(nx, ny, kind)
            err, ang, top, areas = errors(pts, faces)
            # modes (1,0) and (0,1) are the first and the second (k10 < k01 as a > b)
            print(f"{(A / nx) / (B / ny):6.1f} {nx:4d} {ny:4d} {kind:>6s} {len(pts):6d} | {ang.min():9.2f} {ang.max():9.2f} | {err[0]:+.3e}   {err[1]:+.3e}   {err[np.argmax(abs(err))]:+.3e}   {np.sqrt((err**2).mean()):.3e} | {top * A * A:.3e}")
    print("\nthe same with hx / hy < 1 (cells elongated along y, base of the caps short): no large angle in either family")
    for s in (0.25, 0.0625):
        nx = max(2, int(round(np.sqrt(total * (A / B) / s))))
        ny = max(2, int(round(total / nx)))
        ny += ny % 2
        for kind in ("right", "cap"):
            pts, faces = lattice(nx, ny, kind)
            err, ang, top, areas = errors(pts, faces)
            print(f"{(A / nx) / (B / ny):6.3f} {nx:4d} {ny:4d} {kind:>6s} {len(pts):6d} | {ang.min():9.2f} {ang.max():9.2f} | {err[0]:+.3e}   {err[1]:+.3e}   {err[np.argmax(abs(err))]:+.3e}   {np.sqrt((err**2).mean()):.3e} | {top * A * A:.3e}")
    # A few bad triangles in a good mesh: what share of caps does it take?
    print("\na good mesh (hx = hy) in which a strip of rows is replaced by caps of hx / hy = 16 (largest angle 165.8 degrees):")
    nx, ny = 80, 40
    base, faces0 = lattice(nx, ny, "right")
    err0, ang0, top0, _ = errors(base, faces0)
    print(f"  all right triangles: V {len(base)}, worst of {MODES} {err0[np.argmax(abs(err0))]:+.3e}, mode (1,0) {err0[0]:+.3e}")
    for rows_bad in (2, 8):
        # rows of height hy / 16 inserted at mid height, shifted: they add vertices, so compare with the same mesh unshifted.
        for kind in ("right", "cap"):
            hy = B / ny
            ys = np.r_[np.arange(ny // 2 + 1) * hy, ny // 2 * hy + (np.arange(1, rows_bad + 1)) * hy / 16]
            ys = np.r_[ys, ys[-1] + np.arange(1, ny // 2 + 1) * (B - ys[-1]) / (ny // 2)]
            pts, rows = [], []
            for j, y in enumerate(ys):
                inside = ny // 2 < j <= ny // 2 + rows_bad
                if kind == "cap" and inside and (j - ny // 2) % 2:
                    x = np.r_[0.0, (np.arange(nx) + 0.5) * (A / nx), A]
                else:
                    x = np.arange(nx + 1) * (A / nx)
                rows.append(len(pts) + np.arange(len(x)))
                pts.extend(np.column_stack((x, np.full(len(x), y))))
            pts = np.array(pts)
            faces = []
            for j in range(len(ys) - 1):
                a, b = rows[j], rows[j + 1]
                i = k = 0
                while i < len(a) - 1 or k < len(b) - 1:
                    if k == len(b) - 1 or (i < len(a) - 1 and pts[a[i + 1], 0] <= pts[b[k + 1], 0]):
                        faces.append((a[i], a[i + 1], b[k]))
                        i += 1
                    else:
                        faces.append((a[i], b[k + 1], b[k]))
                        k += 1
            faces = np.array(faces)
            err, ang, top, areas = errors(pts, faces)
            share = areas[ang.max(axis=1) > 150].sum() / areas.sum()
            print(f"  {rows_bad} thin rows, {kind:>5s}: V {len(pts)}, faces above 150 degrees {int((ang.max(axis=1) > 150).sum()):4d} (area share {share:.4f}), max angle {ang.max():6.2f}, "
                  f"worst of {MODES} {err[np.argmax(abs(err))]:+.3e}, mode (1,0) {err[0]:+.3e}, mode (0,1) {err[1]:+.3e}")


if __name__ == "__main__":
    main()
