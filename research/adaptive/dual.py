"""Numerical test of the claim: for the port impedance Zij the dual solution of port j's field is port i's field.

Model problem of the program's rail equation on one sheet (unconjugated, complex symmetric):
    a(u, w) = y(w) * int grad u . grad w  +  j w c (1 - j tan d) * int u w,      a(u_j, w) = w(x_j)  for all w
    Zij = u_j(x_i)
P1 elements; the fine space is a red refinement of the coarse one (nested), ports at common vertices.

Claims tested
  (1) A = A^T (not Hermitian), so the adjoint problem of the goal "voltage at port i" is port i's own problem.
  (2) Zij(fine) - Zij(coarse) = a(e_i, e_j) with e = u(fine) - prolonged u(coarse): the error of a transfer
      impedance is the bilinear form of the two port-field errors, no extra solve.
      -> exact for a consistent mass matrix; with the program's lumped mass the forms of the two meshes
         differ and the identity only holds up to that difference (measured).
  (3) With the conjugated (Hermitian) product a(e_i, conj e_j) the identity fails: the dual is the
      unconjugated field.
Mesh: the program's own triangulation of an L-shaped sheet (pi_analyzer.mesh.triangulate).
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

import h
from h import mesh

MU, EPS = 4e-7 * np.pi, 8.8541878128e-12


def red(points, faces):
    """Red refinement: every triangle into four. Returns points, faces and the prolongation matrix."""
    edges = np.sort(np.vstack((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]])), axis=1)
    uniq, inv = np.unique(edges, axis=0, return_inverse=True)
    n = len(points)
    mid = n + inv.reshape(3, -1).T  # midpoints of edges 01, 12, 20
    pts = np.vstack((points, 0.5 * (points[uniq[:, 0]] + points[uniq[:, 1]])))
    a, b, c = faces.T
    m01, m12, m20 = mid.T
    new = np.vstack((np.c_[a, m01, m20], np.c_[m01, b, m12], np.c_[m20, m12, c], np.c_[m01, m12, m20]))
    rows = np.r_[np.arange(n), n + np.arange(len(uniq)), n + np.arange(len(uniq))]
    cols = np.r_[np.arange(n), uniq[:, 0], uniq[:, 1]]
    vals = np.r_[np.ones(n), 0.5 * np.ones(2 * len(uniq))]
    return pts, new, sparse.csr_matrix((vals, (rows, cols)), shape=(len(pts), n))


def forms(points, faces):
    """Stiffness, consistent mass and lumped mass of P1."""
    p = points[faces]
    e = np.stack((p[:, 2] - p[:, 1], p[:, 0] - p[:, 2], p[:, 1] - p[:, 0]), axis=1)  # edge opposite to each corner
    area = 0.5 * abs(e[:, 0, 0] * e[:, 1, 1] - e[:, 0, 1] * e[:, 1, 0])
    k = np.einsum("fid,fjd->fij", e, e) / (4 * area[:, None, None])
    m = area[:, None, None] / 12 * (np.ones((3, 3)) + np.eye(3))
    i = np.repeat(faces, 3, axis=1).ravel()
    j = np.tile(faces, (1, 3)).ravel()
    n = len(points)
    K = sparse.csc_matrix((k.ravel(), (i, j)), shape=(n, n))
    M = sparse.csc_matrix((m.ravel(), (i, j)), shape=(n, n))
    L = sparse.diags(np.bincount(faces.ravel(), np.repeat(area / 3, 3), minlength=n)).tocsc()
    return K, M, L


def main():
    poly = np.array([(0, 0), (0.03, 0), (0.03, 0.012), (0.012, 0.012), (0.012, 0.03), (0, 0.03)], float)
    ports_xy = np.array([(0.027, 0.005), (0.005, 0.027), (0.006, 0.006)])
    import shapely

    points, faces = mesh.triangulate(shapely.Polygon(poly), 1.5e-3, ports_xy)[:2]
    # The ports are the mesh points nearest to the wanted places (contacts enter the triangulation as points).
    at = [int(np.argmin(np.linalg.norm(points - q, axis=1))) for q in ports_xy]
    print(f"coarse mesh {len(points)} points {len(faces)} faces; ports at points {at}, offset from the wanted place "
          f"{[float(np.linalg.norm(points[a] - q)) for a, q in zip(at, ports_xy)]}")
    fine_p, fine_f, P = red(points, faces)
    fine_p, fine_f, P2 = red(fine_p, fine_f)
    P = P2 @ P
    print(f"fine mesh (two red refinements) {len(fine_p)} points {len(fine_f)} faces")
    t, sigma, gap, er, tand = 35e-6, 5.8e7, 1e-4, 4.0, 0.02
    r, ell, cap = 1 / (t * sigma), MU * gap, EPS * er / gap
    Kc, Mc, Lc = forms(points, faces)
    Kf, Mf, Lf = forms(fine_p, fine_f)
    B = np.zeros((len(points), len(at)))
    B[at, np.arange(len(at))] = 1.0
    # The same point loads: coarse vertices keep their numbers in the fine mesh, and P^T Bf = B.
    Bf = np.zeros((len(fine_p), len(at)))
    Bf[at, np.arange(len(at))] = 1.0
    assert abs(P.T @ Bf - B).max() == 0
    print("\n  f [Hz]    mass        |A - A^T|/|A|  |A - A^H|/|A|   entry   dZ = Z_fine - Z_coarse       |a(ei,ej) - dZ| / |dZ|   |a(ei,conj ej) - dZ| / |dZ|   |dZ|/|Z|")
    for f in (0.0, 1e8, 1e9, 2.3e9, 4e9):
        w = 2 * np.pi * f
        y = 1 / (r + 1j * w * ell) if f else 1 / r
        s = 1j * w * cap * (1 - 1j * tand)
        for label, Mass_c, Mass_f in (("consistent", Mc, Mf), ("lumped", Lc, Lf)):
            if not f and label == "lumped":
                continue
            Ac = (y * Kc + s * Mass_c).tocsc()
            Af = (y * Kf + s * Mass_f).tocsc()
            if not f:
                # DC: ground one node (the third port) to remove the constant; the ports left are 0 and 1.
                keep_c = np.setdiff1d(np.arange(len(points)), [at[2]])
                keep_f = np.setdiff1d(np.arange(len(fine_p)), [at[2]])
                uc = np.zeros((len(points), 3), complex)
                uf = np.zeros((len(fine_p), 3), complex)
                uc[keep_c] = splu(Ac[keep_c][:, keep_c].tocsc()).solve(B[keep_c].astype(complex))
                uf[keep_f] = splu(Af[keep_f][:, keep_f].tocsc()).solve(Bf[keep_f].astype(complex))
            else:
                uc = splu(Ac).solve(B.astype(complex))
                uf = splu(Af).solve(Bf.astype(complex))
            Zc, Zf = B.T @ uc, Bf.T @ uf
            E = uf - P @ uc
            asym = abs(Af - Af.T).max() / abs(Af).max()
            aherm = abs(Af - Af.conj().T).max() / abs(Af).max()
            for (i, j) in ((0, 0), (0, 1), (1, 1)):
                dz = Zf[i, j] - Zc[i, j]
                form = E[:, i] @ (Af @ E[:, j])
                conj = E[:, i].conj() @ (Af @ E[:, j])
                print(f"  {f:8.2e} {label:10s}  {asym:10.1e}    {aherm:10.1e}     Z{i+1}{j+1}   {dz.real:+.6e}{dz.imag:+.6e}j     {abs(form - dz) / abs(dz):10.2e}               {abs(conj - dz) / abs(dz):10.2e}        {abs(dz) / abs(Zf[i, j]):.2e}")


if __name__ == "__main__":
    main()
