"""Standalone P1 plane-pair solver on the repository's own mesh and contact rule (track "element").

It repeats what mesh.planar does for one power sheet over one facing sheet, without the GND network:
cotangent stiffness, the contact rule of mesh.wells (series squares and the rank-one edges), and a
mass matrix that is lumped (repository), consistent, or a blend of the two.
"""
import sys
from math import pi, sqrt

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu
from scipy.spatial import cKDTree

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE + "/variant")
sys.path.insert(0, HERE)
import pi_analyzer.mesh as pm  # noqa: E402  (private copy; identical to the repository with default switches)

MU, EPS = pm.MU, pm.EPS


class Sheet:
    """Mesh, stiffness with the contact edges, lumped mass and the coupling part of the consistent mass."""

    def __init__(self, polygon, h, ports, lattice="square", rule=True):
        pm.LATTICE = lattice
        try:
            contacts = np.array([p[:2] for p in ports], float)
            lands = np.array([p[2] for p in ports], float)
            self.points, self.faces, self.areas, self.pins = pm.triangulate(polygon, h, contacts, None, 1.25 * lands)
        finally:
            pm.LATTICE = "square"
        points, faces, areas = self.points, self.faces, self.areas
        n = len(points)
        corners = points[faces]
        e = np.roll(corners, -1, axis=1) - corners
        cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
        ia, ib = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
        w = cot.ravel()
        self.squares = np.zeros(len(ports))
        a, b, c = ia, ib, w
        if rule:
            tied = cKDTree(points).query_ball_point(points[self.pins], lands)
            self.tied = tied
            self.squares, extra, _ = pm.wells(points, ia, ib, w, self.pins, lands.copy(), tied, np.ones(len(ports)))
            a, b, c = np.r_[ia, extra[0]], np.r_[ib, extra[1]], np.r_[w, extra[2]]
        adj = sparse.coo_matrix((c, (a, b)), shape=(n, n)).tocsr()
        adj = adj + adj.T
        self.k = (sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj).tocsc()
        self.lumped = np.bincount(faces.ravel(), np.repeat(areas / 3, 3), minlength=n)
        off = sparse.coo_matrix((np.repeat(areas / 12, 3), (ia, ib)), shape=(n, n)).tocsr()
        self.off = off + off.T
        self.n = n

    def mass(self, alpha):
        """alpha * lumped + (1 - alpha) * consistent."""
        off = (1 - alpha) * self.off
        return (sparse.diags(self.lumped - np.asarray(off.sum(axis=1)).ravel()) + off).tocsc()

    def impedance(self, ys, yc, alpha=1.0):
        m = self.mass(alpha)
        rhs = np.zeros((self.n, len(self.pins)), complex)
        rhs[self.pins, np.arange(len(self.pins))] = 1.0
        z = np.empty((len(ys), len(self.pins), len(self.pins)), complex)
        for f, (s, c) in enumerate(zip(ys, yc)):
            v = splu((self.k + (c / s) * m).tocsc()).solve(rhs)
            z[f] = (v[self.pins] + np.diag(self.squares)) / s
        return z

    def eigen(self, count, alpha=1.0):
        """The lowest `count` nonzero values of k^2 in K phi = k^2 M phi."""
        m = self.mass(alpha)
        scale = 1 / self.lumped.mean()
        values = eigsh(self.k, k=count + 1, M=(m * scale).tocsc(), sigma=-1e-6, which="LM", return_eigenvectors=False)
        return np.sort(values)[1:] * scale


def stats(z, ref, i, j):
    """Relative error of |Z_ij| in percent: median, P90, max."""
    e = 100 * abs(abs(z[:, i, j]) / abs(ref[:, i, j]) - 1)
    return np.median(e), np.percentile(e, 90), e.max()
