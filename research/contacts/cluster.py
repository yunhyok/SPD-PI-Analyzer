"""Candidate (c): the contact rule for a cluster of lands, "wells for clusters".

The discrete problem on the rings around ALL lands of a cluster is solved once per land with the outer ring held
at the analytic field of that land's unit current in the local model (exact.Model: discs or point sources, in the
plane, next to one straight edge or in a right-angle corner). The difference between the analytic and the discrete
potentials of the lands is a small symmetric matrix dZ that is added to the impedance of the land vertices.
For one land without neighbours this is the v0.4.0 rule (squares = dZ > 0, self-term edges for dZ < 0).

stamp() puts dZ into the stiffness matrix: the positive diagonal part as series squares, the rest as
K + K_L B K_L^T with B = -(I + N K_LL)^-1 N (Woodbury; K_L = the rows of the land vertices), which changes the
land block of the inverse by exactly N and no other entry.
"""
import numpy as np
from scipy import sparse


def levels(adjacency, start, rings):
    n = adjacency.shape[0]
    level = np.full(n, -1)
    level[start] = 0
    front = np.asarray(start)
    for depth in range(1, rings + 1):
        nxt = np.unique(adjacency[front].indices)
        nxt = nxt[level[nxt] < 0]
        level[nxt] = depth
        front = nxt
    return level


def correction(lap, points, pins, model, rings=3, origin=0j, frame=1.0 + 0j, self_only=False):
    """dZ (lands x lands) for one cluster and the vertices inside its patch.

    `lap` is the plain P1 stiffness (no ties, no rule), `pins` the vertex of each land, `model` an exact.Model whose
    coordinates are (z - origin) * frame of the sheet coordinates.
    """
    k = lap.tocsr()
    level = levels(k, pins, rings)
    inner = np.flatnonzero((level >= 0) & (level < rings))
    outer = np.flatnonzero(level == rings)
    local = ((points[:, 0] + 1j * points[:, 1]) - origin) * frame
    held = model.field(local[outer])
    m = len(pins)
    a = k[inner][:, inner].toarray()
    rhs = -(k[inner][:, outer] @ held)
    at = np.searchsorted(inner, pins)
    if self_only:
        # one land at a time: the other lands are plain copper and the outer ring is that of this land alone
        dz = np.zeros((m, m))
        for i in range(m):
            lv = levels(k, [pins[i]], rings)
            inn, out = np.flatnonzero((lv >= 0) & (lv < rings)), np.flatnonzero(lv == rings)
            h = model.field(local[out])[:, i]
            r = -(k[inn][:, out] @ h)
            r[np.searchsorted(inn, pins[i])] += 1.0
            u = np.linalg.solve(k[inn][:, inn].toarray(), r)
            dz[i, i] = model.z[i, i] - u[np.searchsorted(inn, pins[i])]
        return dz, inner
    rhs[at, np.arange(m)] += 1.0
    u = np.linalg.solve(a, rhs)
    dz = model.z - u[at]
    return 0.5 * (dz + dz.T), inner


def stamp(lap, pins, dz, split="series"):
    """Series part and the modified stiffness that realise dz on the land vertices.

    split="series":  dz = diag(series) + N, N negative semidefinite by diagonal dominance (all coupling in K).
    split="multiport": dz = P + diag(v), v <= 0 the smallest per-land shift that leaves P diagonally dominant
                     (P is a passive series multiport between the contact nodes and the vertices, only v is in K).
    Returns the series part (vector or matrix P), K', the smallest eigenvalue of B.
    """
    k = lap.tocsr()
    m = len(pins)
    off = abs(dz).sum(axis=1) - abs(np.diag(dz))
    if split == "multiport":
        v = np.minimum(0.0, np.diag(dz) - off - 1e-3)
        series = dz - np.diag(v)
    else:
        series = np.maximum(0.0, np.diag(dz) + off)
        series = np.diag(series)
    n = dz - series
    series = series if split == "multiport" else np.diag(series)
    kll = k[pins][:, pins].toarray()
    b = -np.linalg.solve(np.eye(m) + n @ kll, n)
    b = 0.5 * (b + b.T)
    kl = k[:, pins].toarray()
    rows = np.flatnonzero(abs(kl).sum(axis=1) > 0)
    block = kl[rows] @ b @ kl[rows].T
    extra = sparse.csr_matrix((block.ravel(), (np.repeat(rows, len(rows)), np.tile(rows, len(rows)))), shape=k.shape)
    return series, (k + extra).tocsr(), np.linalg.eigvalsh(b).min()
