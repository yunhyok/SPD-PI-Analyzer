"""h-adaptation of the P1 sheets from the flux jumps of the port fields."""

from __future__ import annotations

import numpy as np
from scipy import sparse

# Impedance change between passes that ends refinement, and the most passes, per mesh choice.
MODES = {"uniform": None, "adaptive": (0.02, 4), "fine": (0.005, 8)}
FLOOR = 20e-6


def indicators(mesh, volts, scale):
    """Squared edge-residual indicator of every face, summed over the columns of `volts`.

    For P1 elements the element residual is dominated by the jump of the normal current
    across the edges. `scale` weights each column in units of its own excitation energy.
    """
    points, faces, cot, fraction, _, _, r, exempt = mesh
    a, b = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    keys = np.minimum(a, b).astype(np.int64) * len(points) + np.maximum(a, b)
    _, edge, count = np.unique(keys, return_inverse=True, return_counts=True)
    gather = sparse.csr_matrix((np.ones(len(edge)), (edge, np.arange(len(edge)))))
    jump = np.zeros(len(count))
    # A few columns at a time. All of them took several times the memory of the fields.
    for part in (slice(i, i + 8) for i in range(0, volts.shape[1], 8)):
        v = volts[:, part][faces]
        # Current leaving through the edge opposite a corner is minus twice its element residual.
        out = -2 * (
            np.roll(cot, 1, axis=1)[..., None] * (v - np.roll(v, -1, axis=1))
            + np.roll(cot, -1, axis=1)[..., None] * (v - np.roll(v, 1, axis=1))
        ).reshape(-1, v.shape[2])
        jump += abs(gather @ out) ** 2 @ scale[part]
    # An open copper edge carries no normal current. Its whole flux is the residual of one face.
    jump *= np.where(count == 1, 1.0, 0.5)
    eta = jump[edge].reshape(-1, 3).sum(axis=1) / (fraction * r)
    eta[exempt] = 0.0
    return eta


def mark(etas, share=0.5, least=0.2):
    """Doerfler bulk criterion over all sheets, and no fewer than a fixed part of the faces.

    The floor keeps a pass from adding a handful of vertices at one singular corner, which
    would make the change of impedance between passes a meaningless measure of convergence.
    """
    eta = np.concatenate(etas)
    order = np.argsort(-eta, kind="stable")
    total = np.cumsum(eta[order])
    chosen = np.zeros(len(eta), bool)
    if len(eta) and total[-1] > 0:
        count = max(int(np.searchsorted(total, share * total[-1])) + 1, int(least * len(eta)))
        chosen[order[:count]] = True
        chosen &= eta > 0
    return np.split(chosen, np.cumsum([len(e) for e in etas])[:-1])


def bisect(mesh, chosen, floor=FLOOR):
    """Midpoints of the longest edges along the propagation path of each selected face.

    Splitting only the selected faces leaves needle triangles behind. Rivara's path goes on to
    the neighbour across the longest edge until two faces share theirs, or the edge is open.
    """
    points, faces = mesh[0], mesh[1]
    corners = points[faces]
    ends = np.stack((np.roll(corners, -1, axis=1), np.roll(corners, 1, axis=1)), axis=2)
    lengths = np.linalg.norm(ends[:, :, 0] - ends[:, :, 1], axis=2)
    rows, longest = np.arange(len(faces)), np.argmax(lengths, axis=1)
    a, b = np.roll(faces, -1, axis=1), np.roll(faces, 1, axis=1)
    keys = np.minimum(a, b).astype(np.int64) * len(points) + np.maximum(a, b)
    own = keys[rows, longest]
    order = np.argsort(keys, axis=None, kind="stable")
    ranked = keys.ravel()[order]
    first = np.searchsorted(ranked, own)
    pair = order[np.stack((first, np.minimum(first + 1, len(order) - 1)))] // 3
    shared = ranked[np.minimum(first + 1, len(order) - 1)] == own
    across = np.where(shared, np.where(pair[0] == rows, pair[1], pair[0]), -1)
    current = np.flatnonzero(chosen & (lengths[rows, longest] >= 2 * floor))
    split = np.zeros(len(faces), bool)
    while len(current):
        split[current] = True
        beyond = across[current]
        onward = beyond >= 0
        onward[onward] = own[beyond[onward]] != own[current[onward]]
        current = np.unique(beyond[onward])
        current = current[~split[current]]
    return np.unique(ends[rows, longest].mean(axis=1)[split].round(12), axis=0)


def settled(cells, changes, tolerance):
    """Whether the mesh is fine enough, from the cells and the change of every pass. The first is None.

    The changes do not fall steadily, and a single one below the tolerance can be chance. It takes
    two in a row, or one that leaves an error below the tolerance. The error of P1 elements falls as
    one over the cells, so that what is left is the change over the relative growth of this pass.
    """
    prior, change = changes[-2:]
    growth = min(1.0, cells[-1] / cells[-2] - 1)
    return change < tolerance * (1.0 if prior is not None and prior < tolerance else growth)


def refine(seeds, meshes, fields, scales):
    """Add the bisection vertices of the marked faces to `seeds`.

    Returns how many there are, zero where no edge is long enough, or None if the fields are not numbers.
    """
    etas = [indicators(mesh, volts, scale) for mesh, volts, scale in zip(meshes, fields, scales)]
    if not all(np.isfinite(eta).all() for eta in etas):
        return None
    grown = 0
    for index, (mesh, chosen) in enumerate(zip(meshes, mark(etas))):
        points = bisect(mesh, chosen)
        if len(points):
            seeds[index] = np.vstack((seeds[index], points)) if index in seeds else points
            grown += len(points)
    return grown
