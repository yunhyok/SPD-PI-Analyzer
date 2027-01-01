"""Galerkin projection of the shared GND network, retaining the physical pad and plane currents."""

from __future__ import annotations

from dataclasses import dataclass
from threading import Lock

import numpy as np
import psutil
from scipy import sparse

from .reduce import admittance, factor

# Change of the port impedance that still calls for exact fields, and how often they may be added.
# Errors of up to four times the last change were seen on a board with a model for every capacitor.
SETTLED = 2.0e-3
ADDED = 64


@dataclass
class ReturnModel:
    drive: np.ndarray
    shunts: np.ndarray
    coefficients: np.ndarray
    stamps: np.ndarray
    # Contact columns, voltage fields on the nodes and their stamps, for a model to be extended.
    trial: tuple = ()


def contacts(ground, bridges):
    """Columns map return currents to nodes. The transpose samples the same pad voltages."""
    ids = [ground.negative]
    weights = [np.ones(len(ground.negative))]
    sizes = [1] * len(ground.negative)
    for bridge in bridges:
        if bridge.pins:
            nodes = np.array([ground.pins[k] for k in bridge.pins])
        else:
            nodes = np.empty(len(bridge.weights), np.int32)
            for layer, idx, xy in bridge.sites:
                nodes[idx] = ground.indices(layer, xy)
        ids.append(nodes)
        sizes.append(len(nodes))
        weights.append(bridge.weights)
    cols = np.repeat(np.arange(len(sizes)), sizes)
    return sparse.coo_matrix(
        (np.concatenate(weights), (np.concatenate(ids), cols)), shape=(ground.size, len(sizes))
    ).tocsr()


def metric(ground, coeff):
    """Nodal matrix. Magnitudes of the admittances make it a positive real reference problem."""
    edges = ground.edges
    if not edges:
        return sparse.csr_matrix((ground.size, ground.size))
    a, b = [np.concatenate([e[i] for e in edges]) for i in (1, 2)]
    y = np.concatenate([e[3] * c for e, c in zip(edges, coeff)])
    adj = sparse.csr_matrix((y, (a, b)), shape=(ground.size, ground.size))
    adj = adj + adj.T
    adj.eliminate_zeros()
    return (sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj).tocsr()


def hierarchy(matrix, direct=None):
    """An exact factor while it is sure to fit in memory, else multigrid levels for an iteration."""
    n = matrix.shape[0]
    if direct is None:
        # Sheets stacked through many vias fill like a volume, as n ** (4 / 3).
        # shortcut: the constant is a guess from synthetic stacks (35 to 70 bytes at peak on one
        # to three sheets, over 145 on sixteen); replace it by the measured fill of real boards
        need = 50 * matrix.dtype.itemsize * n ** (4 / 3)
        direct = n < 20000 or need < 0.5 * psutil.virtual_memory().available
    if direct:
        try:
            return [], factor(matrix)
        except MemoryError:
            pass
    import pyamg

    if np.iscomplexobj(matrix):
        # Levels of the magnitudes, a positive real problem, precondition the complex iteration.
        off = abs(matrix - sparse.diags(matrix.diagonal()))
        own = np.asarray(off.sum(axis=1) + abs(matrix.sum(axis=1))).ravel()
        matrix = (sparse.diags(own) - off).tocsr()
    # Aggregates smoothed along the strong couplings take a third to two thirds of the steps
    # that classical coarsening does on stacked sheets. pyamg starts its estimate of a spectral
    # radius from the global random state, which would make two runs differ.
    state = np.random.get_state()
    np.random.seed(0)
    try:
        mg = pyamg.smoothed_aggregation_solver(
            matrix, strength="evolution", max_coarse=2300, max_levels=15
        )
    finally:
        np.random.set_state(state)
    levels = []
    for level in mg.levels[:-1]:
        a = level.A
        # Weighted Jacobi with a row bound is stable for signed cotangent weights.
        d = 1.45 / np.asarray(abs(a).sum(axis=1)).ravel()
        levels.append((a, level.P, level.R, d[:, None]))
    return levels, factor(mg.levels[-1].A)


def _cycle(levels, lu, b, lock):
    if not levels:
        with lock:
            return lu.solve(b)
    a, p, r, d = levels[0]
    x = d * b
    x += d * (b - a @ x)
    x += p @ _cycle(levels[1:], lu, r @ (b - a @ x), lock)
    for _ in range(2):
        x += d * (b - a @ x)
    return x


def _trial(levels, lu, b, check, lock=None, warn=None, a=None, steps=None):
    if not levels:
        return lu.solve(b)
    if lock is None:
        lock = Lock()
    # Preconditioned conjugate gradients, to a residual that no longer shows in the impedance.
    # Without conjugation the recurrence also holds for a complex symmetric matrix. The real cycle
    # then takes the two parts of a complex residual as columns.
    a = levels[0][0] if a is None else a
    residual = b
    x = np.zeros_like(b)
    direction = previous = None
    # An exact complex field enters the impedance at its frequency with the square of its error. Every
    # resonance of the planes below that frequency takes steps, 520 in all on 400 by 300 mm at 2.5 GHz.
    exact = np.iscomplexobj(b)
    target = (1.0e-4 if exact else 1.0e-6) * np.linalg.norm(b, axis=0)
    for step in range(steps or (1000 if exact else 200)):
        check()
        if np.all(np.linalg.norm(residual, axis=0) <= target):
            break
        z = _cycle(levels, lu, residual.view(float), lock).view(residual.dtype)
        energy = np.einsum("ij,ij->j", residual, z)
        if step:
            beta = np.divide(energy, previous, out=np.zeros_like(energy), where=previous != 0)
            z += direction * beta
        direction = z
        applied = a @ direction
        norm = np.einsum("ij,ij->j", direction, applied)
        alpha = np.divide(energy, norm, out=np.zeros_like(energy), where=norm != 0)
        x += direction * alpha
        residual = residual - applied * alpha
        previous = energy
    else:
        if warn and np.any(np.linalg.norm(residual, axis=0) > target):
            warn("GND 전압 분포 반복 풀이 미수렴 · 가용 메모리 확보 후 재실행 권장")
    return x


def _sources(load, levels, lu, negative, importance, limit, spread, check):
    if load.shape[1] <= limit:
        return np.eye(load.shape[1])
    # Rank return-current patterns by their energy in the mesh. Keep every port group.
    active = np.unique(negative, return_index=True)[1]
    active = active[negative[active] != negative[0]]
    h = (load.tocsc()[:, len(negative) :] @ importance).tocsc()
    # The dense trial fields of both metrics stay within a quarter of the free memory.
    room = psutil.virtual_memory().available // (64 * load.shape[0]) - len(active)
    width = int(max(8, min(256, h.shape[1], room)))
    # A deterministic randomized range finder avoids a dense contact-by-contact impedance matrix.
    rng = np.random.default_rng(13437)
    sketch = rng.standard_normal((h.shape[1], min(h.shape[1], width + 16)))
    lock = Lock()

    def respond(b):
        """Voltages across the patterns. One multigrid cycle is close enough to rank them."""
        x = np.empty_like(b)

        def block(i):
            check()
            part = slice(i, i + 8)
            current = h @ b[:, part]
            x[:, part] = h.T @ (_cycle(levels, lu, current, lock) if levels else lu.solve(current))

        spread(block, b.shape[1])
        return x

    for _ in range(2):
        sketch = np.linalg.qr(respond(sketch), mode="reduced")[0]
    gram = sketch.T @ respond(sketch)
    energy, v = np.linalg.eigh((gram + gram.T) / 2)
    # What the patterns left out do to a port is settled by the fields that `extend` adds.
    width = max(8, min(width, np.count_nonzero(energy > 1.0e-4 * energy.max(initial=0.0))))
    directions = importance @ (sketch @ v[:, -width:])
    q = np.zeros((load.shape[1], len(active) + directions.shape[1]))
    q[active, np.arange(len(active))] = 1.0
    q[len(negative) :, len(active) :] = directions
    return q


def basis(matrix, f, negative, importance, check, limit=96, pool=None, warn=None):
    """Use one voltage gauge. Keep independent constant voltages for floating copper islands."""
    _, labels = sparse.csgraph.connected_components(matrix, directed=False)
    groups = np.unique(labels[f.nonzero()[0]])
    keep = np.isin(labels, groups)
    fixed = negative[0]
    keep[fixed] = False
    other = groups[groups != labels[fixed]]
    if len(other) > limit:
        raise ValueError("GND 메시의 분리된 영역이 너무 많습니다. 기준 비아 및 접점 확인 필요")
    if len(other):
        anchors = np.unique(labels, return_index=True)[1][other]
        keep[anchors] = False
    sub = matrix[keep][:, keep].tocsr()
    load = f[keep]
    if sub.shape[0]:
        levels, lu = hierarchy(sub)
        check()
        # Free memory bounds the dense work arrays in flight, the pool bounds the threads.
        count = psutil.virtual_memory().available // (len(labels) * 400 * matrix.dtype.itemsize)

        def spread(task, width):
            """Run a task on every block of eight columns. The blocks do not depend on the threads."""
            if pool and count > 1:
                for start in range(0, width, 8 * count):
                    list(pool.map(task, range(start, min(start + 8 * count, width), 8)))
            else:
                for i in range(0, width, 8):
                    task(i)

        q = _sources(load, levels, lu, negative, importance, limit, spread, check)
        u = np.zeros((len(labels), q.shape[1] + len(other)), matrix.dtype)
        lock = Lock()

        def solve_fields(i):
            check()
            part = slice(i, min(i + 8, q.shape[1]))
            b = load @ q[:, part]
            u[keep, part] = _trial(levels, lu, b, check, lock, warn, sub)

        spread(solve_fields, q.shape[1])
    else:
        u = np.zeros((len(labels), len(other)))
    for j, group in enumerate(other):
        u[labels == group, -1 - j] = 1.0
    return u


def _stamps(ground, fields, known, check, pool):
    """Stamps between all fields. Those of all but the last block of fields are known."""
    m = known.shape[1]
    size = m + fields[-1].shape[1]
    result = np.zeros((len(ground.edges), size, size))
    result[:, :m, :m] = known
    # A thread holds 32 MiB of voltage differences at a time. The sums do not depend on the threads.
    step = max(1, 2**22 // max(1, size))
    parts = [(i, start) for i, edge in enumerate(ground.edges) for start in range(0, len(edge[1]), step)]

    def rows(part):
        check()
        index, start = part
        _, a, b, w = ground.edges[index]
        s = slice(start, start + step)
        diff = np.column_stack([u[a[s]] - u[b[s]] for u in fields])
        return diff[:, m:].T @ (w[s, None] * diff)

    run = pool.map if pool and ground.size > 20000 else map
    for (index, _), new in zip(parts, run(rows, parts)):
        result[index, m:] += new
    result[:, :m, m:] = result[:, m:, :m].transpose(0, 2, 1)
    return result


def _current(b, jw, models):
    y = b.total * admittance(b.spec, jw, models)
    if b.sheet:
        key, k = b.sheet
        y += k * admittance(key, jw, models)
    return y


def tables(ground, bridges, hz, models):
    """Admittances of the return bridges and of the GND stamps at the given frequencies."""
    jw = 2j * np.pi * hz
    coeff = (
        np.column_stack([admittance(edge[0], jw, models) for edge in ground.edges])
        if ground.edges
        else np.empty((len(hz), 0), complex)
    )
    shunts = (
        np.column_stack([_current(b, jw, models) for b in bridges])
        if bridges
        else np.empty((len(hz), 0), complex)
    )
    return shunts, coeff


def project(ground, bridges, hz, models, importance, check, pool=None):
    shunts, coeff = tables(ground, bridges, hz, models)
    f = contacts(ground, bridges)
    limit = max(96, min(128, len(ground.negative)))
    # Return currents spread by resistance at the bottom of the sweep and by inductance at its top.
    u = np.column_stack(
        [
            basis(
                metric(ground, abs(c)),
                f,
                ground.negative,
                importance,
                check,
                limit,
                pool,
                ground.warnings.add,
            )
            for c in (coeff[-1], coeff[0])
        ]
    )
    return _galerkin(ground, f, [u], np.empty((len(ground.edges), 0, 0)), shunts, coeff, check, pool)


def extend(ground, model, coeff, sinks, check, pool=None):
    """The model with the exact voltages of the contact currents `sinks` at one frequency added.

    It is the model itself when the iteration for these voltages does not converge.
    """
    f, fields, stamps = model.trial
    n = sinks.shape[1]
    load = sparse.csr_matrix(f @ sinks)
    said = []
    v = basis(metric(ground, coeff), load, ground.negative, None, check, max(96, n), pool, said.append)
    if said:
        ground.warnings.update(said)
        return model
    # The real and the imaginary part are two fields.
    v = v[:, :n].view(float)
    return _galerkin(ground, f, [*fields, v], stamps, model.shunts, model.coefficients, check, pool)


def _galerkin(ground, f, fields, known, shunts, coeff, check, pool):
    probes = np.column_stack([f.T @ u for u in fields])
    stamps = _stamps(ground, fields, known, check, pool)
    # Whiten independent voltage fields before solving the frequency-dependent GND system.
    gram = np.einsum("i,ijk->jk", abs(coeff[-1]), stamps)
    norm = np.maximum(np.diag(gram), np.sum(probes**2, axis=0))
    scale = 1 / np.sqrt(np.maximum(norm, 1.0e-30))
    gram = gram + probes.T @ probes
    eig, rot = np.linalg.eigh(scale[:, None] * gram * scale)
    keep = eig > 1.0e-11 * max(1.0, eig[-1]) if len(eig) else np.array([], bool)
    transform = scale[:, None] * rot[:, keep] / np.sqrt(eig[keep])
    return ReturnModel(
        probes @ transform, shunts, coeff, transform.T @ stamps @ transform, (f, fields, stamps)
    )


def reduce_network(ground, local, hz, models, check, pool=None):
    bridges = []
    energy = []
    for ports, names, response, items in local:
        if not items:
            continue
        bridges.extend(items)
        # Retain correlated pad and displacement currents from the same excitation.
        y = np.column_stack([_current(b, 2j * np.pi * hz, models) for b in items])
        current = y[:, :, None] * response[:, len(ports) + len(names) :, : len(ports)]
        x = current.transpose(1, 0, 2).reshape(len(items), -1)
        values, v = np.linalg.eigh((x @ x.conj().T).real / x.shape[1])
        energy.append(sparse.coo_matrix(v * np.sqrt(np.clip(values, 0.005**2, 2.0**2))))
    importance = sparse.block_diag(energy, format="csr") if energy else sparse.csr_matrix((0, 0))
    return project(ground, bridges, hz, models, importance, check, pool)
