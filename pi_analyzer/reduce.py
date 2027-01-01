"""Passive projection of the sparse nodal equations onto real voltage snapshots."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from math import isqrt, log2

import numpy as np
import psutil
from scipy import sparse
from scipy.sparse.linalg import splu
from threadpoolctl import threadpool_limits

from .adapt import refine, settled
from .fields import skin_tanh
from .geometry import extract, sheets


@dataclass
class Reduced:
    ports: list[int]
    taps: list[tuple[str, str, int]]
    modes: list
    size: int
    cells: int
    coefficients: np.ndarray
    stamps: np.ndarray
    drive: np.ndarray
    warnings: set[str]
    bridges: list
    boundaries: int
    subgrid: int
    # Refinement passes, the last measured change, the starting cell count, and whether it settled.
    refinement: tuple = (0, None, 0, True)
    # The stamp keys and how the copper functions are packed, for `coefficients` at other frequencies.
    law: tuple = ()


_halt = None


def watch(halt):
    """Pool initializer. A worker then stops its rail group once the semaphore `halt` is released."""
    global _halt
    _halt = halt
    # A spawned worker does not inherit the caller's limit, and BLAS threads only slow SuperLU down.
    threadpool_limits(limits=1, user_api="blas")


def halted():
    if _halt is not None and _halt.acquire(False):
        _halt.release()
        raise InterruptedError("해석을 취소했습니다.")


# Fractions of the top frequency at which refinement is steered and its convergence is read.
PROBES = (1.0, 0.7, 0.4, 0.2, 0.1, 0.01)


def factor(matrix):
    """Sparse LU of a nodal matrix, which is structurally symmetric with a dominant diagonal.

    SuperLU then orders and predicts fill from A'+A. Row pivoting stays at threshold one.
    """
    try:
        return splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True})
    except RuntimeError as exc:
        raise ValueError("회로 행렬이 특이합니다") from exc


def concurrent(size, threads, count):
    """Factorizations that fit in free memory at once. Fill of a planar mesh grows as n log n."""
    need = 160 * size * log2(size + 2)
    return max(1, min(threads, count, int(psutil.virtual_memory().available * 0.5 // need)))


def admittance(spec, jw, models):
    kind, *args = spec
    if kind == "part":
        model, r, ell = args
        return 1 / (models[model] + r + jw * ell)
    if kind == "cap":
        return jw * complex(1.0, -args[0])
    tau, skin = args
    if skin:
        u = np.sqrt(jw * skin)
        return 1 / (u / skin_tanh(u) + jw * tau)
    return 1 / (1 + jw * tau)


def _index(graph):
    """Select just the components connected to a measurement and remove a gauge per island."""
    roots = np.fromiter((graph.root(i) for i in range(len(graph.parent))), np.int32)
    groups, edges = zip(*graph.edges.items())
    branches = np.vstack([np.asarray(edge, dtype=float) for edge in edges])
    a, b = roots[branches[:, :2].astype(np.int32)].T
    n = len(roots)
    categories = np.repeat(np.arange(len(edges)), [len(e) for e in edges])
    parts = np.array([group[0] == "part" for group in groups])[categories]
    # A shunt capacitance to the reference must not disguise a missing copper contact.
    if parts.any():
        connected = np.array([group[0] != "cap" for group in groups])[categories]
        aa, bb = a[connected], b[connected]
        wires = (aa != 0) & (bb != 0)
        wiring = sparse.coo_matrix((np.ones(wires.sum()), (aa[wires], bb[wires])), shape=(n, n))
        _, via = sparse.csgraph.connected_components(wiring, directed=False)
        driven = {via[roots[i]] for port in graph.ports.values() for i in port if roots[i]}
        loaded = parts & ((a == 0) | (b == 0))
        isolated = loaded & ~np.isin(via[np.maximum(a, b)], list(driven))
        if isolated.any():
            graph.warnings.add(
                f"포트까지 도체 경로가 없는 소자 {isolated.sum()}개 · 패드와 평면 연결 확인 필요"
            )
    adjacency = sparse.coo_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
    _, cluster = sparse.csgraph.connected_components(adjacency, directed=False)
    active, pins = {}, []
    for k, (i, j) in graph.ports.items():
        u, v = roots[i], roots[j]
        if u == v:
            raise ValueError(f"P{k + 1} · 포트 양극과 음극이 단락되어 있습니다.")
        if cluster[u] != cluster[v]:
            raise ValueError(
                f"P{k + 1} · 포트의 전류 귀환 경로가 없습니다. 소자 연결, 평면 및 기준 NET 확인 필요"
            )
        active[cluster[u]] = 0 if cluster[u] == cluster[0] else v
        pins.append((u, v))
    keep = np.isin(cluster, list(active)) & (np.arange(n) == roots)
    keep[list(active.values())] = False
    index = np.full(n, -1, int)
    index[keep] = np.arange(keep.sum())
    graph.unknown = index[roots]
    real = np.isin(cluster[a], list(active))
    types = categories[real]
    weights = branches[real, 2]
    m = len(types)
    jj = index[np.r_[a[real], b[real]]]
    valid = jj >= 0
    ii = np.tile(np.arange(m), 2)
    values = np.r_[np.ones(m), -np.ones(m)]
    incidence = sparse.csr_matrix((values[valid], (ii[valid], jj[valid])), shape=(m, int(keep.sum())))
    if graph.parallel or graph.bundles:
        start = dict(zip(groups, np.cumsum([0] + [len(e) for e in edges])))
        locations = np.cumsum(real) - 1
    if graph.parallel:
        pair = np.asarray([[start[key] + i for key, i in rows] for rows in graph.parallel])
        pair = pair[real[pair].all(axis=1)]
        p, q = (np.cumsum(real)[pair] - 1).T
        diagonal = np.ones(m)
        diagonal[p] = 1 / np.sqrt(2)
        diagonal[q] = -1 / np.sqrt(2)
        mix = sparse.csr_matrix(
            (np.full(2 * len(p), 1 / np.sqrt(2)), (np.r_[p, q], np.r_[q, p])), shape=(m, m)
        )
        incidence = (sparse.diags(diagonal) + mix) @ incidence
    if graph.bundles:
        groups = list(groups)
        for edges_b, skin, tau, loss in graph.bundles:
            ids = np.array([start[key] + i for key, i in edges_b])
            sel = real[ids]
            if sel.sum() < 2:
                continue
            slots = locations[ids[sel]]
            values, rot = np.linalg.eigh(tau[sel][:, sel])
            if values[0] <= 0:
                graph.warnings.add("근접 중복 비아의 상호 인덕턴스 제외")
                continue
            types[slots] = np.arange(len(slots)) + len(groups)
            extra = np.diag(rot.T @ loss[sel][:, sel] @ rot)
            groups.extend(("metal", t, skin * (1 + d) ** 2) for t, d in zip(values, extra))
            rows, cols = np.meshgrid(slots, slots, indexing="ij")
            delta = sparse.coo_matrix(
                ((rot.T - np.eye(len(slots))).ravel(), (rows.ravel(), cols.ravel())), shape=(m, m)
            )
            incidence = incidence + delta @ incidence
    drive = np.zeros((incidence.shape[1], len(pins) + len(graph.taps) + len(graph.bridges)))
    for k, (u, v) in enumerate(pins):
        for p, sign in ((u, 1), (v, -1)):
            if index[p] >= 0:
                drive[index[p], k] += sign
    for k, taps in enumerate([*graph.taps.values(), *(v for _, v in graph.bridges)], len(pins)):
        for i, c in taps:
            if index[roots[i]] >= 0:
                drive[index[roots[i]], k] += c
        if not np.any(drive[:, k]):
            raise ValueError("평면 결합 지점이 포트와 연결되지 않았습니다.")
    return groups, incidence, weights, types, drive


def span(a, threads=1, check=halted, scale=None):
    """Orthonormal basis of the columns of a tall matrix, down to 1e-12 of `scale`.

    That is the largest singular value unless the columns are remainders of larger ones.
    Row blocks of a fixed height are reduced by QR in threads, so the result does not depend on
    their number. The stacked triangles carry the singular values and turn each Q into its
    share of the left singular vectors.
    """
    rows, cols = a.shape
    # shortcut: the stacked triangles are decomposed on one thread (about cols/height of the work),
    # reduce them as a tree when a rail has more cores than blocks
    height = cols * max(2, isqrt(rows // cols))
    cuts = list(range(0, rows, height))
    if len(cuts) > 1 and rows - cuts[-1] < cols:
        cuts.pop()
    parts = [slice(i, j) for i, j in zip(cuts, [*cuts[1:], rows])]

    def triangle(part):
        check()
        return np.linalg.qr(a[part])

    with ThreadPoolExecutor(threads) as pool:
        q, r = zip(*pool.map(triangle, parts))
        w, s, _ = np.linalg.svd(np.vstack(r), full_matrices=False)
        w = w[:, s > 1e-12 * (scale or s[0])]
        basis = np.empty((rows, w.shape[1]))
        at = np.cumsum([0, *map(len, r)])

        def lift(i):
            check()
            basis[parts[i]] = q[i] @ w[at[i] : at[i + 1]]

        list(pool.map(lift, range(len(parts))))
    return basis


def samples(hz):
    """Logarithmic sampling plus extra snapshots near high-frequency modes."""
    goals = np.r_[np.geomspace(hz[0], hz[-1], 11), np.linspace(hz[0], hz[-1], 7)]
    return sorted({int(np.argmin(abs(hz - x))) for x in goals})


def _pack(coeff, stamps, metal):
    """Share near-identical frequency functions between copper stamps at solver precision.

    Returns the stamps and, when they were packed, the columns kept and the shared functions.
    """
    if len(metal) < 48:
        return stamps, None
    y = coeff[:, metal]
    idx = np.unique(np.linspace(0, len(y) - 1, 64, dtype=int))
    sample = y[idx] / np.maximum(np.max(abs(y[idx]), axis=1, keepdims=True), 1.0e-30)
    _, s, v = np.linalg.svd(np.vstack((sample.real, sample.imag)), full_matrices=False)
    v = v[s > s[0] * 1.0e-14]
    if len(v) * 2 >= len(metal) or not np.allclose(y @ v.T @ v, y, rtol=1.0e-9, atol=1.0e-15):
        return stamps, None
    other = np.setdiff1d(np.arange(len(stamps)), metal)
    size = stamps.shape[-1]
    packed = np.empty((len(other) + len(v), size, size))
    packed[: len(other)] = stamps[other]
    full = np.zeros((len(v), len(stamps)))
    full[:, metal] = v
    np.matmul(full, stamps.reshape(len(stamps), -1), out=packed[len(other) :].reshape(len(v), -1))
    return packed, (other, np.asarray(metal), v)


def coefficients(law, hz, models):
    """Frequency functions of the stamps of a reduced system, at any frequencies in its band."""
    specs, pack = law
    coeff = np.stack([admittance(key, 2j * np.pi * hz, models) for key in specs], axis=1)
    if pack is None:
        return coeff
    other, metal, v = pack
    return np.column_stack((coeff[:, other], coeff[:, metal] @ v.T))


def _galerkin(basis, incidence, weights, types, count, threads, check):
    """A real positive semidefinite stamp per frequency function. The scalars keep the frequency."""
    # CSR matmul flattens dense inputs in row order on every stamp.
    basis = np.ascontiguousarray(basis)
    stamps = np.zeros((count, basis.shape[1], basis.shape[1]))
    order = np.argsort(types, kind="stable")
    chunks = []
    end = 0
    for k, members in enumerate(np.bincount(types)):
        start, end = end, end + members
        chunks.extend((k, order[pos : min(end, pos + 16384)]) for pos in range(start, end, 16384))

    def product(chunk):
        check()
        rows = chunk[1]
        gradient = incidence[rows] @ basis
        return gradient.T @ (weights[rows, None] * gradient)

    # A chunk in flight holds two dense blocks of its rows. Sums are taken in the order of the chunks.
    room = psutil.virtual_memory().available * 0.25 // (2 * 8 * 16384 * basis.shape[1] + 1)
    width = int(max(1, min(threads, room)))
    with ThreadPoolExecutor(width) as pool:
        for first in range(0, len(chunks), width):
            wave = chunks[first : first + width]
            for (k, _), part in zip(wave, pool.map(product, wave)):
                stamps[k] += part
    return stamps


# Change of the reduced response that still calls for a snapshot, how many may be added, and the dense
# work of one comparison in frequencies times unknowns cubed. What a last snapshot changes is not the
# error that is left: 1.2e-5 was seen before 4.5e-3, and 1e-4 is wanted.
SETTLED = 1.0e-6
ADDED = 128
PASS = 2**32


def project(graph, hz, models, threads=1, check=halted):
    if not graph.edges:
        raise ValueError("해석 가능한 도체 또는 소자 경로가 없습니다.")
    specs, incidence, weights, types, rhs = _index(graph)
    jw = 2j * np.pi * hz
    coeff = np.stack([admittance(key, jw, models) for key in specs], axis=1)
    size, _count = rhs.shape
    if size <= 64:
        basis = np.eye(size)
        stamps = _galerkin(basis, incidence, weights, types, len(specs), threads, check)
    else:
        grid = samples(hz)
        primary = len(graph.ports) + len(graph.taps)
        # Select the strongest independent return drives by shunt admittance.
        strengths = np.array(
            [abs(b.total * admittance(b.spec, jw, models)).max() for b, _ in graph.bridges]
        )
        extra = primary + np.argsort(-strengths, kind="stable")[: (6 if size > 15000 else 10)]
        ends = grid[0], grid[-1]
        # A constant, then the real and the imaginary voltages of every sample side by side.
        at = np.cumsum([1, *(2 * (primary + len(extra) * (k in ends)) for k in grid)])
        # Column-major: a sample fills whole columns, and each norm sums one contiguous column.
        snapshots = np.ones((size, at[-1]), order="F")

        def voltages(k, probe):
            check()
            y = coeff[k, types] * weights
            nodal = incidence.T @ incidence.multiply(y[:, None])
            try:
                lu = factor(nodal)
            except ValueError as exc:
                raise ValueError(f"{exc} · {hz[k]:g} Hz") from exc
            voltage = lu.solve(probe.astype(complex))
            if not np.isfinite(voltage).all():
                raise ValueError(f"전압 계산 실패 · {hz[k]:g} Hz")
            return voltage

        def snapshot(item):
            start, k = item
            probe = rhs[:, :primary]
            if k in ends:
                probe = np.column_stack((probe, rhs[:, extra]))
            voltage = voltages(k, probe)
            half = voltage.shape[1]
            snapshots[:, start : start + half] = voltage.real
            snapshots[:, start + half : start + 2 * half] = voltage.imag

        def moved(watch):
            """Largest scaled change per drive that the columns of the basis from `old` on make."""
            drive, flat = basis.T @ rhs, stamps.reshape(len(stamps), -1)
            order, many = drive.shape
            step = max(1, 2**25 // (16 * order**2))

            def solve(part):
                check()
                nodal = (coeff[part] @ flat).reshape(len(part), order, order)
                # The model before is the leading block: one elimination gives its response and the change.
                load = np.broadcast_to(drive[:old], (len(part), old, many))
                x = np.linalg.solve(
                    nodal[:, :old, :old], np.concatenate((load, nodal[:, :old, old:]), axis=2)
                )
                left = nodal[:, old:, :old] @ x
                rest = drive[old:] - left[:, :, :many]
                gain = rest.transpose(0, 2, 1) @ np.linalg.solve(
                    nodal[:, old:, old:] - left[:, :, many:], rest
                )
                scale = np.sqrt(abs(np.einsum("fii->fi", drive[:old].T @ x[:, :, :many] + gain)))
                bound = scale[:, :, None] * scale[:, None, :]
                change = np.divide(abs(gain), bound, out=np.zeros(bound.shape), where=bound > 0)
                # Return bridges act through the GND network, which is itself reduced to a percent.
                change[:, primary:] *= SETTLED / 0.01
                change[:, :primary, primary:] *= SETTLED / 0.01
                return change.max(axis=2)

            return np.concatenate(
                list(pool.map(solve, [watch[i : i + step] for i in range(0, len(watch), step)]))
            )

        # SuperLU and LAPACK release the interpreter lock. Each frequency is independent.
        with ThreadPoolExecutor(concurrent(size, threads, len(grid))) as pool:
            list(pool.map(snapshot, zip(at, grid)))
            # The constant, every second sample and the last one, for the check below.
            half = np.zeros(at[-1], bool)
            half[0] = True
            for i in sorted({*range(0, len(grid), 2), len(grid) - 1}):
                half[at[i] : at[i + 1]] = True
            norms = np.linalg.norm(snapshots, axis=0)
            if not norms.all():
                snapshots, half, norms = snapshots[:, norms > 0], half[norms > 0], norms[norms > 0]
            snapshots /= norms
            basis = span(snapshots, threads, check)
            # A plane with more modes in the band than its few drives span is wrong between the
            # snapshots, and nothing in the reduced model shows it. Snapshots of the drives whose
            # response still moves are therefore added where it moves most, starting from the
            # change that half of the snapshots make.
            # shortcut: rails reduced to more than 320 unknowns are not checked and none grows past
            # 768, the dense solves of a check would rival the sweep. Nine such models were right to
            # 1.3e-7 where the mesh resolves the band, which is up to about 80 modes a plane. Where
            # the mesh warns that it does not they can be wrong, by 0.45 with 20 ports on 240 x 170
            # mm to 6 GHz: check those as well when such sweeps matter
            checked = basis.shape[1] <= 320
            if checked:
                # Half of the snapshots come first, so that their model is the leading block. They are cut
                # at 1e-8: smooth snapshots depend on each other, and at 1e-12 half of them often span
                # the space of all, which then agrees with itself whatever it misses.
                inner = span((basis.T @ snapshots)[:, half], threads, check, 1.0e4)
                basis, old = basis @ np.linalg.qr(inner, mode="complete")[0], inner.shape[1]
            del snapshots
            stamps = _galerkin(basis, incidence, weights, types, len(specs), threads, check)
            most = len(grid) + ADDED
            while checked:
                # A pass costs about as many dense solves as the first one, however the model grows. The
                # points that it leaves out have their turn before the model counts as settled.
                stride = max(1, min(-(-len(hz) * basis.shape[1] ** 3 // PASS), len(hz) // 65))
                for turn in range(stride):
                    watch = np.arange(turn, len(hz), stride)
                    change = moved(watch)
                    # The model is exact at its snapshots, so they show nothing of the other frequencies.
                    # Nor do their twins: the two progressions of a band can meet up to rounding.
                    change[np.isclose(hz[watch, None], hz[grid], 1e-9).any(axis=1)] = 0.0
                    if change.max() >= SETTLED:
                        break
                else:
                    break
                if len(grid) == most or basis.shape[1] > 768:
                    graph.warnings.add(
                        "전원망 축소 모델 미수렴 · 평면 공진이 많은 대역의 오차 가능 · 주파수 범위 분할 권장"
                    )
                    break
                k = change.max(axis=1).argmax()
                grid.append(watch[k])
                voltage = voltages(watch[k], rhs[:, change[k] >= SETTLED])
                fresh = np.column_stack((voltage.real, voltage.imag))
                norms = np.linalg.norm(fresh, axis=0)
                fresh = fresh[:, norms > 0] / norms[norms > 0]
                # Twice, because rounding of the first projection shows in the smallest additions.
                for _ in range(2):
                    if fresh.shape[1]:
                        fresh = span(fresh - basis @ (basis.T @ fresh), threads, check, 1.0)
                basis, old = np.column_stack((basis, fresh)), basis.shape[1]
                stamps = _galerkin(basis, incidence, weights, types, len(specs), threads, check)
    drive = basis.T @ rhs
    stamps, pack = _pack(coeff, stamps, [i for i, x in enumerate(specs) if x[0] == "metal"])
    law = (list(specs), pack)
    return Reduced(
        list(graph.ports),
        list(graph.taps),
        graph.modes,
        size,
        graph.cells,
        coefficients(law, hz, models),
        stamps,
        drive,
        graph.warnings,
        [b for b, _ in graph.bridges],
        graph.boundaries,
        graph.subgrid,
        law=law,
    )


def _probe(graph, hz, models, threads, check):
    """Port impedance and the port voltages on every node at a few frequencies."""
    specs, incidence, weights, types, rhs = _index(graph)
    ports = rhs[:, : len(graph.ports)]
    coeff = np.stack([admittance(key, 2j * np.pi * hz, models) for key in specs], axis=1)

    def solve(row):
        check()
        nodal = incidence.T @ incidence.multiply((row[types] * weights)[:, None])
        return factor(nodal).solve(ports.astype(complex))

    with ThreadPoolExecutor(concurrent(len(rhs), threads, len(hz))) as pool:
        volts = list(pool.map(solve, coeff))
    return list(specs), abs(coeff), np.array([ports.T @ v for v in volts]), volts


def refined(job, hz, models, tolerance, passes, threads=1, check=halted, note=None):
    """Refine the sheets of one rail group until the probed port impedance settles."""
    grid = sorted({int(np.argmin(abs(hz - f))) for f in hz[-1] * np.array(PROBES)})
    local = {k: v[grid] for k, v in models.items()}
    calls = []
    base = extract(job, hz[-1], calls)
    seeds, last, cells, changes = {}, None, [], [None]
    for step in range(passes + 1):
        check()
        graph = sheets(job, base, calls, seeds, check)
        cells.append(graph.cells)
        # A rail without sheets has nothing to refine.
        done = not graph.meshes
        if done:
            break
        specs, coeff, z, volts = _probe(graph, hz[grid], local, threads, check)
        if last is not None:
            moved = [np.linalg.norm(a - b) / np.linalg.norm(a) for a, b in zip(z, last)]
            changes.append(float(np.max(moved)))
            done = settled(cells, changes, tolerance)
        if note:
            note(step, graph.cells, changes[-1])
        if done or step == passes:
            break
        last = z
        energy = np.maximum(abs(np.einsum("kii->ki", z)), 1e-300)
        fields, scales = [], []
        for mesh in graph.meshes:
            u = graph.unknown[mesh[4]]
            fields.append(np.hstack([np.where(u[:, None] >= 0, v[u], 0) for v in volts]))
            scales.append((coeff[:, specs.index(mesh[5]), None] / energy).ravel())
        grown = refine(seeds, graph.meshes, fields, scales)
        # A mesh that cannot be split any further is not short of refinement.
        done = grown == 0 and (changes[-1] or 0) < tolerance
        if not grown or graph.cells + 2 * grown > max(4 * cells[0], cells[0] + 20000):
            break
    return graph, (step, changes[-1], cells[0], done)


def prepare(job, hz, models, mesh=None, threads=1, check=halted, note=None):
    try:
        if mesh is None:
            return project(extract(job, hz[-1]), hz, models, threads, check)
        graph, refinement = refined(job, hz, models, *mesh, threads, check, note)
        system = project(graph, hz, models, threads, check)
        system.refinement = refinement
        return system
    except (KeyError, IndexError) as exc:
        raise ValueError(f"{job.name} · 필수 도체 정보 누락 · {exc}") from exc
    except ValueError as exc:
        raise ValueError(f"{job.name} · {exc}") from exc
