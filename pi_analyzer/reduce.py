"""Passive projection of the sparse nodal equations onto real voltage snapshots."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from .fields import skin_tanh
from .geometry import extract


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
    for i, j in graph.ports.values():
        u, v = roots[i], roots[j]
        if u == v:
            raise ValueError("포트 양극과 음극이 단락되어 있습니다.")
        if cluster[u] != cluster[v]:
            raise ValueError("포트의 전류 귀환 경로가 없습니다. 소자 연결, 평면 및 기준 NET 확인 필요")
        active[cluster[u]] = 0 if cluster[u] == cluster[0] else v
        pins.append((u, v))
    keep = np.isin(cluster, list(active)) & (np.arange(n) == roots)
    keep[list(active.values())] = False
    index = np.full(n, -1, int)
    index[keep] = np.arange(keep.sum())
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


def samples(hz):
    """Logarithmic sampling plus extra snapshots near high-frequency modes."""
    goals = np.r_[np.geomspace(hz[0], hz[-1], 11), np.linspace(hz[0], hz[-1], 7)]
    return sorted({int(np.argmin(abs(hz - x))) for x in goals})


def _pack(coeff, stamps, metal):
    """Share near-identical frequency functions between copper stamps at solver precision."""
    if len(metal) < 48:
        return coeff, stamps
    y = coeff[:, metal]
    idx = np.unique(np.linspace(0, len(y) - 1, 64, dtype=int))
    sample = y[idx] / np.maximum(np.max(abs(y[idx]), axis=1, keepdims=True), 1.0e-30)
    _, s, v = np.linalg.svd(np.vstack((sample.real, sample.imag)), full_matrices=False)
    v = v[s > s[0] * 1.0e-14]
    weights = y @ v.T
    if len(v) * 2 >= len(metal) or not np.allclose(weights @ v, y, rtol=1.0e-9, atol=1.0e-15):
        return coeff, stamps
    other = np.setdiff1d(np.arange(len(stamps)), metal)
    size = stamps.shape[-1]
    packed = np.empty((len(other) + len(v), size, size))
    packed[: len(other)] = stamps[other]
    full = np.zeros((len(v), len(stamps)))
    full[:, metal] = v
    np.matmul(full, stamps.reshape(len(stamps), -1), out=packed[len(other) :].reshape(len(v), -1))
    return np.column_stack((coeff[:, other], weights)), packed


def project(graph, hz, models):
    if not graph.edges:
        raise ValueError("해석 가능한 도체 또는 소자 경로가 없습니다.")
    specs, incidence, weights, types, rhs = _index(graph)
    jw = 2j * np.pi * hz
    coeff = np.stack([admittance(key, jw, models) for key in specs], axis=1)
    size, _count = rhs.shape
    if size <= 64:
        basis = np.eye(size)
    else:
        basis = [np.ones((size, 1))]
        grid = samples(hz)
        primary = len(graph.ports) + len(graph.taps)
        # Select the strongest independent return drives by shunt admittance.
        strengths = np.array(
            [abs(b.total * admittance(b.spec, jw, models)).max() for b, _ in graph.bridges]
        )
        extra = primary + np.argsort(-strengths, kind="stable")[: (6 if size > 15000 else 10)]
        for k in grid:
            y = coeff[k, types] * weights
            nodal = incidence.T @ incidence.multiply(y[:, None])
            try:
                lu = splu(nodal.tocsc(), permc_spec="MMD_AT_PLUS_A")
                probe = rhs[:, :primary]
                if k == grid[-1] or k == grid[0]:
                    probe = np.column_stack((probe, rhs[:, extra]))
                voltage = lu.solve(probe.astype(complex))
                del lu
            except RuntimeError as exc:
                raise ValueError(f"회로 행렬이 특이합니다 · {hz[k]:g} Hz") from exc
            if not np.isfinite(voltage).all():
                raise ValueError(f"전압 계산 실패 · {hz[k]:g} Hz")
            basis.extend([voltage.real, voltage.imag])
        snapshots = np.column_stack(basis)
        norms = np.linalg.norm(snapshots, axis=0)
        scaled = snapshots[:, norms > 0] / norms[norms > 0]
        u, s, _ = np.linalg.svd(scaled, full_matrices=False)
        basis = u[:, s > 1e-12 * s[0]]
        del snapshots, scaled, u
    drive = basis.T @ rhs
    # CSR matmul flattens dense inputs in row order on every stamp.
    basis = np.ascontiguousarray(basis)
    # Each stamp is real positive semidefinite. Keep all frequency dependence in the scalars.
    stamps = np.zeros((len(specs), basis.shape[1], basis.shape[1]))
    order = np.argsort(types, kind="stable")
    end = 0
    for k, count in enumerate(np.bincount(types)):
        start, end = end, end + count
        for pos in range(start, end, 16384):
            rows = order[pos : min(end, pos + 16384)]
            gradient = incidence[rows] @ basis
            stamps[k] += gradient.T @ (weights[rows, None] * gradient)
    coeff, stamps = _pack(coeff, stamps, [i for i, x in enumerate(specs) if x[0] == "metal"])
    return Reduced(
        list(graph.ports),
        list(graph.taps),
        graph.modes,
        size,
        graph.cells,
        coeff,
        stamps,
        drive,
        graph.warnings,
        [b for b, _ in graph.bridges],
        graph.boundaries,
        graph.subgrid,
    )


def prepare(job, hz, models):
    try:
        return project(extract(job, hz[-1]), hz, models)
    except (KeyError, IndexError, ValueError) as exc:
        raise ValueError(f"{job.name} · {exc}") from exc
