"""Variants of the refinement loop for h.rail_loop: indicators, probe sets, marking.

Every indicator returns one array per sheet mesh, like adapt.indicators. eta_columns() is the program's
edge-jump indicator without the sum over columns, so that the columns can be combined differently.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.signal import find_peaks

import h
from h import adapt, red


# ----------------------------------------------------------------------------------------------
# indicators
# ----------------------------------------------------------------------------------------------
def eta_columns(mesh, volts):
    """Squared edge-jump indicator of every face for every column of `volts`: (faces, columns).

    adapt.indicators(mesh, volts, scale) == eta_columns(mesh, volts) @ scale, with exempt faces zero.
    """
    points, faces, cot, fraction, _, _, r, exempt = mesh
    a, b = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    keys = np.minimum(a, b).astype(np.int64) * len(points) + np.maximum(a, b)
    _, edge, count = np.unique(keys, return_inverse=True, return_counts=True)
    gather = sparse.csr_matrix((np.ones(len(edge)), (edge, np.arange(len(edge)))))
    v = volts[faces]
    out = -2 * (
        np.roll(cot, 1, axis=1)[..., None] * (v - np.roll(v, -1, axis=1))
        + np.roll(cot, -1, axis=1)[..., None] * (v - np.roll(v, 1, axis=1))
    ).reshape(-1, v.shape[2])
    jump = abs(gather @ out) ** 2 * np.where(count == 1, 1.0, 0.5)[:, None]
    eta = jump[edge].reshape(len(faces), 3, -1).sum(axis=1) / (fraction * r)[:, None]
    eta[exempt] = 0.0
    return eta


def volume_columns(mesh, volts, graph, specs, hz_coeff_cap):
    """Squared element-residual term of every face per column: area * |j w c' v|^2 * area, over the sheet conductance.

    The shunt capacitance of a sheet node is the lumped one of the program; its density on a face is the
    nodal value over the nodal area. `hz_coeff_cap` is |j w (1 - j loss)| of the cap stamp per column.
    Units match eta_columns after the common scale |alpha| / |Zii|: the caller divides by |alpha|^2.
    """
    raise NotImplementedError


def columns(graph, volts):
    """Per sheet: matrix (faces, probes * ports) of the plain indicator, and the fields."""
    fields = []
    for m in graph.meshes:
        u = graph.unknown[m[4]]
        fields.append(np.hstack([np.where(u[:, None] >= 0, v[u], 0) for v in volts]))
    return [eta_columns(m, f) for m, f in zip(graph.meshes, fields)], fields


def current(graph, specs, coeff, z, volts):
    """The program's indicator, rebuilt from columns (must equal adapt.indicators)."""
    cols, _ = columns(graph, volts)
    energy = np.maximum(abs(np.einsum("kii->ki", z)), 1e-300)
    return [c @ (coeff[:, specs.index(m[5]), None] / energy).ravel() for c, m in zip(cols, graph.meshes)]


def _pairs(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def goal(kind, self_terms=True):
    """Indicators that add the transfer impedances as goals.

    For Zij the dual field of port j's field is port i's field (same matrix, complex symmetric), so both are
    already there. With e_i(K) the square root of the plain indicator of port i on face K and E_i its sum:
      local  2 e_i(K) e_j(K) / |Zij|                                 residual times dual weight, face by face
      bet    (e_i(K)^2 sqrt(E_j / E_i) + e_j(K)^2 sqrt(E_i / E_j)) / |Zij|   Becker-Estecahandy-Trujillo weights
    Every term is relative to its own impedance, like the program's self terms (e_i(K)^2 / |Zii|).
    """

    def etas(graph, specs, coeff, z, volts):
        cols, _ = columns(graph, volts)
        nk, n = z.shape[0], z.shape[1]
        out = [np.zeros(len(m[1])) for m in graph.meshes]
        # Sums over all sheets, each with its own admittance: a port's field lives on every sheet of the rail.
        total = sum(
            c.sum(axis=0).reshape(nk, n) * coeff[:, specs.index(m[5]), None] for c, m in zip(cols, graph.meshes)
        )
        for c, m, acc in zip(cols, graph.meshes, out):
            alpha = coeff[:, specs.index(m[5])]
            c = c.reshape(len(c), nk, n)
            for k in range(nk):
                if self_terms:
                    acc += c[:, k] @ (alpha[k] / np.maximum(abs(np.diag(z[k])), 1e-300))
                for i, j in _pairs(n):
                    zij = max(abs(z[k, i, j]), 1e-300)
                    if kind == "local":
                        acc += 2 * alpha[k] * np.sqrt(c[:, k, i] * c[:, k, j]) / zij
                    else:
                        ei, ej = max(total[k, i], 1e-300), max(total[k, j], 1e-300)
                        acc += alpha[k] * (c[:, k, i] * np.sqrt(ej / ei) + c[:, k, j] * np.sqrt(ei / ej)) / zij
        return out

    return etas


def with_volume(graph, specs, coeff, z, volts):
    """Edge jumps plus the element residual j w c' v, which the program leaves out.

    The rail equation on a sheet is -div(y grad v) + j w c' v = port currents. For P1 the first term vanishes
    inside a face, so the element residual is the displacement current density j w c' v_h. Residual
    estimators add h_K^2 ||residual||^2_K to the edge term (MooAFEM examples/goalOrientedAFEM.m `estimate`,
    deal.II KellyErrorEstimator notes, MFEM KellyErrorEstimator notes). In the units of the program's
    indicator (edge current squared times sheet impedance) this is
        area_K * (sum of the nodal displacement currents of K / 3)^2-type term  ~  area_K * |J_K|^2 * area_K,
    with J_K the mean displacement current density of the face, times r / (|alpha| fraction).
    """
    cols, fields = columns(graph, volts)
    energy = np.maximum(abs(np.einsum("kii->ki", z)), 1e-300)
    nk, n = z.shape[0], z.shape[1]
    # Shunt capacitance of every node: the 'cap' stamps that end on the reference node 0.
    size = len(graph.unknown)
    out = []
    caps = np.zeros(size)
    kinds = {}
    for key, rows in graph.edges.items():
        if key[0] != "cap":
            continue
        block = np.asarray(rows, float)
        if not len(block):
            continue
        a, b, w = block[:, 0].astype(int), block[:, 1].astype(int), block[:, 2]
        to_ref = b == 0
        kinds.setdefault(key, np.zeros(size))
        np.add.at(kinds[key], a[to_ref], w[to_ref])
    for c, f, m in zip(cols, fields, graph.meshes):
        points, faces, cot, fraction, ids, key, r, exempt = m
        corners = points[faces]
        u_, v_ = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
        area = 0.5 * abs(u_[:, 0] * v_[:, 1] - u_[:, 1] * v_[:, 0])
        nodal = np.bincount(faces.ravel(), np.repeat(area / 3, 3), minlength=len(points))
        alpha = coeff[:, specs.index(key)]
        acc = c @ (alpha[:, None] / energy).ravel()
        for ckey, cap in kinds.items():
            density = cap[ids] / np.maximum(nodal, 1e-300)  # F per m2 at the nodes of this sheet
            if not density.any():
                continue
            wc = coeff[:, specs.index(ckey)]  # |j w (1 - j loss)| per probe
            # Displacement current through a face: mean over its corners of density * v, times its area.
            jk = (density[faces][:, :, None] * f[faces]).mean(axis=1) * area[:, None]  # (faces, columns), per unit |jw|
            vol = abs(jk) ** 2 * (r / fraction)[:, None]  # times sheet resistance: area * |J|^2 * area * r
            vol[exempt] = 0.0
            weight = (wc[:, None] ** 2 / (alpha[:, None] * energy)).ravel()
            acc = acc + vol @ weight
        out.append(acc)
    return out


def zz(graph, specs, coeff, z, volts):
    """Gradient-recovery (Zienkiewicz-Zhu type) indicator: face gradient against the area-weighted nodal average.

    eta_K^2 = area_K * fraction_K * mean over corners |G(v)(corner) - grad v|_K|^2 / r, then the program's scales.
    """
    energy = np.maximum(abs(np.einsum("kii->ki", z)), 1e-300)
    out = []
    for m in graph.meshes:
        points, faces, cot, fraction, ids, key, r, exempt = m
        u = graph.unknown[ids]
        f = np.hstack([np.where(u[:, None] >= 0, v[u], 0) for v in volts])
        p = points[faces]
        e1, e2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
        det = e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0]
        area = 0.5 * abs(det)
        d1, d2 = f[faces[:, 1]] - f[faces[:, 0]], f[faces[:, 2]] - f[faces[:, 0]]
        gx = (d1 * e2[:, 1, None] - d2 * e1[:, 1, None]) / det[:, None]
        gy = (-d1 * e2[:, 0, None] + d2 * e1[:, 0, None]) / det[:, None]
        w = area * fraction
        nodal_w = np.bincount(faces.ravel(), np.repeat(w, 3), minlength=len(points))
        scatter = sparse.csr_matrix((np.repeat(w, 3), (faces.ravel(), np.repeat(np.arange(len(faces)), 3))), shape=(len(points), len(faces)))
        rx = (scatter @ gx) / nodal_w[:, None]
        ry = (scatter @ gy) / nodal_w[:, None]
        dev = (abs(rx[faces] - gx[:, None]) ** 2 + abs(ry[faces] - gy[:, None]) ** 2).mean(axis=1)
        eta = dev * (w / r)[:, None]
        eta[exempt] = 0.0
        out.append(eta @ (coeff[:, specs.index(key), None] / energy).ravel())
    return out


def uniform(graph, specs, coeff, z, volts):
    """Every face alike: with share 1 the whole mesh is bisected."""
    return [np.where(m[7], 0.0, 1.0) for m in graph.meshes]


# ----------------------------------------------------------------------------------------------
# probe sets
# ----------------------------------------------------------------------------------------------
def extrema(hz, z, count, top=True):
    """Up to `count` frequencies at the most prominent maxima and minima of log |Zii| of any port, plus the top."""
    found = {}
    for i in range(z.shape[1]):
        y = np.log(abs(z[:, i, i]))
        for sign in (1, -1):
            idx, prop = find_peaks(sign * y, prominence=0.05)
            for k, p in zip(idx, prop["prominences"]):
                found[int(k)] = max(found.get(int(k), 0.0), float(p))
    order = sorted(found, key=found.get, reverse=True)
    chosen = []
    for k in order:
        # No two within three grid steps: they would read the same resonance.
        if all(abs(k - c) > 3 for c in chosen):
            chosen.append(k)
        if len(chosen) == count - bool(top):
            break
    picks = sorted({*chosen, *([len(hz) - 1] if top else [])})
    return hz[picks]


def peak_probes(case, job, count=6, points=361):
    """Probes at the peaks and valleys of the start mesh, found by one band sweep of its reduced model.

    Returns a callable for rail_loop(probes=...) and a dict that receives the chosen frequencies.
    """
    import rail

    memo = {}

    def probes(step, history):
        if "f" not in memo:
            graph = h.graph_at(case, job, {})
            hz = h.sweep(case, points)
            zc, _ = rail.zsweep(graph, hz, case.circuit)
            memo["f"] = extrema(hz, zc, count)
        return memo["f"]

    return probes, memo


def fractions(*values):
    return {"fractions": tuple(values)}


LOG12 = tuple(np.geomspace(1.0, 0.01, 12))
