"""Couple low-order electric and magnetic fields on independently meshed copper islands."""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil, pi, sqrt

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree


@dataclass
class Modes:
    keys: list
    fields: dict
    resistance: float
    inductance: float
    skin: float
    loss: float


def quadrature(region):
    """Share the same XY integration sites on both faces. Total overlap area is exact."""
    x0, y0, x1, y1 = region.bounds
    h = max(0.12e-3, sqrt((x1 - x0) * (y1 - y0) / 650))
    nx, ny = [max(1, min(128, ceil(d / h))) for d in (x1 - x0, y1 - y0)]
    x, y = np.meshgrid(
        x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx, y0 + (np.arange(ny) + 0.5) * (y1 - y0) / ny
    )
    sh.prepare(region)
    used = sh.contains_xy(region, x, y)
    if not used.any():
        return np.array(region.representative_point().coords)
    return np.column_stack((x[used], y[used]))


def _modes(xy, mass, a, b, weights, wavelength):
    """K phi = lambda M phi with an open boundary, unit RMS and an explicit constant mode."""
    n = len(xy)
    extent = np.max(np.ptp(xy, axis=0))
    count = min(n - 1, 5, 1 + int(5 * extent / wavelength))
    if count <= 1:
        return np.ones((n, 1)), np.zeros(1)
    adj = sparse.coo_matrix((weights, (a, b)), shape=(n, n)).tocsr()
    adj = adj + adj.T
    k = sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj
    inv = sparse.diags(1 / np.sqrt(mass))
    values, basis = eigsh(
        (inv @ k @ inv).tocsc(),
        k=min(n - 1, count + 2),
        sigma=-1 / extent**2,
        v0=np.linspace(0.5, 1.5, n),
        tol=1e-7,
    )
    # Equal standing waves are kept together. The mesh would pick one of them at random.
    while count < len(values) and values[count] < 1.02 * values[count - 1]:
        count += 1
    values, basis = values[:count], basis[:, :count]
    values[0] = 0
    if np.any(values[1:] <= 0):
        raise ValueError("평면 모드 고유값 확인 필요")
    basis = inv @ basis * sqrt(mass.sum())
    basis[:, 0] = 1
    return basis, values


def _normalize(fields, index):
    # Limit the sampled overlap energy to the energy retained in the local FEM basis.
    blocks = [d[index] for d in fields.values()]
    gram = sum(u.T @ u for u in blocks)
    val, vec = np.linalg.eigh(gram)
    if val[-1] > 1:
        op = (vec / np.sqrt(np.maximum(val, 1))) @ vec.T
        for u in blocks:
            u[:] = u @ op


def attach(graph, name, sheet, poly, points, faces, areas, mass, ids, modal, r, ell, skin):
    zones = {}
    for pair, (points_xy, cfrac, hfrac) in sheet.contacts.items():
        pos = np.flatnonzero(sh.intersects_xy(poly, *points_xy.T))
        if len(pos):
            zones[pair] = (pos, points_xy[pos], cfrac / len(points_xy), hfrac / len(points_xy))
    if not zones:
        return
    basis, values = modal
    keys = []
    for mode in basis.T:
        key = (name, sheet.layer, len(graph.taps))
        graph.taps[key] = list(zip(ids, mass * mode / mass.sum()))
        keys.append(key)
    corners = points[faces]
    ctr = corners.mean(axis=1)
    tree = cKDTree(ctr)
    diff = np.roll(corners, -1, axis=1) - np.roll(corners, 1, axis=1)
    grad = np.stack((diff[:, :, 1], -diff[:, :, 0]), axis=2) / (2 * areas[:, None, None])
    gradients = grad.transpose(0, 2, 1) @ basis[faces]
    gradients[:, :, 0] = 0
    centers = basis[faces].mean(axis=1)
    fields = {}
    for pair, (site, xy, cfrac, hfrac) in zones.items():
        candidates = tree.query(xy, k=np.arange(1, 1 + min(12, len(faces))))[1]
        delta = xy[:, None] - ctr[candidates]
        bary = 1 / 3 + np.einsum("nki,nkji->nkj", delta, grad[candidates])
        # Prefer a containing element, then the least extrapolation at a simplified boundary.
        nearest = candidates[np.arange(len(xy)), np.argmax(bary.min(axis=2), axis=1)]
        slopes = gradients[nearest]
        el = centers[nearest] + np.einsum("id,idm->im", xy - ctr[nearest], slopes)
        el *= sqrt(cfrac * sheet.shape.area / poly.area)
        mag = slopes.reshape(-1, len(keys)) * sqrt(hfrac * sheet.shape.area)
        fields[pair] = (site, el, mag)
    _normalize(fields, 1)
    norm = np.sqrt(np.maximum(values * poly.area, 1e-30))
    for _, _, mag in fields.values():
        mag /= norm
    _normalize(fields, 2)
    for _, _, mag in fields.values():
        mag *= norm
    cap = sheet.capacitance * poly.area / sheet.shape.area
    for _, el, _ in fields.values():
        el *= sqrt(cap)
    graph.modes.append(Modes(keys, fields, r, ell, skin, sheet.loss))


def skin_tanh(u):
    # tanh tends to one. Avoid overflow of exp(2 Re(u)) for thick conductors.
    return np.tanh(np.where(u.real > 350, 350, u))


def _surface(mode, jw):
    arg = np.sqrt(jw * mode.skin)
    return 1 / (mode.resistance * arg / skin_tanh(arg) + jw * mode.inductance)


def coupling(modes, pairs, taps, hz):
    """Cross-admittances between pairs of planes. Both sides have their own FEM self stamps."""
    sides = {}
    for mode in modes:
        for pair in mode.fields:
            sides.setdefault((pair, mode.keys[0][:2]), []).append(mode)
    rows, cols, values = [], [], []
    jw = 2j * pi * hz
    for pair, (a, b) in enumerate(pairs):
        if (pair, a) not in sides or (pair, b) not in sides:
            raise ValueError("평면 결합 지점이 없습니다. 평면과 비아 연결을 확인하세요.")
        for first in sides[pair, a]:
            for second in sides[pair, b]:
                i, e, g = first.fields[pair]
                j, f, h = second.fields[pair]
                _, u, v = np.intersect1d(i, j, assume_unique=True, return_indices=True)
                if not len(u):
                    continue
                c = e[u].T @ f[v]
                x = g.reshape(len(i), 2, -1)[u].reshape(2 * len(u), -1)
                y = h.reshape(len(j), 2, -1)[v].reshape(2 * len(v), -1)
                k = x.T @ y
                ya, yb = _surface(first, jw), _surface(second, jw)
                magnetic = np.sqrt(ya.real * yb.real) - 1j * np.sqrt(ya.imag * yb.imag)
                electric = jw * complex(1, -sqrt(first.loss * second.loss))
                m = electric[:, None] * c.ravel() + magnetic[:, None] * k.ravel()
                ii, jj = np.meshgrid(
                    [taps[t] for t in first.keys], [taps[t] for t in second.keys], indexing="ij"
                )
                rows.extend(ii.ravel())
                cols.extend(jj.ravel())
                values.append(m)
    return (
        np.asarray(rows, int),
        np.asarray(cols, int),
        np.hstack(values) if values else np.empty((len(hz), 0), complex),
    )
