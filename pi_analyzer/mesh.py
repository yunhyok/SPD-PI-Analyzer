"""Conforming triangular power sheets and their distributed AC admittances."""

from __future__ import annotations

from dataclasses import replace
from itertools import pairwise
from math import log, pi, sqrt

import numpy as np
import shapely as sh
from scipy import sparse
from scipy.spatial import Delaunay, cKDTree

from .apertures import local_fill, perforate, rings
from .fields import _modes, attach

MU = 4e-7 * pi
EPS = 8.8541878128e-12


def triangulate(polygon, pitch, contacts, seeds=None, clear=None):
    """Make a P1 mesh with a vertex at every distinct contact and seed, recovering all ring edges.

    With the radius `clear` of every contact, no other free vertex is placed inside these circles
    and no grid point is left next to an edge.
    """
    xmin, ymin, xmax, ymax = polygon.bounds
    h = max(pitch, sqrt((xmax - xmin) * (ymax - ymin) / 30000), max(xmax - xmin, ymax - ymin) / 30000)
    boundary = sh.get_rings(sh.segmentize(polygon, h))
    xy, ring = sh.get_coordinates(boundary, return_index=True)
    start = np.flatnonzero(np.diff(ring) == 0)
    x, y = np.meshgrid(np.arange(xmin + h / 2, xmax, h), np.arange(ymin + h / 2, ymax, h))
    keep = sh.contains_xy(polygon, x, y)
    interior = np.column_stack((x[keep], y[keep]))

    def outside(free):
        if clear is None or not len(free) or not len(contacts):
            return free
        near = cKDTree(contacts).sparse_distance_matrix(
            cKDTree(free), clear.max(), output_type="coo_matrix"
        )
        inside = np.zeros(len(free), bool)
        inside[near.col[near.data < clear[near.row]]] = True
        return free[~inside]

    given = np.vstack((xy, contacts) if seeds is None else (xy, contacts, outside(seeds)))
    if len(interior):
        near = cKDTree(given).query(interior)[0]
        interior = outside(interior[near > h * 0.22])
        if clear is not None:
            # A grid point just inside a long straight edge makes a flat triangle with it.
            edges = sh.STRtree(sh.get_parts(polygon.boundary))
            close = edges.query(sh.points(interior), predicate="dwithin", distance=0.3 * h)[0]
            interior = np.delete(interior, close, axis=0)
    fixed = np.vstack((given, interior))
    extra = outside(rings(polygon, h, fixed))
    points, ids = np.unique(np.vstack((fixed, extra)).round(12), axis=0, return_inverse=True)
    pins = ids[len(xy) : len(xy) + len(contacts)]
    edges = np.column_stack((ids[start], ids[start + 1]))
    edges = edges[edges[:, 0] != edges[:, 1]]
    # A segment with an empty diameter disc is a Delaunay edge. Only split missing ones.
    for step in range(40):
        triangles = Delaunay(points).simplices
        ne = len(points)
        b = np.roll(triangles, 1, axis=1)
        keys = np.minimum(triangles, b).astype(np.int64) * ne + np.maximum(triangles, b)
        query = np.min(edges, axis=1) * ne + np.max(edges, axis=1)
        missing = ~np.isin(query, keys)
        if not np.any(missing):
            break
        if step == 3:
            # Long parallel slots can otherwise propagate a split by one slot per pass.
            missing |= np.linalg.norm(points[edges[:, 0]] - points[edges[:, 1]], axis=1) > 0.65 * h
        a, b = edges[missing].T
        mid = (points[a] + points[b]) / 2
        lengths = np.linalg.norm(points[b] - points[a], axis=1)
        tree = cKDTree(points)
        new, split = [], []
        for i, candidates in enumerate(tree.query_ball_point(mid, lengths * 0.5)):
            lo, hi = a[i], b[i]
            p0 = points[lo]
            u = points[hi] - p0
            on = []
            for j in candidates:
                if j in (lo, hi):
                    continue
                v = points[j] - p0
                if abs(u[0] * v[1] - u[1] * v[0]) < 2e-12 * lengths[i]:
                    on.append((v @ u, j))
            if on:
                chain = [lo, *(j for _, j in sorted(on)), hi]
                split.extend(pairwise(chain))
            else:
                split.extend(((lo, ne + len(new)), (ne + len(new), hi)))
                new.append(mid[i])
        edges = np.vstack((edges[~missing], split))
        if new:
            points = np.vstack((points, new))
    else:
        raise ValueError("구리면 경계를 복원할 수 없습니다.")
    centroids = points[triangles].mean(axis=1)
    faces = triangles[sh.contains_xy(polygon, *centroids.T)]
    u, v = (points[faces[:, 1:]] - points[faces[:, 0, None]]).transpose(1, 0, 2)
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    # Collinear boundary points can produce zero-height faces under roundoff.
    longest = np.maximum.reduce([np.linalg.norm(edge, axis=1) for edge in (u, v, u - v)])
    keep = 2 * area > 2e-10 * longest
    faces, area = faces[keep], area[keep]
    if not len(area) or not np.isclose(area.sum(), polygon.area, rtol=1e-5, atol=1e-17):
        raise ValueError("구리면 면적과 삼각형 메시 면적 불일치")
    used = np.bincount(faces.ravel(), minlength=len(points)) > 0
    if not used.all():
        if not used[pins].all():
            raise ValueError("구리면 접점이 메시에서 분리되었습니다.")
        dense = np.cumsum(used) - 1
        return points[used], dense[faces], area, dense[pins]
    return points, faces, area, pins


def wells(points, a, b, weights, pins, lands, tied, fill=1.0, rings=3):
    """Series squares and self-term edges of every contact, matched to the radial field of its land.

    The discrete problem on the rings around a land is solved with the outer ring held at the
    potential of a line source in an unbounded sheet, -ln(distance / land) / (2 pi), plus that
    of its mirror image in the nearest copper edge. The land then sits at minus its series
    squares, which is Peaceman's equivalent radius for an arbitrary stencil. Where that is
    negative the mesh puts the land too high by v squares. With k the row of the land in the
    stiffness matrix K and W its diagonal, K + v / (1 - v W) k k^T lowers the potential of the
    land under its own current by exactly v and leaves every other entry of the inverse as it
    is (Sherman-Morrison with K^-1 k a unit vector), so a land stays plain copper for the
    current of other contacts. Next to a straight edge the patch is that of a half plane. At
    any other edge, and at a land of several vertices, it stops with the first ring that
    touches, which is where one mirror image still describes the field.

    `weights` are those of solid copper and `fill` the conductance around every land relative
    to it. Returns the squares, the extra edges and the vertices inside the patches that kept
    all of their rings and hold no other land. Only there is the field left to this model.
    """
    n, count = len(points), len(pins)
    squares, surplus, total = np.zeros(count), np.zeros(count), np.ones(count)
    if not count:
        none = np.empty(0, int)
        return squares, (none, none, squares), np.zeros(n, bool)
    owner = np.full(n, -1)
    for index, row in enumerate(tied):
        owner[row] = index
    half = sparse.csr_matrix((weights, (a, b)), shape=(n, n))
    w = (half + half.T).tocsr()
    w.eliminate_zeros()
    keys = np.minimum(a, b).astype(np.int64) * n + np.maximum(a, b)
    edge, sides = np.unique(keys, return_counts=True)
    tail, head = edge[sides == 1] // n, edge[sides == 1] % n
    rim = np.zeros(n, bool)
    rim[tail] = rim[head] = True
    # The nearest point of the copper edge, among the edges with the closest midpoints.
    centre, tail, span = points[pins][:, None], points[tail], points[head] - points[tail]
    near = cKDTree(tail + span / 2).query(points[pins], k=min(8, len(tail)))[1].reshape(count, -1)
    along = ((centre - tail[near]) * span[near]).sum(axis=2) / (span[near] ** 2).sum(axis=2)
    foot = tail[near] + np.clip(along, 0, 1)[..., None] * span[near]
    best = np.arange(count), np.linalg.norm(foot - centre, axis=2).argmin(axis=1)
    foot, tangent = foot[best], span[near[best]] / np.linalg.norm(span[near[best]], axis=1)[:, None]
    mirror = 2 * foot - points[pins]
    # A land and its image are two discs that push the current of each other away, as if they were
    # farther apart. This fit is within 0.004 squares of them, from half a land on the edge outwards.
    reach = np.linalg.norm(mirror - points[pins], axis=1)
    reach = np.sqrt(reach**2 + lands * (lands + np.minimum(reach, lands)))
    cluster = np.flatnonzero(owner >= 0)
    level = sparse.csr_matrix((np.ones(len(cluster), bool), (cluster, owner[cluster])), shape=(n, count))
    wide = np.array([len(row) > 1 for row in tied], bool)
    link = w.astype(bool)
    seen, shells = level, [level.tocoo()]
    for _ in range(rings):
        level = (link @ level).astype(bool) > seen
        seen = (seen + level).astype(bool)
        shells.append(level.tocoo())
    vertex = np.concatenate([shell.row for shell in shells])
    land = np.concatenate([shell.col for shell in shells])
    ring = np.repeat(np.arange(rings + 1), [shell.nnz for shell in shells])
    # One image holds while the edge stays within 20 degrees of the line of its nearest part,
    # seen from the foot, and no copper lies behind that line.
    offset = points[vertex] - foot[land]
    off = tangent[land, 0] * offset[:, 1] - tangent[land, 1] * offset[:, 0]
    inward = points[pins] - foot
    behind = -off * np.sign(tangent[:, 0] * inward[:, 1] - tangent[:, 1] * inward[:, 0])[land]
    slack = 0.36 * np.linalg.norm(offset, axis=1) + 1e-9
    astray = (rim[vertex] & (abs(off) > slack)) | (behind > slack)
    other = (ring > 0) & (owner[vertex] >= 0)
    crowded = other & wide[owner[vertex]]
    depth = np.zeros(count, int)
    np.maximum.at(depth, land, ring)
    clean = depth > 0
    np.minimum.at(depth, land[astray], np.maximum(ring[astray] - 1, 1))
    np.minimum.at(depth, land[crowded], ring[crowded])
    whole = depth == rings
    whole[land[other]] = False
    keep = clean[land] & (ring <= depth[land])
    vertex, land, ring = vertex[keep], land[keep], ring[keep]
    covered = np.zeros(n, bool)
    covered[vertex[whole[land] & (ring < rings)]] = True
    # Local numbering of a patch: the land is 0, then its other vertices in sorted order.
    away = ring > 0
    order = np.lexsort((vertex[away], land[away]))
    far_vertex, far_land, far_ring = vertex[away][order], land[away][order], ring[away][order]
    lookup = far_land.astype(np.int64) * n + far_vertex
    start = np.searchsorted(far_land, np.arange(count + 1))
    local = 1 + np.arange(len(lookup)) - start[far_land]
    inner = far_ring < depth[far_land]
    row_vertex = np.r_[vertex[~away], far_vertex[inner]]
    row_land = np.r_[land[~away], far_land[inner]]
    row_local = np.r_[np.zeros((~away).sum(), int), local[inner]]
    spans = np.diff(w.indptr)[row_vertex]
    at = (
        np.arange(spans.sum())
        - np.repeat(np.cumsum(spans) - spans, spans)
        + np.repeat(w.indptr[row_vertex], spans)
    )
    to, conductance = w.indices[at], w.data[at]
    of, i = np.repeat(row_land, spans), np.repeat(row_local, spans)
    j = np.where(
        owner[to] == of, 0, 1 + np.searchsorted(lookup, of.astype(np.int64) * n + to) - start[of]
    )
    size = np.diff(start) + 1
    radius = np.linalg.norm(points[far_vertex] - points[pins[far_land]], axis=1) / lands[far_land]
    image = np.linalg.norm(points[far_vertex] - mirror[far_land], axis=1) / reach[far_land]
    held = -(np.log(np.maximum(radius, 1e-300)) + np.log(np.maximum(image, 0.5))) / (2 * pi)
    todo = np.flatnonzero(clean)
    # Dense patches in batches of bounded memory.
    while len(todo):
        m = int(size[todo[0]])
        batch = todo[: max(1, 2**22 // m**2)]
        batch = batch[size[batch] <= 2 * m] if size[batch].max() > 2 * m else batch
        todo = np.setdiff1d(todo, batch, assume_unique=True)
        m = int(size[batch].max())
        slot = np.full(count, -1)
        slot[batch] = np.arange(len(batch))
        use = slot[of] >= 0
        flat = (slot[of[use]] * m + i[use]) * m
        matrix = (
            np.bincount(flat + i[use], conductance[use], minlength=len(batch) * m * m)
            - np.bincount(flat + j[use], conductance[use], minlength=len(batch) * m * m)
        ).reshape(len(batch), m, m)
        total[batch] = matrix[:, 0, 0]
        rhs = np.zeros((len(batch), m))
        rhs[:, 0] = 1.0
        fixed = np.ones((len(batch), m), bool)
        fixed[:, 0] = False
        edge_ring = (slot[far_land] >= 0) & inner
        fixed[slot[far_land[edge_ring]], local[edge_ring]] = False
        outer = (slot[far_land] >= 0) & ~inner
        rhs[slot[far_land[outer]], local[outer]] = held[outer]
        rows, cols = np.nonzero(fixed)
        matrix[rows, cols, cols] = 1.0
        value = np.linalg.solve(matrix, rhs[..., None])[:, 0, 0]
        squares[batch] = np.maximum(-value, 0.0)
        surplus[batch] = np.maximum(value, 0.0)
    squares = squares / fill
    # shortcut: the surplus is capped where the land nearly fills its star, exact below 0.9 / W
    surplus = np.minimum(surplus, 0.9 / total)
    beta = fill * surplus / (1 - surplus * total)
    leaving = (i == 0) & (j > 0) & (beta[of] > 0)
    pair, group = np.unique(of[leaving].astype(np.int64) * n + to[leaving], return_inverse=True)
    weight = np.bincount(group, conductance[leaving], minlength=len(pair))
    well, outside = pair // n, pair % n
    first = np.searchsorted(well, np.arange(count + 1))
    extra = [(pins[well], outside, beta[well] * total[well] * weight)]
    for index in np.flatnonzero(np.diff(first)):
        nodes, shares = outside[first[index] : first[index + 1]], weight[first[index] : first[index + 1]]
        p, q = np.triu_indices(len(nodes), 1)
        extra.append((nodes[p], nodes[q], -beta[index] * shares[p] * shares[q]))
    extra = tuple(np.concatenate(column) for column in zip(*extra))
    return squares, extra, covered


def patches(xy, count):
    """Spatial partitions for the voltage and current exchange with the return network."""

    def split(ids, n):
        if n <= 1:
            yield ids
            return
        points = xy[ids]
        axis = np.argmax(np.ptp(points, axis=0))
        ordered = ids[np.argsort(points[:, axis], kind="stable")]
        cut = len(ids) * (n // 2) // n
        yield from split(ordered[:cut], n // 2)
        yield from split(ordered[cut:], n - n // 2)

    return split(np.arange(len(xy)), min(count, len(xy)))


def spacing(layer, max_hz):
    """Distance of the grid points on a plane, a 36th of the wavelength and 2 mm at most."""
    return min(2e-3, 1 / (36 * max_hz * sqrt(MU * EPS * layer.er)))


def planar(graph, name, sheet, layer, locations, max_hz, data=None, terminals=()):
    if not locations and not graph.is_ground:
        graph.warnings.add("접점이 없는 전원면 제외 · 도체 연결 확인 필요")
        return
    sites = np.asarray(locations).reshape(-1, 3)
    all_xy = sites[:, :2]
    all_pins = sites[:, 2].astype(np.int64)
    size = spacing(layer, max_hz)
    shape, holes, resolved = perforate(sheet, terminals, data)
    if resolved:
        sheet = replace(sheet, shape=shape)
    graph.boundaries += resolved
    graph.subgrid += len(holes)
    for poly in sh.get_parts(shape):
        if poly.area <= 0:
            continue
        sh.prepare(poly)
        inside = np.flatnonzero(sh.intersects_xy(poly, *all_xy.T))
        if not len(inside) and not graph.is_ground:
            graph.warnings.add("접점이 없는 전원면 조각 제외 · 도체 연결 확인 필요")
            continue
        if not len(inside) and poly.area < 1e-10:
            continue
        pitch = max(10e-6, min(size, sqrt(poly.area / (270 if len(inside) else 12))))
        xmin, ymin, xmax, ymax = poly.bounds
        # triangulate() never lays more than about 30,000 grid points over one outline.
        if (xmax - xmin) * (ymax - ymin) > 30000 * size**2:
            graph.warnings.add(
                "평면 크기에 비해 최고 주파수가 높아 메시 간격 확대 · 고주파 공진 오차 가능"
            )
        outline = poly.simplify(min(1e-6 if poly.interiors else 5e-6, pitch / 50))
        if (
            abs(outline.area - poly.area) > poly.area * 0.002
            or not sh.intersects_xy(outline, *all_xy[inside].T).all()
        ):
            outline = poly
        # The logarithmic singularity of a 2-D injection is cut off at the contact land.
        lands = np.array([graph.drills.get(node, 40e-6) for node in all_pins[inside]])
        seeds = None if graph.seeds is None else graph.seeds.get(len(graph.meshes))
        if graph.seeds is None:
            points, faces, areas, pins = triangulate(outline, pitch, all_xy[inside])
        else:
            points, faces, areas, pins = triangulate(outline, pitch, all_xy[inside], seeds, 1.25 * lands)
        graph.cells += len(faces)
        first = len(graph.parent)
        graph.parent.extend(range(first, first + len(points)))
        ids = np.arange(first, first + len(points))
        local = holes[sh.intersects_xy(poly, *holes[:, :2].T)] if len(holes) else holes
        fraction = local_fill(points, faces, areas, local)
        mass = np.bincount(faces.ravel(), np.repeat(areas * fraction / 3, 3), minlength=len(points))
        mass *= poly.area / mass.sum()
        # P1 cotangent stiffness. A negative boundary weight is valid within its triangle.
        corners = points[faces]
        e = np.roll(corners, -1, axis=1) - corners
        cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
        ia = np.roll(faces, -1, axis=1).ravel()
        ib = np.roll(faces, 1, axis=1).ravel()
        solid = cot.ravel().copy()
        cot *= fraction[:, None]
        # Local plane-pair voltage is relative to the facing sheet. GND carries the residual current.
        share = 1.0 if graph.is_ground else 0.0
        faces_dc = 1 + (1 - share) * sheet.split
        r = faces_dc / (layer.t * layer.sigma)
        ell = MU * sheet.gap * (1 - 0.5 * share)
        crowding = 2.0 - np.average(fraction, weights=areas)
        skin = MU * layer.sigma * (layer.t * (2 - share) * sheet.split * crowding / faces_dc) ** 2
        key = ("metal", round(ell / r, 16), round(skin, 16))
        if graph.is_ground:
            graph.surfaces[sheet.layer].append((points, ids))
            graph.tri_edges.append((key, ids[ia], ids[ib], cot.ravel() / r))
        else:
            graph.edges[key].extend(zip(ids[ia], ids[ib], cot.ravel() / r))
        tied = cKDTree(points).query_ball_point(points[pins], lands) if len(pins) else []
        for node, p, land, row in zip(all_pins[inside], pins, lands, tied):
            if node in graph.drills or graph.seeds is not None:
                for q in row:
                    if p != q:
                        graph.tie(int(ids[p]), int(ids[q]))
        nodes = all_pins[inside]
        if graph.seeds is None:
            squares = [
                log(max(1.0, 0.35 * sqrt(mass[p] / pi) / land)) / (2 * pi) for p, land in zip(pins, lands)
            ]
        else:
            # Lands that share a vertex are one conductor, which spreads like a disc of their area.
            groups, hubs = {}, []
            for index, p in enumerate(pins):
                groups.setdefault(graph.root(int(ids[p])), []).append(index)
            for group in groups.values():
                hub = max(group, key=lands.__getitem__)
                hubs.append(hub)
                if len(group) > 1:
                    discs = sh.buffer(sh.points(points[pins[group]]), lands[group])
                    lands[hub] = sqrt(sh.union_all(discs).area / pi)
                    tied[hub] = sorted(set().union(*(tied[k] for k in group)))
                    for k in group:
                        graph.tie(int(nodes[k]), int(nodes[hub]))
            nodes, pins, lands, tied = nodes[hubs], pins[hubs], lands[hubs], [tied[k] for k in hubs]
            star = [
                np.bincount(np.r_[ia, ib], np.tile(w, 2), len(points))[pins] for w in (cot.ravel(), solid)
            ]
            squares, extra, covered = wells(points, ia, ib, solid, pins, lands, tied, star[0] / star[1])
            if graph.is_ground:
                graph.tri_edges.append((key, ids[extra[0]], ids[extra[1]], extra[2] / r))
            else:
                graph.edges[key].extend(zip(ids[extra[0]], ids[extra[1]], extra[2] / r))
            graph.meshes.append((points, faces, cot, fraction, ids, key, r, covered[faces].any(axis=1)))
        for node, p, count in zip(nodes, pins, squares):
            graph.copper(node, int(ids[p]), r * count, ell * count, skin)
        if graph.is_ground:
            continue
        weight = mass / shape.area
        if sheet.capacitance:
            graph.edges["cap", sheet.loss].extend(
                zip(ids, np.zeros(len(ids), int), sheet.capacitance * weight)
            )
            wavelength = 1 / (max_hz * sqrt(MU * EPS * layer.er))
            modal = _modes(points, mass, ia, ib, cot.ravel(), wavelength)
            for other, cap, _, _ in sheet.returns:
                # Use the same orthogonal charge distributions on both faces of the dielectric.
                for mode, eigenvalue in zip(modal[0].T, modal[1]):
                    magnetic = cap / sheet.capacitance * eigenvalue * poly.area / r
                    graph.bridge(
                        ("cap", sheet.loss),
                        ids,
                        cap * weight * mode,
                        sites=[(other, np.arange(len(points)), points)],
                        total=cap * weight.sum(),
                        sheet=(key, magnetic),
                    )
        if sheet.contacts:
            attach(
                graph,
                name,
                sheet,
                poly,
                points,
                faces,
                areas,
                mass,
                ids,
                modal,
                r,
                ell,
                skin,
            )
