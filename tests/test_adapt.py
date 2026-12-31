"""Contact matching against a closed form, and refinement against a converged uniform mesh."""

from math import log, pi, sin, sqrt
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from pi_analyzer import adapt
from pi_analyzer.adapt import bisect, indicators, mark
from pi_analyzer.api import analyze, demo_path
from pi_analyzer.apertures import conducting, local_fill
from pi_analyzer.mesh import triangulate, wells

BOARD = """
.Package $Board
.Shape Power
Polygon1::P+ 0mm 0mm 30mm 0mm 30mm 10mm 10mm 10mm 10mm 30mm 0mm 30mm
.EndShape
.Shape Return
Box1::G+ 0mm 0mm 30mm 30mm
.EndShape
PadStack V 100u 0u
Signal$Top Thickness = 18u Conductivity = 5.8e7
Medium$A Thickness = 0.2mm Permittivity = 4 LossTangent = 0.02
Signal$P Thickness = 18u Conductivity = 5.8e7 Shape = Power
Medium$B Thickness = 0.1mm Permittivity = 4 LossTangent = 0.02
Signal$G Thickness = 18u Conductivity = 5.8e7 Shape = Return
Node1::P X = 27mm Y = 5mm Layer = Signal$Top
Node2::P X = 27mm Y = 5mm Layer = Signal$P
Node3::G X = 27.8mm Y = 5mm Layer = Signal$Top
Node4::G X = 27.8mm Y = 5mm Layer = Signal$G
Node5::P X = 5mm Y = 27mm Layer = Signal$Top
Node6::P X = 5mm Y = 27mm Layer = Signal$P
Node7::G X = 5.8mm Y = 27mm Layer = Signal$Top
Node8::G X = 5.8mm Y = 27mm Layer = Signal$G
Via1::P UpperNode = Node1::P LowerNode = Node2::P PadStack = V
Via2::G UpperNode = Node3::G LowerNode = Node4::G PadStack = V
Via3::P UpperNode = Node5::P LowerNode = Node6::P PadStack = V
Via4::G UpperNode = Node7::G LowerNode = Node8::G PadStack = V
.Port
Near PositiveTerminal Node1 NegativeTerminal Node3
Far PositiveTerminal Node5 NegativeTerminal Node7
.EndPort
.EndPackage
"""


def spreading(shape, radius, pitch, centre, land):
    """A land on a program mesh of `shape` whose arc of `radius` is grounded.

    Returns the stiffness with and without the self-term edges, the free vertices, the vertex
    of the land, its series squares and the vertices its patch covers.
    """
    lands = np.array([land])
    points, faces, areas, pins = triangulate(shape, pitch, np.array([centre]), None, 1.25 * lands)
    corners = points[faces]
    e = np.roll(corners, -1, axis=1) - corners
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
    a, b = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    tied = cKDTree(points).query_ball_point(points[pins], lands)
    assert len(tied[0]) == 1
    squares, extra, covered = wells(points, a, b, cot.ravel(), pins, lands, tied)
    n = len(points)
    free = np.linalg.norm(points, axis=1) < radius * (1 - 1e-6)
    laplace = []
    for rows, cols, values in ((a, b, cot.ravel()), extra):
        y = sparse.coo_matrix((values, (rows, cols)), shape=(n, n)).tocsr()
        y = y + y.T
        laplace.append((sparse.diags(np.asarray(y.sum(axis=1)).ravel()) - y)[free][:, free])
    return laplace[0], laplace[0] + laplace[1], free, np.cumsum(free)[pins[0]] - 1, squares[0], covered


def potential(stiffness, at):
    current = np.zeros(stiffness.shape[0])
    current[at] = 1.0
    return spsolve(stiffness.tocsc(), current)


DISC = np.column_stack((np.cos(np.linspace(0, 2 * pi, 361)[:-1]), np.sin(np.linspace(0, 2 * pi, 361)[:-1])))


@pytest.mark.parametrize("ratio", [0.7, 1.5, 3, 5, 8, 20])
def test_contact_matches_the_radial_field_at_any_mesh_ratio(ratio):
    land = 50e-6
    radius = 4e-3 if ratio < 4 else 20e-3
    centre = (0.13 * radius, -0.07 * radius)
    _, stiffness, _, at, squares, covered = spreading(sh.Polygon(radius * DISC), radius, ratio * land, centre, land)
    exact = log((radius**2 - np.hypot(*centre) ** 2) / (radius * land)) / (2 * pi)
    # The shipped rule 0.35 sqrt(area / pi) is 2 to 20 percent off over this range.
    assert abs((potential(stiffness, at)[at] + squares) / exact - 1) < 0.004
    assert covered.any()


@pytest.mark.parametrize("gap", [1.5, 3, 10])
def test_contact_next_to_a_straight_edge_matches_its_mirror_image(gap):
    """Half a disc with an open diameter. The coarse mesh cannot hold the image on its own."""
    radius, land = 20e-3, 50e-6
    half = sh.Polygon(radius * DISC[:181])
    centre = np.array((1.3e-3, gap * land))
    _, stiffness, _, at, squares, _ = spreading(half, radius, 1e-3, centre, land)
    exact = 0.0
    for source, size in ((centre, land), (centre * (1, -1), 2 * gap * land)):
        # A line source in a grounded disc, at its own land and at the land of its image.
        inverse = radius**2 * source / (source @ source)
        exact += log(np.linalg.norm(source) * np.linalg.norm(centre - inverse) / (radius * size)) / (2 * pi)
    assert abs(potential(stiffness, at)[at] + squares - exact) < 0.003


def test_self_term_of_a_land_leaves_the_sheet_plain_for_every_other_current():
    """Where the mesh is finer than five land radii the land alone is lowered, by a rank-one term."""
    radius, land = 4e-3, 50e-6
    plain, stiffness, free, at, squares, _ = spreading(sh.Polygon(radius * DISC), radius, 3 * land, (0.0, 0.0), land)
    other = np.flatnonzero(np.arange(plain.shape[0]) != at)[:: plain.shape[0] // 7]
    assert squares == 0
    for source in other:
        np.testing.assert_allclose(potential(stiffness, source), potential(plain, source), atol=1e-10)
    change = potential(plain, at) - potential(stiffness, at)
    assert change[at] > 0.05 and abs(np.delete(change, at)).max() < 1e-10
    assert np.linalg.eigvalsh((stiffness - plain).toarray()).min() > -1e-9


def test_marking_takes_the_bulk_and_bisection_splits_the_longest_edge():
    chosen = mark([np.array([8.0, 1.0, 0.5, 0.0]), np.array([0.5, 0.0])], share=0.5, least=0.0)
    assert [c.tolist() for c in chosen] == [[True, False, False, False], [False, False]]
    chosen = mark([np.array([8.0, 1.0, 0.5, 0.0]), np.array([0.5, 0.0])], share=0.5, least=0.5)
    assert sum(c.sum() for c in chosen) == 3
    points = np.array([(0.0, 0.0), (4e-3, 0.0), (0.0, 1e-3), (1e-5, 0.0), (0.0, 1e-5)])
    mesh = (points, np.array([(0, 1, 2), (0, 3, 4)]))
    np.testing.assert_allclose(bisect(mesh, np.array([True, False])), [(2e-3, 0.5e-3)])
    assert not len(bisect(mesh, np.array([False, True])))
    # The neighbour across the longest edge has a longer one. Both are split, and no more.
    points = np.array([(0.0, 0.0), (2e-3, 0.0), (1e-3, 1e-3), (5e-3, 0.5e-3), (-1e-3, 3e-3)])
    mesh = (points, np.array([(0, 1, 2), (1, 3, 2), (0, 2, 4)]))
    np.testing.assert_allclose(
        bisect(mesh, np.array([False, False, True])), [(-0.5e-3, 1.5e-3)]
    )
    np.testing.assert_allclose(
        bisect(mesh, np.array([True, False, False])), [(1e-3, 0.0)]
    )
    points[1] = 1.2e-3, 0.0
    np.testing.assert_allclose(
        bisect((points, mesh[1]), np.array([True, False, False])), [(-0.5e-3, 1.5e-3), (0.5e-3, 0.5e-3)]
    )
    # Two faces that share their longest edge end the path.
    points[4] = 0.2e-3, 1.3e-3
    np.testing.assert_allclose(bisect((points, mesh[1]), np.array([True, False, False])), [(0.5e-3, 0.5e-3)])


def test_seeds_become_vertices_on_the_boundary_and_inside():
    box = sh.box(0, 0, 0.01, 0.01)
    seeds = np.array([(0.00503, 0.0), (0.00371, 0.00629)])
    points, faces, areas, pins = triangulate(box, 0.002, np.empty((0, 2)), seeds)
    assert cKDTree(points).query(seeds)[0].max() < 1e-11
    np.testing.assert_allclose(areas.sum(), box.area, rtol=1e-9)


def test_grid_points_next_to_an_edge_are_left_out_of_refined_meshes():
    # The last grid column lies 5 um inside the right edge, between its vertices.
    box = sh.box(0, 0, 10.505e-3, 10e-3)

    def sharpest(*rest):
        points, faces, areas, _ = triangulate(box, 1e-3, np.empty((0, 2)), *rest)
        np.testing.assert_allclose(areas.sum(), box.area, rtol=1e-9)
        e = np.roll(points[faces], -1, axis=1) - points[faces]
        size = np.linalg.norm(e, axis=2)
        cos = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (size * np.roll(size, 1, axis=1))
        return np.degrees(np.arccos(cos.clip(-1, 1))).min()

    assert sharpest() < 2
    assert sharpest(None, np.empty(0)) > 20


def across(points, faces, areas, weight, length):
    """Resistance in squares between the two ends of a strip along x."""
    corners = points[faces]
    e = np.roll(corners, -1, axis=1) - corners
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None]) * weight[:, None]
    a, b = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    y = sparse.coo_matrix((cot.ravel(), (a, b)), shape=(len(points),) * 2)
    y = (y + y.T).tocsr()
    laplace = (sparse.diags(np.asarray(y.sum(axis=1)).ravel()) - y).tocsr()
    high, low = points[:, 0] < 1e-9, points[:, 0] > length - 1e-9
    free = ~(high | low)
    volts = np.zeros(len(points))
    volts[high] = 1.0
    volts[free] = spsolve(laplace[free][:, free].tocsc(), -laplace[free][:, high].sum(axis=1).A1)
    return 1 / (laplace[high] @ volts).sum()


def test_unresolved_holes_conduct_like_resolved_ones():
    # A band of 0.4 mm holes on a 0.8 mm pitch across a strip: a fifth of its copper is removed.
    pitch, radius, length, width = 0.8e-3, 0.2e-3, 12.4e-3, 4.8e-3
    centres = np.array([(3e-3 + (i + 0.5) * pitch, (j + 0.5) * pitch) for i in range(8) for j in range(6)])
    strip = sh.box(0, 0, length, width)
    # 32-gons with the area of the circles.
    voids = sh.union_all(sh.buffer(sh.points(centres), radius * sqrt(pi / (16 * sin(pi / 16))), quad_segs=8))
    fine = triangulate(strip.difference(voids), 0.08e-3, np.empty((0, 2)))[:3]
    resolved = across(*fine, np.ones(len(fine[1])), length)
    holes = np.column_stack((centres, np.full(len(centres), pi * radius**2), np.zeros(len(centres))))
    points, faces, areas, _ = triangulate(strip, 1e-3, np.empty((0, 2)))
    left = local_fill(points, faces, areas, holes)
    assert resolved > length / width * 1.2
    assert across(points, faces, areas, conducting(left), length) == pytest.approx(resolved, rel=0.015)
    assert across(points, faces, areas, left, length) < resolved * 0.93


def test_indicators_point_at_the_reentrant_corner():
    shape = sh.Polygon([(0, 0), (0.02, 0), (0.02, 0.01), (0.01, 0.01), (0.01, 0.02), (0, 0.02)])
    points, faces, areas, _ = triangulate(shape, 0.001, np.empty((0, 2)))
    corners = points[faces]
    e = np.roll(corners, -1, axis=1) - corners
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
    a, b = np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()
    y = sparse.coo_matrix((cot.ravel(), (a, b)), shape=(len(points),) * 2)
    y = (y + y.T).tocsr()
    laplace = (sparse.diags(np.asarray(y.sum(axis=1)).ravel()) - y).tolil()
    # Current flows around the corner between the two far ends.
    high, low = points[:, 0] > 0.02 - 1e-9, points[:, 1] > 0.02 - 1e-9
    free = ~(high | low)
    volts = np.zeros(len(points))
    volts[high] = 1.0
    volts[free] = spsolve(laplace.tocsr()[free][:, free].tocsc(), -laplace.tocsr()[free][:, high].sum(axis=1).A1)
    mesh = (points, faces, cot, np.ones(len(faces)), None, None, 1.0, np.zeros(len(faces), bool))
    eta = indicators(mesh, volts[:, None], np.ones(1))
    # The two electrodes are not natural boundaries. Leave their faces out.
    eta[(high | low)[faces].any(axis=1)] = 0
    worst = corners.mean(axis=1)[np.argsort(-eta)[:6]]
    assert np.all(np.linalg.norm(worst - (0.01, 0.01), axis=1) < 0.0025)


def test_adaptive_mesh_approaches_the_converged_uniform_result(tmp_path):
    path = tmp_path / "corner.spd"
    path.write_text(BOARD, encoding="ascii")
    hz = np.geomspace(1e6, 2e9, 41)

    def run(mesh, scale=1.0):
        def fine(poly, pitch, *rest):
            return triangulate(poly, pitch * scale, *rest)

        with patch("pi_analyzer.mesh.triangulate", side_effect=fine), patch.dict(adapt.MODES, {"fixed": (0.0, 0)}):
            result = analyze(path, hz, backend="cpu", workers=1, mesh=mesh)
        return abs(np.diagonal(result.z, axis1=1, axis2=2)), result.details

    reference, _ = run("fixed", 0.25)
    old, _ = run("uniform")
    new, details = run("adaptive")
    error = [np.median(abs(z / reference - 1)) for z in (old, new)]
    assert error[1] < 0.004 and error[1] < 0.25 * error[0]
    assert any("적응형 메시" in line for line in details)
    with pytest.raises(ValueError, match="메시 방식"):
        analyze(path, hz, mesh="finest")


def test_rail_groups_in_worker_processes_match_and_stop_on_cancel(tmp_path):
    """Above 8 MB and 1,500 nodes each rail group is refined in its own process."""
    text = Path(demo_path()).read_text(encoding="ascii")
    stubs = []
    for net, start, first in (("VCORE", "Node1!!1", 1000), ("VIO", "Node3!!1", 2000)):
        for k in range(800):
            name = f"Node{first + k}"
            stubs.append(f"{name}::{net} X = {2 + 0.04 * k}mm Y = {first / 1000 + 1}mm Layer = Signal$Top")
            stubs.append(f"Trace{first + k}::{net} StartingNode = {start} EndingNode = {name}")
            start = name
    text = text.replace(".EndPackage", "\n".join(stubs) + "\n.EndPackage", 1)
    path = tmp_path / "large.spd"
    path.write_text(text + ("* " + "-" * 998 + "\n") * 8400, encoding="ascii")
    hz = np.geomspace(1e5, 1e9, 31)
    serial = analyze(path, hz, backend="cpu", workers=1)
    pooled = analyze(path, hz, backend="cpu", workers=2)
    assert any("2개 프로세스" in line for line in pooled.details)
    np.testing.assert_allclose(pooled.z, serial.z, rtol=1e-9)
    seen = []
    with pytest.raises(InterruptedError):
        analyze(
            path, hz, backend="cpu", workers=2, progress=lambda _, text: seen.append(text),
            cancelled=lambda: any("회로 추출" in text for text in seen),
        )


def test_refinement_reports_each_pass_and_stops_between_them(tmp_path):
    path = tmp_path / "corner.spd"
    path.write_text(BOARD, encoding="ascii")
    hz = np.geomspace(1e6, 2e9, 41)
    seen = []
    analyze(path, hz, backend="cpu", workers=1, mesh="fine", progress=lambda _, text: seen.append(text))
    passes = [text for text in seen if "메시 적응" in text]
    assert passes and "목표 0.5%" in passes[-1] and any(text.startswith("GND") for text in passes)
    seen.clear()
    with pytest.raises(InterruptedError):
        analyze(
            path, hz, backend="cpu", workers=1, progress=lambda _, text: seen.append(text),
            cancelled=lambda: any("메시 적응" in text for text in seen),
        )
    assert sum("메시 적응" in text for text in seen) == 1
