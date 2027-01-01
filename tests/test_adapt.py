"""Contact matching against a closed form, and refinement against a converged uniform mesh."""

from math import log, pi
from unittest.mock import patch

import numpy as np
import pytest
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from pi_analyzer import adapt, ground
from pi_analyzer.adapt import MODES, bisect, indicators, mark, settled
from pi_analyzer.api import analyze, demo_path
from pi_analyzer.circuits import read_circuits
from pi_analyzer.layout import read_layout
from pi_analyzer.mesh import triangulate, wells

HEAD = """
.Package $Board
.Shape Power
{power}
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
"""


def board(power, *sites):
    """A power shape over a solid return. A port per site (x, y, x, y): its power via and its return via in mm."""
    lines, ports = [HEAD.format(power=power)], [".Port"]
    for k, site in enumerate(sites):
        for net, n, (x, y) in (("P", 4 * k + 1, site[:2]), ("G", 4 * k + 3, site[2:])):
            lines.append(f"Node{n}::{net} X = {x}mm Y = {y}mm Layer = Signal$Top")
            lines.append(f"Node{n + 1}::{net} X = {x}mm Y = {y}mm Layer = Signal${net}")
            lines.append(
                f"Via{n}::{net} UpperNode = Node{n}::{net} LowerNode = Node{n + 1}::{net} PadStack = V"
            )
        ports.append(f"Port{k} PositiveTerminal Node{4 * k + 1} NegativeTerminal Node{4 * k + 3}")
    return "\n".join([*lines, *ports, ".EndPort", ".EndPackage", ""])


BOARD = board(
    "Polygon1::P+ 0mm 0mm 30mm 0mm 30mm 10mm 10mm 10mm 10mm 30mm 0mm 30mm",
    (27, 5, 27.8, 5),
    (5, 27, 5.8, 27),
)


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


DISC = np.column_stack(
    (np.cos(np.linspace(0, 2 * pi, 361)[:-1]), np.sin(np.linspace(0, 2 * pi, 361)[:-1]))
)


@pytest.mark.parametrize("ratio", [0.7, 1.5, 3, 5, 8, 20])
def test_contact_matches_the_radial_field_at_any_mesh_ratio(ratio):
    land = 50e-6
    radius = 4e-3 if ratio < 4 else 20e-3
    centre = (0.13 * radius, -0.07 * radius)
    _, stiffness, _, at, squares, covered = spreading(
        sh.Polygon(radius * DISC), radius, ratio * land, centre, land
    )
    exact = log((radius**2 - np.hypot(*centre) ** 2) / (radius * land)) / (2 * pi)
    # The shipped rule 0.35 sqrt(area / pi) is 2 to 20 percent off over this range.
    assert abs((potential(stiffness, at)[at] + squares) / exact - 1) < 0.004
    assert covered.any()


# The image size is c^2 in land radii, with c the logarithmic capacity of the land and its image as two
# equipotential discs: pi / 2 where they touch, else from sources inside the discs fitted on their rims.
@pytest.mark.parametrize("gap, image", [(1, pi**2 / 4), (1.5, 3.329), (3, 6.167), (10, 20.05)])
def test_contact_next_to_a_straight_edge_matches_its_mirror_image(gap, image):
    """Half a disc with an open diameter. The coarse mesh cannot hold the image on its own."""
    radius, land = 20e-3, 50e-6
    half = sh.Polygon(radius * DISC[:181])
    centre = np.array((1.3e-3, gap * land))
    _, stiffness, _, at, squares, _ = spreading(half, radius, 1e-3, centre, land)
    exact = 0.0
    for source, size in ((centre, land), (centre * (1, -1), image * land)):
        # A line source in a grounded disc, at its own land and at the land of its image.
        inverse = radius**2 * source / (source @ source)
        exact += log(np.linalg.norm(source) * np.linalg.norm(centre - inverse) / (radius * size)) / (
            2 * pi
        )
    assert abs(potential(stiffness, at)[at] + squares - exact) < 0.003


def test_self_term_of_a_land_leaves_the_sheet_plain_for_every_other_current():
    """Where the mesh is finer than five land radii the land alone is lowered, by a rank-one term."""
    radius, land = 4e-3, 50e-6
    plain, stiffness, _, at, squares, _ = spreading(
        sh.Polygon(radius * DISC), radius, 3 * land, (0.0, 0.0), land
    )
    other = np.flatnonzero(np.arange(plain.shape[0]) != at)[:: plain.shape[0] // 7]
    assert squares == 0
    for source in other:
        np.testing.assert_allclose(potential(stiffness, source), potential(plain, source), atol=1e-10)
    change = potential(plain, at) - potential(stiffness, at)
    assert change[at] > 0.05 and abs(np.delete(change, at)).max() < 1e-10
    assert np.linalg.eigvalsh((stiffness - plain).toarray()).min() > -1e-9


def test_refinement_ends_on_two_small_changes_or_on_a_small_error():
    cells = [1000, 1250, 1560]
    assert not settled(cells[:2], [None, 0.019], 0.02)
    assert settled(cells[:2], [None, 0.004], 0.02)
    assert settled(cells, [None, 0.019, 0.019], 0.02)
    assert not settled(cells, [None, 0.05, 0.019], 0.02)
    assert not settled(cells, [None, 0.004, np.nan], 0.02)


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
    np.testing.assert_allclose(bisect(mesh, np.array([False, False, True])), [(-0.5e-3, 1.5e-3)])
    np.testing.assert_allclose(bisect(mesh, np.array([True, False, False])), [(1e-3, 0.0)])
    points[1] = 1.2e-3, 0.0
    np.testing.assert_allclose(
        bisect((points, mesh[1]), np.array([True, False, False])), [(-0.5e-3, 1.5e-3), (0.5e-3, 0.5e-3)]
    )
    # Two faces that share their longest edge end the path.
    points[4] = 0.2e-3, 1.3e-3
    np.testing.assert_allclose(
        bisect((points, mesh[1]), np.array([True, False, False])), [(0.5e-3, 0.5e-3)]
    )


def test_seeds_become_vertices_on_the_boundary_and_inside():
    box = sh.box(0, 0, 0.01, 0.01)
    seeds = np.array([(0.00503, 0.0), (0.00371, 0.00629)])
    points, _, areas, _ = triangulate(box, 0.002, np.empty((0, 2)), seeds)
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
    volts[free] = spsolve(
        laplace.tocsr()[free][:, free].tocsc(), -laplace.tocsr()[free][:, high].sum(axis=1).A1
    )
    mesh = (points, faces, cot, np.ones(len(faces)), None, None, 1.0, np.zeros(len(faces), bool))
    eta = indicators(mesh, volts[:, None], np.ones(1))
    # The columns are taken a few at a time, and each counts with its own weight.
    weight = np.arange(1.0, 20.0)
    np.testing.assert_allclose(indicators(mesh, volts[:, None] / np.sqrt(weight), weight), 19 * eta)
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

        with (
            patch("pi_analyzer.mesh.triangulate", side_effect=fine),
            patch.dict(adapt.MODES, {"fixed": (0.0, 0)}),
        ):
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


def test_equal_standing_waves_of_a_square_plane_are_kept_together(tmp_path):
    """Two ports that are mirror images about the diagonal. One wave of a pair would favour one of them."""
    path = tmp_path / "square.spd"
    path.write_text(
        board("Box1::P+ 1mm 1mm 18mm 18mm", (5, 12, 5, 12.8), (12, 5, 12.8, 5)), encoding="ascii"
    )
    z = abs(analyze(path, np.geomspace(1e8, 2e9, 61), backend="cpu", workers=1, mesh="uniform").z)
    assert abs(z[:, 0, 0] / z[:, 1, 1] - 1).max() < 0.01


@pytest.mark.parametrize(
    "power, xs, pair",
    [
        ("Box1::P+ 0mm 0mm 10mm 10mm\nBox2::P+ 9.9mm 4.925mm 10mm 0.15mm", (15, 3), (0, 1)),
        ("Box1::P+ 0mm 0mm 20mm 10mm", (10, 10.25), (0, 1)),
        ("Box1::P+ 0mm 0mm 20mm 10mm", (10, 10.05, 3), (0, 2)),
    ],
    ids=["finger", "neighbours", "shared"],
)
def test_obstructed_lands_are_refined_until_the_loop_is_right(tmp_path, power, xs, pair):
    """Lands on a finger three radii wide, five radii apart, and one radius apart as a single conductor."""
    path = tmp_path / "lands.spd"
    path.write_text(
        board(power, *((x, 5, x, 6 - 2 * (k % 2)) for k, x in enumerate(xs))), encoding="ascii"
    )

    def loop(mesh, scale=1.0):
        def fine(poly, pitch, *rest):
            return triangulate(poly, pitch * scale, *rest)

        with (
            patch("pi_analyzer.mesh.triangulate", side_effect=fine),
            patch.dict(adapt.MODES, {"fixed": (0.0, 0)}),
        ):
            result = analyze(path, np.geomspace(1e5, 1e9, 9), backend="cpu", workers=1, mesh=mesh)
        drive = np.zeros(len(xs))
        drive[list(pair)] = 1, -1
        # Lands that touch are one conductor, so that their ports cannot differ by more than their barrels.
        assert pair != (0, 2) or abs(result.z[:, 1, 1] / result.z[:, 0, 0] - 1).max() < 0.05
        return drive @ result.z @ drive, result.warnings

    z, warnings = loop("fine")
    assert abs(z / loop("fixed", 0.25)[0] - 1).max() < 0.006
    assert not any("적응형 메시" in text for text in warnings)


def test_copper_too_small_to_refine_counts_as_settled(tmp_path, monkeypatch):
    path = tmp_path / "small.spd"
    path.write_text(board("Box1::P+ 0mm 0mm 0.4mm 0.4mm", (0.2, 0.3, 1.2, 0.3)), encoding="ascii")
    result = analyze(path, np.geomspace(1e6, 1e9, 9), backend="cpu", workers=1)
    assert any("전원면 세분화 0회" in text for text in result.details)
    assert not any("적응형 메시" in text for text in result.warnings)
    # Fields that are not numbers stop the refinement as well, but leave the warning.
    monkeypatch.setattr("pi_analyzer.adapt.indicators", lambda mesh, *_: np.full(len(mesh[1]), np.nan))
    result = analyze(path, np.geomspace(1e6, 1e9, 9), backend="cpu", workers=1)
    assert any("적응형 메시" in text for text in result.warnings)


@pytest.mark.parametrize("module, name", [("reduce", "전원면"), ("ground", "GND")])
def test_no_mesh_is_built_beyond_the_triangle_limit(module, name):
    with patch(f"pi_analyzer.{module}.refine", return_value=100000):
        result = analyze(demo_path(), np.geomspace(1e6, 1e9, 9), backend="cpu", workers=1)
    assert any(f"{name} 세분화 0회" in text for text in result.details)
    assert any("적응형 메시" in text for text in result.warnings)


def test_rail_groups_in_worker_processes_match_and_stop_on_cancel(tmp_path, monkeypatch):
    """Above 8 MB the shapes are parsed in the workers too."""
    monkeypatch.setattr("pi_analyzer.solver.SMALL", 0)
    path = tmp_path / "large.spd"
    path.write_bytes(demo_path().read_bytes() + (b"* " + b"-" * 998 + b"\n") * 8400)
    hz = np.geomspace(1e5, 1e9, 31)
    serial = analyze(path, hz, backend="cpu", workers=1)
    pooled = analyze(path, hz, backend="cpu", workers=2)
    assert any("2개 프로세스" in line for line in pooled.details)
    np.testing.assert_allclose(pooled.z, serial.z, rtol=1e-9)
    seen = []
    with pytest.raises(InterruptedError):
        analyze(
            path,
            hz,
            backend="cpu",
            workers=2,
            progress=lambda _, text: seen.append(text),
            cancelled=lambda: any("회로 추출" in text for text in seen),
        )


def test_the_gnd_mesh_is_the_same_on_any_number_of_threads(tmp_path):
    """Six return terminals give twelve fields, which are solved eight at a time."""
    path = tmp_path / "six.spd"
    path.write_text(
        board("Box2::P+ 0mm 0mm 30mm 30mm", *((x, y, x + 0.8, y) for x in (4, 14, 24) for y in (6, 21)))
    )
    circuit = read_circuits(path)
    layout = read_layout(path, circuit, lambda *_: None)
    one, many = (ground.build(layout, circuit, "G", 2e9, MODES["adaptive"], n) for n in (1, 3))
    assert one.refinement == many.refinement and one.refinement[0]
    for a, b in zip(one.edges, many.edges, strict=True):
        assert a[0] == b[0] and all(map(np.array_equal, a[1:], b[1:]))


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
            path,
            hz,
            backend="cpu",
            workers=1,
            progress=lambda _, text: seen.append(text),
            cancelled=lambda: any("메시 적응" in text for text in seen),
        )
    assert sum("메시 적응" in text for text in seen) == 1
