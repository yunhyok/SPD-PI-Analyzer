from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
import shapely as sh
from scipy.sparse.linalg import splu

from pi_analyzer import reduce
from pi_analyzer.api import analyze, demo_path
from pi_analyzer.fields import _normalize, coupling
from pi_analyzer.geometry import Graph, _microvias, pair_planes
from pi_analyzer.layout import Layer, Net, Sheet
from pi_analyzer.mesh import EPS, MU, planar, triangulate
from pi_analyzer.reduce import project
from pi_analyzer.returns import _partial, loop_factor


def test_cutout_and_coincident_contacts():
    poly = sh.box(0, 0, 0.01, 0.012).difference(sh.box(0.002, 0.004, 0.006, 0.005))
    contacts = np.array([[0.003, 0.004], [0.003, 0.004], [0.0, 0.0023], [0.007, 0.009]])
    xy, tri, area, pins = triangulate(poly, 0.001, contacts)
    assert area.sum() == pytest.approx(poly.area, rel=1e-10)
    assert pins[0] == pins[1]
    np.testing.assert_allclose(xy[pins], contacts)
    assert np.all(sh.contains_xy(poly, *xy[tri].mean(axis=1).T))
    assert sh.area(sh.union_all(sh.polygons(xy[tri])).symmetric_difference(poly)) < 1e-15


def test_rectangular_cavity_first_resonance(tmp_path):
    path = tmp_path / "plate.spd"
    path.write_text(
        """
.Package $Board
.Shape Supply
Box1::P+ 0mm 0mm 40mm 20mm
.EndShape
.Shape Return
Box2::G+ 0mm 0mm 40mm 20mm
.EndShape
Signal$A Thickness = 18u Conductivity = 1e12 Shape = Supply
Medium$Gap Thickness = 0.1mm Permittivity = 4 LossTangent = 0
Signal$B Thickness = 18u Conductivity = 1e12 Shape = Return
Node1::P X = 2mm Y = 10mm Layer = Signal$A
Node2::G X = 2mm Y = 10mm Layer = Signal$B
.Port
P1 PositiveTerminal Node1 NegativeTerminal Node2
.EndPort
.EndPackage
""",
        encoding="ascii",
    )
    f10 = 1 / (2 * 0.040 * np.sqrt(4 * MU * EPS))
    hz = f10 * np.linspace(0.975, 1.025, 201)
    errors = []
    for scale in (1, 0.5):

        def refine(poly, pitch, contacts, scale=scale):
            return triangulate(poly, pitch * scale, contacts)

        with patch("pi_analyzer.mesh.triangulate", side_effect=refine):
            z = analyze(path, hz, backend="cpu", workers=1, mesh="uniform").z[:, 0, 0]
        errors.append(abs(hz[np.argmax(abs(z))] / f10 - 1))
    assert errors[1] <= errors[0] < 0.005
    z = analyze(path, hz, backend="cpu", workers=1).z[:, 0, 0]
    assert abs(hz[np.argmax(abs(z))] / f10 - 1) <= errors[0]


def test_a_plane_too_large_for_the_wavelength_pitch_is_reported(tmp_path):
    board = """
.Package $Board
.Shape Supply
Box1::P+ 0mm 0mm SIDE SIDE
.EndShape
.Shape Return
Box2::G+ 0mm 0mm SIDE SIDE
.EndShape
Signal$A Thickness = 18u Conductivity = 5.8e7 Shape = Supply
Medium$Gap Thickness = 0.1mm Permittivity = 4 LossTangent = 0.02
Signal$B Thickness = 18u Conductivity = 5.8e7 Shape = Return
Node1::P X = 2mm Y = 10mm Layer = Signal$A
Node2::G X = 2mm Y = 10mm Layer = Signal$B
.Port
P1 PositiveTerminal Node1 NegativeTerminal Node2
.EndPort
.EndPackage
"""

    def coarse(poly, pitch, contacts):
        return triangulate(poly, 8 * pitch, contacts)

    told = []
    for side in ("400mm", "40mm"):
        path = tmp_path / f"{side}.spd"
        path.write_text(board.replace("SIDE", side), encoding="ascii")
        with patch("pi_analyzer.mesh.triangulate", side_effect=coarse):
            warnings = analyze(
                path, np.geomspace(1e6, 1e9, 5), backend="cpu", workers=1, mesh="uniform"
            ).warnings
        told.append(any("메시 간격 확대" in w for w in warnings))
    assert told == [True, False]


def _large_plane(folder, hz):
    """One port on a plane with more modes than its first snapshots span: warnings, graph and rail model."""
    path = folder / "plane.spd"
    path.write_text(
        """
.Package $Board
.Shape Supply
Box1::P+ 0mm 0mm 165mm 104mm
.EndShape
.Shape Return
Box2::G+ 0mm 0mm 165mm 104mm
.EndShape
Signal$A Thickness = 18u Conductivity = 5.8e7 Shape = Supply
Medium$Gap Thickness = 0.2mm Permittivity = 4 LossTangent = 0.002
Signal$B Thickness = 18u Conductivity = 5.8e7 Shape = Return
Node1::P X = 15mm Y = 41mm Layer = Signal$A
Node2::G X = 15mm Y = 41mm Layer = Signal$B
.Port
P1 PositiveTerminal Node1 NegativeTerminal Node2
.EndPort
.EndPackage
""",
        encoding="ascii",
    )
    seen = []

    def keep(graph, *rest):
        seen.append((graph, project(graph, *rest)))
        return seen[-1][1]

    def coarse(poly, pitch, contacts, *rest):
        return triangulate(poly, 2.5 * pitch, contacts, *rest)

    with (
        patch.object(reduce, "project", keep),
        patch("pi_analyzer.mesh.triangulate", side_effect=coarse),
    ):
        warnings = analyze(path, hz, backend="cpu", workers=1, mesh="uniform").warnings
    return [w for w in warnings if w.startswith("전원망 축소 모델")], *seen[0]


def _off(graph, system, hz):
    """Largest error of the reduced port impedance against sparse direct solves."""
    specs, incidence, weights, types, rhs = reduce._index(graph)
    errors = []
    for f in hz[:, None]:
        y = np.array([reduce.admittance(key, 2j * np.pi * f, {})[0] for key in specs])
        nodal = incidence.T @ incidence.multiply((y[types] * weights)[:, None])
        full = rhs[:, 0] @ reduce.factor(nodal).solve(rhs[:, 0].astype(complex))
        small = np.einsum("g,gij->ij", reduce.coefficients(system.law, f, {})[0], system.stamps)
        small = system.drive[:, 0] @ np.linalg.solve(small, system.drive[:, 0])
        errors.append(abs(small / full - 1))
    return max(errors)


def test_snapshots_are_added_until_a_large_plane_is_right_between_a_few_requested_points(tmp_path):
    hz = np.geomspace(1e7, 3e9, 5)
    between = np.linspace(1.5e9, 2.99e9, 40)
    with patch.object(reduce, "ADDED", 0):
        warned, graph, system = _large_plane(tmp_path, hz)
    assert _off(graph, system, between) > 0.5 and warned
    warned, graph, system = _large_plane(tmp_path, hz)
    assert _off(graph, system, between) < 1e-6 and not warned


def test_a_rail_model_settles_on_neither_held_snapshots_nor_part_of_the_points(tmp_path):
    _, graph, _ = _large_plane(tmp_path, np.geomspace(1e7, 3e9, 5))
    # The first comparison differs most at a frequency of which the model already holds a snapshot.
    hz = np.geomspace(1e7, 3e9, 81)
    assert _off(graph, project(graph, hz, {}), hz[-30:]) < 1e-6
    # The grid of a band can hold a frequency twice, up to rounding.
    twins = np.union1d(hz, np.nextafter(hz, 0))
    assert _off(graph, project(graph, twins, {}), hz[-30:]) < 1e-6
    # A pass takes every eighth point, and the model is wrong at others.
    hz = np.geomspace(1e7, 3e9, 520)
    with patch.object(reduce, "PASS", 1):
        assert _off(graph, project(graph, hz, {}), hz[-30:]) < 1e-6


def test_a_rail_model_is_checked_although_half_of_its_snapshots_span_all_of_them(tmp_path):
    _, graph, _ = _large_plane(tmp_path, np.geomspace(1e7, 3e9, 5))
    hz = np.geomspace(1e7, 3e9, 81)
    # Snapshots up to the first resonances are smooth and hold little of the band above.
    with patch.object(reduce, "samples", lambda _: list(range(0, 64, 4))):
        assert _off(graph, project(graph, hz, {}), hz[-30:]) < 1e-6


def test_linear_field_energy_and_charge():
    poly = sh.Polygon([(0.0, 0.0), (0.015, 0.0), (0.012, 0.005), (0.0, 0.009)])
    layer = Layer(0, 15e-6, 0.001, 5.8e7, 4, 0.01)
    sheet = Sheet("p", poly, 1.0, capacitance=40e-12, gap=1e-4)
    g = Graph()
    node = g.new()
    with patch("pi_analyzer.mesh.triangulate", wraps=triangulate) as fn:
        planar(g, "p", sheet, layer, [(0.002, 0.004, node)], 2e9)
    points, _, _, _ = triangulate(*fn.call_args.args)
    voltage = np.r_[0, 0.002, points[:, 0]]
    energy = sum(
        w * (voltage[a] - voltage[b]) ** 2
        for key, edges in g.edges.items()
        if key[0] == "metal"
        for a, b, w in edges
    )
    assert energy == pytest.approx(poly.area * layer.sigma * layer.t / 2, rel=1e-9)
    assert sum(c for _, _, c in g.edges["cap", 0]) == pytest.approx(sheet.capacitance, abs=1e-22)


def test_sheet_return_split_and_contact_reset():
    shape = sh.box(0, 0, 0.01, 0.01)
    a, b, c = [Sheet(name, shape, 1.0) for name in "abc"]
    layers = {name: Layer(i * 1e-4, 12e-6, 0.001, 5.8e7, 4, 0.01) for i, name in enumerate("abc")}
    layout = SimpleNamespace(layers=layers, nets={"P": Net(sheets=[b]), "G": Net(sheets=[a, c])})
    pair_planes(layout, "G")
    assert b.split == pytest.approx(0.5)
    assert b.gap == pytest.approx(44e-6)
    cap = b.capacitance
    layout.nets["G"].sheets.pop()
    pair_planes(layout, "G")
    assert b.split == pytest.approx(1.0)
    assert b.capacitance == pytest.approx(cap / 2, rel=1e-12, abs=0)


def test_modal_overlap_energy_bound():
    rng = np.random.default_rng(41)
    fields = {i: (None, rng.normal(size=(20, 4))) for i in range(3)}
    _normalize(fields, 1)
    assert np.linalg.norm(np.vstack([a for _, a in fields.values()]), ord=2) <= 1 + 1e-12


def test_via_return_single_barrel_and_outside_span():
    h, r = 1.6e-3, 60e-6
    layers = {k: SimpleNamespace(z=z) for k, z in zip("abc", (0.0, h, 0.3 * h))}
    job = SimpleNamespace(
        layers=layers, return_vias={("a", "c"): np.array([[0.00014, 0, r]])}, neighbours={}
    )
    assert loop_factor(job, 0, 0, "a", "b", r) is None
    factors = []
    for d in (0.3e-3, 0.7e-3):
        job.neighbours.clear()
        job.return_vias["a", "b"] = np.array([[d, 0, r]])
        value = loop_factor(job, 0, 0, "a", "b", r)
        assert value == pytest.approx(2 * (_partial(h, r) - _partial(h, d)), abs=0.025)
        factors.append(value)
    assert factors[0] < factors[1]


def test_paired_via_modal_transform():
    g = Graph()
    a, b = g.new(), g.new()
    g.ports = {0: (a, 0), 1: (b, 0)}
    r, ell, radius, h, d = 0.003, 24e-12, 20e-6, 40e-6, 80e-6
    _microvias(g, {("top", "mid", r, ell, 0, radius, h): [(0, 0, a, 0), (d, 0, b, 0)]})
    hz = np.array([1e4, 1e9])
    m = project(g, hz, {})
    z = m.drive.T @ np.linalg.solve(
        np.einsum("fk,kij->fij", m.coefficients, m.stamps), np.broadcast_to(m.drive, (len(hz), 2, 2))
    )
    mutual = ell - MU * h / (2 * np.pi) * np.log(d / radius)
    np.testing.assert_allclose(z[:, 0, 0], r + 2j * np.pi * hz * ell, rtol=1e-9)
    np.testing.assert_allclose(z[:, 1, 1], z[:, 0, 0])
    np.testing.assert_allclose(z[:, 0, 1], 2j * np.pi * hz * mutual, atol=1e-12)
    np.testing.assert_allclose(z[:, 1, 0], z[:, 0, 1], atol=1e-12)


def test_sparse_interface_matches_dense_over_multiple_modes():
    hz = np.geomspace(1e4, 2e9, 29)
    dense = analyze(demo_path(), hz, backend="cpu", workers=2)
    with (
        patch("pi_analyzer.solver.DENSE", 1),
        patch("pi_analyzer.solver.splu", wraps=splu) as sparse,
        patch("pi_analyzer.solver.coupling", wraps=coupling) as used,
    ):
        reduced = analyze(demo_path(), hz, backend="cpu", workers=2)
    assert sparse.called
    assert any(len(mode.keys) > 1 for mode in used.call_args.args[0])
    np.testing.assert_allclose(reduced.z, dense.z, rtol=1e-8, atol=1e-11)
    assert np.max(np.linalg.norm(reduced.s, ord=2, axis=(1, 2))) <= 1 + 1e-9
