"""Independent checks of reference conductors, sub-element voids and shared returns."""

from concurrent.futures import ThreadPoolExecutor
from threading import get_ident
from types import SimpleNamespace

import numpy as np
import pytest
import shapely as sh
from scipy import sparse
from scipy.sparse.linalg import spsolve

from pi_analyzer import ground
from pi_analyzer.adapt import MODES
from pi_analyzer.apertures import local_fill, perforate
from pi_analyzer.api import analyze
from pi_analyzer.circuits import read_circuits
from pi_analyzer.geometry import Graph, plan
from pi_analyzer.layout import Layer, Sheet, read_layout
from pi_analyzer.mesh import planar, triangulate
from pi_analyzer.reduce import _pack, admittance, coefficients, project
from pi_analyzer.reference import _trial, basis, hierarchy
from pi_analyzer.returns import loop_factor, loop_matrix, microvia_factors

BOARD = """
.Package $Board
.Shape Return
Box1::G+ 0mm 0mm 12mm 4mm
.EndShape
Signal$A Thickness = 18u Conductivity = 5.8e7 Shape = Return
Node1::P X = 1mm Y = 6mm Layer = Signal$A
Node2::G X = 1mm Y = 2mm Layer = Signal$A
Node3::G X = 11mm Y = 2mm Layer = Signal$A
.PartialCkt load ExtNode = 1 2
R1 1 2 25m
.EndPartialCkt
.Connect R1 load
1 $Board.Node1::P
2 $Board.Node2::G
.EndC
.Port
Near PositiveTerminal Node1 NegativeTerminal Node2
Far PositiveTerminal Node1 NegativeTerminal Node3
.EndPort
.EndPackage
"""


@pytest.mark.parametrize("mesh", ["uniform", "adaptive"])
def test_negative_terminal_and_reference_mesh_against_nodal_solution(tmp_path, mesh):
    path = tmp_path / "return.spd"
    path.write_text(BOARD, encoding="ascii")
    hz = np.array([1e3, 5e8, 2e9])
    result = analyze(path, hz, backend="cpu", workers=1, mesh=mesh)
    circuit = read_circuits(path)
    layout = read_layout(path, circuit, lambda *_: None)
    jobs, _ = plan(layout, circuit)
    g = ground.build(layout, circuit, jobs[0].reference, hz[-1], MODES[mesh])
    assert g.cells > 100 and (g.refinement[0] > 0) == (mesh == "adaptive")
    near, far = g.negative
    assert near != far
    keep = np.arange(g.size) != near
    unit = (np.arange(g.size) == far).astype(float)[keep]
    for h, z in zip(hz, result.z):
        a = sparse.csr_matrix((g.size, g.size), dtype=complex)
        for key, i, j, w in g.edges:
            y = w * admittance(key, 2j * np.pi * h, {})
            a += sparse.coo_matrix((y, (i, j)), shape=a.shape)
        a = a + a.T
        y = sparse.diags(np.asarray(a.sum(axis=1)).ravel()) - a
        drop = unit @ spsolve(y[keep][:, keep], unit)
        assert drop.real > 0 and drop.imag > 0
        np.testing.assert_allclose(z, [[0.025, 0.025], [0.025, 0.025 + drop]], atol=1e-9)
    reverse = BOARD.replace(
        "Near PositiveTerminal Node1 NegativeTerminal Node2\nFar PositiveTerminal Node1 NegativeTerminal Node3",
        "Far PositiveTerminal Node1 NegativeTerminal Node3\nNear PositiveTerminal Node1 NegativeTerminal Node2",
    )
    path.write_text(reverse, encoding="ascii")
    flipped = analyze(path, hz, backend="cpu", workers=1, mesh=mesh)
    np.testing.assert_allclose(flipped.z[:, ::-1, ::-1], result.z, atol=1e-9)


def test_small_apertures_and_local_conductor_fraction():
    sheet = Sheet("G", sh.box(0, 0, 0.01, 0.01), 1.0)
    data = b"Circle1::G- 5mm 5mm 0.04mm\n"
    hole = np.array([[0.005, 0.005, np.pi * (4e-5) ** 2, 0.0]])
    sheet.apertures = hole
    shape, rest, count = perforate(sheet, [(0.005, 0.0049)], data)
    assert count == 1 and len(rest) == 0
    assert not shape.covers(sh.Point(0.005, 0.005))
    pts, tri, areas, _ = triangulate(shape, 0.0005, np.empty((0, 2)))
    assert areas.sum() == pytest.approx(shape.area, abs=1e-15)
    assert not sh.contains_xy(sh.Point(0.005, 0.005).buffer(38e-6), *pts[tri].mean(axis=1).T).any()
    pts, tri, areas, _ = triangulate(sheet.shape, 0.0005, np.empty((0, 2)))
    fill = local_fill(pts, tri, areas, hole)
    assert (1 - fill) @ areas == pytest.approx(hole[0, 2], abs=1e-15)
    dist = np.linalg.norm(pts[tri].mean(axis=1) - 0.005, axis=1)
    assert fill[dist.argmin()] < 1 and fill[dist.argmax()] == 1


def test_coupled_barrels_match_impedance_matrix():
    h, r = 1.6e-3, 60e-6
    xy = np.array([[0.0, 0.0], [0.65e-3, 0.0], [1.3e-3, 0.0]])
    returns = np.column_stack((xy[:, 0], np.full(3, 0.55e-3), np.full(3, r)))
    job = SimpleNamespace(
        layers={k: SimpleNamespace(z=z) for k, z in zip("ab", (0.0, h))},
        return_vias={("a", "b"): returns},
        neighbours={},
    )
    coeff = loop_matrix(job, xy, "a", "b", r)
    assert np.linalg.eigvalsh(coeff).min() > 0 and coeff[0, 1] > coeff[0, 2] > 0
    assert coeff[0, 0] == pytest.approx(loop_factor(job, 0, 0, "a", "b", r), abs=0.025)
    resistance = 0.003
    inductance = 2e-7 * h * coeff
    g = Graph()
    edges = []
    for k, l in enumerate(np.diag(inductance)):
        p = g.new()
        g.ports[k] = (p, 0)
        edges.append(g.copper(p, 0, resistance, l, 0.0))
    g.bundles.append((edges, 0.0, inductance / resistance, np.eye(3)))
    hz = np.array([1.0e3, 5.0e8, 2.0e9])
    m = project(g, hz, {})
    y = np.einsum("fk,kij->fij", m.coefficients, m.stamps)
    z = m.drive.T @ np.linalg.solve(y, np.broadcast_to(m.drive, y.shape))
    expected = resistance * np.eye(3) + 2j * np.pi * hz[:, None, None] * inductance
    np.testing.assert_allclose(z, expected, atol=1e-12)
    k, _ = microvia_factors(xy, returns[:1], r, h, [])
    assert k[0] < k[1] < k[2]


def test_insulating_hole_current_crowding():
    # An insulating circle in an infinite sheet doubles the tangential field at its poles.
    radius = 60.0e-6
    disk = sh.Point(0, 0).buffer(radius, quad_segs=4)
    area = sh.box(-0.005, -0.005, 0.005, 0.005).difference(disk)
    sheet = Sheet("G", area, 1.0, gap=1.0e-4)
    layer = Layer(0.0, 18.0e-6, 0.0, 5.8e7, 4.0, 0.01)
    g = Graph(is_ground=True)
    planar(g, "G", sheet, layer, [], 2.0e9)
    xy, ids = g.surfaces["G"][0]
    _, i, j, w = g.tri_edges[0]
    adj = sparse.csr_matrix((w, (i - ids[0], j - ids[0])), shape=(len(xy), len(xy)))
    adj = adj + adj.T
    lap = sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj
    fixed = np.max(np.abs(xy), axis=1) > 0.004999
    v = xy[:, 0].copy()
    v[~fixed] = spsolve(lap[~fixed][:, ~fixed], -(lap[~fixed][:, fixed] @ v[fixed]))
    edge = np.flatnonzero(np.isclose(np.linalg.norm(xy, axis=1), radius, atol=1e-12))
    assert len(edge) >= 12
    ratio = np.ptp(v[edge]) / np.ptp(xy[edge, 0])
    assert ratio == pytest.approx(2.0, rel=0.05)


def test_clearance_and_return_current_sharing():
    xy = np.array([[0.0, 0.0]])
    returns = np.array([[132.0e-6, 0.0, 20.0e-6], [-132.0e-6, 0.0, 20.0e-6]])
    height = 25.0e-6
    radius = 20.0e-6
    hole = np.array([[0.0, 0.0, np.pi * (50.0e-6) ** 2]])
    outside, loss = microvia_factors(xy, returns, radius, height, [])
    inside, shared = microvia_factors(xy, returns, radius, height, [(10.0e-6, hole)])
    assert 0 < inside[0] < outside[0]
    assert shared[0] == loss[0] == 1.5
    hole[0, 0] = 1.0e-3
    np.testing.assert_array_equal(
        microvia_factors(xy, returns, radius, height, [(10.0e-6, hole)])[0], outside
    )


def test_metal_stamp_reduction_retains_complex_admittance():
    jw = 2j * np.pi * np.geomspace(1.0e3, 2.0e9, 241)
    specs = [("cap", 0.0), *(("metal", tau, 3.0e-9) for tau in np.geomspace(1e-10, 2e-9, 100))]
    coeff = np.column_stack([admittance(spec, jw, {}) for spec in specs])
    stamps = np.random.default_rng(3).normal(size=(len(specs), 4, 4))
    stamps = stamps @ stamps.transpose(0, 2, 1)
    blocks, pack = _pack(coeff, stamps, list(range(1, len(stamps))))
    assert len(blocks) < len(stamps) / 2
    # The packed functions also hold at frequencies between the ones they were fitted on.
    for hz in (jw.imag / (2 * np.pi), np.geomspace(1.3e3, 1.9e9, 57)):
        full = np.column_stack([admittance(spec, 2j * np.pi * hz, {}) for spec in specs])
        np.testing.assert_allclose(
            coefficients((specs, pack), hz, {}) @ blocks.reshape(len(blocks), -1),
            full @ stamps.reshape(len(stamps), -1),
            rtol=1.0e-9,
            atol=1.0e-10,
        )


def test_amg_trial_including_zero_drive():
    n = 20100
    a = sparse.diags(np.array([-1.0, 2.2, -1.0]), [-1, 0, 1], shape=(n, n), format="csr")
    levels, lu = hierarchy(a, direct=False)
    f = np.zeros((n, 3))
    f[n // 2, 1], f[n // 3, 2] = 1.0, -1.0
    x = _trial(levels, lu, f, lambda: None)
    assert levels and np.isfinite(x).all()
    assert np.linalg.norm(a @ x - f) < 1.0e-5
    assert not hierarchy(a)[0]


def test_ground_slot_and_differential_transfer(tmp_path):
    path = tmp_path / "slotted.spd"
    hz = np.array([1.0e3, 5.0e8, 2.0e9])

    def response(slot):
        path.write_text(BOARD.replace(".EndShape", slot + "\n.EndShape"), encoding="ascii")
        return analyze(path, hz, backend="cpu", workers=1).z

    plain = response("")
    slotted = response("Box2::G- 5mm 0.2mm 2mm 3.6mm")
    np.testing.assert_allclose(slotted[:, 0, :], plain[:, 0, :], atol=1.0e-9)
    assert np.all(abs(slotted[:, 1, 1] - 0.025) > abs(plain[:, 1, 1] - 0.025))


def test_parallel_return_fields_equal_serial(monkeypatch):
    n = 20100
    matrix = sparse.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(n, n), format="csr")
    negative = np.array([0, 250, 500])
    contacts = np.r_[negative, np.linspace(710, n - 1, 40, dtype=int)]
    f = sparse.csr_matrix(
        (np.ones(len(contacts)), (contacts, np.arange(len(contacts)))), shape=(n, len(contacts))
    )
    args = (matrix, f, negative, sparse.eye(40, format="csr"), lambda: None)
    reference = basis(*args, limit=18)
    threads = set()

    def trial(*call):
        threads.add(get_ident())
        return _trial(*call)

    monkeypatch.setattr("pi_analyzer.reference._trial", trial)
    with ThreadPoolExecutor(3) as pool:
        parallel = basis(*args, limit=18, pool=pool)
    assert parallel.shape == (n, 18)
    # The exact factor of a mesh this small serves every thread, in the same blocks of eight columns.
    assert threads and get_ident() not in threads
    np.testing.assert_array_equal(parallel, reference)
