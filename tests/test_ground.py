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
from pi_analyzer.reduce import _pack, admittance, coefficients, factor, project
from pi_analyzer.reference import _trial, basis, hierarchy
from pi_analyzer.reference import project as return_model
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


def nodal(path, hz, mesh):
    """GND network of a board, and the drop between its two negative terminals in the whole network."""
    circuit = read_circuits(path)
    layout = read_layout(path, circuit, lambda *_: None)
    jobs, _ = plan(layout, circuit)
    g = ground.build(layout, circuit, jobs[0].reference, hz[-1], MODES[mesh])
    near, far = g.negative
    assert near != far
    keep = np.arange(g.size) != near
    unit = (np.arange(g.size) == far).astype(float)[keep]
    drops = []
    for h in hz:
        a = sparse.csr_matrix((g.size, g.size), dtype=complex)
        for key, i, j, w in g.edges:
            y = w * admittance(key, 2j * np.pi * h, {})
            a += sparse.coo_matrix((y, (i, j)), shape=a.shape)
        a = a + a.T
        y = sparse.diags(np.asarray(a.sum(axis=1)).ravel()) - a
        drops.append(unit @ spsolve(y[keep][:, keep], unit))
    return g, np.array(drops)


@pytest.mark.parametrize("mesh", ["uniform", "adaptive"])
def test_negative_terminal_and_reference_mesh_against_nodal_solution(tmp_path, mesh):
    path = tmp_path / "return.spd"
    path.write_text(BOARD, encoding="ascii")
    hz = np.array([1e3, 5e8, 2e9])
    result = analyze(path, hz, backend="cpu", workers=1, mesh=mesh)
    g, drops = nodal(path, hz, mesh)
    assert g.cells > 100 and (g.refinement[0] > 0) == (mesh == "adaptive")
    for z, drop in zip(result.z, drops):
        assert drop.real > 0 and drop.imag > 0
        np.testing.assert_allclose(z, [[0.025, 0.025], [0.025, 0.025 + drop]], atol=1e-9)
    reverse = BOARD.replace(
        "Near PositiveTerminal Node1 NegativeTerminal Node2\nFar PositiveTerminal Node1 NegativeTerminal Node3",
        "Far PositiveTerminal Node1 NegativeTerminal Node3\nNear PositiveTerminal Node1 NegativeTerminal Node2",
    )
    path.write_text(reverse, encoding="ascii")
    flipped = analyze(path, hz, backend="cpu", workers=1, mesh=mesh)
    np.testing.assert_allclose(flipped.z[:, ::-1, ::-1], result.z, atol=1e-9)


def test_assumed_access_via_keeps_its_distance_to_the_next_contact(tmp_path):
    """A pad on the outer layer 0.15 mm from a contact of the return, closer than the coarse mesh resolves."""
    path = tmp_path / "pad.spd"
    text = BOARD.replace(
        "Signal$A Thick", "Signal$T Thickness = 18u\nMedium$M Thickness = 0.1mm\nSignal$A Thick"
    )
    text = text.replace(
        "Node2::G X = 1mm Y = 2mm Layer = Signal$A", "Node2::G X = 5.15mm Y = 2mm Layer = Signal$T"
    )
    path.write_text(text.replace("Node3::G X = 11mm", "Node3::G X = 5mm"), encoding="ascii")
    z = analyze(path, np.array([1e3, 1e4]), backend="cpu", workers=1).z[0]
    barrel = 0.118e-3 / (np.pi * ground.LAND**2 * 5.8e7)
    spread = np.log(0.15e-3**2 / (ground.LAND * 40e-6)) / (2 * np.pi * 18e-6 * 5.8e7)
    assert (z[1, 1] - z[0, 0]).real == pytest.approx(barrel + spread, rel=0.03)


@pytest.mark.parametrize("x", [5, 5.1])
def test_assumed_access_via_above_an_antipad_does_not_follow_the_mesh(tmp_path, monkeypatch, x):
    """The pad on the outer layer lies over an opening of the return. Its contact goes to the rim, with a land."""
    path = tmp_path / "void.spd"
    text = BOARD.replace(
        "Signal$A Thick", "Signal$T Thickness = 18u\nMedium$M Thickness = 0.1mm\nSignal$A Thick"
    )
    text = text.replace(
        "Node2::G X = 1mm Y = 2mm Layer = Signal$A", f"Node2::G X = {x}mm Y = 2mm Layer = Signal$T"
    )
    path.write_text(text.replace("12mm 4mm", "30mm 20mm\nCircle1::G- 5mm 2mm 0.25mm"), encoding="ascii")
    drop = []
    for passes in (0, 6):
        monkeypatch.setitem(MODES, "fixed", (0.0, passes))
        z = analyze(path, np.array([1e3, 1e4]), backend="cpu", workers=1, mesh="fixed").z[0]
        drop.append((z[1, 1] - z[0, 1]).real)
    assert drop[1] == pytest.approx(drop[0], rel=0.05), drop


@pytest.mark.parametrize("direct", [True, False])
def test_resonances_between_ground_planes_against_nodal_solution(tmp_path, monkeypatch, direct):
    # Two sheets joined by one via, and the port far away from it. Both solution paths.
    text = BOARD.replace("12mm 4mm", "80mm 40mm").replace("X = 1mm Y = 6mm", "X = 1mm Y = 42mm")
    text = text.replace("X = 11mm Y = 2mm Layer = Signal$A", "X = 2mm Y = 38mm Layer = Signal$B")
    text = text.replace(
        "Node1::P",
        """.Shape Lower
Box2::G+ 0mm 0mm 80mm 40mm
.EndShape
Medium$AB Thickness = 0.1mm
Signal$B Thickness = 18u Conductivity = 5.8e7 Shape = Lower
.PadStackDef TH 75u 50u
.EndPadStackDef
Node4::G X = 79mm Y = 1mm Layer = Signal$A
Node5::G X = 79mm Y = 1mm Layer = Signal$B
Via1::G UpperNode = Node4 LowerNode = Node5 PadStack = TH
Node1::P""",
        1,
    )
    path = tmp_path / "cavity.spd"
    path.write_text(text, encoding="ascii")
    hz = np.geomspace(1e6, 3e9, 12)
    monkeypatch.setattr("pi_analyzer.reference.hierarchy", lambda a: hierarchy(a, direct))
    result = analyze(path, hz, backend="cpu", workers=1, mesh="uniform")
    _, drops = nodal(path, hz, "uniform")
    np.testing.assert_allclose(result.z[:, 1, 1], 0.025 + drops, rtol=3e-3)
    assert not any("GND 축소" in w or "반복 풀이" in w for w in result.warnings)
    assert np.linalg.norm(result.s, 2, axis=(1, 2)).max() <= 1
    # Cut short, or without converged fields, the loop says that the model may be wrong.
    if direct:
        monkeypatch.setattr("pi_analyzer.reference.ADDED", 1)
    else:
        monkeypatch.setattr("pi_analyzer.reference._trial", lambda *call: _trial(*call[:7], steps=9))
    short = analyze(path, hz, backend="cpu", workers=1, mesh="uniform")
    assert any("GND 축소" in w for w in short.warnings)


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


def test_return_pads_on_a_lone_trace_leave_nothing_to_refine(tmp_path):
    """Their currents reach neither the sheet nor a part, so no field steers the refinement."""
    path = tmp_path / "trace.spd"
    trace = "Trace1::G StartingNode = Node2::G EndingNode = Node3::G\n.PartialCkt"
    text = BOARD.replace("Y = 2mm", "Y = 8mm").replace(".PartialCkt", trace, 1)
    path.write_text(text, encoding="ascii")
    uniform, adaptive = (
        analyze(path, np.array([1e3, 1e9]), backend="cpu", workers=1, mesh=mesh)
        for mesh in ("uniform", "adaptive")
    )
    np.testing.assert_allclose(adaptive.z, uniform.z, rtol=1e-12)
    assert any("GND 세분화 0회" in text for text in adaptive.details)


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
    # The exact factor of a mesh this small serves every thread, in the same blocks of eight columns.
    assert threads and get_ident() not in threads
    np.testing.assert_array_equal(parallel, reference)


def test_trial_fields_iterate_until_the_residual_is_gone():
    # Four sheets with holes, of very different conductance and joined by six vias a pair.
    rng = np.random.default_rng(3)
    centres = np.column_stack((rng.uniform(0.002, 0.058, 150), rng.uniform(0.002, 0.038, 150)))
    plate = sh.box(0, 0, 0.06, 0.04).difference(
        sh.union_all(sh.buffer(sh.points(centres), 0.5e-3, quad_segs=4))
    )
    points, faces, areas, _ = triangulate(plate, 0.6e-3, np.empty((0, 2)))
    corners = points[faces]
    e = np.roll(corners, -1, axis=1) - corners
    cot = -(e * np.roll(e, 1, axis=1)).sum(axis=2) / (4 * areas[:, None])
    y = sparse.coo_matrix(
        (cot.ravel(), (np.roll(faces, -1, axis=1).ravel(), np.roll(faces, 1, axis=1).ravel()))
    )
    y = (y + y.T).tocsr()
    sheet = sparse.diags(np.asarray(y.sum(axis=1)).ravel()) - y
    blocks = [[None] * 4 for _ in range(4)]
    for i, conductance in enumerate((1.0, 1000.0, 0.01, 30.0)):
        blocks[i][i] = conductance * sheet
    for i in range(3):
        vias = rng.choice(len(points), 6, replace=False)
        link = sparse.coo_matrix((np.full(6, 1000.0), (vias, vias)), shape=sheet.shape)
        blocks[i][i], blocks[i + 1][i + 1] = blocks[i][i] + link, blocks[i + 1][i + 1] + link
        blocks[i][i + 1] = blocks[i + 1][i] = -link
    a = sparse.bmat(blocks).tocsr()[1:][:, 1:]
    f = np.zeros((a.shape[0], 3))
    f[a.shape[0] // 2, 1], f[3 * a.shape[0] // 4, 2] = 1.0, -1.0
    exact = factor(a.tocsc()).solve(f)
    levels, lu = hierarchy(a, direct=False)
    said = []
    x = _trial(levels, lu, f, lambda: None, warn=said.append)
    assert levels and not said
    np.testing.assert_allclose(x, exact, atol=1.0e-6 * abs(exact).max())
    # Three steps, the limit of 0.3, leave percents of the field missing, and say so now.
    short = _trial(levels, lu, f, lambda: None, warn=said.append, steps=3)
    assert said and np.linalg.norm(short - exact) > 0.01 * np.linalg.norm(exact)


@pytest.mark.parametrize("direct", [True, False])
def test_return_patterns_are_kept_while_their_energy_shows(monkeypatch, direct):
    # A lossy line: contacts a few cells apart do not share their return current.
    monkeypatch.setattr("pi_analyzer.reference.hierarchy", lambda a: hierarchy(a, direct))
    n = 4000
    matrix = sparse.diags([-1.0, 2.5, -1.0], [-1, 0, 1], shape=(n, n), format="csr")
    negative = np.array([0, 250, 500])
    for weights, last, kept in (
        (np.where(np.arange(120) % 12 == 5, 1.0, 1.0e-4), n - 1, 10),
        (np.ones(300), n - 1, 256),
        # Contacts side by side, which the coarse levels of the iteration do not tell apart.
        (np.ones(120), 829, 120),
        # Fewer patterns than the least number, and none.
        (np.ones(5), n - 1, 5),
        (np.ones(0), n - 1, 0),
    ):
        contacts = np.r_[negative, np.linspace(710, last, len(weights), dtype=int)]
        f = sparse.csr_matrix(
            (np.ones(len(contacts)), (contacts, np.arange(len(contacts)))), shape=(n, len(contacts))
        )
        u = basis(matrix, f, negative, sparse.csr_matrix(np.diag(weights)), lambda: None, limit=2)
        # Two port groups besides the gauge, then the patterns that carry energy, 256 at most.
        assert u.shape == (n, 2 + kept)


def test_ground_model_holds_at_both_ends_of_the_sweep():
    # Two copper paths side by side. The current divides by resistance at 1 kHz, by inductance at 2 GHz.
    n = 40
    along, rungs = np.arange(n - 1), np.arange(0, n, 3)
    edges = [
        (("metal", 1.0e-9, 0.0), along, along + 1, np.ones(n - 1)),
        (("metal", 1.0e-11, 0.0), n + along, n + along + 1, np.full(n - 1, 0.2)),
        (("metal", 1.0e-10, 0.0), rungs, n + rungs, np.full(len(rungs), 5.0)),
    ]
    net = SimpleNamespace(edges=edges, size=2 * n, negative=np.array([0, n // 2, n - 1]), warnings=set())
    hz = np.geomspace(1.0e3, 2.0e9, 25)
    model = return_model(net, [], hz, {}, sparse.csr_matrix((0, 0)), lambda: None)
    for k, h in enumerate(hz):
        a = sparse.csr_matrix((net.size, net.size), dtype=complex)
        for key, i, j, w in edges:
            a += sparse.coo_matrix((w * admittance(key, 2j * np.pi * h, {}), (i, j)), shape=a.shape)
        a = a + a.T
        y = (sparse.diags(np.asarray(a.sum(axis=1)).ravel()) - a).tocsc()[1:][:, 1:]
        full = spsolve(y, np.eye(net.size)[1:][:, net.negative[1:]])[net.negative[1:] - 1]
        nodal = np.einsum("i,ijk->jk", model.coefficients[k], model.stamps)
        reduced = model.drive @ np.linalg.solve(nodal, model.drive.T)
        np.testing.assert_allclose(reduced[1:, 1:], full, rtol=2.0e-3)
    assert not net.warnings
