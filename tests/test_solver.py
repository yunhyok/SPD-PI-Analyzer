from dataclasses import replace
from unittest.mock import patch

import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

from pi_analyzer.api import analyze, demo_path, inspect_spd, write_touchstone
from pi_analyzer.circuits import read_circuits
from pi_analyzer.cuda import CudaError
from pi_analyzer.geometry import extract, plan
from pi_analyzer.layout import read_layout
from pi_analyzer.reduce import _index, admittance, project, samples

BOARD = """
.Package $Board
Signal$A Thickness = 35u Material = Cu
Node1::P X = 0mm Y = 0mm Layer = Signal$A
Node2::G X = 0mm Y = 1mm Layer = Signal$A
.PartialCkt load ExtNode = 1 2
R1 1 3 25m
L1 3 4 1.2n
C1 4 2 100n
.EndPartialCkt
.Connect C1 load
1 $Board.Node1::P
2 $Board.Node2::G
.EndC
.Port
P1 PositiveTerminal $Board.Node1::P NegativeTerminal $Board.Node2::G
.EndPort
.EndPackage
"""
HZ = np.geomspace(1e3, 1e9, 61)


def board(tmp_path, text=BOARD):
    path = tmp_path / "한글 입력.spd"
    path.write_text(text, encoding="utf-8")
    return path


def test_rlc_and_reference_impedance(tmp_path):
    path = board(tmp_path)
    before = path.read_bytes()
    result = analyze(path, HZ, z0=1.0, backend="cpu")
    jw = 2j * np.pi * HZ
    expected = 0.025 + jw * 1.2e-9 + 1 / (jw * 1e-7)
    np.testing.assert_allclose(result.z[:, 0, 0], expected, rtol=1e-10)
    np.testing.assert_allclose(result.s[:, 0, 0], (expected - 1) / (expected + 1))
    assert path.read_bytes() == before


def test_two_port_transfer_and_trace_resistance(tmp_path):
    text = BOARD.replace(
        ".Port",
        """
Node3::P X = 10mm Y = 0mm Layer = Signal$A
Trace1::P StartingNode = Node1::P EndingNode = Node3::P
+ Width = 0.25mm
.Port""",
    ).replace(".EndPort", "P2 PositiveTerminal Node3::P NegativeTerminal Node2::G\n.EndPort")
    result = analyze(board(tmp_path, text), HZ, backend="cpu")
    z = result.z
    np.testing.assert_allclose(z[:, 1, 0], z[:, 0, 0], rtol=1e-8)
    expected = 0.01 / (0.25e-3 * 35e-6 * 5.8e7)
    assert (z[0, 1, 1] - z[0, 0, 0]).real == pytest.approx(expected, rel=1e-6)
    assert (z[-1, 1, 1] - z[-1, 0, 0]).real > 2 * expected
    np.testing.assert_allclose(z, z.transpose(0, 2, 1))


def test_pad_lands_are_rotated_and_net_specific(tmp_path):
    text = BOARD.replace("1 $Board.Node1::P", "1 $Board.Node3::P").replace(
        ".Port",
        """
.PadStackDef SQ
.PadDef Signal$A
Regular Box 0.2mm 0.8mm
.EndPadDef
.EndPadStackDef
Node3::P X = 0.3mm Y = 0mm Layer = Signal$A PadStack = SQ AbsoluteRotation = 90
.Port""",
    )
    z = analyze(board(tmp_path, text), HZ, backend="cpu").z
    np.testing.assert_allclose(z, analyze(board(tmp_path), HZ, backend="cpu").z)
    with pytest.raises(ValueError, match="귀환"):
        analyze(board(tmp_path, text.replace("Rotation = 90", "Rotation = 0")), HZ, backend="cpu")


def test_plane_capacitance_and_mesh(tmp_path):
    text = """
.Package $Board
.Shape A
Box1::V+ 0mm 0mm 12mm 12mm
.EndShape
.Shape B
Box2::G+ 0mm 0mm 12mm 12mm
.EndShape
Signal$A Thickness = 35u Shape = A
Medium$Core Thickness = 0.2mm Permittivity = 4 LossTangent = 0
Signal$B Thickness = 35u Shape = B
Node1::V X = 6mm Y = 6mm Layer = Signal$A
Node2::G X = 6mm Y = 6mm Layer = Signal$B
.Port
P1 PositiveTerminal Node1::V NegativeTerminal Node2::G
.EndPort
.EndPackage
"""
    z = analyze(board(tmp_path, text), HZ, backend="cpu").z
    cap = 8.8541878128e-12 * 4 * 0.012**2 / 0.0002
    assert z[0, 0, 0].imag == pytest.approx(-1 / (2 * np.pi * HZ[0] * cap), rel=1e-5)
    assert z[-1, 0, 0].real > 0


def test_reduction_vs_original_sparse_network():
    c = read_circuits(demo_path())
    layout = read_layout(demo_path(), c, lambda *_: None)
    jobs, _ = plan(layout, c)
    g = extract(jobs[0])
    models = {k: model.impedance(HZ) for k, model in c.models.items()}
    system = project(g, HZ, models)
    assert len(system.drive) < system.size / 5
    specs, incidence, weights, types, rhs = _index(g)
    for i in [j for j in range(0, len(HZ), 4) if j not in samples(HZ)]:
        scales = np.array([admittance(spec, 2j * np.pi * HZ, models)[i] for spec in specs])
        y = weights * scales[types]
        A = incidence.T @ incidence.multiply(y[:, None])
        direct = rhs.T @ spsolve(A.tocsc(), rhs)
        projected = np.einsum("i,ijk->jk", scales, system.stamps)
        reduced = system.drive.T @ np.linalg.solve(projected, system.drive)
        np.testing.assert_allclose(reduced, direct, rtol=2e-5, atol=2e-8)


def test_demo_coupling_and_passivity():
    info = inspect_spd(demo_path())
    assert info.points == 301 and len(info.names) == 3
    result = analyze(demo_path(), HZ, backend="cpu", workers=2)
    assert np.max(abs(result.z[:, 0, 2])) > 1e-3
    assert np.linalg.norm(result.s, ord=2, axis=(1, 2)).max() <= 1 + 1e-8
    eye = np.eye(3)
    z = result.z0 * np.linalg.solve(eye - result.s, eye + result.s)
    np.testing.assert_allclose(z, result.z, rtol=1e-8, atol=1e-9)


def test_narrow_peaks_are_warned_about_or_filled_with_added_frequencies():
    info = inspect_spd(demo_path())
    hz = np.geomspace(info.start_hz, info.stop_hz, info.points)
    plain = analyze(demo_path(), hz, backend="cpu")
    filled = analyze(demo_path(), hz, backend="cpu", peaks=True)
    dense = analyze(demo_path(), np.geomspace(info.start_hz, info.stop_hz, 6001), backend="cpu")
    assert any(w.startswith("공진 피크") for w in plain.warnings)
    assert not any(w.startswith("공진 피크") for w in filled.warnings)
    assert any(d.startswith("공진 피크 보강") for d in filled.details)
    assert len(hz) < len(filled.frequencies) < len(hz) + 60 and np.all(np.diff(filled.frequencies) > 0)
    kept = np.searchsorted(filled.frequencies, hz)
    np.testing.assert_array_equal(filled.frequencies[kept], hz)
    np.testing.assert_array_equal(filled.z[kept], plain.z)
    highest = [abs(np.diagonal(r.z, axis1=1, axis2=2)).max(axis=0) for r in (plain, filled, dense)]
    assert (highest[0] < 0.95 * highest[2]).any()
    np.testing.assert_allclose(highest[1], highest[2], rtol=0.01)


def test_backend_retry_and_cancellation(tmp_path):
    path = board(tmp_path)
    with patch("pi_analyzer.solver.Cuda.__enter__", side_effect=CudaError("offline")):
        result = analyze(path, HZ)
        assert any("offline" in warning for warning in result.warnings)
        with pytest.raises(ValueError, match="CUDA"):
            analyze(path, HZ, backend="cuda")
    with patch("pi_analyzer.solver.Cuda") as cuda:
        gpu = cuda.return_value.__enter__.return_value
        gpu.solve_reduced.side_effect = gpu.solve.side_effect = CudaError("residual")
        retry = analyze(path, HZ)
        np.testing.assert_allclose(retry.s, result.s)
        assert any("residual" in warning for warning in retry.warnings)
    with pytest.raises(InterruptedError):
        analyze(path, HZ, cancelled=lambda: True)


@pytest.mark.parametrize("freq", [[1, 1], [0, 1], [1, np.nan], [2, 1], [1], [1, np.inf]])
def test_bad_sweeps(tmp_path, freq):
    with pytest.raises(ValueError, match="주파수"):
        analyze(board(tmp_path), freq)


def test_touchstone_order_and_safe_replace(tmp_path):
    r = analyze(board(tmp_path), [1, 2], backend="cpu")
    for n in (1, 2, 3, 5):
        matrix = np.arange(2 * n * n).reshape(2, n, n) * (1 + 2j)
        fake = replace(r, names=tuple(f"P{i}" for i in range(n)), s=matrix)
        path = tmp_path / f"output.s{n}p"
        write_touchstone(path, fake)
        lines = path.read_text().splitlines()
        assert f"# Hz S RI R {r.z0:g}" in lines
        data = [np.fromstring(line, sep=" ") for line in lines if line[0] not in "!#"]
        assert max(map(len, data)) <= 9
        raw = np.concatenate(data).reshape(2, -1)
        np.testing.assert_array_equal(raw[:, 0], r.frequencies)
        values = (raw[:, 1::2] + 1j * raw[:, 2::2]).reshape(2, n, n)
        np.testing.assert_array_equal(values, matrix.transpose(0, 2, 1) if n == 2 else matrix)
    old = path.read_bytes()
    with patch("os.replace", side_effect=PermissionError), pytest.raises(PermissionError):
        write_touchstone(path, fake)
    assert path.read_bytes() == old and not list(tmp_path.glob(".pi-*"))
    with pytest.raises(ValueError):
        write_touchstone(path, r)


def test_annotation_mismatch(tmp_path):
    with pytest.raises(ValueError, match="NET"):
        analyze(board(tmp_path, BOARD.replace("Node1::P X", "Node1::V X")), HZ)


def test_plated_via_taps_an_intermediate_plane(tmp_path):
    text = """
.Package $Board
.Shape Power
Box1::P+ 0mm 0mm 10mm 10mm
.EndShape
.Shape Return
Box2::G+ 0mm 0mm 10mm 10mm
.EndShape
Signal$A Thickness = 35u
Medium$AB Thickness = 0.1mm
Signal$B Thickness = 18u Shape = Power
Medium$BC Thickness = 0.1mm
Signal$C Thickness = 18u Shape = Return
Medium$CD Thickness = 0.1mm
Signal$D Thickness = 35u
.PadStackDef TH 75u 50u
.PadDef Signal$B
Regular Circle 0.15mm
.EndPadDef
.EndPadStackDef
Node1::P X = 5mm Y = 5mm Layer = Signal$A
Node2::P X = 5mm Y = 5mm Layer = Signal$D
Node3::G X = 4mm Y = 5mm Layer = Signal$C
Via1::P UpperNode = Node1 LowerNode = Node2 PadStack = TH
.Port
P1 PositiveTerminal Node1 NegativeTerminal Node3
.EndPort
.EndPackage
"""
    path = board(tmp_path, text)
    circuit = read_circuits(path)
    jobs, _ = plan(read_layout(path, circuit, lambda *_: None), circuit)
    assert extract(jobs[0]).cells > 100
    cap = 8.8541878128e-12 * 4 * 0.01**2 / 0.0001
    z = analyze(path, HZ, backend="cpu").z[0, 0, 0]
    assert -1 / (2 * np.pi * HZ[0] * z.imag) == pytest.approx(cap, rel=0.02)


def test_trapezoid_and_terminal_net_fallback(tmp_path):
    text = BOARD.replace(
        ".Port",
        """
.TrapezoidalTraceAngle Layer = Signal$A Angle = 45deg
Node3::P X = 10mm Y = 0mm Layer = Signal$A
Trace1 StartingNode = Node1::P EndingNode = Node3::P Width = 0.25mm
.Port""",
    ).replace(".EndPort", "P2 PositiveTerminal Node3 NegativeTerminal Node2\n.EndPort")
    z = analyze(board(tmp_path, text), HZ, backend="cpu").z
    expected = 0.01 / ((250e-6 - 35e-6) * 35e-6 * 5.8e7)
    assert (z[0, 1, 1] - z[0, 0, 0]).real == pytest.approx(expected, rel=1e-6)
    with pytest.raises(ValueError, match="배선 폭"):
        analyze(board(tmp_path, text.replace("0.25mm", "0.05mm")), HZ)


def test_floating_capacitor_warning(tmp_path):
    text = demo_path().read_text().replace("1 $Board.Node10!!1::VCORE", "1 $Board.Node19::VCORE")
    text = text.replace(".EndPackage", "Node19::VCORE X = 48mm Y = 5mm Layer = Signal$Top\n.EndPackage")
    result = analyze(board(tmp_path, text), HZ, backend="cpu")
    assert any("경로가 없는 소자 1개" in message for message in result.warnings)
