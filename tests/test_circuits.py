"""Small, synthetic text layouts only. No external model or solver dependency."""

import numpy as np
import pytest

from pi_analyzer.circuits import Part, Port, read_circuits
from pi_analyzer.spice import parse_model

PORT = """.Port
Port1 Auto GenFromCktInstance="U1" GenFromCktModel="IC"
+ PositiveTerminal $Package.Node1!!a::V1
+                  $Package.Node2!!b::V1
+ NegativeTerminal board.Node3!!c::GND
.EndPort
"""
PART = """.PartialCkt link ExtNode = a
+ b
R1 a b R = 3mOhm
.EndPartialCkt
.Connect R1 link Checked = 1
+ Usage = 0x08
B $Package.Node5::V2
A $Package.Node4::V1
.EndC
"""


def _read(tmp_path, text, encoding="utf-8"):
    path = tmp_path / "회로.spd"
    data = text.replace("\n", "\r\n").encode(encoding)
    path.write_bytes(data)
    result = read_circuits(path)
    assert path.read_bytes() == data
    return result


def test_active_ports_and_parts_preserve_file_order_and_polarity(tmp_path):
    extra = """.Port
Port2 PositiveTerminal Node6::AUX NegativeTerminal Node3!!c::GND
Port5 PositiveTerminal Node5::V2 NegativeTerminal Node3!!c::GND
.EndPort
.Connect R2 link Usage=0b111000
1 Node4
2 Node5
.EndC
.Connect R3 link Absent=1
.EndC
.Connect R4 link
A Node4::V1
B Node6::AUX
.EndC
.NetList
 AUX::Unselected||PowerNets
.EndNetList
"""
    circuit = _read(tmp_path, PORT + PART + extra, "utf-8-sig")
    assert circuit.ports == (
        Port("Port1", ("Node1!!a", "Node2!!b"), ("Node3!!c",)),
        Port("Port5", ("Node5",), ("Node3!!c",)),
    )
    assert circuit.parts == (Part("R1", "Node4", "Node5", "link"),)
    assert circuit.terminal_nets["Node4"] == "V1"
    assert circuit.inactive_nets == {"AUX"}
    np.testing.assert_allclose(circuit.models["link"].impedance([1e3, 1e8]), 0.003)
    warnings = "\n".join(circuit.warnings)
    assert "비활성 부품 제외 · 2개" in warnings
    assert "포트 제외 · 1개" in warnings and "넷의 부품 제외 · 1개" in warnings


def test_pi_band_and_port_impedance_precede_other_solver_settings(tmp_path):
    text = (
        """
 .PowerSI
 .ReferenceImpedance = 50
 .ReferenceImpedance2=1
 .FrequencySweep 0MHz 2GHz 0 Adaptive
"""
        + PORT.replace("Port1", "전원")
        + """
 .3DEMInd
 .FrequencySweep 1kHz 1GHz 10 Log
 .End3DEMInd
 .EndPowerSI
 .OptimizePI
 .FrequencySweep 100Hz 10GHz 10 Log
 .EndOptimizePI"""
    )
    circuit = _read(tmp_path, text, "cp949")
    assert circuit.ports[0].name == "전원"
    assert (circuit.start_hz, circuit.stop_hz, circuit.points, circuit.z0) == (1e3, 2e9, 201, 1)
    assert circuit.logarithmic and any("DC" in s for s in circuit.warnings)


@pytest.mark.parametrize(
    ("sweep", "n", "log"),
    [
        ("1kHz 1MHz 20 Log", 61, True),
        ("1kHz 1MHz\n+ 1kHz Linear", 1000, False),
        ("1e3 1e6 40 Adaptive", 40, True),
    ],
)
def test_sweep(tmp_path, sweep, n, log):
    circuit = _read(tmp_path, f"\n.FrequencySweep {sweep}\n.ReferenceImpedance = 75\n" + PORT)
    assert (circuit.start_hz, circuit.stop_hz, circuit.points, circuit.logarithmic) == (1e3, 1e6, n, log)
    assert circuit.z0 == 75


@pytest.mark.parametrize(
    "text",
    [
        "",
        ".Port\n.EndPort",
        PORT + PORT,
        PORT.replace("NegativeTerminal", ""),
        PORT.replace("Node3!!c", "Node1!!a"),
        PORT.replace(".EndPort", ""),
        PORT + PART + PART,
        PORT + PART.replace("B $Package", "D $Package"),
        PORT + PART.replace("0x08", "0b10000"),
        PORT + ".FrequencySweep 1GHz 1MHz 5 Log\n",
        PORT + ".ReferenceImpedance = inf\n",
    ],
)
def test_invalid_inputs_stop(tmp_path, text):
    with pytest.raises(ValueError):
        _read(tmp_path, text)


def test_unsupported_element_cannot_be_removed_from_an_active_model(tmp_path):
    text = PART.replace(".EndPartialCkt", "D1 a b unsupported\n.EndPartialCkt")
    with pytest.raises(ValueError, match="D1"):
        _read(tmp_path, PORT + text)
    assert not _read(tmp_path, PORT + text.replace("0x08", "070")).parts


def test_conflicting_pin_annotation_detected_even_on_unselected_net(tmp_path):
    text = PORT + PART.replace("Node4::V1", "Node1!!a::AUX") + ".NetList\nAUX::Unselected\n.EndNetList"
    with pytest.raises(ValueError, match="Node1!!a"):
        _read(tmp_path, text)


def test_missing_and_empty_definitions_are_reported(tmp_path):
    circuit = _read(
        tmp_path,
        PORT
        + """
.PartialCkt Empty ExtNode=1 2
* mechanical pins only
.EndPartialCkt
.Connect J1 Empty
.EndC
.Connect J2 Other
.EndC
""",
    )
    assert not circuit.parts
    assert any("회로 소자" in s for s in circuit.warnings)
    assert any("정의가 없는" in s for s in circuit.warnings)


def test_passive_network_over_multiple_batches():
    lines = [
        "r1 P x 2M ; milli",
        "l1 x y 800pH",
        "c1 y N 0.47µF",
        "r2 Y n 2MEG",
        "C2 p n 10nF",
    ]
    model = parse_model("TYPE=hspice ExtNode = P N", lines)
    hz = np.geomspace(1, 1e10, 321)
    jw = 2j * np.pi * hz
    series = 0.002 + jw * 800e-12 + 1 / (jw * 0.47e-6 + 1 / 2e6)
    expected = 1 / (1 / series + jw * 10e-9)
    np.testing.assert_allclose(model.impedance(hz), expected, rtol=1e-11)
    for invalid in ([], [0, 1], [np.nan], [np.inf], [[1]]):
        with pytest.raises(ValueError):
            model.impedance(invalid)


@pytest.mark.parametrize(
    "line",
    [
        "R2 3 4 1",
        "C2 1 2 -1p",
        "C2 1 2 5ohm",
        "R1 1 2 1",
        ".include external.ckt",
        "R2 1 2 30 scale=0.1",
    ],
)
def test_reject_invalid_or_unresolved_elements(line):
    with pytest.raises(ValueError):
        parse_model("ExtNode = 1 2", ["r1 1 2 5", line])
