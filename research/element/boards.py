"""Board texts of track "element" (no pi_analyzer import, so the repository and the private copy can both read them)."""
import sys

sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/fix-mesh-verify")
from vb import board  # noqa: E402  (synthetic three-layer board builder of the earlier verification)


def cavity(a_mm, b_mm, ports, gap_mm=0.1, tand=0.02, sigma=5.8e7, t_um=18, er=4):
    """Two-layer board with the ports directly between the plane nodes (the form of tests/test_mesh.py)."""
    lines = [".Package $Board", ".Shape Supply", f"Box1::P+ 0mm 0mm {a_mm}mm {b_mm}mm", ".EndShape", ".Shape Return",
             f"Box2::G+ 0mm 0mm {a_mm}mm {b_mm}mm", ".EndShape",
             f"Signal$A Thickness = {t_um}u Conductivity = {sigma:g} Shape = Supply",
             f"Medium$Gap Thickness = {gap_mm}mm Permittivity = {er} LossTangent = {tand}",
             f"Signal$B Thickness = {t_um}u Conductivity = {sigma:g} Shape = Return"]
    port = [".Port"]
    for i, (x, y) in enumerate(ports):
        lines += [f"Node{2 * i + 1}::P X = {x}mm Y = {y}mm Layer = Signal$A", f"Node{2 * i + 2}::G X = {x}mm Y = {y}mm Layer = Signal$B"]
        port.append(f"P{i + 1} PositiveTerminal Node{2 * i + 1} NegativeTerminal Node{2 * i + 2}")
    return "\n".join(lines + port + [".EndPort", ".EndPackage", ""])


CAVITY_PORTS = [(13, 9), (41, 27), (52.5, 11.5)]


def ell(loss=0.02):
    """L-shaped power plane 28 x 18 mm with a corner cut away and a slot, over a full return plane, three via ports, no parts."""
    power = "Box1::V+ 1mm 1mm 28mm 18mm\nBox2::V- 18mm 11mm 11mm 8mm\nBox3::V- 9mm 1mm 0.4mm 9mm"
    return board(power, 30, 20, [(4, 4), (24, 5), (6, 15.5), (15, 9)], [], loss=loss)


def ell_caps(loss=0.02):
    """The same plane with four capacitors of 100 nF."""
    power = "Box1::V+ 1mm 1mm 28mm 18mm\nBox2::V- 18mm 11mm 11mm 8mm\nBox3::V- 9mm 1mm 0.4mm 9mm"
    return board(power, 30, 20, [(4, 4), (24, 5), (6, 15.5), (15, 9)], [(12, 4), (26, 8), (3, 12), (14, 16)], loss=loss)
