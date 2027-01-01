"""Boards (a)-(g): one definition, written as an SPD file for the program and as a mlplane.Board.

A case is a stack of copper layers from the top, each with one net and one sheet (boxes added and
boxes cut, mm), separated by the same dielectric, and vertical ports (name, x, y, + layer, - layer).
`views` are what is compared: the ports kept, after closing ports on loads or joining port pairs
through a via impedance (mlplane.connect), and named groups of matrix entries.
"""
import os
import numpy as np
import shapely

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T, SIGMA, D, ER, TAND, RADIUS = 18e-6, 5.8e7, 1e-4, 4.0, 0.02, 40e-6
F = np.logspace(5, np.log10(3e9), 181)
SHORT, VIA = 1e-3, 1e-4  # ohm: the closing load and a via joining two sheets
FULL = (0, 0, 80, 50)


def pairs(ports):
    return [(i, j) for i in ports for j in ports if i < j]


def diag(ports):
    return [(i, i) for i in ports]


STITCH = [(20, 40), (50, 10), (70, 25), (10, 30), (45, 45), (25, 8)]
CASES = {
    "a": dict(
        title="power sheet over GND sheet, same outline",
        layers=[("P", [FULL], []), ("G", [FULL], [])],
        ports=[("P1", 8, 12, 0, 1), ("P2", 60, 38, 0, 1), ("P3", 30, 20, 0, 1)],
        views={
            "bare": dict(keep=[0, 1, 2], groups={"self": diag(range(3)), "transfer": pairs(range(3))}),
            "P3 closed on 1 mohm": dict(keep=[0, 1], loads=[(2, SHORT)], groups={"self": diag(range(2)), "transfer": [(0, 1)]}),
        },
    ),
    "b": dict(
        title="power sheet 40 x 30 mm covering part of the 80 x 50 mm GND sheet",
        layers=[("P", [(10, 10, 40, 30)], []), ("G", [FULL], [])],
        ports=[("P1", 16, 18, 0, 1), ("P2", 44, 34, 0, 1), ("P3", 30, 22, 0, 1)],
        views={
            "bare": dict(keep=[0, 1, 2], groups={"self": diag(range(3)), "transfer": pairs(range(3))}),
            "P3 closed on 1 mohm": dict(keep=[0, 1], loads=[(2, SHORT)], groups={"self": diag(range(2)), "transfer": [(0, 1)]}),
        },
    ),
    "c": dict(
        title="power sheet 80 x 50 mm, GND sheet under its left half only",
        layers=[("P", [FULL], []), ("G", [(0, 0, 40, 50)], [])],
        ports=[("P1", 8, 12, 0, 1), ("P2", 30, 38, 0, 1), ("P3", 20, 20, 0, 1)],
        views={
            "bare": dict(keep=[0, 1, 2], groups={"self": diag(range(3)), "transfer": pairs(range(3))}),
            "P3 closed on 1 mohm": dict(keep=[0, 1], loads=[(2, SHORT)], groups={"self": diag(range(2)), "transfer": [(0, 1)]}),
        },
    ),
    "d": dict(
        title="power sheet between two GND sheets (ports P1-P3 to the lower, P4 to the upper GND)",
        layers=[("G", [FULL], []), ("P", [FULL], []), ("G", [FULL], [])],
        ports=[("P1", 8, 12, 1, 2), ("P2", 60, 38, 1, 2), ("P3", 30, 20, 1, 2), ("P4", 40, 30, 1, 0)]
        + [(f"S{k}{side}", x, y, 1, layer) for k, (x, y) in enumerate(STITCH) for side, layer in (("U", 0), ("L", 2))],
        views={
            "GND sheets not joined": dict(
                keep=[0, 1, 2, 3],
                groups={"self lower": diag(range(3)), "self upper": [(3, 3)], "transfer lower": pairs(range(3)), "transfer lower-upper": [(0, 3), (1, 3), (2, 3)]},
            ),
            "6 stitching vias": dict(
                keep=[0, 1, 2, 3],
                links=[(4 + 2 * k, 5 + 2 * k, VIA) for k in range(6)],
                groups={"self lower": diag(range(3)), "self upper": [(3, 3)], "transfer lower": pairs(range(3)), "transfer lower-upper": [(0, 3), (1, 3), (2, 3)]},
            ),
            "6 stitching vias, P3 closed on 1 mohm": dict(
                keep=[0, 1, 3],
                links=[(4 + 2 * k, 5 + 2 * k, VIA) for k in range(6)],
                loads=[(2, SHORT)],
                groups={"self lower": diag(range(2)), "self upper": [(2, 2)], "transfer": pairs(range(3))},
            ),
        },
    ),
    "e": dict(
        title="two power sheets of different nets (P on top, Q below it) over GND",
        layers=[("P", [FULL], []), ("Q", [FULL], []), ("G", [FULL], [])],
        ports=[("P1", 8, 12, 1, 2), ("P2", 60, 38, 1, 2), ("P3", 30, 20, 1, 2), ("P4", 40, 30, 0, 2), ("P5", 20, 40, 0, 2), ("P6", 66, 14, 0, 2)],
        views={
            "bare": dict(
                keep=range(6),
                groups={"self Q-GND": diag(range(3)), "self P-GND": diag(range(3, 6)), "transfer Q-Q": pairs(range(3)),
                        "transfer P-P": pairs(range(3, 6)), "transfer P-Q": [(i, j) for i in range(3) for j in range(3, 6)]},
            ),
            "P3 and P6 closed on 1 mohm": dict(
                keep=[0, 1, 3, 4],
                loads=[(2, SHORT), (5, SHORT)],
                groups={"self Q-GND": diag(range(2)), "self P-GND": diag(range(2, 4)), "transfer Q-Q": [(0, 1)], "transfer P-P": [(2, 3)],
                        "transfer P-Q": [(0, 2), (0, 3), (1, 2), (1, 3)]},
            ),
        },
    ),
    "f": dict(
        title="GND sheet with a 4 x 30 mm slot under the power sheet",
        layers=[("P", [FULL], []), ("G", [FULL], [(38, 10, 4, 30)])],
        ports=[("P1", 8, 12, 0, 1), ("P2", 60, 38, 0, 1), ("P3", 30, 20, 0, 1), ("P4", 50, 25, 0, 1)],
        views={
            "bare": dict(keep=range(4), groups={"self": diag(range(4)), "transfer same side": [(0, 2), (1, 3)], "transfer across slot": [(0, 1), (0, 3), (1, 2), (2, 3)]}),
            "P3 closed on 1 mohm": dict(keep=[0, 1, 3], loads=[(2, SHORT)], groups={"self same side": [(0, 0)], "self across slot": [(1, 1), (2, 2)], "transfer": pairs(range(3))}),
        },
    ),
    "g": dict(
        title="one rail on two sheets (P above, Q below the GND sheet), joined by two vias",
        layers=[("P", [FULL], []), ("G", [FULL], []), ("Q", [FULL], [])],
        ports=[("P1", 8, 12, 0, 1), ("P2", 60, 38, 2, 1), ("P3", 30, 20, 0, 1), ("P4", 20, 40, 2, 1),
               ("V1U", 40, 25, 0, 1), ("V1L", 40, 25, 2, 1), ("V2U", 70, 10, 0, 1), ("V2L", 70, 10, 2, 1)],
        views={
            "sheets not joined": dict(keep=range(4), groups={"self": diag(range(4)), "transfer same sheet": [(0, 2), (1, 3)], "transfer other sheet": [(0, 1), (0, 3), (1, 2), (2, 3)]}),
            "2 vias": dict(keep=range(4), links=[(4, 5, VIA), (6, 7, VIA)],
                           groups={"self": diag(range(4)), "transfer same sheet": [(0, 2), (1, 3)], "transfer other sheet": [(0, 1), (0, 3), (1, 2), (2, 3)]}),
            "2 vias, P3 closed on 1 mohm": dict(keep=[0, 1, 3], links=[(4, 5, VIA), (6, 7, VIA)], loads=[(2, SHORT)],
                                                groups={"self upper sheet": [(0, 0)], "self lower sheet": [(1, 1), (2, 2)], "transfer other sheet": [(0, 1), (0, 2)]}),
        },
    ),
}


def write_spd(name):
    """The case as an SPD file: nodes straight on the sheets, no vias, no parts."""
    c = CASES[name]
    out, nodes, ports = [".Package $Board"], [], []
    for k, (net, add, cut) in enumerate(c["layers"]):
        out.append(f".Shape S{k}")
        out += [f"Box{k}a{n}::{net}+ {x}mm {y}mm {w}mm {h}mm" for n, (x, y, w, h) in enumerate(add)]
        out += [f"Box{k}c{n}::{net}- {x}mm {y}mm {w}mm {h}mm" for n, (x, y, w, h) in enumerate(cut)]
        out.append(".EndShape")
    for k in range(len(c["layers"])):
        if k:
            out.append(f"Medium$D{k} Thickness = {D * 1e3}mm Permittivity = {ER} LossTangent = {TAND}")
        out.append(f"Signal$L{k} Thickness = {T * 1e6}u Conductivity = {SIGMA} Shape = S{k}")
    for n, (port, x, y, plus, minus) in enumerate(c["ports"]):
        for tag, layer in (("a", plus), ("b", minus)):
            if (x, y, layer) not in nodes:
                nodes.append((x, y, layer))
                out.append(f"Node{len(nodes)}::{c['layers'][layer][0]} X = {x}mm Y = {y}mm Layer = Signal$L{layer}")
        ports.append(f"{port} PositiveTerminal Node{nodes.index((x, y, plus)) + 1} NegativeTerminal Node{nodes.index((x, y, minus)) + 1}")
    out += [".Port", *ports, ".EndPort", ".EndPackage", ""]
    path = os.path.join(ROOT, "boards", f"{name}.spd")
    with open(path, "w") as handle:
        handle.write("\n".join(out))
    return path


def board(name):
    """The case as a mlplane.Board."""
    from mlplane import Board

    c, b, sheets = CASES[name], Board(), []
    for k, (net, add, cut) in enumerate(c["layers"]):
        if k:
            b.dielectric(D, ER, TAND)
        b.copper(f"L{k}", T, SIGMA)
        shape = shapely.unary_union([shapely.box(x, y, x + w, y + h) for x, y, w, h in add])
        for x, y, w, h in cut:
            shape = shape.difference(shapely.box(x, y, x + w, y + h))
        sheets.append(b.sheet(f"L{k}", shapely.affinity.scale(shape, 1e-3, 1e-3, origin=(0, 0))))
    for port, x, y, plus, minus in c["ports"]:
        b.port(port, x * 1e-3, y * 1e-3, RADIUS, sheets[plus], sheets[minus])
    return b
