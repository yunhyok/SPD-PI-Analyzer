"""SPD text of a board dict: boards.py of research/multilayer, extended for the boards of cases2.py.

Added to boards.spd: a permittivity and a loss tangent per gap, several nets on one layer (the net of a node is
that of the copper under it), and two-terminal parts. Everything else, and the text of the old boards, is the same.
"""
from __future__ import annotations

import sys as _s, os as _o; _s.path += [_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../..", k) for k in ("multilayer", "ref25d")]  # cases, boards, exact25d, mlplane
from boards import ER, SIGMA, TAND, mm


def per_gap(b, key, default):
    """One value per gap from a number or a list."""
    v = b.get(key, default)
    return list(v) if isinstance(v, (list, tuple)) else [v] * len(b["gaps"])


def sheet_at(b, x, y, layer):
    """Index of the sheet of a layer with copper at (x, y)."""

    def inside(boxes):
        return any(x0 < x < x1 and y0 < y < y1 for x0, y0, x1, y1 in boxes)

    found = [k for k, (_, at, plus, minus) in enumerate(b["sheets"]) if at == layer and inside(plus) and not inside(minus)]
    assert len(found) == 1, f"{len(found)} sheets of layer {layer} at ({x}, {y})"
    return found[0]


def spd(b):
    """SPD text of a board dict."""
    shapes = {}
    for net, layer, plus, minus in b["sheets"]:
        rows = shapes.setdefault(layer, [])
        for sign, tag, boxes in (("+", "p", plus), ("-", "m", minus)):
            for x0, y0, x1, y1 in boxes:
                rows.append(f"Box{layer}{tag}{len(rows)}::{net}{sign} {mm(x0)} {mm(y0)} {mm(x1 - x0)} {mm(y1 - y0)}")
    out = [".Package $Board"]
    for layer, rows in shapes.items():
        out += [f".Shape S{layer}", *rows, ".EndShape"]
    sigma = b.get("sigma", SIGMA)
    er, tand = per_gap(b, "er", ER), per_gap(b, "tand", TAND)
    for i, (name, t) in enumerate(b["layers"]):
        shape = f" Shape = S{i}" if i in shapes else ""
        out.append(f"Signal${name} Thickness = {t * 1e6:g}u Conductivity = {sigma:g}{shape}")
        if i < len(b["gaps"]):
            out.append(f"Medium$D{i} Thickness = {mm(b['gaps'][i])} Permittivity = {er[i]:g} LossTangent = {tand[i]:g}")
    radius = b.get("via_radius", 100e-6)
    out += [f".PadStackDef V {radius * 1e6:g}u 0u", ".EndPadStackDef"]
    nodes = 0

    def pair(x, y, la, lb):
        """A node on each of two layers at one place: their names and the net of the first."""
        nonlocal nodes
        names = []
        for layer in (la, lb):
            nodes += 1
            net = b["sheets"][sheet_at(b, x, y, layer)][0]
            out.append(f"Node{nodes}::{net} X = {mm(x)} Y = {mm(y)} Layer = Signal${b['layers'][layer][0]}")
            names.append((f"Node{nodes}", net))
        return names

    port = [".Port"]
    for i, (x, y, la, lb) in enumerate(b["ports"]):
        (a, _), (c, _) = pair(x, y, la, lb)
        port.append(f"P{i + 1} PositiveTerminal {a} NegativeTerminal {c}")
    for x, y, la, lb, _r in b.get("ties", ()):
        (a, net), (c, other) = pair(x, y, la, lb)
        assert net == other, f"a tie joins nets {net} and {other}"
        out.append(f"Via{nodes}::{net} UpperNode = {a} LowerNode = {c} PadStack = V")
    parts, models = [], {}
    for i, (x, y, la, lb, rlc) in enumerate(b.get("parts", ())):
        (a, net), (c, other) = pair(x, y, la, lb)
        name = models.setdefault(rlc, f"M{len(models)}")
        parts += [f".Connect C{i + 1} {name}", f"1 {a}::{net}", f"2 {c}::{other}", ".EndC"]
    library = []
    for (c, r, ell), name in models.items():
        library += [f".PartialCkt {name} ExtNode = 1 2", f"C1 1 n1 {c:g}", f"L1 n1 n2 {ell:g}", f"R1 n2 2 {r:g}", ".EndPartialCkt"]
    return "\n".join(out + library + parts + port + [".EndPort", ".EndPackage", ""])


if __name__ == "__main__":
    # The old boards must come out unchanged, letter by letter.
    import boards
    import cases

    for name, make in cases.TODO.items():
        assert spd(make()) == boards.spd(make()), name
    print("the SPD text of", len(cases.TODO), "old boards is that of boards.py")
