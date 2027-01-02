"""SPD text of the minimal boards of track "multilayer". Ports sit directly between plane nodes.

Every board is described by a dict that both the SPD writer and the exact reference (exact25d.py) read,
so the two never disagree on geometry:
  layers : list of (name, thickness_m) from top to bottom, metal layers only
  gaps   : dielectric thickness between consecutive metal layers [m]
  sheets : list of (net, layer index, [boxes +], [boxes -]) with boxes (x0, y0, x1, y1) in m
  ports  : list of (x, y, layer index of +, layer index of -)
  ties   : list of (x, y, layer a, layer b, radius) ideal GND vias between two sheets of net G
"""
from __future__ import annotations

ER, TAND, SIGMA = 4.0, 0.02, 5.8e7


def mm(v):
    return f"{v * 1e3:.6f}mm"


def spd(b):
    """SPD text of a board dict."""
    shapes = {}
    for net, layer, plus, minus in b["sheets"]:
        rows = shapes.setdefault(layer, [])
        for k, (x0, y0, x1, y1) in enumerate(plus):
            rows.append(f"Box{layer}p{len(rows)}::{net}+ {mm(x0)} {mm(y0)} {mm(x1 - x0)} {mm(y1 - y0)}")
        for k, (x0, y0, x1, y1) in enumerate(minus):
            rows.append(f"Box{layer}m{len(rows)}::{net}- {mm(x0)} {mm(y0)} {mm(x1 - x0)} {mm(y1 - y0)}")
    out = [".Package $Board"]
    for layer, rows in shapes.items():
        out += [f".Shape S{layer}", *rows, ".EndShape"]
    sigma = b.get("sigma", SIGMA)
    for i, (name, t) in enumerate(b["layers"]):
        shape = f" Shape = S{i}" if i in shapes else ""
        out.append(f"Signal${name} Thickness = {t * 1e6:g}u Conductivity = {sigma:g}{shape}")
        if i < len(b["gaps"]):
            out.append(
                f"Medium$D{i} Thickness = {mm(b['gaps'][i])} Permittivity = {b.get('er', ER):g} "
                f"LossTangent = {b.get('tand', TAND):g}"
            )
    radius = b.get("via_radius", 100e-6)
    out += [f".PadStackDef V {radius * 1e6:g}u 0u", ".EndPadStackDef"]
    net_of = {layer: net for net, layer, _, _ in b["sheets"]}
    n, port = 0, [".Port"]
    for i, (x, y, la, lb) in enumerate(b["ports"]):
        a, c = f"Node{n + 1}", f"Node{n + 2}"
        n += 2
        out.append(f"{a}::{net_of[la]} X = {mm(x)} Y = {mm(y)} Layer = Signal${b['layers'][la][0]}")
        out.append(f"{c}::{net_of[lb]} X = {mm(x)} Y = {mm(y)} Layer = Signal${b['layers'][lb][0]}")
        port.append(f"P{i + 1} PositiveTerminal {a} NegativeTerminal {c}")
    for x, y, la, lb, _r in b.get("ties", ()):
        a, c = f"Node{n + 1}", f"Node{n + 2}"
        n += 2
        out.append(f"{a}::{net_of[la]} X = {mm(x)} Y = {mm(y)} Layer = Signal${b['layers'][la][0]}")
        out.append(f"{c}::{net_of[lb]} X = {mm(x)} Y = {mm(y)} Layer = Signal${b['layers'][lb][0]}")
        out.append(f"Via{n}::{net_of[la]} UpperNode = {a} LowerNode = {c} PadStack = V")
    return "\n".join(out + port + [".EndPort", ".EndPackage", ""])


W, H = 40e-3, 30e-3
T = 18e-6
PORTS2 = [(8e-3, 9e-3), (29e-3, 21e-3)]


def case_i(gap=0.1e-3, **kw):
    """(i) one power sheet over one GND sheet, same outline."""
    return dict(
        layers=[("P", T), ("G", T)],
        gaps=[gap],
        sheets=[("P", 0, [(0, 0, W, H)], []), ("G", 1, [(0, 0, W, H)], [])],
        ports=[(x, y, 0, 1) for x, y in PORTS2],
        **kw,
    )


def case_ii(d1=0.1e-3, d2=0.1e-3, ties=(), **kw):
    """(ii) a power sheet between two GND sheets. `ties` are GND vias (x, y) between G1 and G2."""
    return dict(
        layers=[("G1", T), ("P", T), ("G2", T)],
        gaps=[d1, d2],
        sheets=[
            ("G", 0, [(0, 0, W, H)], []),
            ("P", 1, [(0, 0, W, H)], []),
            ("G", 2, [(0, 0, W, H)], []),
        ],
        ports=[(x, y, 1, 2) for x, y in PORTS2],
        ties=[(x, y, 0, 2, 100e-6) for x, y in ties],
        **kw,
    )


def case_iii(cover=0.5, gap=0.1e-3, **kw):
    """(iii) a power sheet whose GND covers only the part x < cover * W."""
    return dict(
        layers=[("P", T), ("G", T)],
        gaps=[gap],
        sheets=[("P", 0, [(0, 0, W, H)], []), ("G", 1, [(0, 0, cover * W, H)], [])],
        ports=[(8e-3, 9e-3, 0, 1), (14e-3, 21e-3, 0, 1)],
        **kw,
    )


def case_v(gap=0.1e-3, **kw):
    """(v) two GND sheets facing each other below a power sheet; the port is between P and G1."""
    return dict(
        layers=[("P", T), ("G1", T), ("G2", T)],
        gaps=[gap, gap],
        sheets=[
            ("P", 0, [(0, 0, W, H)], []),
            ("G", 1, [(0, 0, W, H)], []),
            ("G", 2, [(0, 0, W, H)], []),
        ],
        ports=[(x, y, 0, 1) for x, y in PORTS2],
        **kw,
    )


STITCH = [(x * 1e-3, y * 1e-3) for x in (5, 15, 25, 35) for y in (5, 15, 25)]
