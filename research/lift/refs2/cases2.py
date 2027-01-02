"""Sixteen more boards, in the format of cases.TODO: what real stacks have and the first boards do not.

New keys of a board, read by boards2.py, exact2.py and run_mlplane.py:
  er, tand : a number, or a list with one value per gap (top to bottom)
  parts    : [(x, y, layer of pin 1, layer of pin 2, (C farad, R ohm, L henry))] series RLC at one place
Layers may carry several nets (sheets that do not overlap). `ties` may join two sheets of any net.
"""
from __future__ import annotations

from itertools import pairwise

import sys as _s, os as _o; _s.path += [_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../..", k) for k in ("multilayer", "ref25d")]  # cases, boards, exact25d, mlplane
from cases import FULL, H, HH, ISLAND, LAND, P1, P2, STITCH12, T, W, partial3, sandwich

P3 = (70 * H, 104 * H)  # second port of cases.partial, over the left half
# Power vias, 15 pitches (3 mm) or more from every port and GND tie.
POWER4 = [(i * H, j * H) for i, j in ((50, 100), (100, 30), (100, 120), (150, 50))]
POWER12 = [(i * H, j * H) for i in (50, 100, 150) for j in (12, 60, 90, 138)]
CAPS = [(i * H, j * H) for i, j in ((50, 60), (60, 100), (100, 50), (100, 100), (150, 60), (160, 130))]
CAP = (100e-9, 15e-3, 0.4e-9)  # C, ESR, ESL
LEFT, RIGHT = (0, 0, 97 * H, HH), (102 * H, 0, W, HH)  # 5 pitches = 1.01 mm apart
SLOT = (85 * H, 25 * H, 105 * H, 125 * H)  # 20 x 100 pitches = 4.03 x 20.15 mm
RAIL = (50 * H, 38 * H, 150 * H, 112 * H)  # 100 x 74 pitches = 20.15 x 14.91 mm


def stack(names, gaps, ports, ties, **kw):
    """Full sheets on every layer. names: "G1 PA G2 .." (net = first letter); ties: [(places, layers)]."""
    names = names.split()
    return dict(
        layers=[(n, T) for n in names],
        gaps=[g * 1e-3 for g in gaps],
        sheets=[(n[0], k, [FULL], []) for k, n in enumerate(names)],
        ports=[(*at, a, b) for at, a, b in ports],
        ties=[(x, y, a, b, LAND) for places, layers in ties for x, y in places for a, b in pairwise(layers)],
        via_radius=LAND,
        **kw,
    )


def recut(board, **sheets):
    """Other copper on some layers: layer name = [(net, [boxes +], [boxes -]), ..]."""
    names = [n for n, _ in board["layers"]]
    keep = [s for s in board["sheets"] if names[s[1]] not in sheets]
    new = [(net, names.index(n), plus, minus) for n, rows in sheets.items() for net, plus, minus in rows]
    return dict(board, sheets=sorted(keep + new, key=lambda s: s[1]))


def rail2(gaps, vias):
    return stack("G1 PA G2 PB G3", gaps, [(P1, 1, 0), (P2, 3, 4)], [(STITCH12, (0, 2, 4)), (vias, (1, 3))])


def near(port):
    return dict(sandwich(0.1e-3, 1.1e-3, ties=STITCH12), ports=[(*at, 1, port) for at in (P1, P2)])


TODO2 = {
    "nearg": lambda: near(0),
    "nearg2": lambda: near(2),
    "rail2": lambda: rail2((0.1, 0.1, 0.1, 0.1), POWER4),
    "rail2x": lambda: rail2((0.05, 0.2, 0.1, 0.3), POWER12),
    "stack": lambda: stack("G1 PA PB G2", (0.1, 0.1, 0.2), [(P1, 1, 0), (P2, 2, 3)], [(STITCH12, (0, 3)), (POWER12, (1, 2))]),
    "seven": lambda: stack(
        "G1 P G2 Q G3 R G4", (0.1, 0.1, 0.15, 0.15, 0.1, 0.1), [(P1, 1, 0), (P2, 3, 4), (P3, 5, 6)], [(STITCH12, (0, 2, 4, 6))]
    ),
    "deep": lambda: stack("G1 G2 P G3 G4", (0.1, 0.1, 0.4, 0.1), [(P1, 2, 0), (P2, 2, 0)], [(STITCH12, (0, 1, 3, 4))]),
    "core": lambda: stack("G1 P G2 G3 Q G4", (0.1, 0.1, 1.0, 0.1, 0.1), [(P1, 1, 0), (P2, 4, 5)], [(STITCH12, (0, 2, 3, 5))]),
    "slotg": lambda: recut(
        stack("P G1 G2", (0.1, 0.2), [(P1, 0, 1), (P2, 0, 1)], [(STITCH12, (1, 2))]), G1=[("G", [FULL], [SLOT])]
    ),
    "split": lambda: recut(
        stack("G1 PQ G2", (0.1, 0.2), [(P1, 1, 2), (P2, 1, 2)], [(STITCH12, (0, 2))]), PQ=[("P", [LEFT], []), ("Q", [RIGHT], [])]
    ),
    # Q over x < 100 pitches: port 1 under it, port 2 beside it. Six of the GND ties pass P and Q.
    "over": lambda: recut(
        stack("G1 P Q G2", (0.1, 0.1, 0.1), [(P1, 1, 0), (P2, 1, 0), (P3, 2, 3)], [(STITCH12, (0, 3))]),
        Q=[("Q", [(0, 0, 100 * H, HH)], [])],
    ),
    # Ports 1 and 2 to the island as in cases.partial3, port 3 to the lower GND where there is no island.
    "isle2": lambda: dict(
        partial3(d1=0.1e-3, d2=0.4e-3, ties=ISLAND), ports=[(*P1, 0, 1), (*P3, 0, 1), (*P2, 0, 2)]
    ),
    "mixed": lambda: sandwich(0.1e-3, 0.2e-3, ties=STITCH12, er=[4.0, 3.0], tand=[0.02, 0.002]),
    "thick": lambda: dict(sandwich(ties=STITCH12), layers=[("G1", 18e-6), ("P", 70e-6), ("G2", 35e-6)]),
    "wide": lambda: dict(
        recut(sandwich(0.1e-3, 0.2e-3, ties=STITCH12), P=[("P", [RAIL], [])]),
        ports=[(62 * H, 50 * H, 1, 2), (138 * H, 98 * H, 1, 2)],
    ),
    "caps": lambda: sandwich(ties=STITCH12, parts=[(x, y, 1, 2, CAP) for x, y in CAPS]),
}
