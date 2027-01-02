"""Boards with openings, slits and cut pours in the GND sheet next to a power sheet, in the format of cases2.TODO2.

Every board is the slotg of cases2.py (P over G1 over G2, 0.1 and 0.2 mm, 12 GND vias) with other copper on G1;
names ending in s have a second GND sheet above P.
"""
from __future__ import annotations
import sys
from pathlib import Path
REPO = str(Path(__file__).resolve().parents[2])
sys.path[:0] = [f"{REPO}/lift/refs2", f"{REPO}/multilayer", f"{REPO}/ref25d"]
from cases import FULL, H, HH, LAND, P1, P2, STITCH12, W
from cases2 import recut, stack

def box(i, j, w, h=None):
    return (i * H, j * H, (i + w) * H, (j + (h or w)) * H)

def board(minus, ties=STITCH12, above=False):
    if above:
        b = stack("G0 P G1 G2", (0.1, 0.1, 0.2), [(P1, 1, 2), (P2, 1, 2)], [(ties, (0, 2, 3))])
    else:
        b = stack("P G1 G2", (0.1, 0.2), [(P1, 0, 1), (P2, 0, 1)], [(ties, (1, 2))])
    return recut(b, G1=[("G", [FULL], minus)])

HOLE1 = [box(i, j, 5) for i in (47, 60, 85, 100, 110, 135, 150, 160) for j in (40, 82, 104)]
HOLE2 = [box(i, j, 10) for i in (50, 82, 104, 150) for j in (40, 82, 104)]
HOLE4 = [box(i, j, 20) for i, j in ((50, 50), (95, 40), (95, 95), (150, 50))]
HOLE7 = [box(82, 55, 35)]
CUTS = [box(x, 0, 2, 150) for x in (50, 100, 110, 150)] + [box(0, 70, 200, 2)]
MORE = STITCH12 + [(106 * H, j * H) for j in (25, 60, 90, 125)]
DENSE = MORE + [(i * H, j * H) for i in (45, 56, 94, 116, 145, 156) for j in (20, 60, 80, 130)]
TODO3 = {
    "hole0": lambda: board([]),
    "hole1": lambda: board(HOLE1),
    "hole2": lambda: board(HOLE2),
    "hole4": lambda: board(HOLE4),
    "hole7": lambda: board(HOLE7),
    "hole4s": lambda: board(HOLE4, above=True),
    "hole7s": lambda: board(HOLE7, above=True),
    "slit": lambda: board([box(90, 25, 2, 100)]),
    "slit5": lambda: board([box(90, 25, 5, 100)]),
    "slits": lambda: board([box(90, 25, 2, 100)], above=True),
    "pour": lambda: board(CUTS, MORE),
    "pourd": lambda: board(CUTS, DENSE),
    "pours": lambda: board(CUTS, MORE, above=True),
}
