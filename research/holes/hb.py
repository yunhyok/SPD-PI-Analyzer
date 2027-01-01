"""Synthetic boards of the hole track and a harness around the private copy of the package.

Stack: Top pad layer / 0.1 mm / power plane P (18 um) / gap / GND plane G (18 um). Ports and capacitors
sit on Top with one via to P and one via to G each (as vb.board of the earlier verification).
Switches of the private copy (variant/pi_analyzer/apertures.py: switch) are set through the environment.
"""

from __future__ import annotations

import os
import pathlib
import sys
import time
from contextlib import contextmanager

import numpy as np

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE / "variant"))
BOARDS = HERE / "boards"
BOARDS.mkdir(exist_ok=True)

from pi_analyzer import adapt, api  # noqa: E402

HEAD = """
.Package $Board
.Shape Power
{power}
.EndShape
.Shape Return
{ground}
.EndShape
Signal$Top Thickness = 35u Material = Cu
Medium$A Thickness = 0.1mm Material = FR4
Signal$P Thickness = {t}u Material = Cu Shape = Power
Medium$B Thickness = {gap}mm Material = FR4
Signal$G Thickness = {t}u Material = Cu Shape = Return
.PadStackDef V {land}u 0u Material = Cu
.EndPadStackDef
"""
TAIL = """
.EndPackage
.Material
.MetalModel Cu
20 5.8e7
.EndMetalModel
.DielectricModel FR4
1000 4.0 {loss}
.EndDielectricModel
.EndMaterial
.PartialCkt Cap ExtNode = 1 2
C1 1 n1 {c}
L1 n1 n2 {l}
R1 n2 2 {r}
.EndPartialCkt
"""


def board(power, w, h, ports, caps, land=100, loss=0.02, ground=None, gap=0.1, t=18, cap=("100n", "0.3n", "10m")):
    """ports / caps: (x, y, gx, gy) in mm, the power via and the return via."""
    lines = [HEAD.format(power=power, ground=ground or f"Box9::G+ 0mm 0mm {w}mm {h}mm", land=land, gap=gap, t=t)]
    n, connect, port = 0, [], [".Port"]
    for kind, items in (("P", ports), ("C", caps)):
        for i, (x, y, gx, gy) in enumerate(items):
            a, b, cc, d = (f"Node{n + k}" for k in range(1, 5))
            n += 4
            lines += [
                f"{a}::V X = {x}mm Y = {y}mm Layer = Signal$Top",
                f"{b}::V X = {x}mm Y = {y}mm Layer = Signal$P",
                f"{cc}::G X = {gx}mm Y = {gy}mm Layer = Signal$Top",
                f"Via{n}a::V UpperNode = {a} LowerNode = {b} PadStack = V",
                f"{d}::G X = {gx}mm Y = {gy}mm Layer = Signal$G",
                f"Via{n}b::G UpperNode = {cc} LowerNode = {d} PadStack = V",
            ]
            if kind == "P":
                port.append(f"P{i + 1} PositiveTerminal $Board.{a}::V NegativeTerminal $Board.{cc}::G")
            else:
                connect += [f".Connect C{i + 1} Cap", f"1 $Board.{a}::V", f"2 $Board.{cc}::G", ".EndC"]
    c, l, r = cap
    return "\n".join(lines) + TAIL.format(loss=loss, c=c, l=l, r=r) + "\n".join(connect) + "\n" + "\n".join(port) + "\n.EndPort\n.End\n"


def circles(xy, r, net="V"):
    return "\n".join(f"Circle{k}::{net}- {x:.4f}mm {y:.4f}mm {r}mm" for k, (x, y) in enumerate(xy))


def lattice(x0, x1, y0, y1, pitch, r, margin=0.15, hexagonal=False):
    """Hole centres on a lattice inside the rectangle, every rim at least `margin` from its sides."""
    dy = pitch * (np.sqrt(3) / 2 if hexagonal else 1.0)
    nx = int((x1 - x0 - 2 * (r + margin)) // pitch) + 1
    ny = int((y1 - y0 - 2 * (r + margin)) // dy) + 1
    xs = (x0 + x1) / 2 + (np.arange(nx) - (nx - 1) / 2) * pitch
    ys = (y0 + y1) / 2 + (np.arange(ny) - (ny - 1) / 2) * dy
    out = []
    for j, y in enumerate(ys):
        shift = pitch / 2 if hexagonal and j % 2 else 0.0
        out += [(x + shift, y) for x in xs if x + shift + r + margin <= x1]
    return np.array(out)


def band(r=0.25, pitch=0.8, caps=True, short=False, holes=True, gap=0.1, hexagonal=False, w=40.0, h=20.0, loss=0.02):
    """A field of antipads across the whole width of the plane between the port and the capacitor."""
    xy = lattice(12.0, 28.0, 1.0, h - 1.0, pitch, r, hexagonal=hexagonal)
    power = f"Box1::V+ 1mm 1mm {w - 2}mm {h - 2}mm" + ("\n" + circles(xy, r) if holes else "")
    ports = [(6.0, h / 2, 6.8, h / 2)]
    cap = [(w - 6.0, h / 2, w - 5.2, h / 2)] if caps else []
    return board(power, w, h, ports, cap, gap=gap, loss=loss, cap=("1", "1p", "1u") if short else ("100n", "0.3n", "10m")), xy


def bga(r=0.25, pitch=0.8, caps=True, short=False, holes=True, gap=0.1, n=15, w=40.0, h=20.0, loss=0.02, nports=1):
    """An n x n field of antipads with the port vias in its webs (return vias through antipads); capacitor outside."""
    cx, cy = 12.0, h / 2
    ij = [(i, j) for i in range(n) for j in range(n)]
    xy = np.array([(cx + (i - (n - 1) / 2) * pitch, cy + (j - (n - 1) / 2) * pitch) for i, j in ij])
    power = f"Box1::V+ 1mm 1mm {w - 2}mm {h - 2}mm" + ("\n" + circles(xy, r) if holes else "")
    # Web centres (between four antipads) near the middle of the field; return via in the antipad beside it.
    webs = [(0, 0), (2, 1), (-2, 2), (1, -3)][:nports]
    ports = []
    for a, b in webs:
        i, j = n // 2 - 1 + a, n // 2 - 1 + b
        x = round(cx + (i - (n - 1) / 2 + 0.5) * pitch, 4)
        y = round(cy + (j - (n - 1) / 2 + 0.5) * pitch, 4)
        ports.append((x, y, round(x + pitch / 2, 4), round(y + pitch / 2, 4)))
    cap = [(w - 6.0, h / 2, w - 5.2, h / 2)] if caps else []
    return board(power, w, h, ports, cap, gap=gap, loss=loss, cap=("1", "1p", "1u") if short else ("100n", "0.3n", "10m")), xy


def write(name, text):
    path = BOARDS / f"{name}.spd"
    if not path.exists() or path.read_text(encoding="ascii") != text:
        path.write_text(text, encoding="ascii")
    return path


@contextmanager
def switches(**env):
    """HOLES_* switches of the private copy for the duration of one analysis."""
    keys = {f"HOLES_{k.upper()}": str(v) for k, v in env.items() if v is not None}
    old = {k: os.environ.get(k) for k in ("HOLES_LIMIT", "HOLES_SHAPE", "HOLES_RULE", "HOLES_MASS", "HOLES_DEPOSIT", "HOLES_CROWD", "HOLES_CORE", "HOLES_SPLIT")}
    for k in old:
        os.environ.pop(k, None)
    os.environ.update(keys)
    try:
        yield
    finally:
        for k, v in old.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v


def run(path, hz, mesh="adaptive", spec=None, **env):
    """One analysis. spec = (tolerance, passes) overrides the mesh mode."""
    start = time.process_time()
    if spec is not None:
        adapt.MODES["x"] = spec
    with switches(**env):
        r = api.analyze(path, np.asarray(hz, float), backend="cpu", workers=1, mesh="x" if spec is not None else mesh)
    object.__setattr__(r, "cpu", time.process_time() - start)
    return r


def cells(r):
    def grab(tag):
        rows = [d for d in r.details if tag in d]
        return int(rows[0].split(tag)[1].split("개")[0].replace(",", "")) if rows else 0

    return grab("전원면 삼각형 "), grab("GND 삼각형 ")


def holes_line(r):
    rows = [d for d in r.details if "미세 홀 경계" in d]
    return rows[0] if rows else ""


def passes(r):
    line = [d for d in r.details if d.startswith("적응형 메시")]
    if not line:
        return "-"
    return line[0].split("전원면 세분화 ")[1].split("회")[0] + "+" + line[0].split("GND 세분화 ")[1].split("회")[0]


def told(r):
    return any("적응형 메시 · 목표" in w for w in r.warnings)
