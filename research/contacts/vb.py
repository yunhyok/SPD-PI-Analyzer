"""Boards of the verifier. None of them was used by the implementer. name -> (text, (fmin, fmax))."""
from math import cos, pi, sin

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
Signal$P Thickness = 18u Material = Cu Shape = Power
Medium$B Thickness = {gap}mm Material = FR4
Signal$G Thickness = 18u Material = Cu Shape = Return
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
L1 n1 n2 0.3n
R1 n2 2 10m
.EndPartialCkt
"""


def board(power, w, h, ports, caps, land=100, loss=0.02, ground=None, gap=0.1, dangling=(), c="100n", drop=()):
    """ports/caps: (x, y) or (x, y, gx, gy) in mm; dangling: power vias Top -> P that carry nothing."""
    lines = [HEAD.format(power=power, ground=ground or f"Box9::G+ 0mm 0mm {w}mm {h}mm", land=land, gap=gap)]
    n, connect, port = 0, [], [".Port"]
    for kind, items in (("P", ports), ("C", caps)):
        for i, item in enumerate(items):
            x, y = item[:2]
            gx, gy = item[2:] if len(item) == 4 else (x + 0.8, y)
            a, b, cc, d = (f"Node{n + k}" for k in range(1, 5))
            n += 4
            lines += [
                f"{a}::V X = {x}mm Y = {y}mm Layer = Signal$Top",
                f"{b}::V X = {x}mm Y = {y}mm Layer = Signal$P",
                f"{cc}::G X = {gx}mm Y = {gy}mm Layer = Signal$Top",
                f"Via{n}a::V UpperNode = {a} LowerNode = {b} PadStack = V",
            ]
            if (kind, i) not in drop:
                lines += [
                    f"{d}::G X = {gx}mm Y = {gy}mm Layer = Signal$G",
                    f"Via{n}b::G UpperNode = {cc} LowerNode = {d} PadStack = V",
                ]
            if kind == "P":
                port.append(f"P{i + 1} PositiveTerminal $Board.{a}::V NegativeTerminal $Board.{cc}::G")
            else:
                connect += [f".Connect C{i + 1} Cap", f"1 $Board.{a}::V", f"2 $Board.{cc}::G", ".EndC"]
    for x, y in dangling:
        a, b = f"Node{n + 1}", f"Node{n + 2}"
        n += 2
        lines += [
            f"{a}::V X = {x}mm Y = {y}mm Layer = Signal$Top",
            f"{b}::V X = {x}mm Y = {y}mm Layer = Signal$P",
            f"Via{n}a::V UpperNode = {a} LowerNode = {b} PadStack = V",
        ]
    return "\n".join(lines) + TAIL.format(loss=loss, c=c) + "\n".join(connect) + "\n" + "\n".join(port) + "\n.EndPort\n.End\n"


B3 = (1e5, 3e9)
ALL = {}


def add(f):
    ALL[f.__name__] = f
    return f


@add
def corner():
    """A land 1.5 radii from both edges of a corner, one port in the middle, one 2 radii from an edge."""
    return board("Box1::V+ 1mm 1mm 28mm 18mm", 30, 20, [(1.15, 1.15, 1.95, 1.15), (15, 10), (22, 18.8, 22, 18.0)], [(8, 15), (24, 6)]), B3


@add
def row3():
    """Three lands in a row 0.3 mm apart, each a port, and a lone one."""
    return board("Box1::V+ 1mm 1mm 28mm 18mm", 30, 20, [(14.7, 10, 14.7, 10.8), (15, 10, 15, 9.2), (15.3, 10, 15.3, 10.8), (25, 5)],
                 [(8, 15), (22, 15)]), B3


@add
def neckvia():
    """Two plates joined by a neck of 0.3 x 3 mm with a land in its middle."""
    power = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 17mm 1mm 12mm 18mm\nBox3::V+ 13.9mm 9.85mm 3.2mm 0.3mm"
    return board(power, 30, 20, [(15.5, 10, 15.5, 10.9), (6, 10), (24, 10)], [(4, 4), (26, 15)]), B3


@add
def slotend():
    """A 0.3 mm slot from the lower edge that ends 0.1 mm below a land, ports on both sides of the slot."""
    power = "Box1::V+ 1mm 1mm 28mm 18mm\nBox2::V- 15mm 1mm 0.3mm 10mm"
    return board(power, 30, 20, [(15.15, 11.2, 15.15, 12.1), (13, 5), (17, 5)], [(5, 15), (26, 4)]), B3


@add
def field03():
    """An 8 x 8 field of power vias at 0.3 mm pitch, six of them ports, caps behind a 0.4 mm neck."""
    xy = [(round(5 + 0.3 * i, 3), round(8 + 0.3 * j, 3)) for i in range(8) for j in range(8)]
    ports = [(5.9, 8.9), (6.2, 8.9), (5.9, 9.2), (6.2, 9.2), (6.5, 9.2), (5.6, 9.2)]
    left = [p for p in xy if p not in ports]
    grounds = [(x, y, x + (-1.5 if k % 2 else 2.1), y + 0.05) for k, (x, y) in enumerate(ports)]
    power = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 17mm 1mm 12mm 18mm\nBox3::V+ 13.9mm 9.8mm 3.2mm 0.4mm"
    return board(power, 30, 20, grounds + [(24, 10)], [(20, 5), (26, 15)], dangling=left), B3


@add
def antigrid():
    """Antipads of 0.25 mm radius at 0.8 mm pitch over 11 x 11 mm, four ports in the webs, a slot beside it."""
    holes = "\n".join(f"Circle{i}_{j}::V- {4 + 0.8 * i:.3f}mm {4 + 0.8 * j:.3f}mm 0.25mm" for i in range(14) for j in range(14))
    power = "Box1::V+ 1mm 1mm 28mm 18mm\n" + holes + "\nBox2::V- 18mm 6mm 0.3mm 13mm"
    return board(power, 30, 20, [(8.4, 8.4), (9.2, 8.4), (8.4, 10.0), (12.4, 11.6), (24, 15)], [(26, 5), (2, 17)], land=80), B3


@add
def antifine():
    """Antipads of 0.1 mm radius at 0.45 mm pitch around four ports, whose rings start below the edge floor; slots elsewhere."""
    holes = "\n".join(f"Circle{i}_{j}::V- {5 + 0.45 * i:.3f}mm {6 + 0.45 * j:.3f}mm 0.1mm" for i in range(16) for j in range(16))
    power = "Box1::V+ 1mm 1mm 28mm 18mm\n" + holes + "\nBox2::V- 15mm 1mm 0.3mm 14mm\nBox3::V- 20mm 5mm 0.3mm 14mm"
    ports = [(5 + 0.45 * (i + 0.5), 6 + 0.45 * (j + 0.5)) for i, j in ((6, 6), (8, 6), (6, 8), (8, 9))]
    return board(power, 30, 20, [(round(x, 4), round(y, 4)) for x, y in ports] + [(17.5, 4)], [(26, 15), (26, 4)], land=60), B3


@add
def lowz():
    """A port behind a finger of 0.2 x 18 mm, and ports in a corner and between two capacitors."""
    power = "Box1::V+ 1mm 1mm 28mm 12mm\nBox2::V+ 4mm 16mm 19mm 0.2mm\nBox3::V+ 4mm 12.5mm 0.2mm 3.7mm\nBox4::V+ 22.9mm 15.6mm 1mm 1mm"
    return board(power, 30, 20, [(23.4, 16.1), (1.15, 1.15, 1.95, 1.15), (20, 6)], [(2.5, 1.5), (1.5, 2.5), (19, 6), (21.5, 6)], c="1u"), B3


@add
def twolayer():
    """A plain plane without features: nothing to refine but the lands."""
    return board("Box1::V+ 1mm 1mm 28mm 18mm", 30, 20, [(7, 6), (22, 14)], [(10, 15), (24, 5)]), B3


@add
def staple():
    """Three 0.3 mm slits that force the current through two 0.5 mm necks between closely spaced port pairs."""
    power = "Box1::V+ 1mm 1mm 28mm 18mm\nBox2::V- 10mm 1mm 0.3mm 17.5mm\nBox3::V- 20mm 1.5mm 0.3mm 17.5mm"
    return board(power, 30, 20, [(5, 5, 5, 5.8), (5.35, 5, 5.35, 4.2), (25, 15, 25, 15.8), (25.35, 15, 25.35, 14.2)], [(15, 4), (15, 16)]), B3


def neckfree():
    """neckvia without the land on its neck: the reference of the two ports whose current only passes that land."""
    power = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 17mm 1mm 12mm 18mm\nBox3::V+ 13.9mm 9.85mm 3.2mm 0.3mm"
    return board(power, 30, 20, [(6, 10), (24, 10)], [(4, 4), (26, 15)]), B3


ALL["neckfree"] = neckfree


@add
def neck2():
    """neckvia with plates of different height, whose standing waves are not degenerate."""
    power = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 17mm 4mm 12mm 11mm\nBox3::V+ 13.9mm 9.85mm 3.2mm 0.3mm"
    return board(power, 30, 20, [(15.5, 10, 15.5, 10.9), (6, 10), (24, 10)], [(4, 4), (26, 13)]), B3


def neck2free():
    power = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 17mm 4mm 12mm 11mm\nBox3::V+ 13.9mm 9.85mm 3.2mm 0.3mm"
    return board(power, 30, 20, [(6, 10), (24, 10)], [(4, 4), (26, 13)]), B3


ALL["neck2free"] = neck2free


@add
def field2():
    """field03 with a lower second plate, whose standing waves are not degenerate."""
    xy = [(round(5 + 0.3 * i, 3), round(8 + 0.3 * j, 3)) for i in range(8) for j in range(8)]
    ports = [(5.9, 8.9), (6.2, 8.9), (5.9, 9.2), (6.2, 9.2), (6.5, 9.2), (5.6, 9.2)]
    left = [p for p in xy if p not in ports]
    grounds = [(x, y, x + (-1.5 if k % 2 else 2.1), y + 0.05) for k, (x, y) in enumerate(ports)]
    power = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 17mm 4mm 12mm 11mm\nBox3::V+ 13.9mm 9.8mm 3.2mm 0.4mm"
    return board(power, 30, 20, grounds + [(24, 10)], [(20, 6), (26, 13)], dangling=left), B3


@add
def straddle():
    """Lands that lie partly outside the copper: at an edge, in a corner, on a finger narrower than the land, centred on the edge."""
    power = "Box1::V+ 1mm 1mm 28mm 18mm\nBox2::V+ 28.9mm 9.925mm 1mm 0.15mm"
    return board(power, 32, 20, [(1.04, 10, 1.9, 10), (1.06, 1.06, 1.95, 1.06), (29.5, 10, 29.5, 10.9), (15, 19, 15, 18.1), (15, 10)], [(8, 15), (22, 5)]), B3


@add
def overlap():
    """Lands that overlap: two 0.08 mm apart, three 0.15 mm apart, two at an edge 0.08 mm apart."""
    ports = [(10, 10, 10, 10.9), (15, 5, 15, 5.9), (20, 1.11, 20, 2.0), (25, 15)]
    return board("Box1::V+ 1mm 1mm 28mm 18mm", 30, 20, ports, [(8, 15), (22, 15)], dangling=[(10.08, 10), (15.15, 5), (14.85, 5), (20.08, 1.11)]), B3


@add
def webs():
    """A row of 18 antipads across the plane with webs of 80 um between them, near twice the edge floor, ports on both sides."""
    holes = "\n".join(f"Circle{j}::V- 15mm {1.49 + 1.0 * j:.3f}mm 0.46mm" for j in range(18))
    return board("Box1::V+ 1mm 1mm 28mm 18mm\n" + holes, 30, 20, [(6, 10), (24, 10), (16.2, 10)], [(4, 4), (26, 15)]), B3


@add
def thin():
    """Two plates joined by a neck of 60 um x 0.4 mm, one port on either side."""
    power = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 14.4mm 4mm 14mm 11mm\nBox3::V+ 13.9mm 9.97mm 0.6mm 0.06mm"
    return board(power, 30, 20, [(6, 10), (24, 10)], [(4, 4), (26, 13)]), B3


@add
def gpair():
    """Two ports whose return lands are 0.35 mm apart while their power lands are 2.35 mm apart. A slot in the return beside them."""
    ground = "Box9::G+ 0mm 0mm 30mm 20mm\nBox8::G- 10.1mm 10.6mm 0.15mm 8mm"
    return board("Box1::V+ 1mm 1mm 28mm 18mm", 30, 20, [(9, 10, 10, 10), (11.35, 10, 10.35, 10), (24, 6)], [(8, 15), (22, 15)], ground=ground), B3


def _web(width):
    r = (1 - width) / 2
    holes = "\n".join(f"Circle{j}::V- 15mm {1.49 + 1.0 * j:.3f}mm {r}mm" for j in range(18))
    return lambda: (board("Box1::V+ 1mm 1mm 28mm 18mm\n" + holes, 30, 20, [(6, 10), (24, 10), (16.2, 10)], [(4, 4), (26, 15)]), B3)


for _w in (50, 30, 20):
    ALL[f"web{_w}"] = _web(_w / 1000)
