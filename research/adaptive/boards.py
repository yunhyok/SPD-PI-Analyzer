"""Boards of this track that the verifier's set (fix-mesh-verify/vb.py) does not have. name -> (text, (fmin, fmax))."""
import sys

sys.path.append(str(__import__("pathlib").Path(__file__).resolve().parents[1] / "shared"))
import vb  # noqa: E402

ALL = {}


def add(f):
    ALL[f.__name__] = f
    return f


PLATE = """
.Package $Board
.Shape Supply
Box1::P+ 0mm 0mm {w}mm {h}mm
.EndShape
.Shape Return
Box2::G+ 0mm 0mm {w}mm {h}mm
.EndShape
Signal$A Thickness = 18u Conductivity = 5.8e7 Shape = Supply
Medium$Gap Thickness = {gap}mm Permittivity = 4 LossTangent = {loss}
Signal$B Thickness = 18u Conductivity = 5.8e7 Shape = Return
{nodes}
.Port
{ports}
.EndPort
.EndPackage
"""


def plate(w, h, sites, loss=0.02, gap=0.1):
    """A plane pair with ports directly between the planes (no vias): the plain cavity of the tests."""
    nodes, ports = [], []
    for k, (x, y) in enumerate(sites):
        nodes += [f"Node{2 * k + 1}::P X = {x}mm Y = {y}mm Layer = Signal$A", f"Node{2 * k + 2}::G X = {x}mm Y = {y}mm Layer = Signal$B"]
        ports.append(f"P{k + 1} PositiveTerminal Node{2 * k + 1} NegativeTerminal Node{2 * k + 2}")
    return PLATE.format(w=w, h=h, loss=loss, gap=gap, nodes="\n".join(nodes), ports="\n".join(ports))


@add
def cavity():
    """Plain 40 x 20 mm cavity, two ports between the planes, tan d 0.02, six cavity modes up to 6 GHz."""
    return plate(40, 20, [(2, 10), (29, 6)]), (1e5, 6e9)


@add
def cavlow():
    """The same cavity with tan d 0.002: resonances about ten times sharper."""
    return plate(40, 20, [(2, 10), (29, 6)], loss=0.002), (1e5, 6e9)


@add
def cav3():
    """60 x 45 mm cavity with three ports between the planes up to 5 GHz (about a dozen modes)."""
    return plate(60, 45, [(5, 7), (31, 22), (52, 40)]), (1e5, 5e9)


@add
def big8():
    """100 x 80 mm plane, eight via ports and twelve capacitors, up to 3 GHz (about ten cavity modes)."""
    ports = [(12, 14), (12.8, 40), (31, 66), (50, 40), (50.9, 12), (70, 61), (88, 20), (88, 70)]
    caps = [(20, 20), (20, 60), (40, 25), (40, 55), (60, 20), (60, 50), (80, 35), (80, 60), (8, 75), (95, 6), (50, 74), (30, 8)]
    return vb.board("Box1::V+ 2mm 2mm 96mm 76mm", 100, 80, ports, caps), (1e5, 3e9)


@add
def lshape():
    """L-shaped plane with a re-entrant corner, two via ports, no capacitor (the board of tests/test_adapt.py)."""
    power = "Polygon1::V+ 1mm 1mm 29mm 1mm 29mm 10mm 10mm 10mm 10mm 29mm 1mm 29mm"
    return vb.board(power, 30, 30, [(27, 5), (5, 27)], []), (1e5, 3e9)


@add
def slots4():
    """60 x 40 mm plane cut by four interleaved 0.3 mm slots (a meander), four ports, six capacitors, to 4 GHz."""
    power = (
        "Box1::V+ 1mm 1mm 58mm 38mm\nBox2::V- 12mm 1mm 0.3mm 28mm\nBox3::V- 24mm 11mm 0.3mm 28mm\n"
        "Box4::V- 36mm 1mm 0.3mm 28mm\nBox5::V- 48mm 11mm 0.3mm 28mm"
    )
    ports = [(6, 6), (18, 34), (42, 6), (54, 34)]
    caps = [(6, 30), (18, 8), (30, 30), (30, 6), (42, 34), (54, 8)]
    return vb.board(power, 60, 40, ports, caps), (1e5, 4e9)


@add
def vias200():
    """40 x 30 mm plane with a 14 x 14 field of power vias at 0.8 mm pitch, eight of them ports, four capacitors."""
    xy = [(round(10 + 0.8 * i, 3), round(8 + 0.8 * j, 3)) for i in range(14) for j in range(14)]
    picks = [(2, 2), (11, 2), (2, 11), (11, 11), (6, 6), (7, 7), (6, 9), (9, 5)]
    ports = [(round(10 + 0.8 * i, 3), round(8 + 0.8 * j, 3)) for i, j in picks]
    left = [p for p in xy if p not in ports]
    sites = [(x, y, x + 0.4, y + 0.4) for x, y in ports]
    return vb.board("Box1::V+ 1mm 1mm 38mm 28mm", 40, 30, sites, [(4, 4), (36, 4), (4, 26), (36, 26)], dangling=left), (1e5, 3e9)
