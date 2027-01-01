"""Boards of the meshgen track. name -> SPD text. Built with the verifier's vb.board (Top pad layer,
power plane P, GND plane G 0.1 mm below, vias, ports, capacitors). 30 x 20 mm unless said otherwise."""

import sys

sys.path.insert(0, "/tmp/claude-0/s/861341289722/scratchpad/fix-mesh-verify")
import vb  # noqa: E402

RECT = "Box1::V+ 1mm 1mm 28mm 18mm"
LSHAPE = "Polygon1::V+ 1mm 1mm 29mm 1mm 29mm 10mm 15mm 10mm 15mm 19mm 1mm 19mm"
SLOT = RECT + "\nBox2::V- 15mm 1mm 0.3mm 10mm"
NECK = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 17mm 1mm 12mm 18mm\nBox3::V+ 13.9mm 9.85mm 3.2mm 0.3mm"
CAPS = [(5, 15), (26, 4)]


def web(width, count=18):
    r = (1 - width) / 2
    return RECT + "\n" + "\n".join(f"Circle{j}::V- 15mm {1.49 + 1.0 * j:.3f}mm {r}mm" for j in range(count))


def antipads(nx=6, ny=5, r=0.25, pitch=0.8, x0=7.0, y0=7.0):
    return RECT + "\n" + "\n".join(
        f"Circle{i}_{j}::V- {x0 + pitch * i:.3f}mm {y0 + pitch * j:.3f}mm {r}mm" for i in range(nx) for j in range(ny)
    )


def squares(nx=6, ny=4, side=1.0, pitch=3.0, x0=7.5, y0=4.5):
    """24 square voids of 1 mm (real holes: above the aperture threshold of 0.2 mm2), 96 re-entrant corners."""
    return RECT + "\n" + "\n".join(
        f"Box{i}_{j}::V- {x0 + pitch * i:.3f}mm {y0 + pitch * j:.3f}mm {side}mm {side}mm" for i in range(nx) for j in range(ny)
    )


def field(caps):
    xy = [(round(5 + 0.3 * i, 3), round(8 + 0.3 * j, 3)) for i in range(8) for j in range(8)]
    ports = [(5.9, 8.9), (6.2, 8.9), (24, 10)]
    left = [p for p in xy if p not in ports]
    grounds = [(x, y, x + (-1.5 if k % 2 else 2.1), y + 0.05) for k, (x, y) in enumerate(ports[:2])]
    power = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 17mm 1mm 12mm 18mm\nBox3::V+ 13.9mm 9.8mm 3.2mm 0.4mm"
    return vb.board(power, 30, 20, grounds + [ports[2]], caps, dangling=left)


def make(caps):
    """Two or three ports each, so that the loop between ports 1 and 2 crosses the feature."""
    return {
        "plate": vb.board(RECT, 30, 20, [(7, 6), (22, 14)], caps),
        "L": vb.board(LSHAPE, 30, 20, [(24, 5), (6, 15)], caps),
        "slot": vb.board(SLOT, 30, 20, [(13, 5), (17, 5)], caps),
        "neck": vb.board(NECK, 30, 20, [(6, 10), (24, 10)], caps),
        "web14": vb.board(web(0.14), 30, 20, [(6, 10), (24, 10)], caps),
        "web30": vb.board(web(0.30), 30, 20, [(6, 10), (24, 10)], caps),
        "field": field(caps),
        "holes": vb.board(antipads(), 30, 20, [(7.4, 7.4), (10.6, 9.8), (24, 15)], caps, land=80),
        "sq": vb.board(squares(), 30, 20, [(6, 10), (24, 10)], caps),
    }


NOCAP = make([])
WITHCAP = make(CAPS)


def bigplate(w=200, h=150):
    return vb.board(f"Box1::V+ 1mm 1mm {w - 2}mm {h - 2}mm", w, h, [(40, 30), (150, 110)], [])
