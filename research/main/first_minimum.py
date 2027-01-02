"""Lowest |Z| of each port of the synthetic boards a, b, b0, d between 10 MHz and 1 GHz, all other ports open.

    python research/main/first_minimum.py series           analytic series of the 2.5D plane-pair model
    python research/main/first_minimum.py TREE [LABEL]     the program in that source tree, mesh "adaptive"
    python research/main/first_minimum.py FOLDER [LABEL]   Touchstone files a.s3p, b.s3p, b0.s3p, d.s16p of
                                                           another solver (docs/method-research.md, 10.4)
    python research/main/first_minimum.py check TREE       self-check of the Touchstone reading

A port that sees the capacitance of its cavity in series with its own inductance has this minimum at
their resonance, so the frequency is a direct reading of the port inductance.  The last column is that
inductance near 100 MHz, (Im Z11 + 1 / (w C)) / w with C the parallel-plate value of the faced copper.
Grid of the series and the program: 451 log points from 10 to 900 MHz (1 % steps); a Touchstone file is
read on its own grid.  b0 is b with the GND sheet cut to the outline of the power sheet: the series is
the same for both, because copper that faces nothing carries no current in the 2.5D model.  The two
ratios printed last hardly depend on what a solver takes as the radius of a port (v0.4.0: 3 % for 4 to 400 um).
"""

import re
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
F = np.geomspace(10e6, 900e6, 451)
T, SIGMA, D, ER, TAND, RADIUS = 18e-6, 5.8e7, 1e-4, 4.0, 0.02, 40e-6  # as research/ref25d/scripts/cases.py
EPS = 8.8541878128e-12
# Ports of the boards in mm; for d also the sheets they join, counted from the top (G, P, G).
PORTS = {
    "a": [(8, 12), (60, 38), (30, 20)],
    "b": [(16, 18), (44, 34), (30, 22)],
    "b0": [(16, 18), (44, 34), (30, 22)],
    "d": [(8, 12, 1, 2), (60, 38, 1, 2), (30, 20, 1, 2), (40, 30, 1, 0)],
}
# Outline of the copper that a port's two sheets share, in mm: x, y, width, height.
FACED = {"a": (0, 0, 80, 50), "b": (10, 10, 40, 30), "b0": (10, 10, 40, 30), "d": (0, 0, 80, 50)}
BOARDS = {name: ROOT / "research" / "ref25d" / "boards" / f"{name}.spd" for name in "abd"}
BOARDS["b0"] = ROOT / "research" / "main" / "boards" / "b0.spd"


def series(board):
    sys.path.insert(0, str(ROOT / "research" / "ref25d"))
    from cavity import zcavity, zstack

    blocks = np.array_split(F, 9)
    x0, y0, w, h = FACED[board]
    if board == "d":  # three sheets of one outline; the twelve stitching ports stay open and are left out
        ports = [(x * 1e-3, y * 1e-3, RADIUS, plus, minus) for x, y, plus, minus in PORTS[board]]
        return np.concatenate([zstack(f, 0.08, 0.05, [(T, SIGMA)] * 3, [(D, ER, TAND)] * 2, ports) for f in blocks])
    ports = [((x - x0) * 1e-3, (y - y0) * 1e-3, RADIUS) for x, y in PORTS[board]]
    return np.concatenate([zcavity(f, w * 1e-3, h * 1e-3, D, ER, TAND, ports, (T,) * 2, (SIGMA,) * 2) for f in blocks])


def program(tree, board):
    sys.path.insert(0, str(Path(tree).resolve()))
    from pi_analyzer import api

    return api.analyze(str(BOARDS[board]), F, backend="cpu", workers=1, mesh="adaptive")


def touchstone(folder, board):
    """Frequencies and Z of the ports P1.. of one board, or None without its file."""
    sys.path.insert(0, str(ROOT / "tests"))
    from real_boards import touchstone as read  # the reader of the offline checks

    files = [p for p in Path(folder).iterdir() if p.stem.lower() == board and re.fullmatch(r"\.s\d+p", p.suffix.lower())]
    if not files:
        return None
    hz, z, names = read(files[0])
    wanted = [f"P{i + 1}" for i in range(len(PORTS[board]))]
    names = [(name or "").upper() for name in names]
    if all(name in names for name in wanted):
        order = [names.index(name) for name in wanted]
    else:  # shortcut: without port names in the file its first ports are taken as P1.., check the order by hand
        print(f"{files[0].name}: no port names P1.. in the file, its first {len(wanted)} ports are used in file order")
        order = list(range(len(wanted)))
    return hz, z[:, order][:, :, order]


def table(source):
    """Rows (board, port, MHz of the minimum, mOhm there, pH near 100 MHz) of one source."""
    rows = []
    for board, ports in PORTS.items():
        if source == "series":
            found = F, series(board)
        elif (Path(source) / "pi_analyzer").is_dir():
            found = F, np.asarray(program(source, board).z)
        else:
            found = touchstone(source, board)
        if found is None:
            continue
        hz, z = found
        band = np.flatnonzero((hz >= 10e6) & (hz <= 1e9))
        k = int(np.argmin(abs(hz - 100e6)))
        w = 2 * np.pi * hz[k]
        capacitance = EPS * ER * FACED[board][2] * FACED[board][3] * 1e-6 / D
        for port in range(len(ports)):
            size = abs(z[band, port, port])
            i = int(np.argmin(size))
            inside = 0 < i < len(size) - 1  # the lowest value on the edge of the band is no minimum: nan
            henry = (z[k, port, port].imag + 1 / (w * capacitance)) / w
            rows.append((board, f"P{port + 1}", hz[band[i]] / 1e6 if inside else np.nan, size[i] * 1e3, henry * 1e12))
    return rows


def show(rows, label):
    print(f"| 도면 | 포트 | 최소가 되는 주파수 (MHz) | 최솟값 (mΩ) | 100 MHz 포트 인덕턴스 (pH) |  <- {label}")
    print("| :--- | :--- | ---: | ---: | ---: |")
    for board, port, mhz, milliohm, picohenry in rows:
        print(f"| {board} | {port} | {mhz:.1f} | {milliohm:.2f} | {picohenry:.1f} |")
    first = {board: mhz for board, port, mhz, _, _ in rows if port == "P1"}
    for top, bottom in (("b", "b0"), ("d", "a")):
        if top in first and bottom in first:
            print(f"{top} ÷ {bottom}, P1의 최소점 주파수 비: {first[top] / first[bottom]:.3f}")


def check(tree):
    """What the program writes as Touchstone must read back as the program's own table."""
    sys.path.insert(0, str(Path(tree).resolve()))
    from pi_analyzer import api

    with tempfile.TemporaryDirectory() as folder:
        for board in PORTS:
            result = program(tree, board)
            api.write_touchstone(Path(folder) / f"{board}.s{len(result.names)}p", result)
        direct, read = table(tree), table(folder)
    assert len(direct) == len(read) == 13
    for one, other in zip(direct, read):
        assert one[:2] == other[:2] and np.allclose(one[2:], other[2:], rtol=1e-6, atol=0), (one, other)
    print("check passed: 13 rows read back from Touchstone as computed")


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check(sys.argv[2])
    else:
        show(table(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else sys.argv[1])
