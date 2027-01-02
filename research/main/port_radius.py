"""Port values of v0.4.0 on the boards a, b, b0, d against the port radius and the top frequency of the sweep.

    python research/main/port_radius.py TREE > research/main/port_radius.txt

The table of docs/method-research.md, 10.4, is for 40 um and a sweep to 900 MHz.  The program takes 40 um for a plane node
without a drill (mesh.py:333) and keeps 1 to 5 standing waves between a power sheet and the GND network,
counted at the highest frequency of the sweep (fields.py:44).  TREE is a v0.4.0 source tree; the radius is set
by rewriting that one literal in memory.  Port P1 only, all other ports open; the last column closes P2 on 1 mOhm.
"""

import sys
from pathlib import Path

import numpy as np

import first_minimum as fm

TREE = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(TREE))
from pi_analyzer import api, fields, mesh  # noqa: E402

LITERAL = "graph.drills.get(node, 40e-6)"
SOURCE = (TREE / "pi_analyzer" / "mesh.py").read_text(encoding="utf-8")
assert SOURCE.count(LITERAL) == 1


def program(board, hz, radius):
    exec(compile(SOURCE.replace(LITERAL, f"graph.drills.get(node, {radius!r})"), "mesh.py", "exec"), mesh.__dict__)
    for name, module in list(sys.modules.items()):  # modules that imported names from mesh
        if name.startswith("pi_analyzer.") and module is not mesh:
            for key, value in list(vars(module).items()):
                if callable(value) and getattr(value, "__module__", None) == "pi_analyzer.mesh" and key in mesh.__dict__:
                    setattr(module, key, mesh.__dict__[key])
    kept, modes = [], fields._modes
    mesh._modes = lambda *a: (lambda out: (kept.append(len(out[1])), out)[1])(modes(*a))
    z = np.asarray(api.analyze(str(fm.BOARDS[board]), hz, backend="cpu", workers=1, mesh="adaptive").z)
    return z, max(kept)


def read(hz, z, board):
    """MHz of the lowest |Z11| in 10-800 MHz (None when the sweep ends below; first_minimum.py looks up to 1 GHz) and pH near 100 MHz."""
    k = int(np.argmin(abs(hz - 100e6)))
    w = 2 * np.pi * hz[k]
    c = fm.EPS * fm.ER * fm.FACED[board][2] * fm.FACED[board][3] * 1e-6 / fm.D
    band = np.flatnonzero((hz >= 10e6) & (hz <= 800e6))
    i = int(np.argmin(abs(z[band, 0, 0])))
    return hz[band[i]] / 1e6 if 0 < i < len(band) - 1 else None, (z[k, 0, 0].imag + 1 / (w * c)) / w * 1e12


def series(board, radius, low, high):
    """The same two numbers of the analytic series, evaluated only near its minimum."""
    sys.path.insert(0, str(fm.ROOT / "research" / "ref25d"))
    from cavity import zcavity

    x0, y0, w, h = fm.FACED[board]
    x, y = fm.PORTS[board][0]
    hz = np.r_[fm.F[np.argmin(abs(fm.F - 100e6))], fm.F[(fm.F >= low) & (fm.F <= high)]]
    port = [((x - x0) * 1e-3, (y - y0) * 1e-3, radius)]
    return read(hz, zcavity(hz, w * 1e-3, h * 1e-3, fm.D, fm.ER, fm.TAND, port, (fm.T,) * 2, (fm.SIGMA,) * 2), board)


def closed(hz, z):
    """R (mOhm) and L (pH) of P1 near 1 MHz with P2 on 1 mOhm."""
    k = int(np.argmin(abs(hz - 1e6)))
    v = z[k, 0, 0] - z[k, 0, 1] * z[k, 1, 0] / (z[k, 1, 1] + 1e-3)
    return v.real * 1e3, v.imag / (2 * np.pi * hz[k]) * 1e12


print("radius of the ports, sweep 10-900 MHz (451 points). MHz of the first minimum / pH near 100 MHz, port P1")
print("| radius (um) | series a | series b = b0 | v0.4.0 a | v0.4.0 b | v0.4.0 b0 | v0.4.0 d | b / b0 | d / a |")
for radius in (4e-6, 10e-6, 40e-6, 100e-6, 400e-6):
    rows = [series("a", radius, 260e6, 420e6), series("b0", radius, 500e6, 800e6)]
    rows += [read(fm.F, program(board, fm.F, radius)[0], board) for board in ("a", "b", "b0", "d")]
    cells = " | ".join(f"{mhz:.1f} / {ph:.1f}" for mhz, ph in rows)
    print(f"| {radius * 1e6:.0f} | {cells} | {rows[3][0] / rows[4][0]:.3f} | {rows[5][0] / rows[2][0]:.3f} |", flush=True)

print("\ntop frequency of the sweep, radius 40 um. standing waves kept: MHz / pH as above; board a closed: R, L at 1 MHz with P2 on 1 mOhm")
print("| top (MHz) | a | b | b0 | d | b / b0 | d / a | a closed |")
for top in (100e6, 200e6, 900e6, 2e9, 3e9):
    hz = np.unique(np.r_[1e5, 1e6, fm.F[fm.F < top], np.geomspace(min(top, 0.9e9), top, 31)])
    found = {}
    for board in ("a", "b", "b0", "d"):
        z, kept = program(board, hz, 40e-6)
        found[board] = (kept, *read(hz, z, board))
        if board == "a":
            loop = closed(hz, z)
    cells = " | ".join(f"{n}: {'-' if mhz is None else format(mhz, '.1f')} / {ph:.1f}" for n, mhz, ph in found.values())
    ratio = [f"{found[p][1] / found[q][1]:.3f}" if found[p][1] and found[q][1] else "-" for p, q in (("b", "b0"), ("d", "a"))]
    print(f"| {top / 1e6:.0f} | {cells} | {' | '.join(ratio)} | {loop[0]:.3f} mOhm, {loop[1]:.1f} pH |", flush=True)
sys.path.insert(0, str(fm.ROOT / "research" / "ref25d"))
from cavity import zcavity  # noqa: E402

hz = np.array([1e6, 1e8])
ports = [(x * 1e-3, y * 1e-3, 40e-6) for x, y in fm.PORTS["a"][:2]]
loop = closed(hz, zcavity(hz, 0.08, 0.05, fm.D, fm.ER, fm.TAND, ports, (fm.T,) * 2, (fm.SIGMA,) * 2))
print(f"series, a closed: {loop[0]:.3f} mOhm, {loop[1]:.1f} pH")
