"""The program against FastHenry (3-D, quasi-static, unrelated public code) on one plane pair.

    python research/main/fastpair.py TREE [LABEL] > research/main/fastpair.txt

Two 20 x 20 mm sheets of 35 um copper, 0.125 or 0.5 mm between their centres, port between the sheets at
(2.5, 10) mm, shorted at (2.5 + s, 10) mm.  Only the change of the loop from s = 2.5 mm to s = 5, 10, 15 mm is
compared: the vertical bars and the contacts are the same in both loops and drop out.  The FastHenry numbers are
the 80-cell runs of research/ref25d/fasthenry/results.txt at 100 kHz, the plane pair is the exact 2.5D series of
the same file.  The last lines repeat one loop with other top frequencies of the sweep.
"""

import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TREE = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(TREE), str(ROOT / "research" / "ref3d")]
from pi_analyzer.api import analyze  # noqa: E402
from spd import to_spd  # noqa: E402

COPPER = 0.035
FASTHENRY = {  # gap mm: {s mm: (mOhm, pH)}
    0.125: {5.0: (0.2517, 36.23), 10.0: (0.5658, 81.33), 15.0: (0.8549, 122.52)},
    0.5: {5.0: (0.2518, 153.61), 10.0: (0.5660, 343.58), 15.0: (0.8553, 514.60)},
}
PAIR = {
    0.125: {5.0: (0.2529, 36.55), 10.0: (0.5693, 82.29), 15.0: (0.8634, 124.81)},
    0.5: {5.0: (0.2529, 157.49), 10.0: (0.5693, 354.59), 15.0: (0.8634, 537.76)},
}


def loop(folder, gap, s, hz):
    """Loop impedance seen from the first port with the second one shorted."""
    sheet = [("box", 0, 0, 20, 20)]
    port = {"kind": "column", "y": 10.0, "r": 0.04, "from": "P", "to": "G"}
    board = {
        "name": "pair", "er": 4.0, "tand": 0.0, "gaps": [gap - COPPER],
        "layers": [{"name": "P", "net": "VDD", "copper": sheet}, {"name": "G", "net": "GND", "copper": sheet}],
        "ports": [port | {"x": 2.5}, port | {"x": 2.5 + s}],
    }  # fmt: skip
    path = Path(folder) / f"pair_{gap}_{s}.spd"
    path.write_text(to_spd(board, 5.8e7, "35u"), encoding="ascii")
    z = analyze(path, hz, backend="cpu", workers=1, mesh="adaptive").z
    return z[:, 0, 0] - z[:, 0, 1] * z[:, 1, 0] / z[:, 1, 1]


with tempfile.TemporaryDirectory() as folder:
    print(f"{sys.argv[2] if len(sys.argv) > 2 else TREE.name}: change of the loop from s = 2.5 mm, 100 kHz, mesh adaptive")
    print("| gap (mm) | s (mm) | R (mOhm) | FastHenry | 2.5D pair | R / FastHenry | L (pH) | FastHenry | 2.5D pair | L / FastHenry |")
    hz = np.array([1e5, 1e6, 1e7])
    for gap in FASTHENRY:
        start = loop(folder, gap, 2.5, hz)
        for s, (r, henry) in FASTHENRY[gap].items():
            change = loop(folder, gap, s, hz)[0] - start[0]
            ohm, pico = change.real * 1e3, change.imag / (2 * np.pi * hz[0]) * 1e12
            print(f"| {gap} | {s:.0f} | {ohm:.4f} | {r:.4f} | {PAIR[gap][s][0]:.4f} | {ohm / r:.3f} | {pico:.2f} | {henry:.2f} | {PAIR[gap][s][1]:.2f} | {pico / henry:.3f} |", flush=True)
    print("top frequency of the sweep, gap 0.125 mm, s = 15 mm: R at 100 kHz, L at 10 MHz (2.5D series 2.1806 mOhm, 305.36 pH)")
    for top in (1e7, 1e9, 3e9, 1e10):
        hz = np.unique(np.r_[1e5, 1e6, 1e7, np.geomspace(1e7, top, 12)])
        z = loop(folder, 0.125, 15.0, hz)
        k = int(np.searchsorted(hz, 1e7))
        print(f"   {top / 1e9:5g} GHz  {z[0].real * 1e3:.4f} mOhm  {z[k].imag / (2 * np.pi * hz[k]) * 1e12:.2f} pH", flush=True)
