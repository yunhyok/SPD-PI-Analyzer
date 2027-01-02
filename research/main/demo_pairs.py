"""Why candidate D (pairing beyond the next layer) moves the built-in example near 1 GHz, and which side is right.

    python research/main/demo_pairs.py TREE_D TREE_F > research/main/demo_pairs.txt

TREE_D and TREE_F are v0.4.0 with research/multilayer/patches/variant_d.diff and variant_f.diff applied.  Part 1 runs examples/demo.spd with the
sheet pairs that D adds switched on one at a time (none = v0.4.0).  Part 2 keeps only the four planes of the
example (no void, vias, capacitors; GND sheets not joined; each port between the two sheets it faces at one
place) and compares v0.4.0, D and F with the exact 2.5D solution of research/multilayer/exact25d.py.
"""

import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TREE = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(TREE), str(ROOT / "research" / "multilayer")]
import boards  # noqa: E402  (SPD text of a board dict)
from exact25d import REQ, Model  # noqa: E402
from pi_analyzer import api, geometry  # noqa: E402

AREA = "                area = region.area * first.fill * second.fill\n"
SOURCE = (TREE / "pi_analyzer" / "geometry.py").read_text(encoding="utf-8")
assert SOURCE.count(AREA) == 1 and "difference(hidden)" in SOURCE, "TREE must carry variant_d.diff"
SOURCE_F = (Path(sys.argv[2]) / "pi_analyzer" / "geometry.py").read_text(encoding="utf-8")
assert "candidate F" in SOURCE_F, "TREE_F must carry variant_f.diff"
added = {}


def program(path, hz, keep, source=None):
    """`keep(net, net)` tells which pairs of layers that are not neighbours stay; neighbours always do. `source` replaces geometry.py."""

    def chosen(u, top, v, bottom, ordered, area, distance):
        if ordered.index(bottom) - ordered.index(top) == 1:
            return True
        added[u, top.removeprefix("Signal$"), v, bottom.removeprefix("Signal$")] = area * 1e6, distance * 1e6
        return keep(u, v)

    test = "                if not _chosen(u, top, v, bottom, ordered, region.area, distance):\n                    continue\n"
    geometry._chosen = chosen
    exec(compile(source or SOURCE.replace(AREA, test + AREA), "geometry.py", "exec"), geometry.__dict__)
    for name, module in list(sys.modules.items()):  # modules that imported names from geometry
        if name.startswith("pi_analyzer.") and module is not geometry:
            for key, value in list(vars(module).items()):
                if callable(value) and getattr(value, "__module__", None) == "pi_analyzer.geometry" and key in geometry.__dict__:
                    setattr(module, key, geometry.__dict__[key])
    return np.asarray(api.analyze(str(path), hz, backend="cpu", workers=1, mesh="adaptive").z)


print("1. examples/demo.spd, adaptive, sweep to 1 GHz; largest |Z33| above 600 MHz and |Z33| at 1 GHz")
hz = np.unique(np.r_[np.geomspace(1e4, 2e8, 40), np.geomspace(2e8, 1e9, 801)])
for name, keep in {
    "v0.4.0": lambda u, v: False,
    "+ GND L2 - VIO L4": lambda u, v: "VIO" in (u, v),
    "+ GND L2 - GND Bottom": lambda u, v: u == v,
    "+ VCORE L3 - GND Bottom": lambda u, v: "VCORE" in (u, v),
    "D, all three": lambda u, v: True,
}.items():
    size = abs(program(ROOT / "examples" / "demo.spd", hz, keep)[:, 2, 2])
    k = int(np.argmax(np.where(hz > 6e8, size, 0)))
    print(f"   {name:24s} {hz[k] / 1e6:6.0f} MHz {size[k]:7.1f} ohm   {size[-1]:7.3f} ohm", flush=True)
print("   pairs added by D:", "; ".join(f"{u} {a} - {v} {b} {s:.2f} mm2 at {d:.0f} um" for (u, a, v, b), (s, d) in added.items()))

H = 40e-6 / REQ  # a lattice node is a land of 40 um, the program's default
at = lambda *mm: tuple(round(v * 1e-3 / H) * H for v in mm)  # noqa: E731
planes = dict(
    layers=[("L2", 18e-6), ("L3", 18e-6), ("L4", 18e-6), ("Bottom", 35e-6)],
    gaps=[75e-6, 450e-6, 90e-6],
    er=4.1,
    tand=0.014,
    sheets=[
        ("G", 0, [at(0, 0, 40, 26)], []),
        ("V", 1, [at(1, 1, 39, 25)], []),
        ("I", 2, [at(1, 4, 34, 22)], []),
        ("G", 3, [at(0, 0, 40, 26)], []),
    ],
    ports=[(*at(7, 12), 1, 0), (*at(32, 15), 1, 0), (*at(20, 13), 2, 3)],
)
hz = np.unique(np.r_[1e5, 1e6, 1e7, 1e8, np.geomspace(5.5e8, 1.1e9, 60), 1.5e9])
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder) / "planes.spd"
    path.write_text(boards.spd(planes), encoding="ascii")
    results = {
        "exact 2.5D": Model(planes, H).solve(hz),
        "v0.4.0": program(path, hz, lambda u, v: False),
        "D": program(path, hz, lambda u, v: True),
        "F": program(path, hz, None, SOURCE_F),
    }
print("\n2. the four planes alone, sweep to 1.5 GHz; per port: capacitance (pF, 100 kHz), error of |Zii| at 10 MHz, inductance (pH, 100 MHz), first minimum (MHz)")
exact = results["exact 2.5D"]
band = np.flatnonzero((hz >= 5.5e8) & (hz <= 1.1e9))
for name, z in results.items():
    cells = []
    for p in range(3):
        k = int(np.argmin(abs(z[band, p, p])))
        assert 0 < k < len(band) - 1
        error = 100 * (abs(z[2, p, p]) / abs(exact[2, p, p]) - 1)
        c = -1 / (2 * np.pi * hz[0] * z[0, p, p].imag)
        w = 2 * np.pi * hz[3]
        cells.append(f"P{p + 1} {1e12 * c:.1f}, {error:+.2f} %, {1e12 * (z[3, p, p].imag + 1 / (w * c)) / w:.1f}, {hz[band[k]] / 1e6:.0f}")
    print(f"   {name:11s} {' | '.join(cells)}")
