"""Is the rail model of v0.4.0 the exact cavity of a homogenised board?  (explains cases c, d, f)

With the GND sheet impedance removed (variant_gnd0) the program is compared with cavity.zcavity of
the board that geometry.pair_planes describes: the whole power sheet over an ideal reference at
gap = sheet area / sum(overlap / distance), the capacitance spread over the whole sheet.
    c: 80 x 50 mm at 2 d (GND under half of it)
    d: 80 x 50 mm at d / 2 (both GND sheets taken as the return, each for half the current).  Only the
       loop readings mean something here: the program keeps the capacitance per GND sheet (the bare
       port sees one cavity, as it should), so the band rows against this cavity read 100 %.
    f: 80 x 50 mm at d A / (A - A_slot), no slot
Prints median / max of |Z - Zhomogenised| / |Zhomogenised| in percent per band, and the same against the exact answer.
"""
import sys
import numpy as np
import cases
sys.path.insert(0, cases.ROOT)
from cavity import zcavity
from mlplane import connect

f = cases.F
BANDS = [("0.1-10 MHz", 1e5, 1e7), ("10-100 MHz", 1e7, 1e8), ("0.1-1 GHz", 1e8, 1e9), ("1-3 GHz", 1e9, 3.01e9)]
area = 80 * 50
for name, gap, keep, exact_tag in [("c", 2 * cases.D, [0, 1, 2], "series"), ("d", cases.D / 2, [0, 1, 2, 3], "series"),
                                   ("f", cases.D * area / (area - 4 * 30), [0, 1, 2, 3], "ref")]:
    ports = [(x * 1e-3, y * 1e-3, cases.RADIUS) for _, x, y, _, _ in cases.CASES[name]["ports"]][: len(keep)]
    model = np.concatenate([zcavity(b, 0.08, 0.05, gap, cases.ER, cases.TAND, ports, (cases.T,) * 2, (cases.SIGMA,) * 2) for b in np.array_split(f, 6)])
    exact = np.load(f"{cases.ROOT}/out/{exact_tag}_{name}.npz")["z"][:, keep][:, :, keep]
    print(f"case {name}: homogenised gap {gap * 1e6:.1f} um")
    for tag in ("prog0_%s_adaptive", "prog_%s_adaptive"):
        z = np.load(f"{cases.ROOT}/out/{tag % name}.npz")["z"][:, keep][:, :, keep]
        for label, base in (("homogenised cavity", model), ("exact 2.5D", exact)):
            rel = 100 * abs(z - base) / abs(base)
            cells = " | ".join(f"{np.median(rel[(f >= lo) & (f < hi)]):.3g} / {rel[(f >= lo) & (f < hi)].max():.3g}" for _, lo, hi in BANDS)
            print(f"    {tag % name:18s} against {label:18s}: {cells}")
    w = 2 * np.pi * f
    k = int(np.argmin(abs(f - 1e7)))
    short = lambda z: connect(z, [0], loads=[(2, cases.SHORT)])[:, 0, 0]
    rows = [("exact 2.5D", exact), ("homogenised cavity", model)] + [(t % name, np.load(f"{cases.ROOT}/out/{t % name}.npz")["z"][:, keep][:, :, keep]) for t in ("prog0_%s_adaptive", "prog_%s_adaptive")]
    for label, z in rows:
        s = short(z)
        print(f"    P1 with P3 closed on 1 mohm, {label:18s}: L(10 MHz) {s[k].imag / w[k] * 1e12:7.2f} pH, R(100 kHz) {s[0].real * 1e3:6.3f} mohm")
