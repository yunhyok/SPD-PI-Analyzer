"""FastHenry (3D magneto-quasi-static, PEEC) against the plane-pair model on loop R and L.

Two 20 x 20 mm copper planes (35 um), centre planes 0.5 mm apart.  A source in series with a square
bar between the planes at A = (2.5, 10) mm, a second bar shorting the planes at B = (2.5 + s, 10) mm.
FastHenry gives Z = R + jwL of that loop at 100 kHz (currents uniform through the thickness).  The
bars, their contacts to the plane grid and the source are the same for every s, so the DIFFERENCE
between two distances s is the spreading R and L of the plane pair alone.  The plane-pair model
(cavity.zcavity, port B closed on a short) is evaluated with discs of the bar's size; its
differences do not depend on that radius either (checked below with two radii).

python fh_planes.py SEG [known]    SEG = cells along each edge of a plane (40, 80, ...); GAP=0.25 in the
environment changes the distance between the centre planes (mm, default 0.5)
"""
import os, subprocess, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from cavity import zcavity, MU0

FH = f"{HERE}/build/bin/fasthenry"
SIDE, GAP, T, SIGMA, BAR, F = 20.0, float(os.environ.get("GAP", 0.5)), 0.035, 5.8e7, 0.5, 1e5  # mm, S/m, Hz
A, STEPS = (2.5, 10.0), [2.5, 5.0, 10.0, 15.0]


def run(deck, name, extra=()):
    path = f"{HERE}/runs/{name}"
    os.makedirs(path, exist_ok=True)
    began = time.perf_counter()
    # an earlier, finished run of the same deck is kept
    kept = os.path.exists(f"{path}/Zc.mat") and open(f"{path}/in.inp").read() == deck and "j" in open(f"{path}/Zc.mat").read()
    if not kept:
        with open(f"{path}/in.inp", "w") as handle:
            handle.write(deck)
        done = subprocess.run([FH, *extra, "in.inp"], cwd=path, capture_output=True, text=True, timeout=900)
        with open(f"{path}/stdout.txt", "w") as handle:
            handle.write(done.stdout + done.stderr)
    rows = [line for line in open(f"{path}/Zc.mat") if "j" in line]
    re, im = rows[-1].replace("j", "").split()[:2]
    return complex(float(re), float(im)), time.perf_counter() - began


def planes(seg, s):
    bx = A[0] + s
    return f"""* plane pair, port at A, short at B, s = {s} mm
.units mm
.default sigma={SIGMA * 1e-3}
g1 x1=0 y1=0 z1={GAP} x2={SIDE} y2=0 z2={GAP} x3={SIDE} y3={SIDE} z3={GAP} thick={T} seg1={seg} seg2={seg}
+ na1 ({A[0]},{A[1]},{GAP})
+ nb1 ({bx},{A[1]},{GAP})
g2 x1=0 y1=0 z1=0 x2={SIDE} y2=0 z2=0 x3={SIDE} y3={SIDE} z3=0 thick={T} seg1={seg} seg2={seg}
+ na2 ({A[0]},{A[1]},0)
+ nb2 ({bx},{A[1]},0)
nat x={A[0]} y={A[1]} z={GAP}
nab x={A[0]} y={A[1]} z=0
nbt x={bx} y={A[1]} z={GAP}
nbb x={bx} y={A[1]} z=0
ea nat nab w={BAR} h={BAR}
eb nbt nbb w={BAR} h={BAR}
.equiv nab na2
.equiv nbt nb1
.equiv nbb nb2
.external na1 nat
.freq fmin={F} fmax={F} ndec=1
.end
"""


if len(sys.argv) > 2:
    # Known answer: two parallel round-ish wires are awkward in FastHenry, a single straight bar is
    # not: partial self-inductance of a 10 x 1 x 1 mm bar at low frequency (uniform current),
    # Grover / Ruehli: L = 2e-7 l [ln(2 l / (w + t)) + 0.5 + 0.2235 (w + t) / l].
    deck = """* one bar\n.units mm\n.default sigma=5.8e4 nwinc=1 nhinc=1\nn1 x=0 y=0 z=0\nn2 x=10 y=0 z=0\ne1 n1 n2 w=1 h=1\n.external n1 n2\n.freq fmin=1 fmax=1 ndec=1\n.end\n"""
    z, took = run(deck, "bar")
    l, w, t = 10e-3, 1e-3, 1e-3
    want = 2e-7 * l * (np.log(2 * l / (w + t)) + 0.5 + 0.2235 * (w + t) / l)
    print(f"bar 10 x 1 x 1 mm: FastHenry L = {z.imag / (2 * np.pi) * 1e9:.4f} nH, R = {z.real * 1e6:.3f} uohm; "
          f"Grover formula {want * 1e9:.4f} nH, rho l / A = {l / (5.8e7 * w * t) * 1e6:.3f} uohm")
    # Two long parallel bars as a loop: L per length of a two-wire line is not exact for bars either,
    # so the second known answer is the wide parallel-plate line: L = mu0 d l / w for w >> d.
    sys.exit()

seg = int(sys.argv[1])
d = GAP - T  # dielectric between the faces
rows = []
for s in STEPS:
    z, took = run(planes(seg, s), f"planes_{seg}_{s}_{GAP}")
    model = []
    for radius in (0.25e-3, 0.35e-3):
        ports = [(A[0] * 1e-3, A[1] * 1e-3, radius), ((A[0] + s) * 1e-3, A[1] * 1e-3, radius)]
        zc = zcavity([F], SIDE * 1e-3, SIDE * 1e-3, d * 1e-3, 1.0, 0.0, ports, (T * 1e-3,) * 2, (SIGMA,) * 2)[0]
        model.append(zc[0, 0] - zc[0, 1] ** 2 / zc[1, 1])
    rows.append((s, z, model, took))
    print(f"seg {seg} s {s:5.1f} mm: FastHenry R {z.real * 1e3:.4f} mohm L {z.imag / (2 * np.pi * F) * 1e9:.4f} nH ({took:.0f} s) | "
          f"plane pair, discs 0.25 mm: R {model[0].real * 1e3:.4f} L {model[0].imag / (2 * np.pi * F) * 1e9:.4f}; "
          f"0.35 mm: R {model[1].real * 1e3:.4f} L {model[1].imag / (2 * np.pi * F) * 1e9:.4f}", flush=True)
print(f"gap {GAP} mm between the centre planes; differences to the nearest distance (what the planes alone add):")
s0, z0, m0, _ = rows[0]
for s, z, model, _ in rows[1:]:
    dz, dm, dn = z - z0, model[0] - m0[0], model[1] - m0[1]
    w = 2 * np.pi * F
    print(f"seg {seg} s {s0} -> {s:4.1f} mm: dR FastHenry {dz.real * 1e3:.4f} mohm, plane pair {dm.real * 1e3:.4f} ({dn.real * 1e3:.4f}), ratio {dz.real / dm.real:.4f} | "
          f"dL FastHenry {dz.imag / w * 1e12:.2f} pH, plane pair {dm.imag / w * 1e12:.2f} ({dn.imag / w * 1e12:.2f}), ratio {dz.imag / dm.imag:.4f}; "
          f"infinite planes, mu0 (d + 2t/3) / pi ln(s / s0) = {MU0 * (d + 2 * T / 3) * 1e-3 / np.pi * np.log(s / s0) * 1e12:.2f} pH")
