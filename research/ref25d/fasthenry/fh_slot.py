"""A slot in one plane of a pair: FastHenry (3D quasi-static) against the 2.5D model, in which the
copper of the other plane over the slot is dead (no current crosses the slot).

Two 20 x 20 mm planes, 35 um, centre planes GAP apart (default 0.125 mm).  The lower plane has a slot
1 x 12 mm (x 9.5..10.5, y 4..16 mm).  Source bar at A = (5, 10), shorting bar at B.  As in
fh_planes.py only the DIFFERENCE between two places of B is compared: B0 = (7.5, 10) on the side of A,
B1 = (15, 10) across the slot.

  inductive limit: FastHenry with 1000 x the conductivity of copper at 100 kHz (w L = 90 R, current
                   uniform through the thickness by construction) against mlplane without conductor
                   loss at the distance d + 2 t / 3 that uniform sheets have
  resistive limit: FastHenry with copper at 1 kHz against mlplane with copper at 1 kHz

python fh_slot.py SEG          (cells along an edge: 80 gives 4 cells across the slot)
python fh_slot.py SEG sweep    copper in both tools, 100 Hz .. 10 MHz: where the 2.5D model (currents of
                               facing sheets equal and opposite) takes over from sheets conducting on their own
"""
import os, subprocess, sys, time
import numpy as np, shapely
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from mlplane import Board, MU0

FH = f"{HERE}/build/bin/fasthenry"
SIDE, GAP, T, SIGMA, BAR = 20.0, float(os.environ.get("GAP", 0.125)), 0.035, 5.8e7, 0.5
A, PLACES, SLOT = (5.0, 10.0), [(7.5, 10.0), (15.0, 10.0)], (9.5, 4.0, 10.5, 16.0)


def fasthenry(seg, b, sigma, f, slot):
    """Loop impedance seen at A with the planes shorted at b (same deck and reader as fh_planes.py)."""
    hole = f"+ hole rect ({SLOT[0]},{SLOT[1]},0,{SLOT[2]},{SLOT[3]},0)\n" if slot else ""
    deck = f"""* plane pair, slot in the lower plane: {slot}
.units mm
.default sigma={sigma * 1e-3}
g1 x1=0 y1=0 z1={GAP} x2={SIDE} y2=0 z2={GAP} x3={SIDE} y3={SIDE} z3={GAP} thick={T} seg1={seg} seg2={seg}
+ na1 ({A[0]},{A[1]},{GAP})
+ nb1 ({b[0]},{b[1]},{GAP})
g2 x1=0 y1=0 z1=0 x2={SIDE} y2=0 z2=0 x3={SIDE} y3={SIDE} z3=0 thick={T} seg1={seg} seg2={seg}
+ na2 ({A[0]},{A[1]},0)
+ nb2 ({b[0]},{b[1]},0)
{hole}nat x={A[0]} y={A[1]} z={GAP}
nab x={A[0]} y={A[1]} z=0
nbt x={b[0]} y={b[1]} z={GAP}
nbb x={b[0]} y={b[1]} z=0
ea nat nab w={BAR} h={BAR}
eb nbt nbb w={BAR} h={BAR}
.equiv nab na2
.equiv nbt nb1
.equiv nbb nb2
.external na1 nat
.freq fmin={f} fmax={f} ndec=1
.end
"""
    path = f"{HERE}/runs/slot_{seg}_{b[0]}_{sigma:.0e}_{f:.0e}_{int(slot)}_{GAP}"
    os.makedirs(path, exist_ok=True)
    kept = os.path.exists(f"{path}/Zc.mat") and open(f"{path}/in.inp").read() == deck and "j" in open(f"{path}/Zc.mat").read()
    if not kept:
        with open(f"{path}/in.inp", "w") as handle:
            handle.write(deck)
        done = subprocess.run([FH, "in.inp"], cwd=path, capture_output=True, text=True, timeout=900)
        with open(f"{path}/stdout.txt", "w") as handle:
            handle.write(done.stdout + done.stderr)
    re, im = [line for line in open(f"{path}/Zc.mat") if "j" in line][-1].replace("j", "").split()[:2]
    return complex(float(re), float(im))


def planes(b, f, slot, lossless):
    """The same loop in the 2.5D model: the short is an ideal tie inside the mesh."""
    board = Board()
    d = (GAP - T) * 1e-3
    board.copper("U", T * 1e-3, SIGMA)
    board.dielectric(d + 2 * T * 1e-3 / 3 if lossless else d, 1.0, 0.0)
    board.copper("L", T * 1e-3, SIGMA)
    full = shapely.box(0, 0, SIDE * 1e-3, SIDE * 1e-3)
    cut = shapely.box(*(v * 1e-3 for v in SLOT))
    up, low = board.sheet("U", full), board.sheet("L", full.difference(cut) if slot else full)
    board.port("A", A[0] * 1e-3, A[1] * 1e-3, 0.25e-3, up, low)
    board.branch(b[0] * 1e-3, b[1] * 1e-3, 0.25e-3, up, low)
    return board.solve([f], 0.25e-3, ntheta=16, mass="mixed", surface="none" if lossless else "coupled")[0, 0, 0]


seg = int(sys.argv[1])
if sys.argv[2:] == ["sweep"]:
    print(f"gap {GAP} mm, FastHenry {seg} cells an edge, copper in both, slot in the lower plane; value at B1 minus value at B0")
    for f in (1e2, 1e3, 1e4, 1e5, 1e6, 1e7):
        fh = [fasthenry(seg, b, SIGMA, f, True) for b in PLACES]
        ml = [planes(b, f, True, False) for b in PLACES]
        w = 2 * np.pi * f
        print(f"{f:8.0e} Hz: dR FastHenry {(fh[1] - fh[0]).real * 1e3:.4f} mohm, 2.5D {(ml[1] - ml[0]).real * 1e3:.4f} mohm, ratio {(fh[1] - fh[0]).real / (ml[1] - ml[0]).real:.4f} | "
              f"dL FastHenry {(fh[1] - fh[0]).imag / w * 1e12:8.2f} pH, 2.5D {(ml[1] - ml[0]).imag / w * 1e12:8.2f} pH, ratio {(fh[1] - fh[0]).imag / (ml[1] - ml[0]).imag:.4f}", flush=True)
    sys.exit()
print(f"gap {GAP} mm, FastHenry {seg} cells an edge; B0 = {PLACES[0]}, B1 = {PLACES[1]} mm; value at B1 minus value at B0")
for slot in (False, True):
    began = time.perf_counter()
    fl = [fasthenry(seg, b, SIGMA * 1e3, 1e5, slot) for b in PLACES]
    fr = [fasthenry(seg, b, SIGMA, 1e3, slot) for b in PLACES]
    ml = [planes(b, 1e5, slot, True) for b in PLACES]
    mr = [planes(b, 1e3, slot, False) for b in PLACES]
    w = 2 * np.pi * 1e5
    dl_f, dl_m = (fl[1] - fl[0]).imag / w * 1e12, (ml[1] - ml[0]).imag / w * 1e12
    dr_f, dr_m = (fr[1] - fr[0]).real * 1e3, (mr[1] - mr[0]).real * 1e3
    print(f"slot {str(slot):5s}: dL FastHenry {dl_f:8.2f} pH, 2.5D {dl_m:8.2f} pH, ratio {dl_f / dl_m:.4f} | "
          f"dR FastHenry {dr_f:.4f} mohm, 2.5D {dr_m:.4f} mohm, ratio {dr_f / dr_m:.4f}   ({time.perf_counter() - began:.0f} s)", flush=True)
