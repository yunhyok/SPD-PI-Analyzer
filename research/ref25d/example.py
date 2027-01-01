"""Smallest complete use of mlplane: GND / PWR / GND, a port, a decoupling branch, two stitching vias.

python example.py   (about 5 s)
"""
import numpy as np
import shapely
from mlplane import Board, connect

b = Board()
b.copper("GND1", 35e-6, 5.8e7)           # from the top: name, thickness m, conductivity S/m
b.dielectric(100e-6, 4.2, 0.02)          # thickness m, er, tan delta
b.copper("PWR", 35e-6, 5.8e7)
b.dielectric(200e-6, 4.2, 0.02)
b.copper("GND2", 35e-6, 5.8e7)
board = shapely.box(0, 0, 0.040, 0.030)  # any shapely polygon (holes allowed), metres
g1 = b.sheet("GND1", board)
pw = b.sheet("PWR", shapely.box(0.005, 0.005, 0.035, 0.025))
g2 = b.sheet("GND2", board.difference(shapely.box(0.018, 0.010, 0.020, 0.020)))  # a slot

b.port("IC", 0.010, 0.015, 150e-6, pw, g2)                                  # x, y, disc radius, + sheet, - sheet
b.port("PROBE", 0.030, 0.012, 150e-6, pw, g1)
b.branch(0.025, 0.020, 150e-6, pw, g2, lambda w: 5e-3 + 1j * w * 0.4e-9 + 1 / (1j * w * 1e-6))  # a capacitor
for x, y in [(0.003, 0.003), (0.037, 0.027)]:  # keep (ntheta / 2 pi + 0.6) h away from every outline
    b.branch(x, y, 150e-6, g1, g2, lambda w: 1e-3 + 1j * w * 50e-12)        # stitching vias as R-L
    # b.branch(x, y, 150e-6, g1, g2) would be an ideal tie

f = np.logspace(5, 9, 9)
info = {}
z = b.solve(f, h=0.5e-3, ntheta=24, mass="mixed", info=info)                 # (F, 2, 2) ohm
print(info)
for fk, zk in zip(f, z):
    print(f"{fk:10.3e} Hz  Z11 {abs(zk[0, 0]):.4e}  Z21 {abs(zk[1, 0]):.4e} ohm")
assert abs(z - z.transpose(0, 2, 1)).max() < 1e-9 * abs(z).max()            # reciprocity
print("IC with PROBE shorted:", abs(connect(z, [0], loads=[(1, 1e-6)])[:, 0, 0]))
