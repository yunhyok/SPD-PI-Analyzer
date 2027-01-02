"""Mesh convergence of mlplane against the analytic series on the 80 x 50 mm plate of case (a)."""
import sys, time
import numpy as np, shapely
sys.path.insert(0, __file__.rsplit("/", 2)[0])
from cavity import zcavity, zcavity_double
from mlplane import Board, connect

A, B, D, ER, TAND, T, SIG, R = 0.08, 0.05, 1e-4, 4.0, 0.02, 18e-6, 5.8e7, 40e-6
SPOTS = [(0.008, 0.012), (0.060, 0.038), (0.030, 0.020)]
f = np.logspace(5, np.log10(3e9), 46)
exact = zcavity(f, A, B, D, ER, TAND, [(x, y, R) for x, y in SPOTS], (T, T), (SIG, SIG))

# the double series confirms the single sum for a fat port (the 40 um port would need 1e9 modes)
fat = [(x, y, 1e-3) for x, y in SPOTS[:2]]
one, two = (g(f[[0, 20, 45]], A, B, D, ER, TAND, fat, (T, T), (SIG, SIG)) for g in (zcavity, zcavity_double))
print("series check, 1 mm ports, single sum against 1500 x 750 double series:", (abs(one - two) / abs(two)).max((1, 2)))
big = zcavity_double(f[[45]], A, B, D, ER, TAND, fat, (T, T), (SIG, SIG), modes=(3000, 1875))
print("   same at 3 GHz with 3000 x 1875 modes:", (abs(one[2:] - big) / abs(big)).max())


def run(h, ntheta, mass, surface="coupled"):
    b = Board()
    b.copper("A", T, SIG); b.dielectric(D, ER, TAND); b.copper("B", T, SIG)
    top, bottom = b.sheet("A", shapely.box(0, 0, A, B)), b.sheet("B", shapely.box(0, 0, A, B))
    for n, (x, y) in enumerate(SPOTS):
        b.port(f"P{n+1}", x, y, R, top, bottom)
    info = {}
    began = time.perf_counter()
    z = b.solve(f, h, ntheta, mass, surface, info=info)
    return z, info, (time.perf_counter() - began) / len(f)


def errors(z):
    rel = abs(z - exact) / abs(exact)
    short = lambda q: connect(q, [0, 1], loads=[(2, 1e-3)])
    lo = abs(short(z) - short(exact)) / abs(short(exact))
    self_, trans = rel[:, [0, 1, 2], [0, 1, 2]], rel[:, [0, 0, 1], [1, 2, 2]]
    band = lambda v, a, b: 100 * v[(f >= a) & (f < b)].max()
    return [band(self_, 1e5, 1e8), band(self_, 1e8, 1e9), band(self_, 1e9, 3.1e9), band(trans, 1e9, 3.1e9),
            band(lo[:, [0, 1], [0, 1]], 1e5, 1e8), band(lo[:, [0, 1], [0, 1]], 1e8, 3.1e9), band(lo[:, 0, 1], 1e5, 3.1e9)]


print("\nmax relative difference to the series, percent (46 log points 100 kHz - 3 GHz)")
print("bare 3-port: self <100M | self 0.1-1G | self 1-3G | transfer 1-3G || port 3 closed on 1 mohm: self <100M | self >100M | transfer all")
print(f"{'h mm':>5} {'ring':>4} {'mass':>10} {'nodes':>6} {'s/freq':>6} | " + " ".join(f"{c:>8}" for c in "bs_lo bs_mid bs_hi bt_hi ls_lo ls_hi lt_all".split()))
ROWS = {"coarse": [(1.0, 16, "consistent"), (1.0, 32, "consistent"), (0.5, 16, "consistent"), (0.5, 32, "consistent"),
                   (0.5, 32, "lumped"), (0.5, 32, "mixed")],
        "fine": [(0.35, 32, "mixed"), (0.35, 48, "mixed")]}[sys.argv[1]]
for h, ntheta, mass in ROWS:
    z, info, per = run(h * 1e-3, ntheta, mass)
    print(f"{h:5.2f} {ntheta:4d} {mass:>10} {info['nodes']:6d} {per:6.2f} | " + " ".join(f"{e:8.3f}" for e in errors(z)), flush=True)
z, info, per = run(1e-3, 16, "consistent", "decoupled")
print("decoupled surface impedance, h 1.0, ring 16 (one cavity: must equal the first coupled row):", " ".join(f"{e:8.3f}" for e in errors(z)))
