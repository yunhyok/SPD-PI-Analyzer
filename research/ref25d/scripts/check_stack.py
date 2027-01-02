"""mlplane against cavity.zstack entry by entry on a three-sheet stack (two coupled cavities).

python check_stack.py: 20 x 12 mm, sheets 18/35/18 um, gaps 0.1 mm (er 4, tand 0.02) and 0.2 mm (er 3.5,
tand 0.01), ports between sheets 0-1 (spot 0), 1-2 (spot 1), 0-2 (spot 2) and 2-1 (spot 0), radius 0.1 mm.
Prints the maximum over the entries of |Z - Zseries| / |Zseries| per frequency, for three meshes, with and
without the deflation of the conductor potentials.
"""
import sys, time
import numpy as np, shapely
sys.path.insert(0, __file__.rsplit("/", 2)[0])
from mlplane import Board
from cavity import zstack

np.set_printoptions(linewidth=220, formatter={"float": lambda v: f"{v:.2e}"})
f = np.array([1e3, 1e4, 1e5, 1e6, 3e7, 1e8, 6e8, 1.5e9, 3e9])
box = shapely.box(0, 0, 0.02, 0.012)
spots = [(0.005, 0.004), (0.014, 0.008), (0.010, 0.005)]
stack = [(18e-6, 5.8e7), (35e-6, 5.8e7), (18e-6, 5.8e7)]
gaps = [(1e-4, 4.0, 0.02), (2e-4, 3.5, 0.01)]
ends = [(0, 1), (1, 2), (0, 2), (2, 1)]
where = spots + [spots[0]]
exact = zstack(f, 0.02, 0.012, stack, gaps, [(x, y, 1e-4, *e) for (x, y), e in zip(where, ends)])
print("frequencies, Hz:", f)
print("|Z series| of the cross-cavity entry (0-1 at spot 0 to 1-2 at spot 1):", abs(exact[:, 0, 1]))
for h, nt, deflate in [(4e-4, 16, False), (4e-4, 16, True), (2e-4, 32, True), (1.4e-4, 48, True)]:
    b = Board()
    for n, (t, sigma) in enumerate(stack):
        if n:
            b.dielectric(*gaps[n - 1])
        b.copper(f"L{n}", t, sigma)
    sheets = [b.sheet(f"L{n}", box) for n in range(3)]
    for n, ((x, y), (plus, minus)) in enumerate(zip(where, ends)):
        b.port(f"P{n + 1}", x, y, 1e-4, sheets[plus], sheets[minus])
    info, t0 = {}, time.perf_counter()
    z = b.solve(f, h, ntheta=nt, mass="mixed", info=info, deflate=deflate)
    rel = abs(z - exact) / abs(exact)
    print(f"h {h * 1e3:.2f} mm, ring {nt}, deflate {deflate}: {info['nodes']} nodes, {info['unknowns']} unknowns, "
          f"{info['deflated']} deflated, {(time.perf_counter() - t0) / len(f):.2f} s a frequency")
    print("    all entries:", rel.max((1, 2)))
    print("    cross-cavity:", rel[:, 0, 1])

# The converged 0.1 % that is left on the cross-cavity entry is not a mesh error: the series has ring
# ports that other currents pass through, the mesh has equipotential discs.  It falls as radius^2.
print("\nradius of the discs against the cross-cavity difference at 100 kHz, 10 MHz, 100 MHz (h 0.4 mm, ring 16)")
f = np.array([1e5, 1e7, 1e8])
for r in (2e-4, 1e-4, 5e-5, 2.5e-5):
    out = []
    for ends_, where_ in (([(0, 1), (1, 2)], spots[:2]), (ends, where)):
        b = Board()
        for n, (t, sigma) in enumerate(stack):
            if n:
                b.dielectric(*gaps[n - 1])
            b.copper(f"L{n}", t, sigma)
        sheets = [b.sheet(f"L{n}", box) for n in range(3)]
        for n, ((x, y), (plus, minus)) in enumerate(zip(where_, ends_)):
            b.port(f"P{n + 1}", x, y, r, sheets[plus], sheets[minus])
        z = b.solve(f, 4e-4, ntheta=16, mass="mixed")
        exact = zstack(f, 0.02, 0.012, stack, gaps, [(x, y, r, *e) for (x, y), e in zip(where_, ends_)])
        out.append((abs(z - exact) / abs(exact))[:, 0, 1])
    print(f"    r {r * 1e6:5.0f} um: two ports only {out[0]}, with the two other ports {out[1]}")
