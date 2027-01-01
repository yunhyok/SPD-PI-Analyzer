"""Where in the band does the remaining error sit? python spec.py board[,..] [key=cur] [level=8] [passes=0,2,4,8]

Per pass: Frobenius error (stop rule's norm) maximum in three parts of the band, the character of the worst point
(peak / valley / slope of |Z11..| of the reference) and the error with the resonances taken out: the same maximum
over the points that are not within +-3 sweep steps (about 9 % in frequency) of an extremum of any |Zii| of the reference.
"""
import sys
import numpy as np
import ana, h

names = sys.argv[1].split(",")
key = sys.argv[2] if len(sys.argv) > 2 else "cur"
level = int(sys.argv[3]) if len(sys.argv) > 3 else 8
want = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [0, 2, 4, 8]
for name in names:
    d, r = ana.load_run(name, key)
    ref, rc, hz = ana.load_ref(name, level)
    z, cells = d[f"z_{r}"], d[f"cells_{r}"]
    near = np.zeros(len(hz), bool)
    for i in range(ref.shape[1]):
        for k, s, _ in ana.extrema(abs(ref[:, i, i])):
            near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True
    top = hz[-1]
    parts = {"<1% top": hz < 0.01 * top, "1-30% top": (hz >= 0.01 * top) & (hz < 0.3 * top), ">30% top": hz >= 0.3 * top}
    print(f"{name}: top {top/1e9:g} GHz, {near.sum()} of {len(hz)} sweep points near an extremum of a self impedance; reference {rc} cells")
    print("   p  cells | Frobenius error max %: " + "  ".join(f"{k:>9s}" for k in parts) + " | away from extrema  near extrema | median over band | worst at")
    for p in want:
        if p >= len(cells):
            continue
        e = 100 * np.linalg.norm(z[p] - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2))
        k = int(np.argmax(e))
        print(f"  {p:2d} {cells[p]:6d} |                        " + "  ".join(f"{e[m].max():9.3f}" for m in parts.values()) + f" | {e[~near].max():9.3f} {e[near].max() if near.any() else 0:12.3f} | {np.median(e):8.3f} | {hz[k]/1e6:.1f} MHz ({'near extremum' if near[k] else 'away'})")
