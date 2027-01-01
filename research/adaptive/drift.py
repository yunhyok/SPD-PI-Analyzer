"""Does the port impedance converge under uniform refinement, or drift like log h? python drift.py board[,..]

u_scale runs: start pitch times 2^(-k/4), k = 0..8 (new contact rule, no indicator). Printed per board and port:
Im Z / (2 pi f) in pH at the lowest frequency where the plane is inductive (0.3 % of the top, about 10 MHz at 3 GHz)
and Re Z at the lowest sweep point, per level, then the deep references (pitch/2, /4, /8 + 4 indicator passes).
"""
import sys
import numpy as np
import ana, h
for name in sys.argv[1].split(","):
    d, r = ana.load_run(name, "u_scale")
    hz = d["hz"]
    k = int(np.argmin(abs(hz - 0.003 * hz[-1])))
    z, cells = d[f"z_{r}"], d[f"cells_{r}"]
    n = z.shape[2]
    print(f"{name}: at {hz[k]/1e6:.2f} MHz, L = Im Zii / w [pH] per port, and R = Re Zii at {hz[0]/1e3:.0f} kHz [mOhm]")
    for p in range(len(cells)):
        L = np.diag(z[p, k]).imag / (2 * np.pi * hz[k]) * 1e12
        R = np.diag(z[p, 0]).real * 1e3
        print(f"   uniform pitch x{2 ** (-p / 4):.3f} cells {cells[p]:6d}  L " + " ".join(f"{v:9.3f}" for v in L) + "   R " + " ".join(f"{v:8.4f}" for v in R))
    for lv in (2, 4, 8, 16):
        try:
            ref, rc, rhz = ana.load_ref(name, lv)
        except FileNotFoundError:
            continue
        kk = int(np.argmin(abs(rhz - hz[k])))
        L = np.diag(ref[kk]).imag / (2 * np.pi * rhz[kk]) * 1e12
        R = np.diag(ref[0]).real * 1e3
        print(f"   reference pitch/{lv:<2d} +4 passes cells {rc:6d}  L " + " ".join(f"{v:9.3f}" for v in L) + "   R " + " ".join(f"{v:8.4f}" for v in R))
