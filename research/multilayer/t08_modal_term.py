"""Case (i): what the deviation of v0.4.0 from the exact 2.5D solution is made of.

Claim (REPORT.md section 3): with m kept modes the GND sheet receives the return current of a rail
contact as the smooth pattern of those modes, while the negative pin takes it out at a point, so

    Z_v0.4.0 - Z_exact = Z_G(w) * Gres(p, q),   Gres = K^+ with the kept modes removed  [squares]
    Z_G = (1 / (sigma t)) u coth(u) + j w mu0 gap / 2,  u = sqrt(j w mu0 sigma) t       [ohm / square]

Z_G is the GND sheet law of mesh.planar (share = 1).  Gres is computed here from the lattice modes
alone (no package code) and compared with (Z_v0.4.0 - Z_exact) / Z_G measured over frequency.

python t08_modal_term.py  ->  out/t08_modal_term.txt   (reads out/t02_case_i.npz, out/proto_i.npz)
"""
import numpy as np

import cases
import lattice

MU, SIGMA = 4e-7 * np.pi, 5.8e7


def z_gnd(hz, gap, t=cases.T):
    w = 2 * np.pi * hz
    u = np.sqrt(1j * w * MU * SIGMA) * t
    return u / np.tanh(u) / (SIGMA * t) + 1j * w * MU * gap / 2


if __name__ == "__main__":
    out = open("out/t08_modal_term.txt", "w")

    def say(*a):
        print(*a)
        print(*a, file=out, flush=True)

    f = lattice.phi([cases.P1, cases.P2])
    full = lattice.static(f)
    say("lattice prediction, squares (port 1 self, port 2 self, transfer):")
    say(f"  K^+ (all modes but the constant)      {full[0, 0]:.4f} {full[1, 1]:.4f} {full[0, 1]:+.4f}")
    for count in (2, 4, 6, 20, 64):
        kept = lattice.static(f, lattice.lowest(count))
        res = full - kept
        say(f"  kept {count:2d} modes: kept part {kept[0, 0]:.4f} {kept[1, 1]:.4f} {kept[0, 1]:+.4f}   Gres {res[0, 0]:.4f} {res[1, 1]:.4f} {res[0, 1]:+.4f}")
    res = full - lattice.static(f, lattice.lowest(4))

    d = np.load("out/t02_case_i.npz")
    hz = d["hz"]
    band = (hz > 6e6) & (hz < 7.6e8)
    say("\nmeasured (Z - Z_exact) / Z_G, 6 MHz - 760 MHz: median, and largest deviation from the median")
    for gap in ("0.0001", "5e-05", "0.0004"):
        zg = z_gnd(hz, float(gap))[band]
        for mesh in ("adaptive", "uniform"):
            x = (d[f"{mesh}_{gap}"] - d[f"ref_{gap}"])[band] / zg[:, None, None]
            med = np.median(x.real, axis=0) + 1j * np.median(x.imag, axis=0)
            spread = abs(x - med).max(axis=0)
            say(
                f"  gap {float(gap) * 1e3:4.2f} mm v0.4.0 {mesh:8s}: 11 {med[0, 0]:.4f} (+-{spread[0, 0]:.4f})  22 {med[1, 1]:.4f} (+-{spread[1, 1]:.4f})"
                f"  12 {med[0, 1]:.4f} (+-{spread[0, 1]:.4f})"
            )
    p = np.load("out/proto_i.npz")
    zg = z_gnd(hz, 1e-4)[band]
    for key, label in (("rule", "prototype tree, modal rule"), ("contact", "prototype tree, contact form")):
        x = (p[key] - d["ref_0.0001"])[band] / zg[:, None, None]
        med = np.median(x.real, axis=0) + 1j * np.median(x.imag, axis=0)
        say(f"  gap 0.10 mm {label:29s}: 11 {med[0, 0]:.4f}  22 {med[1, 1]:.4f}  12 {med[0, 1]:.4f}")
    say(f"\nprediction with the constant and 4 modes kept: 11 {res[0, 0]:.4f}  22 {res[1, 1]:.4f}  12 {res[0, 1]:+.4f}")
    # What the term is worth: spreading inductance of the port in the exact model against the extra one.
    gap = 1e-4
    say(
        f"in inductance at gap 0.1 mm: exact spreading term mu0 d K^+(p,p) = {MU * gap * full[0, 0] * 1e12:.1f} pH,"
        f" extra term of the modal rule mu0 d / 2 * Gres = {MU * gap / 2 * res[0, 0] * 1e12:.1f} pH ({50 * res[0, 0] / full[0, 0]:.0f} %)"
    )
