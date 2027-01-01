"""Asymmetric sandwich G1 / P / G2 (iia: d1 = 0.05 mm, d2 = 0.2 mm; 12 ties, ports from P to G2): is the
split into a rail cavity and a G1-G2 cavity still good when the two gaps differ?

Exact solution on the lattice without a factorisation: every cosine mode is a 2 x 2 problem
    (lam Y + j w diag(C')) u = b,   Y = Z^-1,   Z = [[j w mu0 d1 + Zss + Zss, -Zst], [-Zst, j w mu0 d2 + Zss + Zss]]
with b = (0, 1) for a port from P to G2 and (1, 1) for a tie from G1 to G2.  Checked against the three-sheet
solve of exact25d (out/ref_iia.npz, written by `python t03_cases.py iia`).

Predictions (no package code):
  pair form   : rail operator of v0.4.0 (homogenised gap d1 d2 / (d1 + d2), split = c1^2 + c2^2) plus c1^2 times the
                G1-G2 cavity  Z_o = j w mu0 (d1 + d2) + 2 Zss + 2 (Zss - Zst),  C_o = C1' C2' / (C1' + C2'),
                c1 = C1' / (C1' + C2') the share of the cavity the port does not cross
  contact form: the same with the GND network of v0.4.0 (two separate sheets mu0 d1 / 2 and mu0 d2 / 2, ties R + j w L)

python t11_asymmetric.py [iia|iib]  ->  out/t11_<case>.txt   (reads out/ref_, pkg_, proto_, varb_<case>.npz if present)
iib: the gaps swapped (d1 = 0.2 mm, d2 = 0.05 mm), so the port crosses the thin cavity; its reference is the mode sum itself.
"""
import os
import sys

import numpy as np

import cases
import lattice
from exact25d import EPS, MU, slab
from t05_summary import BANDS, errors

SIGMA, ER, TAND, T, LAND = 5.8e7, 4.0, 0.02, cases.T, cases.LAND
NAME = sys.argv[1] if len(sys.argv) > 1 else "iia"
D1, D2 = {"iia": (0.05e-3, 0.2e-3), "iib": (0.2e-3, 0.05e-3)}[NAME]


def stack2(f, kinds, z, cap, w):
    """Z (nf, n, n) between terminals of the two coupled cavities; kinds[i] is the incidence (b1, b2)."""
    kinds = np.asarray(kinds, float)
    out = np.empty((len(w), len(f), len(f)), complex)
    for k in range(len(w)):
        y = np.linalg.inv(z[k])
        a11 = lattice.LAM * y[0, 0] + 1j * w[k] * cap[k, 0]
        a22 = lattice.LAM * y[1, 1] + 1j * w[k] * cap[k, 1]
        a12 = lattice.LAM * y[0, 1]
        det = a11 * a22 - a12 * a12
        # b' A^-1 b' for each pair of terminals, mode by mode
        left = kinds[:, 0, None] * f
        right = kinds[:, 1, None] * f
        out[k] = (left * (a22 / det)) @ left.T + (right * (a11 / det)) @ right.T - (left * (a12 / det)) @ right.T - (right * (a12 / det)) @ left.T
    return out


def close(z, keep, shut, load):
    zpp, zpt, ztt = z[:, keep][:, :, keep], z[:, keep][:, :, shut], z[:, shut][:, :, shut]
    return zpp - zpt @ np.linalg.solve(ztt + load * np.eye(len(shut)), np.swapaxes(zpt, 1, 2))


def network(za, zb, g, gk, ports, ties, zt, drive):
    """Two separate sheets (za, zb ohm/square, no capacitance) joined by ties; static Green matrices g (all
    modes) and gk (kept modes) between the points.  drive = (alpha1, beta1, alpha2, beta2): sheet 1 receives
    alpha1 e_p + beta1 pattern_p, sheet 2 alpha2 e_p + beta2 pattern_p.  Returns q' x (nf, np, np)."""
    a1, b1, a2, b2 = drive
    nt, npt = len(ties), len(ports)
    gpp, gpt, gtt = g[np.ix_(ports, ports)], g[np.ix_(ports, ties)], g[np.ix_(ties, ties)]
    kpp, kpt = gk[np.ix_(ports, ports)], gk[np.ix_(ports, ties)]
    form = lambda x, y, xb, yb: x * y * gpp + (x * yb + xb * y + xb * yb) * kpp  # noqa: E731  (alpha e + beta pi)' K+ (..)
    at1, at2 = a1 * gpt + b1 * kpt, a2 * gpt + b2 * kpt  # q' K+ e_t, (np, nt)
    total = a1 + b1
    out = np.empty((len(za), npt, npt), complex)
    for k in range(len(za)):
        m = np.zeros((nt + 1, nt + 1), complex)
        m[:nt, :nt] = (za[k] + zb[k]) * gtt + zt[k] * np.eye(nt)
        m[:nt, nt] = -1.0
        m[nt, :nt] = 1.0
        rhs = np.zeros((nt + 1, npt), complex)
        rhs[:nt] = (za[k] * at1 - zb[k] * at2).T
        rhs[nt] = total
        x = np.linalg.solve(m, rhs)
        i, kappa = x[:nt], x[nt]
        out[k] = za[k] * (form(a1, a1, b1, b1) - at1 @ i) + zb[k] * (form(a2, a2, b2, b2) + at2 @ i) + total * kappa
    return out


if __name__ == "__main__":
    out = open(f"out/t11_{NAME}.txt", "w")

    def say(*a):
        print(*a)
        print(*a, file=out, flush=True)

    hz = np.geomspace(1e5, 3e9, 121)
    w = 2 * np.pi * hz
    zss, zst = slab(w, SIGMA, T)
    z = np.zeros((len(w), 2, 2), complex)
    z[:, 0, 0], z[:, 1, 1] = 1j * w * MU * D1 + 2 * zss, 1j * w * MU * D2 + 2 * zss
    z[:, 0, 1] = z[:, 1, 0] = -zst
    c1p, c2p = EPS * ER * (1 - 1j * TAND) / D1, EPS * ER * (1 - 1j * TAND) / D2
    cap = np.tile([c1p, c2p], (len(w), 1))
    ties = list(cases.STITCH12)
    points = [cases.P1, cases.P2] + ties
    f = lattice.phi(points)
    ports, tie = [0, 1], list(range(2, len(points)))
    length = D1 + D2 + T
    r_tie = length / (SIGMA * np.pi * LAND**2)
    l_via = MU * length / (2 * np.pi) * np.log1p(0.25e-3 / LAND)
    exact = close(stack2(f, [(0, 1)] * 2 + [(1, 1)] * len(ties), z, cap, w), ports, tie, r_tie)
    ref = exact
    if os.path.exists(f"out/ref_{NAME}.npz"):
        grid = np.load(f"out/ref_{NAME}.npz")["z"]
        dev = abs(exact - grid) / abs(grid)
        say(f"mode sums against out/ref_{NAME}.npz: entrywise |dZ| / |Z| median {np.median(dev):.1e}, max {dev.max():.1e}"
            + (" (that file is the three-sheet solve of exact25d)" if NAME == "iia" else " (that file was written from these mode sums)"))
    else:
        np.savez(f"out/ref_{NAME}.npz", hz=hz, z=exact)  # so that t03_cases.py and t10_variant_b.py can use it
        say(f"out/ref_{NAME}.npz written from the mode sums (no exact25d solve for this case)")
    # the split into a rail cavity and a G1-G2 cavity
    c1 = (1 / D1) / (1 / D1 + 1 / D2)
    c2 = 1 - c1
    gap = D1 * D2 / (D1 + D2)
    split = c1 * c1 + c2 * c2
    u = np.sqrt(1j * w * MU * SIGMA) * T * 2 * split / (1 + split)
    z_r = (1 + split) / (SIGMA * T) * u / np.tanh(u) + 1j * w * MU * gap
    rail = lattice.cavity(f[:2], z_r, 1j * w * (c1p + c2p))
    z_o = 1j * w * MU * (D1 + D2) + 2 * zss + 2 * (zss - zst)
    c_o = c1p * c2p / (c1p + c2p)
    odd = lattice.cavity(f, z_o, 1j * w * c_o)
    pp, pt, tt = np.ix_(ports, ports), np.ix_(ports, tie), np.ix_(tie, tie)
    pair = rail + c1 * c1 * odd[:, *pp] - (c1 * odd[:, *pt]) @ np.linalg.solve(odd[:, *tt] + r_tie * np.eye(len(tie)), c1 * np.swapaxes(odd[:, *pt], 1, 2))
    g, gk = lattice.static(f), lattice.static(f, lattice.lowest(4))
    za, zb = zss + 1j * w * MU * D1 / 2, zss + 1j * w * MU * D2 / 2
    zt = r_tie + 1j * w * l_via
    contact = rail + network(za, zb, g, gk, ports, tie, zt, (c1, 0.0, -c1, 0.0))
    modal = rail + network(za, zb, g, gk, ports, tie, zt, (0.0, c1, -1.0, c2))
    say(f"{NAME}: d1 = {D1 * 1e3:g} mm (G1-P), d2 = {D2 * 1e3:g} mm (P-G2, the cavity the ports cross); c1 = {c1:.2f} (share of the cavity G1-P), rail gap {gap * 1e6:.0f} um, split {split:.2f}")
    say("percent against the exact solution: " + " | ".join(f"{lo:.0e}-{hi:.0e}" for lo, hi in BANDS) + " (Zii med/P90, Zij med/P90)")

    def row(label, zz):
        cells = []
        for band in BANDS:
            e = errors(zz, ref, hz, band)
            cells.append(f"{e[0]:7.2f}/{e[1]:7.1f} {e[2]:6.2f}/{e[3]:6.1f}")
        say(f"  {label:36s} " + " | ".join(cells))

    if os.path.exists(f"out/pkg_{NAME}.npz"):
        row("v0.4.0 adaptive (measured)", np.load(f"out/pkg_{NAME}.npz")["adaptive"])
    row("modal rule (predicted, no bridge path)", modal)
    if os.path.exists(f"out/proto_{NAME}.npz"):
        row("contact form (measured, proto)", np.load(f"out/proto_{NAME}.npz")["contact"])
    row("contact form (predicted)", contact)
    if os.path.exists(f"out/varb_{NAME}.npz"):
        v = np.load(f"out/varb_{NAME}.npz")
        for key in v.files:
            if key != "hz" and "prototyped" not in key:
                row(f"contact form, {key} (measured)", v[key])
    row("pair form (predicted)", pair)
    # the same with the shares that make the two cavities separate in the inductive part at each frequency
    y = np.linalg.inv(z)
    cw = (y[:, 0, 0] - y[:, 0, 1]) / (y[:, 0, 0] + y[:, 1, 1] - 2 * y[:, 0, 1])  # weight of cavity 1: c1(w)
    z_e = 1 / (y[:, 0, 0] + y[:, 1, 1] - 2 * y[:, 0, 1])
    z_ow = 1 / ((1 - cw) ** 2 * y[:, 0, 0] + cw**2 * y[:, 1, 1] + 2 * cw * (1 - cw) * y[:, 0, 1])
    even_w = lattice.cavity(f[:2], z_e, 1j * w * (c1p + c2p))
    odd_w = lattice.cavity(f, z_ow, 1j * w * ((1 - cw) ** 2 * c1p + cw**2 * c2p))
    cc = cw[:, None, None]
    pair_w = even_w + cc * cc * odd_w[:, *pp] - (cc * odd_w[:, *pt]) @ np.linalg.solve(odd_w[:, *tt] + r_tie * np.eye(len(tie)), cc * np.swapaxes(odd_w[:, *pt], 1, 2))
    row("pair form, shares c(w) (predicted)", pair_w)
    say(f"  share of cavity 1: geometric {c1:.3f}; from the impedances at 10 MHz {cw[abs(hz - 1e7).argmin()]:.3f}, 100 MHz {cw[abs(hz - 1e8).argmin()]:.3f}, 1 GHz {cw[abs(hz - 1e9).argmin()]:.3f}")
    cap_total = (EPS * ER / D1 + EPS * ER / D2) * lattice.AREA
    for fq in (1e8, 3e8):
        k = abs(hz - fq).argmin()
        ind = lambda zz: 1e12 * (zz[k, 0, 0].imag + 1 / (w[k] * cap_total)) / w[k]  # noqa: E731
        say(
            f"  L11 at {hz[k] / 1e6:.0f} MHz, pH: exact {ind(ref):.1f} = rail {ind(rail):.1f} + G1-G2 cavity {ind(ref) - ind(rail):.1f};"
            f" contact form (predicted) {ind(contact):.1f}; modal rule (predicted) {ind(modal):.1f}; pair form {ind(pair):.1f}"
            + (f"; v0.4.0 {ind(np.load(f"out/pkg_{NAME}.npz")['adaptive']):.1f}" if os.path.exists(f"out/pkg_{NAME}.npz") else "")
            + (f"; proto contact {ind(np.load(f"out/proto_{NAME}.npz")['contact']):.1f}" if os.path.exists(f"out/proto_{NAME}.npz") else "")
        )
    # the same models with port 2 closed on 1 mohm (t16_loaded.py): the loop between the ports, not 1 / (w C)
    from t16_loaded import cells

    say("port 2 closed on 1 mohm, |Z - Z_exact| / |Z_exact| percent median/P90 per band:")
    for label, zz in (("modal rule (predicted)", modal), ("contact form (predicted)", contact), ("pair form (predicted)", pair), ("pair form, shares c(w) (predicted)", pair_w)):
        say(f"  {label:36s} " + cells(zz, ref, hz))
