"""Case (ii), a power sheet between two GND sheets: even/odd decomposition and what each formulation gives.

Exact 2.5D equations of the symmetric sandwich G1 / P / G2 (equal gaps d, equal sheets), REPORT.md section 4:
with a = V_P - (V_G1 + V_G2) / 2 and w = V_G1 - V_G2 the two coupled cavities separate exactly into

    even (rail) cavity:  Z_e = (j w mu0 d + Zss + Zss + Zst) / 2,   C_e = 2 C'     source: port current
    odd (G1-G2) cavity:  Z_o = 2 (j w mu0 d + Zss + Zss - Zst),     C_o = C' / 2   source: c * port current + ties
    port voltage (P to G2) = a(p) + c w(p),  c = 1/2,  ties: w(t) = -R_t i_t

Part 1 checks this against the three-sheet solution of exact25d.py (out/ref_ii*.npz): same lattice, other
algebra (sums over the cosine modes instead of a sparse factorisation of 60,702 unknowns).

Part 2 predicts, with no package code, what the formulations of the package must give on this board:
  rail operator of v0.4.0: Z_r = 1.5 / (sigma t) u coth(u) + j w mu0 d / 2, u = g t 2 / 3; capacitance 2 C'
  GND network of v0.4.0  : two separate sheets Z_g = Zss + j w mu0 d / 2, no capacitance between them,
                           ties R + j w L_via, L_via = mu0 len / (2 pi) ln(1 + 0.25 mm / r)
  modal rule  : GND receives the pattern of the kept modes (half on each sheet), the pin takes it out at a point
  contact form: GND receives the image at a point (half on each sheet)
  pair form   : contact form with the G1-G2 network replaced by the odd cavity above (ties: R only)
and compares the predictions with the package runs (out/pkg_ii*.npz, out/proto_ii*.npz).

python t09_even_odd.py  ->  out/t09_even_odd.txt
"""
import numpy as np

import cases
import lattice
from exact25d import EPS, MU, slab
from t05_summary import BANDS, errors

SIGMA, ER, TAND, T, D, LAND = 5.8e7, 4.0, 0.02, cases.T, 1e-4, cases.LAND
TIES = {"ii0": [], "ii4": cases.STITCH4, "ii12": cases.STITCH12, "iinear": cases.NEAR + cases.STITCH12}


def close(zpp, zpt, ztt):
    """Ports with the tie ports closed: zpp - zpt ztt^-1 ztp, per frequency."""
    if zpt.shape[2] == 0:
        return zpp
    return zpp - zpt @ np.linalg.solve(ztt, np.swapaxes(zpt, 1, 2))


def network(zg, g, ports, ties, zt):
    """Odd response of two equal separate sheets (zg ohm/square each, static Green matrix g between the
    points) to a unit point current into sheet 1 and out of sheet 2 at each port; ties of impedance zt join
    the sheets.  Returns d (nf, np, np): voltage between the sheets at port p per unit current at port q.

    delta = V1 - V2 obeys K delta / zg = 2 (e_q - E i),  delta(t) = zt i_t,  sum(i) = 1.
    """
    nf, npt, nt = len(zg), len(ports), len(ties)
    out = np.empty((nf, npt, npt), complex)
    gpp, gpt, gtt = g[np.ix_(ports, ports)], g[np.ix_(ports, ties)], g[np.ix_(ties, ties)]
    for k in range(nf):
        a = np.zeros((nt + 1, nt + 1), complex)
        a[:nt, :nt] = 2 * zg[k] * gtt + zt[k] * np.eye(nt)
        a[:nt, nt] = -1.0
        a[nt, :nt] = 1.0
        b = np.zeros((nt + 1, npt), complex)
        b[:nt] = 2 * zg[k] * gpt.T
        b[nt] = 1.0
        x = np.linalg.solve(a, b)
        out[k] = 2 * zg[k] * (gpp - gpt @ x[:nt]) + x[nt]
    return out


if __name__ == "__main__":
    out = open("out/t09_even_odd.txt", "w")

    def say(*a):
        print(*a)
        print(*a, file=out, flush=True)

    hz = np.load("out/ref_ii4.npz")["hz"]
    w = 2 * np.pi * hz
    zss, zst = slab(w, SIGMA, T)
    cap = EPS * ER * (1 - 1j * TAND) / D
    z_e, c_e = (1j * w * MU * D + 2 * zss + zst) / 2, 2 * cap
    z_o, c_o = 2 * (1j * w * MU * D + 2 * zss - zst), cap / 2
    u = np.sqrt(1j * w * MU * SIGMA) * T * 2 / 3
    z_r = 1.5 / (SIGMA * T) * u / np.tanh(u) + 1j * w * MU * D / 2
    z_g = zss + 1j * w * MU * D / 2
    length = 2 * D + T
    r_tie = length / (SIGMA * np.pi * LAND**2)
    l_via = MU * length / (2 * np.pi) * np.log1p(0.25e-3 / LAND)
    c = 0.5
    header = "                                   " + " | ".join(f"{lo:.0e}-{hi:.0e} Zii med/P90  Zij med/P90"[:29].ljust(29) for lo, hi in BANDS)
    for name, ties in TIES.items():
        ref = np.load(f"out/ref_{name}.npz")["z"]
        points = [cases.P1, cases.P2] + list(ties)
        f = lattice.phi(points)
        ports, tie = [0, 1], list(range(2, len(points)))
        even = lattice.cavity(f[:2], z_e, 1j * w * c_e)
        odd = lattice.cavity(f, z_o, 1j * w * c_o)
        pp, pt, tt = np.ix_(ports, ports), np.ix_(ports, tie), np.ix_(tie, tie)
        exact = even + close(c * c * odd[:, *pp], c * odd[:, *pt], odd[:, *tt] + r_tie * np.eye(len(tie)))
        say(f"\n== {name}: {len(ties)} ties")
        say(f"part 1: even + odd cavities against the 3-sheet solution of exact25d: largest |dZ| / |Z| = {abs(exact - ref).max() / abs(ref).max():.2e}, largest entrywise {(abs(exact - ref) / abs(ref)).max():.2e}")
        say("part 2: percent against the exact solution (t05 columns)")
        say(header)

        def row(label, z):
            cells = []
            for band in BANDS:
                e = errors(z, ref, hz, band)
                cells.append(f"{e[0]:7.2f}/{e[1]:7.1f} {e[2]:6.2f}/{e[3]:6.1f}")
            say(f"  {label:32s} " + " | ".join(cells))

        pkg = np.load(f"out/pkg_{name}.npz")
        proto = np.load(f"out/proto_{name}.npz")
        rail = lattice.cavity(f[:2], z_r, 1j * w * c_e)
        g = lattice.static(f)
        gres = (g - lattice.static(f, lattice.lowest(4)))[:2, :2]
        row("v0.4.0 adaptive (measured)", pkg["adaptive"])
        if ties:
            zt = np.full(len(w), r_tie) + 1j * w * l_via
            odd_net = network(z_g, g, ports, tie, zt)
            contact = rail + c * c * odd_net
            modal = contact + 0.5 * z_g[:, None, None] * gres
            pair = rail + close(c * c * odd[:, *pp], c * odd[:, *pt], odd[:, *tt] + r_tie * np.eye(len(tie)))
            full = network(2 * z_g, g, ports, tie, np.full(len(w), r_tie, complex))
            row("modal rule (predicted)", modal)
            row("contact form (measured, proto)", proto["contact"])
            row("contact form (predicted)", contact)
            row("contact form, GND sheets mu d", rail + c * c * full)
            row("pair form (predicted)", pair)
            for label, a, b in (("modal rule: predicted vs v0.4.0", modal, pkg["adaptive"]), ("contact form: predicted vs proto", contact, proto["contact"])):
                rel = abs(abs(a[:, [0, 1], [0, 1]]) / abs(b[:, [0, 1], [0, 1]]) - 1)
                say(f"  {label}: | |Zii| ratio - 1 | median {100 * np.median(rel):.2f} %, P90 {100 * np.percentile(rel, 90):.2f} %, max {100 * rel.max():.1f} %")
            cap_total = 2 * (EPS * ER / D) * lattice.AREA
            for fq in (3e7, 1e8, 3e8):
                k = abs(hz - fq).argmin()
                ind = lambda zz: 1e12 * (zz[k, 0, 0].imag + 1 / (w[k] * cap_total)) / w[k]  # noqa: E731, B023
                say(
                    f"  L11 at {hz[k] / 1e6:5.1f} MHz, pH: exact {ind(ref):6.1f} = even {ind(even):5.1f} + odd {ind(ref) - ind(even):5.1f} | v0.4.0 measured {ind(pkg['adaptive']):6.1f},"
                    f" predicted {ind(modal):6.1f} = rail {ind(rail):5.1f} + GND network {ind(contact) - ind(rail):5.1f} + pattern term {ind(modal) - ind(contact):5.1f}"
                    f" | contact form measured {ind(proto['contact']):6.1f}, predicted {ind(contact):6.1f}"
                )
            k = abs(hz - 3e8).argmin()
            pick = (hz > 6e6) & (hz < 3e8)
            say(f"  local terms at port 1, squares: Gres (4 modes kept) {gres[0, 0]:.3f}; odd cavity with the ties, static: "
                f"{np.median((odd_net[pick, 0, 0] / (2 * z_g[pick])).real):.3f} (network), L seen at {hz[k] / 1e6:.0f} MHz: "
                f"exact {1e12 * (ref[k, 0, 0].imag + 1 / (w[k] * 2 * (EPS * ER / D) * lattice.AREA)) / w[k]:.1f} pH")
        else:
            pair = rail + c * c * odd[:, *pp]
            row("pair form (predicted)", pair)
            say(f"  contact form (measured, proto): largest |Z| = {abs(proto['contact']).max():.1e} ohm (G1 floats in the GND network)")
            k = 0
            say(f"  C at 100 kHz from Z11: exact {-1 / (w[k] * ref[k, 0, 0].imag) * 1e12:.2f} pF, v0.4.0 {-1 / (w[k] * pkg['adaptive'][k, 0, 0].imag) * 1e12:.2f} pF, one cavity eps A / d = {EPS * ER * lattice.AREA / D * 1e12:.2f} pF")
