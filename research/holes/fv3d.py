"""E3: square array of round holes in ONE plate of a plane pair, quasi-static 3-D (finite volumes).

Independent of axi.py (isolated hole, axisymmetric P1). The scheme follows the earlier check
/tmp/claude-0/s/861341289722/scratchpad/verify-fem/v12_hole3d.py (tensor grid, quarter unit cell,
zero-thickness perfectly conducting plate), extended by a plane above the plate at an exact distance
(lid) and by a driven pair above it.

 magnetic (high-frequency limit, B.n = 0 on copper): H = -grad psi. psi = 0 on x = 0,
     psi = -p/2 on x = p/2 below the plate and +eta p/2 above it (eta = 0: no net current above).
     L / L_solid = W / ((p/2)^2 (g + eta^2 g2)).
 electric: u = 1 on the plate, 0 on the bottom plane and, with a lid, on the lid.
     C / C_solid, C_solid = (p/2)^2 / g (+ (p/2)^2 / g2 with a lid).

s is defined by L / L_solid = (1 + s phi) / (1 - s phi), m by C / C_solid = 1 - m phi (per pair), with
phi the area fraction of the staircase hole actually meshed. s = 1 and m = 1 are the cut-out hole of
the 2-D sheet model (up to the lattice term of order phi^4).

usage: python fv3d.py check | A pitch_mm... | B pitch_mm... | C cell_um...     (appends to out/e3_fv3d.txt)
"""

import sys
from math import pi

import numpy as np
import pyamg
from scipy import sparse
from scipy.sparse.linalg import cg


def layers(g, g2, d, p):
    nb = max(8, int(round(g / d)))
    below = [g / nb] * nb
    if g2 is not None:
        na = max(8, int(round(g2 / d)))
        return nb, np.array(below + [g2 / na] * na)
    top, h, step, above = max(0.8e-3, 1.5 * p), 0.0, g / nb, []
    while h < top:
        above.append(step)
        h += step
        step = min(step * 1.15, 4 * d) if step < 4 * d else step
    return nb, np.array(below + above)


def solve(p, r, g, d, mode, g2=None, eta=0.0):
    n = int(round(p / 2 / d))
    nb, dz = layers(g, g2, d, p)
    nz = len(dz)
    x = (np.arange(n) + 0.5) * d
    hole = ((x[:, None] ** 2 + x[None, :] ** 2) < r * r).T            # [j, i]
    idx = np.arange(n * n * nz).reshape(nz, n, n)
    rows, cols, vals = [], [], []
    diag = np.zeros(idx.size)
    rhs = np.zeros(idx.size)
    const = 0.0

    def link(a, b, c):
        c = np.broadcast_to(c, a.shape).ravel() if np.ndim(c) else np.full(a.size, c)
        a, b = a.ravel(), b.ravel()
        keep = c > 0
        a, b, c = a[keep], b[keep], c[keep]
        rows.extend([a, b])
        cols.extend([b, a])
        vals.extend([-c, -c])
        np.add.at(diag, a, c)
        np.add.at(diag, b, c)

    def fix(cells, c, value):
        nonlocal const
        c = np.broadcast_to(c, cells.shape).ravel()
        value = np.broadcast_to(value, cells.shape).ravel()
        cells = cells.ravel()
        np.add.at(diag, cells, c)
        np.add.at(rhs, cells, c * value)
        const += float((c * value * value).sum())

    dzc = dz[:, None, None]
    link(idx[:, :, :-1], idx[:, :, 1:], np.broadcast_to(dzc, (nz, n, n - 1)))
    link(idx[:, :-1, :], idx[:, 1:, :], np.broadcast_to(dzc, (nz, n - 1, n)))
    for k in range(nz - 1):
        c = np.full((n, n), d * d / ((dz[k] + dz[k + 1]) / 2))
        link(idx[k], idx[k + 1], np.where(hole, c, 0.0) if k == nb - 1 else c)
    if mode == "magnetic":
        cx = np.broadcast_to(2 * dzc, (nz, n, 1))
        fix(idx[:, :, :1], cx, 0.0)
        value = np.where(np.arange(nz) < nb, -p / 2, eta * p / 2)[:, None, None]
        fix(idx[:, :, -1:], cx, np.broadcast_to(value, (nz, n, 1)))
        solid = (p / 2) ** 2 * (g + eta**2 * (g2 or 0.0))
    else:
        fix(idx[0], d * d / (dz[0] / 2), 0.0)
        copper = ~hole
        fix(idx[nb - 1][copper], d * d / (dz[nb - 1] / 2), 1.0)
        fix(idx[nb][copper], d * d / (dz[nb] / 2), 1.0)
        solid = (p / 2) ** 2 / g
        if g2 is not None:
            fix(idx[-1], d * d / (dz[-1] / 2), 0.0)
            solid += (p / 2) ** 2 / g2
    a = (sparse.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(idx.size,) * 2)
         + sparse.diags(diag)).tocsr()
    ml = pyamg.smoothed_aggregation_solver(a, max_coarse=500)
    u, info = cg(a, rhs, rtol=1e-11, M=ml.aspreconditioner(), maxiter=600)
    assert info == 0, info
    w = const - float(u @ rhs)
    phi = hole.sum() * d * d / (p / 2) ** 2
    return w / solid, phi, idx.size


def factors(p, r, g, d, g2=None, eta=0.0):
    """s, m (per unit of parallel-plate capacitance of the hole towards the bottom plane), L ratio, C ratio, phi."""
    lr, phi, n = solve(p, r, g, d, "magnetic", g2, eta)
    cr, _, _ = solve(p, r, g, d, "electric", g2)
    s = (lr - 1) / ((lr + 1) * phi)
    share = 1.0 if g2 is None else 1 + g / g2                       # C_solid in units of the lower pair
    m = (1 - cr) * share / phi
    return s, m, lr, cr, phi, n


def rule(x, a=3.7):
    return x / (x + a)


def table_a(say, r, d, pitches):
    say("\nTable A. Nothing above the plate (open), zero thickness. Rules for L: area 1/(1-phi), Maxwell Garnett (1+phi)/(1-phi),")
    say("         s-rule (1+s phi)/(1-s phi) with s = x/(x+3.7), x = r/g (fitted to axi.py, isolated hole). Errors = rule / 3-D - 1.")
    say("  pitch  phi     r/g   L/L0 3-D   s 3-D   | area rule  MG       s-rule   | C/C0 3-D  m 3-D  | geometric 1-phi  electric_fill  1 - s phi")
    for p in pitches:
        for g in (12.5e-6, 25e-6, 50e-6, 100e-6, 200e-6, 400e-6):
            s, m, lr, cr, phi, n = factors(p, r, g, d)
            x = r / g
            sr = rule(x)
            inset = g / pi * np.log1p(pi * r / g)
            fill = 1 - phi * (1 - inset / r) ** 2
            say(f"  {p * 1e3:.1f}   {phi:.4f}  {x:5.1f}  {lr:.4f}     {s:.3f}   | {100 * (1 / (1 - phi) / lr - 1):+6.1f}%   {100 * ((1 + phi) / (1 - phi) / lr - 1):+6.1f}%  "
                f"{100 * ((1 + sr * phi) / (1 - sr * phi) / lr - 1):+6.2f}%  | {cr:.4f}    {m:.3f}  | {100 * ((1 - phi) / cr - 1):+6.1f}%          "
                f"{100 * (fill / cr - 1):+5.2f}%        {100 * ((1 - sr * phi) / cr - 1):+5.2f}%")


def table_b(say, r, d, pitches):
    say("\nTable B. A solid plane above the plate at g2 (lid). 'passive': no net current above (eta = 0); 'driven': the plate feeds")
    say("         both pairs, eta = g / g2 (equal voltage drop along both). s and m per the definitions in the header.")
    say("  pitch  phi     r/g   g2/g | passive: L/L0   s      m     | driven: L/L0   s")
    for p in pitches:
        for g in (25e-6, 50e-6, 100e-6, 200e-6):
            for ratio in (1.0, 3.0):
                g2 = ratio * g
                s0, m0, l0, c0, phi, n = factors(p, r, g, d, g2, 0.0)
                s1, _, l1, _, _, _ = factors(p, r, g, d, g2, g / g2)
                say(f"  {p * 1e3:.1f}   {phi:.4f}  {r / g:5.1f}  {ratio:3.0f}  |          {l0:.4f}  {s0:.3f}  {m0:.3f} |         {l1:.4f}  {s1:.3f}")


def table_c(say, r, cells):
    say("\nTable C. Cell size (staircase hole): pitch 0.8 mm, open above")
    for g in (25e-6, 100e-6):
        for dd in cells:
            s, m, lr, cr, phi, n = factors(0.8e-3, r, g, dd)
            say(f"  r/g {r / g:4.1f}  cell {dd * 1e6:4.1f} um  phi {phi:.4f}  L/L0 {lr:.4f}  s {s:.4f}  C/C0 {cr:.4f}  m {m:.4f}  ({n} cells)")


def main():
    which = sys.argv[1]
    out = open(__file__.replace("fv3d.py", "out/e3_fv3d.txt"), "a")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")
        out.flush()

    r, d = 0.2e-3, 10e-6
    if which == "check":
        lr, phi, n = solve(0.8e-3, 0.0, 0.1e-3, d, "magnetic")
        cr, _, _ = solve(0.8e-3, 0.0, 0.1e-3, d, "electric")
        assert abs(lr - 1) < 1e-8 and abs(cr - 1) < 1e-8, (lr, cr)
        say(f"self-check, no hole: L ratio {lr:.8f}, C ratio {cr:.8f} ({n} cells); hole radius {r * 1e3} mm, cell {d * 1e6:.0f} um")
    elif which[0] == "A":
        table_a(say, r, d, [float(v) * 1e-3 for v in sys.argv[2:]])
    elif which[0] == "B":
        table_b(say, r, d, [float(v) * 1e-3 for v in sys.argv[2:]])
    else:
        table_c(say, r, [float(v) * 1e-6 for v in sys.argv[2:]])


if __name__ == "__main__":
    main()
