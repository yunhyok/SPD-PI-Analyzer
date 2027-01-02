# Track "multilayer" - how SPD PI Analyzer v0.4.0 couples the sheets of a stack

Research only. Nothing under `<repo>` was created, edited or deleted by this track
(`git status` there shows one untracked file, `docs/method-research.md`; it is not from this track).
Everything below lives in `research/multilayer/` (called `.` here).
Code positions are v0.4.0 (`ffd08a5`), `file:line`.

An earlier, interrupted attempt at this task left `exact25d.py`, `boards.py`, `cases.py`, `run_pkg.py`,
`run_proto.py`, `t01`-`t07`, `variant/` (untouched copy of the package), `variant_d/` and their outputs.
I re-read those outputs (not re-run, except `t03_cases.py` and `run_proto.py` for the two new cases) and
added `lattice.py`, `t08`-`t16`, `variant_b/`, `variant_f/`, `variant_g0/`; `cases.py` got two cases (`iia`, `iib`).

Words used below: *rail* = a power sheet with its own reduced model; *exact* = exact within the 2.5D
(plane-pair) model, which ignores fringing and everything outside the cavities; *open* = both ports open;
*loaded* = port 2 closed on 1 mohm.

---------------------------------------------------------------------------------------------------

## 0. Result in brief

1. v0.4.0 does not solve the coupled multilayer problem. It solves one *even-mode* problem per power sheet
   (exact for a uniform stack), one *self* problem per GND sheet (a heuristic with half the gap inductance),
   and joins them through at most five standing waves per power sheet.
2. The GND sheet problem plays three different roles with one coefficient: (a) it is a **double count** for a
   power sheet over GND sheets on one side only, felt through the difference between the smooth five-wave
   return pattern and the point where the pin really is; (b) it is the only stand-in for the cavity between
   two GND sheets that enclose a power sheet, with too little inductance; (c) it carries currents that are
   outside any plane pair (pins at different positions), which no 2.5D reference can judge.
3. Measured against an exact 2.5D reference (itself checked against the analytic cavity series to 1e-3):
   port inductance of the bare planes is off by **+36 %** (power over GND), **-26 % / +20 %** (unequal
   sandwich, depending on which gap the port crosses), **+171 %** (GND under half the power sheet), and by
   **+304 %** when the GND sheet has nine times the area of the power sheet. With both ports open this is
   hidden below 100 MHz by 1/(w C); with one port closed on 1 mohm the loop impedance is wrong by 13-48 %
   from 100 kHz on (resistance included) on all 12 boards where closing the port forms a loop.
4. The small error of the symmetric sandwich (1.4-2.8 % median at 0.1-1 GHz) is a cancellation of two terms
   of about 25 pH with opposite sign. The contact-form prototype removes one of them and is therefore worse
   there (11.7-17.4 %).
5. No single small change is a general cure. Two small changes are confirmed improvements inside the 2.5D
   model and touch nothing else (F: gap of a GND sheet over its faced copper, 7 lines; D: pairing across
   empty layers, 11 lines). The general cure is a formulation in which facing sheets share unknowns (E), or
   its block-diagonal special case for rails between GND sheets (G, "pair form"), which an emulation
   reproduces to 0.00-0.32 % including at low frequency. Neither was implemented on the package's meshes.
6. Not verified here and not verifiable here: anything on real boards, against PowerSI or measurement, and
   anything that involves pins at different positions (section 6).

---------------------------------------------------------------------------------------------------

## 1. The boundary value problems

### 1.1 Exact 2.5D equations of a stack (own derivation)

No full text of a multilayer plane paper could be opened (section 4), so the equations are
derived here. They agree with the implementation of the earlier attempt (`exact25d.py`, docstring) and with
the sibling track's independent implementation (`../ref25d/mlplane.py`, `../ref25d/cavity.py: zstack`).

In a column of the board (one x, y) let the sheets that have copper there be s = 1..N from the top, with
potentials V_s(x, y). Between vertically adjacent sheets k and k+1 lies cavity k with height d_k.

    u_k = V_k - V_{k+1}                                 cavity voltage
    J_k                                                 surface current on the lower face of sheet k
                                                        (= minus the current on the upper face of sheet k+1)
    - grad u_k = sum_l Z_kl J_l                         Faraday, with the sheets as slabs
        Z_kk     = j w mu0 d_k + Zss(k) + Zss(k+1)
        Z_k,k-1  = - Zst(k),   Z_k,k+1 = - Zst(k+1)     the two faces of one sheet talk through its thickness
        Zss = zc coth(g t),  Zst = zc / sinh(g t),  zc = g / sigma,  g = sqrt(j w mu0 sigma)
    div J_k = - j w C'_k u_k + (vertical conduction current through the cavity)
        C'_k = eps_k (1 - j tan d) / d_k

Weak form in the sheet potentials, per region of the plane with one stack (Y = Z^-1, D_k V = V_k - V_{k+1}):

    sum_regions  int  sum_kl Y_kl grad(D_k V) . grad(D_l V')  +  j w sum_k C'_k (D_k V)(D_k V')   =  loads

Consequences used below:

* **Column balance.** Shifting all sheets of a column together costs nothing: the model only knows
  differences. Loads must sum to zero in every column. A vertical port or via between sheets a and b loads
  +I and -I at the same x, y and is thereby a series port of every cavity it crosses (the cavity voltages
  telescope), whether or not it touches the sheets between.
* **Pins at different positions** (power pin at p, GND pin at q) are not a load of this model: the current
  between p and q runs on an outer face, outside every cavity. At DC this is plain sheet resistance; at
  high frequency it is an exterior field problem.
* **Copper that faces nothing** above and below carries no current. A larger GND sheet than the power sheet
  changes nothing.
* **Rims.** Where the stack changes (edge of a sheet, cutout) potentials are continuous and the natural
  condition of the weak form lets the face current wrap around the rim from one face to the other.
* **DC limit.** Zss = Zst = 1 / (sigma t), and sum_kl Y_kl D_k D_l = diag(g_s) - g g' / sum(g) with
  g_s = sigma_s t_s: every sheet conducts with its own sheet resistance, minus the net current of the column.
* **One power sheet between two GND sheets** (cavity 1 above, cavity 2 below). With
  c1(w) = (Y11 - Y12) / (Y11 + Y22 - 2 Y12), c2 = 1 - c1 and

      a = V_P - (c1 V_G1 + c2 V_G2)          "even" or rail coordinate
      w = V_G1 - V_G2                        "odd" or GND-pair coordinate

  the inductive part separates exactly: Y_e |grad a|^2 + Y_o |grad w|^2 with
  Y_e = Y11 + Y22 - 2 Y12 and Y_o = c2^2 Y11 + c1^2 Y22 + 2 c1 c2 Y12. The capacitive part is
  (C1' + C2') a^2 + (c2^2 C1' + c1^2 C2') w^2 + 2 (c1 C2' - c2 C1') a w; its cross term vanishes when the
  shares are the capacitance shares (equal gaps, or equal eps at high frequency). A port from P to G2 with
  current I drives a with I and w with c1 I; its voltage is a(p) + c1 w(p). A tie G1-G2 drives w with its
  current. For equal gaps: Z_e = (j w mu0 d + 2 Zss + Zst) / 2, Z_o = 2 (j w mu0 d + 2 Zss - Zst),
  C_e = 2 C', C_o = C' / 2, exact at every frequency.
  Checked: even + odd against the three-sheet solve of `exact25d`, largest entrywise deviation 2.7e-5
  (`out/t09_even_odd.txt`, part 1); unequal gaps, mode sums against `exact25d`, median 1.4e-8, max 2.6e-5
  (`out/t11_iia.txt`).

### 1.2 What v0.4.0 assembles

| piece | code | mathematics |
|---|---|---|
| pairing | `geometry.py:35-36` `for top, bottom in itertools.pairwise(ordered)` | only sheets on consecutive sheet-bearing layers face each other, over `first.shape.intersection(second.shape)` (`:48`); a sheet that looks through an empty part of the next layer at a third layer is not paired |
| per sheet scalars | `geometry.py:52, 64-70, 76-85` | one capacitance (sum over facing sheets), one gap = sheet area x fill / sum(overlap area / distance) over **all** facing sheets of both sides, one split = side^2 + (1 - side)^2, side = share of the lower side |
| sheet facing nothing | `geometry.py:86-88, 92-96` `return_gap` | gap = distance to the nearest sheet-bearing layer, 0.2 mm if none |
| rail operator | `mesh.py:355-361` (`share = 0`) | Z = r u coth(u) + j w ell, r = (1 + split) / (sigma t), ell = mu0 gap, u^2 = j w mu0 sigma (t 2 split crowding / (1 + split))^2. For a uniform stack this is the even-mode operator Z_e of 1.1: P over G gives j w mu0 d + 2 Zss (both faces of the cavity, the GND face with the power layer's t and sigma); the symmetric sandwich gives 1.5 / (sigma t) at DC and zc + j w mu0 d / 2 at high frequency |
| rail capacitance | `mesh.py:407-411` | lumped mass x sheet capacitance / sheet area to node 0 of the rail graph, uniform over the sheet |
| GND sheet operator | `mesh.py:355-361` (`share = 1`), comment "GND carries the residual current" | Z_G = Zss + j w mu0 gap_G / 2 per sheet, each GND sheet meshed alone |
| rail-GND coupling | `fields.py:40-67` `_modes` (`count = min(n - 1, 5, 1 + int(5 extent / wavelength))`, pairs within 2 % kept together), `mesh.py:412-425` | per facing GND sheet and kept standing wave one bridge with weights cap x mass x mode onto the GND vertices below, and a magnetic part `cap / sheet.capacitance * eigenvalue * area / r`; closed in `solver.py:191` `_interface` |
| GND-GND | `ground.py:195-199` | capacitance of directly facing GND sheets lumped between nearest vertices at quadrature sites; no GND-GND cavity across a power sheet |
| GND via | `geometry.py:371-372` | R + j w L, L = mu0 h / (2 pi) ln(1 + 0.25 mm / r_outer) (`factor = None` for GND) |
| power-power | `geometry.py:59-63, 71-72`, `fields.py:81-125` `attach`, `fields.py:138-174` `coupling`, `solver.py:160` `_couple` | each rail keeps its own operator (the other power sheet counted as if it were a reference plane in gap and capacitance); cross admittance through the same few waves of both sheets sampled on the overlap, magnetic part sqrt(Re ya Re yb) - j sqrt(Im ya Im yb) |

What the interface algebra does (derived from `_interface`, then tested): with the kept waves spanning a
projector PI, the rail unknown is a = V_P - PI V_G, and the GND network receives the rail's currents as the
smooth pattern PI' s instead of at the points where they enter. A port with its pins at p sees in addition
to the rail

    dZ = Z_G (PI' e_p - e_p)' K+ (PI' e_p - e_p) = Z_G x Gres(p, p),      Gres = K+ minus its kept waves

(K+ = static Green function of the GND sheet in squares). I call this the **pattern term**. With every
wave kept the pattern becomes a point and the term vanishes: that limit is the *contact form* of the earlier
prototypes (section 3).

Test (`t08_modal_term.py`, `out/t08_modal_term.txt`): on the 40.3 x 30.2 mm board, Gres with the constant
and four waves kept is 0.7694 / 0.7924 squares at the two ports and +0.0016 between them (closed-form
lattice modes). Measured (Z_v0.4.0 - Z_exact) / (Zss + j w mu0 d / 2) between 6 and 760 MHz:
0.7732 / 0.7963 / 0.0015, imaginary part zero, the same for gaps of 0.05, 0.1 and 0.4 mm
(0.7277 / 0.6548 on the uniform mesh, whose pin radius is the mesh's). At 0.1 mm the exact spreading
inductance is 131.8 pH and the extra term 48.3 pH.

### 1.3 The five cases

**(i) One power sheet over one GND sheet.**
Exact: one cavity, Z = j w mu0 d + Zss(P) + Zss(G), C' = eps / d, on the overlap.
v0.4.0: the rail operator is exactly that (equal layers). On top of it the GND sheet Z_G x Gres: the GND
sheet is counted twice. The size of the GND sheet enters through gap_G = d x (GND area / overlap area).
Numbers: inductance of port 1 at 97 MHz 143.4 pH exact, 195.3 pH v0.4.0; with a GND sheet of 2.25, 4, 9
times the area 254.9, 339.9, 578.8 pH (`out/t12_large_gnd.txt`). Scaling the GND sheet impedance by 1e-6
gives the exact answer with five waves: 0.03 % / 0.36 % (0.1-1 / 1-3 GHz) for both sizes
(`out/t14_gnd_zero.txt`). The sibling track saw the same on its own board and reference
(`../ref25d/out/compare_b.md`: 34.1 % becomes 0.0094 %).

**(ii) A power sheet between two GND sheets.**
Exact: two cavities coupled through Zst(P); equivalently the even cavity (rail) plus the odd cavity between
G1 and G2 with P as a floating septum, driven by c x the pin current and by the GND vias (1.1).
v0.4.0: even cavity exact; the odd cavity is replaced by two separate GND sheets with mu0 d_k / 2 each
(together half the inductance of the odd cavity), no G1-G2 capacitance, plus the pattern
term, plus a lumped inductance per GND via. For kept waves there is a series path G1 - rail - G2, which is
why the stack without any GND via is not singular and has the right capacitance (431.60 pF against
431.59 pF exact at 100 kHz).
Numbers (`out/t09_even_odd.txt`, 12 ties, 96.5 MHz): exact 134.9 pH = even 71.3 + odd 63.6; v0.4.0
131.6 pH = rail 71.5 + GND network 34.8 + pattern term 25.8 (sum of my three predicted parts 132.2). The
deficit of the odd part (-28.8 pH) and the pattern term (+25.8 pH) cancel. With unequal gaps they do not:
0.05 / 0.2 mm, port across the 0.2 mm gap: exact 252.5 pH, v0.4.0 186.1 (-26 %); port across the 0.05 mm
gap: exact 74.2, v0.4.0 89.1 (+20 %) (`out/t11_iia.txt`, `out/t11_iib.txt`).

**(iii) A power sheet that overlaps GND only partly.**
Exact: the cavity exists on the overlap only; power copper outside is inert (`out/t07_region.txt`: the
exact solution with the uncovered half removed is identical, 0.00e+00).
v0.4.0: one gap for the whole sheet, d x (sheet area / overlap area), one capacitance spread over the whole
sheet, GND sheet as in (i). For GND under half of the sheet the rail gets the operator of a 0.2 mm cavity
over all of it: port inductance 324.6 pH against 119.9 pH exact; 273.1 pH of that is the homogenised gap
alone (same value as the 0.2 mm board, `out/t14_gnd_zero.txt`).
With a second, full GND sheet below (iiib) the power sheet is not paired with it through the empty half of
the layer between: the capacitance is 31.4 % too small, |Z| 45.87 % too large below 10 MHz (`out/t05_summary.txt`).

**(iv) Two power sheets of different nets facing each other.**
Exact: for G1 / P / Q / G2 three coupled cavities, a genuinely coupled system in (a_P, a_Q) plus the G1-G2
coordinate; it does not separate into one problem per sheet.
v0.4.0: each sheet its own rail with the other power sheet treated as a reference plane in gap, split and
capacitance; cross coupling by the sampled waves of `fields.attach / coupling`, magnetic part a geometric
mean of the two surface admittances.
Numbers: only the symmetric stack with equal gaps was run: 1.13 / 8.5 % and 6.01 / 25.2 % (Zii median /
P90 at 0.1-1 and 1-3 GHz), transfer P90 55.3 % at 1-3 GHz (`out/t05_summary.txt`). Like the symmetric
sandwich this is the benign case; unequal gaps and partial overlap were not run.

**(v) Two GND sheets facing each other.**
Exact: one cavity, Z = j w mu0 d + 2 Zss, C' = eps / d, driven by whatever crosses it; a GND via is a short
with its barrel resistance, and all its inductance is the cavity field around it.
v0.4.0: two sheets with mu0 d / 2 each, capacitance lumped between nearest vertices, vias with a lumped L.
This equals the exact cavity when the two sheets carry equal and opposite current and face nothing else.
It is not a difference operator: three stacked GND sheets with equal gaps get mu0 d / 2, mu0 d / 4,
mu0 d / 2 per sheet against mu0 d per cavity, which is 0.5 to 1 times the right inductance depending on
which sheets the current uses (from the coefficients, not run); a GND sheet that also faces a power sheet
gets less still (0.75 for the G1-G2 loop of the board below). The lumped via inductance is counted on top of the field the mesh already has.
Numbers: P over G1 over G2 with 12 GND vias, ports from P to G2 (across the G1-G2 cavity): exact 268.8 pH,
v0.4.0 217.2 pH; 15.66 / 18.62 % median (`out/t14_gnd_zero.txt`, `out/t05_summary.txt`).

### 1.4 The approximations, named

| # | approximation | where | what it costs (this track's boards) |
|---|---|---|---|
| A1 | rail-GND coupling through at most 5 standing waves (7 with equal pairs) | `fields.py:44`, `mesh.py:412-425` | not an error by itself; it routes the difference between pattern and point through the GND sheets (A2-A4) |
| A2 | GND sheet self operator counted on top of the rail operator that already contains the GND face | `mesh.py:356-359` | (i): +36 % port inductance, +27 % loop resistance at 1 MHz |
| A3 | factor 0.5 on the GND inductance, per sheet instead of per pair of GND sheets | `mesh.py:359` | odd part of a sandwich 21-29 pH short of 50-68 pH; 0.5-1 x for stacked GND sheets (derived) |
| A4 | one gap per sheet from all facing copper of both sides; for GND relative to the whole sheet area | `geometry.py:68, 83` | GND 9 x larger than the power sheet: 578.8 instead of 143.4 pH |
| A5 | one gap, split and capacitance per power sheet (homogenised over the sheet) | `geometry.py:63-85`, `mesh.py:409-411` | (iii): 324.6 instead of 119.9 pH; 338 % median at 1-3 GHz |
| A6 | pairing of consecutive sheet-bearing layers only | `geometry.py:36` | (iiib): capacitance 31.4 % too small, \|Z\| 45.87 % too large |
| A7 | split factor: current on the two faces of a power sheet in fixed proportion to area / distance | `geometry.py:77-78` | exact for a uniform stack at high frequency; at low frequency the proportion follows the impedances (1.1, c(w)) |
| A8 | point contact of bridges: coupling sampled at vertices, GND vias as lumped R + j w L with a return at 0.25 mm | `mesh.py:420-423`, `geometry.py:372` | removing the GND via L improves the sandwich once the sheets carry the full cavity inductance (section 2.6) |
| A9 | no cavity between two GND sheets across a power sheet, no capacitance there | `ground.py:195-199` | wrong resonances of the G1-G2 cavity above 1 GHz |
| A10 | power-power: other power sheet as reference plane, coupling through few waves, geometric mean of admittances | `fields.py:138-174` | not separated from the rest here |
| A11 | the GND face of a cavity is given the power layer's thickness and conductivity | `mesh.py:358, 361` | zero on these boards (equal layers); not tested otherwise |
| A12 | sheet transfer impedance Zst only inside the rail operator | - | low frequency: currents of a rail cavity and of a GND-GND cavity on the same GND sheet do not see each other (section 2.5) |
| A13 | 2.5D itself: no fringing, nothing outside the cavities | whole model | not measurable here |

---------------------------------------------------------------------------------------------------

## 2. Evidence

### 2.1 References

* `exact25d.py` (earlier attempt): the equations of 1.1 on a square lattice, pitch 201.51 um so that a node
  is a land of 40 um (Peaceman radius 0.19852 h), 200 x 150 cells = 40.30 x 30.23 mm, 18 um copper,
  5.8e7 S/m, eps_r 4, tan d 0.02, ports at (40, 45) and (144, 104) pitches. GND vias ("ties") are shorts
  with the barrel resistance only.
* Check against the analytic cavity series (`out/t01_reference_check.txt`): |dZij| / sqrt(Zii Zjj) median
  8.2e-7, P90 3.8e-5, max 1.05e-3; pitch halved and self term corrected: max 9.8e-5.
  (The "L11" lines of that file subtract an analytic capacitance and are biased by tan^2 d / (w^2 C); do not
  quote them.)
* `lattice.py` (mine): the cosine modes are exact eigenvectors of that lattice, so one rectangle with any
  number of cavities is a sum over modes of small matrices, no factorisation. Used for the even / odd split
  and for unequal gaps. `out/ref_iib.npz` comes from these sums, not from `exact25d`.
* Independence: both references share the 2.5D model with the program but no code, mesh or reduction. The
  sibling track's `../ref25d` (triangles, analytic series for stacks) is a third implementation; where it
  ran the same kind of board it found the same numbers (its case (a): self impedance 34.6 % median at
  0.1-1 GHz; with one port closed on 1 mohm 33.8 % below 10 MHz).

### 2.2 Both ports open

|Zii| error against the exact solution, median / P90 in percent; first pair 0.1-1 GHz, second 1-3 GHz.
Below 100 MHz everything is below 0.8 % except (iiib), because |Z| is 1/(w C) there.
Sources: `out/t05_summary.txt`, `out/t03_iia.txt`, `out/t03_iib.txt`, `out/t07_region.txt`,
`out/t10_variant_b.txt`, `out/t12_large_gnd.txt`, `out/t14_gnd_zero.txt`.

| case | stack, ports | v0.4.0 adaptive | contact form (prototype) | contact form, GND sheets mu0 d, GND via L = 0 | v0.4.0 with GND sheet Z x 1e-6 |
|---|---|---|---|---|---|
| i | P / G | 11.71/121.7, 39.91/64.2 | 0.02/0.3, 0.35/1.2 | 0.02/0.3, 0.35/1.2 | 0.03/0.4, 0.36/1.6 |
| i, GND area x 9 | P / larger G | 65.94/1119.8, 368.80/624.5 | 0.02/0.3, 0.35/1.2 | 0.02/0.3, 0.35/1.2 | 0.03/0.4, 0.36/1.6 |
| iiih | P / G, 0.2 mm | 11.44/121.3, 43.10/66.8 | 0.02/0.3, 0.26/1.4 | - | 0.03/0.4, 0.28/1.8 |
| v12 | P / G1 / G2, 12 GND vias, ports P-G1 | 5.87/61.5, 20.35/32.1 | 0.02/0.3, 0.35/1.2 | 0.02/0.3, 0.35/1.2 | 0.03/0.4, 0.36/1.6 |
| vt | same, ports P-G2 | 15.66/60.8, 18.62/63.1 | 8.64/40.0, 12.93/31.2 | 13.85/57.9, 18.62/34.5 | 32.65/117.5, 50.65/69.5 |
| ii0 | G1 / P / G2, no GND via | 2.33/35.5, 18.65/38.9 | singular (6.7e16 ohm) | - | 15.24/137.3, 55.79/71.0 |
| ii4 | same, 4 GND vias | 1.39/6.7, 5.92/26.0 | 15.52/67.3, 27.30/39.7 | 0.83/6.6, 13.67/46.5 | 27.99/111.7, 52.06/69.9 |
| ii12 | same, 12 GND vias | 1.68/8.6, 3.22/8.5 | 17.35/67.3, 25.30/48.7 | 0.59/3.1, 2.81/23.9 | 32.68/117.6, 50.65/69.5 |
| iinear | same, plus one GND via 1 mm from each port | 2.81/16.8, 5.53/10.5 | 11.65/61.2, 19.93/31.2 | 0.41/2.1, 1.04/8.2 | 27.53/91.3, 44.14/54.9 |
| iia | gaps 0.05 / 0.2 mm, port across 0.2 | 32.95/81.8, 28.75/36.1 | 40.82/99.6, 37.70/57.1 | 0.50/2.4, 4.37/37.5 | 82.68/209.0, 78.67/89.0 |
| iib | gaps 0.2 / 0.05 mm, port across 0.05 | 9.23/65.7, 23.45/33.3 | 3.96/32.7, 10.98/20.6 | 0.66/3.9, 1.80/11.0 | 7.89/63.8, 20.90/33.0 |
| iii | P / G under half of P | 16.80/127.9, 337.78/776.5 | 13.20/92.6, 241.94/602.9 | - | 13.08/92.6, 241.78/603.0 |
| iiic | iii with the uncovered half of P removed | 4.44/50.9, 61.29/140.2 | 0.01/0.1, 0.24/0.7 | - | - |
| iiib | P / small G1 / full G2 | 41.44/260.9, 123.13/546.4 | 42.04/204.5, 102.07/501.0 | - | 42.04/204.2, 102.12/501.1 |
| vi | one net on two stitched layers / G | 9.95/93.5, 37.67/252.4 | 1.55/25.8, 42.84/238.2 | - | 1.93/31.6, 35.41/118.7 |
| iv | G1 / P / Q / G2 | 1.13/8.5, 6.01/25.2 | not run | - | 19.44/94.4, 41.86/61.3 |

Port inductance at 97 MHz in pH, from Im Z + 1/(w C) with C read at 100 kHz (`out/t14_gnd_zero.txt`;
case i from `out/t12_large_gnd.txt` with the analytic C):

| case | exact | v0.4.0 | v0.4.0 / exact |
|---|---|---|---|
| i | 143.4 | 195.3 | 1.36 |
| i, GND area x 2.25 / x 4 / x 9 | 143.4 | 254.9 / 339.9 / 578.8 | 1.78 / 2.37 / 4.04 |
| v12 | 140.9 | 166.7 | 1.18 |
| vt | 268.8 | 217.2 | 0.81 |
| ii0 / ii4 / ii12 / iinear | 140.9 / 138.4 / 133.7 / 120.5 | 128.3 / 136.5 / 130.4 / 125.6 | 0.91 / 0.99 / 0.98 / 1.04 |
| iia / iib | 251.5 / 73.1 | 185.1 / 88.1 | 0.74 / 1.21 |
| iii / iiih / iiib | 119.9 / 272.8 / 137.2 | 324.6 / 373.2 / 298.3 | 2.71 / 1.37 / 2.17 |
| vi | 140.9 | 183.5 | 1.30 |
| iv | 136.1 | 132.6 | 0.97 |

The sign changes from case to case, so no constant factor calibrates it.

### 2.3 Port 2 closed on 1 mohm

`t16_loaded.py` (no solver run; Z = Z11 - Z12 Z21 / (Z22 + 1 mohm) from the saved matrices),
`out/t16_loaded.txt`. |Z - Z_exact| / |Z_exact|, median in percent per band; R and L at 1 MHz include the
1 mohm. This is what a port sees when a capacitor or a regulator closes the plane somewhere else.

| case | model | 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R, mohm | L, pH |
|---|---|---|---|---|---|---|---|
| i | exact | | | | | 5.498 | 330.3 |
| i | v0.4.0 | 28.10 | 33.38 | 43.26 | 62.68 | 6.999 | 440.5 |
| i | contact form | 0.04 | 0.05 | 0.07 | 0.47 | 5.500 | 330.5 |
| i, GND x 9 | v0.4.0 | 96.37 | 271.81 | 319.52 | 448.00 | 6.988 | 1219.3 |
| i, GND x 9 | candidate F | 27.88 | 33.13 | 42.93 | 62.62 | 6.988 | 439.7 |
| v12 | exact | | | | | 5.318 | 344.2 |
| v12 | v0.4.0 | 29.69 | 16.22 | 20.76 | 37.80 | 6.997 | 382.6 |
| v12 | contact form | 3.56 | 0.05 | 0.07 | 0.47 | 5.500 | 330.5 |
| vt | exact | | | | | 5.335 | 623.4 |
| vt | v0.4.0 | 37.44 | 20.21 | 25.84 | 21.14 | 7.624 | 480.4 |
| vt | contact form | 58.85 | 12.24 | 14.57 | 16.67 | 9.151 | 531.6 |
| ii4 | exact | | | | | 5.309 | 292.9 |
| ii4 | v0.4.0 | 12.68 | 3.41 | 2.10 | 24.55 | 6.015 | 280.6 |
| ii4 | contact form | 6.85 | 20.40 | 25.86 | 34.94 | 5.307 | 230.2 |
| ii4 | contact, mu0 d, via L = 0 | 1.19 | 3.30 | 1.84 | 27.87 | 5.312 | 282.0 |
| ii12 | exact | | | | | 5.301 | 294.9 |
| ii12 | v0.4.0 | 13.09 | 4.05 | 3.59 | 2.95 | 6.029 | 281.4 |
| ii12 | contact form | 7.20 | 21.49 | 27.99 | 31.25 | 5.302 | 229.2 |
| ii12 | contact, mu0 d, via L = 0 | 1.23 | 3.40 | 1.85 | 4.93 | 5.305 | 283.7 |
| iinear | exact | | | | | 5.159 | 269.1 |
| iinear | v0.4.0 | 13.69 | 3.00 | 5.63 | 6.28 | 5.900 | 273.5 |
| iinear | contact form | 5.58 | 17.34 | 21.74 | 24.44 | 5.158 | 219.8 |
| iinear | contact, mu0 d, via L = 0 | 1.03 | 2.95 | 1.52 | 1.70 | 5.163 | 260.1 |
| iia | exact | | | | | 5.378 | 534.2 |
| iia | v0.4.0 | 26.21 | 26.83 | 39.39 | 29.10 | 6.712 | 385.4 |
| iia | contact form | 33.45 | 32.13 | 46.60 | 38.83 | 7.173 | 355.8 |
| iia | contact, mu0 d, via L = 0 | 28.74 | 2.30 | 1.66 | 5.55 | 7.184 | 531.4 |
| iia | pair form, capacitance shares (emulated) | 28.69 | 6.43 | 4.40 | 1.17 | 7.177 | 556.1 |
| iia | pair form, shares c(w) (emulated) | 0.00 | 0.00 | 0.14 | 0.14 | 5.378 | 534.2 |
| iib | exact | | | | | 5.322 | 176.2 |
| iib | v0.4.0 | 18.37 | 16.57 | 26.12 | 28.22 | 6.307 | 200.9 |
| iib | contact form | 7.76 | 12.06 | 10.85 | 17.31 | 4.929 | 151.1 |
| iib | pair form, shares c(w) (emulated) | 0.00 | 0.00 | 0.00 | 0.32 | 5.322 | 176.2 |
| iii | exact | | | | | 4.938 | 289.2 |
| iii | v0.4.0 | 47.62 | 119.73 | 135.73 | 393.11 | 6.270 | 634.2 |
| iii | contact form | 27.59 | 81.73 | 97.96 | 307.85 | 4.769 | 523.9 |
| iiih | v0.4.0 / contact form | 34.51 / 0.07 | 40.12 / 0.08 | 50.13 / 0.11 | 47.05 / 0.35 | 6.275 / 4.769 (exact 4.766) | 733.2 / 523.9 (exact 523.4) |
| iiib | v0.4.0 / contact form | 46.92 / 28.19 | 104.44 / 86.06 | 117.22 / 95.46 | 118.03 / 112.55 | 6.215 / 4.769 (exact 4.640) | 577.0 / 523.9 (exact 295.6) |
| vi | v0.4.0 / contact form | 23.99 / 5.32 | 24.79 / 7.88 | 31.78 / 8.94 | 78.53 / 30.56 | 6.602 / 5.135 (exact 5.318) | 412.2 / 304.4 (exact 344.2) |

(iv is not in the table: its two ports sit on different nets, closing one leaves the other capacitive.)

The loop resistance of (i) at 1 MHz is 4.50 mohm of plane exact (2 sheets x 0.958 mohm per square x
2.3468 squares, closed form) and 6.00 mohm in v0.4.0: the extra 1.49 mohm is 0.958 mohm x (0.7694 +
0.7924 - 2 x 0.0016) squares, the pattern term. It does not go away towards DC.
The loaded value is a small difference of large numbers below 10 MHz; that it is reliable follows from the
rows where two unrelated codes agree (i, contact form: 0.04 %).

### 2.4 Why the contact form is worse in a sandwich

`t09_even_odd.py`: the three parts of the v0.4.0 inductance predicted from the lattice without any package
code (rail, GND network of two sheets with mu0 d / 2, pattern term) reproduce the measured program to
0.5 pH; the same prediction for the contact form (pattern term removed) reproduces the prototype: 112.8
against 113.7 pH (4 ties), 106.4 / 106.8 (12 ties), 100.9 / 101.3 (near ties); |Zii| median 0.00 %, P90
0.5-1.0 %. So the prototype's contact form is right about the rail and wrong about the GND sheets, and the
modal rule hides that behind the pattern term.

### 2.5 What a correct reduced form must contain

Emulations on the lattice (`t09`, `t11`; no package code):

* **pair form** = rail operator as shipped + the cavity between G1 and G2 with
  Z_o = j w mu0 (d1 + d2) + 2 Zss(G) + 2 (Zss(P) - Zst(P)) and the series capacitance, driven at each rail
  contact by the point current c x I. Symmetric sandwich: 0.00-0.01 % in every band, all three tie patterns
  and without ties (`out/t09_even_odd.txt`).
* Unequal gaps (iia; iib in brackets): with capacitance shares 1.52 / 4.8 % and 0.83 / 1.0 % open at
  0.1-1 and 1-3 GHz (0.58 / 3.2, 0.78 / 1.1), but 28.7 % (7.2 %) loaded below 10 MHz; with c(w) from the
  impedances 0.09 / 0.4 % and 0.12 / 0.7 % open (0.04 / 0.2, 0.09 / 0.9), 0.00-0.32 % loaded in every band,
  resistance and inductance at 1 MHz exact to the digits printed (`out/t11_iia.txt`, `out/t11_iib.txt`). c1 is 0.800 from the gaps, 0.766 + 0.026j at 10 MHz, 0.795 + 0.005j at 1 GHz.
* The septum counts: at low frequency the field fills the power sheet, the odd gap is
  d1 + d2 + t_P (plus a third of each GND sheet). The row "contact, mu0 d, via L = 0" of 2.3, which has no
  such term, is 3.7 % short in loop inductance at 1 MHz (18 um copper, 0.1 mm gaps); the low-frequency
  expansion of 2 (Zss(P) - Zst(P)) = j w mu0 t_P gives 3.9 %. The attribution is by that estimate, not by
  a run that isolates it.
* **Sheet transfer impedance between a rail cavity and a GND-GND cavity** that share a GND sheet (P / G1 /
  G2): at low frequency the image current of the rail in G1 and the network current in G1 are the same
  current density; counting their losses separately doubles them. Contact form, ports from P to G2:
  9.151 mohm instead of 5.335 at 1 MHz (+72 %); ports from P to G1: 3.56 % below 10 MHz. Above 10 MHz the
  skin effect separates the two faces and the error is 0.05 %. Only shared unknowns (or an explicit cross
  term between the rail field and the pair field) remove this.

### 2.6 Switches in copies of the prototype and of v0.4.0

* `t10_variant_b.py`, `variant_b/` = the contact-form prototype `main/waves/exact2` plus two switches
  (4 lines): GND sheet inductance mu0 gap instead of mu0 gap / 2, GND via inductance off.
  With both: sandwiches 0.41-0.83 % median at 0.1-1 GHz (11.7-40.8 % as prototyped), but (vt) 13.85 %
  (8.64 % as prototyped): a per-sheet inductance cannot be right for a rail beside a GND-GND cavity and for
  a rail inside one at the same time. GND via inductance on: ii4 2.98 %, ii12 1.45 %, iinear 2.47 %
  instead of 0.83, 0.59, 0.41 %: inside the 2.5D model the lumped via inductance is a double count of the
  field the GND mesh carries. [corrected 2027-01-02: iia 5.05 instead of 0.50 % and vt 18.79 instead of 13.85 % agree, but iib is better with the inductance on, 0.23 instead of 0.66 %; at 1-3 GHz three of the six boards are better with it.]
* `t14_gnd_zero.py`, `variant_g0/` = v0.4.0 with GND sheet r and ell x 1e-6 (2 lines; the sibling track
  used the same switch). Exact for stacks with GND on one side (i, iiih, v12: 0.03 %), useless elsewhere:
  sandwiches lose 45-74 % of the port inductance (70-76 pH instead of 121-141; iia 65.3 instead of 251.5).
  A diagnostic, not a candidate.
* `t12_large_gnd.py` / `t13_gnd_gap.py`, `variant_f/` = v0.4.0 with the gap of a GND sheet taken over its
  faced copper (7 lines in `pair_planes`): see candidate F.
* `t06_pairing.py`, `variant_d/` (earlier attempt): see candidate D.

### 2.7 Cost of the shared-unknown system

One SuperLU factorisation of the system of 1.1 at 1 GHz, same call as the package
(`MMD_AT_PLUS_A`, symmetric mode), one thread (`out/t04_cost.txt`, `out/t15_cost_layers.txt`):

| sheets x nodes per sheet | unknowns | fill per unknown | factor time | factors | peak RSS |
|---|---|---|---|---|---|
| 2 x 30 k | 30,351 | 46.8 | 0.11 s | 22 MiB | 134 MiB |
| 3 x 30 k | 60,702 | 92.6 | 0.53 s | 86 MiB | 333 MiB |
| 4 x 30 k | 91,053 | 138.5 | 1.29 s | 192 MiB | 574 MiB |
| 6 x 30 k | 151,755 | 230.2 | 5.23 s | 533 MiB | 1,537 MiB |
| 2 x 121 k | 120,701 | 61.4 | 0.76 s | 113 MiB | 574 MiB |
| 3 x 121 k | 241,402 | 120.8 | 6.07 s | 445 MiB | 1,376 MiB |
| 2 / 4 / 8 / 12 x 7.7 k | 7,676 / 23,028 / 53,732 / 84,436 | 35.9 / 105.7 / 245.3 / 384.9 | 0.03 / 0.34 / 1.86 / 5.7-6.9 s | 4 / 37 / 201 / 496 MiB | 78 / 171 / 628 / 1,529 MiB |

Fill per unknown grows like the number of cavities, memory like its square. Part of it is the reference's
own doing: Y = Z^-1 is a full matrix over the cavities of a column (nnz(A) per unknown 5, 15, 35, 54 for 2,
4, 8, 12 sheets). Extrapolated, not measured: 12 sheets of 30 k nodes would need about 2.7 GiB of factors
and of the order of a minute per factorisation. A sweep therefore needs a reduced model built from a few
factorisations, as the package already does per rail.

---------------------------------------------------------------------------------------------------

## 3. The earlier prototypes in `main/waves`

Read: `check.py`, `limit.py`, `rulecheck.py`, `cmpcount.py`, `out/*.txt`, packages `exact/` and `exact2/`.

* **Contact form.** `exact2/pi_analyzer/mesh.py:390-400` replaces the per-wave bridges by one element per
  rail pin: `graph.contact(spec, 1 / (r count), node, vertex, keys, shares)` with one image key
  `("image", facing layer, x, y)` per facing GND sheet and the capacitance shares as weights
  (`geometry.py:239`). The rail unknown then is V_P minus the share-weighted GND potential at the same
  x, y; it is the modal rule with every wave kept. `chk1.txt` / `chk2.txt`: contact form with the image at
  the nearest GND vertex equals "all waves" to 0.0000 %.
* **Land-size image.** `ground.py:102-107` gives every image its own GND node with a drill of the land
  radius, so the GND mesh resolves it as a disc. Against the image at the nearest vertex this moves the
  result by median 0.8-1.0 %, P90 4.4-5.1 %, max 27-44 %: a vertex of a coarse GND mesh is a contact of
  about a fifth of the local mesh size, not of the land.
* **Why more waves made the rule worse.** The comparison target in `limit.py` was the prototype's own
  contact form with land. With more waves the pattern term shrinks only logarithmically (Gres 0.82, 0.77,
  0.76, 0.68, 0.58 squares for 2, 4, 6, 20, 64 waves, `out/t08_modal_term.txt`) while the image
  concentrates on a mesh vertex with the wrong radius; `limit_b.txt`: 1-3 waves median 0.8-2 %, 20 waves
  2.2-4.8 %, 64 waves 4.6-7.1 %, signed medians positive for few waves and -5 to -12 % for many. Both ends
  of that comparison contain the GND sheet heuristic, so it could not show that the heuristic, not the
  number of waves, is the problem (2.4).
* **Cost.** One GND drive column per rail pin (`exact2/pi_analyzer/reference.py:23-40`, a column per bridge) and one GND mesh
  well per image, against 5 columns per sheet now. Counts on the synthetic boards (`out/contacts_*.txt`):
  303-318 pin positions per sheet on `default.spd`, 615-619 on the 64-port board, two sheets per rail.
  Times there, contact form / rule (`big1.txt`, `big2.txt`, order read in `rulecheck.py`): 1.2 / 1.5 s,
  1.4 / 1.4 s, 4.7 / 4.1 s, 4.3 / 3.8 s, 4.9 / 3.5 s, 5.2 / 3.5 s, i.e. up to 49 % more.
  Real boards (thousands to tens of thousands of power vias per rail, the task's figure): the local fields
  of the pins are independent, so the reduced GND model needs at least one unknown per pin, while
  `solver.py:336-338` stops growing a model at 1536 unknowns and `solver.py:399` sizes memory as
  3.4 x 8 x vertices x max(500, 36 x drives). 10,000 pins mean a dense 10,000 x 10,000 complex matrix per
  frequency (1.6 GB, of the order of 10^12 operations per factorisation). Estimated, not measured. The
  form scales only if rail and GND are reduced together with the ports as the only drives.
* **Why it was not shipped.** `docs/adaptive-mesh.md` section 09 says the change needs a comparison on real
  boards and is left for the next version. This track adds a reason the prototype could not see: against an
  independent reference it is worse than the rule wherever a power sheet lies between GND sheets.

---------------------------------------------------------------------------------------------------

## 4. Literature

`WebFetch` failed for `epsilon.ece.gatech.edu` and `patents.google.com` (host not in the allowed
network domains). As instructed by the tool after the second failure, no further host was tried. These
hosts, and a publisher or library host for the papers below, have to be allowed in the network
settings before any full text can be read. Until then nothing below supports an equation; the equations of
section 1.1 are mine.

| source | where opened | level | what it supports here |
|---|---|---|---|
| A. E. Engin, K. Bharath, M. Swaminathan et al., "Multilayered Finite-Difference Method (MFDM) for Modeling of Package and Printed Circuit Board Planes", IEEE Trans. EMC 49(2), 441-447, 2007, DOI 10.1109/TEMC.2007.893331 | WebSearch records (university research portal, index page) | abstract or bibliographic record only | that a finite-difference plane model was extended to several plane pairs with coupling through apertures; no equation taken |
| Engin et al., "Finite difference modeling of multiple planes in packages" (conference; venue and year not confirmed) | WebSearch | abstract only | T and X unit cells of one plane pair, plane pairs coupled through apertures |
| Bharath, Engin, Swaminathan et al., 2007 conference paper on M-FDM for SiP | WebSearch | abstract only | the abstract's own limit: accurate "so long as there are no power islands" |
| Bharath et al., 2008, multi-layer fringe-field augmentation for M-FDM | WebSearch | abstract only | fringe fields were added from a 2D electrostatic solver, i.e. are outside the plain method |
| K. Bharath, J. Y. Choi, M. Swaminathan, "Use of the Finite Element Method for the Modeling of Multi-Layered Power/Ground Planes with Small Features", ECTC 2009 | WebSearch | bibliographic record / abstract only | existence of a multilayer triangle FEM (MFEM) for planes |
| J. Y. Choi, M. Swaminathan, IEEE Trans. CPMT 2011 (decoupling placement with MFEM) | WebSearch | bibliographic record only | use of MFEM |
| Patents US7895540, US8219377, US8954308 | search result titles; page fetch blocked | title only | multilayer finite difference / multilayer FEM / triangle elements were patented; anyone shipping such a method should read them first |
| K. Bharath, PhD thesis, "Signal and power integrity co-simulation using the multi-layer finite difference method", Georgia Tech, 2009 | WebSearch | bibliographic record only | - |
| M. Swaminathan, A. E. Engin, "Power Integrity Modeling and Design for Semiconductors and Systems", Prentice Hall 2007, ISBN 978-0-13-615206-4 | WebSearch (table of contents) | table of contents only | chapter 2 has sections on discretisation-based plane models, analytical methods and multiple plane pairs |
| J.-H. Kim, M. Swaminathan, "Modeling of multilayered power distribution planes using transmission matrix method", IEEE Trans. Adv. Packag. 25(2), 2002 | WebSearch | abstract only | planes as a 2D array of RLCG cells, vias as self and mutual inductors |
| GT-CHIPS `PDN-Impedance-Analysis/calc_Z_plane.m` | file in `../ref25d/lit/gh/` (GitHub) | source code read | one plane pair only: pi cells with Rdc = 2 / (sigma t), L = mu0 d, C = eps h^2 / d; cites Kim and Swaminathan 2001. Not multilayer. Licence not checked: comparison only |
| G.-T. Lei, R. W. Techentin, B. K. Gilbert, IEEE Trans. MTT 47, 562-569, 1999, DOI 10.1109/22.763156 | WebSearch | bibliographic record only | cavity model of a plane pair (the series of `t01` is the standard one; derived and coded here, not copied) |
| T. Okoshi, Y. Uehara, T. Takeuchi, IEEE Trans. MTT 24(10), 662-668, 1976; R. Chadha, K. C. Gupta, IEEE Trans. MTT 29(1), 71-74, 1981 | WebSearch | bibliographic records only | segmentation / desegmentation of planar circuits |
| J. Lee, M. D. Rotaru, M. K. Iyer, H. Kim, J. Kim, IEEE Trans. Adv. Packag. 28(2), 298-309, 2005, DOI 10.1109/TADVP.2005.846932 | WebSearch | abstract only | coupling through a cutout between plane pairs |
| A. E. Engin, W. John, G. Sommer, W. Mathis, H. Reichl, "Modeling of striplines between a power and a ground plane", IEEE Trans. Adv. Packag. 29(3), 415-426, 2006, DOI 10.1109/TADVP.2006.872998 | WebSearch | abstract only | a diagonalisation that separates the parallel-plate mode from the stripline mode: the same idea as the even / odd split of 1.1, for a trace instead of a sheet |
| Y.-J. Zhang, J. Fan, "An intrinsic via circuit model for multiple vias in an irregular plate pair through rigorous electromagnetic analysis", IEEE Trans. MTT 58(8), 2251-2265, 2010 | WebSearch | abstract only | via-to-plane attachment as a circuit; not used |
| NASA NASTRAN-95 `mis/ddr2.f`, `mis/ddr1a.f`, `mis/ssg2b.f` | raw.githubusercontent.com/nasa/NASTRAN-95/master/mis/ (HTTP 200; local copies in `lit/nastran95`, `lit/check`, identical) | source code read | mode acceleration: DDR2 "DYNAMIC DATA RECOVERY--PART 2 --MODE ACCELERATION"; DDR1A forms the load minus the inertia and damping forces of the modal solution, DDR2 solves with the stiffness factor. The internals of the matrix multiply were not read |
| NASA NTRS record 19890064351 | WebSearch | abstract only | mode acceleration differs from mode displacement by a static correction term |
| Cornwell, Craig, Johnson (mode acceleration); Leger, Wilson 1988 | - | not verified (no source opened) | not used |

What the abstracts do not say and I therefore do not claim: how MFDM or MFEM treat the sheet transfer
impedance, non-matching meshes, power islands, or vias.

---------------------------------------------------------------------------------------------------

## 5. Candidates, from the smallest change to the largest

**F. Gap of a GND sheet over the copper it faces** (new; `variant_f`, 7 lines in `pair_planes`).
`gap = faced area x fill / sum(overlap area / distance)` instead of the whole sheet area.
Evidence (`out/t13_gnd_gap.txt`, `out/t16_loaded.txt`): GND area 2.25, 4, 9 times the power sheet, Zii
median at 0.1-1 GHz 25.64, 36.39, 65.94 % becomes 11.63, 11.64, 11.63 % (the value of equal areas, 11.71 %);
loaded, x 9: 96-448 % per band becomes 28-63 %, L at 1 MHz 1219 pH becomes 440 pH (exact 330). Eight other
boards bit-identical (ii12, iia, iib, v12, vt, iii, vi, iv), iiib changes by 2.5e-6.
Correctness: removes A4 for GND; does not touch A2. Cost: none.
Risk: it also changes the inductance the GND sheet offers to currents outside the cavities (role (c) of
section 0), for which neither the old nor the new value has a basis.
Verdict: confirmed improvement inside the 2.5D model on synthetic boards; effect on real boards not yet
verified.

**D. Pairing across empty intermediate layers** (earlier attempt; `variant_d`, 11 lines).
Every pair of layers, overlap minus what the layers between hide.
Evidence (`out/t06_pairing.txt`): iiib |Z| error 45.87 % becomes 0.00 % below 10 MHz; above
100 MHz 11.39 / 172.2 % and 63.73 / 366.6 % remain (A2, A5). Five other boards bit-identical.
Cost: more pairs in `pair_planes` (quadratic in layers, polygon differences). Risk: small features seen
through antipads become pairs; not looked at.
Verdict: confirmed improvement of the low-frequency capacitance in the one configuration that needs it.

**A. Static (mode-acceleration) correction of the five-wave coupling.**
Keep the waves, add the static response of the dropped ones. Source for the structural version: NASTRAN-95
DDR2 / DDR1A (source code read). Here the truncation sits in the coupling projector, and the missing term is
exactly the pattern term of 1.2, a real matrix Gres between the pins times Z_G(w). Correcting all pins is
the contact form (B) with one static solve per pin; correcting only the diagonal is not the same and was
not tried.
Evidence: the formula predicts the measured term to 0.5 % (`out/t08_modal_term.txt`); what removing it does
is B's row in 2.2 and 2.3.
Verdict: no improvement as a change of its own; it is B by another route.

**B. Contact form (point images) as prototyped.**
Evidence: 2.2, 2.3. Exact where GND lies on one side of the power sheet (0.02 % open, 0.04 % loaded against
11.7 % / 28 %). Worse in every sandwich between 10 MHz and 3 GHz (loaded 17-28 % against 3-6 %; unequal gaps
33-47 % against 26-39 %), singular with a floating GND sheet, +72 % loop resistance at 1 MHz across a
GND-GND cavity.
Cost: one GND drive and one GND mesh well per pin; does not scale as built (section 3).
Verdict: no improvement overall as a change of its own (better on 7 of 13 boards, worse on 5, singular on
1); a necessary part of G.

**C. Gap, capacitance and shares per region (per triangle) instead of per sheet.**
Emulated only, by deleting the uncovered half of the power sheet (`out/t07_region.txt`): v0.4.0 16.80 /
337.78 % becomes 4.44 / 61.29 %, and with the contact form 0.01 / 0.24 %. The real change needs the mesh to
follow the boundary of each overlap (already computed as `region` in `pair_planes`) or coefficients by
triangle centroid, the waves of `fields._modes` with variable coefficients, and a rule for copper that
faces nothing.
Verdict: promising; necessary for any partial overlap, which is the normal case on a board.

**G. Pair form.** Rail operator as shipped (per region), pair cavities between vertically adjacent GND
sheets instead of per-sheet self operators (with the septum term and the series capacitance when a power
sheet lies between), point images with shares c(w) from the impedances, and a separate, explicitly
heuristic operator for currents that belong to no cavity.
Evidence: emulation on the lattice, 2.5: 0.00-0.32 % median open and loaded, equal and unequal gaps, with
and without ties. With capacitance shares instead of c(w): 28.7 % loaded below 10 MHz.
Limits found: (1) a pure difference operator admits only column-balanced loads, so the five-wave pattern
cannot drive it; it needs point images, hence B's cost problem; (2) the rail-cavity / GND-cavity cross term
through a shared GND sheet (2.5, last item) is missing below about 10 MHz; (3) where the stack changes
along a boundary the shares jump and the two fields couple along the line; (4) two facing power sheets stay
a coupled system.
Cost: new GND assembly across two non-matching GND meshes; reduction with port-only drives.
Verdict: promising. Not implemented on the package's meshes.

**E. Shared-unknown multilayer FEM (the equations of 1.1 as they are), reduced with the ports as drives.**
Correct by construction for (i)-(v) including low frequency; it is what both references are.
Needs one triangulation of the overlay of all sheet outlines, or a projection between non-matching meshes;
replaces `mesh.planar`'s per-sheet assembly, `fields.py`, `_interface`, `_couple` and the split into rail
and GND reductions; 263 lines for the structured reference, 416 for the sibling's triangle version, without
meshing, reduction, components or vias.
Cost: 2.7. Risk: largest change; overlay meshing of real outlines; memory on many layers; patents in
section 4 unread.
Verdict: promising. Confirmed as a reference, not as a replacement.

Recommended order if code is to change: F and D now (each verifiable on real boards by a before / after
run); then decide between G and E on a prototype that runs cases i, ii12, iia, iib, vt, iii and iv of this
folder, loaded and open, against `exact25d`. B alone should not be shipped.

---------------------------------------------------------------------------------------------------

## 6. Confirmed here, and what needs PowerSI or measurement

Confirmed in this container (exact 2.5D reference, synthetic rectangles, ports straight through the
cavity): every number of section 2; the mechanisms of 1.2 and 2.4; F and D.

Not yet verified, needs real boards, PowerSI results or measurement on the offline computer:

* whether F and D move real-board results towards PowerSI;
* pins at different positions: the current between a power via and a GND via on an outer face, the via
  loop models of `returns.py`, and whether the pattern term on a real board double counts them or stands in
  for something missing. No 2.5D reference can answer this;
* fringing at sheet edges and the field outside the stack (A13);
* the cost of any coupled formulation on a real stack (layer count, pins per rail, mesh size);
* power-power coupling beyond the one symmetric stack.

Checks that need real board files or a GPU are to be written up as a document and script for
Codex on the user's offline computer, and are called "not yet verified" until then. The list above is that
list for this track.

---------------------------------------------------------------------------------------------------

## 7. Not done

* No full text of any paper, thesis, book or patent was read (hosts blocked).
* G and E were not implemented in the package's mesh and solver; C not at all. No non-matching-mesh
  coupling was tried.
* No real board, no PowerSI file, no measurement, no 3D solver. The `ref3d` track had produced only cavity
  checks when I looked; not used.
* Diagonal-only static correction (a cheap form of A) not tried.
* (iv) only for the symmetric stack; no contact-form run for it.
* Apertures and perforations (`electric_fill`, `apertures.py`), `returns.py`, component models and the
  reductions themselves were not examined.
* Layers of different thickness or conductivity (A11) not tested.
* The 12-sheet, 30 k-node cost and the real-board cost of the contact form are extrapolations.
* The outputs of `t01`-`t07` are the earlier attempt's; I read them and re-ran only `t03_cases.py iia`,
  `iib` and `run_proto.py iia`, `iib`.
* The package's test suite was not run: no package code changed.

Open questions: see the structured result.

Learned from this track's runs: open-port
comparisons hide plane inductance and resistance errors below the first resonance, a loaded port shows
them; the gap of a GND sheet grows with its uncovered area (`geometry.py:83`).

---------------------------------------------------------------------------------------------------

## 8. Reproduction

    cd research/multilayer
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    PY=.venv/bin/python
    $PY t01_reference_check.py            # reference against the analytic series          (25 s)
    $PY t02_case_i.py                     # case i, three gaps
    $PY t03_cases.py <case>               # exact25d + v0.4.0 for one case of cases.TODO    (up to 140 s)
    $PY run_proto.py <case>               # contact-form prototype (main/waves/exact2)
    $PY t04_cost.py; $PY t15_cost_layers.py [sheets:coarsening ...]
    $PY t05_summary.py                    # table of all cases
    VARIANT=variant_d $PY t06_pairing.py; $PY t07_region.py
    $PY t08_modal_term.py                 # pattern term
    $PY t09_even_odd.py                   # symmetric sandwich, even / odd
    $PY t10_variant_b.py <case>           # prototype with the two switches
    $PY t11_asymmetric.py iia|iib         # unequal gaps, pair form
    $PY t12_large_gnd.py; $PY t12b_large_gnd_contact.py
    VARIANT=variant_f $PY t13_gnd_gap.py  # candidate F
    VARIANT=variant_g0 $PY t14_gnd_zero.py
    $PY t16_loaded.py                     # port 2 closed on 1 mohm, from the saved matrices

Each run is one process, at most 140 s and 1.6 GB. Copies of the package: `variant/` (= v0.4.0, verified
with `diff -r`), `variant_d/` (11 lines), `variant_f/` (7 lines), `variant_g0/` (2 lines + 1 constant),
`variant_b/` (`main/waves/exact2` + 4 lines).
