# Track ref25d: an exact 2.5D multilayer reference, the analytic series, and PI Analyzer v0.4.0 measured against them

Date 2027-01-01. Research only: this track edited nothing under `<repo>` (HEAD `ffd08a5`).
Everything is in `research/ref25d/` (called `.` below).
A first attempt at this track was cut off by a machine restart; its files survived. Every number
below was produced again in the second run with the final code (`out/*_first_attempt*` are the old
outputs, kept for comparison only).

Contents: 1 findings, 2 the reference model, 3 the analytic series, 4 how far the reference can be
trusted, 5 v0.4.0 against the reference, 6 negative results, 7 not done, 8 how to reproduce,
9 files, appendices A (condensed tables) and B (where the full tables are).

## 1. Findings

1. **A reference exists and is checked.** `mlplane.py` (own code, numpy/scipy/shapely) solves the
   multilayer plane equations on one conforming triangular mesh with every sheet potential as an
   unknown. Against the analytic series on six of the seven boards: median difference at most
   0.38 % in every band, loop inductance and resistance within 0.12 %, transfer through a shared
   sheet (1e-4 to 1e-8 ohm) right to 0.005 % in the median. The seventh board (slot) has no
   series: two meshes agree to 0.13 % in the median or better.
2. **The differences of v0.4.0 are model differences, not mesh differences.** `uniform`,
   `adaptive` and `fine` give the same answer to within a point or two. Their distance to the
   reference is 10 to 140 % in the median above 100 MHz on most boards, and the loop inductance
   seen at a port is between 0.78 and 2.36 times the exact value.
3. **Cause A, the largest: the return path is counted twice.** The rail already has the resistance
   and the loop inductance of the plane pair (`mesh.py:357-359`); the GND sheet is then meshed
   again and put in series. On a plain power/GND pair the loop inductance comes out 1.41 times,
   the board resistance 1.41 times the exact value; the inductance 2.1 to 2.2 times for a power
   island over a larger GND sheet. With the GND sheet impedance switched off (diagnostic copy of
   the program) the plain pair is right to 0.05 % in both and to 0.5 % in every band.
4. **Cause B: one gap per sheet.** `geometry.pair_planes` gives a sheet the single gap
   area / sum(overlap / distance). A sheet half over GND becomes a whole sheet at twice the gap
   (inductance 1.9 times, resonances of the wrong rectangle); a slot in GND becomes 3 % more gap
   and no slot.
5. **Cause C: every facing sheet is taken as a return.** A rail between two GND sheets, or under
   another rail, gets half the gap whether or not those sheets are joined near the port. Alone
   this halves the inductance (0.49, 0.56). In v0.4.0 it is hidden by cause A: the two errors
   cancel to 0.93 to 0.98 in the inductance, and the resistance and the resonances stay wrong.
6. **Cause E: coupling through a shared sheet.** Two ports on opposite faces of one power sheet
   are coupled like two ports of one cavity (transfer impedance 50 times too large at 100 MHz,
   4e4 times at 1 GHz). Two rails on opposite faces of the GND sheet are not coupled at all at
   low frequency (0.9 % of the exact value) and 17 times too strongly at 1 GHz.
7. **A convergence test on successive meshes cannot see any of this.** `fine` reports a last
   change of 0.26 to 1.06 % on boards where the result is 10 to 140 % from the reference.
   Mesh-to-mesh agreement measures the discretisation only. It is a necessary check, not a
   sufficient one.
8. **Limits of the reference itself, measured with FastHenry (3D, quasi-static).** Equal outlines:
   resistance within 1 %, inductance 1 to 4 % below the 2.5D value for gaps of 0.125 to 0.5 mm on
   a 20 mm board (fringing). Different outlines (slot, island): the model is right only above a
   transition, 0.1 to 1 MHz in the slot test; below it the sheets conduct on their own
   (resistance up to 12 % lower on these boards; inductance across a slot several times higher,
   in a band where resistance dominates). The island case was not run in FastHenry.
9. **A defect found and fixed in the reference:** the plain nodal system loses the coupling
   between cavities below about 1 MHz to round-off (errors of 1e1 to 1e7). Fixed by taking the
   conductor-constant potentials out of the system (section 2.6).
10. All of this is on seven synthetic boards. No real board, no PowerSI result and no 3D full-wave
    solver was available: **not yet verified** against any of them.

## 2. The reference model

### 2.1 Equations (own derivation)

A column of the board holds copper sheets k = 1..m from the top (thickness t_k, conductivity
sigma_k) separated by dielectric gaps i = 1..m-1 (thickness d_i, permittivity eps_i (1 - j tand_i)).
Assumptions: every gap is thin against the wavelength and against every lateral length, so E in a
gap is vertical and uniform across it and H is horizontal; there is no field above the top sheet
and none below the bottom one.

Unknown fields: the potential V_k(x, y) of every sheet. Cavity i has the voltage
v_i = V_i - V_(i+1) and the sheet current K_i (A/m) that flows on the lower face of sheet i and
returns on the upper face of sheet i+1. Sheet k therefore carries K_k on its lower and -K_(k-1) on
its upper face; the net current of the column is zero.

Faraday's law round a vertical loop in gap i, and charge conservation:

    -grad v_i = (jw mu0 d_i + z11(i) + z11(i+1)) K_i - z12(i) K_(i-1) - z12(i+1) K_(i+1)      (1)
    div K_i + jw eps_i (1 - j tand_i) / d_i  v_i = J_i                                        (2)

J_i is the current density that ports and vias drive through gap i. z11 and z12 come from the
exact 1D diffusion of the field through a sheet that carries current on both faces:

    E(face a) = z11 K_a + z12 K_b,   z11 = (g / sigma) coth(g t),   z12 = (g / sigma) / sinh(g t),
    g = sqrt(jw mu0 sigma)

Both are 1/(sigma t) at DC; to first order in frequency z11 = 1/(sigma t) + jw mu0 t / 3 and
z12 = 1/(sigma t) - jw mu0 t / 6 (the internal inductance); far above the skin-depth frequency
z11 = (1 + j)/(sigma delta) and z12 falls as exp(-t / delta): the two faces separate. So DC
resistance, internal inductance, skin effect and the screening between the two faces of a sheet
are one expression. Skin effect is therefore not an option that is switched on: `surface="coupled"`
(default) is (1); `"decoupled"` sets z12 = 0; `"none"` removes conductor loss.

In matrix form, with v = B V (B the (m-1) x m difference matrix), Zc the tridiagonal matrix of (1)
and Yc the diagonal one of (2):

    -grad v = Zc K,   div K + Yc v = J     =>     -div(inv(Zc) grad v) + Yc v = J             (3)

Consequences that are properties of the model and not choices of the code:

* copper that faces no other copper carries no current and has no unknown there;
* where a middle sheet is absent (aperture, edge of a smaller sheet) the column has one sheet
  less: the cavities above and below are one cavity, its gap the sum (the missing copper counted
  as resin). The weak form gives the right conditions at the edge of the sheet by itself: the net
  current of the sheet has no normal component there, so current on its upper face continues on
  its lower face, and the voltages add;
* Zc is complex symmetric, so the port matrix is reciprocal (asserted in `example.py`).

### 2.2 Discretisation

One Delaunay mesh of the union of all sheets in which every sheet outline is a chain of edges
(`triangulate`). Linear (P1) elements for every V_k. A triangle with sheets k_1..k_m contributes

    (B' inv(Zc) B) (x) K_T  +  (B' Yc B) (x) M_T

K_T = integral of grad N_a . grad N_b (cotangent stiffness), M_T = integral of N_a N_b.
`mass="consistent"` uses M_T = A (1 + delta_ab) / 12, `"lumped"` A delta_ab / 3, `"mixed"` their
mean. All reference runs use **mixed**. For linear elements in one dimension the dispersion
errors of the other two are opposite and equal to leading order (textbook property, stated without a
source and not checked). The measurement agrees (section 4.1: 0.26 %
against 0.55 % consistent and 0.33 % lumped for the self impedance at 1 to 3 GHz, 0.11 % against
0.46 % and 0.42 % for the transfer impedance).

Only differences of the V_k of a column enter, so one potential per mesh node is arbitrary: one
unknown per node (per tied disc) is set to zero.

### 2.3 Contacts: equipotential discs on a locally fine mesh

A port, via or part is vertical: it joins a disc of radius r on one sheet to a disc on another
sheet at the same (x, y). All nodes of a sheet inside the disc are one unknown. There is no
point-contact formula and no fitted radius.

The mesh round a disc is a set of node rings, radii in geometric progression, alternate rings
turned by half a step, out to the grid spacing h (`rings`). All nodes of a ring are equivalent, so
two consecutive rings are joined by a conductance g that is known exactly from the cotangent
weights. g is larger than the 2 pi / ln(q) of the continuous annulus, so the first ring is drawn
in until the ring zone has exactly the resistance ln(r_last / r) / (2 pi) of the annulus round the
true disc. For r = 40 um, h = 0.5 mm, 32 nodes a ring: 28 rings, first ring at 39.0 um, last at
2.7 mm.

A sheet that a port or via passes without connecting to it is tied to one floating potential over
the disc (the rim of an anti-pad of that size). Left free, the two cavities would be coupled
through the disc even with the port open; this was the cause of errors of 1 to 1e10 in the
transfer between cavities above 100 MHz in an intermediate version.

### 2.4 Vias, parts, closing of ports

`branch(x, y, r, a, b, z)`: a lumped impedance z(w) between two discs, or an ideal tie (z = None).
The barrel is not modelled; its R and L are what is passed. `connect(Z, keep, links, loads)`
closes ports of a solved multiport: a load across a port, or a link between two ports that share a
terminal. A branch inside the mesh and the same load applied afterwards agree to 2e-13
(`out/mlplane_selfcheck.txt`).

### 2.5 Sources

What was opened, and how far each was verified:

| source | where opened | level | what it supports |
|---|---|---|---|
| GT-CHIPS/PDN-Impedance-Analysis, `calc_Z_plane.m` (commit a2df26c) | `lit/gh/GT-CHIPS_PDN-Impedance-Analysis/` | source code read | plane pair per square: series Rdc + Rac + jw mu0 d with both planes in R, shunt jwC + G; its comment cites Kim and Swaminathan, IEEE Trans. Adv. Packag. 24(3), 2001 (paper not opened) |
| drewsum/KiPI, `kipi/ac/solver/fem.py` (commit 6737430, GPL-3) | `lit/gh/drewsum_KiPI/` | source code read (docstring and structure; not run) | a sheet with two faces and a 2 x 2 sheet impedance [[Z11 + jw mu0 h/2, Z12], [Z12, Z11 + jw mu0 h/2]], element matrix inv(Z) (x) stiffness; its author reports a low-frequency cancellation problem of the per-face formulation and avoids it by a change of unknowns |
| MohamoudAli12/FaradEye, `faradeye/si/cavity.py` (HEAD) | `lit/raw/faradeye_cavity.py` | source code read | the double cosine series of a rectangular plane pair, Z = jw mu h/(ab) sum chi_m^2 chi_n^2 f_mn^2 / (k_mn^2 - k^2); its docstring attributes it to Okoshi and to Lei, Techentin and Gilbert 1999 (attribution not verified) |
| lowprocess/kicad2ems, `pcbqs/pdn/cavity.py` (HEAD) | `lit/raw/kicad2ems_cavity.py` | source code read | plane pair as a 2D cavity on linear triangles with ports at vias |
| Engin, Bharath, Swaminathan, "Multilayered Finite-Difference Method (MFDM) for Modeling of Package and Printed Circuit Board Planes", IEEE Trans. EMC 49(2), 441-447, 2007, DOI 10.1109/TEMC.2007.893331 | search engine only | abstract or bibliographic record only | nothing here rests on it |
| Bharath, Choi, Swaminathan, multi-layer finite element method (MFEM); US patents 7,895,540 and 8,219,377 | search engine only | abstract or bibliographic record only | nothing here rests on it |
| FastHenry 3.0.1 (ediloren/FastHenry2, commit 363e43e) | `lit/gh/ediloren_FastHenry2/`, built in `fasthenry/build/` | README read, licence header read (`src/fasthenry/induct.h`: "internal, noncommercial purposes"), built and run | used as a tool, section 4.4 |

The hosts that carry the MFDM and MFEM full texts and the patents (`epsilon.ece.gatech.edu`,
`patents.google.com`) could not be reached from the development environment. Equations (1) to (3), the column
matrices, the treatment of apertures, the discs and the deflation of section 2.6 are therefore
**an own derivation from the plane-pair equations**. Whether they coincide with MFDM or MFEM was
not verified. What is verified is the result: agreement with the analytic series (section 4).

### 2.6 A defect of the plain nodal system, and its repair

A potential that is constant on every conductor (a sheet together with what is tied to it) has no
gradient. The stiffness S does not see it; only the capacitances and the lumped branches do. In
floating point S times such a vector is not zero but about 1e-16 |S|, and the solve divides that by
(w C)^2. Result of the plain system on a three-sheet stack (`out/check_stack.txt`), largest
relative error over all entries:

| | 1 kHz | 10 kHz | 100 kHz | 1 MHz | 30 MHz | 100 MHz | 600 MHz |
|---|---|---|---|---|---|---|---|
| plain system (`deflate=False`) | 9.2e6 | 1.4e4 | 1.3e3 | 9.1 | 1.0e-3 | 1.2e-3 | 1.6e-3 |
| deflated (default) | 2.4e-2 | 2.2e-3 | 1.2e-3 | 1.2e-3 | 1.2e-3 | 1.2e-3 | 1.2e-3 |

Repair: the conductor-constant vectors N (one per conductor, found as connected components) are
taken out. x = y + N a with y = 0 at one root unknown per vector; the equations of the roots are
replaced by N' (A x - b) = 0, in which S N = 0 and N' S = 0 are used exactly:

    [Aoo  Wo  ] [yo]   [bo  ]
    [Wo'  N' W] [a ] = [N' b]        W = (A - S) N,  o = all unknowns but the roots

The system stays complex symmetric and sparse; the border is written into the rows of the roots
and scaled to the size of the other entries. Cost with it: 1.7 to 2.3 s a frequency for the
three-sheet boards (46,260 to 52,232 unknowns). A first version that appended the border as extra
rows tripled the fill of the LU and was dropped. The remaining 2.4e-2 at 1 kHz and 1.2e-3 above are not round-off: see 4.2.

The same kind of problem is described in the KiPI source (level: source code read), which changes
unknowns to mean and difference of the face potentials. The two remedies were not compared.

## 3. The analytic series (`cavity.py`)

### 3.1 One rectangular plane pair: `zcavity`

For one cavity (3) is -lap v + al2 v = Zser J with Zser = jw mu0 d + Zs_up + Zs_low,
Ysh = jw eps (1 - j tand) / d, al2 = Zser Ysh (= -k^2). On the open rectangle [0,a] x [0,b] the
Green's function is the double cosine series

    G = sum_mn e_m e_n / (a b) cos(km x) cos(km x') cos(kn y) cos(kn y') / (km^2 + kn^2 + al2)

(e_0 = 1, else 2; km = m pi / a) and Z_ij = Zser <G>, averaged over the ports. This is the
classical cavity formula with the conductor loss kept exactly in the prefactor and in k (same
form as in the FaradEye source above; derivation own). `zcavity` sums one direction in closed form,

    G = sum_m e_m / a cos(km x) cos(km x') cosh(gm y<) cosh(gm (b - y>)) / (gm sinh(gm b)),
    gm = sqrt(km^2 + al2)

so a 40 um port needs about 1e4 terms instead of 1e9.

Port of finite size: a uniform current on a circle of radius r, the voltage averaged over the
circle. Every solution of the homogeneous equation has the circle average I0(al r) times its
centre value, so Z_ij = Zser I0(al r_i) I0(al r_j) G(c_i, c_j), and the self term is
Zser I0(al r) times the average of G(c + r e^(j theta), c) over theta.

Checks (`python cavity.py`, `out/cavity_selfcheck.txt`): single sum against the plain double series
with J0 factors (1500 x 750 modes): 1.3e-10, 6.2e-8, 5.5e-5, 8.7e-5, 2.7e-3 at 0.1 MHz, 10 MHz,
300 MHz, 1.9 GHz, 3 GHz. The growth with frequency is the truncation of the double series, not
an error of the single sum: on the 80 x 50 mm board with 1 mm ports the 3 GHz difference falls
from 5.5e-3 to 2.4e-3 when the double series is taken to 3000 x 1875 modes
(`out/validate_coarse.txt`, first lines). Plane capacitance at 1 kHz within 1e-3.

### 3.2 N sheets of one outline: `zstack`

For a uniform stack (3) is -lap v + (Zc Yc) v = Zc J. With Zc Yc = T diag(lam) T^-1 every
eigen-voltage is one scalar cavity with al2 = lam_k:

    Z_pq = b_p' T diag_k(<G_k>_pq) T^-1 Zc b_q,    b_p = +-1 on the cavities the port crosses

Exact for cases d, e, g (cases a, b, c are one pair: b the 40 x 30 mm island, c the 40 x 50 mm
overlap). Checks: two sheets = `zcavity` to 1e-9; three equal sheets with a top-to-bottom port =
twice one pair whose middle sheet has z11 - z12; without conductor loss a port into the upper
cavity leaves the lower one exactly dead; reciprocity with loss; a top-to-bottom port = the sum of
the two cavity ports at that point.

Use by other tracks: `from cavity import zcavity, zstack` (signatures in `README.md`).

## 4. How far the reference can be trusted

### 4.1 One plane pair against the series (`scripts/validate.py`, `out/validate_*.txt`)

Board of case a (80 x 50 mm, 18 um copper, 0.1 mm, er 4, tand 0.02, three 40 um ports), 46
frequencies from 100 kHz to 3 GHz. Largest relative difference to the series in percent:

| h, mm | nodes a ring | mass | nodes | s / frequency | bare self < 100 MHz | bare self 0.1-1 GHz | bare self 1-3 GHz | bare transfer 1-3 GHz | closed self < 100 MHz | closed self > 100 MHz | closed transfer |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.0 | 16 | consistent | 5,406 | 0.04 | 0.031 | 4.07 | 2.01 | 1.79 | 0.373 | 4.07 | 3.49 |
| 1.0 | 32 | consistent | 7,490 | 0.07 | 0.001 | 0.21 | 1.71 | 1.76 | 0.006 | 1.48 | 2.84 |
| 0.5 | 16 | consistent | 19,168 | 0.27 | 0.003 | 0.42 | 0.43 | 0.46 | 0.039 | 0.44 | 0.77 |
| 0.5 | 32 | consistent | 20,944 | 0.25 | 0.009 | 1.26 | 0.55 | 0.46 | 0.113 | 1.29 | 1.11 |
| 0.5 | 32 | lumped | 20,944 | 0.26 | 0.009 | 1.27 | 0.33 | 0.42 | 0.113 | 1.29 | 1.11 |
| 0.5 | 32 | mixed | 20,944 | 0.28 | 0.009 | 1.26 | 0.26 | 0.11 | 0.113 | 1.29 | 1.11 |
| 0.35 | 32 | mixed | 40,130 | 0.64 | 0.000 | 0.06 | 0.02 | 0.10 | 0.005 | 0.06 | 0.05 |
| 0.35 | 48 | mixed | 43,100 | 0.68 | 0.005 | 0.62 | 0.13 | 0.12 | 0.056 | 0.64 | 0.55 |

"closed" = port 3 closed on 1 mohm: below 100 MHz that column is the error of the loop resistance
and inductance.

* The error of the loop inductance is 0.005 to 0.37 % and **not monotonic** in h or in the ring
  count. It is set by how the last ring meets the grid, not by h. Quote the difference between two
  meshes as the uncertainty; do not extrapolate.
* Above 1 GHz the grid spacing matters (1.7 to 2.0 % at 1 mm, 0.3 to 0.6 % at 0.5 mm) and the
  mixed mass halves it.
* The larger figures between 0.1 and 1 GHz sit on the narrow minima between resonances, where a
  small shift in frequency is a large relative change. Medians are 10 to 20 times lower (4.3).

### 4.2 Three sheets, every entry (`scripts/check_stack.py`, `out/check_stack.txt`)

20 x 12 mm, three sheets (18 / 35 / 18 um; gaps 0.1 mm, er 4 and 0.2 mm, er 3.5), four ports
between different pairs of sheets, 0.1 mm discs, against `zstack`. With deflation the largest relative error over all entries is 2.2e-3 at
10 kHz and 1.2e-3 from 100 kHz to 600 MHz, on three meshes alike (h 0.40 mm / 16 a ring,
0.20 / 32, 0.14 / 48). It does not fall with h because it is not mesh error: the series has
transparent ring ports, the mesh has equipotential discs, and the other discs short a little of
the field. It falls with the radius, as it must:

| disc radius | 200 um | 100 um | 50 um | 25 um |
|---|---|---|---|---|
| cross-cavity entry at 100 kHz, two ports only | 0.146 % | 0.040 % | 0.020 % | 0.0067 % |
| with the two other ports present | 0.46 % | 0.117 % | 0.036 % | 0.011 % |

The cross-cavity entry is 7.8e-5 ohm next to 2e5 ohm of self impedance at 10 kHz. At 1.5 and 3 GHz
it is 7.6e-12 and 9.6e-15 ohm: below about 1e-11 of the self impedance the solver returns noise.

### 4.3 The seven boards (`out/reference_runs.txt`, `out/compare_*.md`)

Reference runs: h 0.5 mm, 32 nodes a ring, mixed mass, 181 frequencies.

| case | nodes | unknowns | time, 181 frequencies |
|---|---|---|---|
| a, b, c (two sheets) | 20,944 to 20,991 | 7,908 to 20,872 | 62, 16, 30 s |
| f (two sheets, slot) | 21,761 | 21,155 | 78 s |
| d (three sheets, 16 ports) | 26,308 | 52,232 | 407 s |
| e, g (three sheets) | 23,238, 23,240 | 46,260, 46,288 | 305, 333 s |

Against the series (column "mlplane" of appendix A): medians at most 0.38 % in every band and
group; maxima up to 2.9 % (a, b, c, e, g) and 6.2 % (d with stitching vias), all on resonance
flanks. Transfer through a shared sheet: case d 0.005 % median (value 6.9e-5 ohm at 100 kHz,
1.8e-8 ohm at 3 GHz), case g 0.0015 %. A second mesh, h 1 mm with 32 a ring (a, b, c, e, g):
medians at most 0.05 %, maxima at most 1.2 %, that is, closer to the series than the h 0.5 mm
mesh (4.1 on the lack of order). Case d at h 1 mm with 16 a ring (32 does not fit: a stitching
place is 5 mm from the outline): medians up to 1.2 %, maxima up to 20 % at single resonance points.

Case f has no series. Against the h 0.5 mm mesh: h 0.35 mm with 48 a ring differs by 0.005 to
0.054 % below 100 MHz (closed loop), 0.02 to 0.13 % median above, 2.8 % at most; h 1 mm by up to
0.31 % below 100 MHz, 0.1 to 0.6 % median above, 17 % at most at one resonance point.

### 4.4 Second opinion on the quasi-static part: FastHenry

FastHenry 3.0.1 built from source in about one minute
(`make -f Makefile.x64 fasthenry CC=gcc CFLAGS="-O2 -DFOUR -m64 -std=gnu89 -fcommon -w -fpermissive"`).
Its licence allows internal, non-commercial use: a research comparison only, never a part of the
program.

Known case (`fasthenry/results.txt`): bar 10 x 1 x 1 mm, L = 5.7043 nH against 5.6946 nH of the
closed formula for a straight rectangular bar, 2e-7 l (ln(2 l / (w + t)) + 1/2 + 0.2235 (w + t) / l)
(0.17 %; the formula is attributed to Grover and was not checked against a
source); R = 172.414 uohm = rho l / A exactly.

Plane pair (`fasthenry/fh_planes.py`): two 20 x 20 mm planes, 35 um, a source bar and a shorting bar
between them, 100 kHz. The bars and their contact cells differ between the tools, so only the
difference between two positions of the short is compared (what the planes add). FastHenry / 2.5D:

| gap between centre planes | cells an edge | dR, short moved 2.5 to 5 / 10 / 15 mm from the source | dL, same |
|---|---|---|---|
| 0.125 mm | 40 | 0.994 / 0.989 / 0.982 | 0.989 / 0.983 / 0.973 |
| 0.125 mm | 80 | 0.996 / 0.994 / 0.990 | 0.991 / 0.988 / 0.982 |
| 0.25 mm | 40 | 0.993 / 0.989 / 0.982 | 0.984 / 0.978 / 0.966 |
| 0.5 mm | 40 | 0.994 / 0.989 / 0.982 | 0.976 / 0.968 / 0.953 |
| 0.5 mm | 80 | 0.996 / 0.994 / 0.991 | 0.975 / 0.969 / 0.957 |
| 1.0 mm | 40 | 0.994 / 0.990 / 0.983 | 0.966 / 0.952 / 0.932 |

The resistance converges to the 2.5D value as the FastHenry grid is refined (1.8 % to 1.0 %). The
inductance does not: 3D gives 1 to 2 % less at a gap of 0.125 mm and 2.5 to 4.3 % less at 0.5 mm,
more for the position nearest the edge. That is the field that bulges out at the open edge, which
the 2.5D model does not have. (20 cells an edge was not converged and is not used.)

Slot (`fasthenry/fh_slot.py`, `results_slot.txt`, `results_slot_sweep.txt`): the same pair with a
1 x 12 mm slot in the lower plane, source on one side, short moved from the same side to the far
side.

| | FastHenry / 2.5D |
|---|---|
| inductive limit (1000 x copper conductivity), gap 0.125 mm, no slot, 80 cells | 0.985 |
| same with the slot, 80 cells (40 cells: 1.003) | 0.961 |
| gap 0.5 mm, 40 cells: no slot / slot | 0.967 / 0.858 |
| copper, 40 cells, gap 0.125 mm, slot: resistance at 100 Hz, 1 kHz, 10 kHz, 100 kHz, 1 MHz | 0.767, 0.767, 0.777, 0.942, 1.020 |
| same: inductance | 6.06, 6.06, 5.81, 2.18, 1.03 |

* In the inductive limit the model's rule "no current crosses a slot of the facing sheet" costs
  2.5 % beyond fringing when the slot is 8 gaps wide, and 11 % when it is 2 gaps wide (the latter
  with 40 cells only; at 0.125 mm the finer grid moved the ratio down by 4 %, so 11 % is a lower
  bound).
* Below about 1 MHz it is not the right model for sheets of different outline. The model ties the
  current of a sheet to the opposite current of the sheet it faces. The field enforces that only
  when the inductance of a net current of the pair outweighs the sheet resistance. Below, each
  sheet takes its own path of least resistance: the plane without the slot conducts straight
  across. The numbers fit that reading: two independent sheets give 0.280 + 0.611 = 0.891 mohm
  (half the 2.5D value of the plain pair plus half that of the slotted pair); FastHenry gives
  0.937 mohm with 40 cells and 0.912 mohm with 80. (At 10 MHz the FastHenry resistance is not
  valid: one filament through the thickness.)

### 4.5 The same limit on the seven boards (`scripts/dc_limit.py`, `out/dc_limit.txt`)

Loop resistance at P1 with P3 closed, board part, in mohm: the 2.5D model at 100 kHz against the
sum of the two sheets each conducting alone (the resistive limit in 3D).

| case, port | 2.5D model | independent sheets (power + GND) | model / independent | v0.4.0 adaptive / independent | v0.4.0 with GND sheet Z = 0 / independent |
|---|---|---|---|---|---|
| a P1 (control, equal outlines) | 4.2387 | 4.2387 (2.1193 + 2.1193) | 1.0000 | 1.415 | 0.9995 |
| b P1 (island over larger GND) | 3.9230 | 3.8106 (1.9615 + 1.8491) | 1.030 | 1.420 | 1.029 |
| c P1 (GND under half) | 3.7757 | 3.7745 (1.8867 + 1.8878) | 1.0003 | 1.460 | 0.9993 |
| f P1 (same side of the slot) | 4.2718 | 4.2552 (2.1193 + 2.1359) | 1.004 | 1.440 | 0.996 |
| f P2 (across the slot) | 5.8028 | 5.1955 (2.2941 + 2.9014) | 1.117 | 1.234 | 0.883 |

So the low-frequency resistance of the reference is 3 % (b) and 12 % (f, across the slot) above
the resistive limit; at 100 kHz the truth lies between the two columns. The conclusions about
v0.4.0 do not depend on which is taken: its excess is 38 to 46 % against either for a loop on one
side, and 10 % (against the model) to 23 % (against independent sheets) across the slot.

### 4.6 Limits against 3D, in one place

* Fringing at open edges: inductance 1 to 4 % too high for gaps of 0.125 to 0.5 mm on a 20 mm
  board (measured, 4.4). Not measured on the 80 x 50 mm boards; the relative effect falls with
  gap / board size.
* Sheets of different outline below about 1 MHz: see 4.4 and 4.5.
* Apertures above that: right while the gap is small against the aperture.
* Via barrels, anti-pads, pads: not in the model. A via is an impedance between two discs.
* No radiation, no coupling through the air, no common-mode current of the stack.
* Traces and parts with pads apart are not in it (vertical contacts only).
* No 3D full-wave solver was run. The resonant range (above 100 MHz) is checked only against the
  series, which shares the 2.5D assumptions.

## 5. PI Analyzer v0.4.0 against the reference

### 5.1 Set-up

Seven boards, 80 x 50 mm, 18 um copper (5.8e7 S/m), 0.1 mm dielectric (er 4.0, tand 0.02) between
consecutive copper layers, ports of 40 um radius (`scripts/cases.py`, one definition for both
tools):

| case | board | ports |
|---|---|---|
| a | power sheet over GND sheet, same outline | P1 (8,12), P2 (60,38), P3 (30,20) mm |
| b | power sheet 40 x 30 mm over the 80 x 50 mm GND sheet | three on the island |
| c | power sheet 80 x 50 mm, GND sheet under its left half | three over the GND half |
| d | GND / power / GND | P1-P3 power to lower GND, P4 power to upper GND, 6 stitching places |
| e | rail P / rail Q / GND | P1-P3 Q to GND, P4-P6 P to GND |
| f | power over GND with a 4 x 30 mm slot | P1, P3 on one side, P2, P4 on the other |
| g | sheet P / GND / sheet Q, one rail on two sheets | P1, P3 on P, P2, P4 on Q, 2 via places |

The SPD files hold sheets, stack, nodes and ports only: no vias and no parts. Both tools return
the bare multiport Z; stitching vias (0.1 mohm links) and shorts (1 mohm) are then applied to both
with the same function (`mlplane.connect`). **The via model of the program takes no part.**
"Closed" views (one port closed on 1 mohm) make the loop resistance and inductance visible, which
the plane capacitance hides in a bare port below 10 MHz.

Program: unmodified copy of `pi_analyzer` (identical to HEAD `ffd08a5`, checked with `diff -r`),
`analyze(path, F, backend="cpu", workers=1, mesh=MODE)` for MODE in uniform, adaptive, fine; F = 181
logarithmic points from 100 kHz to 3 GHz. All 21 runs finished (0.3 to 15.5 s each,
`out/program_runs.txt`). Statistics: |Z - Zbase| / |Zbase| over all entries of a group and all
frequencies of a band; median, 90th percentile, maximum. Base: the analytic series (a-e, g); for f
`mlplane` at h 0.5 mm.

Diagnostic: a second copy (`variant_gnd0/`) in which the resistance and inductance of the GND
sheet mesh are multiplied by 1e-6 (`mesh.py:358-359`, two lines). It is **not a proposed change**.
It separates what the rail model does from what the GND sheet model adds.

### 5.2 What v0.4.0 computes (code read at `ffd08a5`)

| step | code | what it does |
|---|---|---|
| pairing | `geometry.py:23-89` `pair_planes` | for every two consecutive copper layers and every two facing sheets of different nets (or GND with GND): capacitance of the overlap; `sheet.gap += overlap / distance` for both (line 68). At the end one number per sheet: `gap = area * fill / sum(overlap / distance)` (line 83), and `split = side^2 + (1 - side)^2` with `side` the share of that sum on one face (lines 77-78) |
| rail metal | `mesh.py:355-359` | `r = (1 + split) / (t sigma)`, `ell = mu0 gap`: the sheet and its image in the facing sheets, i.e. the complete plane-pair loop |
| GND metal | `mesh.py:355-359`, `ground.py:81`, `ground.py:144` | the GND sheets are meshed as well, `r = 1 / (t sigma)`, `ell = mu0 gap / 2`, reduced to a few unknowns (7 to 25 here) and put between the GND terminals (`solver.py:191-272` `_interface`). The comment: "Local plane-pair voltage is relative to the facing sheet. GND carries the residual current." |
| capacitance | `mesh.py:407-411` | the sheet's total capacitance spread over its whole area by nodal mass |
| sheet to sheet | `fields.py:40-67` `_modes` (count at line 44), `fields.py:81-125` `attach`, `mesh.py:412-425` | coupling of a rail sheet to the facing GND sheet (`sheet.returns`) and to facing sheets of other rails (`sheet.contacts`) through `min(n - 1, 5, 1 + int(5 extent / wavelength))` modes of the sheet (more only for degenerate ones) |

`docs/ground-validation.md` in the repository already says that the GND sheet is meshed like a power
sheet with at most five modes a piece and that the errors against an outside reference are still
large. This track says how large and why.

### 5.3 Results

Loop inductance at 10 MHz and resistance at 100 kHz seen at a port with P3 closed on 1 mohm (for e:
P3 and P6; d and g with their vias). Exact value, then the program as a ratio to it
(`scripts/lumped.py`, `out/lumped.md`; the 1 mohm load is inside R):

| case, port | exact L, pH | uniform | adaptive | fine | GND sheet Z = 0 | exact R, mohm | uniform | adaptive | fine | GND sheet Z = 0 |
|---|---|---|---|---|---|---|---|---|---|---|
| a P1 | 310.7 | 1.406 | 1.416 | 1.417 | 1.001 | 5.234 | 1.328 | 1.337 | 1.337 | 1.000 |
| b P1 | 287.5 | 2.122 | 2.176 | 2.175 | 1.000 | 4.918 | 1.272 | 1.304 | 1.304 | 1.000 |
| c P1 | 276.7 | 2.318 | 2.356 | 2.358 | 1.895 | 4.771 | 1.346 | 1.365 | 1.365 | 1.000 |
| d P1 (to lower GND, 6 stitches) | 307.7 | 0.927 | 0.934 | 0.934 | 0.488 | 5.214 | 1.155 | 1.163 | 1.163 | 0.801 |
| d P4 (to upper GND; the short is to the lower) | 323.9 | 0.871 | 0.879 | 0.879 | 0.399 | 5.034 | 1.159 | 1.167 | 1.167 | 0.745 |
| e P1 (Q to GND) | 310.8 | 0.972 | 0.978 | 0.978 | 0.562 | 5.234 | 1.229 | 1.236 | 1.236 | 0.900 |
| e P4 (P to GND) | 665.9 | 0.781 | 0.790 | 0.790 | 0.607 | 5.417 | 1.499 | 1.513 | 1.513 | 1.203 |
| f P1 (same side as the short) | 313.5 | 1.450 | 1.462 | 1.463 | 1.019 | 5.272 | 1.342 | 1.352 | 1.353 | 0.993 |
| f P2 (across the slot) | 426.0 | 1.118 | 1.127 | 1.127 | 0.812 | 6.803 | 1.082 | 1.089 | 1.090 | 0.821 |
| g P1 (sheet P) | 310.7 | 1.189 | 1.198 | 1.198 | 1.001 | 5.234 | 1.328 | 1.337 | 1.337 | 1.001 |
| g P2 (sheet Q, through 2 vias) | 455.1 | 1.107 | 1.126 | 1.126 | 0.994 | 6.421 | 1.373 | 1.392 | 1.392 | 1.123 |

Median of |Z - Zexact| / |Zexact| in percent, `adaptive`, in the bands 0.1-10 MHz / 10-100 MHz /
0.1-1 GHz / 1-3 GHz (all modes, 90th percentile and maximum: appendix A and `out/compare_*.md`):

| case | view, entries | v0.4.0 adaptive | with GND sheet Z = 0 | mlplane h 0.5 mm |
|---|---|---|---|---|
| a | bare, self | 0.0008 / 0.35 / 34.7 / 52.1 | 8e-7 / 0.0003 / 0.065 / 0.43 | 2e-6 / 0.001 / 0.10 / 0.14 |
| a | P3 closed, self | 33.9 / 40.7 / 58.3 / 52.5 | 0.037 / 0.043 / 0.091 / 0.53 | 0.089 / 0.107 / 0.15 / 0.15 |
| b | bare, self | 0.0003 / 0.28 / 34.1 / 138 | 1e-7 / 5e-5 / 0.009 / 0.19 | 7e-7 / 0.0003 / 0.033 / 0.13 |
| b | P3 closed, self | 47.1 / 113 / 142 / 133 | 0.022 / 0.027 / 0.044 / 0.45 | 0.095 / 0.11 / 0.13 / 0.14 |
| c | bare, self | 0.0008 / 0.63 / 95.4 / 125 | 0.0005 / 0.46 / 72.9 / 82.1 | 1e-6 / 0.0005 / 0.067 / 0.12 |
| c | P3 closed, self | 54.6 / 132 / 175 / 136 | 29.3 / 87.5 / 127 / 89.7 | 0.098 / 0.12 / 0.15 / 0.13 |
| d | not joined, self to lower GND | 0.0004 / 0.075 / 11.6 / 16.9 | 0.0007 / 0.47 / 59.0 / 52.1 | 2e-6 / 0.001 / 0.095 / 0.14 |
| d | not joined, transfer lower to upper | 93.9 / 997 / 4.6e4 / 2.8e7 | 68.1 / 1.6e3 / 1.1e5 / 2.8e7 | 0.005 / 0.005 / 0.005 / 0.036 |
| d | 6 stitches, P3 closed, self lower | 14.7 / 6.3 / 19.1 / 35.6 | 25.3 / 49.9 / 69.0 / 48.8 | 0.090 / 0.11 / 0.17 / 0.26 |
| e | bare, self Q to GND | 0.0006 / 0.017 / 0.27 / 4.8 | 0.0003 / 0.36 / 34.9 / 55.7 | 2e-6 / 0.001 / 0.096 / 0.14 |
| e | bare, self P to GND | 0.0006 / 0.19 / 19.0 / 30.8 | 0.0004 / 0.36 / 38.1 / 56.0 | 1e-6 / 0.001 / 0.11 / 0.14 |
| e | closed, self P to GND | 43.9 / 19.6 / 32.0 / 34.0 | 32.1 / 36.7 / 84.3 / 60.9 | 0.085 / 0.10 / 0.30 / 0.14 |
| e | closed, transfer P to Q | 106 / 10.1 / 20.6 / 35.3 | 105 / 17.4 / 83.1 / 79.7 | 0.0015 / 0.04 / 0.23 / 0.072 |
| f | bare, self | 0.0005 / 0.25 / 23.1 / 49.9 | 0.0003 / 0.099 / 29.8 / 21.1 | 5e-7 / 0.0002 / 0.022 / 0.058 |
| f | P3 closed, self same side | 36.7 / 46.4 / 53.7 / 37.8 | 0.91 / 1.9 / 32.4 / 30.2 | 0.045 / 0.054 / 0.070 / 0.049 |
| f | P3 closed, self across the slot | 9.1 / 11.9 / 54.5 / 55.3 | 21.6 / 23.4 / 30.2 / 15.1 | 0.005 / 0.006 / 0.027 / 0.061 |
| g | not joined, self | 0.0008 / 0.17 / 17.5 / 26.3 | 2e-6 / 0.0008 / 0.12 / 0.46 | 2e-6 / 0.001 / 0.096 / 0.14 |
| g | not joined, transfer to the other sheet | 100 / 106 / 1.1e3 / 3.0e5 | 100 / 100 / 100 / 100 | 0.0015 / 0.0013 / 0.0025 / 0.018 |
| g | 2 vias, P3 closed, self on sheet P | 32.3 / 20.5 / 25.7 / 26.0 | 0.065 / 0.085 / 0.19 / 0.78 | 0.091 / 0.11 / 0.17 / 0.20 |
| g | 2 vias, P3 closed, self on sheet Q | 38.0 / 13.3 / 44.4 / 28.0 | 12.2 / 0.93 / 0.24 / 0.50 | 0.095 / 0.12 / 0.31 / 0.17 |

(For f the last column is the h 0.35 mm mesh against the h 0.5 mm mesh.)

A bare port below 10 MHz is the plane capacitance, which every variant has right (1.0000): the
small numbers in the first band of the bare rows say nothing about the metal.

Resonances (`out/lumped.md`; frequency grid step 5.9 %). First parallel resonance of the closed
view, program / exact: a 0.84 in frequency and 1.41 in height; b 0.63 and 1.44 to 1.62; c 0.60
and 1.41 to 1.51; f 0.94 and 2.29 (P1); g 0.94 and 1.47 to 1.52 (P1). Bare ports: in c the largest
peak above 100 MHz is at 0.38 of the exact 2386 MHz and 1.87 times as high; in f at 1.26 of the
exact 717 MHz; in d (not joined) the 901 MHz resonance of the lower cavity is no longer the
largest value in the band.

### 5.4 Explanation, case by case

The five causes, with the evidence that isolates each:

**A. The return path is counted twice** (`mesh.py:357-359` with the GND network). The rail is the
complete plane pair; the GND sheet is added in series. For a port whose power and GND terminals
are at one place, on sheets of equal outline, the exact GND term beyond the pair is zero.
Evidence: case a, L 1.416, board R 1.415 (table 4.5); with the GND sheet impedance removed 1.0005
and 0.9995, and every band within 0.5 %. A full double count would give
(ell + ell_g) / ell with ell_g = mu0 gap_g / 2: 1.5 for a, 2.67 for b (by `geometry.py:83` the
GND sheet's own homogenised gap is 3.3 d there: cause B acting on the GND sheet), 1.25 for g (the
GND sheet between two rail sheets gets d / 2); measured 1.42, 2.18, 1.20. Why it is 80 to 85 % of
the full amount was not traced.

**B. One gap per sheet** (`geometry.py:68` and `:83`; capacitance spread evenly, `mesh.py:407-411`). Evidence (`scripts/homogenised.py`,
`out/homogenised.txt`): with the GND sheet impedance removed the program equals the analytic
cavity of the homogenised board, not of the real one (medians over all entries of the 3-port,
four bands). Case c: 80 x 50 mm at 2 d, median difference 2e-8 / 1e-5 / 0.002 / 0.41 % to that
cavity, 0.0002 / 0.15 / 17 / 121 % to the real board; L 524.3 pH against 523.8 pH of the homogenised cavity and 276.7 pH exact. Case f:
80 x 50 mm at 1.031 d without a slot, 5e-8 / 2e-5 / 0.002 / 0.31 % to that cavity; L 319.6 against
319.3 and 313.5 pH.

**C. Every facing sheet is a return** (`geometry.py:36-73`, `:77-78`). A rail between two GND sheets (d)
gets gap d / 2 and r = 1.5 / (t sigma); a rail under another rail (e, sheet Q under P) the same.
Exact: with the GND sheets not joined a port to the lower GND sees the lower cavity only
(310.7 pH, as case a); with six stitching vias 307.7 pH. Evidence: d with the GND sheet impedance
removed 0.488 (P1) and 0.399 (P4); e 0.562 (Q to GND).

**A and C cancel in the inductance** of d and e: 0.5 + about 0.45 gives 0.93 (d) and 0.98 (e).
That is not accuracy. The resistance is 1.16 to 1.24 times, the bare self impedance of d is 12 to
17 % off above 100 MHz, and removing error A alone makes the result worse (59 % median in d,
35 to 56 % in e with the GND sheet impedance removed). C alone was not removed.

**D. Coupling between rails through at most five modes** (`fields.py:40-67`). Case e, P to GND
through both cavities: L 0.79, R 1.51, closed transfer P to Q 106 % off below 10 MHz. Not
separated from A and C by an experiment of its own.

**E. Coupling through a shared sheet** (`scripts/cross_sheet.py`, `out/cross_sheet.txt`). Exact:
the two faces of a sheet are coupled by z12, 1/(sigma t) at DC and falling as exp(-t / delta).
Program / exact, complex ratio:

| | exact, ohm | v0.4.0 adaptive / exact |
|---|---|---|
| d, P1 to P4 (opposite faces of the power sheet), 100 kHz | -6.91e-5 | 1.01 + 0.03j |
| 1 MHz | -6.91e-5 | 1.00 + 0.26j |
| 10 MHz | -6.64e-5 + 1.63e-5j | 0.39 + 2.61j |
| 100 MHz | 1.34e-5 + 3.20e-5j | -48 - 17j |
| 1 GHz | 6.0e-8 + 8.1e-7j | -4.2e4 |
| 3 GHz | -1.2e-8 - 1.4e-8j | -9e6 - 8e6j |
| g, P1 to P2 (rails on opposite faces of GND), 100 kHz | -2.09e-4 | -0.009 |
| 10 MHz | -2.01e-4 + 4.9e-5j | -0.004 - 0.02j |
| 100 MHz | 4.1e-5 + 9.8e-5j | 0.38 + 0.14j |
| 1 GHz | -1.1e-5 + 2.1e-5j | 15 - 8j |
| 3 GHz | 1.3e-8 + 0.7e-8j | 4e4 + 8e4j |

A power sheet is one set of node potentials for both of its faces, so two ports on opposite faces
see each other as in one cavity: right while the sheet is thinner than the skin depth and the
inductive part is small (up to 1 MHz), then far too strong. Through the GND sheet there is no
coupling at low frequency and too much at high frequency. These are small impedances next to the
self terms (0.4 to 100 ohm); what is wrong by orders of magnitude is the isolation between rails.
Consistent with the same missing term (not isolated): in g with the GND sheet impedance removed
the self impedance on sheet Q is 12 % off below 10 MHz (R 1.12) while sheet P is right.

Case by case:

| case | what is wrong | cause |
|---|---|---|
| a | L and board R 1.41 times; first closed resonance at 0.84; 35 to 52 % median above 100 MHz | A alone (rail model right to 0.5 %) |
| b | L 2.18, R 1.30, first closed resonance at 0.63; bare peak 1.34 times | A, enlarged by B acting on the GND sheet |
| c | L 2.36 (1.90 of it from B); resonances of the 80 x 50 mm rectangle instead of the 40 x 50 mm overlap | B, then A |
| d | L 0.93, R 1.16; bare self 12 to 17 %; lower-to-upper transfer wrong from 10 MHz | C and A cancelling; E |
| e | Q to GND: L 0.98, R 1.24; P to GND: L 0.79, R 1.51; P to Q 106 % | C and A cancelling; D |
| f | same side L 1.46; across the slot L 1.13 (0.81 without the GND term); bare peak at 1.26 in frequency | A; B (the slot is not in the model) |
| g | sheet P: L 1.20, R 1.34; sheet Q: L 1.13, R 1.39; no coupling through GND when not joined | A; E |

### 5.5 Mesh modes

`uniform`, `adaptive` and `fine` differ from each other by less than two points in almost every
row of appendix A, while their distance to the reference is 10 to 140 % in most rows above
100 MHz. Refinement does what it should where the model is right: in case a with the GND sheet impedance removed the median
error between 0.1 and 1 GHz falls from 0.69 % (uniform) to 0.065 % (adaptive), and L from 0.993
to 1.0005.

`fine` (target 0.5 %) stopped after 5 refinements with a last change of 0.76 to 1.06 % on c, d, f,
g, and reached 0.26 to 0.34 % on a, b, e (`out/program_runs.txt`). On none of these boards does the
last change say anything about the distance to the reference.

### 5.6 What this means for "refine until two meshes agree"

Refining at a few frequencies until the result stops changing is a sound way to set the mesh, and
the reference shows two things to allow for:

* It certifies the discretisation, not the model. Here every mode would pass it with errors of 35
  to 140 %. The model has to be checked against an outside answer first; the series and `mlplane`
  are such answers for boards of this kind.
* Differences between two good meshes are not smooth. In `mlplane` the loop inductance moves by
  0.005 to 0.4 % from mesh to mesh without order (4.1), and near a resonance single frequencies
  differ by 2 to 17 % while the median is 0.1 to 0.6 % (4.3). A tolerance below about 0.5 % on the
  loop quantities, or a test at a frequency on a resonance flank, will not settle. Test frequencies
  away from the resonances, or compare resonance frequencies and peak heights instead of Z at
  fixed frequencies.

## 6. Negative and null results

* Mesh mode does not reduce the error of v0.4.0 on any of the seven boards. [corrected 2027-01-02: true for a, b,
  c, f and g. On d and e the finer modes lower the median of the self impedance at 0.1-1 GHz a little, d upper
  pair 7.55 -> 5.66 %, e Q-GND 0.772 -> 0.203 %, `out/summary.md`; the rest of the error stays.]
* Removing the GND sheet impedance is not a fix: it makes a, b, g (sheet P) right and d, e worse
  (L 0.49, 0.56), and leaves c, f (across the slot) and g (sheet Q below 10 MHz) wrong.
* The agreement of v0.4.0 in the inductance of d and e (0.93, 0.98) is two errors cancelling.
* The plain nodal form of the reference is wrong below 1 MHz for anything but one cavity (2.6).
* The reference does not converge monotonically with h; Richardson extrapolation is not usable.
* The reference is not the 3D answer below about 1 MHz for sheets of different outline (4.4, 4.5),
  and is 1 to 4 % high in inductance from fringing on a 20 mm board.
* FastHenry with 20 cells an edge was not converged (ratios 0.76 to 0.97) and is not used; with
  one filament through the thickness its resistance is not valid at 10 MHz.
* The MFDM and MFEM papers and patents could not be opened; the formulation is not tied to them.

## 7. Not done

* No real board, no PowerSI, no 3D full-wave solver: the comparison is synthetic boards against
  2.5D references. "Not yet verified" on real boards; that check belongs in the document for the
  offline machine (`docs/offline-verification.md`, `tests/real_boards.py`).
* No change to v0.4.0 is proposed or tested here beyond the two-line diagnostic.
* Cause D was not isolated by its own experiment; the 80 to 85 % of cause A and the near-zero
  coupling through GND in g were measured, not traced in the code.
* Boards with the program's own vias, parts, traces, perforated sheets or non-rectangular
  outlines were left out on purpose (the via model must not interfere).
* Ports whose power and GND terminals are apart were not tested. For those the GND sheet does
  carry current that the pair model lacks, and A may be smaller or of the other sign.
* FastHenry was not run on an island over a larger plane (case b type) nor on the 80 x 50 mm boards.
* The fringing correction of the reference was measured, not added to it.
* `mlplane` has no horizontal terminals, no traces, and needs every contact about 3 mm (h 0.5 mm)
  from every outline; it refuses a board otherwise.

## 8. How to reproduce

    cd research/ref25d
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    PY=.venv/bin/python
    $PY cavity.py; $PY mlplane.py; $PY example.py                 # self-checks, seconds
    cd scripts
    $PY check_stack.py  > ../out/check_stack.txt                  # 2.6, 4.2   (1 min)
    $PY validate.py coarse > ../out/validate_coarse.txt           # 4.1        (2 min)
    $PY validate.py fine   > ../out/validate_fine.txt             #            (2 min)
    $PY series.py                                                 # exact answers a-e, g (6 min)
    ./run_all_reference.sh "ref 0.5 32" a b c f d e g             # mlplane    (20 min)
    ./run_all_reference.sh "refc 1.0 32" a b c e f g; ./run_all_reference.sh "refc 1.0 16" d
    ./run_all_reference.sh "reff 0.35 48" f
    ./run_all_program.sh                                          # v0.4.0 and the diagnostic (2 min)
    for c in a b c d e f g; do $PY compare.py $c > ../out/compare_$c.md; done
    $PY summary.py > ../out/summary.md; $PY lumped.py > ../out/lumped.md
    $PY homogenised.py > ../out/homogenised.txt; $PY cross_sheet.py > ../out/cross_sheet.txt
    $PY dc_limit.py > ../out/dc_limit.txt
    cd ../fasthenry                                               # needs build/bin/fasthenry
    $PY fh_planes.py 40 known; GAP=0.5 $PY fh_planes.py 80        # results.txt was collected by hand
    $PY fh_slot.py 80 > results_slot.txt; $PY fh_slot.py 40 sweep > results_slot_sweep.txt

Each run stays under 3 minutes and 2 GB when the frequency range is split into blocks, which the
shell scripts do.

## 9. Files

| path | content |
|---|---|
| `README.md` | how to use the reference and the series; inputs; limits |
| `mlplane.py`, `cavity.py`, `example.py` | the tools |
| `scripts/` | boards, runs, comparisons (list in `README.md`) |
| `variant/`, `variant_gnd0/` | the program as tested; the two-line diagnostic |
| `out/compare_{a..g}.md` | full tables: median / 90th percentile / maximum per band for every row |
| `out/summary.md`, `out/lumped.md` | appendix A |
| `out/homogenised.txt`, `out/cross_sheet.txt`, `out/dc_limit.txt` | evidence for causes B, E and for 4.5 |
| `out/validate_*.txt`, `out/check_stack.txt`, `out/*_selfcheck.txt`, `out/example.txt` | checks of the reference |
| `out/reference_runs*.txt`, `out/program_runs.txt`, `out/program0_runs.txt` | run logs |
| `out/*.npz` | every impedance matrix (f, z) |
| `fasthenry/` | `fh_planes.py`, `fh_slot.py`, `results*.txt`, build and run folders |
| `lit/` | the source code that was read |

A copy of this folder appeared in the repository working tree at
`research/ref25d/` at 15:00 UTC. It was not made by this track and is
older than this report: it lacks `REPORT.md`, `out/dc_limit.txt`, `out/cross_sheet.txt`,
`fasthenry/results_slot_sweep.txt`, the finished `fasthenry/results_slot.txt`, and holds earlier
versions of `README.md`, `scripts/dc_limit.py` and `fasthenry/fh_slot.py`. The untracked
`docs/method-research.md` and the changes to `.gitattributes` and `pyproject.toml` in that working
tree (15:14 UTC) are not from this track either.



## Appendix A. Condensed tables (copies of `out/summary.md` and `out/lumped.md`)

Base: the analytic series for a-e and g, `mlplane` at h 0.5 mm for f. "GND sheet Z = 0" is the
diagnostic copy of the program, not a proposal.

median of |Z - Zbase| / |Zbase|, percent, in 0.1-10 MHz / 10-100 MHz / 0.1-1 GHz / 1-3 GHz

| case | view | entries | uniform | adaptive | fine | GND sheet Z = 0, adaptive | mlplane |
|---|---|---|---|---|---|---|---|
| a | bare | self | 0.00079 / 0.338 / 33.6 / 50.2 | 0.00081 / 0.348 / 34.7 / 52.1 | 0.00081 / 0.348 / 34.8 / 52.1 | 8.2e-07 / 0.00034 / 0.065 / 0.434 | 2.2e-06 / 0.00095 / 0.096 / 0.139 |
| a | bare | transfer | 1e-05 / 0.0036 / 0.258 / 4.38 | 9.9e-06 / 0.0036 / 0.258 / 3.91 | 1e-05 / 0.0036 / 0.248 / 3.72 | 1.1e-07 / 4.5e-05 / 0.0038 / 0.692 | 2.9e-09 / 1.2e-06 / 9e-05 / 0.01 |
| a | P3 closed on 1 mohm | self | 33 / 39.7 / 57.4 / 49.6 | 33.9 / 40.7 / 58.3 / 52.5 | 33.9 / 40.7 / 58.4 / 52.6 | 0.037 / 0.043 / 0.091 / 0.531 | 0.089 / 0.107 / 0.146 / 0.148 |
| a | P3 closed on 1 mohm | transfer | 37.7 / 58.4 / 68.1 / 5.46 | 37.5 / 58 / 67.6 / 5.24 | 37.5 / 58 / 67.6 / 5.06 | 0.022 / 0.034 / 0.046 / 0.826 | 0.095 / 0.147 / 0.17 / 0.019 |
| b | bare | self | 0.00032 / 0.267 / 33.1 / 134 | 0.00033 / 0.278 / 34.1 / 138 | 0.00033 / 0.278 / 34.1 / 138 | 1.4e-07 / 4.9e-05 / 0.0094 / 0.19 | 6.7e-07 / 0.00028 / 0.033 / 0.128 |
| b | bare | transfer | 4.2e-06 / 0.0034 / 0.319 / 3.64 | 4.2e-06 / 0.0034 / 0.323 / 3.59 | 4.2e-06 / 0.0035 / 0.33 / 3.63 | 7.2e-08 / 3e-05 / 0.0028 / 0.133 | 3.7e-09 / 1.5e-06 / 0.00014 / 0.0053 |
| b | P3 closed on 1 mohm | self | 45.5 / 110 / 139 / 131 | 47.1 / 113 / 142 / 133 | 47.1 / 113 / 142 / 133 | 0.022 / 0.027 / 0.044 / 0.453 | 0.095 / 0.114 / 0.131 / 0.135 |
| b | P3 closed on 1 mohm | transfer | 49.8 / 156 / 198 / 5.37 | 50.6 / 158 / 202 / 5.3 | 50.6 / 158 / 202 / 5.18 | 0.017 / 0.027 / 0.031 / 0.405 | 0.101 / 0.159 / 0.187 / 0.03 |
| c | bare | self | 0.00076 / 0.62 / 94.2 / 121 | 0.00078 / 0.634 / 95.4 / 125 | 0.00078 / 0.635 / 95.6 / 125 | 0.00046 / 0.457 / 72.9 / 82.1 | 1.1e-06 / 0.00047 / 0.067 / 0.124 |
| c | bare | transfer | 0.00016 / 0.086 / 8.82 / 195 | 0.00016 / 0.086 / 8.82 / 196 | 0.00016 / 0.086 / 8.82 / 194 | 0.00016 / 0.085 / 8.75 / 199 | 3.3e-09 / 1.4e-06 / 0.00013 / 0.01 |
| c | P3 closed on 1 mohm | self | 52.8 / 129 / 170 / 131 | 54.6 / 132 / 175 / 136 | 54.7 / 132 / 176 / 137 | 29.3 / 87.5 / 127 / 89.7 | 0.098 / 0.118 / 0.153 / 0.131 |
| c | P3 closed on 1 mohm | transfer | 52.3 / 149 / 197 / 79.9 | 53.9 / 153 / 203 / 79.5 | 54 / 153 / 203 / 79.3 | 24 / 91.4 / 132 / 83.7 | 0.098 / 0.153 / 0.179 / 0.016 |
| d | GND sheets not joined | self lower | 0.00034 / 0.08 / 11.7 / 16.7 | 0.00035 / 0.075 / 11.6 / 16.9 | 0.00035 / 0.075 / 11.5 / 16.9 | 0.00067 / 0.472 / 59 / 52.1 | 2.2e-06 / 0.00095 / 0.095 / 0.138 |
| d | GND sheets not joined | self upper | 0.00034 / 0.046 / 7.55 / 11.8 | 0.00037 / 0.034 / 5.66 / 10.7 | 0.00037 / 0.034 / 5.66 / 10.7 | 0.00057 / 0.397 / 60.7 / 52.2 | 2.2e-06 / 0.00096 / 0.143 / 0.124 |
| d | GND sheets not joined | transfer lower | 4.2e-05 / 0.037 / 3.65 / 62 | 4.2e-05 / 0.037 / 3.65 / 61.9 | 4.2e-05 / 0.037 / 3.65 / 61.7 | 7.4e-05 / 0.051 / 5.05 / 46.5 | 3e-09 / 1.1e-06 / 0.00023 / 0.022 |
| d | GND sheets not joined | transfer lower-upper | 93.7 / 999 / 4.6e+04 / 2.7e+07 | 93.9 / 997 / 4.6e+04 / 2.8e+07 | 93.9 / 993 / 4.5e+04 / 2.8e+07 | 68.1 / 1.63e+03 / 1.1e+05 / 2.8e+07 | 0.0047 / 0.0047 / 0.0048 / 0.036 |
| d | 6 stitching vias | self lower | 0.00071 / 0.203 / 18.4 / 26 | 0.00073 / 0.191 / 16.8 / 25.7 | 0.00073 / 0.191 / 16.8 / 25.9 | 0.0015 / 1.03 / 64.8 / 49.1 | 4.7e-06 / 0.0021 / 0.157 / 0.217 |
| d | 6 stitching vias | self upper | 0.00069 / 0.153 / 14.7 / 22.7 | 0.00075 / 0.128 / 12.4 / 25.9 | 0.00075 / 0.128 / 12.4 / 25.9 | 0.0013 / 0.926 / 71.2 / 46.4 | 4.7e-06 / 0.0021 / 0.176 / 0.162 |
| d | 6 stitching vias | transfer lower | 4.2e-05 / 0.04 / 4.86 / 114 | 4e-05 / 0.037 / 4.71 / 117 | 4e-05 / 0.037 / 4.71 / 117 | 0.00012 / 0.079 / 8.5 / 67.8 | 2.1e-07 / 0.00014 / 0.017 / 0.182 |
| d | 6 stitching vias | transfer lower-upper | 6.4e-05 / 0.064 / 5.98 / 129 | 6.2e-05 / 0.062 / 5.85 / 130 | 6.2e-05 / 0.062 / 5.85 / 130 | 0.00019 / 0.124 / 11.2 / 106 | 2.3e-07 / 0.00016 / 0.016 / 0.334 |
| d | 6 stitching vias, P3 closed on 1 mohm | self lower | 14.1 / 7 / 20.3 / 33.9 | 14.7 / 6.34 / 19.1 / 35.6 | 14.7 / 6.32 / 19.1 / 35.4 | 25.3 / 49.9 / 69 / 48.8 | 0.09 / 0.111 / 0.173 / 0.255 |
| d | 6 stitching vias, P3 closed on 1 mohm | self upper | 15.5 / 12.4 / 13.3 / 24.7 | 16.2 / 11.7 / 12.4 / 23.9 | 16.2 / 11.7 / 12.3 / 23.9 | 32.6 / 59.8 / 72.1 / 45.7 | 0.104 / 0.125 / 0.223 / 0.154 |
| d | 6 stitching vias, P3 closed on 1 mohm | transfer | 13.7 / 4.74 / 13.7 / 134 | 13.6 / 4.92 / 13.6 / 135 | 13.6 / 4.89 / 13.5 / 136 | 22.8 / 53.5 / 67 / 102 | 0.09 / 0.132 / 0.178 / 0.301 |
| e | bare | self Q-GND | 0.00058 / 0.016 / 0.772 / 6.8 | 0.00059 / 0.017 / 0.267 / 4.76 | 0.00059 / 0.017 / 0.203 / 3.49 | 0.00033 / 0.362 / 34.9 / 55.7 | 2.2e-06 / 0.00095 / 0.096 / 0.139 |
| e | bare | self P-GND | 0.00059 / 0.197 / 19.9 / 31.5 | 0.00059 / 0.189 / 19 / 30.8 | 0.00059 / 0.189 / 19 / 30.8 | 0.00035 / 0.36 / 38.1 / 56 | 1.4e-06 / 0.00097 / 0.106 / 0.141 |
| e | bare | transfer Q-Q | 0.00011 / 0.0033 / 0.034 / 6.68 | 0.00014 / 0.0032 / 0.026 / 5.85 | 0.00012 / 0.0033 / 0.02 / 4.29 | 0.00015 / 0.0061 / 0.312 / 10.7 | 3.7e-09 / 1.5e-06 / 0.00021 / 0.017 |
| e | bare | transfer P-P | 6.3e-05 / 0.0033 / 0.127 / 7.75 | 0.00011 / 0.0034 / 0.135 / 6.52 | 8.6e-05 / 0.0031 / 0.114 / 4.42 | 0.00012 / 0.0048 / 0.215 / 7.77 | 2e-09 / 1.3e-06 / 0.00011 / 0.012 |
| e | bare | transfer P-Q | 0.0001 / 0.0042 / 0.25 / 10.3 | 0.00017 / 0.0041 / 0.224 / 8.3 | 0.00013 / 0.0042 / 0.243 / 6.27 | 0.00017 / 0.0059 / 0.449 / 10.2 | 1.3e-09 / 7.9e-07 / 0.0001 / 0.014 |
| e | P3 and P6 closed on 1 mohm | self Q-GND | 21.9 / 2.41 / 14.3 / 14.5 | 22.5 / 1.87 / 12.4 / 11.9 | 22.5 / 1.86 / 12.4 / 12.8 | 16.4 / 41.6 / 61.3 / 64.7 | 0.089 / 0.108 / 0.205 / 0.167 |
| e | P3 and P6 closed on 1 mohm | self P-GND | 43 / 20.4 / 33.3 / 35.4 | 43.9 / 19.6 / 32 / 34 | 43.9 / 19.6 / 31.9 / 34 | 32.1 / 36.7 / 84.3 / 60.9 | 0.085 / 0.102 / 0.3 / 0.14 |
| e | P3 and P6 closed on 1 mohm | transfer Q-Q | 12.9 / 1.09 / 30.7 / 26.1 | 12.7 / 1.28 / 29.8 / 25.1 | 12.7 / 1.3 / 29.8 / 25.7 | 26.8 / 58.7 / 84.8 / 54.2 | 0.095 / 0.148 / 0.331 / 0.088 |
| e | P3 and P6 closed on 1 mohm | transfer P-P | 43.7 / 16.9 / 20.1 / 31.3 | 44.4 / 16.3 / 19.4 / 31.2 | 44.4 / 16.3 / 19.4 / 30 | 30.8 / 29.8 / 98.5 / 48.7 | 0.068 / 0.083 / 0.377 / 0.123 |
| e | P3 and P6 closed on 1 mohm | transfer P-Q | 104 / 10.4 / 21.3 / 35.2 | 106 / 10.1 / 20.6 / 35.3 | 105 / 10.2 / 20.7 / 35.7 | 105 / 17.4 / 83.1 / 79.7 | 0.0015 / 0.04 / 0.226 / 0.072 |
| f | bare | self | 0.00049 / 0.227 / 20.1 / 47.1 | 0.00054 / 0.25 / 23.1 / 49.9 | 0.00054 / 0.25 / 23.2 / 50 | 0.00028 / 0.099 / 29.8 / 21.1 | 5e-07 / 0.00021 / 0.022 / 0.058 |
| f | bare | transfer same side | 0.00031 / 0.128 / 19.1 / 48.3 | 0.00031 / 0.128 / 19.2 / 48.7 | 0.00031 / 0.128 / 19.2 / 49 | 0.00028 / 0.119 / 18.2 / 48.7 | 5.7e-07 / 0.00024 / 0.041 / 0.054 |
| f | bare | transfer across slot | 0.00026 / 0.107 / 10.7 / 113 | 0.00026 / 0.107 / 10.7 / 114 | 0.00026 / 0.107 / 10.7 / 116 | 0.00028 / 0.115 / 11.1 / 113 | 5.6e-07 / 0.00024 / 0.026 / 0.133 |
| f | P3 closed on 1 mohm | self same side | 35.7 / 45.1 / 52.6 / 36.6 | 36.7 / 46.4 / 53.7 / 37.8 | 36.8 / 46.5 / 53.8 / 37.8 | 0.907 / 1.92 / 32.4 / 30.2 | 0.045 / 0.054 / 0.07 / 0.049 |
| f | P3 closed on 1 mohm | self across slot | 8.28 / 10.5 / 53.8 / 50.4 | 9.09 / 11.9 / 54.5 / 55.3 | 9.14 / 11.9 / 54.8 / 55.3 | 21.6 / 23.4 / 30.2 / 15.1 | 0.0047 / 0.0063 / 0.027 / 0.061 |
| f | P3 closed on 1 mohm | transfer | 33.7 / 52.2 / 57.1 / 101 | 33.6 / 52 / 56.9 / 101 | 33.7 / 52.2 / 57.1 / 101 | 6.82 / 8.31 / 36.2 / 98.3 | 0.036 / 0.054 / 0.054 / 0.099 |
| g | sheets not joined | self | 0.00073 / 0.157 / 16.3 / 24.5 | 0.00076 / 0.168 / 17.5 / 26.3 | 0.00076 / 0.169 / 17.5 / 26.3 | 1.9e-06 / 0.00075 / 0.122 / 0.464 | 2.2e-06 / 0.00095 / 0.096 / 0.14 |
| g | sheets not joined | transfer same sheet | 1.5e-05 / 0.0032 / 0.26 / 2.9 | 1.5e-05 / 0.0032 / 0.261 / 2.51 | 1.5e-05 / 0.0032 / 0.23 / 1.94 | 1e-07 / 4.2e-05 / 0.0036 / 0.628 | 2.2e-09 / 8.8e-07 / 0.00013 / 0.01 |
| g | sheets not joined | transfer other sheet | 100 / 103 / 1.09e+03 / 2.5e+05 | 100 / 106 / 1.1e+03 / 3.0e+05 | 100 / 106 / 1.09e+03 / 3.0e+05 | 100 / 100 / 100 / 100 | 0.0015 / 0.0013 / 0.0025 / 0.018 |
| g | 2 vias | self | 0.0019 / 0.29 / 18.5 / 24.6 | 0.002 / 0.333 / 19.6 / 25.8 | 0.002 / 0.333 / 19.6 / 25.7 | 0.00054 / 0.012 / 0.238 / 0.512 | 5.2e-06 / 0.0025 / 0.219 / 0.153 |
| g | 2 vias | transfer same sheet | 0.00047 / 0.037 / 2.95 / 3.54 | 0.00051 / 0.02 / 0.344 / 2.23 | 0.00051 / 0.02 / 0.308 / 2.1 | 0.00055 / 0.016 / 0.122 / 0.729 | 7.4e-07 / 0.00052 / 0.077 / 0.027 |
| g | 2 vias | transfer other sheet | 0.00036 / 0.025 / 1.52 / 4.46 | 0.00039 / 0.0094 / 0.149 / 1.93 | 0.00039 / 0.0094 / 0.13 / 1.58 | 0.00038 / 0.0094 / 0.076 / 0.718 | 7.3e-07 / 0.00051 / 0.049 / 0.148 |
| g | 2 vias, P3 closed on 1 mohm | self upper sheet | 31.4 / 19.6 / 24.1 / 23 | 32.3 / 20.5 / 25.7 / 26 | 32.4 / 20.6 / 25.8 / 25.9 | 0.065 / 0.085 / 0.185 / 0.78 | 0.091 / 0.11 / 0.17 / 0.2 |
| g | 2 vias, P3 closed on 1 mohm | self lower sheet | 36.1 / 11.5 / 38 / 25.2 | 38 / 13.3 / 44.4 / 28 | 38 / 13.4 / 44.4 / 28 | 12.2 / 0.928 / 0.24 / 0.504 | 0.095 / 0.115 / 0.305 / 0.167 |
| g | 2 vias, P3 closed on 1 mohm | transfer other sheet | 29.2 / 29.5 / 19.7 / 2.22 | 29 / 29.3 / 28 / 2.9 | 29 / 29.3 / 28 / 2.84 | 1.54 / 0.232 / 0.129 / 0.711 | 0.095 / 0.155 / 0.23 / 0.174 |

max of |Z - Zbase| / |Zbase|, percent, in 0.1-10 MHz / 10-100 MHz / 0.1-1 GHz / 1-3 GHz

| case | view | entries | uniform | adaptive | fine | GND sheet Z = 0, adaptive | mlplane |
|---|---|---|---|---|---|---|---|
| a | bare | self | 0.035 / 3.45 / 687 / 164 | 0.035 / 3.42 / 683 / 174 | 0.035 / 3.43 / 683 / 175 | 6.6e-05 / 0.0067 / 0.821 / 4.14 | 9.4e-05 / 0.0093 / 1.83 / 0.463 |
| a | bare | transfer | 0.0014 / 0.129 / 51.7 / 32.7 | 0.0014 / 0.129 / 51.9 / 32 | 0.0014 / 0.129 / 51.8 / 31.5 | 5.4e-06 / 0.0005 / 0.367 / 4.62 | 2e-07 / 1.8e-05 / 0.012 / 0.113 |
| a | P3 closed on 1 mohm | self | 40.1 / 43.2 / 604 / 195 | 41.1 / 44.2 / 624 / 205 | 41.2 / 44.3 / 625 / 205 | 0.053 / 0.055 / 0.689 / 2.66 | 0.108 / 0.113 / 2.29 / 0.642 |
| a | P3 closed on 1 mohm | transfer | 56 / 63.6 / 816 / 36.3 | 55.6 / 63.2 / 808 / 35.2 | 55.6 / 63.2 / 809 / 34.8 | 0.033 / 0.037 / 0.577 / 6.07 | 0.141 / 0.155 / 1.84 / 0.129 |
| b | bare | self | 0.027 / 2.66 / 3.06e+03 / 370 | 0.028 / 2.71 / 3.1e+03 / 366 | 0.028 / 2.71 / 3.11e+03 / 366 | 1.5e-05 / 0.0014 / 1.12 / 3.78 | 2.8e-05 / 0.0026 / 2.89 / 0.315 |
| b | bare | transfer | 0.00052 / 0.05 / 3.12 / 52.6 | 0.00052 / 0.05 / 3.09 / 57.1 | 0.00053 / 0.05 / 3.12 / 58.5 | 3.8e-06 / 0.00034 / 0.035 / 3.33 | 2.1e-07 / 1.9e-05 / 0.002 / 0.162 |
| b | P3 closed on 1 mohm | self | 108 / 119 / 1.59e+03 / 723 | 113 / 124 / 1.8e+03 / 720 | 113 / 124 / 1.81e+03 / 721 | 0.043 / 0.044 / 0.851 / 3.82 | 0.116 / 0.119 / 2.78 / 1.25 |
| b | P3 closed on 1 mohm | transfer | 146 / 167 / 3.04e+03 / 30.2 | 148 / 170 / 3.45e+03 / 30.3 | 148 / 170 / 3.47e+03 / 30.3 | 0.026 / 0.027 / 0.428 / 3.13 | 0.153 / 0.162 / 2.86 / 0.12 |
| c | bare | self | 0.069 / 6.93 / 3.54e+03 / 609 | 0.071 / 7.09 / 3.6e+03 / 619 | 0.071 / 7.1 / 3.61e+03 / 619 | 0.055 / 5.56 / 2.72e+03 / 458 | 4.7e-05 / 0.0044 / 2.38 / 0.597 |
| c | bare | transfer | 0.015 / 1.46 / 3.17e+03 / 2.12e+03 | 0.015 / 1.46 / 3.18e+03 / 2.13e+03 | 0.015 / 1.46 / 3.19e+03 / 2.14e+03 | 0.016 / 1.52 / 3.17e+03 / 2.15e+03 | 2e-07 / 1.8e-05 / 0.0022 / 0.171 |
| c | P3 closed on 1 mohm | self | 127 / 141 / 2.41e+03 / 1.6e+03 | 131 / 145 / 2.44e+03 / 1.54e+03 | 131 / 145 / 2.44e+03 / 1.54e+03 | 85.9 / 95.8 / 2.11e+03 / 1.65e+03 | 0.121 / 0.124 / 2.54 / 0.62 |
| c | P3 closed on 1 mohm | transfer | 139 / 165 / 3.22e+03 / 1.94e+03 | 143 / 170 / 3.55e+03 / 1.95e+03 | 143 / 170 / 3.56e+03 / 1.97e+03 | 84.8 / 102 / 1.86e+03 / 1.95e+03 | 0.147 / 0.157 / 2.38 / 0.066 |
| d | GND sheets not joined | self lower | 0.016 / 1.46 / 186 / 144 | 0.015 / 1.32 / 167 / 150 | 0.015 / 1.31 / 166 / 150 | 0.053 / 5.29 / 887 / 68 | 9.4e-05 / 0.0092 / 1.82 / 0.443 |
| d | GND sheets not joined | self upper | 0.0056 / 0.354 / 69.8 / 73.1 | 0.0049 / 0.242 / 48.3 / 73.5 | 0.0049 / 0.242 / 48.2 / 73.3 | 0.038 / 3.71 / 715 / 57.4 | 9.4e-05 / 0.0091 / 1.75 / 0.238 |
| d | GND sheets not joined | transfer lower | 0.0058 / 0.517 / 347 / 579 | 0.0058 / 0.517 / 347 / 578 | 0.0058 / 0.517 / 347 / 576 | 0.0085 / 0.764 / 364 / 281 | 4.5e-07 / 4.2e-05 / 0.039 / 0.142 |
| d | GND sheets not joined | transfer lower-upper | 315 / 5.52e+03 / 4.4e+06 / 6.4e+09 | 316 / 5.54e+03 / 4.4e+06 / 6.4e+09 | 316 / 5.54e+03 / 4.4e+06 / 6.4e+09 | 467 / 8.2e+03 / 6.1e+06 / 3.0e+09 | 0.012 / 0.011 / 0.091 / 0.771 |
| d | 6 stitching vias | self lower | 0.031 / 3.21 / 165 / 311 | 0.028 / 2.86 / 147 / 330 | 0.028 / 2.86 / 147 / 328 | 0.11 / 12.2 / 782 / 124 | 0.00021 / 0.023 / 2.49 / 2.19 |
| d | 6 stitching vias | self upper | 0.016 / 1.41 / 128 / 161 | 0.015 / 1.14 / 105 / 165 | 0.015 / 1.14 / 105 / 165 | 0.089 / 9.43 / 837 / 79.5 | 0.0002 / 0.022 / 2.47 / 1.95 |
| d | 6 stitching vias | transfer lower | 0.0093 / 0.86 / 773 / 2.77e+03 | 0.009 / 0.837 / 765 / 2.34e+03 | 0.009 / 0.837 / 765 / 2.37e+03 | 0.014 / 1.33 / 890 / 217 | 1.8e-05 / 0.0017 / 6.2 / 2.01 |
| d | 6 stitching vias | transfer lower-upper | 0.0087 / 0.791 / 98.3 / 1.7e+03 | 0.0086 / 0.774 / 98.2 / 1.15e+03 | 0.0086 / 0.774 / 98.2 / 1.14e+03 | 0.016 / 1.46 / 99.4 / 1.06e+03 | 1.7e-05 / 0.0015 / 3.1 / 1.43 |
| d | 6 stitching vias, P3 closed on 1 mohm | self lower | 15.5 / 8.09 / 209 / 370 | 16.2 / 7.6 / 198 / 391 | 16.3 / 7.59 / 197 / 389 | 49.6 / 51.3 / 3.81e+03 / 107 | 0.109 / 0.121 / 2.08 / 2.65 |
| d | 6 stitching vias, P3 closed on 1 mohm | self upper | 15.9 / 12.9 / 83.7 / 115 | 16.7 / 12.2 / 84.3 / 117 | 16.7 / 12.2 / 84.1 / 117 | 58.6 / 60.9 / 3.88e+03 / 95 | 0.122 / 0.137 / 1.7 / 2.62 |
| d | 6 stitching vias, P3 closed on 1 mohm | transfer | 17.7 / 6.9 / 89.9 / 3.34e+03 | 17.5 / 7 / 90.2 / 3.07e+03 | 17.5 / 6.98 / 90 / 3.09e+03 | 55.3 / 60.4 / 822 / 719 | 0.133 / 0.158 / 1.66 / 2.81 |
| e | bare | self Q-GND | 0.0082 / 0.159 / 27.5 / 43.9 | 0.008 / 0.042 / 4.61 / 43.8 | 0.008 / 0.039 / 3.39 / 43.8 | 0.036 / 3.43 / 683 / 198 | 9.4e-05 / 0.0093 / 1.82 / 0.455 |
| e | bare | self P-GND | 0.02 / 1.81 / 339 / 83.7 | 0.02 / 1.72 / 323 / 80.9 | 0.02 / 1.72 / 323 / 80.8 | 0.035 / 3.4 / 646 / 157 | 9.4e-05 / 0.0093 / 1.75 / 0.403 |
| e | bare | transfer Q-Q | 0.002 / 0.012 / 3.25 / 134 | 0.002 / 0.01 / 3.48 / 139 | 0.002 / 0.0098 / 2.47 / 140 | 0.002 / 0.126 / 53 / 152 | 3.3e-07 / 3e-05 / 0.031 / 0.149 |
| e | bare | transfer P-P | 0.0018 / 0.047 / 5.87 / 227 | 0.0019 / 0.046 / 6.55 / 226 | 0.0018 / 0.046 / 5.57 / 228 | 0.0019 / 0.093 / 10.9 / 209 | 2.5e-07 / 2.3e-05 / 0.018 / 0.073 |
| e | bare | transfer P-Q | 0.0031 / 0.079 / 12.1 / 2.7e+03 | 0.0031 / 0.08 / 13.1 / 2.72e+03 | 0.0031 / 0.079 / 10.3 / 2.72e+03 | 0.0032 / 0.159 / 21.8 / 2.17e+03 | 2.9e-07 / 2.7e-05 / 0.032 / 0.136 |
| e | P3 and P6 closed on 1 mohm | self Q-GND | 24.9 / 6.53 / 285 / 202 | 25.5 / 6.44 / 272 / 191 | 25.5 / 6.44 / 273 / 189 | 42.2 / 44.1 / 2.62e+03 / 853 | 0.108 / 0.121 / 2.12 / 0.842 |
| e | P3 and P6 closed on 1 mohm | self P-GND | 57.4 / 22.4 / 377 / 154 | 58.6 / 21.6 / 359 / 147 | 58.6 / 21.6 / 358 / 145 | 39 / 40.6 / 4.04e+03 / 299 | 0.104 / 0.119 / 2.39 / 0.512 |
| e | P3 and P6 closed on 1 mohm | transfer Q-Q | 13.2 / 4 / 328 / 129 | 13 / 4.01 / 314 / 121 | 13 / 4.01 / 314 / 119 | 56 / 61.3 / 1.11e+03 / 254 | 0.141 / 0.172 / 2.05 / 0.336 |
| e | P3 and P6 closed on 1 mohm | transfer P-P | 52.9 / 18.6 / 138 / 588 | 53.7 / 17.9 / 129 / 538 | 53.8 / 17.9 / 129 / 539 | 32.7 / 34.2 / 1.22e+03 / 1.73e+03 | 0.081 / 0.107 / 2.05 / 1.36 |
| e | P3 and P6 closed on 1 mohm | transfer P-Q | 172 / 138 / 147 / 471 | 183 / 130 / 138 / 475 | 179 / 133 / 137 / 475 | 210 / 560 / 634 / 1.3e+03 | 0.028 / 1.83 / 2.07 / 0.684 |
| f | bare | self | 0.024 / 2.43 / 2.03e+03 / 417 | 0.026 / 2.64 / 2.05e+03 / 435 | 0.026 / 2.65 / 2.05e+03 / 435 | 0.015 / 1.49 / 1.78e+03 / 295 | 2.6e-05 / 0.0025 / 2.08 / 1.08 |
| f | bare | transfer same side | 0.014 / 1.3 / 709 / 898 | 0.014 / 1.3 / 710 / 914 | 0.014 / 1.3 / 710 / 929 | 0.012 / 1.12 / 661 / 957 | 2.5e-05 / 0.0024 / 2.13 / 1.1 |
| f | bare | transfer across slot | 0.013 / 1.19 / 1.03e+03 / 3.99e+03 | 0.013 / 1.19 / 1.03e+03 / 4.07e+03 | 0.013 / 1.19 / 1.03e+03 / 4.15e+03 | 0.015 / 1.35 / 1.03e+03 / 8.67e+03 | 2.7e-05 / 0.0025 / 2.11 / 2.77 |
| f | P3 closed on 1 mohm | self same side | 44.3 / 47.7 / 3.46e+03 / 298 | 45.5 / 48.9 / 3.47e+03 / 292 | 45.6 / 49 / 3.47e+03 / 292 | 1.87 / 1.94 / 4.45e+03 / 507 | 0.053 / 0.056 / 0.918 / 0.391 |
| f | P3 closed on 1 mohm | self across slot | 11.6 / 12.2 / 706 / 345 | 12.4 / 12.9 / 724 / 363 | 12.5 / 13 / 725 / 362 | 26.7 / 28.1 / 551 / 230 | 0.0088 / 0.011 / 1.14 / 0.642 |
| f | P3 closed on 1 mohm | transfer | 55.3 / 59 / 1.07e+03 / 912 | 55.2 / 58.9 / 1.08e+03 / 910 | 55.4 / 59.1 / 1.08e+03 / 907 | 34.6 / 35.9 / 1.25e+03 / 1.28e+03 | 0.054 / 0.056 / 0.934 / 0.994 |
| g | sheets not joined | self | 0.018 / 1.71 / 345 / 79.3 | 0.018 / 1.69 / 342 / 88.3 | 0.018 / 1.7 / 343 / 87.8 | 0.00011 / 0.011 / 2.18 / 3.86 | 9.3e-05 / 0.0093 / 1.82 / 0.469 |
| g | sheets not joined | transfer same sheet | 0.00072 / 0.064 / 25.7 / 17.8 | 0.00072 / 0.063 / 25.7 / 16.9 | 0.00071 / 0.063 / 25.6 / 15.8 | 5.1e-06 / 0.00047 / 0.301 / 6.56 | 1.6e-07 / 1.5e-05 / 0.027 / 0.069 |
| g | sheets not joined | transfer other sheet | 126 / 852 / 2.4e+04 / 1.3e+08 | 126 / 857 / 2.4e+04 / 1.4e+08 | 126 / 854 / 2.4e+04 / 1.4e+08 | 100 / 100 / 100 / 143 | 0.0029 / 0.0029 / 0.032 / 0.225 |
| g | 2 vias | self | 0.035 / 3.63 / 208 / 79.1 | 0.037 / 3.94 / 224 / 97.5 | 0.037 / 3.95 / 224 / 97.3 | 0.0066 / 0.024 / 1.96 / 2.1 | 0.00024 / 0.029 / 2.11 / 1.09 |
| g | 2 vias | transfer same sheet | 0.0061 / 0.357 / 63.9 / 16.8 | 0.0054 / 0.162 / 11.3 / 14.8 | 0.0054 / 0.163 / 11.9 / 14.1 | 0.0055 / 0.029 / 2.05 / 4.08 | 5.1e-05 / 0.0054 / 1.87 / 0.471 |
| g | 2 vias | transfer other sheet | 0.0077 / 0.208 / 69 / 90.2 | 0.0075 / 0.037 / 16.6 / 91.2 | 0.0075 / 0.038 / 16.3 / 91.6 | 0.0075 / 0.036 / 1.42 / 21.1 | 5.2e-05 / 0.0049 / 1.5 / 0.618 |
| g | 2 vias, P3 closed on 1 mohm | self upper sheet | 32.8 / 22.3 / 150 / 84.5 | 33.7 / 23.1 / 162 / 95.4 | 33.7 / 23.2 / 162 / 95.4 | 0.082 / 0.087 / 1.61 / 1.77 | 0.108 / 0.12 / 2.03 / 0.751 |
| g | 2 vias, P3 closed on 1 mohm | self lower sheet | 45 / 13.9 / 268 / 78.3 | 47 / 16.1 / 282 / 96.6 | 47.1 / 16.1 / 282 / 96.4 | 20.1 / 3.89 / 1.85 / 1.93 | 0.114 / 0.134 / 2.14 / 1.09 |
| g | 2 vias, P3 closed on 1 mohm | transfer other sheet | 35 / 34.3 / 208 / 56.6 | 34.8 / 34.5 / 232 / 58 | 34.8 / 34.6 / 233 / 47 | 5.89 / 2.01 / 1.37 / 18.4 | 0.146 / 0.184 / 2.05 / 0.481 |

mlplane column: h 0.5 mm against the series (a-e, g); for f the h 0.35 mm, ring 48 mesh against the h 0.5 mm base.

Loop inductance, resistance and resonances; exact value, then the program as a ratio to it:

| case | view | port | quantity | exact 2.5D | uniform | adaptive | fine | GND sheet Z = 0, adaptive |
|---|---|---|---|---|---|---|---|---|
| a | bare | P1 | peak above 100 MHz, ohm | 3.777 | 1.071 | 1.075 | 1.075 | 1.002 |
| a | bare | P1 | its frequency, MHz | 901.1 | 1.000 | 1.000 | 1.000 | 1.000 |
| a | P3 closed on 1 mohm | P1 | L at 10 MHz, pH | 310.7 | 1.406 | 1.416 | 1.417 | 1.001 |
| a | P3 closed on 1 mohm | P1 | R at 100 kHz, mohm | 5.234 | 1.328 | 1.337 | 1.337 | 1.000 |
| a | P3 closed on 1 mohm | P1 | first peak above 30 MHz, MHz (grid step 5.9 %) | 360.4 | 0.842 | 0.842 | 0.842 | 1.000 |
| a | P3 closed on 1 mohm | P1 | its height, ohm | 3.975 | 1.413 | 1.409 | 1.409 | 1.002 |
| a | P3 closed on 1 mohm | P1 | peak above 100 MHz, ohm | 6.075 | 0.925 | 0.922 | 0.922 | 0.999 |
| a | P3 closed on 1 mohm | P1 | its frequency, MHz | 954.3 | 0.318 | 0.318 | 0.318 | 1.000 |
| b | bare | P1 | peak above 100 MHz, ohm | 5.109 | 1.316 | 1.339 | 1.337 | 1.007 |
| b | bare | P1 | its frequency, MHz | 1792 | 1.000 | 1.000 | 1.000 | 1.000 |
| b | P3 closed on 1 mohm | P1 | L at 10 MHz, pH | 287.5 | 2.122 | 2.176 | 2.175 | 1.000 |
| b | P3 closed on 1 mohm | P1 | R at 100 kHz, mohm | 4.918 | 1.272 | 1.304 | 1.304 | 1.000 |
| b | P3 closed on 1 mohm | P1 | first peak above 30 MHz, MHz (grid step 5.9 %) | 716.6 | 0.632 | 0.632 | 0.632 | 1.000 |
| b | P3 closed on 1 mohm | P1 | its height, ohm | 11.32 | 1.441 | 1.616 | 1.621 | 1.001 |
| b | P3 closed on 1 mohm | P1 | peak above 100 MHz, ohm | 11.32 | 1.441 | 1.616 | 1.621 | 1.001 |
| b | P3 closed on 1 mohm | P1 | its frequency, MHz | 716.6 | 0.632 | 0.632 | 0.632 | 1.000 |
| c | bare | P1 | peak above 100 MHz, ohm | 4.045 | 1.867 | 1.874 | 1.872 | 1.802 |
| c | bare | P1 | its frequency, MHz | 2386 | 0.378 | 0.378 | 0.378 | 0.378 |
| c | P3 closed on 1 mohm | P1 | L at 10 MHz, pH | 276.7 | 2.318 | 2.356 | 2.358 | 1.895 |
| c | P3 closed on 1 mohm | P1 | R at 100 kHz, mohm | 4.771 | 1.346 | 1.365 | 1.365 | 1.000 |
| c | P3 closed on 1 mohm | P1 | first peak above 30 MHz, MHz (grid step 5.9 %) | 538.2 | 0.597 | 0.597 | 0.597 | 0.670 |
| c | P3 closed on 1 mohm | P1 | its height, ohm | 6.924 | 1.407 | 1.508 | 1.512 | 0.854 |
| c | P3 closed on 1 mohm | P1 | peak above 100 MHz, ohm | 6.924 | 1.787 | 1.722 | 1.721 | 1.957 |
| c | P3 closed on 1 mohm | P1 | its frequency, MHz | 538.2 | 1.878 | 1.878 | 1.878 | 1.878 |
| d | GND sheets not joined | P1 | peak above 100 MHz, ohm | 3.777 | 0.654 | 0.665 | 0.664 | 0.487 |
| d | GND sheets not joined | P1 | its frequency, MHz | 901.1 | 3.329 | 3.329 | 3.329 | 1.000 |
| d | GND sheets not joined | P4 | peak above 100 MHz, ohm | 2.681 | 0.862 | 0.874 | 0.873 | 0.491 |
| d | GND sheets not joined | P4 | its frequency, MHz | 1792 | 1.581 | 1.581 | 1.581 | 1.000 |
| d | 6 stitching vias | P1 | peak above 100 MHz, ohm | 3.407 | 0.662 | 0.666 | 0.666 | 0.555 |
| d | 6 stitching vias | P1 | its frequency, MHz | 1897 | 0.475 | 0.475 | 0.475 | 0.475 |
| d | 6 stitching vias | P4 | peak above 100 MHz, ohm | 2.228 | 1.053 | 1.070 | 1.068 | 0.604 |
| d | 6 stitching vias | P4 | its frequency, MHz | 1792 | 1.581 | 1.581 | 1.581 | 1.000 |
| d | 6 stitching vias, P3 closed on 1 mohm | P1 | L at 10 MHz, pH | 307.7 | 0.927 | 0.934 | 0.934 | 0.488 |
| d | 6 stitching vias, P3 closed on 1 mohm | P1 | R at 100 kHz, mohm | 5.214 | 1.155 | 1.163 | 1.163 | 0.801 |
| d | 6 stitching vias, P3 closed on 1 mohm | P1 | first peak above 30 MHz, MHz (grid step 5.9 %) | 255.6 | 1.000 | 1.000 | 1.000 | 1.410 |
| d | 6 stitching vias, P3 closed on 1 mohm | P1 | its height, ohm | 2.201 | 1.243 | 1.236 | 1.238 | 0.865 |
| d | 6 stitching vias, P3 closed on 1 mohm | P1 | peak above 100 MHz, ohm | 3.237 | 0.845 | 0.840 | 0.842 | 0.936 |
| d | 6 stitching vias, P3 closed on 1 mohm | P1 | its frequency, MHz | 1897 | 0.135 | 0.135 | 0.135 | 0.503 |
| d | 6 stitching vias, P3 closed on 1 mohm | P4 | L at 10 MHz, pH | 323.9 | 0.871 | 0.879 | 0.879 | 0.399 |
| d | 6 stitching vias, P3 closed on 1 mohm | P4 | R at 100 kHz, mohm | 5.034 | 1.159 | 1.167 | 1.167 | 0.745 |
| d | 6 stitching vias, P3 closed on 1 mohm | P4 | first peak above 30 MHz, MHz (grid step 5.9 %) | 255.6 | 1.000 | 1.000 | 1.000 | 1.410 |
| d | 6 stitching vias, P3 closed on 1 mohm | P4 | its height, ohm | 3.487 | 0.953 | 0.953 | 0.954 | 0.595 |
| d | 6 stitching vias, P3 closed on 1 mohm | P4 | peak above 100 MHz, ohm | 3.487 | 0.953 | 0.953 | 0.954 | 0.595 |
| d | 6 stitching vias, P3 closed on 1 mohm | P4 | its frequency, MHz | 255.6 | 1.000 | 1.000 | 1.000 | 1.410 |
| e | bare | P1 | peak above 100 MHz, ohm | 3.777 | 0.978 | 0.979 | 0.984 | 0.907 |
| e | bare | P1 | its frequency, MHz | 901.1 | 1.000 | 1.000 | 1.000 | 1.000 |
| e | bare | P4 | peak above 100 MHz, ohm | 5.361 | 0.873 | 0.867 | 0.852 | 0.753 |
| e | bare | P4 | its frequency, MHz | 1792 | 1.000 | 1.000 | 1.000 | 1.000 |
| e | P3 and P6 closed on 1 mohm | P1 | L at 10 MHz, pH | 310.8 | 0.972 | 0.978 | 0.978 | 0.562 |
| e | P3 and P6 closed on 1 mohm | P1 | R at 100 kHz, mohm | 5.234 | 1.229 | 1.236 | 1.236 | 0.900 |
| e | P3 and P6 closed on 1 mohm | P1 | first peak above 30 MHz, MHz (grid step 5.9 %) | 181.3 | 1.059 | 1.000 | 1.000 | 1.187 |
| e | P3 and P6 closed on 1 mohm | P1 | its height, ohm | 0.6746 | 1.066 | 1.031 | 1.030 | 0.485 |
| e | P3 and P6 closed on 1 mohm | P1 | peak above 100 MHz, ohm | 4.059 | 0.777 | 0.761 | 0.761 | 0.881 |
| e | P3 and P6 closed on 1 mohm | P1 | its frequency, MHz | 479.9 | 1.059 | 1.000 | 1.000 | 1.988 |
| e | P3 and P6 closed on 1 mohm | P4 | L at 10 MHz, pH | 665.9 | 0.781 | 0.790 | 0.790 | 0.607 |
| e | P3 and P6 closed on 1 mohm | P4 | R at 100 kHz, mohm | 5.417 | 1.499 | 1.513 | 1.513 | 1.203 |
| e | P3 and P6 closed on 1 mohm | P4 | first peak above 30 MHz, MHz (grid step 5.9 %) | 181.3 | 1.059 | 1.059 | 1.059 | 1.257 |
| e | P3 and P6 closed on 1 mohm | P4 | its height, ohm | 3.505 | 0.774 | 0.770 | 0.770 | 1.007 |
| e | P3 and P6 closed on 1 mohm | P4 | peak above 100 MHz, ohm | 6.913 | 0.804 | 0.778 | 0.777 | 0.574 |
| e | P3 and P6 closed on 1 mohm | P4 | its frequency, MHz | 479.9 | 1.059 | 1.059 | 1.059 | 4.186 |
| f | bare | P1 | peak above 100 MHz, ohm | 5.35 | 0.778 | 0.780 | 0.780 | 0.728 |
| f | bare | P1 | its frequency, MHz | 716.6 | 1.257 | 1.257 | 1.257 | 1.257 |
| f | P3 closed on 1 mohm | P1 | L at 10 MHz, pH | 313.5 | 1.450 | 1.462 | 1.463 | 1.019 |
| f | P3 closed on 1 mohm | P1 | R at 100 kHz, mohm | 5.272 | 1.342 | 1.352 | 1.353 | 0.993 |
| f | P3 closed on 1 mohm | P1 | first peak above 30 MHz, MHz (grid step 5.9 %) | 321.4 | 0.944 | 0.944 | 0.944 | 1.121 |
| f | P3 closed on 1 mohm | P1 | its height, ohm | 2.56 | 2.289 | 2.298 | 2.291 | 1.615 |
| f | P3 closed on 1 mohm | P1 | peak above 100 MHz, ohm | 7.062 | 0.830 | 0.833 | 0.831 | 0.902 |
| f | P3 closed on 1 mohm | P1 | its frequency, MHz | 803.6 | 0.378 | 0.378 | 0.378 | 1.187 |
| f | P3 closed on 1 mohm | P2 | L at 10 MHz, pH | 426 | 1.118 | 1.127 | 1.127 | 0.812 |
| f | P3 closed on 1 mohm | P2 | R at 100 kHz, mohm | 6.803 | 1.082 | 1.089 | 1.090 | 0.821 |
| f | P3 closed on 1 mohm | P2 | first peak above 30 MHz, MHz (grid step 5.9 %) | 340.4 | 0.892 | 0.892 | 0.892 | 1.059 |
| f | P3 closed on 1 mohm | P2 | its height, ohm | 6.513 | 1.174 | 1.177 | 1.174 | 0.968 |
| f | P3 closed on 1 mohm | P2 | peak above 100 MHz, ohm | 6.513 | 1.174 | 1.177 | 1.174 | 0.968 |
| f | P3 closed on 1 mohm | P2 | its frequency, MHz | 340.4 | 0.892 | 0.892 | 0.892 | 1.059 |
| g | sheets not joined | P1 | peak above 100 MHz, ohm | 3.777 | 1.035 | 1.038 | 1.037 | 1.002 |
| g | sheets not joined | P1 | its frequency, MHz | 901.1 | 1.000 | 1.000 | 1.000 | 1.000 |
| g | 2 vias | P1 | peak above 100 MHz, ohm | 2.713 | 1.282 | 1.034 | 1.032 | 1.008 |
| g | 2 vias | P1 | its frequency, MHz | 479.9 | 1.059 | 1.000 | 1.000 | 1.000 |
| g | 2 vias, P3 closed on 1 mohm | P1 | L at 10 MHz, pH | 310.7 | 1.189 | 1.198 | 1.198 | 1.001 |
| g | 2 vias, P3 closed on 1 mohm | P1 | R at 100 kHz, mohm | 5.234 | 1.328 | 1.337 | 1.337 | 1.001 |
| g | 2 vias, P3 closed on 1 mohm | P1 | first peak above 30 MHz, MHz (grid step 5.9 %) | 215.3 | 0.944 | 0.944 | 0.944 | 1.000 |
| g | 2 vias, P3 closed on 1 mohm | P1 | its height, ohm | 1.14 | 1.473 | 1.513 | 1.516 | 1.005 |
| g | 2 vias, P3 closed on 1 mohm | P1 | peak above 100 MHz, ohm | 3.816 | 1.007 | 0.759 | 0.759 | 1.003 |
| g | 2 vias, P3 closed on 1 mohm | P1 | its frequency, MHz | 569.9 | 1.000 | 1.000 | 1.000 | 1.000 |
| g | 2 vias, P3 closed on 1 mohm | P2 | L at 10 MHz, pH | 455.1 | 1.107 | 1.126 | 1.126 | 0.994 |
| g | 2 vias, P3 closed on 1 mohm | P2 | R at 100 kHz, mohm | 6.421 | 1.373 | 1.392 | 1.392 | 1.123 |
| g | 2 vias, P3 closed on 1 mohm | P2 | first peak above 30 MHz, MHz (grid step 5.9 %) | 228 | 0.892 | 0.892 | 0.892 | 1.000 |
| g | 2 vias, P3 closed on 1 mohm | P2 | its height, ohm | 4.797 | 0.924 | 0.993 | 0.995 | 1.000 |
| g | 2 vias, P3 closed on 1 mohm | P2 | peak above 100 MHz, ohm | 4.797 | 0.924 | 0.993 | 0.995 | 1.000 |
| g | 2 vias, P3 closed on 1 mohm | P2 | its frequency, MHz | 228 | 0.892 | 0.892 | 0.892 | 1.000 |

## Appendix B. Full tables

`out/compare_a.md` ... `out/compare_g.md`: for every view and group of entries, and for v0.4.0
uniform / adaptive / fine, the diagnostic copy (uniform, adaptive), and `mlplane` at h 0.5 mm, 1 mm
(and 0.35 mm for f): median / 90th percentile / maximum of |Z - Zbase| / |Zbase| in the four bands,
the median |Zbase| of each band, and the lumped readings (C and Re Z at 100 kHz, L at 10 MHz, the
largest |Z| above 100 MHz and its frequency). `out/compare_a_against_mlplane.md`: case a with
`mlplane` instead of the series as the base: the rows of the program change by about 1 % of their
value (33.5 against 33.6 %, 691 against 687 %), so nothing in section 5 depends on the base.
