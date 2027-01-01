# Track ref3d - an independent 3-D reference for SPD PI Analyzer v0.4.0

Research only. Nothing under `<repo>` was changed; the program was run unmodified
(`PYTHONDONTWRITEBYTECODE=1`, `analyze(path, f, backend="cpu", workers=1, mesh=...)`).
One experiment (section 5.4 a) uses a copy of the package in `ref3d/prog_copy` with one line made switchable.
(`pi_analyzer/__pycache__` in the repository, which is git-ignored, has files dated 15:09:10 UTC; the commands of this
track in that minute either set `PYTHONDONTWRITEBYTECODE=1` or did not import the package - checked in the transcript.)
Everything is in `research/ref3d/` (called `ref3d/` below).
Sessions: 2027-01-01, 13:03-13:51 UTC (first attempt, interrupted) and 13:52-16:05 UTC; solver time about 3 hours.

Contents: 1 tools, 2 the FEM model, 3 validation, 4 boards, 5 program against 3-D, 6 what the differences
mean and how much of them could be the reference's own error, 7 not done, 8 references, 9 files and commands.

## 0. Summary

**Can a trustworthy independent reference be made here? Yes, with stated limits.**

- A 3-D full-wave FEM (`fem3d.py` on NGSolve, order 2) reproduces the analytic series of a closed 30 x 20 mm
  plate pair to 2e-4 (median) and 9e-3 (worst point) in |Z|, 1e-6 in the resonance frequency, 0.05 % in L and
  exactly in C and Q (section 3.2). On open boards it was checked against itself (two meshes, four boards),
  against 2-D and 3-D electrostatics and against an independent FDTD code (openEMS), on a 0.5 mm and on the
  0.1 mm plate pair (sections 3.3-3.5).
- What can be defended for the open boards with the meshes used (section 3.6): natural frequencies 0.2-1.0 %
  too low, capacitance 0.8-1.5 % too high (both because the fringing field at the rim is under-resolved, both
  with the sign of a real fringing field), Q within 0.1 % of FDTD on the thin plate pair, peak heights 0.5-2.3 %,
  |Z| between two meshes 0.2-2.7 % (median).
- Four small boards were built as SPD text and as 3-D models and the program was run on them with
  mesh = "uniform", "adaptive", "fine" (sections 4-5).

**What the comparison shows (section 6; sizes are program minus reference):**

1. A slot in the ground plane does not enter the inductance of the plane pair: first resonance +27 %.
2. Self inductance of a small port between a power and a ground plane: +45-54 % against the analytic series; in a
   copy of the program the figure disappears (0.1-0.2 %) when the ground-sheet share of the inductance is removed.
3. A via-fed port excites the plane pair at the power-via landing instead of where a via crosses the pair:
   first-peak height +38 % (Z11) on the board where the ground via is the crossing one; -2 % (Z11), -14 % (Z22)
   on the board with two ground planes, where both kinds of crossing occur.
4. Holes in the ground plane: no effect on inductance (resonance +3.0 %), whole hole area removed from C (true: 59 %).
5. Slot in the power plane open at the rim: first resonance 4.4-5.3 % low.
6. No radiation: Q +2 to +3 % (first mode), +16-17 % (second mode).
7. No fringing: C 3.2-4.5 % low; second natural frequency 1.3-1.7 % high; first natural frequency not
   significantly off. (The raw 3-D comparison says 4.1-5.2 % and 2.3-2.6 %: up to half of that was the reference.)
8. The mesh mode of the program changes resonances of the plain boards by 0.03 %; model-form terms 1-7 dominate.

Items 1-3 rest on references that do not depend on the 3-D mesh to the stated size (two meshes, or a closed
formula). Nothing here was compared with the real boards or with a commercial solver.

## 1. What could be installed

| tool | what was tried | result | licence (source, level) |
|---|---|---|---|
| NGSolve 6.2.2608 + Netgen 6.2.2608 (3-D FEM, OCC geometry, H(curl) elements) | `uv pip install --python <venv python> --target ref3d/pylib ngsolve mkl` (wheels: ngsolve, netgen-mesher, netgen-occt 7.8.1, ngsolve-openblas 0.3.33, mkl 2026.3.0, intel-openmp, tbb, numpy 2.6.0; 1.3 GB) | works with the project interpreter (Python 3.12.3); **used as the reference** | `License-Expression: LGPL-2.1-only` in `pylib/ngsolve-6.2.2608.dist-info/METADATA` and the netgen one (metadata field read); mkl: "Intel Simplified Software License" (metadata field read) |
| openEMS 0.37.0 (FDTD, git 016ae13) with CSXCAD 0.8.0 (git 29c5c5f) and fparser | no apt candidate (`apt-cache policy openems`: none); PyPI `openems` 0.0.0 is a placeholder whose description says "Install openEMS from source" (`refs/openems.pypi.json`); built from `github.com/thliebig/openEMS-Project` (commit e192646, 2026-12-31) with `build_openems.sh` into `ref3d/opt/openems`, Python bindings into `ref3d/oems_venv` | builds, imports, runs; used for the cross-checks of section 3.5 (iii) | openEMS `COPYING`: GPL v3 (file in the clone read), Python metadata `GPL-3.0-or-later`; CSXCAD `COPYING`: LGPL v3, metadata `LGPL-3.0-or-later` (files read) |
| pymeep 1.37.0 (FDTD) | PyPI metadata only (`refs/pymeep.pypi.json`): a cp312 manylinux wheel exists | not installed: openEMS already covers FDTD and meep has no advantage for thin plate pairs | `GPL-2.0-or-later` (PyPI metadata read); `NanoComp/meep` `LICENSE` is the GPL v2 text (raw file read) |
| Palace (AWS, 3-D FEM, MFEM) | PyPI `palace` is an unrelated package (`refs/palace.pypi.json`); the real one needs a Spack/CMake build with MPI, MFEM, a sparse direct solver | not attempted: NGSolve does the same job from one wheel | Apache-2.0 (`refs/raw_awslabs_palace_main_LICENSE`, file read) |
| dolfinx | `fenics-dolfinx` is not on PyPI (HTTP 404, `refs/fenics-dolfinx.pypi.json`); conda route not tried | not attempted | not verified |
| FastHenry2, FasterCap (quasi-static) | not on PyPI (404); source on GitHub only, the GitHub API is not reachable from this session and seven guessed raw paths of the FastHenry2 licence returned 404 | not built; not needed once the full-wave FEM was validated | FasterCap README: "LGPL 2.1 or any later LGPL version" (`refs/raw_ediloren_FasterCap_master_README.md`, file read); FastHenry2: not verified |

apt packages installed for the openEMS build (`logs/apt_openems.log`): libhdf5-dev, libboost-dev and the boost
chrono, date-time, program-options, serialization, system and thread -dev packages (1.83), libtinyxml-dev,
libcurl4-openssl-dev, libjpeg-dev, hdf5-helpers, libaec-dev and dependencies: 35 new packages, 3 upgraded (curl,
libcurl3t64-gnutls, libcurl4t64). Nothing was installed into the project's `.venv`.

Both engines are copyleft (LGPL-2.1, GPL-3): they are used here for comparison only and are not proposed for bundling.

## 2. The 3-D model (`fem3d.py`)

Time convention e^{+jwt}, lengths in mm, frequency in GHz, k0 = 2 pi f / c, Z0 = sqrt(mu0/eps0).

**Equation.** Perfect conductors (zero-thickness planes, solid via barrels) are Dirichlet boundaries (tangential
E = 0). In the rest (dielectric er (1 - j tand), air) the electric field solves

    curl curl E - k0^2 er E + j k0 Z0 kappa E = -j k0 Z0 J          (kappa in S/mm, only for the FDTD cross-check)

with a first-order absorbing condition n x curl E = j k0 n x (n x E) on the outer box. Weak form on
H(curl) elements of order p (`ngsolve.HCurl(order=p)` with default flags) on tetrahedra curved to order 3:

    A(f) = K - k0^2 M + j k0 C,   K = int curl u . curl v,  M = int er u . v,  C = int_outer u_t . v_t + Z0 kappa int u . v

**Ports.** Port i is an impressed current of 1 A with density J_i; b_i(v) = int J_i . v. Its voltage is
V_i = -int E . J_i, so with A E_j = -j k0 Z0 b_j

    Z_ij = j k0 Z0 b_i^T A^-1 b_j        (complex symmetric; measured reciprocity error 1e-15)

Three shapes of J: `gap` - uniform vertical volume current in a box wx x wy between two planes (the same source
and the same mean-voltage definition as the port of the analytic series below); `column` - vertical surface current
I/(2 pi r) on a cylinder between two planes (a thin post fed over its length); `top` - a surface current sheet of
width w on the first layer from the top of the ground via to the top of the power via (a strap; the model of a
component pin pair for the via-fed boards).

**Thin stack.** A 0.1 mm stack under millimetre planes gives slivers. The stack is therefore drawn five times
thicker for the mesher (air is not stretched) and mapped back by a mesh deformation that is piecewise linear in z,
so the physical geometry is exact.

**Sweep.** A Galerkin reduced basis: direct solves (`sparsecholesky`) at greedily chosen frequencies (largest
residual over the 521 wanted points), real and imaginary parts of the port fields orthonormalised, K, M, C projected.
The sweep stops when the largest relative residual is below `tol` (3e-3 here; the impedance error is about the
square of it: a residual of 5.9e-5 gave a direct-solve difference of 5.2e-11) and is then compared with direct
solves at extra frequencies (the "check" figure in every log; worst value of all runs 1.7e-7).
Solvers tried on the same matrices: `sparsecholesky` 13.9 s and 1.8 GB for 78 000 unknowns, MKL `pardiso`
17.8 s and 2.44 GB, `umfpack` several times slower; results agree to 7e-13.

**Geometry builder.** The shapes of all layers, vias and ports are overlaid in the plane (OCC `Glue`); each
atom of the overlay is extruded through each dielectric gap and its faces get their role (conductor, port, via
wall) from analytic point tests. `audit.py` integrates the conductor and port areas per layer of the finished
mesh so that a model can be compared with the drawing before it is trusted (this caught two defects, section 3.7).

## 3. Validation

### 3.1 Analytic series of the closed plate pair (`cavity.py`)

Two perfectly conducting plates a x b at distance h << wavelength, magnetic side walls (no fringing, no
radiation). Then E = z E_z(x, y). From curl E = -j w mu H and curl H = j w eps E + J,

    H = (grad_t E_z x z) / (-j w mu),     z . curl H = lap_t E_z / (j w mu) = j w eps E_z + J_z

so with V = -h E_z (top plate positive) and k^2 = w^2 mu eps (1 - j tand)

    lap_t V + k^2 V = -j w mu h J_z,      dV/dn = 0 on the rim.

Expand V in psi_mn = cos(k_m x) cos(k_n y), k_m = m pi / a, k_n = n pi / b, int psi_mn^2 = a b / (e_m e_n)
with e_0 = 1 and e_m = 2 otherwise. A port carries I uniformly over the rectangle (x_i, y_i, wx_i, wy_i):
int J_z psi_mn = I c_mn(i) with

    c_mn(i) = cos(k_m x_i) cos(k_n y_i) sinc(k_m wx_i / 2) sinc(k_n wy_i / 2),     sinc t = sin t / t

and the port voltage is the mean of V over the rectangle of port j, which gives the same factor. Hence

    Z_ij = (j w mu h / (a b)) sum_{m,n >= 0} e_m e_n c_mn(i) c_mn(j) / (k_m^2 + k_n^2 - k^2).

Checks built into the file: the (0,0) term is 1 / (j w C (1 - j tand)) with C = eps a b / h; poles at
f_mn = c / (2 sqrt(er)) sqrt((m/a)^2 + (n/b)^2) with Q = 1 / tand; the low-frequency inductance is the static
sum without the (0,0) term. Without the sinc factors the self term diverges logarithmically: the finite port is
what makes L_ii finite, L_ii ~ (mu h / 2 pi) ln(plate size / port size) + const. 1500 terms per direction are
summed; the last terms of the self sum are below 1e-3 / (k^2) of the leading ones for a 0.4 mm port.
For 30 x 20 mm, h = 0.1 mm, er = 4: C = 212.50 pF, f_10 = 2.4983 GHz (self-check of the file).
The planar-circuit formulation goes back to Okoshi and Miyoshi (reference [R1], bibliographic record only);
the formula above was derived here and is not copied from a source.

### 3.2 Closed plate pair: FEM against the series

30 x 20 mm, h = 0.1 mm, er = 4, tand = 0.02, port 0.4 x 0.4 mm at (7, 6) mm, magnetic side walls (no air),
263 frequencies from 0.05 to 6 GHz. Script `run_cavity_closed.py <order> <size>`; outputs
`out/cavity_closed_convergence.txt` (first session) and `logs/cavity_closed_rerun.log` (re-run with the final geometry
builder: identical figures).

| order | element size mm | unknowns | \|Z\| error, median | \|Z\| error, max | C pF (series 212.999) | L pH (series 92.48) | series resonance GHz (series 1.09916) | pole (1,0): relative frequency error, Q (series 50.0) |
|---|---|---|---|---|---|---|---|---|
| 1 | 1.5 | 3 478 | 2.7e-2 | 0.50 | 212.988 | 90.04 | 1.11206 | +4.6e-4, 50.0 |
| 1 | 0.75 | 9 054 | 1.3e-2 | 0.44 | 212.989 | 90.33 | 1.11047 | +1.4e-4, 50.0 |
| 2 | 3.0 | 11 217 | 2.5e-4 | 9.0e-3 | 212.999 | 92.43 | 1.09940 | +1.1e-6, 50.0 |
| 2 | 1.5 | 17 109 | 2.0e-4 | 8.6e-3 | 212.999 | 92.44 | 1.09938 | +1.3e-7, 50.0 |
| 2 | 0.75 | 46 311 | 1.6e-4 | 7.6e-3 | 212.999 | 92.44 | 1.09936 | +8.2e-9, 50.0 |
| 3 | 1.5 | 47 776 | 6.0e-6 | 2.8e-4 | 212.999 | 92.48 | 1.09916 | -2.5e-10, 50.0 |

The largest error of every run sits at the series resonance (1.079 GHz, |Z| = 0.030 ohm), where a
shift of 0.02 % in the zero of the reactance is a 0.9 % change of a very small number. Order 1 is not usable
(inductance 2.4 % low, 44-50 % error at the series resonance); order 2 is the working order; order 3 costs about 2.8 times the unknowns on the same mesh.
The sweep differs from direct solves by at most 5e-13 in these runs.
The reference of this test is a closed formula that shares nothing with the FEM or with the program.
The pole of the series is 2.497896 GHz (f_10 = 2.4983 GHz lowered by the loss), the table gives the relative difference to it.

### 3.3 Open structure: how much air, and is the absorbing boundary good enough

A first-order absorbing boundary absorbs normally incident waves only; too close to the plates it also soaks up
reactive near field. Test board `cavity_small`: plate 14 x 8 mm over a ground plate 16 x 10 mm (also the size of the
dielectric), h = 0.1 mm, er = 4, tand = 0.02, port 0.4 x 0.4 mm at (4, 3) mm. Script `run_fem.py cavity_small <tag>
margin=<mm>`, table by `margin_table.py` (`out/margin_table.md`), poles by `metrics.poles`.

| air margin mm | unknowns | first peak \|Z\| ohm | pole GHz | Q |
|---|---|---|---|---|
| 4 (`m4`) | 64 149 | 39.44 | 5.3450 | 46.0 |
| 6 (`n6`) | 50 109 | 40.58 | 5.3465 | 47.4 |
| 12 (`n12`) | 62 754 | 41.59 | 5.3519 | 48.7 |
| 12 (`m12`, first builder, finer air) | 77 667 | 41.68 | 5.3475 | 48.7 |
| 24 (`n24`) | 110 706 | 41.57 | 5.3476 | 48.7 |
| closed series of the same plate (no air, no fringing) | - | 45.86 | 5.3526 | 50.0 |

From 12 to 24 mm the peak changes by 0.03 % and Q by less than 0.1 %; at 6 mm the peak is 2.4 % low and at 4 mm
5.2 % low. All board runs use 12 mm (0.2 wavelengths at 5.3 GHz). The pole frequency of the two 12 mm meshes
differs by 0.08 %: that is mesh, not margin (section 3.4).
The very first open run of this track (30 x 20 mm plates, margin 2 mm: `out/cavity_open_base.npz`) gave a
first peak of 14.37 ohm against 16.59 ohm of the closed series; with what is known now most of that gap was the
boundary, and the run should not be used.

### 3.4 Mesh refinement of the open 3-D models

`meshcheck.py <board> <tag a> <tag b>`; outputs `out/meshcheck_*.txt`. Coarser run relative to the finer one:

| board | runs (unknowns) | what was refined | C % | L11, L22 % | M21 % | natural frequencies % | first-peak height % | \|Z\| deviation %: median / P90 |
|---|---|---|---|---|---|---|---|---|
| cavity_small | m12 (77 667) / fine (107 505) | rim 0.5 -> 0.25 mm, plane 1.5 -> 1.0 mm | +0.76 | -0.28 | - | -0.12, -0.38, -0.19 | -1.1 | 1.8 / 11.3 |
| a_plain | base (98 343) / fine (135 033) | vias 0.1 -> 0.06, ports 0.15 -> 0.1, rim 0.5 -> 0.35, circles (`curv` 0.5 -> 1.0) | +0.10 | -2.50, -1.57 | -0.14 | -0.02, -0.04, -0.03 | -0.6 (Z11), -0.2 (Z21) | Z11 2.7 / 3.8; Z21 0.24 / 1.3 |
| c_gslot | base (105 747) / fine (146 733) | rim and slot edge 0.5 -> 0.25 | +0.32 | -0.04, -0.72 | -1.0 | +0.42, -0.03, +0.09 | -2.3 | Z11 0.23 / 2.3; Z21 1.1 / 3.5 |
| d_antipads | base (167 145, distorted circles) / c1 (166 605, sound circles, coarser elsewhere) | see 3.7 | -0.90 | +0.86, +1.40 | +1.1 | -0.06, +0.34, +0.03 | +1.2 | Z11 0.86 / 1.5; Z21 1.2 / 7.1 |

Q changed by at most 0.2 % in the first two modes (1.1 % in the third mode of `cavity_small`).
The refinement is not monotone in every quantity and two meshes are not a convergence proof. What it shows:
natural frequencies move by 0.02-0.4 %, the capacitance by 0.1-0.9 %, the loop inductance of a via-fed port
by up to 2.5 %, peak heights by 0.5-2.3 %.

### 3.5 Three independent checks of the open-edge treatment

**(i) Static edge capacitance, 2-D** (`edge_static.py`, adaptive scalar FEM of the cross-section, converged to four
digits; logs `logs/edge_static*.log`). The excess over the parallel-plate value, written as the length by which
the plate would have to be extended:

| stack | long edges (plate 8 mm wide) | short edges (14 mm wide) | C of the 14 x 8 mm plate | 3-D FEM, C at 50 MHz |
|---|---|---|---|---|
| h = 0.1 mm, air above the plate (`cavity_small`, `cavity_col`) | 0.843 h | 0.870 h | 40.995 pF (+3.35 %) | 41.650 (rim 0.5 mm), 41.335 (rim 0.25 mm) |
| h = 0.1 mm, 0.1 mm dielectric above the plate (via-fed boards) | 1.173 h | 1.200 h | 41.510 pF (+4.65 %) | `a_plain`: 41.80 / 41.76 (base / fine, from Z21; two antipads in P take about 0.08 pF away) |
| h = 0.5 mm, air above (`cavity_thick`) | 0.703 h | 0.727 h | 9.043 pF (+13.99 %) | 9.174 (rim 0.5 mm = 1 h) |

(The 3-D value at 50 MHz contains +0.07 % from tand^2 and the series inductance; corners are not in the 2-D
figure: a few hundredths of a pF at most.) The 3-D capacitance converges from above, at first order in the
element size along the rim: the linear extrapolation of the two `cavity_small` meshes is 41.02 pF, the 2-D value
41.00 pF. So the production meshes (rim 0.5 mm = 5 h) **overestimate the capacitance by 0.8-1.5 %**, and the
true fringing excess of these boards is 3.4 % (4.7 % with the cover layer), not 4.1-4.9 %.

**(ii) Static hole capacitance, 3-D unit cell** (`hole_static.py`, scalar FEM of one cell of the antipad field,
orders 2-4, rim elements down to 10 um; `logs/hole_static.log`). A hole of r = 0.25 mm in one plate
(h = 0.1 mm, er = 4, air behind the hole, pitch 0.8 mm) removes eta = 0.546, 0.579, 0.587, 0.590, 0.592 of the
capacitance of its own area (five refinements): **0.59**, an equivalent inset of the rim of 0.058 mm = 0.58 h.
For `d_antipads` that is -2.5 % of C. The board runs gave -1.29 % (`c1`, sound but coarse at the holes) and -2.27 %
(`base`, distorted circles): the holes are under-resolved in both, so the board model's capacitance is 0.2-1.2 % high
there. The program's formula for unresolved apertures (`apertures.electric_fill`: inset (h/pi) ln(1 + pi r / h)
= 0.069 mm) gives eta = 0.52.

**(iii) Another full-wave code, FDTD** (`fdtd.py`, openEMS: Yee grid, PML, lumped port; `xcheck3.py`;
`out/xcheck_cavity_thick.txt`). Plate pair of `cavity_small` with h = 0.5 mm and the loss as a conductivity
(0.02225 S/m = tand 0.02 at 5 GHz) in both codes; FEM mesh as for the boards (rim 0.5 mm, here 1 h).

| run | C at 50 MHz pF | mode (1,0): GHz, Q, peak ohm | mode (0,1) | mode (1,1) |
|---|---|---|---|---|
| FEM, 62 754 unknowns | 9.174 | 5.2789, 43.86, 165.8 | 8.7275, 36.03, 65.6 | 10.4477, 66.98, 122.0 |
| FDTD 72 x 60 x 39 cells (edge cells 0.1 / 0.2 mm) | 8.995 | 5.2959, 43.44, 165.1 | 8.8011, 34.74, 62.9 | 10.4971, 62.81, 116.1 |
| FDTD 106 x 82 x 43 cells (edge cells 0.05 / 0.1 mm) | 9.004 | 5.2967, 43.41, 165.0 | 8.8042, 34.67, 62.7 | 10.5026, 62.57, 115.6 |
| FEM relative to the finer FDTD | +1.9 % | -0.34 %, +1.0 %, +0.5 % | -0.87 %, +3.9 %, +4.7 % | -0.52 %, +7.0 %, +5.5 % |

The two FDTD grids agree to 0.05 % in frequency, 0.1 % in C and 0.4 % in Q. The FEM is lower in frequency by
0.3-0.9 % (the same sign as its capacitance excess) and higher in Q by 1-7 %: with the dielectric Q
(omega eps / sigma = 53, 87, 105 at the three modes) removed, the radiation loss of the FEM is 7 % (1,0), 7 % (0,1)
and 17 % (1,1) below the FDTD value. Radiation is seven times stronger here than on the 0.1 mm boards, where the
same relative error of the radiation part is below 0.5 % of Q for the first mode and 1-2.5 % for the second.
A first FDTD run that stopped at -40 dB of energy gave Q = 38.9 for the first mode (truncated ring-down); -70 dB
is needed (`end=1e-7`).

The same on the **thin** plate pair of the boards (`cavity_small`, h = 0.1 mm; FDTD 84 x 71 x 47 cells, edge cells
0.05 / 0.1 mm, three cells across the dielectric, 278 s, stopped at -60 dB; `out/xcheck_cavity_small.txt`):

| run | C at 50 MHz pF | mode (1,0): GHz, Q | mode (0,1) | mode (1,1) |
|---|---|---|---|---|
| FDTD (conductivity loss) | 40.777 | 5.3654, 51.97 | 9.2433, 69.16 | 10.7758, 93.80 |
| FEM, same loss, rim 0.5 mm (`kappa`, 62 754 unknowns) | 41.706 (+2.3 %) | 5.3525 (-0.24 %), 52.00 (+0.1 %) | 9.1550 (-0.96 %), 69.24 (+0.1 %) | 10.7223 (-0.50 %), 95.09 (+1.4 %) |
| FEM, tand loss, rim 0.5 mm (`m12`) | 41.634 (+2.1 %) | 5.3475 (-0.33 %) | 9.1710 (-0.78 %) | 10.7311 (-0.41 %) |
| FEM, tand loss, rim 0.25 mm (`fine`) | 41.319 (+1.3 %) | 5.3538 (-0.22 %) | 9.2060 (-0.40 %) | 10.7517 (-0.22 %) |
| closed analytic series (no fringing) | 39.680 (-2.7 %) | 5.3526 (-0.24 %) | 9.3673 (+1.34 %) | 10.7864 (+0.10 %) |
| 2-D static value of (i) | 40.995 (+0.5 %) | | | |

The FDTD capacitance is 0.5 % below the converged static value, the FEM 0.8 % (rim 0.25 mm) and 1.6-1.7 % (rim
0.5 mm) above it: the two codes bracket the truth. In frequency the refined FEM and the FDTD are 0.2-0.4 %
apart, the production mesh and the FDTD 0.2-1.0 %; Q agrees to 0.1 % in the first two modes. A first-order
extrapolation of the two FEM meshes (5.360, 9.241, 10.772 GHz) lands within 0.1 % of the FDTD values. The
true effect of the open edge on this plate pair is therefore: capacitance +3.3 %, first natural frequency
+0.0 to +0.2 %, second -1.3 to -1.7 %, third -0.1 to -0.3 % relative to the closed cavity. Only one FDTD grid
was run on the thin pair.

### 3.6 The accuracy that can be defended

| quantity | closed plate pair (analytic reference) | open boards, production meshes (order 2, rim 0.5 mm, 12 mm air) |
|---|---|---|
| natural frequencies | 1e-6 (order 2), 3e-10 (order 3) | too low against FDTD by 0.2-0.3 % (first mode), 0.8-1.0 % (second), 0.4-0.5 % (third); with rim 0.25 mm 0.2 %, 0.4 %, 0.2 %; mesh to mesh 0.02-0.4 %; slot mode of `c_gslot` 0.4 % |
| capacitance | exact to 6 digits | too high by 1.5 % (rim 0.5 mm) or 0.8 % (rim 0.25-0.35 mm) against the static value; by up to 1.2 % more with many small holes |
| inductance | -0.05 % (order 2) | plane-pair port (gap, column): 0.3 %; loop of a via-fed strap port: 2.5 % between meshes, and it is a different quantity from the program's port anyway |
| mutual inductance M21 | - | 0.1-1.1 % between meshes |
| Q | 50.0 = 1 / tand | mesh 0.2 %; air margin 12 -> 24 mm below 0.1 %; against FDTD 0.1 % (first two modes, thin pair) and 1-7 % (thick pair, where the radiation part is 7-17 % low) |
| peak height | 2e-4 | 0.5-2.3 % between meshes; plus the Q error |
| \|Z\| over the band | median 2e-4, maximum 9e-3 at the series resonance | median 0.2-2.7 %, P90 1.3-11 % between meshes |

A difference between the program and the 3-D reference that is smaller than these figures cannot be held
against the program. The sign matters: the reference's capacitance is too high and its resonances too low, which is
the same direction as a real fringing field, so the raw comparison **overstates** the program's fringing error.

### 3.7 Defects found on the way (negative results)

- **Circles with `curv=0.5`.** With netgen's curvature safety at 0.5 a circle of radius 0.04-0.25 mm gets about
  three segments and the cubic curving folds elements: lateral area of a 40 um column 0.0313 instead of 0.0251 mm2,
  and 0.36 mm2 of extra conductor on the P level of `d_antipads` (25 imprinted circles). `audit.py` with the run's
  own mesh parameters shows it; `curv=1.0` removes it (areas exact to four digits). `out/fem_cavity_col_base.npz`
  (C = 0.064 pF at 50 MHz) is garbage for this reason and must not be used; `fem_d_antipads_base` is suspect.
- **Column port.** Even on a sound mesh the self terms of the `column` port carry a spurious series capacitance:
  C from Z11, Z22, Z21 at 50 MHz = 40.63, 40.91, 41.75 pF. Use Z21 for C with this port; L and the resonances are
  not affected (closed-cavity test `debug_column.py`: gap, column and unstretched column all within 5e-4 of
  1 / (j w C)).
- **Air margin.** 4 and 6 mm of air lower the first peak by 5.2 and 2.4 % (section 3.3); the first open run with
  2 mm is unusable.
- **Strap wider than the via top** would end in free space and charge up like the column: not run.
- **Solvers.** `pardiso` (MKL) was slower and larger than `sparsecholesky` here, `umfpack` several times slower,
  `mumps` is not in the wheel.
- **FDTD end criterion** -40 dB: Q wrong by 11 % (above).
- **PyPI**: `openems` and `palace` are placeholders or unrelated packages; `fenics-dolfinx` is not there.

## 4. Boards (`boards.py`) and their SPD text (`spd.py`)

All boards: dielectric 16 x 10 mm, er = 4, tand = 0.02, every dielectric layer 0.1 mm, planes without
thickness and perfectly conducting in 3-D. In the SPD text the metal is 1 um thick with sigma = 1e12 S/m
(a stand-in for a perfect conductor: the program then shows Q = 49.8 where 1/tand = 50), vias are
`.PadStackDef` radius 100 um (the two numbers of that line are radii: `layout.py:153-162`,
`geometry.py:363`), and the frequency list is passed to `analyze` (521 points, 0.05-12 GHz: 161 logarithmic
plus 25 MHz steps from 3 GHz). Example: `out/a_plain.spd`.

| board | stack (top first) | what is on it | ports |
|---|---|---|---|
| `cavity_small` | P 14 x 8 mm (inset 1 mm) / G 16 x 10 | nothing else | one `gap` port 0.4 x 0.4 mm at (4, 3) between P and G |
| `cavity_col` | same | nothing else | two `column` ports r = 40 um at (4, 3) and (11, 6.5); in the SPD two pins without a via, for which the program uses a 40 um land (`mesh.py:333`) |
| `cavity_thick` | same with h = 0.5 mm | nothing else | as `cavity_small` (FEM against FDTD only) |
| `a_plain` | Top (pads only) / P 14 x 8 / G 16 x 10 | per port a power via Top-P at (4, 3), (11, 6.5) and a ground via Top-G at (4.8, 3), (11, 7.3) through an antipad r = 0.25 mm in P; via radius 0.1 mm | two `top` ports: a strap 0.2 mm wide between the two via tops, 0.8 mm apart; in the SPD a port between the two Top nodes |
| `b_stitched` | Top / G1 16 x 10 / P 14 x 8 / G2 16 x 10 | power vias Top-P through antipads in G1, ground vias Top-G1-G2 through antipads in P, four stitching vias G1-G2 at (2.5, 7.5), (8, 2.5), (13.5, 2.5), (8, 7.5), also through antipads in P | as `a_plain` |
| `c_gslot` | as `a_plain` | closed slot 0.3 x 6 mm in G at x = 7.5, y = 2..8, between the ports | as `a_plain` |
| `c_pslot` | as `a_plain` | slot 0.3 x 6 mm in P at x = 7.5, y = 1..7, open at the lower rim | as `a_plain` |
| `d_antipads` | as `a_plain` | 5 x 5 antipads r = 0.25 mm, pitch 0.8 mm, in G under the middle of P | as `a_plain` |
| `a_swap`, `c_pslot_closed` | as `a_plain` | port-1 vias exchanged; the slot of `c_gslot` cut in P | program-only experiments |

Two port facts matter for everything below.

1. A `top` port includes the loop of the strap over the first plane (about 0.6 mm of strap 0.1 mm above P).
   A 2.5-D program that puts its port "between two nodes" has no such loop, and no 3-D model can avoid having
   some loop. The self inductances L11, L22 of the via-fed boards are therefore **not comparable** between
   program and 3-D; resonance poles, the transfer impedance Z21, the capacitance and differences between
   board variants are.
2. On `a_plain`, `c_*` and `d_antipads` the via that crosses the P-G plane pair is the **ground** via
   (through the antipad in P); on `b_stitched` it is the **power** via (through the antipad in G1).

## 5. The program against the references

### 5.1 How it was run and what is comparable

`run_prog.py <board> <mesh mode>` writes the SPD text (`spd.py`), calls `pi_analyzer.api.analyze(path, f,
backend="cpu", workers=1, mesh=mode)` of the unmodified repository for the 521 frequencies and stores Z. Every run
took 0.1-1.1 s. The program reported for `a_plain` (adaptive): "전원면 삼각형 3,450개 ... 회로 자유도 1,855 → 23",
"GND 삼각형 3,438개 · 자유도 1,798 → 9", and in every run the warnings "GND 분포 전압 해석 · 귀환 비아가 확인되지 않는
구간의 간격은 추정값" and "2.5D 삼각형 메시 ... 층간 결합은 저차 공간 모드 적용".

Quantities (`metrics.py`): C from Im Z at 50 MHz; L from a fit of Im Z below 0.6 of the first series resonance
(self terms: loop inductance of the port; Z21: mutual); |Z| peaks; natural frequencies and Q from a rational fit
with one common denominator over all entries (`metrics.poles`; self-test: a synthetic pole 5.32 GHz, Q 48 is
returned as 5.3197, 47.997), which does not depend on the port that is looked at; |Z| deviation
|Zprog| / |Zref| - 1 per band (median, 90th percentile, maximum).
The maxima always sit at a zero or a pole where a small frequency offset gives an arbitrarily large ratio;
median and P90 are the figures to read.

### 5.2 Summary (mesh "adaptive"; reference = 3-D FEM as computed, tags: cavity_col c1, a_plain fine, c_gslot fine,
d_antipads c1, b_stitched and c_pslot base; section 6 says how much of each column is the reference's own error)

| board | C % (from Z21) | natural frequencies: f % (Q %) | first peak height %: Z11, Z22, Z21 |
|---|---|---|---|
| cavity_col | -4.96 | -0.06 (+2), +2.27 (+16), +0.50 (+5) | +11, +11, +10 |
| a_plain | -5.23 | +0.49 (+3), +2.54 (+17), +1.23 (+4) | +38, +2, +28 |
| b_stitched | -4.11 | +0.42 (-0), +8.71 (+1), +1.93 (-0), +1.10 (-1); the 3-D resonance at 6.434 GHz has no counterpart | -2, -14, +9 |
| c_gslot | -5.81 | **+27.02** (+1), +2.55 (+17), +2.92 (+12) | +0, -24, -12 (different resonance: 5.33 against 4.20 GHz) |
| c_pslot | -6.24 | -5.03 (-1), +2.27 (+13), +1.30 (-3) | +12, +23, +18 |
| d_antipads | -8.21 | +2.98 (+2), +5.01 (+16), +1.72 (+15) | +40, +3, +28 |

|Z| deviation in %, median / P90 / maximum. Z21 as computed; Z11 and Z22 of the via-fed boards after adding
the low-frequency difference of the self inductances in series with the program port ("aligned"), because the strap
loop of the 3-D port is outside the 2.5-D model (section 4). Without that alignment the self terms differ by
33-44 % (median) on every via-fed board, which says nothing about the program.

| board | entry | 0.05-1 GHz | 1-6 GHz | 6-12 GHz | all (worst at GHz) |
|---|---|---|---|---|---|
| cavity_col | Z21 | 5.2 / 5.2 / 5 | 6.2 / 8.3 / 12 | 30.5 / 59.4 / 152 | 8.0 / 49.7 / 152 (9.40) |
| cavity_col | Z11 (no alignment: same port model) | 2.1 / 2.6 / 7 | 45.3 / 86.0 / 1559 | 58.4 / 243.2 / 536 | 45.6 / 163.6 / 1559 (2.32) |
| a_plain | Z21 | 5.5 / 5.7 / 6 | 11.9 / 44.9 / 64 | 56.5 / 111.0 / 546 | 14.5 / 77.6 / 546 (7.05) |
| a_plain | Z11 aligned | 5.7 / 7.7 / 11 | 5.2 / 43.0 / 171 | 9.4 / 28.8 / 179 | 6.8 / 29.9 / 179 (9.30) |
| b_stitched | Z21 | 4.3 / 4.4 / 5 | 7.0 / 10.0 / 36 | 52.3 / 125.3 / 2714 | 8.8 / 87.8 / 2714 (7.78) |
| b_stitched | Z11 aligned | 4.5 / 9.3 / 132 | 0.6 / 14.8 / 70 | 4.7 / 19.9 / 83 | 4.3 / 17.1 / 132 (0.98) |
| c_gslot | Z21 | 6.1 / 6.2 / 6 | 58.1 / 1056 / 3916 | 59.5 / 660 / 2146 | 53.5 / 699 / 3916 (5.35) |
| c_gslot | Z11 aligned | 6.3 / 8.8 / 14 | 39.7 / 300 / 702 | 9.0 / 35.0 / 189 | 10.6 / 159 / 702 (4.47) |
| c_pslot | Z21 | 6.7 / 7.6 / 8 | 22.7 / 116 / 480 | 55.8 / 105 / 734 | 43.4 / 90.0 / 734 (6.20) |
| c_pslot | Z11 aligned | 6.9 / 9.7 / 16 | 9.7 / 72.7 / 373 | 7.6 / 27.5 / 152 | 8.1 / 41.2 / 373 (3.16) |
| d_antipads | Z21 | 9.0 / 9.1 / 9 | 9.9 / 116 / 346 | 71.7 / 195 / 799 | 21.8 / 142 / 799 (6.88) |
| d_antipads | Z11 aligned | 9.2 / 12.4 / 18 | 1.8 / 66.1 / 1339 | 14.0 / 45.6 / 146 | 9.7 / 47.3 / 1339 (5.35) |

Full tables for the three mesh modes: `out/compare_<board>.md` (`compare.py <board> <tag>`), one row per board:
`summary.py [mode]`.

Reading: below 1 GHz everything is the capacitance offset (4-9 %); between 1 and 6 GHz the typical deviation is
1-12 % with P90 of 10-70 % where the first resonance is placed right, and 40-60 % (median) where it is not
(`c_gslot`, and Z21 of `c_pslot`); above 6 GHz Z21 is off by 30-70 % (median) on every board because the second
resonance is 2-9 % too high and 16 % too sharp.

### 5.3 Mesh mode

"adaptive" and "fine" agree with each other everywhere to the digits shown. "uniform" differs from them by at
most 0.01 % in C, 0.02 % in the natural frequencies of the plain boards, but by 7-8 % in the port inductances
(L11 233.8 against 216.9 pH on `a_plain`; L22 144.4 against 156.6 pH on `cavity_col`), by 0.7 % in the first
resonance of `c_pslot` (3.1845 / 3.1632 / 3.1529 GHz) and by 5.8 % in the second resonance of `b_stitched`
(7.321 against 7.746 / 7.743 GHz). In both resonance cases refinement moves the program **away** from the 3-D
value (3.3308 GHz; 7.126 GHz): the converged 2.5-D answer is further off than the coarse one, so these are
model-form differences and not discretisation error. Compared with the differences of section 5.2 the choice of
mesh mode is a minor term, except for the port inductance.

### 5.4 What the differences are made of

**(a) Port self inductance on a power plane over a ground plane: 45-54 % too high (`cavity_col`, analytic reference).**
Two pins without vias, 40 um land, on the 14 x 8 mm plate pair (which the program, having no fringing, treats as
closed); the analytic series with a square port of the same geometric mean radius (89.5 um) is an exact reference
for that closed pair and needs no 3-D model. Static sum of the series
(3000 terms): L11 114.3, L22 101.9 pH.

| source | L11 pH | L22 pH | M21 pH | first series resonance GHz |
|---|---|---|---|---|
| analytic closed series | 114.3 | 101.9 | -21.8 (fit; static sum -23.8) | 2.2930 |
| 3-D FEM, column port r = 40 um, open structure | 111.4 | 99.6 | -20.5 | 2.2984 |
| program uniform / adaptive / fine | 163.7 / 165.6 / 165.9 | 144.4 / 156.6 / 156.7 | -21.8 | 1.946 / 1.935 / 1.934 |
| program copy with the ground-sheet inductance switched off (adaptive) | 114.5 | 102.0 | -21.8 | 2.2913 |

The last row is an experiment on a copy of the package in `ref3d/prog_copy` (the repository is untouched): in
`mesh.py` the line `ell = MU * sheet.gap * (1 - 0.5 * share)` gives a power sheet mu * gap per square and a
ground sheet half of that; with the ground share set to 0.001 the copy reproduces the analytic series to 0.1-0.2 %
in L11 and L22 (adaptive and fine; uniform -1.8 % and -6.2 %) and its |Z11| deviation from the series over the
whole band drops from 43 % / 160 % / 1328 % (median / P90 / max) to 0.6 % / 3.4 % / 5.6 %. The natural
frequencies do not move (5.3512 GHz both ways), Z21 does not change. So for a single plate pair the program counts
the spreading inductance one and a half times: once in full on the power sheet and once more at half weight on the
ground sheet. (This says what the error is, not what the right rule is for a ground plane shared by two pairs.)
Scripts: `run_prog.py` with `REF3D_PROG`, `REF3D_GROUND_SHARE`, `REF3D_TAG`; outputs
`out/prog_cavity_col_*_gs0.001.npz`, `out/series_cavity_col_closed.npz`.

**(b) Where a via-fed port excites the plane pair (`a_plain`, `a_swap`, `b_stitched`).** On `a_plain` the 3-D
first-resonance peaks are 34.8 / 29.6 / 28.9 ohm (Z11 / Z22 / Z21), the program gives 47.9 / 30.1 / 36.9 ohm.
The analytic series with its ports at the **power-via** positions gives 45.9 / 29.2 / 36.5 ohm (the program),
with its ports at the **ground-via** positions 32.5 / 29.2 / 30.8 ohm (the 3-D model). In this stack
(Top / P / G) the via that crosses the P-G cavity is the ground via, through the antipad of P; the power via ends
on P and never enters the cavity. The program excites the pair at the power-via landing. A program-only
check: exchanging the two vias of port 1 (`a_swap`) changes its Z11 first peak from 47.9 to 32.2 ohm.
On `b_stitched` (Top / G1 / P / G2) the power via does cross the G1-P cavity and the Z11 first peak agrees within
2 % (Z22 -14 %, Z21 +9 %: there the ground via crosses the lower pair P-G2, so the picture is mixed). The size of the effect is the change of the mode amplitude over the 0.8 mm between the two vias, so it
grows with frequency and with the via spacing. Outputs: `out/series_a_plain_power.npz`,
`out/series_a_plain_ground.npz`, `out/prog_a_swap_*.npz`.

**(c) A slot or holes in the ground plane change only the capacitance (`c_gslot`, `d_antipads`).**

| change relative to `a_plain` | dC % | first natural frequency % | dM21 pH |
|---|---|---|---|
| closed slot 0.3 x 6 mm in G: 3-D (`fine` meshes; `base`: -0.78, -20.5, -12.9) | -1.00 | -20.9 (5.309 -> 4.200 GHz) | -13.2 |
| the same: program | -1.61 | -0.00 | -0.4 |
| the same slot cut in P (`c_pslot_closed`): program only | - | -28.2 (5.335 -> 3.829 GHz) | - |
| 25 antipads r 0.25 mm in G: 3-D (sound meshes `c1` / `fine`; `base`: -2.27, -2.45, -1.5) | -1.29 (electrostatic unit cell: -2.5) | -2.41 | -1.3 |
| the same: program | -4.39 | -0.00 | -0.9 |

The program meshes the slot in the ground sheet ("GND 삼각형 3,418개") but the ground sheet is reduced to nine
unknowns ("자유도 1,806 → 9") and the inductance of the pair sits on the power sheet, so the detour of the return
current does not reach the cavity. Result: the first resonance of `c_gslot` is 27 % too high (26.5 % against the coarser 3-D mesh); with the
antipad field 3.0 % (of which 0.5 % is already there without the holes). When the same slot is in the power plane the
program does react (3.829 GHz); that number has no 3-D counterpart here (not run).

**(d) Slot in the power plane open at the rim (`c_pslot`).** Both models agree on the mechanism: 3-D -37.3 %
in the first natural frequency relative to `a_plain`, program -40.3 % (uniform) to -40.9 % (fine); port
inductance change dL11 +57.5 pH against +59.8 to +61.2 pH; dM21 -29.6 against -38.0 to -39.0 pH. The remaining
4.4-5.3 % in frequency has the sign of the missing fringing field across the 0.3 mm slot and at the 2 mm neck.

**(e) No fringing field (all boards).** Against the 3-D runs C is 4.1-5.2 % low on the plain boards (8.2 % with
the antipad field) and the second natural frequency (across the 8 mm width) is 2.3-2.6 % high; against the
converged static values of section 3.5 the capacitance deficit is 3.2 % (`cavity_col`: 39.68 against 41.00 pF),
about 4.5 % with the cover layer (`a_plain`) and about 6.5 % with the antipad field. With the refined references of section 3.5 (FDTD and FEM with a 0.25 mm rim) the program's natural
frequencies on the plate pair with air above are -0.05 to -0.26 % (first), **+1.3 to +1.7 %** (second) and +0.04 to
+0.27 % (third): about half of the raw second-mode figure was the reference.
Growing the power outline does not repair the rest: with 0.124 mm added on all sides (`run_prog.py <board>
adaptive 1e12 0.124`; the true static fringe length is 0.084-0.087 mm) the natural frequencies of `cavity_col`
become 5.2581, 9.0799, 10.4904 GHz, that is 1.8-2.0 %, 1.4-1.8 % and 2.4-2.6 % below the refined references; an open edge adds capacitance at a voltage maximum but along a side edge the magnetic field
fringes as well, and an outline offset cannot do both. For the antipads the program removes the whole hole
area (4.39 % of C); the converged unit cell of section 3.5 says 59 % of it (2.5 % of C); the program's own
formula for unresolved apertures would give 52 % (2.3 %), but it is not applied to holes that are meshed.

**(f) No radiation.** Q of the program is 49.8-49.9 for the first two modes of the plain boards (1 / tand = 50), the 3-D model has
48.5-48.7 (first mode) and 42.4-43.1 (second mode, radiating from the long edges), 50.0 for the shielded
`b_stitched`. Peak heights are therefore 3 % (first) and 16-17 % (second mode) high before anything else.

**(g) Two ground planes (`b_stitched`).** The 3-D model has resonances at 5.289, 6.434, 7.126, 9.175 and
10.652 GHz; the program at 5.312, 7.32 (uniform) or 7.75 (adaptive, fine), 9.352 and 10.77. One resonance
(6.434 GHz) is missing and the next one is 2.7 % or 8.7 % high depending on the mesh mode. This board has a single
3-D mesh and no refinement check; the missing resonance is reported as an observation, not as a verified defect.

## 6. What the differences mean, and how much of them could be the reference's own error

Ranked by size. "Reference error" is the figure of section 3.6 for that quantity.

| # | difference (program minus reference) | size | reference error for that quantity | judgement |
|---|---|---|---|---|
| 1 | A slot in the **ground** plane does not enter the inductance of the plane pair | first resonance +27 % (`c_gslot`) | 0.4 % (two meshes) | real; the largest term found |
| 2 | Self inductance of a small port between a power and a ground plane | +45-54 % (`cavity_col`) | none: analytic series; a copy of the program with the ground-sheet share removed matches it to 0.1-0.2 % | real, cause identified |
| 3 | A via-fed port excites the pair at the power-via landing, not where a via crosses the pair | first-peak height +38 % (Z11), +28 % (Z21) on `a_plain`; -2 % (Z11), -14 % (Z22), +9 % (Z21) on `b_stitched` | peak height 0.6 % (two meshes); the analytic series at the two positions gives the same two answers (45.9 and 32.5 ohm) without any 3-D model | real; the size depends on via spacing and mode |
| 4 | Two ground planes with stitching vias: one resonance missing, the next +2.7 % (uniform) or +8.7 % (adaptive, fine) | `b_stitched` | unknown: one mesh, not explained | observed, not verified |
| 5 | Slot in the power plane, open at the rim | first resonance -4.4 % (uniform) to -5.3 % (fine) | about 0.4-0.8 % in the direction that reduces the gap (the slot mode of `c_gslot` fell 0.4 % under refinement); one mesh | real, about -4 to -5 % |
| 6 | Holes in the ground plane: inductance not affected; whole area removed from C | first resonance +3.0 % (2.4 % of it from the holes); C 1.9 % too low in addition to the edge term | resonance 0.06 % (two meshes); C by the electrostatic unit cell | real |
| 7 | No radiation | Q +2 to +3 % (first mode), +16-17 % (second mode); peaks accordingly | the reference's radiation is 7-17 % low against FDTD, so the true gap is slightly larger (about +2.5 to +3 % and +18-20 %) | real |
| 8 | No fringing at plane edges: capacitance | raw -4.1 to -5.2 % | 0.8-1.7 % of that is the reference (rim under-resolved) | real: -3.2 % (air above the plane) to -4.5 % (dielectric above) against the converged static values |
| 9 | No fringing: second natural frequency (across the 8 mm width) | raw +2.3 to +2.6 % | 0.4-1.0 % of that is the reference | real: +1.3 % (against FDTD) to +1.7 % (against FEM with a 0.25 mm rim) on the plate pair with air above; about +1.6 to +2.1 % with the cover layer (estimate) |
| 10 | No fringing: first natural frequency | raw -0.06 to +0.5 % | 0.2-0.3 % | **not significant** (-0.05 to -0.26 % on the plate pair against the refined references) |
| 11 | Mesh mode of the program (uniform / adaptive / fine) | L11, L22 up to 8 %; `c_pslot` resonance 1 %; `b_stitched` second resonance 5.8 %; everything else below 0.05 % | - | small next to 1-7; in the two resonance cases the refined answer is further from 3-D |

Not assessable with these boards: the self inductance of a via-fed port (the 3-D port has a strap loop the
2.5-D port does not have; 317-325 pH against 203-234 pH says nothing), conductor loss, anything below 50 MHz.

Two remarks for the methodology decision, both limited to these synthetic boards (16 x 10 mm, 0.1 mm
dielectric, perfect conductors):

- The errors that dominate are **model form** (items 1-7), not discretisation. On the plain boards the three
  mesh modes agree to 0.03 % in the resonances while the model is up to 27 % away from the reference.
  Agreement between two successive meshes cannot see these terms: on `c_gslot` the program's own adaptive log
  reports a last change of 0.07-0.27 % while the first resonance is 27 % off.
- Items 2 and 6 are the cheap ones to test in the program: the ground-sheet share is one factor in
  `mesh.py` (with the open question of what is right for a ground plane between two power planes), and the hole
  capacitance has a formula in the program already (`apertures.electric_fill`) that is within 12 % of the
  converged unit-cell value for r = 2.5 h but is applied only to apertures that are not meshed.

What a later session should know about the reference itself: it is trustworthy for resonance positions at the
1 % level (0.3 % for the first mode) and for capacitance at the 1.5 % level, **provided** the rim error is kept in mind (same sign as a
fringing field); statements about 1 % effects need the rim refined to 0.25 mm or less, or the static tools
(`edge_static.py`, `hole_static.py`), or the FDTD (`fdtd.py`, which was mesh-converged on the 0.5 mm plate pair
in 42-147 s).

## 7. Not done

- **Real boards and PowerSI.** Nothing here can say how the program behaves on the real boards; those files and
  the commercial solver are not in this container.
- **Conductor loss.** All references use perfect conductors (the SPD uses sigma = 1e12 S/m to match). The
  impedance-sheet option in `fem3d.py` exists but was not validated; skin effect, plane resistance and the
  low-frequency R are not tested by this track.
- **FastHenry2 / FasterCap / Palace / dolfinx / pymeep**: not built (section 1).
- **Order 3 on open structures**: only on the closed cavity; the open boards are order 2 with one or two meshes.
- **`b_stitched`**: one mesh, no refinement check, no explanation of the 6.43 GHz resonance.
- **`c_pslot`**: one mesh (base). **`c_pslot_closed`, `a_swap`**: program only, no 3-D run.
- **Strap width** (`a_plain w01`, width 0.1 mm) was queued and removed for time; a strap wider than the via top
  (`w04`) was dropped because it would end in free space. The sensitivity of L11 to the strap is therefore not
  quantified, which is one more reason not to compare L11 of the via-fed boards.
- **FDTD**: `fdtd.py` handles only boxes and gap ports, so the via-fed boards have no FDTD counterpart; on the
  0.1 mm plate pair a single grid was run (278 s), the grid refinement was done on the 0.5 mm pair only.
- **Thick metal, pads, anti-pad capacitance of a via barrel, frequency-dependent er**: not modelled.
- **Memory**: the guidance was 2 GB per run; the board runs needed 1.6-4.2 GB (section 9), and one case of
  `hole_static.py` (order 4, rim 5 um) reached 10 GB for about 100 s before it was stopped and removed from the
  script. A first version of `edge_static.py` without a size cap reached 2.5 GB and was stopped.

## 8. References and how far each was verified

| # | source | where opened | level | used for |
|---|---|---|---|---|
| R1 | T. Okoshi, T. Miyoshi, "The planar circuit - an approach to microwave integrated circuitry", IEEE Trans. MTT 20(4), 245-252, 1972, DOI 10.1109/TMTT.1972.1127730 | publisher record via web search | bibliographic record only | origin of the planar-circuit (cavity) formulation; the series in section 3.1 was derived here |
| R2 | D. R. Jackson, N. G. Alexopoulos, "Simple approximate formulas for input resistance, bandwidth, and efficiency of a resonant rectangular patch", IEEE Trans. AP 39(3), 407-410, 1991 | abstract page | abstract only | that closed-form radiation-Q formulas exist; the formula itself was not obtained, so Q_rad of the 3-D runs is not checked against it |
| R3 | R. Rimolo-Donadio et al., "Physics-based via and trace models for efficient link simulation on multilayer structures up to 40 GHz", IEEE Trans. MTT 57(8), 2072-2083, 2009, DOI 10.1109/TMTT.2009.2025470 | abstract page | abstract only | that closed-form via models built on the parallel-plate impedance exist; section 5.4 (b) rests on the runs made here, not on this paper |
| R4 | NGSolve 6.2.2608 and netgen-mesher 6.2.2608 wheel metadata | `pylib/*.dist-info/METADATA` | file read | `License-Expression: LGPL-2.1-only` |
| R5 | openEMS source, git 016ae13: `python/openEMS/openEMS.pyx` (docstrings of `AddEdges2Grid`, `AddLumpedPort`, `SetBoundaryCond`), `python/Tutorials/*.py` (`Zin = port.uf_tot / port.if_tot`), `COPYING`, `README.md`, `python/setup.py` | local clone `src/openEMS-Project` | source code read | thirds rule at metal edges, lumped port, PML_8, input impedance convention; GPL-3.0-or-later (CSXCAD `python/setup.py`: LGPL-3.0-or-later) |
| R6 | PyPI JSON of `openems`, `pymeep`, `palace`, `fenics-dolfinx`; raw `LICENSE` of awslabs/palace and NanoComp/meep; README of ediloren/FasterCap | `refs/` | file read | section 1 |
| R7 | Hammerstad-Jensen microstrip impedance and effective-permittivity formulas, Hammerstad open-end length extension | not opened | **not verified (memory)** | used during the work as a plausibility estimate of the edge fringing (+4.3 % of C); superseded by the electrostatic computation of section 3.5 (i) (+3.35 %) and not used for any figure of this report |
| R8 | `docs/method-research.md` of the repository (untracked), item N10 | file read | full text read | the program's own list of approximations: fringing, via-to-via 3-D coupling and fields outside the planes "없음" |
| R9 | `pi_analyzer/mesh.py` 333, 351-359; `geometry.py` 23-96, ~372; `apertures.py` 91-98; `layout.py` 153-162; `ground.py` | repository | source code read | section 5.4 |

No statement about a commercial solver is made anywhere in this report.

## 9. Files, commands, run time and memory

Everything is in `research/ref3d/`; `README.md` there has the install
steps and the commands. Scripts: `fem3d.py` (solver), `boards.py`, `spd.py`, `run_fem.py`, `run_prog.py`,
`fdtd.py`, `cavity.py`, `metrics.py`, `compare.py`, `summary.py`, `deltas.py`, `meshcheck.py`, `xcheck.py`,
`xcheck3.py`, `margin_table.py`, `audit.py`, `count.py`, `debug_column.py`, `hole_static.py`, `edge_static.py`,
`run_cavity_closed.py`, `run_cavity_open.py`, `queue.sh`, `build_openems.sh`. Results: `out/*.npz`
(`fem_<board>_<tag>`, `prog_<board>_<mode>`, `series_*`, `fdtd_*`), `out/compare_<board>.md|json`,
`out/meshcheck_*.txt`, `out/deltas_*.md`, `out/margin_table.md`; logs: `logs/`.

3-D FEM runs (order 2, 12 mm air, 2 threads, machine shared with seven other agents):

| run | unknowns | direct solves | s per solve | total s | peak memory GB | sweep check |
|---|---|---|---|---|---|---|
| cavity_col c1 | 79 281 | 8 | 8.0 | 105 | 1.64 | 6.0e-8 |
| cavity_small m12 / fine | 77 667 / 107 505 | 13 / 10 | 18.9 / 21.9 | 322 / 282 | 1.88 / 2.70 | 5.2e-11 / 8.9e-9 |
| a_plain base / fine | 98 343 / 135 033 | 8 / 8 | 21.5 / 34.6 | 243 / 378 | 2.64 / 3.51 | 1.4e-10 |
| c_gslot base / fine | 105 747 / 146 733 | 7 / 7 | 21.5 / 36.5 | 217 / 349 | 2.91 / 3.84 | 4.2e-9 |
| c_pslot base | 105 762 | 8 | 27.6 | 301 | 3.08 | 8.4e-10 |
| d_antipads base / c1 | 167 145 / 166 605 | 8 / 8 | 33.5 / 23.3 | 369 / 266 | 4.17 / 3.25 | 6.1e-10 / 4.7e-10 |
| b_stitched base | 157 089 | 8 | 25.1 | 287 | 3.23 | 1.7e-7 |

FDTD (openEMS, 2 threads): 0.5 mm plate pair 42 s (178 000 cells) and 147 s (391 000 cells) to -70 dB; 0.1 mm
plate pair 278 s (294 000 cells) to -60 dB. `edge_static.py` about one minute per stack; `hole_static.py` about
two minutes. The program needs 0.1-1.1 s for the same 521 frequencies. Times per solve vary by a factor of two with the
load of the other agents.

Keeping the tool: this folder is in the session scratchpad and can be cleared. Scripts, `README.md`, `REPORT.md`,
`out/`, `logs/`, `refs/` and `prog_copy/` are 4 MB together; `pylib` (1.3 GB), `oems_venv`, `opt` and `src`
(220 MB) can be rebuilt from the README.
