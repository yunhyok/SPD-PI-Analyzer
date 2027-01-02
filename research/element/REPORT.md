# Track "element": element order, mass treatment and numerical dispersion

Research only. This track edited nothing under `<repo>` (branch
`claude/beautiful-curie-131v8x` at ffd08a5, v0.4.0). At the end of this track `git status --short` shows
` M .gitattributes`, ` M pyproject.toml`, `?? docs/method-research.md` and `?? research/`: those are the
main work's (written 14:15 to 15:14 UTC on 2027-01-01), not this track's. Its `research/element/` is a
copy of this track's folder taken at 15:00:58 UTC, before experiment H, the α = 0.55 gap runs, the
back-to-back timings and this version of the report (section 10 lists what is newer).
Everything of this track is under `research/element/`
(called `E/` below). Every number in a table comes from a run made for this track; the script and the
output file are named next to it. Python: `.venv/bin/python`, one process at a
time, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1`, every run under `timeout 175`.

Two kinds of reference are used and they are not interchangeable:

* **analytic**: the closed-form series of a rectangular plane pair with ring ports (`E/analytic.py`). It is
  independent of any mesh. Self-check: x-sum against y-sum 3e-15, against the double series 1e-9 to 1e-13
  (`E/out/analytic_selfcheck.txt`).
* **same-model fine run**: the same pipeline on a much finer mesh. It shares the model and the code with
  the run under test, so it measures discretisation error only and says nothing about model error. Every
  table that uses it says so.

## 0. Bottom line

1. The current discretisation (P1 triangles, cotangent stiffness, row-sum lumped mass, square grid cut by
   Delaunay) has one systematic wave error: every plane resonance is too low, by 0.139 % at a pitch of
   λ/36 (worst of 40 modes), and second order in the pitch (0.45 % at λ/20, 1.26 % at λ/12, 2.86 % at λ/8).
   In |Z| this shows on the flanks of resonances as about Q × shift.
2. λ/36 is only used while `bbox area [mm²] × f_top [GHz]² × εr ≤ 2.08e6`. Above that the 30,000-point cap
   coarsens the grid: 100 × 100 mm at 10 GHz runs at λ/26, 200 × 150 mm at 10 GHz at λ/15, 250 × 180 mm at
   10 GHz at λ/12.2 (section 2).
3. **Blending the lumped mass with the consistent P1 mass (lumped share α ≈ 0.55) removes about three
   quarters of that error**: worst resonance error 0.139 % → 0.034 % at λ/36 and 1.26 % → 0.28 % at λ/12,
   against the analytic frequencies, on the repository's own mesh. It stays symmetric positive definite
   and adds no unknowns. In its plain form it costs matrix entries: +24 to +111 % CPU in back-to-back
   pipeline runs.
3a. **The same blend can be laid on the stiffness pattern** (section 4.8, experiment 5.H): the coupling of
   each triangle is shared between its edges by cotangent weight, so the long edge of a right triangle gets
   none. Same accuracy (0.032 to 0.034 % at λ/36, |Z| P90 0.31 to 0.33 % and 0.95 to 0.99 %), no added matrix entries on the
   repository lattice, provably positive definite for a lumped share of at least 1/3, and **+4 to +11 % CPU**
   instead of +24 to +111 %. This form is this track's own construction; whether it is already published
   was not established (related papers could be seen at abstract level only).
4. Inside the pipeline the gain is real where dispersion is the dominant error (rectangular plane pair,
   resonance positions, large or low-loss planes) and absent where another error dominates (L-shaped board
   on the coarse fixed mesh: no gain, transfer P90 7 to 15 % worse).
5. The full consistent mass is worse than the lumped mass. An equilateral start lattice helps only
   together with the blend and was worse on the L-shaped board [corrected 2027-01-02: at the pitch x1; better at
   x1.8 and x3, section 5.B]. A stiffness-proportional mass correction
   with a fixed factor lost positive definiteness on an irregular mesh (item 3a is its safe form). Modified
   quadrature is the same matrix as the blend.
6. Quadratic elements are about 100 times more accurate per unknown for waves at the present pitch, but
   need their own contact rule (without one the self impedance is off by 5 to 15 %), cost 1.85 times the
   factorisation time of blended P1 at equal unknowns, and mean rewriting the mesh layer.
7. Even with the blend the transfer impedance of an electrically large plane at the cap stays poor
   (P90 26 to 30 % on 250 × 180 mm at 10 GHz). The cap warning must stay.

## 1. What the code does now

| aspect | code | what it is |
|---|---|---|
| grid pitch asked | `pi_analyzer/mesh.py:291-293` (`spacing`) | `min(2 mm, λ/36)` at the top frequency in the layer's dielectric |
| pitch per sheet | `mesh.py:319` | `max(10 µm, min(size, sqrt(area/270)))` with contacts (`/12` without) |
| 30,000-point cap | `mesh.py:28` (`triangulate`) | `h = max(pitch, sqrt(bbox area/30000), longest side/30000)` |
| cap warning | `mesh.py:322-325` | warns when `bbox area > 30000 × size²` |
| grid | `mesh.py:32` | cell-centred square lattice, then Delaunay (diagonal direction not controlled) |
| mass | `mesh.py:345-346` | row-sum lumped: a third of each triangle's area (times hole fraction) per vertex, rescaled to the polygon area |
| stiffness | `mesh.py:347-354` | P1 cotangent weights, times hole fraction |
| plane capacitance | `mesh.py:407-411` | one `("cap", loss)` branch from every mesh node to the reference node |
| standing waves for the GND coupling | `mesh.py:413`, `fields.py:40-67` | `K φ = λ M φ` with the lumped mass; count `min(n-1, 5, 1+int(5·extent/λ))` at `fields.py:44` |
| bridges | `mesh.py:414-425` | charge shapes `cap × weight × mode` with the lumped weight |
| connectivity | `reduce.py:103` | `"cap"` branches are left out of the connectivity check |
| default mesh mode | `adapt.py` `MODES`, `api.py:124` | `"adaptive"` = 2 % target change, at most 4 refinements |

Assessment: for a static or low-frequency solve the lumped mass is the natural choice (an M-matrix, one
branch per node). For waves it is the largest error term of a P1 mesh, and it has a fixed sign.

Earlier outputs that this track re-read and agrees with: `<scratch>/fem/out_exp4b.txt`
(100 × 70 mm plate at λ(2 GHz)/37.5: modes 1 to 5 low by 0.018 to 0.072 %, second order; consistent mass
high by 0.015 to 0.067 %), `.../fem/out_exp4c.txt` (pipeline |Z11| peaks low by 0.025 to 0.080 %),
`.../literature/exp_b_dispersion.out`. An earlier draft of `docs/method-research.md` (line 154) quoted
"-0.06 to -0.13 % at λ/36"; this track measures up to -0.139 % (the (8,0) mode at 9.99 GHz).

## 2. Elements per wavelength that the pitch rules give

Script `E/step1_pitch_table.py`, output `E/out/step1_pitch_table.txt` (formulas of section 1 evaluated; the
250 × 180 mm, 10 GHz row was also meshed: 30,695 nodes, λ/12.3, `E/out/expE_250x180_10GHz.txt`).
"Shift" is the lumped-mass resonance error of an axis-aligned wave at the top frequency,
`1.10 × (2πh/λ)²/24` (factor 1.10 measured, section 4.2). "Flank" is Q × shift (section 4.4).

| plane [mm] | εr | f top | λ/36 | h used | λ/h | cap binds | shift | flank, Q = 35 | flank, Q = 150 |
|---|---|---|---|---|---|---|---|---|---|
| 60 × 40 | 4 | 10 GHz | 0.416 mm | 0.416 mm | 36.0 | no | -0.140 % | 4.9 % | 20.9 % |
| 60 × 40 | 4 | 20 GHz | 0.208 mm | 0.283 mm | 26.5 | yes | -0.258 % | 9.0 % | 38.7 % |
| 100 × 100 | 4 | 10 GHz | 0.416 mm | 0.577 mm | 26.0 | yes | -0.268 % | 9.4 % | 40.3 % |
| 100 × 100 | 4 | 20 GHz | 0.208 mm | 0.577 mm | 13.0 | yes | -1.07 % | 37.6 % | 161 % |
| 165 × 104 | 4 | 6 GHz | 0.694 mm | 0.756 mm | 33.0 | yes | -0.166 % | 5.8 % | 24.9 % |
| 165 × 104 | 4 | 10 GHz | 0.416 mm | 0.756 mm | 19.8 | yes | -0.461 % | 16.1 % | 69.1 % |
| 200 × 150 | 4 | 5 GHz | 0.833 mm | 1.000 mm | 30.0 | yes | -0.201 % | 7.0 % | 30.2 % |
| 200 × 150 | 4 | 10 GHz | 0.416 mm | 1.000 mm | 15.0 | yes | -0.805 % | 28.2 % | 121 % |
| 250 × 180 | 4 | 5 GHz | 0.833 mm | 1.225 mm | 24.5 | yes | -0.302 % | 10.6 % | 45.3 % |
| 250 × 180 | 4 | 10 GHz | 0.416 mm | 1.225 mm | 12.2 | yes | -1.21 % | 42.3 % | 181 % |
| 250 × 180 | 3.4 | 10 GHz | 0.452 mm | 1.225 mm | 13.3 | yes | -1.03 % | 35.9 % | 154 % |
| 300 × 200 | 4 | 10 GHz | 0.416 mm | 1.414 mm | 10.6 | yes | -1.61 % | 56.4 % | 242 % |
| 420 × 300 | 4 | 3 GHz | 1.388 mm | 2.049 mm | 24.4 | yes | -0.304 % | 10.7 % | 45.7 % |
| 420 × 300 | 4 | 6 GHz | 0.694 mm | 2.049 mm | 12.2 | yes | -1.22 % | 42.6 % | 183 % |
| 420 × 300 | 4 | 10 GHz | 0.416 mm | 2.049 mm | 7.3 | yes | -3.38 % | 118 % | 507 % |

The cap binds when `sqrt(A/30000) > λ/36`, that is `A [mm²] × f [GHz]² × εr > 2.08e6`: with εr = 4, a
72 × 72 mm bounding box at 10 GHz or 144 × 144 mm at 5 GHz. Independently of frequency it binds above
120,000 mm² (the 2 mm ceiling). The 80-row table is in the output file. The "flank" columns are a worst
point, not a typical error; the measured distributions are in section 5.

## 3. Sources and how far each was verified

Hosts that could not be reached from the research container (`getaddrinfo ENOTFOUND`): api.crossref.org,
next.sciencegate.app, www.math.purdue.edu, and later people.tamu.edu and www.bohrium.com. After the error
said to stop trying sites, no publisher page was opened. So **no journal paper was read in full**. What is said about the papers below comes from
search-result summaries of their abstracts or bibliographic records, and is marked so. No formula or
number in this report is taken from a paper; the derivations in section 4 are this track's own and are
checked numerically.

| source | level | what it is used for here |
|---|---|---|
| K. J. Marfurt, "Accuracy of finite-difference and finite-element modeling of the scalar and elastic wave equations", Geophysics 49(5), 533-549, 1984, DOI 10.1190/1.1441689 | abstract or bibliographic record only | a weighted average of the consistent and the lumped mass gives better accuracy than either (as summarised in the search result) |
| R. Mullen, T. Belytschko, "Dispersion analysis of finite element semidiscretizations of the two-dimensional wave equation", IJNME 18(1), 11-29, 1982, DOI 10.1002/nme.1620180103 | abstract or bibliographic record only | existence of the 2-D dispersion analysis for lumped and consistent mass; nothing quoted |
| M. A. Christon, "The influence of the mass matrix on the dispersive nature of the semi-discrete, second-order wave equation", CMAME 173(1-2), 147-166, 1999, DOI 10.1016/S0045-7825(98)00266-7 | abstract or bibliographic record only | row-sum lumping gives a lagging phase error; a "higher-order" mass is a linear combination of lumped and consistent. The search summary also gave a gain of about 2 (1-D) and 4 (2-D) in mesh resolution at 2.5 % phase error; not checked against the paper |
| M. N. Guddati, B. Yue, "Modified integration rules for reducing dispersion error in finite element methods", CMAME 193, 275-287, 2004, DOI 10.1016/j.cma.2003.09.010 | abstract or bibliographic record only | shifted integration points give fourth-order dispersion for bilinear rectangles, tested on distorted meshes (search summary). The statement for P1 triangles in section 4.6 is this track's derivation, not the paper's |
| M. Ainsworth, "Discrete dispersion relation for hp-version finite element approximation at high wave number", SIAM J. Numer. Anal. 42(2), 553-575, 2004, DOI 10.1137/S0036142903423460 | abstract or bibliographic record only | existence; the order (kh)^2p of the dispersion error of degree p was not looked up: not verified. Section 5.C measures order 3.6 to 4.0 for p = 2 |
| F. Ihlenburg, I. Babuška, "Finite element solution of the Helmholtz equation with high wave number", Part I: Comput. Math. Appl. 30(9), 9-37, 1995; Part II: SIAM J. Numer. Anal. 34(1), 315-358, 1997 | abstract or bibliographic record only | the pollution effect; the k³h² form of the pollution term for linear elements was not looked up: not verified |
| I. Babuška, S. Sauter, SIAM J. Numer. Anal. 34(6), 2392-2423, 1997 | abstract or bibliographic record only | existence only |
| G. Cohen, P. Joly, J. E. Roberts, N. Tordjman, "Higher order triangular finite elements with mass lumping for the wave equation", SIAM J. Numer. Anal. 38(6), 2047-2078, 2001, DOI 10.1137/S0036142997329554 | abstract or bibliographic record only, plus the element as implemented in NGSolve (source code read) | mass-lumped P2 needs a seven-node element |
| M. Ainsworth, H. A. Wajid, SIAM J. Numer. Anal. 48(1), 346-371, 2010 | abstract or bibliographic record only | existence (optimally blended schemes); nothing quoted |
| T. Köppl, B. Wohlmuth, SIAM J. Numer. Anal. 52(4), 1753-1769, 2014; T. Apel, O. Benedix, D. Sirch, B. Vexler, SIAM J. Numer. Anal. 49(3), 992-1005, 2011, DOI 10.1137/090778018 | abstract or bibliographic record only | point sources: existence; nothing quoted. Section 5.C measures the contact case |
| NGSolve `comp/h1lumping.cpp` (`E/refs/ngsolve_h1lumping.cpp`) | source code read | seven-node lumped P2 triangle: P2 plus the cubic bubble, nodes at vertices, edge midpoints and centroid, weights 1/40, 1/15, 9/40 on the reference triangle (lines 42-57, 300-306); its header cites Cohen-Joly-Roberts-Tordjman 2001 and Geevers-Mulder-van der Vegt (arXiv 1803.10065) |
| FIAT `kmv.py` (`E/refs/fiat_kmv.py`) | source code read | KMV spaces: P(degree) plus bubbles times P(degree - shift), degree up to 6 on triangles |
| Firedrake demo `higher_order_mass_lumping.py.rst` (`E/refs/firedrake_mass_lumping_demo.rst`) | full text read | "mass-lumped" elements for p ≥ 2 have enriched interior spaces, are used with a collocated quadrature to get a diagonal mass for fully explicit time stepping, up to degree 5 |
| SPECFEM2D manual `03_mesh_generation.tex` (`E/refs/specfem2d_03_mesh.tex` line 489) | full text read (that passage) | its mesh check prints "threshold value is around 4.5 points per wavelength in elastic media and 5.5 in acoustic media" (a high-order spectral-element code; quoted for scale only) |
| H. P. Langtangen, FEM for time-dependent problems (`E/refs/langtangen_femtime.do.txt`, lines 543-584, 1269) | full text read (those passages) | for P1 both ways of lumping give the same diagonal matrix, and lumping recovers the finite-difference scheme |
| deal.II step-48 introduction (`E/refs/dealii_step48_intro.dox`), MFEM `LumpedIntegrator` (`E/refs/mfem_bilininteg.hpp:479`), spyro README (`E/refs/spyro_README.md`) | source code or full text read | lumping in these libraries serves explicit time stepping (diagonal mass); none of them is a frequency-domain argument |
| PyAEDT 1.12.0 `setup_templates.py` lines 102-114 (read by this track) | source code read | HFSS driven setup defaults there: `"BasisOrder": 1`, `"DoLambdaRefine": True`, `"MaxDeltaS": 0.02`, `"MaximumPasses": 6` |
| Scott 1973 (named in the task background) | not verified | not found; nothing is quoted from it |
| "A mass-redistributed finite element method (MR-FEM) for acoustic problems using triangular mesh", J. Comput. Phys. 323, 149-170, 2016, DOI 10.1016/j.jcp.2016.07.025 (authors as the search result lists them: E. Li, G.-R. Liu, A. G. Cheng, Z. He, G. Y. Li; order not checked) | abstract or bibliographic record only | prior art for section 4.8: the search summary says it redistributes the mass of linear triangles to balance stiffness and mass and that its dispersion error is much smaller than that of standard FEM. How it redistributes on triangles was not read |
| I. Harari, C. L. Nogueira, "Reducing dispersion of linear triangular elements for the Helmholtz equation", 2002 (journal and pages not verified) | abstract or bibliographic record only | prior art: per the search summary, method parameters that remove dispersion on a hexagonal patch of linear triangles |
| J.-L. Guermond, R. Pasquetti, CMAME 2013 (title not verified) | abstract or bibliographic record only | prior art: per the search summary, an anti-dispersion correction built on the lumped mass matrix, first term of a series, for transport problems |
| W. A. Mulder, "Performance of old and new mass-lumped triangular finite elements for wavefield modelling" (TU Delft repository record; journal data not verified) | abstract or bibliographic record only | for the lowest-order element the error shows mainly as dispersion (search summary) |

The downloaded files in `E/refs/` are untrusted data; they were only read as text.

## 4. Derivations (this track's own; each is checked by a run)

### 4.1 Every symmetric P1 mass is a blend

An element mass that treats the three vertices alike is `M_e = A [a I + b (11ᵀ - I)]`. Keeping the total
(`1ᵀ M_e 1 = A`) gives `3a + 6b = 1`: one free parameter. With `α = 1 - 12 b`,

    M_e(α) = α M_lumped + (1 - α) M_consistent = M_lumped - (1 - α) (A/12) G,
    G = [[2,-1,-1],[-1,2,-1],[-1,-1,2]]   (graph Laplacian of the triangle, unit weights).

So in the network the node-to-reference capacitors stay as they are and every triangle adds a capacitor
`-(1 - α) C' A / 12` along each of its three edges (C' = capacitance per area, A = triangle area times
hole fraction). The capacitance to the reference node is unchanged (checked: 4.000000e-11 F before and
after on the sheet of `tests/test_mesh.py::test_linear_field_energy_and_charge`, `E/out/test_capsum.txt`).
G has eigenvalues 0, 3, 3, so `M_e(α) ≥ (α + (1 - α)/4) M_lumped`: positive definite for every α in
[0, 1], with the same bound for the assembled matrix. Measured smallest eigenvalue of `D^-1/2 M D^-1/2`
(D = lumped mass): 0.629 at α = 0.5, 0.666 at 0.55, 0.722 at 0.625 on every mesh tried (bound 0.625,
0.6625, 0.719; `E/out/expF.txt`).

### 4.2 Dispersion on the two lattices

Square lattice of pitch h cut into right triangles: the diagonals carry no stiffness (cot 90° = 0), so K
is the 5-point stencil and, with wave direction θ (c = cos θ, s = sin θ), the relative frequency error is

    lumped:       -(c⁴ + s⁴) (kh)²/24            (-1/24 along an axis, -1/48 at 45°)
    consistent:   adds +(1 ∓ c s) (kh)²/12 for one diagonal direction, +(kh)²/12 averaged over both
    blend α:      (kh)² [ (1 - 2α)/24 + c²s²/12 ]   (diagonals mixed)

The repository mesh is such a lattice with diagonals chosen by Delaunay, and its lumped masses differ from
node to node (4 to 8 triangles meet at a node). Measured on it (`E/probe_diagonals.py`, `E/probe_offset.py`,
`E/out/eig_diagonals.txt`, `E/out/eig_offset_probe.txt`): the axis error is 1.10 times the ideal one, an
extra `-(kh)²/240`. With that one measured constant the formula

    repository mesh:   (kh)² [ (1 - 2α)/24 - 1/240 + c²s²/12 ]

predicts the other masses. Check on the (8,0) mode at 9.993 GHz, pitch λ(10 GHz)/36:

| lumped share α | predicted | measured (`E/out/tableA.txt` A1) |
|---|---|---|
| 1 (repository) | -0.1394 % (fitted) | -0.1392 % |
| 0.625 | -0.0444 % | -0.0445 % |
| 0.55 | -0.0253 % | -0.0256 % |
| 0.5 | -0.0127 % | -0.0129 % |
| 0 (consistent) | +0.1141 % | +0.1139 % |

Equilateral lattice of side a: lumped `-(ka)²/32`, consistent `+(ka)²/32`, both isotropic at this order,
so α = 0.5 cancels the second-order term. The same node density needs a = 1.0746 h.

### 4.3 Best lumped share

The angle-dependent part `c²s²/12` runs from 0 to 1/48 with mean 1/96, so the error band is centred on
zero when `(1 - 2α)/24 - 1/240 + 1/96 = 0`, α = 0.575. Measured (section 5.D): 0.575 is the best of eight
values at λ/36 and 0.55 at λ/12 on the repository lattice; 0.525 to 0.55 on a jittered mesh; 0.5 on the
equilateral lattice. Anything from 0.5 to 0.625 removes at least two thirds of the worst error on every
mesh tried. **0.55 is the single value used below.**

### 4.4 From a frequency shift to an impedance error

Near one resonance `|Z| ∝ 1/sqrt(1 + x²)`, `x = 2Q (f - f0)/f0`. Then `d ln|Z| / d ln f0` has its largest
magnitude Q, at x = ±1. A relative shift δ of f0 therefore gives a worst relative |Z| error of Q δ on the
flank, and much less elsewhere. Q is about 35 for the "FR4" test pair (tanδ 0.02, 0.1 mm, 18 µm copper)
and about 150 for the "low-loss" pair (tanδ 0.002, 0.2 mm).

### 4.5 Why transfer impedance on a large plane is the most sensitive quantity

A wave whose wavenumber is wrong by a fraction ε gathers a phase error `k ε L` over a path L. Loss limits
the paths that matter to about `2Q/k`, so the phase error saturates near `2 Q ε`: 0.1 rad at λ/36 and
0.9 rad at λ/12 for Q = 35. This is the practical face of the pollution effect for this model (order of
magnitude only; the k³h² form in the literature was not looked up, section 3). Section 5.E measures it.

### 4.6 Modified quadrature is the same thing for P1 triangles

P1 gradients are constant on a triangle, so no quadrature changes K. For the mass, the three-point rule at
barycentric `(t, (1-t)/2, (1-t)/2)` and its permutations gives exactly the blend with `α = t (3t - 2)`:
t = 1 is the vertex rule (lumped), t = 2/3 the consistent mass, t = 0.8604 the 50/50 blend, t = 0.8760 gives
0.55, t = 0.8985 gives 5/8. Checked: `E/check_quadrature.py`, `E/out/check_quadrature.txt`: largest
difference between rule and blend 5.6e-17; 200 random vertex-symmetric rules with 24 points each are all
blends to 1.7e-16. So "modified integration rules" are not a separate option here.

### 4.7 A correction that keeps the sparsity pattern

`M = M_lumped - Σ_T (A_T/8) K_T` has the dispersion of the 5/8 blend on the right-triangle lattice and adds
no matrix entries, because it only uses the stiffness pattern. It is not a sum of positive semidefinite
element matrices, and section 5.F shows that it turns indefinite on an irregular mesh.

### 4.8 The blend on the stiffness pattern

Keep the total coupling of a triangle, `3 (1 - α) A/12`, but share it between the three edges in
proportion to their cotangent weights, negative ones counted as zero:

    M_T = A I/3 - (1 - α) (A/12) Σ_e w_e G_e,    w_e = 3 max(cot_e, 0) / Σ max(cot, 0),
    G_e = (e_i - e_j)(e_i - e_j)ᵀ for the edge e = (i, j).

* Equilateral triangle: w = (1, 1, 1), the plain blend. Right isosceles triangle: w = (0, 1.5, 1.5), nothing
  on the long edge, so the matrix keeps the five entries per row of the stiffness.
* Rows of G_e sum to zero, so the capacitance to the reference node is unchanged.
* `Σ_e w_e G_e` has eigenvalues of at most `2 Σ w_e = 6`, hence `M_T ≥ A (1/3 - (1 - α)/2) I ≥ 0` for every
  triangle shape when α ≥ 1/3. The assembled mass is then positive definite on any mesh.
* On the right-triangle lattice the frequency correction is `+(1 - α)(kh)²/16`, isotropic. Centring the
  error band of the repository mesh, `-(kh)² [(c⁴ + s⁴)/24 + 1/240]`, needs `(1 - α)/16 = 1/32 + 1/240`,
  α = 0.433, and leaves ±(kh)²/96: ±0.0317 % at λ/36. Measured: 0.0323 % (section 5.H).

The lumped share means something different here than in the plain blend. On the right-triangle lattice
the plain blend corrects by `(1 - α)(kh)²/12`, so a pattern share α_p does the work of the plain share
`1 - 0.75 (1 - α_p)`: 0.433 ↔ 0.575, 0.4 ↔ 0.55, 0.5 ↔ 0.625.

Relation to section 4.7: for a triangle without an obtuse angle, `Σ_e w_e G_e = 6 K_T / Σ cot`, so the
pattern blend is `M_lumped,T - (1 - α) (A_T / (2 Σ cot)) K_T`: the stiffness-proportional correction, but
scaled per triangle by the sum of its cotangents (2 for a right isosceles triangle, where α_p = 0.5 gives
exactly the `A_T/8` of section 4.7) and with an obtuse angle left out. That scaling is what keeps every
element matrix positive semidefinite; the fixed `A_T/8` of section 4.7 needs `Σ cot ≤ 8/3` and fails on thin
triangles. Checked on 200,000 random triangles, 97 % of them obtuse, angles down to 0.006°
(`E/check_pattern_psd.py`, `E/out/check_pattern_psd.txt`): smallest eigenvalue over `A/3` is +0.1496 at
α = 0.433 (bound `1 - 1.5 (1 - α)` = 0.1495), +0.0001 at 1/3, -0.0499 at 0.30; row sums equal to the lumped
mass to 7e-17.

This form is this track's construction. Whether it is in the literature was not established: a search
found related work only at abstract level (MR-FEM, Harari and Nogueira, Guermond and Pasquetti, section 3)
and their texts could not be opened.

## 5. Experiments

### 5.0 Checks of the tools

| check | result | where |
|---|---|---|
| analytic series, two summation orders and the double series | agree to 3e-15 and 1e-9 to 1e-13 | `E/out/analytic_selfcheck.txt` |
| fine P1 mesh with meshed ring ports (up to 275,951 nodes) against the series | converges at second order for both masses: transfer error at 10 GHz 6.4e-2 → 1.6e-2 → 4.0e-3 (lumped), 1.3e-2 → 3.5e-3 → 8.5e-4 (50/50) | `E/check_fine.py`, `E/out/check_fine.txt` |
| private copy of the pipeline with default switches against the repository | largest difference 2.1e-12 of max \|Z\| on demo, cavity and L-board, uniform and adaptive | `E/expB0.py`, `E/out/expB0_compare.txt` |
| repository test files run against the private copy, default switches | 191 passed, 21 skipped (GPU) | `E/run_tests_variant.py`, `E/out/tests_variant.txt` |
| the same comparison with the repository after the `MODAL = "pattern"` switch was added to the private copy | largest difference 2.1e-12 | `E/out/expB0_compare2.txt` |
| jittered meshes of experiments D, F and H | no point outside the plate, area equal to the plate, smallest triangle at least 0.116 of the median | `E/out/probe_jitter_p1.txt`, `E/out/probe_jitter_expH.txt` |

The private copy `E/variant/pi_analyzer/` differs from the repository only in `mesh.py` and `fields.py`
(switches `MASS`, `LATTICE`, `MODAL`, `GRID_LIMIT`, `fields.MODE_LIMIT`; `diff` shown in section 5.B).

### 5.A Rectangular plane pair, standalone, against the analytic series

`E/expA.py` (solver `E/elem.py`: the repository's `triangulate` and `wells` contact rule for one power sheet
over one facing sheet, no GND network), tables by `E/tableA.py` → `E/out/tableA.txt`; raw results
`E/out/expA_*.json`. Plate 60 × 40 mm, εr 4, three ring ports of radius 0.1 mm, 40 modes below 10 GHz.
"hex" is the equilateral lattice at the same node density (pitch × 1.0746). 76 runs; reciprocity
`|Z - Zᵀ|/max|Z| ≤ 1.8e-14`; smallest eigenvalue of Re Z between 4.682e-3 and 4.687e-3 Ω in every run.

Largest resonance error of the 40 modes [%]:

| lattice | pitch | nodes | lumped | consistent | 50/50 | 0.55 | 0.575 | 5/8 lumped |
|---|---|---|---|---|---|---|---|---|
| square | λ/36 | 14,311 | 0.1392 | 0.1670 | 0.0463 | 0.0342 | (0.0319, 5.D) | 0.0445 |
| square | λ/20 | 4,513 | 0.4530 | 0.5393 | 0.1484 | 0.1095 | 0.1075 | 0.1483 |
| square | λ/12 | 1,703 | 1.2627 | 1.4842 | 0.3904 | 0.2828 | 0.3154 | 0.4282 |
| square | λ/8 | 785 | 2.8608 | 3.1700 | 0.7215 | not run | not run | 1.0334 |
| hex | λ/33.5 | 14,203 | 0.1090 | 0.1108 | 0.0014 | not run | not run | 0.0271 |
| hex | λ/18.6 | 4,443 | 0.3487 | 0.3665 | 0.0079 | not run | not run | 0.0912 |
| hex | λ/11.2 | 1,649 | 0.9747 | 1.0110 | 0.0328 | not run | not run | 0.2624 |
| hex | λ/7.4 | 769 | 2.1936 | 2.3192 | 0.1659 | not run | not run | 0.6782 |

Observed orders between successive pitches: 1.9 to 2.2 on the square lattice (1.5 for the 50/50 blend
between λ/12 and λ/8) and 2.8 to 4.0 for hex 50/50 (`E/out/tableA.txt` A4).

|Z| error [%] over linear 1-10 GHz (301 points), "FR4" loss: self median / P90 / max ; transfer median / P90 / max.

| lattice, pitch | lumped (repository) | consistent | 50/50 | 0.55 | 5/8 lumped |
|---|---|---|---|---|---|
| square λ/36 | 0.25 / 1.21 / 2.83 ; 0.46 / 3.50 / 16.52 | 0.32 / 1.50 / 5.96 ; 0.59 / 4.55 / 22.69 | 0.04 / 0.28 / 1.62 ; 0.10 / 1.05 / 6.84 | 0.04 / 0.30 / 1.21 ; 0.11 / 0.92 / 5.51 | 0.09 / 0.36 / 1.12 ; 0.10 / 1.02 / 4.36 |
| square λ/20 | 0.95 / 3.85 / 8.00 ; 1.63 / 11.24 / 56.07 | 0.99 / 4.76 / 20.06 ; 1.82 / 14.51 / 91.75 | 0.13 / 0.82 / 6.27 ; 0.40 / 3.53 / 23.22 | 0.22 / 0.85 / 5.26 ; 0.37 / 3.15 / 18.43 | 0.30 / 1.31 / 3.83 ; 0.45 / 4.08 / 14.36 |
| square λ/12 | 2.50 / 10.22 / 21.87 ; 4.67 / 30.42 / 173.0 | 2.49 / 12.72 / 57.07 ; 5.29 / 39.74 / 476.4 | 0.26 / 1.92 / 15.57 ; 0.78 / 9.12 / 75.94 | 0.26 / 2.25 / 12.66 ; 0.94 / 8.64 / 55.02 | 0.65 / 3.44 / 8.58 ; 1.03 / 10.67 / 41.25 |
| square λ/8 | 4.81 / 22.07 / 39.59 ; 10.20 / 66.79 / 244.2 | 5.37 / 24.86 / 107.7 ; 11.22 / 91.43 / 1743 | 0.59 / 4.56 / 30.76 ; 2.01 / 27.30 / 364.2 | not run | 1.34 / 7.00 / 19.35 ; 2.84 / 33.73 / 126.9 |
| hex λ/33.5 | 0.24 / 1.22 / 3.47 ; 0.46 / 3.34 / 15.62 | (in file) | 0.01 / 0.05 / 0.07 ; 0.01 / 0.09 / 0.80 | not run | 0.06 / 0.34 / 0.85 ; 0.11 / 0.83 / 3.95 |
| hex λ/18.6 | (in file) | (in file) | 0.02 / 0.16 / 0.24 ; 0.05 / 0.46 / 2.69 | not run | (in file) |
| hex λ/11.2 | (in file) | (in file) | 0.23 / 0.66 / 1.24 ; 0.25 / 1.95 / 15.05 | not run | (in file) |

The same with "low" loss (Q about 150):

| lattice, pitch | lumped (repository) | consistent | 50/50 | 0.55 | 5/8 lumped |
|---|---|---|---|---|---|
| square λ/36 | 0.74 / 8.51 / 32.75 ; 1.45 / 14.13 / 56.66 | 0.93 / 9.97 / 72.72 ; 1.81 / 17.00 / 83.74 | 0.07 / 1.22 / 15.58 ; 0.20 / 3.42 / 28.67 | 0.08 / 1.20 / 11.10 ; 0.26 / 3.31 / 24.17 | 0.16 / 1.86 / 11.36 ; 0.24 / 4.01 / 19.36 |
| square λ/20 | 3.04 / 26.73 / 62.64 ; 4.20 / 40.67 / 328.2 | 2.58 / 30.18 / 351.1 ; 5.63 / 49.09 / 329.1 | 0.29 / 3.97 / 64.13 ; 0.67 / 10.70 / 87.06 | not run | 0.57 / 6.57 / 31.17 ; 0.82 / 12.92 / 54.32 |
| square λ/12 | 7.12 / 55.39 / 178.0 ; 12.00 / 94.13 / 1254 | 7.15 / 56.87 / 590.7 ; 14.18 / 100.2 / 1228 | 0.64 / 10.64 / 250.3 ; 1.91 / 33.26 / 204.6 | 0.68 / 9.86 / 153.8 ; 2.36 / 33.43 / 124.7 | 1.29 / 16.03 / 63.74 ; 2.02 / 36.11 / 137.0 |
| hex λ/33.5 | 0.68 / 7.82 / 28.77 ; 1.46 / 14.24 / 50.75 | (in file) | 0.01 / 0.07 / 0.47 ; 0.02 / 0.14 / 1.01 | not run | 0.17 / 1.88 / 8.34 ; 0.36 / 3.55 / 10.10 |

Reading:

* Lumped → 0.55 at λ/36: self P90 1.21 → 0.30 %, transfer P90 3.50 → 0.92 %, transfer max 16.5 → 5.5 %
  (FR4); self P90 8.5 → 1.2 %, transfer P90 14.1 → 3.3 % (low loss).
* The consistent mass is worse than the lumped mass in every row (its error is the larger of the two and
  has the opposite sign).
* The blend at λ/20 (self P90 0.82 to 0.85 %, transfer P90 3.2 to 3.5 %) is as good as the lumped mass at
  λ/36 (1.21 %, 3.50 %) with 3.2 times fewer nodes.
* Among 0.5, 0.55 and 5/8 the medians and P90 favour 0.5 to 0.55 and the maxima favour 5/8. The spread
  between them is small next to the step from the lumped mass.
* The maxima of the 50/50 blend at coarse pitch in the low-loss case (250 % at λ/12, 447 % at λ/8 for the
  self term) are larger than those of the lumped mass (178 %, 308 %). A maximum over 301 points of a
  Q = 150 response is a single flank point; in the same rows the median improves 11 to 12 times and P90
  3.4 to 5.2 times. It is reported because it is the one statistic where the blend is not better.

### 5.D Does the gain survive meshes that are not a lattice?

`E/expD.py` → `E/out/expD.txt`, `E/out/expD_alpha_scan.txt` (env `ALPHAS`). Same plate, no ports except in
"graded"; largest resonance error of 40 modes [%] (mean error in brackets in the files).

| pitch | mesh | lumped | 5/8 | 50/50 | consistent |
|---|---|---|---|---|---|
| λ/36 | square (repository) | 0.1392 | 0.0445 | 0.0463 | 0.1670 |
| λ/36 | hex, same node density | 0.1102 | 0.0279 | 0.0012 | 0.1096 |
| λ/36 | jitter ±0.3 pitch, Delaunay | 0.1363 | 0.0341 | 0.0218 | 0.1520 |
| λ/36 | rings of 8 points at 3 contacts, radius pitch/2 … pitch/32 | 0.1391 | 0.0445 | 0.0463 | 0.1669 |
| λ/36 | patches of halved pitch next to unrefined cells | 0.1365 | 0.0436 | 0.0444 | 0.1632 |
| λ/20 | square / jitter | 0.4528 / 0.4331 | 0.1481 / 0.1086 | 0.1490 / 0.0709 | 0.5399 / 0.4907 |
| λ/12 | square / jitter / patches | 1.2653 / 1.2467 / 1.0481 | 0.4299 / 0.3482 / 0.3489 | 0.3910 / 0.1761 / 0.3275 | 1.4860 / 1.3458 / 1.2196 |

Scan of the lumped share (largest error [%]):

| mesh | 0.65 | 0.625 | 0.6 | 0.575 | 0.55 | 0.525 | 0.5 | 0.45 |
|---|---|---|---|---|---|---|---|---|
| square λ/36 | 0.0508 | 0.0445 | 0.0382 | **0.0319** | 0.0342 | 0.0403 | 0.0463 | 0.0583 |
| square λ/12 | 0.4862 | 0.4299 | 0.3735 | 0.3170 | **0.2833** | 0.3371 | 0.3910 | 0.4990 |
| jitter λ/36 | 0.0409 | 0.0341 | 0.0273 | 0.0205 | **0.0136** | 0.0153 | 0.0218 | 0.0348 |
| jitter λ/12 | 0.4179 | 0.3572 | 0.2964 | 0.2355 | 0.1746 | **0.1135** | 0.1667 | 0.2835 |
| hex λ/36 | 0.0334 | 0.0279 | 0.0224 | 0.0170 | 0.0115 | 0.0061 | **0.0012** | 0.0105 |
| hex λ/12 | 0.3177 | 0.2686 | 0.2194 | 0.1701 | 0.1208 | 0.0738 | **0.0305** | 0.0799 |
| rings at contacts λ/36 | 0.0508 | 0.0445 | 0.0381 | **0.0318** | 0.0342 | 0.0402 | 0.0463 | 0.0583 |
| halved-pitch patches λ/36 | 0.0498 | 0.0436 | 0.0374 | **0.0312** | 0.0325 | 0.0384 | 0.0444 | 0.0562 |

The blend keeps a factor 3 to 10 on jittered, graded and locally refined meshes. The mesh qualities were
0.69 (square), 0.39 (hex, at the boundary) and 0.32 (jitter) in the worst triangle.

### 5.E Large plates at the 30,000-point cap, standalone, against the analytic series

`E/expE.py A_MM B_MM FTOP_GHZ [LOSS]` → `E/out/expE_*.txt`. Repository `triangulate` at the cap plus `wells`,
three ring ports; |Z| error [%] over 0.5 to 1.0 f_top (61 points): self median / P90 / max ; transfer
median / P90 / max. The 0.55 column is from `MASSES=0.55 expE.py …` → `E/out/expE_*_055.txt`.

| plate, top frequency, loss | λ/h | lumped (repository) | 5/8 lumped | 0.55 | 50/50 |
|---|---|---|---|---|---|
| 250 × 180 mm, 10 GHz, FR4 (16.7 × 12 wavelengths) | 12.3 | 1.55 / 4.61 / 6.26 ; 11.10 / 71.61 / 1361 | 0.80 / 2.21 / 3.02 ; 3.77 / 29.54 / 389 | 0.71 / 1.99 / 2.53 ; 4.40 / 27.86 / 227 | 0.70 / 1.95 / 2.61 ; 4.87 / 25.71 / 193 |
| 420 × 300 mm, 6 GHz, FR4 | 12.2 | 1.41 / 3.43 / 4.43 ; 9.29 / 58.40 / 385 | 0.78 / 1.59 / 2.33 ; 3.72 / 24.55 / 177 | 0.66 / 1.44 / 1.97 ; 4.52 / 29.46 / 126 | 0.58 / 1.47 / 1.74 ; 5.16 / 33.22 / 109 |
| 200 × 150 mm, 6 GHz, FR4 | 25.1 | 0.65 / 1.54 / 2.11 ; 2.21 / 13.51 / 52.2 | 0.21 / 0.52 / 0.82 ; 0.52 / 4.37 / 66.5 | 0.16 / 0.41 / 0.74 ; 0.63 / 4.46 / 68.4 | 0.15 / 0.51 / 0.77 ; 0.87 / 5.57 / 69.2 |
| 250 × 180 mm, 10 GHz, low loss | 12.3 | 10.02 / 25.94 / 35.66 ; 35.74 / 156.1 / 2255 | 2.93 / 11.60 / 21.73 ; 10.03 / 49.45 / 1024 | 2.23 / 9.63 / 22.45 ; 12.44 / 55.82 / 1662 | 3.29 / 11.95 / 26.69 ; 14.49 / 67.77 / 2021 |

Below half the top frequency (0.01 to 0.5 f_top, 21 log points) the 250 × 180 mm FR4 plate has
0.05 / 0.61 / 1.31 ; 0.03 / 2.84 / 14.1 (lumped) and 0.035 / 0.15 / 0.40 ; 0.011 / 1.27 / 8.35 (5/8).

The pattern blend of section 4.8 on the same plates (`PATTERN=0.4,0.433 expE.py …` → `E/out/expE_*_pattern.txt`):

| plate, top frequency, loss | pattern 0.4 | pattern 0.433 |
|---|---|---|
| 250 × 180 mm, 10 GHz, FR4 | 0.68 / 2.05 / 2.73 ; 4.26 / 27.69 / 254 | 0.73 / 2.02 / 2.87 ; 4.13 / 25.90 / 299 |
| 420 × 300 mm, 6 GHz, FR4 | 0.66 / 1.48 / 2.00 ; 4.25 / 31.22 / 140 | 0.67 / 1.51 / 2.12 ; 3.81 / 23.00 / 155 |
| 200 × 150 mm, 6 GHz, FR4 | 0.15 / 0.40 / 0.73 ; 0.68 / 4.52 / 68.9 | 0.16 / 0.45 / 0.72 ; 0.52 / 4.56 / 68.3 |
| 250 × 180 mm, 10 GHz, low loss | 2.30 / 10.09 / 22.24 ; 12.15 / 55.90 / 1740 | 2.00 / 9.82 / 21.48 ; 11.60 / 53.35 / 1538 |

Reading: at the cap the blend cuts the self P90 2.1 to 3.7 times and the transfer P90 1.8 to 3.2 times, but
the transfer impedance is still wrong by tens of percent at P90 (23 to 33 % with FR4 loss at λ/12). The transfer maximum on 200 × 150 mm did not
improve (52 → 67 to 69 %). The maxima sit at nulls of |Z21|.

### 5.B The same change inside the pipeline (private copy)

Change in the private copy (`diff` of `E/variant/pi_analyzer/mesh.py` against the repository, the part that
matters; `scale` is the factor of `mesh.py:346`):

    if MASS != 1.0:
        coupling = (1 - MASS) * np.repeat(areas * fraction / 12, 3) * scale
        graph.edges["cap", sheet.loss].extend(
            zip(ids[ia], ids[ib], -sheet.capacitance / shape.area * coupling))

Standing waves, bridges and hole fraction keep the lumped mass (`MODAL = "lumped"`). Using the blended
mass there too (`MODAL = "blend"`, generalised eigenproblem) changed no reported figure in the third
digit (`E/out/expB_cavity_table.txt`), so it is not needed.

Boards (`E/boards.py`): `cavity` 60 × 40 mm two-layer pair, FR4 loss, three ports between the plane nodes;
`cavlow` the same with tanδ 0.002 and 0.2 mm; `ell` 30 × 20 mm three-layer board, L-shaped power plane with
a 0.4 mm slot, four via ports; `ellcaps` the same with four 100 nF capacitors. Driver `E/expB.py`,
wrapper `E/pipe.py`, logs `E/out/expB_*_runs*.txt`, `E/out/expB_runs_055.txt`, arrays `E/out/expB_*.npz`,
tables `E/report_tables.py BOARD REF [BAND…]` → `E/out/tables_pipeline.md` (417 lines, all rows).
"x1" is the repository pitch (λ/36 at 10 GHz); "fixed" is the v0.4.0 contact rule without refinement
passes; "adaptive" is the default mode.

**Stamps, passivity, reciprocity** (181 saved runs, 135 with a blended mass, of them 109 plain and 26 on the
stiffness pattern; `E/out/pipeline_run_summary.txt`): the smallest eigenvalue of
every reduced Galerkin stamp, relative to its largest, lies between -6.7e-16 and +9.5e-20 (semidefinite to
rounding, with up to 522,024 negative `cap` branches); the smallest eigenvalue of Re Z lies between
7.06e-3 and 7.66e-3 Ω (passive). The pipeline's Z is symmetrised at `solver.py:281`, so a reciprocity check
on its output is always exactly 0 and proves nothing; reciprocity of the blended system itself is shown
by the standalone solver (≤ 1.8e-14, section 5.A).

**Cost.**

Back-to-back runs, CPU seconds of the whole analysis, smallest of 2 or 3 repetitions
(`E/queue10.sh`, `E/out/expB_runs_timing.txt`, `E/out/timing_summary.txt`); "pattern" is section 5.H:

| run | unknowns | `cap` branches lumped / plain / pattern | lumped | plain blend 0.55 | pattern blend 0.433 |
|---|---|---|---|---|---|
| cavity x1 fixed | 14,314 | 14,311 / 98,719 / 71,550 | 3.3 s | 4.5 s (+36 %) | 3.6 s (+9 %) |
| cavity x0.4 fixed (grid limit raised to 200,000) | 87,607 | 87,607 / 609,631 / 438,026 | 26.1 s | 55.1 s (+111 %) | 28.9 s (+11 %) |
| ell x0.2 fixed (limit 200,000) | 60,677 | 60,681 / 420,726 / 303,368 | 14.5 s | 21.3 s (+47 %) | 15.1 s (+4 %) |
| ell x1 adaptive | 6,600 | 6,606 / 45,105 / 34,267 | 2.1 s | 2.6 s (+24 %) | 2.3 s (+10 %) |

Individual repetitions scatter by up to 39 % on this shared machine (all values are in the summary file)
[corrected 2027-01-02: 35 % before; 14.5 and 19.7 s, 2.3 and 3.2 s].
Earlier single samples, taken at other times, gave 2.4 to 2.8 s → 4.0 to 4.2 s for cavity x1 and
21.5 → 47.4 s for cavity x0.4 (plain blend). Peak memory of the plain blend: 249 → 266 to 268 MiB
(cavity x1), 679 → 915 MiB (cavity x0.4); not read for the pattern blend.

Profile of cavity x1 (`E/profile_blend.py`, `E/out/profile_blend_x1.txt`): SuperLU factorisation (30
calls) 1.28 → 2.18 s, Galerkin products 0.33 → 0.68 s. On the right-triangle lattice the matrix pattern
goes from 5 to 7 entries per row, because the diagonals carry mass but no stiffness. One factorisation
plus three solves, best of five (`E/expC.py 4`, `E/out/expC_part4.txt`): 65.6 → 109.5 ms at 14,311
unknowns, 12.5 → 25.0 ms at 4,513.

**Cavity (FR4) against the analytic series, transfer impedance only** (the pipeline's self term holds an
extra series term, section 10): |Z21| error [%] over 1-10 GHz, median / P90 / max, and the shift of the
|Z21| peaks above 2 GHz (mean / worst, %).

| run | lumped | 5/8 | 0.55 | 50/50 |
|---|---|---|---|---|
| fixed x1, error | 0.83 / 21.47 / 44.02 | 0.63 / 20.92 / 44.94 | 0.69 / 20.87 / 45.11 | 0.72 / 20.89 / 45.23 |
| fixed x1, peak shift | -0.043 / -0.110 | -0.006 / -0.053 | +0.001 / -0.044 | +0.006 / -0.037 |
| adaptive x1, error | 0.81 / 21.07 / 44.86 | 0.60 / 20.88 / 45.60 | 0.61 / 20.84 / 45.67 | 0.60 / 20.82 / 45.72 |
| adaptive x1, peak shift | -0.037 / -0.083 | -0.006 / -0.035 | +0.000 / -0.027 | +0.004 / -0.021 |
| fixed x3 (λ/12), error | 5.37 / 31.58 / 120.1 | 1.79 / 23.17 / 49.33 | 1.64 / 23.87 / 64.57 | 1.61 / 24.60 / 86.49 |
| fixed x3, peak shift | -0.411 / -0.850 | -0.058 / -0.383 | +0.010 / -0.319 | +0.057 / +0.305 |
| fixed x0.4 (λ/90), error | 0.49 / 20.94 / 44.86 | not run | 0.55 / 20.94 / 45.01 | 0.55 / 20.94 / 45.03 |
| fixed x1 with 20 / 60 standing waves, lumped | 2.74 / 10.16 / 58.3 and 1.84 / 7.23 / 52.1 | | | |

Reading: the peak positions and the median improve with the blend. **P90 (about 21 %) and the maximum
(about 45 %) do not move with the mass or with the pitch** (λ/36 and λ/90 give the same), and they do move
with the number of standing waves in the GND coupling. That difference is a property of the model
(`docs/adaptive-mesh.md` section 09 documents the coupling through 1 to 5 standing waves), not of the
discretisation, and it is about six times the transfer P90 that the lumped mass causes at λ/36 (3.5 %).

**Cavity against the same-model fine run** (x0.4, 87,607 unknowns, 50/50 mass; shares model and code).
|Z| error [%], 1-10 GHz: self median / P90 / max ; transfer median / P90 / max.

| run | lumped | 5/8 | 0.55 | 50/50 |
|---|---|---|---|---|
| fixed x1 (λ/36) | 0.20 / 0.73 / 1.69 ; 0.50 / 3.56 / 11.87 | 0.11 / 0.27 / 0.48 ; 0.10 / 1.00 / 3.88 | 0.10 / 0.20 / 0.69 ; 0.11 / 0.82 / 5.26 | 0.08 / 0.19 / 0.91 ; 0.11 / 0.96 / 6.26 |
| adaptive x1 (default mode) | 0.23 / 0.75 / 1.48 ; 0.40 / 2.83 / 10.16 | 0.18 / 0.38 / 0.50 ; 0.12 / 0.80 / 2.15 | 0.17 / 0.33 / 0.56 ; 0.09 / 0.67 / 3.47 | 0.16 / 0.33 / 0.71 ; 0.08 / 0.87 / 4.54 |
| fixed x1.8 (λ/20) | 0.54 / 2.07 / 5.38 ; 1.68 / 11.25 / 34.95 | 0.20 / 0.78 / 1.97 ; 0.49 / 4.18 / 16.08 | 0.15 / 0.52 / 2.84 ; 0.35 / 3.22 / 22.14 | 0.11 / 0.44 / 3.43 ; 0.38 / 3.21 / 26.58 |
| fixed x3 (λ/12) | 1.54 / 5.04 / 14.79 ; 3.95 / 30.69 / 111.0 | 0.38 / 1.90 / 4.95 ; 1.05 / 10.98 / 33.19 | 0.18 / 1.21 / 6.99 ; 0.94 / 10.74 / 55.22 | 0.14 / 1.01 / 8.41 ; 0.82 / 12.81 / 72.86 |
| adaptive x3 | 0.59 / 2.11 / 3.63 ; 1.23 / 9.43 / 38.21 | 0.42 / 1.58 / 2.68 ; 0.72 / 9.33 / 30.98 | 0.33 / 1.08 / 1.90 ; 0.32 / 5.01 / 33.05 | 0.42 / 1.01 / 2.90 ; 0.48 / 4.15 / 27.66 |
| hex x1.0746 | 0.16 / 0.71 / 2.06 ; 0.53 / 3.45 / 10.95 | not run | not run | 0.08 / 0.16 / 0.23 ; 0.03 / 0.23 / 1.43 |

The reference itself is uncertain by the difference between the fine lumped and the fine blended run:
0.02 / 0.11 / 0.38 ; 0.10 / 0.61 / 2.05. Against the fine *lumped* run the fixed x1 rows read
0.17 / 0.61 / 1.37 ; 0.45 / 2.84 / 10.02 (lumped), 0.10 / 0.20 / 0.71 ; 0.11 / 0.80 / 5.36 (5/8),
0.07 / 0.18 / 1.06 ; 0.11 / 0.99 / 7.08 (0.55), 0.06 / 0.19 / 1.29 ; 0.12 / 1.35 / 8.32 (50/50): the same
ranking. In 0.1-1 GHz the self term is 0.054 / 0.163 / 0.44 for every mass: no effect below the first
resonances.

**Low-loss cavity against the same-model fine run** (x0.4, 50/50):

| run | lumped | 5/8 | 0.55 | 50/50 |
|---|---|---|---|---|
| fixed x1 | 0.58 / 5.10 / 24.65 ; 1.37 / 15.89 / 39.45 | 0.18 / 1.03 / 9.18 ; 0.21 / 3.34 / 13.58 | 0.11 / 0.63 / 7.92 ; 0.21 / 3.04 / 8.09 | 0.08 / 0.64 / 11.34 ; 0.16 / 2.89 / 11.60 |
| adaptive x1 | 0.60 / 4.77 / 23.21 ; 1.23 / 13.79 / 33.57 | 0.31 / 0.96 / 3.70 ; 0.18 / 1.89 / 11.43 | 0.27 / 0.43 / 2.66 ; 0.10 / 0.57 / 7.78 | 0.24 / 0.47 / 2.41 ; 0.11 / 1.40 / 6.89 |
| fixed x3 | 4.47 / 35.16 / 76.08 ; 12.64 / 97.74 / 956 | 0.75 / 10.08 / 47.89 ; 2.41 / 34.32 / 131.8 | 0.44 / 7.10 / 71.72 ; 2.24 / 30.32 / 112.5 | 0.37 / 7.58 / 139.7 ; 2.02 / 27.33 / 197.8 |

Reference uncertainty here: 0.08 / 0.97 / 5.73 ; 0.27 / 2.69 / 7.69. Against the analytic series the
low-loss transfer error is 1.89 / 32.58 / 166.7 (lumped x1), 0.91 / 25.31 / 157.7 (5/8), 0.89 / 25.33 / 156.0
(0.55), 0.82 / 25.34 / 154.8 (50/50), 0.72 / 25.29 / 153.0 (lumped x0.4): again only the median moves.

**L-shaped boards against the same-model fine run** (x0.2 fixed, 60,677 unknowns, 50/50; a second fine
run, adaptive x0.4, agrees with it to 0.04 / 0.14 / 0.32 ; 0.04 / 0.14 / 0.38; fine lumped against fine
blended 0.00 / 0.03 / 0.23 ; 0.02 / 0.13 / 0.37). |Z| error [%], 1-10 GHz.

| board, run | unknowns | lumped | 5/8 | 0.55 | 50/50 |
|---|---|---|---|---|---|
| ell, adaptive x1 (default mode) | 6,600 | 0.11 / 0.51 / 2.76 ; 0.26 / 1.46 / 5.30 | 0.07 / 0.29 / 1.06 ; 0.12 / 1.03 / 2.53 | 0.07 / 0.26 / 1.08 ; 0.12 / 0.94 / 2.67 | 0.06 / 0.30 / 1.09 ; 0.16 / 0.90 / 2.79 |
| ell, fixed x1 | 2,643 | 0.26 / 3.91 / 19.39 ; 1.13 / 6.08 / 13.44 | 0.20 / 3.95 / 19.62 ; 0.90 / 6.53 / 13.61 | 0.19 / 4.01 / 19.67 ; 0.99 / 6.65 / 13.65 | 0.19 / 4.05 / 19.70 ; 1.06 / 6.97 / 13.67 |
| ell, adaptive x3 | 860 | 0.74 / 5.20 / 19.97 ; 2.93 / 18.73 / 44.06 | 0.49 / 3.58 / 15.01 ; 2.12 / 7.67 / 17.38 | 0.44 / 3.29 / 15.18 ; 2.06 / 6.58 / 14.20 | 0.38 / 3.46 / 15.29 ; 2.13 / 8.17 / 14.45 |
| ell, adaptive x0.4 | 23,440 | 0.05 / 0.19 / 0.78 ; 0.08 / 0.44 / 1.37 | not run | not run | 0.04 / 0.14 / 0.32 ; 0.04 / 0.14 / 0.38 |
| ell, hex fixed x1.0746 | 2,549 | 0.27 / 4.62 / 24.53 ; 1.14 / 7.50 / 16.92 | not run | not run | 0.26 / 4.88 / 24.81 ; 0.96 / 8.19 / 17.13 |
| ellcaps, adaptive x1 | 4,120 | 0.20 / 1.25 / 5.38 ; 0.51 / 2.43 / 6.03 | 0.12 / 0.97 / 5.54 ; 0.31 / 1.71 / 3.77 | 0.11 / 0.97 / 5.56 ; 0.32 / 1.91 / 3.79 | 0.11 / 0.99 / 5.58 ; 0.35 / 1.92 / 3.81 |
| ellcaps, fixed x1 | 2,651 | 0.25 / 4.28 / 18.88 ; 0.98 / 5.64 / 12.63 | 0.21 / 4.50 / 19.14 ; 0.89 / 6.04 / 12.90 | 0.20 / 4.51 / 19.20 ; 0.94 / 6.33 / 12.96 | 0.19 / 4.52 / 19.23 ; 0.96 / 6.34 / 12.99 |
| ellcaps, adaptive x3 | 895 | 0.64 / 4.44 / 21.20 ; 2.69 / 13.90 / 45.72 | 0.43 / 3.99 / 15.76 ; 1.92 / 7.13 / 15.96 | 0.35 / 4.18 / 15.86 ; 1.69 / 6.00 / 13.33 | 0.34 / 4.38 / 16.05 ; 1.61 / 5.77 / 11.49 |

Reading:

* With the default adaptive mesh the blend helps: ell self P90 0.51 → 0.26 to 0.30 %, transfer P90
  1.46 → 0.90 to 1.03 %, maxima halved; ellcaps P90 1.25 → 0.97 % and 2.43 → 1.7 to 1.9 %. The ellcaps
  self maximum is 3 % worse (5.38 → 5.54 to 5.58 %).
* **With the fixed mesh there is no gain**: self P90 3.91 → 3.95 to 4.05 %, transfer P90 6.08 → 6.5 to
  7.0 % (7 to 15 % worse). The |Z11| peaks of this mesh sit too high whatever the mass (worst +0.29 to
  +0.30 %; mean +0.048 % with the lumped mass, +0.09 to +0.11 % with the blend, `E/out/expB_ell_table.txt`):
  the corner and slot error dominates and has the sign opposite to the lumped dispersion, so the lumped
  error partly hides it. In 5-10 GHz alone the blend still helps a little (self P90 0.79 → 0.36 to 0.42 %).
* With the adaptive mesh the same peaks are off by -0.024 % mean / -0.069 % worst (lumped) and
  +0.003 % / +0.016 % (0.55).
* The equilateral lattice is worse than the square one on this board with either mass. [corrected 2027-01-02:
  at the pitch x1 only. With the lumped mass it has the smaller self P90 at coarser pitches: ell 7.87 against
  9.88 % at x1.8 and 18.94 against 20.64 % at x3, ellcaps 8.50 against 10.30 % and 17.01 against 18.01 %,
  `E/out/tables_pipeline.md`.]

**Interaction with the adaptive loop** (lines of the run logs; power-plane refinements and the loop's
"last change"):

| run | lumped | 5/8 | 50/50 |
|---|---|---|---|
| cavity x1 | 1 refinement, 0.42 %, 35,306 cells, 5.0 s | 1, 0.32 %, 35,292 cells, 6.3 s | 1, 0.30 %, 35,298 cells, 6.6 s |
| cavlow x1 | 1 refinement, 0.51 %, 36,494 cells, 6.2 s | **2**, 1.02 %, 52,254 cells, 12.5 s | **2**, 1.69 %, 52,491 cells, 11.3 s |
| cavity x3 | limit reached (warning), 12,247 cells | 3, 1.15 %, 9,151 cells | limit reached (warning), 12,466 cells |
| ell x1 | 4, 1.17 %, 12,873 cells, 2.2 s | 4, 1.18 %, 12,821 cells, 2.1 s | 4, 1.19 %, 12,833 cells, 2.4 s |
| ellcaps x1 | 2, 1.07 %, 7,930 cells, 1.2 s | 2, 1.11 %, 7,936 cells, 1.6 s | 2, 1.13 %, 7,938 cells, 1.4 s |

With α = 0.55 (`E/out/expB_runs_055.txt`, `expB_runs_055b.txt`): cavity x1 1 refinement, 0.31 %; cavlow x1
**2**, 1.31 %, 52,398 cells; cavity x3 3, 1.80 %, 9,046 cells; ell x1 4, 1.19 %; ellcaps x1 2, 1.13 %. On the
x3 L-boards every mass ends with the limit-reached warning (last change 4.7 to 4.8 % on ell, 1.6 to 3.6 % on
ellcaps).

On the low-loss cavity the blended mass triggers one more refinement (CPU 6.2 → 11.3 to 12.5 s). What the
loop measured on each pass (`E/probe_adaptive.py`, `E/out/probe_adaptive.txt`):

| cavlow x1 | pass 1: cells, change, threshold | pass 2 | CPU (single sample) |
|---|---|---|---|
| lumped | 28,136 → 36,494, 0.51 %, 0.59 %: settled | none | 7.4 s |
| plain blend 0.55 | 28,136 → 37,088, 1.52 %, 0.64 %: not settled | → 52,398, 1.31 %, 2.00 %: settled | 12.9 s |
| pattern blend 0.433 | 28,136 → 37,050, 1.28 %, 0.63 %: not settled | → 52,334, 1.17 %, 2.00 %: settled | 13.3 s |

So at Q of about 150 the first refinement changes a blended result 2.5 to 3 times more than a lumped one
(on the FR4 cavity it is the other way: 0.42 % lumped, 0.32 % pattern). Why was not analysed. The run
that stopped after one pass is the less accurate one: against the fine run the lumped adaptive result is
off by 4.77 % (self P90) and 13.79 % (transfer P90), the blended ones by 0.43 to 0.61 % and 0.57 to 0.98 %.
Also note what the loop's own figure misses: on cavity x1 it reports a last change of
0.42 % while the run is 0.75 % (self P90) and 2.83 % (transfer P90) from the fine run. Refinement near
contacts does not reduce the dispersion error of the rest of the plane, so a small change between passes
is not evidence that the dispersion error is small.

**Repository tests against the private copy with `MASS = 0.55`** (`E/run_tests_variant.py`,
`E/out/tests_variant.txt`): 189 passed, 21 skipped (GPU), 2 failed, both by construction:

* `tests/test_mesh.py:208` sums every `("cap", 0)` branch and expects the sheet capacitance. With the
  blend the branches to the reference node still sum to 4.000000e-11 F; the new node-to-node branches sum
  to -4.5e-12 F (`E/out/test_capsum.txt`). The test would have to count reference branches only.
* `tests/test_real_boards.py:56` writes a reference with the code under test in-process and then solves
  with the repository tree in a subprocess (`real_boards.py --tree` default). It therefore compared blended
  against lumped and found 0.01 % / 0.05 % / 0.06 % (median / P90 / max) on `demo.spd`, 1 MHz to 1 GHz,
  instead of 0.00 %. That is the size of the change on the demo board below 1 GHz, not a defect.

The same with the pattern blend (`ELEMENT_MODAL=pattern run_tests_variant.py 0.433 FILE`): 189 passed, 21
skipped, the same 2 failed for the same reasons (the board comparison reads 0.01 % / 0.04 % / 0.06 %).

### 5.C Quadratic elements (scikit-fem 13.1, research only)

`E/expC.py PART` → `E/out/expC_part1.txt` … `expC_part4.txt`, `E/out/expC_part2_n36_p2.txt`. P2 with the
consistent mass, point current at a vertex, and a contact rule built for P2 in the same spirit as
`mesh.wells` (`Quadratic.rule`, reach 2.5 element sizes). P2 pitch is twice the P1 pitch, which gives
about the same number of unknowns.

Largest resonance error of 40 modes [%] at equal unknowns:

| N (P1 pitch λ/N) | P1 lumped | P1 50/50 | P2 consistent | P1 hex 50/50 |
|---|---|---|---|---|
| 36 (about 14,300 unknowns) | 0.1392 | 0.0463 | 0.00144 | 0.00138 |
| 20 (about 4,500) | 0.4530 | 0.1484 | 0.01486 | 0.00794 |
| 12 (about 1,700) | 1.2627 | 0.3904 | 0.09521 | 0.03278 |
| 8 (about 800) | 2.8608 | 0.7215 | 0.42404 | 0.16595 |

|Z| error [%] against the analytic series, FR4, linear 1-10 GHz (self median / P90 / max ; transfer):

| unknowns | P1 lumped + wells | P1 50/50 + wells | P2 + rule | P2 without rule |
|---|---|---|---|---|
| about 14,400 | 0.25 / 1.21 / 2.83 ; 0.46 / 3.50 / 16.52 | 0.04 / 0.28 / 1.62 ; 0.10 / 1.05 / 6.84 | 0.043 / 0.133 / 0.19 ; 0.024 / 0.090 / 0.24 | not run |
| about 4,500 | 0.95 / 3.85 / 8.00 ; 1.63 / 11.24 / 56.07 | 0.13 / 0.82 / 6.27 ; 0.40 / 3.53 / 23.22 | 0.066 / 0.232 / 0.72 ; 0.033 / 0.422 / 3.61 | self 4.97 / 7.11 / 14.11 |
| about 1,750 | 2.50 / 10.22 / 21.87 ; 4.67 / 30.42 / 173.0 | 0.26 / 1.92 / 15.57 ; 0.78 / 9.12 / 75.94 | 0.138 / 0.899 / 4.09 ; 0.107 / 1.95 / 14.23 | self 6.59 / 9.37 / 18.12 |
| about 800 | 4.81 / 22.07 / 39.59 ; 10.20 / 66.79 / 244.2 | 0.59 / 4.56 / 30.76 ; 2.01 / 27.30 / 364.2 | 0.591 / 6.65 / 13.31 ; 0.558 / 9.76 / 57.66 | self 14.6 / 27.7 / 46.5 |

Contact-dominated case (part 3): loop squares between two lands of radius 0.1 mm at 1 MHz, error [%] of
the exact value, as the pitch goes 2 → 1 → 0.5 → 0.25 mm (P2 at twice the pitch):

| pair | P1 raw | P1 + wells | P2 raw | P2 + rule |
|---|---|---|---|---|
| 33 mm apart (exact 2.179 squares) | -20.1, -5.8, +4.3, +11.2 | -0.04, -0.03, -0.04, -0.01 | -10.7, -3.9, +10.7, +20.9 | -0.47, -0.00, -0.00, -0.00 |
| 1.0 mm apart (0.733) | -40.7, -14.7, +12.6, +28.3 | +5.0, +2.5, -0.2, -0.5 | -20.3, +5.7, +31.1, +61.8 | +2.2, +0.7, -1.1, -0.2 |
| 0.5 mm apart (0.512) | -51.4, -15.1, +22.0, +40.4 | +16.6, +7.1, +3.6, -1.1 | -20.1, +6.4, +51.2, +87.6 | +11.9, -0.6, +1.0, -1.6 |

(The finest P1 row is capped at 0.283 mm: 30,604 P1 against 39,605 P2 unknowns, not equal.)

Cost of one frequency at equal unknowns (part 4, best of five): P1 lumped 65.6 ms (5.0 entries per row),
P1 50/50 109.5 ms (6.9), P2 201.9 ms (11.4) at about 14,400 unknowns; 12.5 / 25.0 / 39.3 ms at 4,500.

Reading: for waves P2 is about 100 times more accurate per unknown than the lumped P1 at the present
pitch and about 30 times more than blended P1 (order 3.6 to 4.0 measured). Next to a contact the element
order buys nothing: without a contact rule neither element converges (the point-source self term diverges
logarithmically), and with a rule both are limited by the rule, including the hard case of lands five radii
apart. P2 costs 1.85 times the factorisation time of blended P1 and 3.1 times that of lumped P1 at equal
unknowns. The equilateral lattice with the 50/50 blend reaches P2's resonance accuracy with P1, but only
on a domain the lattice fits.

### 5.F A mass correction that keeps the sparsity pattern

`E/expF.py` → `E/out/expF.txt`. `M = M_lumped - Σ_T (A_T/8) K_T`.

| mesh, pitch | largest resonance error [%] | matrix entries (lumped / this / blend) | smallest eigenvalue of `D^-1/2 M D^-1/2` |
|---|---|---|---|
| square λ/36 | 0.0449 (5/8 blend 0.0445) | 72,012 / 72,012 / 99,182 | 0.405 |
| hex λ/36 | 0.0157 | 98,858 (all the same) | 0.087 |
| rings at contacts λ/36 | 0.0449 | 72,198 / 72,198 / 99,336 | 0.350 |
| **jitter λ/36** | **mass matrix not positive definite** | 99,182 | **-0.0915** |
| jitter λ/12 | 0.3483 | 11,566 | 0.172 |

The jittered meshes of experiments D and F were checked: no point outside the plate, area equal to the
plate, smallest triangle at least 0.116 of the median area (`E/out/probe_jitter_p1.txt`). The loss of
definiteness is a property of the correction, not of a broken mesh.

### 5.G The mass-lumped quadratic triangle

`E/expG.py` → `E/out/expG.txt`. Seven-node element (P2 plus the cubic bubble, scikit-fem `ElementTriCCR`)
with the mass integrated at its nodes with the weights read in NGSolve (section 3). scikit-fem's basis of
this space is not the nodal one, so the matrix is not diagonal in this run; the eigenvalues do not depend
on the basis. The bubble couples to one triangle only and can be eliminated at each frequency, which
leaves the unknowns of P2. Largest resonance error of 40 modes [%]:

| N | mesh | P2 consistent | seven-node lumped | ratio |
|---|---|---|---|---|
| 36 | square / hex / jitter | 0.00145 / 0.00069 / 0.00136 | 0.00026 / 0.00019 / 0.00027 | 5.5 / 3.6 / 5.0 |
| 20 | square / hex / jitter | 0.01481 / 0.00711 / 0.01346 | 0.00257 / 0.00206 / 0.00297 | 5.8 / 3.5 / 4.5 |
| 12 | square / hex / jitter | 0.09677 / 0.05448 / 0.09357 | 0.01819 / 0.01422 / 0.02228 | 5.3 / 3.8 / 4.2 |
| 8 | square / hex / jitter | 0.42260 / 0.26529 / 0.44750 | 0.09471 / 0.07925 / 0.10551 | 4.5 / 3.3 / 4.2 |

The consistent P2 errs high and the lumped seven-node element slightly low, so on all 20 meshes the lumped
one is 3.3 to 8.1 times closer. This is an eigenvalue test only: no |Z| run, no contact rule, no timing.
(A first run showed 4 to 5 % errors for both elements on two jittered meshes. The cause was the test mesh:
at those two pitches the jitter had moved 8 and 2 points outside the plate, `E/probe_jitter.py`,
`E/out/probe_jitter.txt`. The generator was corrected inside `expG.py` and the table is from the rerun.)

### 5.H The blend on the stiffness pattern (section 4.8)

`E/expH.py 1 36 12` → `E/out/expH_part1.txt` (eigenvalues on the meshes of 5.D; the λ/12 jittered mesh is
another random realisation than in 5.D), `E/expH.py 2 N LOSS ALPHA` → `E/out/expH_part2.txt` (|Z| against
the analytic series, set-up of 5.A), pipeline runs with the switch `MODAL = "pattern"` of the private copy:
`E/queue9.sh` and a second batch with share 0.4 → `E/out/expB_runs_pattern.txt` (26 runs), timings
`E/queue10.sh` (table in 5.B).

Largest resonance error of 40 modes [%], against the analytic frequencies:

| pitch, mesh | lumped | plain 0.55 | pattern 0.5 | 0.45 | 0.433 | 0.4 | 0.35 |
|---|---|---|---|---|---|---|---|
| λ/36 square (repository) | 0.1392 | 0.0342 | 0.0450 | 0.0355 | **0.0323** | 0.0337 | 0.0427 |
| λ/36 hex | 0.1102 | 0.0115 | **0.0016** | 0.0097 | 0.0134 | 0.0206 | 0.0316 |
| λ/36 jitter ±0.3 pitch | 0.1363 | 0.0136 | 0.0275 | 0.0166 | **0.0129** | 0.0160 | 0.0263 |
| λ/36 rings at 3 contacts | 0.1391 | 0.0342 | 0.0449 | 0.0354 | **0.0322** | 0.0337 | 0.0427 |
| λ/36 halved-pitch patches | 0.1365 | 0.0325 | 0.0440 | 0.0348 | **0.0316** | 0.0319 | 0.0407 |
| λ/12 square (repository) | 1.2653 | 0.2833 | 0.4458 | 0.3627 | 0.3344 | **0.2794** | 0.3552 |
| λ/12 hex | 0.9979 | 0.1208 | **0.0404** | 0.0595 | 0.0928 | 0.1573 | 0.2554 |
| λ/12 jitter | 1.2760 | 0.1848 | 0.3275 | 0.2313 | 0.1985 | **0.1347** | 0.2090 |
| λ/12 rings at 3 contacts | 1.2585 | 0.2730 | 0.4423 | 0.3596 | 0.3314 | **0.2766** | 0.3423 |
| λ/12 halved-pitch patches | 1.0481 | 0.2394 | 0.3651 | 0.2963 | 0.2729 | **0.2310** | 0.2960 |

Matrix entries at λ/36: square 72,012 for the lumped mass and for every pattern share, 99,182 for the plain
blend; rings 72,198 against 99,336; patches 77,490 against 106,364; on the hex and jittered meshes all
three have the same count (every edge already carries stiffness). Smallest eigenvalue of `D^-1/2 M D^-1/2`
at share 0.433 and λ/36: 0.382 (square, rings, patches), 0.452 (hex), 0.428 (jitter); at 0.35: 0.291 to
0.381 over all ten meshes. One
factorisation plus solves, best of five, square λ/36: 58.6 ms lumped, 100.8 ms plain blend, 58.2 to 60.0 ms
pattern blend.

|Z| error [%] against the analytic series, linear 1-10 GHz (self median / P90 / max ; transfer median / P90 / max);
the lumped and plain columns are repeated from 5.A:

| loss, pitch | lumped (repository) | plain 0.55 | pattern 0.433 | pattern 0.4 |
|---|---|---|---|---|
| FR4, λ/36 | 0.25 / 1.21 / 2.83 ; 0.46 / 3.50 / 16.52 | 0.04 / 0.30 / 1.21 ; 0.11 / 0.92 / 5.51 | 0.06 / 0.33 / 1.02 ; 0.10 / 0.99 / 5.43 | 0.05 / 0.31 / 1.20 ; 0.11 / 0.95 / 6.15 |
| FR4, λ/20 | 0.95 / 3.85 / 8.00 ; 1.63 / 11.24 / 56.07 | 0.22 / 0.85 / 5.26 ; 0.37 / 3.15 / 18.43 | 0.25 / 1.03 / 4.78 ; 0.39 / 3.57 / 16.00 | 0.21 / 0.87 / 5.28 ; 0.37 / 3.69 / 18.50 |
| FR4, λ/12 | 2.50 / 10.22 / 21.87 ; 4.67 / 30.42 / 173.0 | 0.26 / 2.25 / 12.66 ; 0.94 / 8.64 / 55.02 | 0.38 / 2.61 / 11.20 ; 1.04 / 9.91 / 41.97 | 0.28 / 2.28 / 12.61 ; 1.10 / 9.02 / 51.33 |
| low loss, λ/36 | 0.74 / 8.51 / 32.75 ; 1.45 / 14.13 / 56.66 | 0.08 / 1.20 / 11.10 ; 0.26 / 3.31 / 24.17 | 0.10 / 1.38 / 8.79 ; 0.31 / 3.20 / 22.07 | 0.09 / 1.22 / 10.92 ; 0.26 / 3.28 / 23.92 |
| low loss, λ/12 | 7.12 / 55.39 / 178.0 ; 12.00 / 94.13 / 1254 | 0.68 / 9.86 / 153.8 ; 2.36 / 33.43 / 124.7 | 0.77 / 12.99 / 109.4 ; 2.62 / 33.50 / 97.52 | 0.73 / 10.12 / 149.4 ; 2.48 / 36.85 / 122.5 |

Reciprocity of these runs 1.5e-15 to 2.9e-14, smallest eigenvalue of Re Z 4.683e-3 to 4.686e-3 Ω. Pattern
0.433 reproduces the plain 0.575 rows of 5.A and pattern 0.4 the plain 0.55 rows, as section 4.8 predicts.

Pipeline change in the private copy (after the `coupling` line shown in 5.B; standing waves and bridges
keep the lumped mass):

    side = np.roll(points[faces], -1, axis=1) - points[faces]
    share = np.maximum(-(side * np.roll(side, 1, axis=1)).sum(axis=2), 0.0)
    share[share < 1e-9 * share.max(axis=1, keepdims=True)] = 0.0
    shown = coupling * (3 * share / share.sum(axis=1, keepdims=True)).ravel()

and only the nonzero `shown` become `("cap", loss)` branches between `ids[ia]` and `ids[ib]`.

Pipeline (private copy), |Z| error [%] against the same-model fine run (cavity: x0.4, 50/50; L-boards: x0.2,
50/50; these references share model and code with the runs), 1-10 GHz:

| board, run | lumped | plain 0.55 | pattern 0.433 | pattern 0.4 |
|---|---|---|---|---|
| cavity, fixed x1 | 0.20 / 0.73 / 1.69 ; 0.50 / 3.56 / 11.87 | 0.10 / 0.20 / 0.69 ; 0.11 / 0.82 / 5.26 | 0.10 / 0.23 / 0.58 ; 0.09 / 0.89 / 5.34 | 0.10 / 0.21 / 0.67 ; 0.11 / 0.83 / 5.83 |
| cavity, adaptive x1 | 0.23 / 0.75 / 1.48 ; 0.40 / 2.83 / 10.16 | 0.17 / 0.33 / 0.56 ; 0.09 / 0.67 / 3.47 | 0.17 / 0.35 / 0.50 ; 0.09 / 0.72 / 3.02 | 0.17 / 0.34 / 0.56 ; 0.09 / 0.65 / 3.47 |
| cavity, fixed x1.8 | 0.54 / 2.07 / 5.38 ; 1.68 / 11.25 / 34.95 | 0.15 / 0.52 / 2.84 ; 0.35 / 3.22 / 22.14 | 0.17 / 0.62 / 2.57 ; 0.42 / 3.86 / 20.00 | 0.15 / 0.53 / 2.86 ; 0.36 / 3.65 / 22.11 |
| cavity, fixed x3 | 1.54 / 5.04 / 14.79 ; 3.95 / 30.69 / 111.0 | 0.18 / 1.21 / 6.99 ; 0.94 / 10.74 / 55.22 | 0.24 / 1.50 / 6.18 ; 1.04 / 11.10 / 42.96 | 0.19 / 1.29 / 6.95 ; 1.07 / 11.58 / 50.09 |
| cavlow, fixed x1 | 0.58 / 5.10 / 24.65 ; 1.37 / 15.89 / 39.45 | 0.11 / 0.63 / 7.92 ; 0.21 / 3.04 / 8.09 | 0.11 / 0.75 / 6.56 ; 0.26 / 3.17 / 9.37 | 0.10 / 0.67 / 7.76 ; 0.21 / 3.11 / 8.05 |
| cavlow, adaptive x1 | 0.60 / 4.77 / 23.21 ; 1.23 / 13.79 / 33.57 | 0.27 / 0.43 / 2.66 ; 0.10 / 0.57 / 7.78 | 0.30 / 0.61 / 2.93 ; 0.10 / 0.98 / 9.04 | 0.28 / 0.46 / 2.65 ; 0.10 / 0.61 / 7.69 |
| cavlow, fixed x3 | 4.47 / 35.16 / 76.08 ; 12.64 / 97.74 / 956 | 0.44 / 7.10 / 71.72 ; 2.24 / 30.32 / 112.5 | 0.46 / 7.97 / 42.24 ; 2.78 / 36.18 / 166.8 | 0.44 / 6.85 / 62.97 ; 2.35 / 32.42 / 169.5 |
| ell, adaptive x1 (default mode) | 0.11 / 0.51 / 2.76 ; 0.26 / 1.46 / 5.30 | 0.07 / 0.26 / 1.08 ; 0.12 / 0.94 / 2.67 | 0.06 / 0.24 / 1.08 ; 0.13 / 0.99 / 2.63 | 0.07 / 0.24 / 1.08 ; 0.12 / 0.93 / 2.68 |
| ell, fixed x1 | 0.26 / 3.91 / 19.39 ; 1.13 / 6.08 / 13.44 | 0.19 / 4.01 / 19.67 ; 0.99 / 6.65 / 13.65 | 0.19 / 3.98 / 19.65 ; 0.95 / 6.59 / 13.64 | 0.19 / 4.00 / 19.66 ; 0.98 / 6.59 / 13.65 |
| ell, adaptive x3 | 0.74 / 5.20 / 19.97 ; 2.93 / 18.73 / 44.06 | 0.44 / 3.29 / 15.18 ; 2.06 / 6.58 / 14.20 | 0.44 / 3.20 / 15.10 ; 2.12 / 6.54 / 15.12 | 0.42 / 3.23 / 15.16 ; 2.12 / 6.57 / 15.72 |
| ellcaps, adaptive x1 | 0.20 / 1.25 / 5.38 ; 0.51 / 2.43 / 6.03 | 0.11 / 0.97 / 5.56 ; 0.32 / 1.91 / 3.79 | 0.12 / 0.97 / 5.55 ; 0.31 / 1.80 / 3.78 | 0.11 / 0.97 / 5.56 ; 0.32 / 1.91 / 3.79 |
| ellcaps, fixed x1 | 0.25 / 4.28 / 18.88 ; 0.98 / 5.64 / 12.63 | 0.20 / 4.51 / 19.20 ; 0.94 / 6.33 / 12.96 | 0.20 / 4.51 / 19.18 ; 0.92 / 6.32 / 12.94 | 0.19 / 4.51 / 19.20 ; 0.93 / 6.33 / 12.96 |

Other figures of the pattern runs: cavity against the analytic series (transfer, fixed x1)
0.67 / 20.89 / 44.95, the same model-limited P90 and maximum as every other mass; |Z21| peak shift against
the analytic series, mean / worst: -0.001 / -0.047 % at x1 (lumped -0.043 / -0.110, plain 0.55
+0.001 / -0.044), -0.004 / -0.147 % at x1.8 (lumped -0.149 / -0.318), -0.020 / -0.350 % at x3 (lumped
-0.411 / -0.850). The fine pattern runs agree with the fine 50/50 runs to 0.00 / 0.02 / 0.06 ; 0.01 / 0.09 / 0.31
(cavity x0.4) and 0.00 / 0.00 / 0.04 ; 0.00 / 0.02 / 0.06 (ell x0.2). Reduced stamps: smallest over largest
eigenvalue between -5.3e-16 and -4.2e-20 in the 26 runs; smallest eigenvalue of Re Z 7.075e-3 to 7.655e-3 Ω.

Reading: the pattern blend gives the accuracy of the plain blend (within the spread between plain 0.55 and
0.575) at a cost of +4 to +11 % CPU instead of +24 to +111 % (table in 5.B). It shares the plain blend's
null results: nothing gained on the fixed-mesh L-boards, one more adaptive pass on the low-loss cavity. The
best share moves with the mesh as it does for the plain blend (0.433 on the lattice at λ/36, 0.4 at λ/12
and on the jittered mesh at λ/12, 0.5 on the equilateral lattice). In resonance error, share 0.4 is within
a factor 1.24 of the best share on every square-type mesh tried and 0.433 within 1.47; in the pipeline
tables the two are equal within the row-to-row scatter, and pattern 0.4 repeats the plain 0.55 column
almost digit for digit. **0.4 is the single value this track would carry into a code phase** (0.433 is
the equal alternative at λ/36).

Implementation remark for a later code phase (not tested here): each interior edge gets one branch from
each of its two triangles (71,550 `cap` branches on cavity x1, of them 57,239 negative); summing per edge
first would halve the negative branches and the Galerkin-product time, which is what is left of the extra
cost (0.24 → 0.45 s of the 3.3 → 3.6 s).

## 6. Verdict per candidate

| candidate | verdict | confidence | the numbers that decide |
|---|---|---|---|
| **Blended P1 mass on the stiffness pattern, lumped share 0.4 (0.433 equal at λ/36)** (sections 4.8, 5.H) | confirmed improvement of the dispersion error, at small cost | high for the dispersion error, medium for the end-to-end benefit | worst resonance error 0.139 → 0.034 % at share 0.4 (0.032 % at 0.433) at λ/36, 1.27 → 0.28 % (0.33 %) at λ/12, against analytic frequencies; standalone \|Z\| P90 1.21 → 0.31 % (self), 3.50 → 0.95 % (transfer) at share 0.4; pipeline peaks -0.043 → +0.001 % mean against the analytic series; positive semidefinite element by element for a share ≥ 1/3; no added matrix entries on the repository lattice; +4 to +11 % CPU; no gain on the fixed-mesh L-board |
| **Blended P1 mass, plain form, lumped share about 0.55** | confirmed improvement of the dispersion error, at a real cost | high for the dispersion error, medium for the end-to-end benefit | worst resonance error 0.139 → 0.034 % (λ/36), 1.26 → 0.28 % (λ/12) against analytic frequencies; standalone \|Z\| P90 1.21 → 0.30 % (self) and 3.50 → 0.92 % (transfer); pipeline peaks -0.043 → +0.001 % mean against the analytic series; no gain on the fixed-mesh L-board; +24 to +111 % CPU (7 instead of 5 entries per row on the lattice) |
| Full consistent P1 mass | worse | high | worst resonance error 0.167 % against 0.139 % at λ/36; \|Z\| worse in every row of 5.A |
| Equilateral start lattice, lumped mass | no improvement | high | 0.109 % against 0.139 %; \|Z\| statistics equal to the square lattice (self P90 1.22 against 1.21 %) |
| Equilateral start lattice with 50/50 mass | marginal | medium | best of all P1 variants on the rectangle (0.0014 %; \|Z\| P90 0.05 % and 0.09 %), but worse than the square lattice on the L-board at the pitch x1 (self P90 4.88 against 4.05 %) and not tried with the adaptive mesh |
| Modified quadrature for the mass | no improvement as a separate change | high | it is the blend: `α = t(3t - 2)`, difference 5.6e-17 |
| Stiffness-proportional correction with a fixed factor, `M_lumped - Σ(A/8)K_T` | worse (unsafe) | high | same error as the 5/8 blend at no extra entries on lattices, but smallest eigenvalue -0.0915 on a jittered mesh; section 4.8 is the safe form of the same idea |
| P2 with consistent mass and a P2 contact rule | promising | medium | 0.00144 % against 0.1392 % at equal unknowns; \|Z\| P90 0.13 % and 0.09 %; 1.85 times the factor time of blended P1; useless at contacts without a rule; a rewrite |
| Mass-lumped seven-node P2 | promising | low | 3.3 to 8.1 times below consistent P2 in resonance error on 20 meshes; nothing else measured |
| Finer pitch or a higher cap with the present element | marginal | high | works at second order, but matching the blend needs about 4.1 times the unknowns (CPU about 5 times by the measured exponent 1.17), where the blend costs +4 to +11 % (pattern form) or +24 to +111 % (plain form) |

## 7. For which boards and frequencies it matters

Matters:

* planes whose bounding box exceeds the cap condition of section 2 (λ/12 to λ/25 in use today);
* low-loss dielectrics at any size (Q about 150: self P90 8.5 % at λ/36 with the lumped mass);
* transfer impedance across several wavelengths, and the positions of resonance peaks and nulls;
* the upper half of the band (errors grow as f²);
* any convergence study: with the lumped mass the error has one sign, so results drift monotonically
  with the pitch.

Does not matter:

* below the first plane resonances (0.1-1 GHz on the test boards: identical figures for every mass);
* small boards meshed at λ/36 or finer with FR4 loss, where other errors are larger: the contact and
  corner error of the fixed-mesh L-board (P90 4 % and 6 %), and the model difference to the plane-pair
  series (P90 21 %);
* the demo board below 1 GHz (change 0.01 / 0.05 / 0.06 %).

What the blend does not cure: an electrically large plane at the cap still has a transfer P90 of 23 to
33 % (FR4, λ/12) after the blend. That case needs more unknowns or a higher-order element.

## 8. Negative and null results

1. Consistent mass: worse than lumped everywhere.
2. Equilateral lattice with lumped mass: no gain in |Z|.
3. Equilateral lattice on the L-shaped board: worse than the square lattice with either mass [corrected
   2027-01-02: at the pitch x1; better at x1.8 and x3, section 5.B].
4. Blended mass on the L-shaped boards with the fixed mesh: no gain; transfer P90 7 to 15 % worse.
5. Blended mass against the analytic series in the pipeline: P90 and maximum of the transfer error
   unchanged (21 % and 45 %); only the median and the peak positions improve [corrected 2027-01-02: on
   `cavity`; on the low-loss `cavlow` the transfer P90 falls from 32.58 to 25.33 %].
6. Blended mass, low loss, coarse pitch: the maximum of the self error is larger than with the lumped
   mass (250 % against 178 % at λ/12) although P90 and median are 5 to 11 times smaller.
7. Blended mass at the cap on 200 × 150 mm at 6 GHz: transfer maximum not improved (52 → 67 to 69 %).
8. Blended mass on `ellcaps` with the adaptive mesh: self maximum 3 % worse (5.38 → 5.56 %).
9. Blended mass on the low-loss cavity: one more adaptive refinement, CPU doubled.
10. Pattern-preserving correction: indefinite mass on a jittered mesh.
11. Modified quadrature: not a separate method for P1 triangles.
12. Using the blended mass also for the standing waves and bridges: no visible change.
13. P2 without a contact rule: self impedance wrong by 5 to 15 % (median) at every pitch.
14. Neither P1 nor P2 resolves two lands five radii apart at coarse pitch (+17 % and +12 %).
15. Pattern blend on the L-shaped boards with the fixed mesh: the same null result as the plain blend
    (ell self P90 3.91 → 3.98 %, transfer P90 6.08 → 6.59 %; ellcaps 4.28 → 4.51 %, 5.64 → 6.32 %).
16. Pattern blend on the low-loss cavity: the same extra adaptive pass as the plain blend (first-pass
    change 1.28 % against 0.51 % with the lumped mass; CPU 7.4 → 13.3 s, single samples).
17. Pattern blend, one share for all meshes is a compromise: 0.433 is best on the lattice at λ/36 but at
    λ/12 it leaves 0.33 % where 0.4 leaves 0.28 %, and low-loss self P90 at λ/12 is 12.99 % against 9.86 %
    for plain 0.55 (10.12 % with pattern 0.4).
18. Pattern blend at λ/12 on the low-loss cavity in the pipeline (fixed x3): transfer P90 36.2 % against
    30.3 % for plain 0.55 (lumped 97.7 %; 32.4 % with pattern share 0.4); its self maximum is lower (42 %
    against 72 %).

## 9. Not done, limits, open questions

Not done:

* No journal paper was read in full (hosts unreachable); literature is at abstract level.
* No real board, no measurement, no comparison with a commercial field solver. Such checks belong in
  `docs/offline-verification.md` for the offline machine and are named here as not yet verified.
* GPU solve path not exercised with negative `cap` branches (`tests/test_cuda.py` passes, 21 GPU tests
  skipped for want of a GPU).
* α = 0.55 was not run on the hex lattice or at λ/8. The pattern blend was not run at λ/8, with the
  equilateral lattice in the pipeline, or on meshes with many needle triangles (only the element-wise
  bound was checked there, not accuracy).
* The equilateral lattice was not tried with the adaptive mesh.
* P2 was not tried inside the pipeline; the seven-node element has only the eigenvalue test.
* The extra adaptive refinement on the low-loss cavity was measured (first-pass change 1.3 to 1.5 %
  against 0.51 %) but not explained.
* Whether the pattern blend exists in the literature was not established (texts unreachable).
* Perforated planes (hole fraction below 1) were not part of any accuracy test; the blend multiplies the
  same fraction into both mass parts, which was only exercised by the repository tests.
* Pipeline timings in the cost table are the smallest of 2 or 3 back-to-back runs on a shared machine
  (scatter up to 39 %); every other pipeline CPU figure is a single sample; `expC.py 4` and `expH.py 1`
  are best-of-five.
* Boards larger than 60 × 40 mm were run standalone only (experiment E), not through the pipeline.

Open questions:

1. Which form and which share? The pattern form costs +4 to +11 % CPU, the plain form +24 to +111 %, for
   the same accuracy; the pattern form is not a published method as far as this track could establish.
   Share 0.433 centres the error band on the lattice at λ/36; 0.4 is better at coarse pitch and is the
   value suggested here.
2. Alternatively keep the accuracy and relax the pitch: blended λ/20 equals lumped λ/36 on the cavity with
   3.2 times fewer unknowns. Not tested on boards where geometry, not wavelength, sets the pitch.
3. Should the adaptive loop also test a uniform refinement at a few frequencies? Its present "last change"
   does not see the dispersion error (section 5.B): on the low-loss cavity the lumped run settles at a
   change of 0.51 % while it is 4.8 % (self P90) and 13.8 % (transfer P90) from the fine run.
4. For electrically large planes: raise the cap, or go to P2? Neither was run in the pipeline.

## 10. Notes outside this track

* **Pipeline self impedance on the cavity board** equals the plane-pair series plus an almost constant
  series inductance of about 52 pH (54.65 pH at 0.1 GHz, 51.3 pH at 10 GHz) and a small resistance
  (`E/probe_selfterm.py`, `E/out/probe_selfterm.txt`). `μ (gap/2) ln(R/ρ)/(2π)` gives 48 to 55 pH for
  R = 5 to 10 mm. Cause not analysed. Because of it, the pipeline's self term was never compared with the
  series in this report.
* **Pipeline transfer impedance against the plane-pair series**: P90 about 21 %, maximum about 45 % on the
  FR4 cavity up to 10 GHz, the same at λ/36 and λ/90 and for every mass; 10.2 % and 7.2 % (P90) with 20 and
  60 standing waves instead of 5. Larger than every discretisation effect studied here. The limitation is
  already documented (`docs/adaptive-mesh.md` line 194: P90 0.5 to 12.5 % against full coupling on twelve
  synthetic boards up to 1 to 3 GHz, and the remark that more standing waves make the point-contact term,
  hence the self impedance, worse). This track adds only the figure at 10 GHz on one board, for the transfer
  term, against an independent closed form. With 20 or 60 waves the self term moved by 3.3 % (median)
  from the 5-wave fine run, in line with that remark.
* `solver.py:281` symmetrises Z, so reciprocity of pipeline output cannot be used as a check.
* `tests/real_boards.py` already has `--set module.NAME=value` (lines 84-88): a module-level float such as a
  lumped share could be swept on the offline machine without touching code.
* If the blend is adopted, `tests/test_mesh.py:208` must count reference branches only, and
  `tests/test_real_boards.py:56` compares the code under test with the repository tree, so it will read
  0.01 % / 0.04 to 0.05 % / 0.06 % on `demo.spd` until both sides use the same code. [corrected 2027-01-02:
  with the patch applied to the tree itself both sides do, and only `tests/test_mesh.py:208` fails,
  `research/main/tests_with_patches.txt`.]
* Newer than the copy of `research/element/` taken at 15:00:58 UTC: `REPORT.md`, `expH.py`,
  `check_pattern_psd.py`, `probe_adaptive.py`, `queue8.sh` to `queue10.sh`, `expE.py` (env `MASSES`),
  `report_tables.py` (env `MODAL`), `run_tests_variant.py` (env `ELEMENT_MODAL`),
  `variant/pi_analyzer/mesh.py` (switch `MODAL = "pattern"`), and in `out/`: `expH_part1.txt`,
  `expH_part2.txt`, `expE_*_055.txt`, `expE_*_pattern.txt`, `expB_runs_055b.txt`, `expB_runs_pattern.txt`, `expB_runs_timing.txt`,
  `timing_summary.txt`, `pipeline_run_summary.txt`, `probe_adaptive.txt`, `check_pattern_psd.txt`, `probe_jitter_expH.txt`,
  `expB0_compare2.txt`, `tests_variant.txt`, `tables_pipeline.md`, the four `expB_*_table.txt` and 41 `.npz`.
* Learned from the runs above: the blended mass
  with lumped share 0.55 cuts the P1 dispersion error about four times; the pipeline differs from the
  plane-pair series by P90 about 21 % in transfer impedance whatever the mesh.

## 11. Files and commands

All under `research/element/`:

| file | purpose |
|---|---|
| `analytic.py`, `elem.py`, `boards.py`, `pipe.py` | analytic series; standalone P1 solver; board texts; pipeline wrapper |
| `variant/pi_analyzer/`, `out/variant.diff` | private copy of the package with the research switches, and its difference from the repository (`mesh.py`, `fields.py`; 176 lines) |
| `step1_pitch_table.py` | section 2 |
| `check_fine.py`, `expB0.py`, `run_tests_variant.py MASS TEST_FILE` | section 5.0 and the test runs |
| `expA.py LATTICE N LOSS PITCH_FACTOR [MASSES]`, `tableA.py` | section 5.A |
| `expD.py [N …]` (env `ALPHAS`) | section 5.D |
| `expE.py A_MM B_MM FTOP_GHZ [LOSS]` (env `MASSES`, `PATTERN`) | section 5.E |
| `expB.py`, `runB_cavity.sh`, `runB_ell.sh`, `queue1.sh` … `queue7.sh`, `report_tables.py BOARD REF [BAND…]`, `profile_blend.py`, `probe_selfterm.py` | section 5.B |
| `expC.py PART` (env `P2ONLY`) | section 5.C |
| `expF.py`, `expG.py`, `check_quadrature.py`, `probe_diagonals.py`, `probe_offset.py`, `probe_jitter.py` | sections 5.F, 5.G, 4.2, 4.6 |
| `expH.py 1 [N …]`, `expH.py 2 N LOSS ALPHA`, `check_pattern_psd.py`, `queue9.sh`, `queue10.sh`, `probe_adaptive.py BOARD MASS MODAL` | sections 4.8, 5.H, the cost table and the adaptive-loop table of 5.B |
| `out/` | every output named above; `out/tables_pipeline.md` holds all pipeline rows |
| `refs/` | downloaded source texts (untrusted, read only) |

Example: `cd E && OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 timeout 175
.venv/bin/python expD.py 36 12`.
