# Track "adaptive": progressive multi-frequency refinement and its stopping rule

Research only. This track changed nothing under `<repo>`. `git status --short` was empty
at the start; at the end (14:45 UTC, HEAD `ffd08a5`) it shows one untracked file, `docs/method-research.md`
(written 14:15 UTC by another job, not by this track, and not touched here). All prototypes run on an
unmodified copy of the package in
`research/adaptive/variant/` (`diff -rq` against the repository package:
no difference, re-checked in this study) and change behaviour only by run-time patches.

Everything below was measured on **synthetic boards**. No real board and no PowerSI result was available, so
**nothing here validates the model itself**. Unless stated otherwise every "true error" is a discretisation
error against a much finer mesh of the *same model and the same code*. The exceptions are sections 4.2 and 4.8,
where three plain cavities are compared with a mesh-independent series solution of the same 2D equation, and
the eigenfrequency table of section 4.2 (exact values of a closed rectangle).

Folder of this track: `research/adaptive/` (called `$A` below).
Scripts are in `$A`, outputs in `$A/out/`.

## 0. Short answer

1. The owner's proposal (refine step by step at a few representative frequencies, compare with the previous
   coarser mesh, start the full sweep once the difference is inside a tolerance) **is the method v0.4.0 already
   uses**, for the power sheets and for GND (section 1). What can still be chosen is which frequencies, which
   change, which stop logic, which indicator, and the limits.
2. The change between two consecutive meshes is **not an error bound**, and it has one systematic blind spot.
   Measured on 14 boards at rail level (about 100 board-pass pairs): the error that remains over the whole band
   is a median 6.5 times (P90 19 times) the change read at the six probes; away from resonance extrema it is a
   median 1.25 times (P90 3.8 times) the change. Divided by the growth of the mesh (`change/growth`, the
   extrapolation the program's rule already contains in one of its two branches) the same ratios are 2.1 (5.1)
   and 0.42 (1.2) (section 4.1).
3. The blind spot is the **phase (dispersion) error of the lumped-mass P1 element**: resonances sit about
   `0.037 (k h)^2` too low (0.12 to 0.14 % at the start pitch of lambda/36, measured against exact values). On a
   resonance flank this is an error of 1 to 3 % in |Z| at the top of the band. The passes refine near ports,
   corners and necks and do not reduce it, so the change stays small while this error stays. Example (L-shaped
   plane): change 0.46 to 0.73 % per pass over six passes, error at the top probe 2.8 to 3.1 % through pass 3;
   with uniform refinement the same error falls to 0.45 % in two passes (section 4.2). This error can be
   estimated beforehand from the pitch and the slope of the response; `max(change/growth, estimate)` is exceeded
   by the measured error at the probes in 11 % of the cases and never by more than a factor 2, against 38 % and
   a factor 6.2 for `change/growth` alone (section 4.2).
4. In "adaptive" mode (2 %, 4 passes) the binding constraint is the **pass limit**, not the rule: 11 of 18
   boards end at the limit (whole program). Running the shipped program with the limit set to 8 and nothing
   else changed, all 18 settle; the worst self-|Z| P90 error falls from 4.2 % to 1.7 %, the worst error away
   from resonances from 8.4 % to 3.3 %, the worst low-frequency error from 5.8 % to 2.2 %, for a median 2.2
   instead of 1.8 times the start triangles (worst board 4.2 instead of 2.2 times) and 34 % more CPU time summed
   over the 18 small boards. The seven boards that settled before are unchanged (section 4.5). This is the one
   change of this track with a measured gain that needs no new method. Its cost on large boards was not
   measured.
5. The GND loop stops after one pass on 13 of 18 boards in the 0.5 % mode (two passes on four, four on one);
   its own criterion, an energy change at the top frequency, reads a median of 0.11 % at the first pass where
   the power loop reads 3.3 %. Giving GND as many passes as the power loop halves the median self-|Z| P90 error
   (0.38 % to 0.20 %) for a median 1.24 times the CPU time on these small boards; it is better on 12 boards and
   worse on 5, and the gain is of the size of the placement scatter of point 7 (section 4.6).
6. Null results: the choice of the probe frequencies that steer the refinement (top only, three, six, twelve,
   peaks of a coarse sweep) changes the error at equal triangles by less than about 10 % (top only: 10 to 30 %
   worse); a goal-oriented product indicator, a volume term and a recovery (ZZ) indicator are within 10 % of the
   current indicator; the indicator sums are useless as an error estimate (spread of two orders of magnitude);
   a plain "change below the tolerance once" rule as in the commercial default is clearly worse than the
   program's rule; the marking share does not matter between 0.3 and 0.7 because the minimum share of 20 %
   decides (sections 4.3 to 4.5).
7. Two runs of the same board that differ only in where the start grid lies (shifted by a fraction of the
   pitch) and that both report "settled at 0.5 %" differ by a median of 0.32 % and up to 1.9 % at the probe
   frequencies, and stop at different passes (section 4.7). A tolerance below about 0.5 % is below this
   scatter.
8. The current indicator against uniform refinement is board dependent: on the six boards with necks, slots,
   a finger or a small via field uniform refinement has 3 to 12 times the error at four times the start
   triangles; three boards are mixed; on plain planes and cavities, on the two larger boards and on a field of
   196 vias uniform is equal or better (via field: 0.24 to 0.5 times the error). On that via field the program's loop makes the result worse for four
   passes before it improves (0.17 to 0.45 % in self-|Z| P90) (sections 4.4 and 4.8).

The candidates and their verdicts are in section 5; what was not done is in section 8.

## 1. What v0.4.0 does (and where the owner's proposal already is)

It is implemented twice, for the power sheets of a rail group and for GND. Every row was checked against the
code in this study.

| Aspect | Code | What it does |
|---|---|---|
| Start mesh | `pi_analyzer/mesh.py:291-293` (`spacing`), `:319`, `:28` | Grid pitch `max(10 um, min(min(2 mm, lambda/36 at the top frequency), sqrt(area/270)))` (`/12` for an outline without contacts), at most 30,000 grid points per outline (`h = max(pitch, sqrt(bbox area/30000), ...)`). Contacts and seeds are mesh vertices (`triangulate`, `:21-117`, `given = vstack(xy, contacts, seeds)` at `:46`). |
| Representative frequencies | `pi_analyzer/reduce.py:58`, `:482` | `PROBES = (1.0, 0.7, 0.4, 0.2, 0.1, 0.01)` times the top frequency, snapped to the fixed band grid `union(geomspace 121, linspace 241)` (`solver.py:452`). Fixed fractions, independent of the board. |
| Solve per pass | `reduce.py:464-477` (`_probe`) | One sparse LU per probe frequency, all ports as right-hand sides: the port impedance matrix of the rail group against an ideal reference, with the decoupling parts attached. |
| Change | `reduce.py:497-498` | `max over probes of \|\|Z_k - Z_k(previous mesh)\|\|_F / \|\|Z_k\|\|_F`. |
| Stop rule | `pi_analyzer/adapt.py:90-99` (`settled`) | `change < tol * (1 if previous change < tol else growth)`, `growth = min(1, cells/cells_before - 1)`. In words: two changes in a row below the tolerance, or one change whose extrapolated remainder `change/growth` is below it. |
| Indicator | `adapt.py:13-38` (`indicators`) | Per face: sum over its three edges of the squared jump of the total sheet current through the edge (half for shared edges, whole for open edges), over `fraction * r`; summed over all probes and ports with the weight `\|sheet admittance\| / \|Z_ii\|` (`reduce.py:505-510`). No element (displacement-current) term, no transfer-impedance term. Faces in fully covered contact patches are exempt. |
| Marking | `adapt.py:41-55` (`mark`) | Doerfler bulk criterion with share 0.5 over all sheets of the rail group, and never fewer than 20 % of the faces. |
| Refinement | `adapt.py:58-87` (`bisect`), `:102-116` | Rivara longest-edge propagation path of each marked face; midpoints of terminal edges of at least `2 * FLOOR = 40 um` become seeds; the next pass triangulates from scratch with all seeds (the meshes are not nested). |
| Limits | `adapt.py:9`, `reduce.py:514` | `MODES = {"uniform": None, "adaptive": (0.02, 4), "fine": (0.005, 8)}`; no further mesh once `cells + 2*grown > max(4*cells0, cells0 + 20000)` or nothing can be split. |
| Report | `solver.py:580-598` | If a loop ends without `settled`: warning "적응형 메시 · 목표 변화 ...에서 안정되기 전에 세분화 한도 도달 · 결과 확인 필요". |
| GND loop | `pi_analyzer/ground.py:46-78` (`_fields`), `:81-141` (`build`) | Same loop, same `settled`, same budget. The fields are the return-current fields of every port under a real positive metric taken at the **top frequency only** (`coeff = abs(admittance(key, 2j*pi*max_hz, None))`), and the change is the largest relative change of their energies (`:127`). |
| Full sweep | `reduce.py:519-530` (`prepare`), `project` | Only on the final mesh, through the reduced model. |

In the terms of commercial tools the program therefore already has: several adaptive frequencies (six), a
convergence criterion on the change of the port quantity between consecutive passes, a refinement share per
pass, a pass limit and a size limit, and a warning when the limit is hit. `docs/adaptive-mesh.md` section 03
already says that the change between two passes is not an upper bound of the error and gives statistics of 57
runs; sections 4.1 and 4.2 below add where and why it fails.

The harness of this track (`$A/h.py`, `rail_loop`) restates `reduce.refined` with hooks. It reproduces the
program's loop exactly: same triangles and same changes per pass to a relative 1e-12 on four boards
(`python check_harness.py corner,neck2,lshape,field2`, output `$A/out/check_harness.txt`).

## 2. Prior art (every statement with source and level of verification)

Levels: **S** = source code read in this study, **F** = full text read, **A** = abstract or bibliographic
record only (here: text returned by the web search tool; the paper or page itself was not opened), **M** = not
verified (source not opened), **own** = derived or measured here. Hosts that could not be opened from this environment (the web
fetch tool could not resolve them; they are outside the environment's network allowlist): `www.ansys.com`,
`innovationspace.ansys.com`, `arxiv.org`. To read those sources the hosts would have to be allowed. GitHub raw
files and `git clone` of public repositories worked.

### 2a. Commercial practice

| Statement | Source | Level |
|---|---|---|
| HFSS driven setup defaults: `SolveType "Single"`, `Frequency "5GHz"`, `MaxDeltaS 0.02`, `MaximumPasses 6`, `MinimumPasses 1`, `MinimumConvergedPasses 1`, `PercentRefinement 30`, `UseMatrixConv False`, `BasisOrder 1`, `DoLambdaRefine True`, lambda target 0.3333; the template also carries `MultipleAdaptiveFreqsSetup = {"1GHz": [0.02], "2GHz": [0.02], "5GHz": [0.02]}` | PyAEDT 1.12.0, `ansys/aedt/core/modules/setup_templates.py` (`HFSSDrivenDefault`), copy in `<scratch>/literature/dl/x_pyaedt/` | S |
| Three adaptive modes: single frequency, multi-frequency (one `MaxDeltaS` per frequency) and broadband (low and high frequency): `enable_adaptive_setup_single(freq, max_passes, max_delta_s)`, `enable_adaptive_setup_multifrequency(frequencies, max_delta_s=0.02)`, `enable_adaptive_setup_broadband(low_frequency, high_frequency, max_passes=6, max_delta_s=0.02)` | PyAEDT 1.12.0, `ansys/aedt/core/modules/solve_setup.py` | S |
| Convergence can be put on chosen matrix entries with separate magnitude and phase limits: `use_matrix_convergence(entry_selection, ignore_phase_when_mag_is_less_than=0.01, all_diagonal_entries, max_delta=0.02, max_delta_phase=5, all_offdiagonal_entries, off_diagonal_mag=0.02, off_diagonal_phase=5, custom_entries)` | same file | S |
| HFSS 3D Layout: per adaptive frequency `MaxDelta "0.02"`, `MaxPasses 10`; `AdaptType` `kSingle` / `kMultiFrequencies` / `kBroadband`; `PercentRefinementPerPass 30`, `MinPasses 1`, `MinConvergedPasses 1`, `UseConvergenceMatrix False`, `MagMinThreshold 0.01` | PyAEDT 1.12.0, `setup_templates.py` (`HFSS3DLayout_*`) | S |
| Other templates of the same vendor: eigenmode `MaximumPasses 3`, transient `MaxDeltaS 0.02` with `MaximumPasses 20`, Maxwell `PercentError 1`, `MaximumPasses 10`, `MinimumPasses 2` | PyAEDT 1.12.0, `setup_templates.py` | S |
| "Delta S" is the largest change of an S-parameter between two consecutive passes, compared with a goal; the run ends at the goal or at the pass limit; for a single adaptive frequency the top of the band is the usual advice; the broadband mode chooses its frequencies itself | text returned by web search about Ansys help pages and forum posts; the pages themselves could not be opened | A |

What this supports: the commercial reference is a **change-based** rule at one to a few adaptive frequencies
with a pass limit, the same family as v0.4.0. Differences: (i) the quantity: S-parameters are bounded
(|S| <= 1), so a change of 0.02 is an absolute measure that stays meaningful at resonances, whereas the program
uses a relative change of Z; (ii) the number of consecutive converged passes is a setting (default 1);
(iii) about 30 % new elements per pass; (iv) the default is a single frequency; (v) the default pass limit is 6
or 10, against 4 in the program's "adaptive" mode. None of this says which is more accurate for a plane-pair
problem; that is measured below. How HFSS chooses the broadband frequencies is not in the PyAEDT source and was
not verified.

### 2b. Adaptive finite elements

| Statement | Source | Level |
|---|---|---|
| Kelly indicator: `eta_K^2 = sum_F c_F int_F [a du_h/dn]^2`, `c_F = h_K/24`; "In spite of the name, Kelly estimator is not truly an a posteriori error estimator, even if applied to the Poisson problem only. It gives good hints for mesh refinement, but the estimate is not to be trusted." | deal.II `include/deal.II/numerics/error_estimator.h` (class documentation), copy `<scratch>/literature/dl/gh/dealii_error_estimator.h` | S |
| The same face-jump indicator is described as a "fast error indication strategy for smooth scalar parallel problems", "appropriate only for problems with scalar diffusion coefficients (e.g. Poisson problems)"; it "does not include the volume term present in Equation 75 of Kelly et al", has no constant and ignores boundary faces | MFEM `fem/estimators.hpp` (`KellyErrorEstimator`), copy `.../dl/gh/mfem_estimators.hpp` | S |
| Residual estimator with element term: `eta_T^2 = h_T^2 \|\|volume residual\|\|^2_T + h_T \|\|[du/dn]\|\|^2_{dT}` | MooAFEM `examples/goalOrientedAFEM.m`, function `estimate` (commit 75e321e, clone in `$A/lit/mooafem`; GPL, read only) | S |
| Zienkiewicz-Zhu estimator by flux recovery; MFEM cites Int. J. Numer. Meth. Engng 33 (1992) 1331-1364 and 1365-1382 | MFEM `fem/estimators.hpp`; NGSolve tutorial `ngsolve_adaptivity.ipynb` (flux recovery in H(div), marks `eta2 > 0.25 * max`) | S |
| Doerfler ("bulk") marking: smallest set whose squared indicators sum to a share theta of the total | iFEM `fem/mark.m`; deal.II `grid_refinement.h:172` ("Also known as the bulk criterion or Doerfler marking") | S |
| W. Doerfler, "A convergent adaptive algorithm for Poisson's equation", SIAM J. Numer. Anal. 33 (1996) 1106-1124, DOI 10.1137/0733054 | bibliographic record via web search; whether it needs a fine enough initial mesh was not confirmed | A |
| Dual-weighted residual: `J(e) = sum_K (f + Laplace u_h, z - I_h z)_K - 1/2 ([d_n u_h], z - I_h z)_{dK}`; for a point value the dual solution "is the Green's function with respect to the point x0"; the weight cannot be computed on the same mesh with the same elements, since then `z - I_h z = 0` | deal.II `examples/step-14/doc/intro.dox`, copy `.../dl/gh/dealii_step14_intro.dox` | S |
| Goal-oriented marking from two energy-type indicators (primal eta, dual zeta), estimate `sqrt(sum eta^2 * sum zeta^2)`: the smaller of the two Doerfler sets (Mommer-Stevenson), or Doerfler on `rho_T = eta_T^2 sum zeta^2 + zeta_T^2 sum eta^2` (Becker-Estecahandy-Trujillo), or equally many of both (Feischl-Praetorius-van der Zee) | MooAFEM `lib/mesh/utils/marking/markGoafemMS.m`, `markGoafemBET.m`, `markGoafemFPZ.m`, `examples/goalOrientedAFEM.m` | S |
| Mommer and Stevenson, "A goal-oriented adaptive finite element method with convergence rates", SIAM J. Numer. Anal. 47 (2009) 861-886, DOI 10.1137/060675666: the goal error is bounded by the product of the primal and dual energy errors and the method converges at the sum of both rates | bibliographic record and snippets via web search | A |
| Ingelstroem and Bondeson, "Goal-oriented error estimation and h-adaptivity for Maxwell's equations", Comput. Methods Appl. Mech. Engrg. 192 (2003) 2597-2616: goal-oriented estimates from dual solutions for S-parameters | abstract via web search | A |

The claim of the task text, "for Z_ij the dual of port i's field is port j's field", was checked against the
deal.II text above (the dual of a point value is the Green's function of that point, and the system matrix here
is complex symmetric, so the Green's function of port j is port j's own field) and numerically in section 4.4.

### 2c. Helmholtz specifics

| Statement | Source | Level |
|---|---|---|
| For the h-version with P1 elements the error has a best-approximation part and a pollution (phase) part that grows with the wave number | Ihlenburg and Babuska, Comput. Math. Appl. 30(9) (1995) 9-37, DOI 10.1016/0898-1221(95)00144-N; bibliographic record via web search. The explicit `k^3 h^2` expression was **not** found in the retrieved text and is not claimed here | A |
| Local a posteriori estimators underestimate the error of Helmholtz solutions at higher wave number because of pollution | Babuska, Ihlenburg, Strouboulis, Gangaraj, Int. J. Numer. Meth. Engng 40 (1997) 3443-3462 and 3883-3900; wording as returned by web search | A |
| Classical a posteriori estimation is of little use for highly indefinite Helmholtz problems before a resolution condition is met | Doerfler and Sauter, "A posteriori error estimation for highly indefinite Helmholtz problems"; abstract and a later paper's summary via web search | A |
| 1D P1 dispersion: a lumped mass gives resonances lower by `(kh)^2/24`, a consistent mass higher by `(kh)^2/24` | own derivation from the three-point stencil (`2(1 - cos k_h h)/h^2 = k^2` for the lumped mass) | own |
| On the program's own triangulation of a rectangle: lumped mass `df/f = -0.036 ... -0.039 (kh)^2`, consistent `+0.047 ... +0.049 (kh)^2`, mean of both `+0.004 ... +0.006 (kh)^2` (direction dependent) | `$A/disp.py`, output `$A/out/disp.txt` (section 4.2) | own |

## 3. Set-up of the experiments

**Boards** (all synthetic; relative permittivity 4, loss tangent 0.02 unless noted; one rail group each).

| Board | Ports | Character | Top |
|---|---|---|---|
| corner | 3 | lands 1.5 radii from both edges of a corner | 3 GHz |
| row3 | 4 | three lands 0.3 mm apart and a lone one | 3 GHz |
| lshape | 2 | L-shaped plane, re-entrant corner, no capacitor | 3 GHz |
| slotend | 3 | 0.3 mm slot ending 0.1 mm below a land | 3 GHz |
| neck2 | 3 | two plates joined by a neck of 0.3 x 3 mm with a land on it | 3 GHz |
| field2 | 7 | 8 x 8 via field at 0.3 mm pitch, capacitors behind a 0.4 mm neck | 3 GHz |
| staple | 4 | three 0.3 mm slits, current through two 0.5 mm necks | 3 GHz |
| twolayer | 2 | plain plane, nothing to refine but the lands | 3 GHz |
| gpair | 3 | return lands close together, slot in the return plane | 3 GHz |
| lowz | 3 | a port behind a finger of 0.2 x 18 mm, ports in a corner and between two capacitors | 3 GHz |
| cavity | 2 | plain 40 x 20 mm cavity, ports between the planes, six cavity modes | 6 GHz |
| cavlow | 2 | the same with loss tangent 0.002 | 6 GHz |
| slots4 | 4 | 60 x 40 mm plane cut by four interleaved 0.3 mm slots, six capacitors | 4 GHz |
| vias200 | 8 | 14 x 14 field of power vias at 0.8 mm pitch, four capacitors | 3 GHz |
| cav3, big8 | 3, 8 | 60 x 45 mm cavity; 100 x 80 mm plane with twelve capacitors | 5, 3 GHz |

The first ten come from `<scratch>/fix-mesh-verify/vb.py`, the others from
`$A/boards.py`. The whole-program experiment additionally uses field03, neckvia, neckfree, neck2free, overlap,
straddle and thin from `vb.py` (18 boards). Start meshes have 592 to 736 triangles for the ten small boards
(pitch from the area rule, lambda/37 to lambda/45 at the top), 3482 (cavity), 4169 (slots4), 1508 (vias200).

**Two levels of experiment.**

* *Rail level* (`$A/rail.py`, `$A/exp_rail.py`): the quantity the stop rule itself watches, the port impedance
  of the rail group against an ideal reference, over the whole band (361 logarithmic points from 100 kHz to the
  top plus the six probes), through the program's own reduced model, for every pass of every variant of the loop.
  Variants run past the program's limits (up to 16 times the start triangles, or 24,000) so that rules and limits
  can be replayed afterwards.
* *Whole program* (`$A/exp_a_full.py`): `api.analyze` with the shipped modes, and with exactly p = 0..8 passes
  of both loops (budget lifted), 18 boards.

**References.** Rail level: start pitch / 8 (no grid cap, floor 5 um) plus four passes of the program's loop,
78,000 to 83,000 triangles for the ten small boards (about 130 times the start); pitch / 4 for cavity, cavlow,
slots4 (131,000 to 156,000 triangles) and vias200 (43,000; a pitch / 8 reference with 179,559 triangles was
added late and is used only where section 4.4 says so); pitch / 4 for cav3 and big8 (314,896 and 286,048
triangles). Whole program: pitch / 8 plus four passes of both
loops. **They share the model, the contact rule and the code with what is tested.** For cavity, cavlow and
cav3 there is in addition a mesh-independent cosine series of the same 2D equation (`$A/cavity_exact.py`).

**How far the references can be trusted** (next coarser level against the deepest, `$A/out/ana_stop2_14.txt`):
self-|Z| P90 0.02 to 0.15 % for corner, row3, lshape, slotend, twolayer, gpair, cavity, cavlow, slots4, vias200;
0.27 % neck2, 0.34 % field2, 0.42 % lowz, 0.81 % staple. Band maximum (Frobenius norm) 0.15 to 0.95 % for the
first group, 1.3 % slots4, 1.7 % lowz, 3.6 % neck2 and field2, 8.6 % staple. Against the exact series the
pitch/4 references of the cavities are off by at most 0.21 % and 0.30 % (transfer, band maximum) and their
resonances by -0.004 % (`$A/out/ana_cav.txt`). Consequences:

* An error counts as "above the tolerance" only if it also exceeds twice the reference resolution.
* For staple and neck2 the low-frequency reactance of the references still moves by a constant step per
  halving of the pitch (staple 0.8 % per level: -441.6, -438.2, -434.6 pH at 9 MHz; neck2 0.4 to 0.5 %;
  `$A/out/drift.txt`). Whether the model converges there at all is not settled by this track (section 7), and
  the "true errors" of these two boards are lower bounds.
* Richardson extrapolation of the three reference levels was examined and **not used**: the ratio of
  successive differences is 0.3 to 6.9 (median per board) instead of one consistent value
  (`$A/out/rich_small.txt`).

**Error measures** (percent). With `e(f) = ||Z(f) - Zref(f)||_F / ||Zref(f)||_F`, the norm of the stop rule:
`band` = max of e over the sweep; `away` = max of e over the points that are not within three sweep steps
(about 9 % in frequency) of a peak or valley of any |Zii| of the reference; `low` = max of e below 1 % of the top
frequency; `probes` = max of e at the six probes; `p90` = P90 over the band of `| |Zii|/|Zii,ref| - 1 |`, all
ports (the measure of `docs/adaptive-mesh.md`); `trel` = P90 of `|dZij|/|Zij|` over all transfer entries;
`resh`, `resf` = largest height and frequency error of a peak or valley of any |Zii|. `band` is dominated by a
few points on resonance flanks; `away`, `low` and `p90` do not depend on them.

## 4. Results

### 4.1 Reliability of the stop rule (task 3a)

**Whole program, shipped modes, 18 boards** (`python ana_a2.py`, output `$A/out/ana_a2.txt`; reference pitch/8
of the same model; "over" = above max(tolerance, twice the reference resolution)):

| Mode | End | n | p90 median (max) | away median (max) | low median (max) | trel median (max) | band median (max) | settled runs over tolerance: p90 / away / low / band |
|---|---|---|---|---|---|---|---|---|
| adaptive 2 %, 4 passes | settled | 7 | 0.53 (0.82) | 1.26 (2.61) | 0.66 (1.49) | 0.43 (1.21) | 4.3 (7.6) | 0 / 1 / 0 / 7 |
| adaptive | limit | 11 | 1.17 (4.19) | 2.98 (8.43) | 2.71 (5.80) | 1.46 (5.23) | 13.9 (40.1) | - |
| fine 0.5 %, 8 passes | settled | 15 | 0.37 (2.52) | 0.51 (2.84) | 0.45 (2.73) | 0.26 (1.02) | 2.7 (6.5) | 1 / 4 / 2 / 7 |
| fine | limit | 3 | 0.42 (1.16) | 0.38 (1.79) | 0.31 (0.51) | 0.27 (1.12) | 4.5 (8.7) | - |

Reading: (i) in the measure of the documentation (self |Z| P90) a settled run is inside its tolerance in 21 of
22 cases (the exception is field2 in fine mode with 0.62 %; straddle in fine mode shows 2.5 % but its reference
resolution is 1.9 %, so it cannot be judged);
(ii) the pointwise band maximum is above the tolerance in every settled adaptive run and in half of the settled
fine runs; (iii) 11 of 18 adaptive runs end at the pass limit, and those carry the large errors; (iv) in fine
mode 4 of 15 settled runs are above 0.5 % away from resonances.

**Rail level, 14 boards, all passes** (`python ana_stop2.py <14 boards> cur detail`, output
`$A/out/ana_stop2_14.txt`). Ratio of the error that remains after a pass to the change the rule read at that
pass (passes whose error is above twice the reference resolution, about 100 pairs):

| Error measure | error / change: median, P90, max | error / (change / growth): median, P90, max |
|---|---|---|
| band | 6.5, 19.2, 34.9 | 2.1, 5.1, 11.1 |
| away | 1.25, 3.8, 8.1 | 0.42, 1.2, 2.4 |
| low | 0.45, 2.3, 6.8 | 0.14, 0.72, 2.0 |
| probes | 2.4, 5.5, 19.4 | 0.80, 1.7, 6.2 |
| p90 | 0.80, 2.3, 3.9 | 0.21, 0.68, 1.0 |
| resh | 3.8, 14.1, 23.7 | 1.2, 4.6, 7.5 |

The growth per pass is 0.25 to 0.42 (the minimum marking share of 20 % sets it), so a convergent sequence with
error proportional to 1/cells has `error = change / growth`, about three times the change. The table says:
`change / growth` is a fair estimate (median 0.4 to 0.8, P90 1.2 to 1.7) of the error away from resonances and
at the probes, an overestimate for the P90 of |Z|, and an underestimate by a median factor 2 (up to 11) of the
pointwise band maximum. Even *at the probe frequencies themselves* the error is up to 19 times the change.

**Replay of stop rules on the program's sequence of meshes** (same output; budget of the program on). Rules:
`program` (adapt.settled); `one` = change below the tolerance once (the commercial default with one converged
pass); `two` = twice in a row; `extrapolated` = `change < tol * growth`; `two_extrapolated` = that twice in a
row. Readings: the six probes; six peaks or valleys of a sweep on the start mesh (`peaks6`); every point of the
band through the reduced model of every pass (`band`).

| Tolerance, limit | Rule, reading | settled / limit / budget | settled runs over tolerance: away / low / p90 | cells at the end / start: median (max) |
|---|---|---|---|---|
| 2 %, 4 | program, probes | 9 / 5 / 0 | 2 / 0 / 0 | 1.9 (2.8) |
| 2 %, 4 | one, probes | 12 / 2 / 0 | 4 / 2 / 1 | 1.6 (2.8) |
| 2 %, 4 | two, probes | 9 / 5 / 0 | 2 / 0 / 0 | 2.1 (2.8) |
| 2 %, 4 | extrapolated, probes | 9 / 5 / 0 | 2 / 0 / 0 | 1.9 (2.8) |
| 2 %, 4 | two_extrapolated, probes | 5 / 9 / 0 | 1 / 0 / 0 | 2.7 (3.4) |
| 2 %, 4 | program, peaks6 | 8 / 6 / 0 | 1 / 0 / 0 | 2.1 (2.8) |
| 2 %, 4 | program, band | 7 / 7 / 0 | 1 / 0 / 0 | 2.4 (3.4) |
| 0.5 %, 8 | program, probes | 10 / 3 / 1 | 2 / 0 / 0 | 4.1 (8.5) |
| 0.5 %, 8 | one, probes | 11 / 3 / 0 | 4 / 4 / 2 | 1.9 (7.8) |
| 0.5 %, 8 | extrapolated, probes | 4 / 7 / 3 | 0 / 0 / 0 | 6.9 (12.0) |
| 0.5 %, 8 | two_extrapolated, probes | 3 / 8 / 3 | 0 / 0 / 0 | 7.5 (12.0) |
| 0.5 %, 8 | program, peaks6 | 8 / 5 / 1 | 2 / 0 / 0 | 4.5 (9.2) |
| 0.5 %, 8 | program, band | 5 / 6 / 3 | 2 / 0 / 0 | 6.1 (9.2) |

In every row the band maximum is above the tolerance in all or nearly all settled runs (9 of 9 and 8 of 10 for
the program's rule), for the reason of section 4.2. Reading:

* The program's rule behaves like "twice in a row below the tolerance": at 0.5 % both give identical results.
  Its extrapolated branch rarely decides.
* The commercial-style rule `one` is worse: more runs settle, and they settle with errors above the tolerance in
  the low-frequency and P90 measures, where the program's rule has none.
* Stricter rules (`extrapolated` alone, `two_extrapolated`) and richer readings (`peaks6`, `band`) mainly turn
  "settled" into "limit": they remove the wrong "settled" verdicts away from resonances at 0.5 % (2 to 0) by
  not settling at all on most boards within the limits.
* Too early: lshape (settles at pass 2 and 3 with 3.1 % and 2.8 % error at the top probe, changes 0.46 and
  0.47 %), twolayer (pass 2, 0.57 % away from resonances at a tolerance of 0.5 %), row3 at 2 % (pass 3: change
  0.25 % after 1.2 %, error 2.1 %; the next pass changes 1.5 %). Too late: no case found in which the rule
  continued although every measure was already inside the tolerance by a wide margin; vias200 comes closest
  (changes 0.6, 0.4, 0.18 % while p90 is 0.2 to 0.5 % throughout).
* Non-monotonic changes are common (row3: 3.1, 1.2, 0.25, 1.5, 0.31 %; corner: 3.5, 0.34, 0.75, 0.58 %): a
  single small change is weak evidence, which is why `one` fails.

### 4.2 What the change cannot see: the phase error of the element

**Measured against an independent reference.** Plain cavity 40 x 20 mm, two ports, to 6 GHz, start pitch
lambda/36.9; reference: cosine series of the same 2D equation, independent of any mesh and of the contact rule
(`python ana_cav.py cavity cur,i_uni,g_071,m_l40,p_top`, output `$A/out/ana_cav.txt`). Transfer impedance:

| Run | Pass | Triangles | Change read % | Max error over the band % | Worst resonance shift % | `-(kh)^2/24` for that many triangles % |
|---|---|---|---|---|---|---|
| program loop | 0 | 3482 | - | 6.80 | -0.132 | -0.121 |
| | 1 | 4374 | 0.20 | 5.64 | -0.103 | -0.096 |
| | 2 | 5782 | 0.19 | 4.26 | -0.082 | -0.073 |
| | 4 | 10855 | 0.42 | 2.66 | -0.044 | -0.039 |
| | 7 | 26322 | 0.54 | 1.03 | -0.017 | -0.016 |
| uniform (every face split) | 1 | 7017 | 0.79 | 1.98 | -0.040 | -0.060 |
| | 2 | 14350 | 0.77 | 1.63 | -0.032 | -0.029 |
| | 3 | 29086 | 0.22 | 0.46 | -0.011 | -0.015 |
| pitch x 0.707, then program loop | 0 | 6728 | - | 3.57 | -0.062 | -0.063 |
| | 6 | 29646 | 0.19 | 1.25 | -0.018 | -0.014 |

The median error over the band is 0.0000 % and the P90 is below 0.08 % in every row: the whole error sits on the
resonance flanks. "Adaptive" mode stops at pass 1 (5.6 %), "fine" at pass 2 (4.3 %), both reporting a change of
0.2 %. With loss tangent 0.002 (cavlow) the start mesh is off by 10.6 % at the worst point, the changes are 0.3
to 1.3 % without trend, and pass 7 is still off by 1.2 %. At equal triangles uniform refinement is better here
than the program's loop by a factor 1.3 to 2.2 (7017 against 7795 triangles: 1.98 against 2.91 %; 29086 against
26322: 0.46 against 1.03 %).

**The size of the shift is the dispersion of the element.** Resonances of a closed rectangle on the program's
own triangulation at the program's start pitch, against the exact values (`python disp.py`,
`python disp.py 100 80 6 4`, output `$A/out/disp.txt`; 6 and 48 modes below the top frequency):

| Mass matrix | Fitted `df/f` | Worst `df/f` below the top at lambda/36 |
|---|---|---|
| lumped (the program) | `-0.036 ... -0.039 (kh)^2` | -0.12 %, -0.14 % |
| consistent | `+0.047 ... +0.049 (kh)^2` | +0.14 %, +0.17 % |
| mean of both | `+0.004 ... +0.006 (kh)^2` | 0.04 %, 0.05 % (diagonal modes) |

At half the pitch every number is four times smaller. (The second rectangle at half pitch is limited by the cap
of 30,000 grid points: the mesh asked for lambda/72 comes out at lambda/49.) Changing the element is the subject
of another track; the row "mean of both" is given only to show that the blind spot is a property of the element
and not of the stop rule.

**Why the loop does not remove it.** L-shaped plane, top probe at 3 GHz on a resonance flank (slope
`d ln|Z| / d ln f = +17`; `python where.py lshape cur|i_uni 0,1,...,6`, output `$A/out/where_lshape.txt`):

| Pass | Program loop: triangles | change % | error at 3 GHz % | Uniform: triangles | change % | error at 3 GHz % |
|---|---|---|---|---|---|---|
| 0 | 614 | - | 2.82 | 614 | - | 2.82 |
| 1 | 776 | 0.73 | 2.86 | 1208 | 1.92 | 0.88 |
| 2 | 1008 | 0.46 | 3.08 | 2526 | 0.63 | 0.45 |
| 3 | 1316 | 0.47 | 2.80 | 5230 | 0.41 | 0.05 |
| 4 | 1719 | 0.48 | 2.31 | 10743 | 0.12 | 0.14 |

The error of |Z11| at 3 GHz on the start mesh is +2.4 %; divided by the slope 17 this is a frequency shift of
0.14 %, the dispersion of the table above. During the first three passes of the program's loop the errors at the
other probes fall quickly (1.2 GHz: 0.84 to 0.21 %; 2.1 GHz: 2.2 to 0.55 %) while the error at 3 GHz does not
move. The indicator marks faces near the singular points, which is right for the energy error and does nothing
for a phase error that accumulates over the whole plane. A change-based rule is a convergence test only for the
error components that the passes actually reduce.

**An a priori estimate exists and is cheap.** With `shift(f) = 0.037 (k(f) h)^2`, `h` the bulk size of the start
mesh, and the slope of the response, `est(f) = shift(f) * ||dZ/d ln f||_F / ||Z||_F`
(`python ana_disp.py <14 boards>`, output `$A/out/ana_disp_14.txt`, slope from the reference sweep;
`python ana_disp2.py <14 boards>`, output `$A/out/ana_disp2_14.txt`, slope from the sweep of the run itself,
which is what the program has at run time; both give the same numbers to the second digit, for example corner
3.56 against 3.63 % at the top probe):

* At the top probe of the ten boards whose top probe lies on a resonance flank (slope above 12), the measured
  error after two passes is 0.4 to 1.0 times the estimate on eight boards, 2.6 times on lshape and 3.1 times on
  lowz, whose error there is local (estimate 1.2 to 3.6 %, measured 0.7 to 5.1 %). On boards where the top probe
  is not on a flank the estimate is small and the error is local as well (neck2: estimate 0.10 %, measured
  3.3 %).
* As a bound for the error at the six probes: `max(change/growth, max estimate)` is exceeded by the measured
  error by at most a factor 2.0 over 14 boards and passes 1 to 6 (median 0.3 to 0.5, so it overestimates);
  `change/growth` alone is exceeded by up to 6.2 (pass 1), 3.1 (pass 2), 4.2 (pass 3).
* All passes 1 to 6 of the 14 boards together, run-time form (76 to 81 cases above twice the reference
  resolution; measured error over bound):

  | Error measure | `change/growth` alone: median, P90, max; share above 1; above 2 | `max(change/growth, estimate)`: median, P90, max; share above 1; above 2 |
  |---|---|---|
  | at the six probes | 0.80, 1.90, 6.24; 38 %; 8 % | 0.45, 1.00, 2.00; 11 %; 0 % |
  | away from extrema | 0.41, 1.14, 2.44; 14 %; 1 % | 0.41, 1.04, 2.44; 14 %; 1 % |
  | band maximum | 2.27, 6.25, 11.1; 81 %; 62 % | 1.04, 2.92, 9.05; 52 %; 27 % |

  The estimate alone is useless (P90 of the ratio 21 to 39): it only covers the phase part. Together with
  `change/growth` it turns the reading at the probes into something that is exceeded in one case of nine and
  never by more than a factor 2. The pointwise band maximum stays underestimated in half of the cases (necks,
  slots and via fields with errors of 30 to 116 % on sharp features at the start).
* The shift in the first table of this section is read from extrema of |Z12| on a sweep with steps of 3 %, by
  interpolation; it is good as a trend and not to the digit. The eigenvalue computation of the second table is
  the exact measurement of the same effect.

**A global step as the cure inside the loop** was tried in its plainest form: start pitch times 0.707 or 0.5
everywhere, then the program's loop (`exp_rail.py ... g_071,g_050`, `$A/out/ana_var_g_small.txt`). At equal
triangles this is **worse** on average over the ten small boards (geometric mean of the error ratio to the
program's loop at 2, 4, 8 times the start triangles: p90 1.40, 1.86, 0.95; away 1.42, 1.58, 0.95; low 2.1, 2.0,
1.04) and better only on the boards whose remaining error is the phase error (twolayer away 0.52, 0.69, 0.52;
gpair 0.66, 0.90, 0.75; lshape 0.68, 0.94, 0.90) while necks, slots and via fields lose a factor 1.4 to 3.3.
So a global step must be *chosen*, board by board; as a fixed policy it is a loss. A selection rule that
fits these data after the fact (`python sel_rule.py <16 boards>`, output `$A/out/sel_rule.txt`): take the global
step when the estimate at the probes after the first pass is larger than `change/growth` of that pass, that is
when the phase error is larger than what the passes are removing. Of 16 boards it selects twolayer, cavity,
cavlow and cav3 (estimate 3.3, 1.9, 7.0, 2.1 % against `change/growth` 0.8, 0.8, 0.9, 1.9 %). On these the
global step is better or equal away from resonances at two and four times the triangles (ratio to the program's
loop 0.52 and 0.69; 0.67 and 0.51; 0.72 and 0.47; 0.99 and 0.82), and none of the boards on which the global
step is worse is selected (their ratio estimate over `change/growth` is 0.00 to 0.45). Three boards that would
also have gained are not selected (gpair with a ratio of 0.93, vias200 0.73, row3 0.15). This rule was formed
after seeing the results and was **not tested as a policy** together with the stop rule; it is a hypothesis for
the next step, not a finding.

### 4.3 Choice of the representative frequencies (task 3b)

Two different uses must be kept apart: the frequencies that *steer* the refinement (whose fields feed the
indicator) and the frequencies at which the change is *read*.

**Steering.** Error of a variant over the error of the program's six fractions at equal triangles (2, 4, 8 times
the start; geometric mean over boards; below 1 = variant better). Ten small boards:
`python ana_var.py <10 boards> p_top,p_toplow,p_three,p_log12,p_low,p_peaks,p_peaks12 8 detail`, output
`$A/out/ana_var_probes_small.txt`; four mid-size boards: `$A/out/ana_var_mid.txt`.

| Steering probes | p90: 2x, 4x, 8x | band max | away | low | mid-size boards: p90, band max (2x, 4x) |
|---|---|---|---|---|---|
| top only | 1.08, 1.20, 0.99 | 1.18, 1.33, 1.30 | 1.07, 1.20, 1.06 | 1.09, 1.21, 1.08 | 1.09, 1.22; 1.41, 1.44 |
| top and 1 % | 1.02, 1.17, 1.00 | 1.14, 1.19, 1.16 | 1.06, 1.08, 1.01 | 1.03, 1.10, 1.01 | not run |
| top, 20 %, 1 % | 1.04, 1.08, 1.02 | 1.10, 1.12, 1.08 | 1.03, 1.08, 1.02 | 1.02, 1.03, 0.99 | 1.07, 1.14; 1.50, 1.41 (3 boards) |
| twelve, logarithmic | 0.97, 1.04, 0.96 | 0.96, 0.87, 0.97 | 0.98, 0.98, 0.97 | 0.97, 0.96, 0.98 | not run |
| 1 % only | 0.98, 1.14, 1.00 | 0.88, 0.89, 0.98 | 0.95, 1.06, 1.04 | 0.93, 1.02, 1.07 | not run |
| six peaks and valleys of a sweep on the start mesh | 0.98, 1.06, 0.97 | 1.00, 0.94, 0.95 | 1.01, 0.98, 1.01 | 1.00, 1.01, 1.02 | 1.11, 1.10; 1.23, 0.97 |
| twelve peaks and valleys | 0.98, 1.06, 0.95 | 1.00, 0.92, 0.92 | 1.01, 0.99, 0.98 | 1.00, 1.03, 1.00 | not run |

Null result: no probe set is better than the six fixed fractions by more than about 10 % in any measure at any
size; fewer probes are worse by 10 to 50 % in the band maximum. The reason is visible in the indicator: the
marked faces are set by the geometry (lands, corners, necks), which is the same at every frequency. Peaks taken
from a coarse sweep cost an extra reduced model on the start mesh (first pass 0.23 s instead of 0.13 s on the
cavity, 0.11 s instead of 0.03 s on a small board) and buy nothing for steering.

**Reading.** Replay in section 4.1: reading the change at six peaks or valleys of the start sweep, or at every
band point, makes the rule stricter (2 %: 8 and 7 settled instead of 9; 0.5 %: 8 and 5 instead of 10) and removes
one of the two wrong "settled" verdicts at 2 % (lshape), none at 0.5 %. The ratio of the band maximum error to
the change falls from a median 6.5 (six probes) to 2.0 (whole band), with a P90 of 6.1, so even the change of
the whole band is not a bound of the band error.

**Cost** (`python cost.py cavity,slots4,vias200,corner,neck2 cur,p_top,p_three,p_log12,p_peaks,i_uni`, output
`$A/out/cost.txt`, single
thread, CPU seconds): mesh plus probe solves of all passes up to 11,000 triangles on a small board: 0.86 s with
one probe, 1.52 s with six, 2.06 s with twelve; cavity up to 26,000 triangles: 1.79 s with one, 3.24 s with six.
The six factorisations are therefore about half of the loop. A reduced model and sweep per pass (needed for the
band reading) costs 1.0 to 2.5 times the mesh and six probes of that pass, that is it doubles to triples the
loop. These are small boards; the ratio on large boards was not measured.

### 4.4 Indicator (task 3c)

Variants (`$A/variants.py`; all use the program's marking and loop):

* `i_uni`: no indicator, every face split; `u_scale`: the start pitch reduced everywhere, no seeds.
* `i_local`: the program's self terms plus, for every port pair, the face-wise product
  `2 e_i(K) e_j(K) / |Zij|`, with `e_i(K)` the square root of port i's indicator on face K (residual of port j
  times dual weight of port i, both fields being there already); `i_trans`: the pair terms only.
* `i_bet`: pair terms with the weights of Becker, Estecahandy and Trujillo,
  `(e_i(K)^2 sqrt(E_j/E_i) + e_j(K)^2 sqrt(E_i/E_j)) / |Zij|`.
* `i_vol`: edge jumps plus the element residual (displacement current `j w c' v_h`), which the program leaves
  out; `i_zz`: gradient-recovery indicator.

**The dual claim.** `python dual.py`, output `$A/out/dual.txt`: the system matrix is symmetric and not Hermitian
(`|A - A^T| = 0`, `|A - A^H|/|A| = 2`), so the adjoint problem of "voltage at port i" is port i's own problem.
On nested meshes with a consistent mass, `Zij(fine) - Zij(coarse) = a(e_i, e_j)` (unconjugated form, e = error
of a port field) holds to 1e-13 ... 6e-6 at 0, 0.1, 1, 2.3 and 4 GHz for Z11, Z12, Z22; with the conjugated
product the identity fails by a factor 2. With the program's **lumped** mass the two meshes have different
forms and the identity holds only to 3e-5 ... 0.21 (Z12: 1e-3 at 0.1 GHz, 0.10 at 1 GHz, 0.21 at 4 GHz). So
the claim is correct for the equation, and for the program's element it is an approximation that degrades with
frequency.

**As an error estimate the indicator sums are useless.** `python ana_est.py <10 boards>`, output
`$A/out/ana_est_small.txt`: the sum of the program's indicator over the faces divided by the true error of
|Zii| has a median of 14.7, P10 0.73, P90 84.8 (1635 values; P90/P10 = 116); the face-wise product sum over the
true error of Zij has a median of 14.4, P10 0.66, P90 66 (4900 values; P90/P10 = 99). No constant turns this
into an estimate. This agrees with the deal.II remark quoted in section 2b.

**For steering, at equal triangles** (ratio to the program's indicator, geometric mean; ten small boards,
`$A/out/ana_var_ind_small.txt`; four mid-size boards, `$A/out/ana_var_mid.txt`):

| Indicator | p90: 2x, 4x, 8x | band max | away | low | transfer P90 | mid-size: p90, band max, away at 4x |
|---|---|---|---|---|---|---|
| `i_local` | 0.95, 1.04, 1.00 | 0.96, 0.90, 0.94 | 0.99, 0.98, 1.01 | 0.95, 1.03, 1.03 | 0.92, 0.95, 1.05 | 1.10, 0.81, 1.17 |
| `i_bet` | 0.99, 1.07, 1.02 | 0.99, 1.04, 0.99 | 0.99, 1.04, 0.99 | 0.98, 1.05, 1.01 | 0.96, 1.04, 1.07 | 1.04, 0.94, 1.09 |
| `i_trans` | 0.95, 1.17, 0.88 | 0.93, 0.85, 0.93 | 1.03, 1.11, 0.96 | 0.95, 1.15, 0.95 | 0.93, 1.04, 1.06 | not run |
| `i_vol` | 0.98, 1.11, 0.96 | 1.02, 1.01, 0.99 | 0.99, 0.99, 1.00 | 1.00, 1.08, 1.00 | 0.98, 1.05, 0.99 | not run |
| `i_zz` | 0.94, 1.03, 0.96 | 1.00, 1.00, 1.01 | 0.99, 0.99, 1.00 | 0.95, 1.00, 0.99 | 0.96, 0.95, 0.95 | not run |
| `i_uni` | 1.47, 3.23, 2.29 | 1.49, 2.46, 3.27 | 1.57, 3.01, 2.89 | 1.95, 4.01, 3.29 | 1.75, 3.10, 3.27 | see below |
| `u_scale` | 1.58, 3.43, 3.51 | 1.67, 2.55, 3.81 | 1.74, 3.03, 3.19 | 2.34, 5.19, 5.03 | 2.01, 3.45, 3.59 | see below |

* Goal-oriented, volume and recovery variants: **null result**. All ratios are within about 10 % of 1, also
  for the transfer impedances that the product form targets (0.92 to 1.07). The fields of the ports overlap at
  the same singular places, so products and squares mark nearly the same faces.
* Uniform refinement against the indicator is **board dependent**, by board at 4 times the start triangles
  (p90 / band max / away; above 1 = indicator better):
  slotend 3.4 / 4.0 / 3.7, neck2 5.9 / 5.1 / 5.2, field2 10.7 / 12.3 / 9.0, staple 3.6 / 5.2 / 5.7, lowz 3.6 /
  4.7 / 5.2, slots4 4.9 / 5.9 / 5.4, corner 5.4 / 0.8 / 6.3, lshape 5.6 / 4.0 / 0.8, row3 0.9 / 1.1 / 4.0;
  **uniform better** on the plain ones: twolayer 0.79 / 0.63 / 0.81, gpair 2.1 / 0.61 / 0.74, cavity 0.92 /
  0.70 / 0.97, cavlow 0.86 / 0.77 / 0.97, and on vias200 0.24 / 0.38 / 0.50 (against its pitch/8 reference).
* vias200 needs a remark. There the program's loop makes the result *worse* for four passes before it
  improves. Against a reference at pitch/8 (179,559 triangles, resolution 0.05 to 0.06 % in these measures;
  `$A/out/ana_stop2_vias200_ref8.txt`, `$A/out/ana_var_vias200_ref8.txt`): self-|Z| P90 0.17 % on the start
  mesh, then 0.31, 0.38, 0.43, 0.45 % after passes 1 to 4, then 0.31, 0.22, 0.13, 0.09 %; low-frequency error
  0.33, 0.33, 0.38, 0.38, 0.42, then 0.30, 0.22, 0.12 %. The changes read meanwhile are 0.62, 0.42, 0.18,
  0.13 %, so the rule reports convergence while the error grows. Uniform refinement improves monotonically
  (ratio to the program's loop at 2, 4, 8 times the triangles: p90 0.25, 0.24, 0.64; band maximum 0.35, 0.38,
  0.29). All these errors are below 0.5 %, so the practical weight is small, but the direction is wrong. The
  cause was not investigated; a candidate is the contact rule on the strongly graded meshes that the passes
  produce inside a via field (section 7).

### 4.5 Marking share, minimum share, budget and pass limit (task 3d)

**Error at equal triangles** (ratio to the program's marking, share 0.5 and at least 20 % of the faces; ten
small boards; `python ana_var.py <10 boards> m_... 8 detail`, output `$A/out/ana_var_mark_small.txt`):

| Marking | p90: 2x, 4x, 8x | band max | away | low | passes to reach 4x |
|---|---|---|---|---|---|
| share 0.3 (min 20 %) | 1.00, 1.05, 0.97 | 1.00, 0.99, 0.99 | 1.00, 0.99, 1.00 | 1.00, 1.01, 1.00 | 6 |
| share 0.7 (min 20 %) | 0.97, 1.07, 0.87 | 1.02, 1.05, 1.02 | 1.00, 1.02, 0.96 | 0.99, 1.04, 0.93 | 6 |
| share 0.9 (min 20 %) | 1.12, 1.33, 1.03 | 1.13, 1.42, 1.40 | 1.07, 1.33, 1.09 | 1.14, 1.48, 1.16 | 4 |
| share 0.5, no minimum | 0.61, 0.95, 0.99 | 0.73, 0.84, 0.96 | 0.58, 0.94, 0.99 | 0.59, 0.91, 1.02 | 10 |
| share 0.5, min 5 % | 0.79, 0.96, 0.97 | 0.76, 0.83, 0.95 | 0.63, 0.87, 1.01 | 0.64, 0.85, 1.01 | 9 |
| share 0.5, min 10 % | 0.71, 1.00, 0.97 | 0.76, 0.84, 0.93 | 0.64, 0.93, 0.99 | 0.65, 0.88, 1.00 | 8 |
| share 0.5, min 40 % | 1.30, 1.70, 1.12 | 1.33, 1.69, 1.57 | 1.36, 1.97, 1.24 | 1.46, 2.18, 1.34 | 4 |
| share 0.3, no minimum | 0.70, 1.26, 0.99 | 0.68, 0.83, 1.01 | 0.59, 0.90, 0.94 | 0.63, 1.04, 1.08 | 18 |

The program's share (0.3 to 0.7) does not matter, because the minimum of 20 % decides on these boards: with
share 0.3 the sequence of meshes is the same as with 0.5. A smaller minimum gives 25 to 40 % less error at twice
the start triangles, nothing at eight times, and needs 8 to 10 passes instead of 6 to reach four times. A larger
minimum or share is worse at equal triangles. The mid-size boards agree (p90 at 2, 4, 8 times, three to four
boards, `$A/out/ana_var_mid.txt`): no minimum 0.81, 0.86, 1.00; minimum 40 % 1.29, 1.18; share 0.9 1.26, 1.25,
0.79.

**With the stop rule and the limits** (replay of the program's rule on each variant's own sequence,
`python ana_pol.py <10 boards> cur,m_... program,extrapolated`, output `$A/out/ana_pol_small.txt`; "work" =
sum of cells^1.5 over the meshes of the loop, relative to the start mesh):

| Marking, tolerance, limit | settled / limit | cells end / start: median (max) | work | p90 at the end: median (max) | away: median (max) | low: median (max) | settled over tolerance: p90 / away / low |
|---|---|---|---|---|---|---|---|
| program, 2 %, 4 | 5 / 5 | 2.1 (2.8) | 8.9 | 0.45 (4.2) | 2.0 (8.3) | 0.96 (3.4) | 0 / 2 / 0 |
| program, 2 %, 6 | 8 / 2 | 2.3 (4.8) | 11.0 | 0.48 (2.0) | 1.4 (3.9) | 0.72 (2.0) | 0 / 3 / 0 |
| program, 2 %, 8 | 10 / 0 | 2.3 (7.4) | 11.0 | 0.43 (1.5) | 1.4 (3.3) | 0.45 (2.0) | 0 / 4 / 0 |
| no minimum, 2 %, 4 | 6 / 4 | 1.2 (1.4) | 4.9 | 1.3 (8.8) | 3.5 (21.8) | 1.3 (9.0) | 1 / 3 / 1 |
| no minimum, 2 %, 8 | 8 / 2 | 1.3 (3.3) | 5.0 | 0.59 (2.7) | 2.4 (5.4) | 1.1 (2.8) | 2 / 4 / 3 |
| min 10 %, 2 %, 8 | 9 / 1 | 1.6 (5.1) | 7.5 | 0.51 (2.3) | 1.3 (5.2) | 0.56 (2.4) | 1 / 4 / 2 |
| min 40 %, 2 %, 4 | 6 / 4 | 3.6 (5.7) | 13.1 | 0.67 (3.1) | 2.1 (6.5) | 0.95 (3.2) | 0 / 2 / 0 |
| min 40 %, 2 %, 8 | 10 / 0 | 3.6 (19.9) | 13.1 | 0.43 (1.0) | 1.3 (2.7) | 0.36 (1.7) | 0 / 2 / 0 |
| share 0.9, 2 %, 6 | 8 / 2 | 3.3 (11.0) | 15.7 | 0.44 (1.1) | 1.3 (2.7) | 0.43 (1.7) | 0 / 2 / 0 |
| every face, 2 %, 4 | 8 / 2 | 6.4 (19.6) | 25.8 | 0.64 (2.9) | 1.9 (6.1) | 0.93 (3.0) | 0 / 4 / 1 |
| program, 0.5 %, 8 | 7 / 3 | 4.7 (8.5) | 29.3 | 0.24 (1.2) | 0.42 (2.8) | 0.15 (0.62) | 0 / 2 / 0 |
| share 0.7, 0.5 %, 8 | 7 / 3 | 7.4 (12.5) | 47.8 | 0.18 (0.68) | 0.43 (1.7) | 0.14 (0.62) | 0 / 2 / 0 |
| min 40 %, 0.5 %, 8 | 6 / 0 (4 reached the 16x cap of the experiment) | 10.8 (20.9) | 81.2 | 0.19 (0.45) | 0.43 (2.0) | 0.16 (1.6) | 0 / 2 / 1 |
| no minimum, 0.5 %, 8 | 6 / 4 | 1.8 (3.3) | 12.7 | 0.40 (2.7) | 1.1 (5.3) | 0.41 (1.9) | 2 / 5 / 2 |

* A smaller minimum share makes each pass add fewer triangles, so each change is smaller, and the program's rule
  (whose second branch does not look at the growth) settles earlier **with larger errors**: without a minimum the
  worst self-|Z| P90 at the stop is 8.8 % instead of 4.2 %, and wrong "settled" verdicts appear in the P90 and
  low-frequency measures. The better error per triangle of the previous table is lost at the stop. A smaller
  minimum would need the extrapolated rule and a higher pass limit at the same time. That combination was
  replayed (`extrapolated` rows of the same output) and is mixed: minimum 10 % with the extrapolated rule at
  2 % and 8 passes against the program's marking with the same rule: median error away from resonances 0.79
  against 1.14 %, worst p90 1.64 against 1.16 %, worst away 3.5 against 3.1 %, three against two runs at the
  limit, work 14.4 against 13.2. Without a minimum it is worse (worst p90 2.65 %, away 5.3 %, five runs at the
  limit). No gain that would justify two coupled changes.
* A larger share or minimum buys lower worst-case errors only through more triangles and work.
* The **pass limit** is what decides "adaptive" mode: at 2 % with 4 passes half of the ten runs end at the
  limit, with 6 passes two, with 8 passes none; the median size at the end hardly changes (2.1 to 2.3 times the
  start), only the hard boards grow (worst 2.8 to 7.4 times), and the worst errors fall (p90 4.2 to 1.5 %, away
  8.3 to 3.3 %, low 3.4 to 2.0 %).
* The triangle budget `max(4 cells0, cells0 + 20000)` was never reached by a small board in any replay (for a
  start of 600 triangles it is 34 times the start). It ended runs only on the mid-size boards (section 4.1: one
  of 14 runs at 0.5 % with the program's rule, three with the stricter rules), where it is 5.8 to 6.7 times the
  start.

**Whole program, 18 boards, replay of the power loop's rule** (`python ana_a3.py`, output `$A/out/ana_a3.txt`;
the result at the stopping pass p is the whole program with exactly p passes of both loops; reference pitch/8 of
the same model). Check of the replay: for (2 %, 4) it gives a worst p90 of 4.18 % and 11 runs at the limit; the
shipped mode gives 4.19 % and 11.

| Rule, tolerance, limit | settled / limit | triangles (power + GND) end / start: median (max) | p90: median (max) | away | low | transfer P90 | band max | settled over tolerance: p90 / away / low / transfer |
|---|---|---|---|---|---|---|---|---|
| program, 2 %, 4 (shipped "adaptive") | 7 / 11 | 2.5 (3.1) | 0.81 (4.2) | 1.5 (8.4) | 1.2 (5.8) | 0.94 (5.2) | 10.2 (40) | 0 / 1 / 0 / 0 |
| program, 2 %, 6 | 15 / 3 | 3.2 (5.3) | 0.47 (1.9) | 1.4 (3.3) | 1.0 (2.0) | 0.51 (2.2) | 6.1 (18) | 0 / 3 / 0 / 0 |
| program, 2 %, 8 | 18 / 0 | 3.2 (9.1) | 0.47 (1.7) | 1.4 (3.3) | 1.0 (2.0) | 0.51 (1.8) | 6.1 (15) | 0 / 3 / 0 / 0 |
| one, 2 %, 8 | 18 / 0 | 2.2 (6.9) | 0.83 (3.2) | 1.6 (10.0) | 1.2 (13.3) | 0.88 (6.2) | 10.3 (58) | 2 / 8 / 6 / 4 |
| extrapolated, 2 %, 8 | 16 / 2 | 4.5 (9.1) | 0.43 (2.5) | 0.84 (2.7) | 0.79 (2.7) | 0.41 (1.3) | 4.2 (9.0) | 0 / 2 / 0 / 0 |
| two_extrapolated, 2 %, 8 | 14 / 4 | 6.3 (9.1) | 0.24 (2.5) | 0.46 (2.8) | 0.44 (2.7) | 0.27 (1.1) | 2.6 (8.8) | 0 / 1 / 0 / 0 |
| program, 1 %, 8 | 16 / 2 | 4.6 (9.1) | 0.43 (2.2) | 0.81 (2.6) | 0.67 (2.4) | 0.41 (1.3) | 3.1 (9.0) | 0 / 4 / 1 / 3 |
| program, 0.5 %, 8 (shipped "fine" with GND at p passes) | 15 / 3 | 6.4 (10.2) | 0.20 (2.5) | 0.33 (2.8) | 0.30 (2.7) | 0.21 (1.1) | 2.2 (8.8) | 1 / 4 / 1 / 1 |
| extrapolated, 0.5 %, 8 | 5 / 13 | 8.9 (11.3) | 0.22 (2.5) | 0.32 (2.8) | 0.29 (2.7) | 0.21 (1.1) | 1.9 (8.8) | 0 / 2 / 1 / 1 |

(The maxima 2.5 to 2.8 % in the lower rows are the board straddle, whose reference resolution is 1.9 %.)

* **Pass limit 8 instead of 4 at 2 %**: all 18 runs settle (7 before); worst p90 4.2 to 1.7 %, worst error away
  from resonances 8.4 to 3.3 %, worst low-frequency error 5.8 to 2.0 %, worst transfer P90 5.2 to 1.8 %; median
  p90 0.81 to 0.47 %. Price: median 3.2 instead of 2.5 times the start triangles; the eleven boards that ended at
  the limit go on (worst 9.1 times). For comparison the shipped "fine" mode costs 6.4 times (median).
* The rule `one` (change below the tolerance once, the commercial default with one converged pass) settles
  everything and is wrong most often: 8 of 18 settled runs above 2 % away from resonances, 6 at low frequency
  (worst 13 %).
* `extrapolated` at 2 % is the same accuracy and size as `program` at 1 % (p90 0.43, away 0.84 against 0.81,
  4.5 against 4.6 times the triangles) but its verdict is wrong less often against its own tolerance (settled
  runs above it: away 2 against 4, low 0 against 1, transfer 0 against 3). It is a better calibrated label, not
  a better method.
* At 0.5 % the stricter rules settle almost nothing within 8 passes (5 and 3 of 18).

**The shipped program itself with another pass limit** (`python exp_limit.py`, output `$A/out/exp_limit.txt`):
`api.analyze` with `MODES["adaptive"] = (0.02, N)` set in memory and nothing else changed, so the GND loop
stops by its own rule and the budget is on. Check: N = 4 reproduces the stored shipped run to 1e-9 on all 18
boards (asserted in the script).

| Pass limit | settled / limit | triangles end / start: median (max) | CPU s: median (sum of 18) | p90: median (max) | away | low | transfer P90 | band max | settled over tolerance: p90 / away / low / transfer |
|---|---|---|---|---|---|---|---|---|---|
| 4 (shipped) | 7 / 11 | 1.82 (2.21) | 0.36 (6.7) | 0.84 (4.19) | 1.63 (8.43) | 1.35 (5.80) | 0.97 (5.23) | 10.4 (40.1) | 0 / 1 / 0 / 0 |
| 6 | 15 / 3 | 2.16 (3.19) | 0.48 (8.3) | 0.58 (2.01) | 1.43 (3.33) | 1.00 (2.16) | 0.56 (2.26) | 6.7 (17.9) | 0 / 3 / 2 / 0 |
| 8 | 18 / 0 | 2.16 (4.15) | 0.49 (9.0) | 0.56 (1.72) | 1.43 (3.31) | 1.00 (2.16) | 0.56 (2.00) | 6.7 (14.6) | 0 / 3 / 2 / 0 |
| 12 | 18 / 0 | identical to 8 | 0.47 (9.1) | | | | | | |

* The seven boards that settled within four passes are unchanged to the last digit. Of the eleven that ended
  at the limit, ten improve in every one of the four measures (self-|Z| P90: field03 2.42 to 1.48 %, field2 1.82
  to 1.16, lowz 0.47 to 0.39, neck2 0.87 to 0.51, neck2free 0.85 to 0.59, neckfree 1.26 to 0.78, neckvia 1.17 to
  0.58, slotend 0.69 to 0.29, staple 4.19 to 1.41, thin 1.50 to 0.17); straddle moves from 1.17 to 1.72 %, inside
  its reference resolution of 1.9 %, so it cannot be judged.
* Passes actually used with limit 8: 1 to 3 on the seven easy boards, 5 on eight boards, 7 on staple and thin,
  8 on slotend. A limit of 12 changes nothing: every board settles by pass 8.
* Cost: total triangles (power + GND) median 2.16 instead of 1.82 times the start, worst 4.15 instead of 2.21;
  CPU time of the whole analysis 9.0 s instead of 6.7 s summed over the 18 boards (single thread, machine shared
  with other jobs, so timings are rough). The shipped "fine" mode on the same boards: worst p90 2.5 % (straddle)
  and otherwise at most 1.16 %, median 0.38 %.
* "Settled" still does not mean "inside 2 %": three settled runs are above 2 % away from resonances (field03
  3.3 %, field2 3.0 %, lshape 2.6 %; staple shows 2.2 %, inside twice its reference resolution) and two at low
  frequency (neckfree 2.16 %, neckvia 2.01 %).
* Mid-size boards (`python exp_limit2.py <board>`, output `$A/out/exp_limit2.txt`; whole program, no deep
  reference): slots4, cavity, cavlow, cav3 and big8 (3,482 to 8,036 start triangles of the power sheet) settle
  in the 2 % mode after 3, 1, 1, 1 and 1 passes. A limit of 8 gives the identical result and the same triangles
  there (CPU ratio 0.95 to 1.05, which is timing noise). The limit only matters for boards that do not settle
  in four passes, and in this set those are all small boards with narrow features.
* Not covered: a large board that does not settle in four passes. There each further pass adds 25 to 42 %
  triangles until the triangle budget (four times the start for boards above 6,667 start triangles) ends the
  run, so the extra cost is bounded by the budget; it was not measured.

### 4.6 The GND loop

The GND loop uses the same `settled` and the same tolerance as the power loop, but it reads another quantity:
the largest relative change of the energies of the return-current fields at the top frequency
(`ground.py:127`). An energy converges faster than a port quantity (for a Galerkin solution its error is the
square of the energy-norm error of the field), and on these boards the return plane is plainer than the power
shape. The first change the GND loop reads is 0.004 to 1.5 % (median 0.11 %), the first change of the power
loop on the same board 0.23 to 59 % (median 3.3 %); the ratio has a median of 35 (`$A/out/gnd_first_change.txt`).
So at equal tolerance the GND loop stops after one pass on 13 of 18 boards in "fine" mode (two passes on corner,
field2, lowz and straddle, four on gpair) while the power loop runs 2 to 8 passes.

What that costs (`python ana_gnd.py`, output `$A/out/ana_gnd.txt`; whole program, 18 boards, reference pitch/8
of the same model; median (max) over boards, percent):

| Mode | GND mesh | p90 | away | low | transfer P90 |
|---|---|---|---|---|---|
| fine | shipped (1 to 4 passes by its own rule) | 0.38 (2.52) | 0.50 (2.84) | 0.44 (2.73) | 0.26 (1.12) |
| fine | as many passes as the power loop used | 0.20 (2.52) | 0.33 (2.77) | 0.30 (2.73) | 0.21 (1.12) |
| fine | 6 passes | 0.20 (2.53) | 0.31 (2.78) | 0.26 (2.74) | 0.20 (1.09) |
| adaptive | shipped | 0.84 (4.19) | 1.63 (8.43) | 1.35 (5.80) | 0.97 (5.23) |
| adaptive | as many passes as the power loop used | 0.81 (4.18) | 1.50 (8.43) | 1.22 (5.84) | 0.94 (5.24) |
| adaptive | 6 passes | 0.84 (4.08) | 1.52 (8.41) | 1.12 (5.78) | 0.61 (5.17) |

GND loop alone, power loop at 6 passes (median over 18 boards): p90 0.45, 0.41, 0.37, 0.30, 0.26 % and
low-frequency error 0.87, 0.79, 0.57, 0.39, 0.30 % for 0, 1, 2, 4, 8 GND passes.

* In "fine" mode the GND mesh, not the power mesh, carries about half of the remaining median error. With as
  many GND passes as power passes the self-|Z| P90 is lower on 12 boards, higher on 5 (corner 0.11 to 0.18 %,
  field03, field2, gpair, neckfree) and equal on one; the maxima do not move (they belong to straddle, whose
  reference resolution is 1.9 %).
* Size of the effect against the noise: the gain is 0.18 % in the median; two runs of the same board with a
  shifted start grid differ by 0.17 to 0.33 % in the same measure (section 4.7). It is a real shift of the
  median over 18 boards and not resolvable on a single board.
* Cost on these small boards: total triangles 1.8 times (median; worst 2.2), GND triangles 5 times (worst 8.4),
  CPU time of the whole analysis 1.24 times (worst 1.46). In "adaptive" mode: triangles 1.36 times, CPU 1.08
  times, and no gain in p90 (0.84 to 0.81 %); only the transfer error gains with a deep GND mesh (0.97 to
  0.61 % with 6 passes).
* Not measured: large boards, where GND is usually the largest sheet and its cost decides the run time.

### 4.7 Reproducibility: how much of a change is placement noise

Every pass triangulates from scratch, so two consecutive meshes differ in resolution *and* in where the
triangles lie. The second part was measured alone.

**Same resolution, start grid shifted by fractions of the pitch** (seven grid phases, no refinement;
`python exp_noise.py <board> 1,0.5`, output `$A/out/noise.txt`). Frobenius difference of the port impedance
matrix between a shifted mesh and the program's own, percent:

| Board | start pitch: P90 over the band, max, max at the six probes | half pitch: P90, max, at probes |
|---|---|---|
| corner | 2.6, 4.2, 4.2 | 0.91, 1.5, 1.5 |
| slotend | 2.0, 18.6, 12.6 | 0.47, 4.6, 3.5 |
| twolayer | 0.05, 0.54, 0.38 | 0.05, 0.39, 0.09 |
| cavity | 0.08, 0.38, 0.38 | 0.04, 0.16, 0.16 |

On corner the whole scatter sits in one of the three ports (median spread of its |Zii| over the band 1.7 %, the
other two 0.03 and 0.06 %). A change read between two passes cannot mean less than this scatter at the
resolution of those passes; for boards with narrow features it is of the size of the 2 % tolerance on the start
mesh, and it falls by a factor 3 to 4 when the pitch is halved (corner, slotend).

**Complete runs of the program's loop from five grid phases** (`python exp_noise2.py <11 boards>`,
`python ana_noise2.py <11 boards>`, output `$A/out/ana_noise2.txt`; rail level; the rule of the program replayed
on each run). "pair" = largest difference between two of the five final results at the six probes:

| Board | 2 %, 4 passes: stop pass of the five runs | pair % | \|Zii\| P90 spread % | 0.5 %, 8 passes: stop pass | triangles at the stop | pair % | \|Zii\| P90 spread % | away error of the best .. worst run % |
|---|---|---|---|---|---|---|---|---|
| corner | 2 3 3 3 3 | 0.79 | 0.52 | 6 8 6 6 6 | 2726 - 4824 | 0.71 | 0.33 | 0.13 .. 0.39 |
| lshape | 2 2 2 2 2 | 0.18 | 0.20 | 3 4 4 3 7 | 1263 - 4145 | 1.87 | 0.32 | 1.02 .. 2.92 |
| twolayer | 1 2 1 1 1 | 0.44 | 0.14 | 2 3 2 1 1 | 757 - 1325 | 0.31 | 0.17 | 0.44 .. 0.66 |
| row3 | 3 3 4 3 3 | 1.68 | 0.22 | 6 5 5 5 4 | 1584 - 2633 | 0.53 | 0.18 | 0.35 .. 0.75 |
| gpair | 2 2 2 2 2 | 0.28 | 0.20 | 3 3 3 2 3 | 982 - 1308 | 0.23 | 0.17 | 0.33 .. 0.50 |
| neck2 | limit (all five) | 0.72 | 0.30 | 8 8 7 7 8 | 4109 - 5351 | 0.30 | 0.25 | 0.22 .. 0.39 |
| field2 | limit | 0.42 | 0.41 | 7 8 7 8 7 | 2464 - 3012 | 0.30 | 0.29 | 1.54 .. 1.69 |
| cavity | 1 1 1 1 1 | 0.43 | 0.26 | 2 2 2 2 2 | 5486 - 5797 | 0.33 | 0.17 | 0.19 .. 0.41 |
| slotend | limit | 4.49 | 0.76 | limit (all five) | 4164 - 5060 | 0.61 | 0.27 | 0.23 .. 0.53 |
| staple | limit | 1.57 | 1.00 | limit | 4439 - 5022 | 0.56 | 0.24 | 2.10 .. 2.58 |
| lowz | limit (3), 4 (2) | 0.46 | 0.57 | limit | 4720 - 5229 | 0.44 | 0.31 | 0.07 .. 0.10 |

* A run that reports "settled at 0.5 %" is reproducible at the probe frequencies to a median of 0.32 % and a
  worst case of 1.9 % (lshape) over the eight boards where all five runs settled; over all eleven boards the
  pair difference is a median 0.9 times and at most 3.7 times the tolerance. In the measure of the documentation
  (|Zii| P90 over the band) the five runs spread by 0.17 to 0.33 %, that is one third to two thirds of the
  tolerance. At 2 % the settled runs differ by 0.18 to 1.7 % at the probes (at most 0.84 of the tolerance).
* The stopping pass is not reproducible either: lshape stops at pass 3, 4, 4, 3 or 7 (1263 to 4145 triangles),
  corner at 6 or 8, row3 at 4 to 6, and the error of the result against the reference differs by up to a factor
  3 between the five runs (lshape away from resonances 1.0 to 2.9 %).
* Consequences for the rule: (i) one small change is weak evidence, two in a row (the program's rule) is the
  minimum; (ii) a tolerance below about 0.5 % asks for less than the placement scatter of this mesh generator
  and cannot be met reliably by any change-based rule; (iii) comparisons of variants on single boards below
  about 0.3 % are noise, which is why this report gives medians over boards.

### 4.8 Two larger boards

cav3 (60 x 45 mm cavity, three ports, to 5 GHz, 8036 start triangles) and big8 (100 x 80 mm, eight ports,
twelve capacitors, to 3 GHz, 7734 start triangles). References: pitch/4 plus four passes (314,896 and 286,048
triangles, same model; resolution: band 0.46 and 0.37 %, away 0.34 and 0.15 %, p90 0.06 and 0.04 %), and for
cav3 the mesh-independent series (`$A/out/ana_stop2_big.txt`, `$A/out/ana_var_big.txt`, `$A/out/ana_cav3.txt`).
The loops ran five passes only (time limit of the track).

| Board | Pass | Triangles | Change % | band % | away % | p90 % | cav3 only: max transfer error against the series % |
|---|---|---|---|---|---|---|---|
| cav3 | 0 | 8036 | - | 4.35 | 4.35 | 0.26 | 8.72 |
| | 1 | 10678 | 0.63 | 3.91 | 3.91 | 0.22 | 8.16 |
| | 2 | 14572 | 1.44 | 2.82 | 2.53 | 0.21 | 6.06 |
| | 3 | 20451 | 0.89 | 2.16 | 1.69 | 0.13 | 4.28 |
| | 4 | 27588 | 0.39 | 1.73 | 1.73 | 0.12 | 3.94 |
| | 5 | 37279 | 0.91 | 0.88 | 0.88 | 0.24 | 2.29 |
| big8 | 0 | 7734 | - | 3.06 | 1.61 | 0.15 | |
| | 1 | 9606 | 0.40 | 2.61 | 1.28 | 0.13 | |
| | 2 | 13411 | 0.31 | 2.15 | 1.03 | 0.11 | |
| | 3 | 18480 | 0.48 | 1.83 | 0.58 | 0.10 | |
| | 4 | 26171 | 0.16 | 1.13 | 0.54 | 0.06 | |
| | 5 | 35360 | 0.18 | 0.61 | 0.40 | 0.07 | |

* Both boards settle at pass 1 under the 2 % rule (change 0.63 and 0.40 %): cav3 with 3.9 % error away from
  resonance extrema (8.2 % at the worst point against the series; the top frequency of this board, 5 GHz,
  coincides with the (4,0) and (0,3) cavity resonances), big8 with 1.3 %. Under the 0.5 % rule big8 settles at pass 2 with
  1.0 % away from resonances; cav3 ends at the triangle budget (four times the start) with 1.7 %. The P90 of
  |Zii| is below 0.3 % throughout: on boards of this size the start mesh is already fine for most of the band,
  and what remains is the phase error at the top of the band.
* Error over change on these two boards: away from resonances a median 2.7 (max 6.2); over `change/growth` a
  median 0.8 (max 2.1). Same picture as the 14 boards of section 4.1.
* Variants at two and four times the start triangles (ratio to the program's loop; p90 / band max / away):
  uniform pitch 1.05 / 0.84 / 0.98 and 1.12 / 0.74 / 0.96 at two times (four times not run); pitch times 0.707
  first: 1.07 / 0.85 / 0.99 and 1.14 / 0.74 / 0.96 at two times, 0.71 / 1.08 / 0.82 and 1.50 / 1.23 / 0.91 at
  four times; `i_local` 0.93 / 0.95 / 1.05 and 0.85 / 0.95 / 0.93 at two times, 0.65 / 1.06 / 1.06 and 1.20 /
  0.84 / 1.05 at four times; `i_bet` 1.05 / 0.96 / 1.08 and 1.07 / 0.98 / 1.05 at two times, 0.75 / 1.07 / 1.07
  and 1.06 / 0.99 / 1.07 at four times; peaks of a coarse sweep 0.84 / 1.01 / 1.12 and 1.02 / 1.05 / 1.15 at two
  times, 1.05 / 1.22 / 1.22 and 1.88 / 1.35 / 1.11 at four times. Nothing beats the program's loop by more than
  the scatter. Uniform refinement is within 25 % of the program's loop in these three measures (better in the
  band maximum, which is the phase error), as on the small cavities; its low-frequency error is about twice as
  large (geometric mean 1.95).

## 5. Candidates and verdicts

"Reference" below is always the deep mesh of the same model unless the series or exact eigenvalues are named.
Verdict scale: confirmed improvement / promising / marginal / no improvement / worse / unknown.

| Id | Candidate | Difference from v0.4.0 | Measured | Verdict |
|---|---|---|---|---|
| O | The owner's proposal as stated: refine step by step at a few representative frequencies and stop when the result stays inside a tolerance of the previous mesh | none: this is `reduce.refined` with `adapt.settled` (six frequencies, change of the port impedance matrix, tolerance 2 % or 0.5 %) | weak points measured: blind to the phase error (4.2), pass limit too low at 2 % (4.5), GND reading too lenient at 0.5 % (4.6), not reproducible below about 0.5 % (4.7) | no improvement (already the method) |
| L8 | Pass limit of the 2 % mode 8 instead of 4 | one number in `adapt.MODES` | shipped program, 18 boards: runs at the limit 11 to 0; worst p90 4.19 to 1.72 %, away 8.43 to 3.31 %, low 5.80 to 2.16 %, transfer 5.23 to 2.00 %; median p90 0.84 to 0.56 %; triangles 1.82 to 2.16 times the start (worst 2.21 to 4.15); CPU +34 % over the 18 boards; the 7 settled boards identical; 10 of the 11 others better in all four measures, 1 not judgeable | confirmed improvement (small synthetic boards; cost on large boards not measured) |
| G | GND loop at least as deep as the power loop (or a stricter reading for GND) | GND passes follow the power loop instead of its own energy criterion | "fine": median p90 0.38 to 0.20 %, away 0.50 to 0.33 %, low 0.44 to 0.30 %; better on 12 boards, worse on 5; maxima unchanged; CPU 1.24 times (worst 1.46); "adaptive": no gain in p90 | promising |
| E | Report `max(change/growth, phase estimate)` as the estimated remaining error (and use it for the warning) | a second, a priori term next to the change; the result itself is unchanged | at the probes the bound is exceeded in 11 % of 76 cases and never above a factor 2 (`change/growth` alone: 38 %, up to 6.2); band maximum still underestimated in 52 % (81 % before) | promising |
| GS | A global step (pitch times 0.707) chosen by the estimate | one uniform step before or instead of local passes when the estimate exceeds `change/growth` | rule formed after the fact: selects 4 of 16 boards, all four equal or better away from resonances (0.47 to 0.99), none of the boards that lose; not tested as a policy | promising (low confidence) |
| GF | A fixed global step first (pitch times 0.707 or 0.5) | finer start mesh everywhere, then the loop | ten small boards at equal triangles: p90 1.40, 1.86, 0.95; away 1.42, 1.58, 0.95 (times 0.5: 3.1 and 2.8 at four times); better only on plain boards | worse |
| R1 | Stop after one change below the tolerance (commercial default) | `one` instead of the program's rule | whole program 2 %, 8 passes: 8 of 18 settled runs above tolerance away from resonances, 6 at low frequency (worst 13 %), against 3 and 0 | worse |
| R2 | Two changes in a row below the tolerance | drops the extrapolated branch | identical to the program's rule at 0.5 %, one pass later on some boards at 2 % | no improvement |
| R3 | `change < tol * growth` always (extrapolated) | drops the "two in a row" branch | same accuracy and size as the program's rule at half the tolerance; fewer wrong verdicts against its own tolerance (away 2 against 4 of 18) | marginal |
| R4 | Extrapolated twice in a row | stricter | 2 %: 14 of 18 settle in 8 passes at 6.3 times the triangles; 0.5 %: 3 of 18 | marginal |
| RD1 | Read the change at six peaks and valleys of a sweep on the start mesh | other reading frequencies | 14 boards: settled 8 instead of 9 (2 %), 8 instead of 10 (0.5 %); one wrong verdict fewer at 2 %, none fewer at 0.5 % | marginal |
| RD2 | Read the change over the whole band (reduced model every pass) | band reading | settled 7 and 5; error over change for the band maximum 2.0 instead of 6.5 (median); costs one more reduced model and sweep per pass (1.0 to 2.5 times the pass) | marginal |
| P1 | Steer with the top frequency only | one probe instead of six | ten boards: p90 1.08, 1.20, 0.99; band max 1.18, 1.33, 1.30; mid-size boards band max 1.41, 1.44; halves the loop cost | worse |
| P3 | Steer with three probes (top, 20 %, 1 %), or top and 1 % | fewer probes | band max 1.10, 1.12, 1.08 (three), 1.14, 1.19, 1.16 (two) | worse (slightly) |
| P12 | Steer with twelve logarithmic probes | more probes | 0.97, 1.04, 0.96 (p90); 0.96, 0.87, 0.97 (band max); loop cost about 1.35 times | no improvement |
| PP | Steer with peaks and valleys of a sweep on the start mesh (six or twelve) | board-dependent probes | small boards 0.98, 1.06, 0.97 (p90), 1.00, 0.94, 0.95 (band max); mid-size 1.11, 1.10; larger boards 1.05 to 1.88 at four times | no improvement |
| I1 | Goal-oriented product indicator for transfer impedances (`i_local`) | adds `2 e_i e_j / \|Zij\|` per port pair | 0.95, 1.04, 1.00 (p90); transfer P90 0.92, 0.95, 1.05; mid-size 1.10; larger boards 0.65 to 1.20 | no improvement |
| I2 | Becker-Estecahandy-Trujillo weights (`i_bet`) | other combination of the two indicators | 0.99, 1.07, 1.02; transfer 0.96, 1.04, 1.07 | no improvement |
| I3 | Transfer terms only (`i_trans`) | drops the self terms | 0.95, 1.17, 0.88; transfer 0.93, 1.04, 1.06 | no improvement |
| I4 | Edge jumps plus the element (displacement-current) term (`i_vol`) | residual-type indicator | 0.98, 1.11, 0.96 | no improvement |
| I5 | Gradient recovery (ZZ) indicator (`i_zz`) | other indicator | 0.94, 1.03, 0.96 | no improvement |
| I6 | No indicator: split every face, or a finer uniform pitch | uniform refinement | ten small boards 1.47, 3.23, 2.29 (p90) and worse on 6 to 9 of 10; slots4 4.9; equal or better on plain cavities, the larger boards and vias200 (0.24) | worse as a general replacement |
| I7 | Indicator sums as an error estimate for the stop rule | estimator-based stop | effectivity P10 0.73, median 14.7, P90 84.8 (self); 0.66, 14.4, 66 (transfer product) | no improvement (unusable) |
| M1 | Marking share 0.3 or 0.7 | share | identical meshes (0.3) or within 13 % (0.7): the 20 % minimum decides | no improvement |
| M2 | Marking share 0.9, or minimum 40 % | more faces per pass | at equal triangles 1.12, 1.33, 1.03 and 1.30, 1.70, 1.12; reaches lower worst errors only with 1.2 to 2.8 times the work | worse |
| M3 | Minimum share 0 to 10 % | fewer faces per pass | at equal triangles 0.61 to 0.79 at two times, 0.95 to 1.00 at four times; 8 to 10 passes instead of 6; with the program's rule wrong verdicts appear (worst p90 at the stop 8.8 % instead of 4.2 %) | marginal per triangle, worse as a policy with the current rule |
| X | Mean of lumped and consistent mass (belongs to the element track) | other mass matrix | eigenfrequencies of a closed rectangle against exact values: coefficient +0.004 to +0.006 instead of -0.036 to -0.039, worst shift 0.04 to 0.05 % instead of 0.12 to 0.14 % at lambda/36; no board was run with it here | promising (outside this track) |

Order of value for the next step, by the evidence of this track: L8 (one number, measured gain, known cost on
small boards); E (no change of results, makes the warning honest about what the change cannot see); G for the
0.5 % mode (gain in the median, needs a cost check on large GND sheets); GS only after an out-of-sample test.
Everything else measured here is not worth code.

## 6. Negative and null results (collected)

* Probe frequencies for steering: no set beats the six fixed fractions by more than about 10 % at equal
  triangles; peaks and valleys of a coarse sweep are not better (4.3, 4.8).
* Goal-oriented (product, BET, transfer only), residual with volume term and recovery indicators: within about
  10 % of the current indicator on ten small boards, within scatter on six larger ones (4.4, 4.8).
* The indicator sum is not an error estimate: two orders of magnitude of spread (4.4).
* Richardson extrapolation of reference levels: no consistent rate, not usable (section 3).
* A fixed global step first is worse at equal triangles on boards with narrow features (4.2).
* A smaller minimum marking share gains per triangle only below four times the start and loses at the stop
  (4.5).
* Stricter stop rules and richer readings remove wrong "settled" verdicts mainly by not settling (4.1).
* The commercial default of one converged pass is worse than the program's rule (4.1, 4.5).
* The lumped mass makes the identity `dZij = a(e_i, e_j)` inexact (3e-5 to 0.21), so a dual-weighted estimate
  cannot be exact for this element (4.4).
* The phase estimate alone does not bound the error (P90 of measured over estimate 21 to 39): it covers one
  component (4.2).
* On vias200 the program's loop is worse than uniform refinement and non-monotonic for four passes (4.4).
* Band maximum error: no rule or reading examined here bounds it; after the best combination it is still
  underestimated in half of the cases (4.2).

## 7. Open questions

1. Staple and neck2: the low-frequency reactance of the deepest references still moves by 0.8 % and 0.4 to
   0.5 % per halving of the pitch (`$A/out/drift.txt`). Either the model converges very slowly in sub-pitch
   necks or the contact rule drifts with the mesh. The "true errors" of these boards are lower bounds.
2. vias200: why do four local passes raise the error (0.17 to 0.45 %)? Candidate: the contact rule on graded
   meshes inside a via field. Not investigated.
3. Cost of L8 and G on large boards (tens of thousands of start triangles, GND as the largest sheet): not
   measured. The five mid-size boards of this track settle within three passes at 2 %, so L8 costs nothing on
   them; a large board with narrow features that needs more than four passes was not available. At 0.5 % the
   triangle budget `max(4 cells0, cells0 + 20000)` ends such runs, not the pass limit (cav3 and cavlow end at
   the budget in the shipped "fine" mode).
4. The constant 0.037 of the phase estimate was measured on rectangles with the program's triangulation; on
   graded meshes and for sheets with other permittivity or several plane pairs the effective `k h` has to be
   taken per sheet. Not tested.
5. Is the selection rule for a global step (estimate above `change/growth`) right out of sample? It was formed
   on the 16 boards of this track.
6. Would nested refinement (splitting triangles instead of triangulating again) remove the placement scatter
   from the change? Not tried; it would change `adapt.refine` and the mesh quality guarantees.
7. Real boards and a commercial reference: none available here. Such checks are to
   be written up for Codex on the owner's offline PC (`docs/offline-verification.md`, `tests/real_boards.py`)
   and named as not yet verified. The two settings worth checking there first: pass limit 8 against 4 in
   "adaptive" mode (run time, number of limit warnings, difference to "fine"), and the GND depth in "fine"
   mode (run time on the real GND sheet).
8. Sources that could not be opened from this environment (hosts outside the network allowlist): Ansys help pages
   on adaptive meshing and broadband adaptive frequencies, arXiv full texts (Doerfler-Sauter, goal-oriented
   AFEM). Statements that rest on them are marked A in section 2.

## 8. What was not done

* No real board, no PowerSI or other commercial result, no measurement: the model itself is not validated here.
* No test on boards above 8,000 start triangles; no timing on an unloaded machine (all CPU times were taken on
  a machine shared with seven other jobs and are rough).
* References of slots4 at pitch/8 and of the whole program for cavity, cavlow and slots4 did not finish inside
  the time limit of a single run (170 s) and are missing; slots4 is judged against pitch/4, and the whole-program
  statistics cover 18 boards of at most 2,500 start triangles.
* big8 and cav3: five passes only, six variants (no marking variants on big8, no uniform splitting).
* The selection rule for a global step and the phase estimate were not built into a loop and run as a policy.
* GND: only "as many passes as the power loop" and "6 passes" were compared; no stricter GND tolerance, no
  impedance-based GND reading, no perforated GND plane.
* No multi-rail board, no board with several dielectric constants.
* Kelly, ZZ, Doerfler, Mommer-Stevenson, Ihlenburg-Babuska, Babuska et al., Doerfler-Sauter, Ingelstroem-
  Bondeson: the papers themselves were not read (bibliographic records and search snippets only); the
  statements used here come from open source code and its documentation (section 2).
* hp or higher-order elements, nested bisection, anisotropic refinement: not examined (element and mesh tracks).

## 9. Index: commands, scripts, outputs

Environment for every command: `cd $A; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONDONTWRITEBYTECODE=1; PY=.venv/bin/python`, each run under `timeout 170`.
"10 small" = corner,row3,lshape,slotend,neck2,field2,staple,twolayer,gpair,lowz; "14" adds
cavity,cavlow,slots4,vias200.

| Purpose | Command | Output |
|---|---|---|
| Harness equals program | `$PY check_harness.py corner,neck2,lshape,field2` | `out/check_harness.txt` |
| Rail-level runs of all variants | `./run_rail.sh "<boards>" <variants> 170` (`exp_rail.py`, `rail.py`, `variants.py`) | `out/r_<board>_<variant>.npz`, `out/rref_<board>_<level>_4.npz`, `out/r_log_<board>.txt` |
| Whole program, passes 0..8 and shipped modes | `./run_a.sh "<boards>" 2,4,8 170` (`exp_a_full.py`) | `out/a_<board>.npz` |
| Shipped modes, 18 boards | `$PY ana_a2.py` | `out/ana_a2.txt` |
| Replay of stop rules, whole program | `$PY ana_a3.py` | `out/ana_a3.txt` |
| Shipped program with pass limit 4, 6, 8, 12 | `$PY exp_limit.py`; `$PY exp_limit2.py <board>` (mid-size boards, cost only) | `out/exp_limit.txt`, `out/lim_<board>.npz`, `out/exp_limit2.txt` |
| Stop rule at rail level, ratios and replay | `$PY ana_stop2.py <14> cur detail` | `out/ana_stop2_14.txt`, `out/ana_stop2_big.txt`, `out/ana_stop2_vias200_ref8.txt` |
| Policies (marking x rule x tolerance x limit) | `$PY ana_pol.py <10 small> cur,m_s30,... program,extrapolated` | `out/ana_pol_small.txt` |
| Variants at equal triangles | `$PY ana_var.py <boards> <variants> <level> detail` | `out/ana_var_ind_small.txt`, `out/ana_var_mark_small.txt`, `out/ana_var_probes_small.txt`, `out/ana_var_g_small.txt`, `out/ana_var_mid.txt`, `out/ana_var_big.txt`, `out/ana_var_vias200_ref8.txt` |
| Indicator sums as estimates | `$PY ana_est.py <10 small>` | `out/ana_est_small.txt` |
| Dual identity | `$PY dual.py` | `out/dual.txt` |
| Cavities against the series | `$PY cavity_exact.py <board>`; `$PY ana_cav.py <board> <variants>` | `out/exact.txt`, `out/ana_cav.txt`, `out/ana_cav3.txt` |
| Dispersion of the element | `$PY disp.py`; `$PY disp.py 100 80 6 4` | `out/disp.txt` |
| Which probe carries the error | `$PY where.py lshape cur 0,1,2,3,4` | `out/where_lshape.txt` |
| Phase estimate, reference slope and run-time slope | `$PY ana_disp.py <14>`; `$PY ana_disp2.py <14>` | `out/ana_disp_14.txt`, `out/ana_disp2_14.txt` |
| Selection rule for a global step | `$PY sel_rule.py <16 boards>` | `out/sel_rule.txt` |
| GND loop | `$PY ana_gnd.py`; `$PY gnd_first.py` | `out/ana_gnd.txt`, `out/gnd_first_change.txt` |
| Placement scatter, start mesh | `$PY exp_noise.py <board> 1,0.5` | `out/noise.txt`, `out/noise_<board>.npz` |
| Placement scatter, complete runs | `$PY exp_noise2.py <boards>`; `$PY ana_noise2.py <11 boards>` | `out/noise2_a.log` ... `out/noise2_d.log`, `out/ana_noise2.txt`, `out/r_<board>_n<k>.npz` |
| Cost per pass | `$PY cost.py cavity,slots4,vias200,corner,neck2 cur,p_top,p_three,p_log12,p_peaks,i_uni` | `out/cost.txt` |
| Reference trust | `$PY rich.py <10 small>`; `$PY drift.py <boards>` | `out/rich_small.txt`, `out/drift.txt` |
