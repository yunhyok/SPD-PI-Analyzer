# Track "meshgen": how the triangulation is generated (SPD PI Analyzer v0.4.0)

Research only. Nothing under `<repo>` was edited, created or deleted by this track, and
nothing was committed or pushed. Everything below lives in
`research/meshgen/` (called `R/` from here on). Date of the runs:
2027-01-01 (UTC). Python 3.12.3, numpy 2.6.0, scipy 1.18.1, shapely 2.2.0 (GEOS 3.14.1).

State of the code under test: `pi_analyzer/` at commit `ffd08a5` (v0.4.0). `R/variant/pi_analyzer` is a private
copy; `diff -rq` against the repository package shows no difference (checked again at the end), and
`lib.selfcheck()` confirms that the copy's generator is bit-identical to `mesh.triangulate`. At my last check
the repository working tree carried changes that are not mine (`.gitattributes`, `pyproject.toml`,
`docs/method-research.md`, `research/`); the `pi_analyzer` package itself was unchanged.

How every run was started (one process at a time, one BLAS thread):

    cd R; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    export LD_LIBRARY_PATH=$PWD/debs/x/usr/lib/x86_64-linux-gnu      # libGLU etc. for the gmsh wheel
    PY=.venv/bin/python; timeout 180 $PY <script> <arguments>

Research-only packages were installed with `uv pip install --target R/pylib` (gmsh 5.0.0, pythoncdt 2.1.1) and
taken from `<scratch>/verify-fem/pylib` (triangle 20250106); nothing was installed
into the venv.

## 0. What a "reference" is in this report (read this first)

* "analytic": closed-form cavity modes of a rectangle with open edges. Independent of the code. Used in E1, E7.
* "same model, finer mesh": the same 2.5-D plane-pair P1 model and the same contact rule on a much finer mesh.
  This measures discretisation error only. It says nothing about whether the model is right. Every pipeline
  number (E2, E3, E6, E8, E9, E10) is of this kind.
* No measurement, no field solver (PowerSI or other) and no real board was available here.
* Uniform fine meshes turned out to be poor references on several boards (section 5.9). The references finally
  used are: corner-graded Triangle meshes `ref_corner` for boards with re-entrant corners (neck, slot, field, L,
  sq); the uniform Triangle mesh `ref_tri` for plate and web14 (web14: about 0.1 % low); for the holes board a
  mesh that is fine around the ports (`ref_tri` + 0.985 %, itself possibly 0.1 % low).
* Wall times are noisy: seven other tracks shared the 4 cores. Two bit-identical computations were timed at
  3.29 s and 1.76 s (holes board, `adaptive` vs `mk_adaptive`, which do the same thing there). Vertex counts and
  pass counts are the reliable cost measures; times are indicative.

## 1. Answers in short

1. Is mesh SHAPE quality a relevant error source for this solver? No, on every board tested.
   * With the field smooth, all generators agree: first cavity mode of a rectangle at 920 vertices
     -2.8e-4 (current) against -2.0e-4 ... -2.6e-4 (hexagonal lattice, ODT, Lloyd, Triangle, Gmsh); the error
     falls as h^2 for all of them (E1). DC resistance of the plain plate and the L shape differs by 0.15 % or
     less between generators, inside the scatter from the position of the grid (E2, E3).
   * Small angles alone cost no accuracy (E7: right triangles with 0.9 degree angles are as accurate as their
     long edge allows). Large angles do: a whole mesh of 166 degree "caps" has a frequency error of +5.9 % at
     the vertex count where right triangles give -0.8 %. But v0.4.0 meshes contain such faces only along finely
     segmented arcs (web14: 18 faces above 150 degrees out of 2898) and a strip of them covering 0.3 to 1.2 % of
     the area changes nothing (E7), and refining exactly there changed R by +0.009 % (E8a).
   * Every v0.4.0 mesh is Delaunay in the interior: 0 interior cotangent sums below -1e-9 on the eight boards
     at pass 0 and after passes; on the 198 x 148 mm plates only roundoff-level ones (worst -3.7e-9 where the
     value was recorded: cocircular lattice and ring points after the coordinates are rounded to 1e-12 m).
     Negative sums on boundary edges exist (0 to 188 per sheet); no effect was seen.
2. What is the relevant error source? Local SIZE where the field is singular or confined: re-entrant corners,
   slot ends, necks, thin webs and the webs between antipads around a port. The start mesh is 1.5 to 6 % low in R
   and 1.3 to 3.8 % off in the first resonance on slot, neck and via-field boards, for EVERY generator without
   a size field (E2, E3) [corrected 2027-01-02: 2.5 to 6 % and 1.8 to 3.7 % is v0.4.0 alone]. The adaptive loop repairs most of it; in mode `adaptive` it runs into its limit of
   4 passes on neck and field with R still 1.0 to 1.3 % low.
3. Candidates that help (same-model references, synthetic boards only):
   * Graded rings of seeds at the re-entrant corners that the adaptive loop marks (E10, about 25 lines of
     numpy in `adapt.refine`, no new dependency): R error in mode `adaptive` -1.04 -> -0.25 % (neck),
     -1.09 -> -0.44 % (field), -0.32 -> -0.27 % (slot); first-resonance shift 0.60 -> 0.09 %, 0.63 -> 0.13 %,
     0.21 -> 0.09 %; 2 to 12 % more vertices, fewer passes [corrected 2027-01-02: in the shorted runs that give R;
     the open runs that give the resonance end with 24 to 31 % more vertices on these boards, `out/e10_cost.txt`]. Bit-identical results on boards without re-entrant
     corners. On a board with 96 corners it costs 1.8 times the vertices and reaches the accuracy of mode `fine`.
   * Equal-area polygons for the resolved circular antipads in `apertures.perforate` (E6, one line): the
     inscribed 16-gon removes 2.55 % too little copper and biases R by -1.0 % and L by -0.67 % on the holes
     board.
4. Candidates that do not help: hexagonal lattice, ODT and Lloyd smoothing, Gmsh, a Delaunay-refinement start
   mesh at re-entrant corners, a bisection pre-pass for angle quality, a numpy circumcentre refinement.
   A-priori refinement around the contacts makes R WORSE (0.8 to 2.9 % low) because the contact rule corrects
   the near field only on its patch of three vertex rings. [corrected 2027-01-02: those figures are errors, not
   changes. Against the start mesh `gk` lowers R by 0.1 to 1.2 percentage points on all seven boards run, most on
   plate (-0.08 -> -1.29 %) and web14, least on field and neck, `out/e3_summary.txt`.]
5. A true CDT + Ruppert mesher (Shewchuk's Triangle, PythonCDT) gives a better START mesh on thin webs only,
   equal to what two adaptive passes give; it fails on touching or tangent holes, cannot take the seeds of the
   adaptive loop (out of memory, degenerate faces), and Triangle's licence forbids bundling. Not proposed.
6. The current generator is the most robust one tested: 0 failures on 49 awkward outlines and 120 random copper
   pieces; Triangle, PythonCDT and Gmsh each fail on some.
7. The owner's suggestion (refine step by step at a few representative frequencies until the result stays within
   a tolerance, then run the sweep) is what `reduce.refined` + `adapt.py` already do (modes `adaptive`, `fine`).
   Measured: it works, with the two limits in item 2 and section 5.9.

## 2. The current method, read from the code

| what | where | how |
|---|---|---|
| target spacing | `mesh.py:291-293` `spacing` | min(2 mm, wavelength/36 in the dielectric) |
| pitch per copper piece | `mesh.py:319` | max(10 um, min(spacing, sqrt(area/270))) with contacts, sqrt(area/12) without |
| outline | `mesh.py:326-331` | `simplify(min(1 um with holes / 5 um without, pitch/50))`, undone if the area changes by 0.2 % or a contact falls outside |
| arcs | `layout.py:214-216` | circles are `Point.buffer(r)`: 64-gons; nothing is curved |
| small voids | `layout.py:237-251`, `apertures.py:12-35` | voids below region area/2500 are "apertures"; at most max(32, min(400, 8 x terminals)) of them, nearest to a feed first, are cut out, circles as INSCRIBED 16-gons (`buffer(radius, quad_segs=4)`, `apertures.py:30`); the rest is homogenised per face (`local_fill`) |
| grid size | `mesh.py:28` | h = max(pitch, sqrt(bbox area/30000), longest side/30000): at most about 30,000 grid points per outline (warning at `mesh.py:322-325`) |
| boundary vertices | `mesh.py:29` | `segmentize(polygon, h)` |
| interior vertices | `mesh.py:32-34` | square lattice of step h, offset h/2 from the bounding box |
| thinning | `mesh.py:36-54` | lattice points nearer than 0.22 h to a given vertex are dropped; with `clear` (all modes but `uniform`) also free vertices inside 1.25 x land of a contact and lattice points within 0.3 h of an edge |
| rings at holes | `mesh.py:56`, `apertures.py:38-73` | for near-round holes below pi x pitch^2: 20/20/16/16/12/12/8/8 points at 1.25, 1.65, 2.25, 3.25, 5, 8, 14, 24 radii while the ring spacing is below 1.2 pitch; a point is kept only if it is nearer to its own hole than to any other, so webs between neighbouring holes get none |
| triangulation | `mesh.py:62-100` | scipy/Qhull Delaunay of all points; boundary edges that are missing are split at their midpoint (or chained through collinear points) and the Delaunay is repeated, at most 40 times; in the fourth round every boundary edge above 0.65 h is split too |
| faces | `mesh.py:101-110` | faces whose centroid is in the copper; zero-height faces dropped; the area must match to 1e-5 or a ValueError is raised |
| contact rule | `mesh.py:120-271` `wells` | on three vertex rings around a land the discrete problem is compared with the line source of an unbounded sheet (plus one mirror image): series "squares" or a capped "surplus" |
| adaptive loop | `reduce.py:464-530`, `adapt.py` | indicator = squared jumps of the normal current (`adapt.py:13-39`), Doerfler 0.5 but at least 20 % of the faces (`:42-57`), Rivara longest-edge path midpoints (`:60-90`) become seeds, the whole sheet is triangulated again, stop rule `settled` (`:93-103`); `MODES = {"uniform": None, "adaptive": (0.02, 4), "fine": (0.005, 8)}` (`adapt.py:9`); the default is `adaptive` (`api.py:124`) |

Assessment: a Delaunay triangulation of a lattice plus boundary points with midpoint recovery. It is a conforming
Delaunay mesh (all boundary edges are Delaunay edges), so interior cotangent sums are non-negative by
construction; there is no angle bound and no size field except the hole rings and the adaptive seeds. Grading
comes only from re-triangulating with seeds, one bisection level per pass.

## 3. Quality of the v0.4.0 meshes as measured (Q1, Q1b)

`q1_quality.py` -> `out/q1_quality.txt`; `q1b_more.py` -> `out/q1b_passes.txt`, `out/q1b_big3.txt`,
`out/q1b_big6.txt`. Boards (`boards.py`): copper 28 x 18 mm over a ground plane 0.1 mm below, 3 GHz top
frequency: plate; L shape; slot 0.3 x 10 mm; neck 3.2 x 0.3 mm between two plates; web14/web30 = a row of 18
circular voids leaving webs of 0.14/0.30 mm; field = neck board with an 8 x 8 via field at 0.3 mm pitch; holes =
6 x 5 antipads of radius 0.25 mm at 0.8 mm pitch with two ports inside the array.

Power sheet, start mesh (pass 0):

| board | h mm | V | F | min angle | max angle | faces < 10 / < 20 deg | faces > 150 / > 170 deg | negative interior cot sums | negative boundary sums |
|---|---|---|---|---|---|---|---|---|---|
| plate | 1.366 | 330 | 588 | 26.7 | 97.4 | 0 / 0 | 0 / 0 | 0 | 0 |
| L | 1.183 | 338 | 594 | 16.7 | 118.1 | 0 / 5 | 0 / 0 | 0 | 3 |
| slot | 1.362 | 342 | 594 | 10.8 | 127.1 | 0 / 1 | 0 / 0 | 0 | 0 |
| neck | 1.292 | 358 | 610 | 10.1 | 121.9 | 0 / 8 | 0 / 0 | 0 | 8 |
| web14 | 1.352 | 2043 | 2898 | 0.56 | 175.8 | 27 / 845 | 18 / 4 | 0 | 6 |
| web30 | 1.357 | 2286 | 3384 | 1.32 | 176.0 | 38 / 752 | 17 / 4 | 0 | 6 |
| field | 1.293 | 417 | 728 | 12.1 | 122.5 | 0 / 22 | 0 / 0 | 0 | 8 |
| holes | 1.358 | 2176 | 3860 | 2.26 | 139.6 | 304 / 330 | 0 / 0 | 0 | 0 |

* On plain regions 85 % of the faces are the 45-45-90 triangles of the lattice (plate: 500 of 588 faces have a
  smallest angle of 40 to 50 degrees).
* Vertex count against target: the lattice gives area/h^2 points; web14 and holes have 6 times the vertices of
  the plate because of the polygonal arcs (web14: 64-gons with 42 um segments against h = 1.35 mm, 29 % of its
  faces are below 20 degrees; holes: 16-gons with 98 um segments) and the hole rings.
* Edge-length grading: none in the start mesh except at arcs and hole rings (web14: shortest edge 42 um next to
  1.35 mm faces).
* After passes (nominal scale): web14, 6 passes: 9421 V, 5.1 to 169.7 degrees, 706 faces below 20 degrees;
  holes, 6 passes: 10,681 V, 1.7 to 151.5 degrees; neck, 6 passes: 1648 V, 10.4 to 146.6 degrees. In mode
  `adaptive` the neck board stops at the limit of 4 passes with a last change of 11.64 % (tolerance 2 %); mode
  `fine` ends after 8 passes at 1.65 %.
* Boundary recovery: 0 failures in every run of this track with the shipped generator (section 5.4).
* Time: 4 to 61 ms per call on these boards. 198 x 148 mm plate at 3 GHz: 15,553 V, 233 ms per call, analysis
  4.7 s; with 3 passes 34,328 V and 3.7 s of 18.9 s in `triangulate`. At 6 GHz the rule asks for 0.694 mm
  (60,849 points) but the cap gives h = 0.988 mm (30,503 V, warning shown), analysis 34.8 s; with 3 passes
  71,770 V and 9.2 s of 98.5 s in `triangulate`. On that plate 181 (power) and 1199 (GND) interior edges have a
  cotangent sum below the counting threshold of -1e-9 after 3 passes, the worst printed as -0.000. On the same
  plate with 300 antipads the count was 149 in E5 and 1492 in a repeat with a contact clearance, the worst
  -3.7e-9: the count is noise around the threshold, the size is roundoff.
* Arc representation: see E6 (section 5.6).

## 4. Methods and implementations: what the sources say

Level of each source: [code] source code read, [full] full text read, [abs] abstract or bibliographic record
only (search-engine summary), [unverified] general knowledge, not looked up. `people.eecs.berkeley.edu` and `arxiv.org` are
outside the allowed network of the research container, so the primary papers by Shewchuk, Ruppert, Chew, Babuska-Aziz and
others could not be opened; they are cited only at level [abs] or as cited inside a document that was opened.
Local copies of what was opened are in `R/dl/` and `R/dl2/`.

| topic | source and level | what it supports |
|---|---|---|
| Delaunay refinement (Ruppert, Chew) | Triangle 1.6 `triangle.c`, header and `-h` text [code], `R/dl/triangle/drufat_triangle-c_master_triangle.c` (from github.com/drufat/triangle-c) | "-q Quality mesh generation by Delaunay refinement (a hybrid of Paul Chew's and Jim Ruppert's algorithms)"; default bound 20 degrees; "If the minimum angle is 28.6 degrees or smaller, Triangle is mathematically guaranteed to terminate (assuming infinite precision arithmetic ...)"; "In practice, Triangle often succeeds for minimum angles up to 34 degrees"; a bound theta on the smallest angle implies 180 - 2 theta on the largest; `-a` area constraints, also per triangle. The header cites Ruppert, J. Algorithms 18(3):548-585, 1995, and Chew, SoCG 1993; off-centres after Alper Ungor. |
| the same papers themselves | Ruppert 1995; Chew 1989/1993; Shewchuk, Comput. Geom. 22:21-74, 2002 [abs / cited in `triangle.c`] | not opened |
| Triangle licence | same file, lines 24-35 [full] | "Distribution of this code as part of a commercial system is permissible ONLY BY DIRECT ARRANGEMENT WITH THE AUTHOR." Python wrapper `triangle` 20250106: LGPL-3.0 (PyPI metadata, `R/dl2/pypi_triangle.json`), but it embeds that C file. |
| MeshPy | `R/dl/meshpy/LICENSE` [full] | MIT for the wrapper; it includes Triangle under the licence above and TetGen under AGPL. Not bundlable. |
| frontal-Delaunay, Gmsh | `R/dl/gmsh/gmsh.texi`, section "Choosing the right unstructured algorithm" [full] | 2-D algorithms MeshAdapt, Delaunay, Frontal-Delaunay (after Rebay, J. Comput. Phys. 106, 1993, as cited there). Lines 536-540: "When high element quality is important, the ``Frontal-Delaunay'' algorithm should be tried. For very large meshes of plane surfaces the ``Delaunay'' algorithm is the fastest; it usually also handles complex mesh size fields better than the ``Frontal-Delaunay''." Gmsh paper Geuzaine and Remacle, IJNME 79(11):1309-1331, 2009, only as cited there. |
| Gmsh licence | `R/dl/gmsh/LICENSE.txt` [full], wheel metadata `R/dl2/pypi_gmsh.json` | GPL v2 or later with exceptions (LICENSE.txt); the wheel's metadata says "AGPLv3+". The two statements differ; either way not bundlable. |
| CGAL Mesh_2 | `R/dl/cgal/Mesh_2.txt`, `Mesh_2_license.txt` [full] | the manual says the mesher "implements Shewchuk's algorithm", terminates for an angle bound up to about 20.7 degrees, and offers `lloyd_optimize_mesh_2`; GPL v3 or later. pygalmesh: GPL-3.0-or-later, no Windows wheels (`R/dl2/pypi_pygalmesh.json`). |
| CDT (artem-ogre) and PythonCDT | `R/dl/cdt/README.md`, `LICENSE`; `R/dl/pythoncdt/README.md`, `R/dl2/pypi_pythoncdt.json` [full] | constrained and conforming Delaunay, refinement to a minimum angle or maximum area, with the caveat "Some places can not be refined"; MPL-2.0, plus BSD-3-Clause (predicates) and Apache-2.0 WITH LLVM-exception in the wheel; Windows wheels exist. The only bundlable mesher found. |
| shapely 2.2 `constrained_delaunay_triangles` | installed `shapely/constructive.py:483-580` [code]; GEOS `ConstrainedDelaunayTriangulator.cpp`, `TriDelaunayImprover.h` [code], `R/dl/geos/` | polygons only; ear clipping followed by Delaunay flips; adds NO Steiner points and has no size or angle parameter. It cannot make a finite-element mesh by itself; it could only triangulate a given outline. GEOS is LGPL 2.1. |
| scipy / Qhull | `R/dl/scipy/_qhull.pyx` [code], `R/dl/qhull/COPYING.txt` [full] | Delaunay options "Qbb Qc Qz Q12" plus "Qt"; `coplanar` lists points left out for precision; Qhull may be redistributed with its notices. |
| CVT / Lloyd | Du, Faber, Gunzburger, SIAM Review 41(4):637-676, 1999 [abs]; own numpy implementation `lib.smooth_points` | centroidal Voronoi tessellations; not opened |
| ODT smoothing | iFEM `meshsmoothing.m`, `odtmesh2d.m` [code], `R/dl/ifem/`; Chen and Xu 2004 [abs] | ODT moves a vertex to the area-weighted average of the circumcentres of its faces |
| DistMesh | `R/dl/distmesh/README`, `distmesh2d.m` [code] | force equilibrium of a truss of edges with Delaunay re-triangulation; GPL. Persson and Strang, SIAM Review 2004, only as cited there. |
| dmsh, optimesh | `R/dl2/pypi_dmsh.json`, `pypi_optimesh.json`, `dmsh_LICENSE*`, `optimesh_LICENSE.txt` [full] | current releases (dmsh 0.3.9, optimesh 0.12.7) are `LicenseRef-Proprietary` and depend on a licence manager. Not usable. |
| Delaunay and cotangent weights | geometry-central `intrinsic_delaunay.md` [full], `R/dl/geometry-central/`; libigl `cotmatrix.h` [code] | "intrinsic Delaunay property (aka have nonnegative cotangent weights)". Xu and Zikatanov, Math. Comp. 68:1429-1446, 1999 (the condition for a monotone P1 scheme) and Rippa, CAGD 7:489-497, 1990 (Delaunay minimises the roughness of the P1 interpolant) [abs]. |
| element shape and P1 accuracy | Babuska and Aziz, SIAM J. Numer. Anal. 13(2):214-226, 1976 (maximum angle condition); Shewchuk, "What is a good linear finite element?", 2002 [abs] | not opened. The statements used here (large angles harm the gradient error, small angles harm conditioning only) are tested directly in E7 instead of being taken from the papers. |
| corner singularities | [unverified] | near a corner of interior angle w the field behaves as r^(pi/w); uniform P1 meshes then converge in energy as N^(-pi/w): N^(-2/3) at 270 degrees. Not looked up; the slot ladder of E3 fits N^(-0.68). |

Own derivations (not from a source):

* Dispersion of the lattice at the shipped rule: the relative frequency error of P1 with lumped mass on the
  square lattice is about (k h)^2/24; at wavelength/36, k h = 0.175 and the error is 1.3e-3. E1 measures
  -2.8e-4 for the first mode at 80 steps per wavelength, i.e. (k h)^2/22.
* P1 around a point source on a ring mesh of 8 sectors whose radii double (each quad cut by one diagonal):
  conductance of one annulus 9.94 against the exact 2 pi / ln 2 = 9.06, i.e. 9.7 % too high (`ring_check.py`),
  and the same on every annulus because the logarithmic field has no length scale. A geometrically graded mesh
  therefore does not converge at a contact by adding rings; this is why a contact rule is needed and why
  refinement at contacts cannot replace it. (At a corner the field is a power of r and grading does converge.)

## 5. Experiments

### 5.1 E1: cavity modes of a rectangle against the analytic values (`e1_eigen.py` -> `out/e1_eigen.txt`)

Generalised eigenproblem K v = lambda M v with the pipeline's cotangent stiffness and lumped mass, 24 modes,
equal vertex count. Reference: analytic, independent.

| generator (920 V) | error of mode (1,0) | rms of 24 | min / max angle | time ms |
|---|---|---|---|---|
| current, square lattice | -2.79e-4 | 6.5e-3 | 40.5 / 96.2 | 7.7 |
| hexagonal lattice | -2.04e-4 | 5.9e-3 | 15.9 / 117.0 | 6.7 |
| square + 5 ODT | -2.56e-4 | 6.1e-3 | 32.9 / 102.6 | 35.9 |
| square + 20 Lloyd | -2.57e-4 | 5.6e-3 | 42.1 / 94.9 | 477 |
| Triangle q30 | -2.47e-4 | 6.3e-3 | 30.0 / 118.1 | 1.0 |
| Gmsh frontal-Delaunay | -2.15e-4 | 5.8e-3 | 39.3 / 87.5 | 5.5 |

At 3440 V: -7.0e-5 (current), -5.3e-5 (hex), -6.2e-5 (Triangle), -5.4e-5 (Gmsh frontal); times 33, 25, 3.4,
18.7 ms; 5 ODT sweeps 135 ms, 20 Lloyd sweeps 1896 ms. All errors fall by 4 when h halves. The spread between
generators is a quarter of an error that is already below 0.03 %.

### 5.2 E7: do bad angles matter? (`e7_angles.py` -> `out/e7_angles.txt`)

Rectangle 40 x 20 mm, about 3300 vertices in every row, 12 modes, analytic reference. Cells of aspect
s = hx/hy cut either into right triangles (largest angle 90 degrees) or into "caps" (an obtuse triangle on each
long side, largest angle towards 180 degrees) with the same small angles.

| s | right: min angle, worst of 12 | cap: max angle, worst of 12 |
|---|---|---|
| 1 | 45.0, -1.0e-3 | 116.6, -1.2e-3 |
| 4 | 14.0, -4.1e-3 | 153.4, +7.5e-3 |
| 8 | 7.0, -8.4e-3 | 166.2, +5.9e-2 |
| 16 | 3.6, -1.6e-2 | 172.9, +2.6e-1 |
| 64 | 0.9, -6.5e-2 | 178.2, +9.9e-1 |

* Right triangles: the error follows the long edge only ((k hx)^2 law), however small the angle. With s < 1
  (small angles of 1.8 to 6.9 degrees, no large angle) both families give the same error (-4.1e-3, -1.6e-2).
* Caps: the error changes sign and explodes with the largest angle. This is the maximum-angle effect.
* Conditioning (largest eigenvalue x area) grows with small angles in both families, 5.3e4 -> 2.3e6.
* A good mesh in which 2 or 8 rows are replaced by caps of 166 to 173 degrees (0.3 and 1.2 % of the area,
  318 and 1272 faces above 150 degrees): worst mode -1.028e-3 and -1.027e-3, as without them (-1.028e-3).

Conclusion: small angles cost conditioning, not accuracy; large angles cost accuracy only where the field
varies inside them; a few of them along a boundary are harmless for the modes.

### 5.3 E2: every generator through the whole pipeline, uniform meshes (`e2_pipeline.py`, `e2_report.py` -> `out/e2_*.pkl`)

`mesh.triangulate` replaced in the private copy, passes 0, three levels of scale (A: 1.0 to 0.80 of the shipped
pitch, B: 0.5 to 0.40, C: 0.25 to 0.23), 6/6/3 meshes per level to average over the position of the lattice.
Reference: uniform Triangle q30 mesh of about 35,000 vertices (`ref_tri`), same model. Mean |R error| in %:

| board | current A / B / C | others |
|---|---|---|
| plate | 0.200 / 0.174 / 0.075 | ODT5 0.105 / 0.048 / 0.008; Triangle q30 0.088 / 0.024 / 0.007; Gmsh Delaunay 0.051 / 0.044 / 0.015; Lloyd5 0.284 / 0.165 / 0.034; hex 0.170 / 0.206 / 0.045 |
| L | 0.1 to 0.4 at A for all generators, about 0.04 at C | no ranking |
| slot | -2.37 / -0.80 / -0.30 | all generators alike |
| neck | -4.84 / -2.76 / -1.64 | 4.0 to 5.0 / 2.6 to 3.4 / 1.5 to 1.9 (all understated by 0.78: the reference is low) |
| field | -5.29 / -2.96 / -1.68 | all alike (understated by 0.63) |
| web14 | -0.43 / -0.32 / -0.49, no convergence | Triangle q30 0.12 / 0.03 / 0.02 with 1.2 to 1.8 times the vertices; q20 0.10 / 0.08 / 0.08; Gmsh frontal 0.56 / 0.34 / 0.22; hex, ODT, Lloyd like current |
| web30 | 0.11 / 0.13 / 0.42 | Triangle q30 0.10 / 0.04 / 0.01 |
| holes | +0.06 / +0.10 / +0.30 against `ref_tri`, which is 1.0 % low here | Triangle q30 -0.48 / -0.31 / -0.25; Gmsh frontal -2.36 / -1.62 / +0.29 |

Mean time of the generator (ms, A / B / C): current 31 / 65 / 196; ODT5 120 / 232 / 613; Lloyd5 233 / 671 /
2301; Triangle 10 / 17 / 36; Gmsh frontal 39 / 68 / 136. No failures. The plate numbers of 0.1 to 0.2 % are at
the level of the scatter from the lattice position (single meshes range from -0.35 to +0.17 %).

### 5.4 E4, E4b, E5: robustness and cost (`e4_robust.py`, `e4b_rings.py`, `e5_bigplate.py`)

49 awkward outlines (`out/e4_cases.txt`) [corrected 2027-01-02: not 46, here and below]: thin strips down to 1 um, webs, combs, spikes and notches of 0.1
degrees, near-coincident vertices, 3000 collinear vertices, discs of 720 segments, holes tangent to or cutting
1 um through the rim, two holes touching, contacts 1e-7 to 1e-11 m from an edge or corner. Each attempt in a
forked child with a limit of 20 s.

| generator | failures of 49 | detail |
|---|---|---|
| current (shipped) | 0 | worst angles 0.0 to 180.0 degrees on contacts 1e-7 ... 1e-9 m inside an edge; strip 30 mm x 1 um: 5698 V in 0.8 s |
| hexagonal lattice | 0 | |
| current + bisection pre-pass to 20 degrees | 2 | no result in 20 s on "3000 collinear ring vertices 10 um apart" and "comb of 40 fingers of 100 um"; 32,440 V on the 720-segment disc |
| Triangle q30 | 3 | hang on "hole tangent to the rim", crash (exit -11) on "two holes touching", ValueError for a contact 1e-11 m from a corner; 45,564 V on the 1 um strip |
| PythonCDT q25 | 3 | "RuntimeError: Duplicate vertex" on the tangent hole and the touching holes; the same contact ValueError |
| Gmsh frontal | 4 | NaN angles on the two touching cases, IndexError for a contact on an edge, the same ValueError |

Fuzz, 2 x 60 random boards (`out/e4_fuzz0.txt`, `out/e4_fuzz1.txt`): 0 failures for all six. Worst angles:
current 0.17 / 178.97, Triangle 5.46 / 152.24, PythonCDT 6.68 / 152.24, Gmsh 0.02 / 178.39. Vertices in total
(seed 0): current 47,397 (1.1 s); bisection pre-pass 155,488 (19.0 s); Triangle 79,797; PythonCDT 66,366; Gmsh
39,387 (5.1 s).

Ring seeds at corners (E4b, `out/e4b_cases.txt`, `out/e4b_fuzz0.txt`, `out/e4b_voids.txt`): 0 failures on the
49 outlines and the 60 fuzz boards, but the cost on sheets with many polygonal voids is high. 198 x 148 mm
plate, h = 0.988 mm:

| voids | corners | current V / ms | 8 points x 4 rings V / ms | 16 points x 6 rings V / ms |
|---|---|---|---|---|
| 300 squares of 0.5 mm | 1200 | 51,352 / 1262 | 64,356 / 2560 | 84,851 / 10,174 |
| 300 octagons | 1290 | 52,539 / 822 | 60,178 / 1186 (189 faces above 150 degrees) | 74,318 / 4301 (2949 faces above 150 degrees) |
| 300 16-gons | 0 (corners below 45 degrees) | 56,086 / 874 | unchanged | unchanged |
| 2000 squares | 8000 | 169,245 / 4410 | 255,845 / 16,296 | 384,741 / 73,879 |
| 2000 octagons | 8514 | 177,144 / 3143 | 227,598 / 11,256 | not finished (run stopped by its 170 s limit) |

Large plate (E5, `out/e5_bigplate.txt`), 198 x 148 mm, h = 0.988 mm:

| case | current | hex | 5 ODT | Triangle q30 | PythonCDT q25 | Gmsh frontal |
|---|---|---|---|---|---|---|
| 2 contacts | 444 ms, 30,503 V, 16.1-124.5 | 326 ms | 1742 ms | 57 ms, 33,053 V | 164 ms, 31,967 V | 220 ms |
| 400 contacts + 10,000 seeds | 385 ms, 39,420 V, 0.20-158.7, 5948 faces < 20 deg | 319 ms | 2304 ms | FAILED (mesh area 5.5e-1 against copper 2.9e-2) | 343 ms, 19.8-129.9 | 333 ms, 82 negative interior sums |
| 300 antipads, 70 contacts | 1030 ms, 48,362 V, 1198 faces < 10 deg, 149 interior sums below -1e-9 (roundoff, see section 3) | 563 ms | 4268 ms | 120 ms, 43,045 V | 221 ms, 40,986 V | 424 ms, 281 negative interior sums (size not recorded) |

One scipy Delaunay of the 30,000 lattice points alone took 490 ms on the same machine, i.e. about the whole
call: Qhull dominates the generator. The generator is 9 to 20 % of an adaptive analysis on the large plate
(section 3), so a faster mesher would shorten such a run by at most that.

### 5.5 E3: graded start meshes and adaptive passes (`e3_graded.py`, `e3_summary.py` -> `out/e3_*.pkl`, `out/e3_summary.txt`)

Every variant on four scales (1.0, 0.94, 0.88, 0.82) for the S configuration (port against a short, R and L)
and the O configuration (open, |Z11| over 100 kHz to 3 GHz and the resonance peaks), each in a forked child with
3 GB and 70 s. Error of R in % (mean of the four scales) / mean shift of the resonance peaks in % / vertices of
the power sheet. Variants: `u` shipped start mesh; `tri`, `tri20` Triangle q30/q20; `cdt25` PythonCDT q25; `gk`
rings of seeds around the contacts; `gc4` 8 points on 4 circles of radii h/2 ... h/16 around every re-entrant
corner of 45 degrees or more (kept if in the copper and more than 0.3 radius from the boundary); `gc6n16` 16
points on 6 circles; `trigc4`, `trigc6` Triangle with a size field at the corners only; `a1`..`a4` the shipped
loop with a fixed number of passes; `adaptive`, `fine` the shipped modes; `x_adaptive` = start mesh x followed
by the shipped mode `adaptive`.

| variant | neck | field | slot | L | sq (24 square voids) |
|---|---|---|---|---|---|
| u | -5.64 / 3.45 / 435 | -5.94 / 3.71 / 494 | -2.47 / 1.81 / 423 | -0.15 / 0.34 / 408 | -1.42 / 0.65 / 1664 |
| tri (q30) | -5.17 / 3.18 / 414 | -5.40 / 3.41 / 510 | -1.64 / 1.45 / 398 | -0.37 / 0.35 / 392 | -2.01 / 2.27 / 421 |
| cdt25 | -5.10 / 3.13 / 418 | -5.92 / 3.75 / 492 | -1.46 / 1.30 / 394 | -0.35 / 0.37 / 387 | not run |
| odt5 | -5.62 / 3.45 / 435 | -5.85 / 3.68 / 494 | -2.22 / 1.87 / 419 | -0.23 / 0.32 / 408 | not run |
| gk (contacts) | -5.83 / 3.45 / 476 | -6.04 / 3.71 / 646 | -3.06 / 1.81 / 467 | -0.78 / 0.34 / 444 | not run |
| gc4 | -1.52 / 0.87 / 591 | -1.64 / 0.91 / 687 | -1.15 / 0.61 / 487 | +0.03 / 0.13 / 457 | -1.15 / 0.33 / 3324 |
| gc6n16 | -1.17 / 0.66 / 684 | -1.43 / 0.78 / 748 | -1.11 / 0.58 / 586 | +0.05 / 0.12 / 540 | -1.67 / 0.21 / 4623 |
| trigc4 | -0.57 / 0.34 / 723 | -0.62 / 0.34 / 822 | -0.30 / 0.22 / 620 | -0.11 / 0.05 / 546 | -0.23 / 0.11 / 8954 |
| a2 | -2.90 / 1.74 / 672 | -3.05 / 1.85 / 759 | -0.80 / 0.57 / 656 | 0.00 / 0.13 / 639 | -0.57 / 0.35 / 2802 |
| a4 | -1.02 / 0.60 / 1152 | -1.08 / 0.63 / 1112 | -0.26 / 0.21 / 1076 | +0.02 / 0.05 / 1106 | -0.21 / 0.16 / 5052 |
| adaptive | -1.04 / 0.60 / 1152 (4.0 passes) | -1.09 / 0.63 / 1112 (4.0) | -0.32 / 0.21 / 1076 (4.0) | -0.03 / 0.13 / 682 (2.2) | -0.30 / 0.35 / 5052 (4.0) |
| gc4_adaptive | -0.45 / 0.08 / 866 (2.0) | -0.54 / 0.12 / 1014 (2.5) | -0.40 / 0.11 / 755 (2.0) | +0.03 / 0.06 / 696 (2.0) | -0.11 / 0.13 / 9760 (4.0) |
| fine | -0.10 / 0.05 / 3024 (7.8) | -0.25 / 0.08 / 1811 (7.0) | -0.08 / 0.04 / 2352 (7.0) | -0.02 / 0.05 / 1191 (4.2) | -0.10 / 0.08 / 8985 (6.0) |

References: `ref_corner` (Triangle q30, 17,100 to 42,650 vertices, graded to h/128 at the corners); a second,
coarser one (`ref_corner_b`) differs by -0.035 % (neck), -0.074 % (field), -0.015 % (slot), -0.008 % (L),
+0.008 % (sq). Uniform refinement of the shipped mesh on the neck board: the R error falls as N^-0.35 and is
still -1.6 % (peak shift 0.94 %) at 8806 vertices; on the slot board as N^-0.68.

| variant | plate (ref_tri) | web14 (ref_tri; add about -0.1 for the better reference) | holes (reference fine at the ports) |
|---|---|---|---|
| u | -0.08 / 0.09 / 406 | -0.48 / 0.69 / 2099 | -0.97 / 0.09 / 2250 |
| odt5 | -0.17 / 0.08 / 406 | -0.41 / 0.70 / 2107 | -0.95 / 0.08 / 2252 |
| tri (q30) | -0.04 / 0.08 / 384 | +0.13 / 0.01 / 3858 | -1.44 / 0.04 / 1414 |
| tri20 | -0.03 / 0.08 / 390 | -0.05 / 0.16 / 2458 | -1.46 / 0.02 / 1205 |
| cdt25 | +0.03 / 0.07 / 388 | +0.05 / 0.07 / 2919 | -1.55 / 0.04 / 1406 |
| bisection pre-pass q20 | not run | -0.08 / 0.01 / 4965 (702 ms per mesh) | -0.79 / 0.09 / 2596 |
| numpy circumcentre refinement dr20 | not run | -0.37 / 0.51 / 2388 | not run |
| gk (contacts) | -1.29 / 0.08 / 450 | -1.45 / 0.69 / 2138 | -1.80 / 0.08 / 2250 |
| a1 | +0.02 / 0.08 / 502 | -0.16 / 0.37 / 2480 | -0.63 / 0.07 / 2692 |
| a2 | +0.10 / 0.07 / 657 | +0.04 / 0.11 / 3062 | -0.19 / 0.07 / 3420 |
| adaptive | +0.06 / 0.08 / 616 (1.8 passes) | +0.08 / 0.07 / 5343 (4.0) | +0.04 / 0.07 / 6023 (4.0) |
| fine | +0.16 / 0.07 / 2288 (5.5) | +0.17 / 0.03 / 9799 (6.0) | +0.07 / 0.06 / 10,650 (6.0) |
| cdt25_adaptive | -0.03, faces of 0.0 and 180.0 degrees | -0.17 (range -0.90 ... +0.13), 0.0 and 180.0 degrees, 90th percentile of the \|Z11\| error 25 % | -0.15, 0.0 and 180.0 degrees |
| tri_adaptive | not run | 6 of 8 runs failed (out of memory, "Triangulation failed") | 8 of 8 failed (mesh area does not match) |

What E3 shows:

* At re-entrant corners the start mesh of every generator without a size field is equally wrong (-5.1 to -5.9 %
  on neck and field). A quality mesher does not help there; resolution does.
* Rings at the corners (`gc4`) cut the start-mesh error by 3.7 (neck), 3.6 (field) and 2.1 (slot) for 50 to
  190 more vertices on the four boards with 1 to 4 re-entrant corners. At equal vertex count on the neck board (about 600 V): uniform -4.7 %, one
  adaptive pass -3.9 %, two -2.6 %, `gc4` -1.4 to -1.5 %. On the board with 96 corners the same rule doubles
  the vertices for almost nothing (-1.42 -> -1.15 %), and the denser rings make the start-mesh R worse
  (-1.67 %, range -2.39 to -1.06 %); the corners there are 1.6 mm from the ports, inside the patch of the
  contact rule.
* Refinement around the contacts (`gk`, and Triangle with a size field at contacts, -0.84 to -0.95 % on plate
  and web14) lowers R on every board, down to -2.9 % at coarse scales.
* Thin webs: the shipped start mesh is 0.5 to 0.6 % low in R and 0.7 % off in the peaks and does NOT improve
  under uniform refinement (1872 -> 9802 vertices: -0.16 to -0.73 % without trend). Two adaptive passes repair
  it (3062 V), as does a Delaunay-refinement start mesh (Triangle q20: 2458 V).
* Holes board: all start meshes are 1.0 to 1.5 % low; the adaptive loop converges (R after 1, 2, 3, 4 passes
  +0.35, +0.79, +0.97, +1.05 % against `ref_tri`, mode `fine` +1.06 %) onto the reference that is fine around
  the ports (+0.985 %).
* The pass counts in the tables are those of the S runs. The O runs, from which the peak shifts come, can stop
  earlier (sq board: the O runs of mode `adaptive` stop after 2 passes, hence the same 0.35 % as `a2`).

### 5.6 E6: polygons for the resolved antipads (`e6_circles.py` -> `out/e6_circles.txt`)

A copy of `perforate` with the polygon of the resolved circles changed (the copy reproduces the shipped result
bit for bit when unchanged). Holes board, mean over the scales 0.5, 0.45, 0.25. Reference: 64-gon of equal
area, same model.

| polygon | polygon / circle area | R | L at 1 MHz | L at 100 MHz | vertices at scale 1 |
|---|---|---|---|---|---|
| 16-gon inscribed (v0.4.0) | 0.9745 | -1.018 % | -0.668 % | -0.682 % | 2175 |
| 16-gon of equal area (radius x 1.0130) | 1.0000 | -0.182 % | -0.119 % | -0.122 % | 2175 |
| 32-gon inscribed | 0.9936 | -0.200 % | -0.131 % | -0.134 % | 2655 |
| 32-gon of equal area | 1.0000 | -0.023 % | -0.015 % | -0.015 % | 2655 |
| 64-gon inscribed | 0.9984 | -0.033 % | -0.021 % | -0.022 % | 3615 |

The equal-area radius is r sqrt(2 pi / (n sin(2 pi / n))) (own arithmetic; 1.0130 for n = 16). A first-order
lattice estimate, sigma_eff/sigma = (1 - f)/(1 + f) with hole fraction f = 0.307, gives -1.73 % for the sheet
resistance of an infinite array from the same area deficit; the board has only 30 antipads around the ports.
The bias is systematic (always the same sign) and grows with the density of resolved antipads.

### 5.7 E8: where the thin-web error sits (`e8_webs.py` -> `out/e8_attrib.txt`, `out/e8_web14.pkl`)

web14, a 45 um lattice of seeds added in one region at a time. Start mesh -0.620 % (2043 V). Seeds in the 17
webs: +0.230 % (3602 V). In the two edge webs, where the faces above 150 degrees are: +0.009 %. In a 0.3 mm
margin around the holes: +0.074 % (6057 V). All three: +0.301 % (7835 V; faces above 150 degrees 18 -> 57).
Around the contacts (h/4 within 2 mm): -0.326 %. At scale 0.88 the same pattern (+0.193, +0.002, +0.070,
+0.252, -0.355). The error is under-resolution inside the webs, not the shape of the sliver faces.

A numpy Delaunay-refinement prototype (`dr.py`: circumcentres of faces below 15/20/25 degrees fed back as
seeds, 12 rounds; self-check on a disc passes, 2.7 -> 20.0 degrees): R error 0.40 / 0.37 / 0.28 % against 0.48,
peak shift 0.58 / 0.51 / 0.32 % against 0.69, angles still 0.5 to 176.7 degrees because the boundary segments
are not split. Not worth it.

### 5.8 E9: the shipped modes, and references that are fine locally (`e9_modes.py` -> `out/e9_modes.txt`, `out/e9_local_*.txt`, `out/e9_webs_*.txt`)

Shipped generator, shipped modes, nominal scale. R error / peak shift in % against `ref_corner` where it exists
(L, slot, neck, field), else `ref_tri`:

| board | uniform (v0.3.0 mesh and contact rule) | adaptive | fine |
|---|---|---|---|
| plate | +0.01 / 0.11 (330 V) | +0.07 / 0.09 (535 V, 2 passes) | +0.29 / 0.09 (2668 V, 7 passes) |
| L | -2.27 / 0.37 | +0.02 / 0.11 (710 V, 3) | -0.04 / 0.04 (1016 V, 4) |
| slot | -6.05 / 2.04 | -0.62 / 0.28 (879 V, 4) | -0.29 / 0.04 (1842 V, 7) |
| neck | -6.77 / 3.52 | -1.25 / 0.71 (940 V, 4) | -0.12 / 0.05 (2744 V, 8) |
| field | -6.10 / 3.80 | -1.35 / 0.78 (904 V, 4) | -0.31 / 0.09 (1590 V, 7) |
| web14 | -5.13 / 0.60 | +0.04 / 0.12 (5101 V, 4) | +0.16 / 0.06 (9366 V, 6) |
| web30 | -3.18 / 0.13 | -0.04 / 0.07 (3786 V, 3) | +0.12 / 0.05 (8824 V, 6) |
| holes (against `ref_tri`, which is 1.0 % low) | +11.84 / 0.13 | +1.04 / 0.07 (5740 V, 4) | +0.99 / 0.06 (10,276 V, 6) |

Mode `uniform` is far from the fine-mesh values of the v0.4.0 model on every board but the plate. It uses the
v0.3.0 mesh and contact rule (`api.py:131`); why it is 12 % high on the holes board was not investigated here.

References that are fine only locally (Triangle q30, base scale 0.3 or 0.16), R against `ref_tri`:

| board | fine around the contacts | fine along the hole boundaries |
|---|---|---|
| plate | -0.078 % (100 um within 1 mm), -0.069 % (60 um), -0.079 % (40 um), -0.035 % (40 um within 2 mm, 37,261 V), -0.030 % (same on base 0.16) | no holes |
| holes | +0.221 % (100 um), +0.616 % (60 um), +0.725 % (40 um within 1 mm), +0.987 % (40 um within 2 mm, 31,930 V), +0.982 % (same on base 0.16, 41,741 V) | +0.875 % (60 um within 0.25 mm), +0.993 % (40 um), +1.074 % (28 um, 39,336 V), +1.077 % (28 um within 0.5 mm), +1.094 % (base 0.16, 50,135 V) |
| web14 | not run | +0.060 % (60 um), +0.086 % (40 um), +0.097 % (28 um, 38,938 V), +0.097 % (within 0.5 mm), +0.080 % (base 0.16) |

### 5.9 What E9 says about the references

* Holes board: the uniform 35,000-vertex reference has two elements across the 0.3 mm webs around the ports and
  is about 1.0 to 1.1 % low. The adaptive loop ends at +1.02 to +1.06 % above it, i.e. on the locally fine
  references. The successive values still rise slowly with refinement (+0.99, +1.07 %), so the true value of
  the model may be another 0.1 % higher.
* Corner boards: the uniform references are 0.78 % (neck), 0.63 % (field), 0.06 % (slot) below the
  corner-graded ones.
* web14: the uniform reference is 0.10 % low.
* Plate: Triangle references that are fine around the contacts lie 0.03 to 0.08 % BELOW the uniform reference,
  while the shipped loop drifts upwards with every pass: +0.02, +0.10, +0.12, +0.18 % after 1 to 4 passes and
  +0.16 to +0.29 % in mode `fine`. The two families of fine meshes therefore disagree by 0.2 to 0.35 % on the
  simplest board. Which is right is open: there is no analytic value for R with this contact model here. The
  contact rule is the likely place (section 7).

### 5.10 E10: graded rings at the corners that the loop marks (`e10_marked.py` -> `out/e10_*.pkl`, `out/e10.log`)

The shipped loop is kept. In addition, every boundary vertex whose face angles sum to more than 225 degrees
(a re-entrant corner of 45 degrees or more; no polygon is needed) and that touches a marked face receives 8
points per full circle, in the directions that lie in the copper, on 3 circles of radii rho/2, rho/4, rho/8,
where rho is the smallest height of an incident face above the corner (so all points are inside the incident
faces) and radii below the existing floor of 20 um are skipped. `reduce.refine` is replaced at run time; the
private copy is not edited. Self-check (`e10_marked.py check`): L shape, 18 points, all in the copper, none at
a convex corner, none without a marked face. 192 pipeline runs, 0 failures.

R error % / peak shift % / vertices / passes / total seconds (mean of 4 scales):

| board | adaptive (shipped) | adaptive + marked rings | fine (shipped) | fine + marked rings |
|---|---|---|---|---|
| neck | -1.04 / 0.60 / 1152 / 4.0 / 0.69 | -0.25 / 0.09 / 1292 / 3.5 / 0.55 | -0.10 / 0.05 / 3024 / 7.8 / 1.76 | -0.12 / 0.04 / 1848 / 5.0 / 0.77 |
| field | -1.09 / 0.63 / 1112 / 4.0 / 0.44 | -0.44 / 0.13 / 1212 / 3.0 / 0.53 | -0.25 / 0.08 / 1811 / 7.0 / 0.85 | -0.23 / 0.07 / 1628 / 4.8 / 0.72 |
| slot | -0.32 / 0.21 / 1076 / 4.0 / 0.62 | -0.27 / 0.09 / 1097 / 3.2 / 0.39 | -0.08 / 0.04 / 2352 / 7.0 / 1.15 | -0.10 / 0.04 / 1873 / 5.2 / 0.76 |
| L | -0.03 / 0.13 / 682 / 2.2 / 0.21 | +0.04 / 0.05 / 774 / 2.2 / 0.26 | -0.02 / 0.05 / 1191 / 4.2 / 0.36 | +0.01 / 0.03 / 1203 / 3.8 / 0.48 |
| sq (96 corners) | -0.30 / 0.35 / 5052 / 4.0 / 1.31 | -0.13 / 0.08 / 9014 / 4.0 / 3.01 | -0.10 / 0.08 / 8985 / 6.0 / 2.70 | -0.10 / 0.06 / 9718 / 4.2 / 3.86 |
| plate, web14, holes | | identical to shipped: same vertices, same R to every printed digit | | identical |

With two fixed passes (`mk_a2`): neck -0.68 % at 929 V against -2.90 % at 672 V (two shipped passes) and
-1.02 % at 1152 V (four); field -0.75 % at 1019 V against -3.05 % at 759 V.

What it shows: on the boards where mode `adaptive` stops at its pass limit with the corner unresolved, the
rings remove most of the remaining error at almost the same vertex count and end the loop earlier; mode `fine`
reaches the same accuracy with 10 to 40 % fewer vertices and about 2 to 3 fewer passes on neck, field and slot. On the
many-corner board the loop marks nearly all corners (the marking takes at least 20 % of the faces), so mode
`adaptive` costs 1.8 times the vertices and lands on the accuracy of mode `fine` at about the cost of `fine`.
Largest angles rise (up to 167 degrees against 147) without a visible penalty.

Limits of this evidence: five synthetic boards with axis-parallel corners; same-model references; corners of
other angles, curved concave outlines and real boards were not run; the 49 awkward outlines were not run
through the loop with the rings.

## 6. Verdict per candidate

| candidate | verdict | basis |
|---|---|---|
| (a) current generator | keep | most robust (5.4); Delaunay in the interior; its errors are errors of resolution |
| (b) hexagonal lattice | no improvement | E1: first-mode error 27 % smaller at equal vertices, but both are below 0.03 %; E2: no gain on any board; same cost |
| (c) ODT smoothing | no improvement | E1, E2, E3: inside the scatter except 0.1 % on the plain plate at level A; 3 to 4 times the generator time |
| (c) Lloyd smoothing | no improvement | same; 7 to 12 times the generator time |
| (d) CDT + Ruppert (Triangle), research only | marginal, not usable | better start mesh on thin webs only (E2, E3); nothing at corners; fails with adaptive seeds and on touching holes; licence forbids bundling |
| (d') PythonCDT (MPL-2.0) | marginal | the only bundlable mesher; same gain on webs, one outlier of 0.64 %; "Duplicate vertex" on touching holes; faces of 0 and 180 degrees with adaptive seeds; a new compiled dependency |
| (d'') shapely 2.2 `constrained_delaunay_triangles` | no improvement | no Steiner points (source read); would only replace a boundary recovery that did not fail once; not run in the pipeline |
| (e) Gmsh, research only | no improvement | E1 like the others; E2 worse on web14 and holes at the shipped scale; NaN on touching holes; GPL |
| external packages not run (CGAL Mesh_2, pygalmesh, MeshPy, DistMesh, dmsh, optimesh) | unknown, not usable | licences (GPL, AGPL parts, proprietary); ideas covered by (c), (d) |
| (f1) graded size at CONTACTS | worse | R lower on every board run, by 0.1 to 1.2 percentage points (E3 `gk`, E8a) [corrected 2027-01-02] |
| (f2) rings at ALL re-entrant corners in the start mesh | promising, needs a budget | 3 to 4 times smaller start-mesh error on four boards; doubles the vertices for little on a 96-corner board and can lower R near ports; 3.7 times (8 points x 4 rings) to 17 times (16 x 6) the generator time with 8000 corners |
| (f3) rings at the re-entrant corners the adaptive loop MARKS | confirmed improvement (same-model reference, synthetic boards) | E10 |
| bisection pre-pass for angle quality | worse | 2.4 times the vertices and 17 times the generator time for the gain of one adaptive pass; two hangs (5.4) |
| numpy circumcentre refinement | marginal | 5.7 |
| equal-area polygons in `perforate` | confirmed improvement (same model, finer polygon) | E6 |
| the shipped adaptive loop = the owner's progressive refinement | already there, works | E9: -1.35 ... +0.07 % (adaptive), -0.31 ... +0.29 % (fine) against -6.8 ... +11.8 % (uniform) |

## 7. Findings for other tracks

1. Contact rule and local refinement (track of the contact rule): refining around a contact lowers R by 0.8
   to 2.9 % (`gk`, E3), and the adaptive loop drifts R upwards by 0.2 to 0.3 % on the plain plate relative to
   Triangle meshes, including ones that are fine around the contacts (5.9). Corner rings 1.6 mm from a port
   lowered R on the 96-corner board. The rule works on a patch of three vertex rings (`mesh.py:120-271`), so its
   result depends on the mesh inside that patch. Decisive check: an analytic DC value for two lands on a
   rectangle (image series with the same land model) against both mesh families.
2. Mode `uniform` (v0.3.0 mesh and contact rule) is 2.3 to 6.8 % low on L, slot, neck, field and web boards and
   11.8 % high on the holes board against the fine-mesh values of the v0.4.0 model (5.8).
3. Uniform fine meshes are not safe references: 0.6 to 1.1 % low on neck, field and holes (5.9). Any
   convergence study by uniform refinement inherits this.
4. The cap of 30,000 lattice points per outline breaks the wavelength/36 rule on a 198 x 148 mm plane at 6 GHz
   (0.988 instead of 0.694 mm); the program warns. Not examined further here.
5. Inscribed 16-gons in `perforate` (E6).

## 8. Incident, negative results, what was not done

* Incident: feeding the seeds of the adaptive loop to Triangle q30 (`tri_adaptive`) made my process grow to
  about 10.5 GB twice; the kernel's memory limit killed it (exit 137). I stopped a third instance at 5.4 GB.
  This exceeded the 2 GB guideline of the shared machine. Since then every pipeline run of this track is a
  forked child with a 3 GB address-space limit, a 70 s limit and its own alarm (`e3_graded.guarded`). Only my
  own processes were stopped.
* An earlier attempt at this task had left `lib.py`, `boards.py`, E1, E2 and a first E3 whose reference was
  graded at the contacts too. I kept its scripts, re-ran what depended on that reference and added corner-only
  references. No step of the earlier attempt was repeated outside `R/`.
* Not done: primary papers (hosts not allowed by the container's network settings; adding
  `people.eecs.berkeley.edu` and `arxiv.org` there would allow it). Real boards, PowerSI, measurements and the
  GPU path: none here; these belong in the offline verification document for Codex (see below). An analytic DC
  reference with the land model. web30 through E3 and E10. E10 on oblique and curved concave corners and on the
  awkward outlines. A budget rule for (f2). `e8_webs.py robust`. The last row of the void-cost table. A
  Windows/PyInstaller trial of PythonCDT.

## 9. If something is implemented (not done here)

* (f3): in `adapt.refine` (`adapt.py:106-116`), after `bisect`, add the ring points of `e10_marked.corner_rings`
  to the seeds of the same sheet. Suggested checks: the three boards above within the tolerances seen here;
  plate, web14, holes bit-identical; a board with an oblique re-entrant corner (the prototype uses 8 fixed
  directions; points at equal angles across the copper sector would keep them off the two edges); the 49
  awkward outlines through two passes; vertex budget on a sheet with thousands of rectangular voids.
* `perforate`: `buffer(radius * sqrt(2 pi / (16 sin(2 pi / 16))), quad_segs=4)` at `apertures.py:30`. It shifts
  R and L of every board with resolved antipads by up to about +1 % and +0.7 %, so regression baselines move.
* Checks that need the real board files or a field solver go to the offline document for Codex
  (`docs/offline-verification.md`, `tests/real_boards.py`), and are NOT verified by this track.

## 10. Files

Scripts (`R/`): `lib.py` (generators, quality, `analyze`), `boards.py`, `q1_quality.py`, `q1b_more.py`,
`e1_eigen.py`, `e2_pipeline.py`, `e2_report.py`, `e3_graded.py`, `e3_report.py`, `e3_summary.py`,
`e4_robust.py`, `e4b_rings.py`, `e5_bigplate.py`, `e6_circles.py`, `e7_angles.py`, `e8_webs.py`, `dr.py`,
`e9_modes.py`, `e10_marked.py`, `ring_check.py`, drivers `run_*.sh`. Outputs (`R/out/`): `q1_quality.txt`, `q1b_passes.txt`,
`q1b_big3.txt`, `q1b_big6.txt`, `e1_eigen.txt`, `e2_*.pkl`, `e3_*.pkl`, `e3_*.log`, `e3_summary.txt`,
`e3_report_all.txt`, `e4_cases.txt`, `e4_fuzz0.txt`, `e4_fuzz1.txt`, `e4b_cases.txt`, `e4b_fuzz0.txt`,
`e4b_voids.txt`, `e5_bigplate.txt`, `e6_circles.txt`, `e7_angles.txt`, `e8_attrib.txt`, `e8_web14.pkl`,
`e9_modes.txt`, `e9_local_plate.txt`, `e9_local_holes.txt`, `e9_webs_web14.txt`, `e9_webs_holes.txt`,
`e10_*.pkl`, `e10.log`, `e3_driver.log`. Sources read: `R/dl/`, `R/dl2/`.

## 11. Facts worth keeping, and where each was learned

* Shewchuk's Triangle may not be distributed inside a commercial product without an arrangement with the author
  (licence text in `triangle.c`, lines 24-35, read by this track). The Python packages `triangle` and MeshPy
  embed that file.
* dmsh and optimesh are proprietary-licensed in their current releases (PyPI metadata read by this track).
* PythonCDT (MPL-2.0, Windows wheels) is the only bundlable constrained-Delaunay mesher with refinement that was
  found; it raises "Duplicate vertex" on touching holes (E4 of this track).
* shapely 2.2 `constrained_delaunay_triangles` adds no Steiner points (shapely and GEOS source read here).
* `people.eecs.berkeley.edu` and `arxiv.org` were not reachable from the research container, so
  the primary meshing papers could not be opened; github.com, raw.githubusercontent.com and pypi.org are.
* Timings on the shared machine differ by up to a factor of 2 between identical runs (this track, E10 against
  E3 on the holes board).
* The refinement seeds of the adaptive loop must not be given to Triangle q30 without a memory limit (10 GB,
  this track).
