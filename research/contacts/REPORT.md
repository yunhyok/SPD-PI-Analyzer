# Track "contacts": how vias and pins (lands) enter the sheet mesh

Research only. Nothing under <repo> was edited by this track (HEAD ffd08a5; `git status` shows one
untracked file, docs/method-research.md, which appeared during this run and is not from this track).
Folder: research/contacts (scripts `*.py`, outputs `out/*.txt`).
All runs: `.venv/bin/python`, one thread, `PYTHONDONTWRITEBYTECODE=1`, each under 80 s.
An earlier attempt at this task was interrupted after the experiments t00..t80; its outputs were re-read, four of them
re-run and found identical (`out/recheck_*.txt`). New in this attempt: fineref.py, t05, t06, t46, t47, t62, t63, t64,
t81, t90, the array ratios 3.2 and 6.5, and the source check.

Units. The sheet model is a unit-conductance Laplace problem; every sheet branch carries 1/(r skin + j w ell) per square,
so an error "in squares" is the same geometric error for loop resistance and loop inductance of the sheet. Unit-level
errors below are in 1e-3 sq (and % of the quantity named). Port-level errors are in % of the port value (R at 100 kHz,
L at 200 MHz). Lands: radius a = 100 um unless stated; h = first mesh pitch; g = distance of the land centre to an edge
in radii; d = centre distance of two lands in radii; p = array pitch.

## 1. Short answer

1. Keep the v0.4.0 rule. For an isolated land it is within 0.00075 sq (0.08 %) for h/a = 0.7..20, for a land at one
   straight edge (g = 0.5..3) within 0.0074 sq (0.46 %). At port level on the demo board it agrees with explicitly
   meshed lands to 0.03 % and with resolved lands to about 0.1 %.
2. Its weak cases are real and refinement does not remove them: the rule converges to "point sources plus one mirror
   image". What is missing is the polarisation of an equipotential land by its own images and by neighbouring lands
   (first order: dZ_ii = -sum_k 2 pi a_k^2 |E_k|^2). Converged bias: corner +0.010..+0.078 sq (+0.4..+2.8 %),
   pair loop +1..+28 % (d = 10..2.5), a lone land in a 5 x 5 array +1.5 % (p/a = 10) .. +15 % (p/a = 3.2),
   one pair inside an array up to +0.22 sq. On the first mesh (h = 20 a) a corner land is 1.6..10 % LOW and copper
   3 to 6 radii wide 7..13 % LOW, so on coarse meshes the sign is the opposite.
3. One small change is confirmed: merge lands whose circles overlap (today only lands that share a mesh vertex are
   merged). Unit level: error of the pair +0.048..+0.070 sq -> +0.005..+0.016 (equal-area radius) or -0.0005 (capacity
   radius), spurious loop between the two lands 0.12..0.49 sq -> 0. Pipeline: port error +2.18 % -> +0.51 % (R),
   +2.37 % -> +0.57 % (L); a board without overlapping lands unchanged in every digit printed. About 5 lines.
4. Explicitly meshed lands are not a replacement: on the first mesh they are 6.5..10 % low at port level (R), and need
   7 passes and 3 times the cells to end within 1.1 % of resolved lands. With wells() kept on top (b2) they are
   the best variant in "fine" mode (all boards within 0.66 %) but worse than the current rule on the first mesh.
5. A cluster rule with analytic polarisation is accurate at unit level (all weak cases within 0.003 sq, against a
   reference confirmed by an independent P2 computation) and, new in this run, can be put into the stiffness so that the
   matrix only gains stiffness (section 6). It is not implemented in the pipeline, costs a dense block per cluster, and
   its datum on a floating sheet is an open design point. Promising, not ready.
6. Port-level size of the whole issue on the synthetic boards: 0.1..2.3 % (dense via field at 3 radii pitch: +1.5 % R,
   +1.4 % L in fine mode, -1.3 % / -2.3 % in adaptive mode where mesh error of the other sign dominates). No real board
   is in this container, so how common the weak cases are on a real dense board is NOT measured (section 9).

## 2. Current method (read in pi_analyzer)

| aspect | code | what it does |
|:---|:---|:---|
| land radius | geometry.py:366-369, 386; mesh.py planar `graph.drills.get(node, 40e-6)` | via end on a plane layer: max(barrel outer radius, pad half-size on that layer); plane crossed in between: barrel outer radius; other contacts 40 um |
| mesh around a land | mesh.py:21-117 `triangulate(..., clear = 1.25 * lands)` | the pin is one vertex; no other free vertex inside 1.25 radii; no ring of vertices on the land circle |
| tie | mesh.py:368-373 | every vertex within the land radius of the pin is tied to it |
| grouping | mesh.py:380-393 | lands that share a vertex (tie root) become one hub with the radius of the disc of the union's area |
| self term | mesh.py:120-271 `wells` | three-ring patch per land; outer ring held at -ln(r/a)/(2 pi) plus ONE mirror image in the nearest copper edge, image distance fitted (`reach = sqrt(reach^2 + a (a + min(reach, a)))`, line 166); positive correction -> series squares; negative -> rank-1 term K + beta k k^T with the surplus capped at 0.9/W (lines 257-270) so that K stays positive definite; the patch stops at the first ring that touches another edge or land |
| refinement | mesh.py:198-199, 402 `covered` | cells of the patch are exempt from the refinement indicator |
| uniform mode | mesh.py:375-378 | v0.3.0 rule log(max(1, 0.35 sqrt(mass/pi)/land))/(2 pi) |
| documented residuals | docs/adaptive-mesh.md section 09 | corner +0.08/+0.055/+0.03/+0.011 sq at g = 1.25/1.5/2/3; pair +0.094/+0.044/+0.020/+0.013/+0.007 sq at d = 2.5/3/4/5/7; overlapping lands loop R 27 % high |

This run reproduces the documented residuals (section 4). Not in the document: the coarse-mesh sign change in corners
and narrow copper, the array numbers, and the fact that refinement converges to the point-source limit.

## 3. References used for the experiments

* `exact.py` (earlier attempt): mesh-free solution with every land an equipotential disc: logarithms, mirror / Kelvin
  images and multipoles fitted by collocation on the rims. Self-test against closed forms (`out/exact_selftest.txt`):
  eccentric disc in a grounded disc acosh((R^2 + a^2 - c^2)/(2 a R))/(2 pi) to 1e-12; two equal discs acosh(d/2a)/pi to
  1e-11.
* `fineref.py` (new, independent of exact.py and of the repository): P2 elements (scikit-fem 13.1.0) on graded Shewchuk
  Triangle meshes, lands cut out as equal-area polygons at one potential, Z = G^-1. Research use only (Triangle is not
  free for commercial use; neither package is proposed for the product).
* Cross-check `t05_check_exact.py` -> `out/t05_check_exact.txt`: 35 quantities (single land at three offsets, pairs
  d = 2.5 and 4, corner g = 1.25/1.5/3, edge g = 1.25/2, 5 x 5 arrays p/a = 3.2 and 4 (alone, loop, common, corner land,
  far loop), union of two overlapping discs d = 1.2/1.5/1.8, strips 3 a and 6 a wide, pair at an edge and in a corner):
  largest |exact.py - fineref| = 1.4e-5 sq; the land that crosses an edge (closed form used in t10) 3.5e-5 sq.
  The first run had a bug in my own script (rim facets selected with 0.98 R also caught the ends of the straight
  edges: -4.4e-4 sq on corner cases, kept as `out/t05_check_exact_first_run_rim098.txt`); fixed to 0.9995 R.
* Union of two overlapping discs of unequal radii (`t06_union_unequal.py`): cap = pi c / (t sin(pi s1 / t)),
  t = s1 + s2, c = a1 sin s1, cos s1 = (d^2 + a1^2 - a2^2)/(2 d a1) (Moebius map to a wedge, power map to a half
  plane; my derivation). Against fineref in five cases: |difference| <= 5.1e-6 sq. My first formula lacked the sine
  factor and was wrong by 0.02..0.07 sq (`out/t06_union_unequal_wrong_formula.txt`).
* Pipeline reference: `api.analyze` with every land resolved by 48 tied vertices per ring, graded by 13 %, wells() off.
  It shares the 2.5D model and the solver with the candidates, and it is the fine limit of the explicit-land
  candidates b1/b2, so for those it measures convergence, not model truth.

## 4. The current rule on the weak cases (unit level, reference exact.py)

`t10_baseline.py`, `t40_array.py`, `t50_strip_overlap.py`. "adaptive" = the program's own loop (tolerance 0.02, 4 passes)
from h = 20 a, "fine" = 0.005, 8 passes. "point limit" = point sources with all images, no mesh.

| case | reference | h = 20 a | h = 5 a | h = 2 a | adaptive | fine | point limit |
|:---|---:|---:|---:|---:|---:|---:|---:|
| isolated, h/a 0.7..20 | - | -0.75..+0.46 on all meshes | | | | | 0 |
| edge g = 0.5..3 | 1.45..1.60 | within 7.4 (0.46 %) on all meshes | | | | | +33..+0.4 for g = 1.0005..10 |
| corner g = 1.25 | 2.798 | -279 (-10.0 %) | +50 | +51 | +62 | +78 (+2.8 %) | +82 |
| corner g = 1.5 | 2.731 | -216 (-7.9 %) | +26 | +42 | +21 | +55 | +62 |
| corner g = 2 | 2.617 | -128 | +15 | +29 | +16 | +24 | +39 |
| corner g = 3 | 2.444 | -39 | +3 | +26 | -8 | +10 | +19 |
| pair loop d = 2.5 | 0.2206 | +291 | | +83 | +121 | +63 (+28 %) | +71 |
| pair loop d = 3 | 0.3063 | +233 | | +51 | +51 | +43 (+14 %) | +43 |
| pair loop d = 4 | 0.4192 | +154 | | +15 | +52 | +25 (+5.9 %) | +22 |
| pair loop d = 5 / 7 / 10 | 0.499 / 0.613 / 0.729 | +106 / +50 / +12 | | +13 / +7 / +4 | +60 / +55 / +9 | +12 / +6 / +8 | +14 / +7 / +3 |
| one land of a pair, d = 2.5..10 | 0.81..0.84 | +29..+1.4 on every mesh (+3.6 % at d = 2.5) | | | | | same |
| overlap d = 1.2 / 1.5 / 1.8, alone | 0.791 / 0.782 / 0.773 | +48 / +58 / +66 | | | | +25 / +46 / +59 | |
| overlap, spurious loop | 0 | +455 / +469 / +482 | | | | +117 / +168 / +218 | |
| array 5x5 p/a = 3.2, alone | 0.7248 | +77 | +111 | +115 | +110 | +112 (+15 %) | +115 |
| same, loop to the neighbour | 0.2961 | +81 | +89 | +72 | +64 | +64 (+22 %) | +74 |
| same, all lands together | 0.4993 | -16 | +5 | +6 | +2 | +3 (+0.7 %) | +5 |
| same, worst loop of any two lands | | 214 | 220 | 220 | 217 | 218 | 221 |
| array p/a = 4, alone / loop / common | 0.761 / 0.392 / 0.469 | +51 / +47 / -11 | +77 / +60 / +4 | +80 / +46 / +5 | +75 / +51 / +1 | +76 / +50 / +1; worst loop 141 | +79 / +49 / +4; 144 |
| array p/a = 6.5, alone / loop / common | 0.807 / 0.576 / 0.399 | +18 / +9 / -4 | +32 / +24 / +2 | +33 / +16 / +3 | +29 / +9 / 0 | +30 / +16 / +1; worst 55 | +32 / +19 / +2; 56 |
| array p/a = 10, alone / loop / common | 0.826 / 0.724 / 0.337 | +8 / +18 / -1 | +15 / +6 / +1 | +14 / +6 / +2 | +12 / +13 / -1 | +12 / +5 / 0; worst 23 | +14 / +8 / +1; 24 |
| strip 3 a wide, lands 30 a apart | 9.489 | -1211 (-12.8 %) | | +330 | | +258 (+2.7 %) | |
| strip 4 a / 6 a / 6 a off-centre | 7.187 / 4.904 / 4.997 | -797 / -414 / -348 | | +156 / +100 / +82 | | +189 / +91 / +81 (+2.6 / +1.8 / +1.6 %) | |

Reading: (i) the "alone" error of a land is nearly the same on every mesh finer than the first and equals the point
limit: it is a model error, not a discretisation error; (ii) the quantity that a port with all pins of an array tied
together sees ("common") is within 1.2 % after the first mesh (-3.2 % on it), the single-pin quantities are not;
(iii) in corners and narrow copper the first mesh errs by up to -10 % / -13 % because the patch of wells() stops at
the second edge.

## 5. Candidates at unit level

Scripts `t20_rings.py`, `t30_cluster.py` + `cluster.py`, `t35_dipole.py`, `t40_array.py`, `t50_strip_overlap.py`,
`t80_dipole_formula.py`, `t81_dipole_images.py` (new). Errors in 1e-3 sq against exact.py.

| id | what | corner g = 1.25..3 | pair loop d = 2.5..5 | array 5x5 p/a = 3.2 (alone; worst loop) | cost |
|:---|:---|:---|:---|:---|:---|
| a | v0.4.0 | -279..+78 | +291..+12 (20 a), +63..+12 (fine) | +77..+115; 214..220 | 0 vertices; 0.05..0.2 ms per land (`t90`) |
| b1 | ring of n = 8 tied vertices, no rule | -452..-305 (20 a); -6..+16 (fine) | alone -209..-224 (20 a) | not run in t40 | +5..+12 vertices per land (+7..+24 with one graded ring, +13..+36 with two) |
| b2 | ring + wells() | -375..-104 (20 a); -47..-13 (adaptive); -43..+1 (fine) | d = 2.5: +68 / +47 / +31 / +0.8 at 20 / 10 / 5 / 2 a; +10 / +6 adaptive / fine | -54..-16 (meshes), -3.3 / +0.4 (adaptive / fine); 87..42, 4.0 / 6.9 | +8 vertices per land; 1633 / 2069 vertices after adaptive / fine against 1086 / 1382 |
| c1 | per-land self term from the full local model | -0.9..+3.2 (one value +10.5) | alone -0.4..+1.5, loop NOT fixed: +232 / +101 / +34 / +1.6 | - | as a |
| c2 | joint patch, point sources with all images | +81 / +61 / +38 / +18 on every mesh | +71 / +43 / +22 / +14 on every mesh | +115; 221 on every mesh | 13 ms per 25 lands |
| c3 | joint patch, equipotential discs (multipoles) | -1.7..+3.2 | +0.1..+2.2 (h >= 5 a), +3.5..+7.3 (2 a) | +0.0..+0.9; 3.5 / 15.5 / 34.7 / 75.0 at 20 / 10 / 5 / 2 a | 107 ms per 25 lands |
| c4 | c2 + analytic polarisation matrix (multipoles) | as c1 | <= 1.0 | +0.0..+0.6; 0.5..0.9 | 75 ms per 25 lands; 4.4..4.9 s per 100 lands |
| c5 | analytic part by closed-form dipoles with images (no mesh part tested) | +0.51 / +0.12 / +0.02 / +0.01 | plane: alone +3.1 / +1.2 / +0.3 / +0.1, loop +10.4 / +3.6 / +0.9 / +0.3 | +3.9; loop +5.9 (p/a = 4: +1.6 / +2.5; 6.5: +0.2 / +0.4) | 2N x 2N solve: 13 ms (100 lands), 0.68 s (400), 10.4 s (1024) without truncation |
| c7 | rank-2 dipole stiffness term per land (always PSD) | -302..-47; fine -31..+5 | d = 2.5: +84 (5 a), +50 (2 a), fine +17 | +2..+20, -6 / -9 adaptive / fine; 154..49, 43 / 39 | 19 ms per 25 lands; worst error of an isolated land rises 0.78 -> 4.61 |
| m | merge lands whose circles overlap | - | overlap d = 1.2..1.95: alone -0.2..-0.5 (capacity radius) or +5.3..+16.2 (equal-area radius), loop 0; v0.4.0: +48..+70, loop up to 488 | - | 5 lines |

More rows. p/a = 4: b2 alone -52..-16, adaptive -4.2, fine -1.1; worst loop 105..47, 8.7 / 2.2; c4 <= 1.0.
p/a = 6.5: b2 alone -43..-8, -5.2 / -1.7; worst 87..17, 11.9 / 3.8; c4 <= 1.7. p/a = 10: b2 alone -30..-3, -7.3 / -2.7;
worst 70..7, 25.9 / 6.7; c4 <= 2.6. b2 with a second graded ring is not better (p/a = 3.2: alone -23 after refinement,
worst loop 45..49). Strips (fine, 8 passes): a +258 / +189 / +91 / +81, b1 +0.4 / +5.2 / +0.4 / -5.7 (160..256
vertices), b2 -28 / -10.5 / -8.7 / +1.6.
c5 at an edge (g = 1.1..5): +1.4..+0.01 (the repository's fitted image distance: within 1.2 for g > 1);
pair d = 2.5 / 3 / 4 at g = 1.5 from an edge or in a corner: alone +1.3..+7.2, loop +4.6..+18.1 (uncorrected point
model: alone 42..190, loop 69..165). The first-order formula alone is not enough in arrays and corners
(error -12..-39 for arrays p/a <= 4, -32 for the corner at g = 1.25); the self-consistent dipole solve is.

## 6. Can a cluster correction be realised without losing positive definiteness

The correction is a small dense matrix dZ on the lands of a cluster. Stamping it is exact (Woodbury); the question is
definiteness. K' = K + K_L B K_L^T with B = -(I + N K_LL)^-1 N is positive definite iff -N < K_LL^-1, and K_LL^-1 is
about 0.15..0.25 sq per land vertex whatever the mesh (this is the same limit as the 0.9/W cap in wells()).

| split of dZ | script | pairs, corner, array p/a = 10 | arrays p/a = 3.2 and 4 |
|:---|:---|:---|:---|
| by diagonal dominance (earlier attempt) | `t45_stamp.py` | pair d = 2.5 at h = 20 a not definite in one of two variants | not definite (min eig B -1.0..-14) |
| dZ = P + v I, v = min(0, lambda_min(dZ) - 0.001); P series multiport | `t46_split.py` (new) | rho = abs(v) lambda_max(K_LL) = 0..0.90: definite (Cholesky passed where tried) | lambda_min(dZ) = -0.21..-0.73 sq, rho = 2.5..4.7: NOT definite |
| dK = (Z + N)^-1 - Z^-1 on the land vertices, N = negative eigen-part of dZ, P = positive part in series | `t47_psd_stamp.py` (new) | definite in all 18 cases | definite; lambda_min(Z + N) = +0.065..+0.127; lambda_min(dK) >= 0 |

Third row: (K + E dK E^T)^-1 on the lands = Z + N exactly, and dK >= 0 whenever Z + N > 0, so K only gains stiffness.
Measured: realised impedance equals Z + dZ to 4e-12; against exact.solve the realised "alone" is -0.49..+0.58 and the
loop -1.31..0.00 (uncorrected mesh: 85..320). Costs and open points: it needs the mesh's own impedance matrix Z of the
land vertices (one factorisation of the unit Laplacian and one solve per land; here with the far arc as datum); on a
floating sheet the datum has to be an internal node or the outer ring of the patch (not tested); dK and P^-1 are dense
blocks per cluster, so clusters must be cut by distance (not tested); Z + N > 0 is checked, not proven.

## 7. Pipeline level (api.analyze on the small boards of vb.py)

`t60_pipeline.py`, `t61_ref.py`, `t62_field03_fix.py` (new), `t63_merge.py` (new), `t64_real_board.py` (new).
R % per port. L % follows R % within a factor 1.05..1.3 except on neckvia (a fine: R +0.54 / +2.32 / +2.33, L +0.57 / +0.69 /
+0.66). Reference: resolved lands (section 3). Over the five boards in fine mode: a within 2.33 % (R) / 2.37 % (L),
b1 within 1.07 % / 1.17 %, b2 within 0.66 % / 0.53 %.

| board, ports | a uniform (v0.3.0 rule) | a first mesh | a adaptive | a fine | b1 fine | b2 adaptive | b2 fine |
|:---|:---|:---|:---|:---|:---|:---|:---|
| demo (12 isolated contacts) | | | within 0.03 of b2 fine | within 0.02 of b2 fine | | | resolved lands within 0.08 (R), 0.11 (L) |
| corner (port 1 in a corner) | -2.3 / -1.1 / -3.8 | -1.04 / +0.11 / +0.08 | +0.37 / +0.10 / +0.13 | +0.96 / +0.14 / +0.11 | -0.06..-0.10 | -0.23 / +0.10 / +0.03 | -0.21 / +0.09 / +0.04 |
| neckvia | -11.0 / -1.5 / -1.7 | -7.43 / -0.49 / -0.49 | -1.17 / +0.73 / +0.74 | +0.54 / +2.32 / +2.33 | +0.64 / +0.59 / +0.60 | -0.13 / +0.14 / +0.15 | +0.42 / +0.65 / +0.66 |
| overlap (port 2: three lands 1.5 radii apart) | -1.2 | +2.24 | +2.18 (L +2.37) | +2.18 | -0.17 (port 3: -1.07) | +0.47 | +0.48 |
| row3 | | | +0.65 / +0.84 / +0.66 / +0.11 | +0.67 / +0.88 / +0.69 / +0.11 | +0.04 / +0.04 / +0.04 / -0.11 | -0.35 / -0.20 / -0.35 / +0.08 | -0.01 / +0.02 / -0.06 / +0.08 |
| field03 (8 x 8 vias at 3 radii, six ports), R | -3.0..-3.3 | -3.5..-3.7 | -1.3..-1.5 | +1.3..+1.5 | +0.33 | -2.6 | +0.33 |
| field03, L | -4.8..-5.1 | -5.2..-5.4 | -2.3..-2.5 | +1.2..+1.4 | +0.42 | -3.4 | +0.43 |
| field03, cells power + GND, time | 790+606 | 732+606 | 1180+753, 0.7 s | 3091+955, 1.4 s | 9394+4694, 3.3 s | 3069+1608, 1.1 s | 8647+2570, 3.6 s |

* field03 was compared in t60 with a reference at scale 0.25 that is not converged (`out/t61_field03_ref.txt`:
  27.44 -> 27.75 -> 27.82 mOhm). The rows above use the Aitken limit of the three reference runs (27.84 mOhm,
  2322 pH; scale 0.0625 is 0.08 % / 0.10 % below it). With the old reference "a adaptive" looked right (+0.16 %) and
  "a fine" wrong (+3.0 %); both statements were artefacts.
* b1 on the first mesh: R -6.5..-10.1 %, L -8.1..-12 % on all five boards. b1 adaptive on field03 -0.7 % with the
  tolerance not reached after 4 passes.
* Candidate m (`out/t63_merge.txt`, `out/variant_m.diff`): overlap board port 2 R +2.18 -> +0.51 %, L +2.37 -> +0.57 %
  (first mesh, adaptive and fine alike); ports 1 and 3 (pairs already merged by v0.4.0) +0.13 -> +0.07 and
  +0.26 -> +0.17 with the capacity radius; corner board identical in all digits printed.

## 8. Behaviour under adaptive refinement

* v0.4.0: the patch cells are exempt from the indicator, so refinement works on the field around the patch; the result
  moves to the point limit of section 4 and stays there. A stopping test "change below tolerance between two meshes"
  therefore certifies convergence to the point-source model. For boards with dense via fields, corners or overlapping
  lands that limit is 1..3 % off at port level (up to 28 % for a close pair's own loop), so a tolerance tighter than
  about 1..2 % certifies nothing more unless the contact model changes. On field03 the adaptive mode stops at -1.3 %
  (R) and the fine mode ends at +1.5 %: the better adaptive number is cancellation of two errors.
* Explicit lands (b1, b2): refinement converges to the equipotential-disc value (unit level: pair loop +6, array alone
  -1.1..+0.4, worst array loop 2.2..6.9; pipeline fine mode within 0.66 %), but from a first mesh that is much worse.
* Cluster rules c2..c4: mesh-independent from the first mesh (adaptive and fine stop after one pass with the same
  value), c4 within 1.0.
* Earlier experiment `<scratch>/literature/exp_g_point_source.out`: refining at a bare
  point source makes the self value grow without bound, which is why the patch has to stay exempt.

## 9. How common are the weak cases

`t70_stats.py` classifies every contact of a board (spacing to the nearest contact of the sheet, distance to the
nearest edge, copper share within 3 radii). Result on what is available here (`out/t70_stats.txt`):

| board | contacts | any weak feature (spacing < 5 radii, edge < 2 radii, copper share < 0.6) |
|:---|---:|---:|
| examples/demo.spd | 12 | 0 % |
| vb:corner | 10 | 10 % |
| vb:field03 | 76 | 89.5 % (spacing 2..3 radii) |
| vb:antigrid | 14 | 0 % |

These are synthetic boards built to contain or not contain the cases; they say nothing about real boards. Not measured:
any real board. What can be said from the code alone: the land radius of a via end on a plane layer is the pad
half-size when the padstack has a pad there (geometry.py:366-369), so in a BGA field the ratio pitch / land radius is
set by pitch / pad, which for the pitch and land sizes named in the task (0.4..1.0 mm, 0.1..0.25 mm) is 1.6..10; at
1.6 the circles overlap and candidate m applies. Whether neighbouring lands on one sheet belong to one net (alternating
power / ground fields put the other net's vias in as antipads, which the mesh resolves as holes) decides how many are
weak; that needs the real files. Action for the offline verification (see 11).

## 10. Sources and how far each was verified

| source | where opened | level | what it supports |
|:---|:---|:---|:---|
| MRST `core/utils/computeWellIndex.m` (SINTEF, checkout fa4ff98) | <scratch>/literature/dl/gh/mrst/core/utils/computeWellIndex.m | source code read | WI = 2 pi Kh / (ln(re/rw) + skin); re = 2 wc sqrt(d1^2 sqrt(k2/k1) + d2^2 sqrt(k1/k2)) / ((k2/k1)^(1/4) + (k1/k2)^(1/4)), wc = 0.14 for two-point flux (re = 0.198 d on a square cell); raises an error when re < rw; no off-centre well, no several wells per cell, no boundary term |
| OPM `opm-common` WellConnections.cpp (master) | dl/opm_WellConnections.cpp (raw.githubusercontent.com) | source code read | effective radius 0.28 sqrt(...)/(...) with the comment "Analytic constant 0.28 derived for infintely sized formation with repeating well placement"; denominator log(r0 / min(rw, r0)) + skin, i.e. the logarithm is clamped at zero when rw > r0 |
| DuMux embedded 1d-3d coupling managers and test problem (master) | dl/dumux_*.hh | source code read | three ways to couple a line source: "line" (comment: "mathematically not well defined as the 3d quantity is evaluated where the solution to the continuous problem has a singularity"), "surface" (point sources on the cylinder surface), "kernel" (distributed source with a flux scaling factor built from ln(r/R)) |
| scikit-fem 13.1.0 `CellBasis.point_source` | <scratch>/literature/dl/x_skfem/skfem/assembly/basis/cell_basis.py:205 | source code read | a point source is the vector of basis values at the point; nothing is done about the singular self value |
| Peaceman 1978, SPE J. 18(3) 183-194, doi 10.2118/6893-PA | web search result summaries | abstract or bibliographic record only | well-block pressure equals the flowing pressure at about 0.2 dx for a well centred in a square block |
| Peaceman 1990, SPE Reservoir Engineering 5(2) 227-232, doi 10.2118/16976-PA | web search result summaries | abstract or bibliographic record only | off-centre wells and several wells in one block are treated; formulas not seen |
| Scott 1973, Numer. Math. 21, 317-327, doi 10.1007/BF01436386 | web search result summaries | abstract or bibliographic record only | convergence of the FE solution for a Dirac right-hand side is proved; the rate quoted by a later paper (order 2 - d/2) was not checked in the paper |
| Apel, Benedix, Sirch, Vexler 2011, SIAM J. Numer. Anal. 49(3) 992-1005, doi 10.1137/090778018 | web search result summaries | abstract or bibliographic record only | title and keywords only (Dirac measure, graded mesh, error estimates) |
| Koeppl, Wohlmuth 2014, SIAM J. Numer. Anal. 52(4) 1753-1769, doi 10.1137/130927619 | web search result summaries (university portal summary) | abstract or bibliographic record only | quasi-optimal (lowest order) and optimal (higher order) estimates in an L2 seminorm on quasi-uniform meshes, no graded mesh needed; that the seminorm excludes the source is stated by a later paper, not checked |
| Gjerde, Kumar, Nordbotten, Wohlmuth 2019, ESAIM M2AN 53(5) 1715-1739, doi 10.1051/m2an/2019027 | web search result summaries | abstract or bibliographic record only | splitting into an explicit singular term and a regular remainder restores optimal rates on uniform meshes (3D line sources) |
| Ding, Jeannin 2001, Computational Geosciences 5(2) 93-119 | web search result summaries | abstract or bibliographic record only | a change of coordinates that makes the near-well pressure linear; near-well transmissibility formulas not seen |
| Wu, Shiue, Guo, Lin, Wu 2008, IEEE Trans. Adv. Packag. 31(2) 303-310, doi 10.1109/TADVP.2008.920326 | web search result summaries | abstract or bibliographic record only | Delaunay-Voronoi plane model with a source-port correction from a Hankel-function expression; "little effect on transfer impedance" |
| Rimolo-Donadio et al. 2009, IEEE Trans. MTT 57(8) 2072-2083 | web search result summaries | abstract or bibliographic record only | existence of the physics-based via model with a parallel-plate impedance; barrel-radius dependence NOT verified |
| Techentin, Gilbert, Lei 1999, IEEE Trans. MTT 47, 562-569, doi 10.1109/22.763156 | web search result summaries | abstract or bibliographic record only | cavity-mode model of plane pairs; the port-size term NOT verified |
| two equal discs: acosh(d/2a)/pi squares | forum posts in search results; own numerics | not verified in a textbook; verified numerically (exact.py 1e-11, fineref 3e-6 sq) | reference for pairs |
| repository docs/adaptive-mesh.md 04, 09, 10; mesh.py; geometry.py | <repo> | source code read | section 2 |

WebFetch was refused for scilit.com and arxiv.org (hosts outside the environment's allowed network domains), so no paper
was read in full text. The host would have to be allowed in the environment's network settings.

What the sources add: (1) the production well models (MRST, OPM) use a fixed equivalent radius for a regular grid and
either refuse or clamp the case "land larger than the equivalent radius"; neither has anything for boundaries or
neighbours. The repository's rule, which computes the equivalent radius on the actual stencil, adds one image and a
rank-1 term, is already more general. Nothing to adopt. (2) The finite-element results on Dirac sources (abstract
level) agree with the design: the far field of a point-source solution is accurate without local refinement, the self
value is not, so it must come from an analytic term. (3) Singularity subtraction would give the point limit on any
geometry without patches, but it changes the right-hand side and the read-out instead of the matrix, which does not
fit a circuit graph; and it still lacks the polarisation. Not tested.

## 11. Verdicts

| candidate | verdict | numbers |
|:---|:---|:---|
| keep the v0.4.0 rule (default) | keep | isolated 0.08 %, straight edge 0.46 %; demo board 0.03 % against explicit lands |
| m: merge lands whose circles overlap | confirmed improvement, small | section 1 item 3 |
| b1: explicit rings, no rule | worse as a replacement | first mesh -6.5..-10 % at port level; fine +0.3 % on field03 at 3 times the cells |
| b2: explicit rings + wells() | promising for fine mode only | fine within 0.66 % (R) / 0.53 % (L) on all boards (a: up to 2.3 % / 2.4 %); first mesh -3.5..-5.1 % on corner port 1 and field03; +8 vertices per land [corrected 2027-01-02: in mode `adaptive` b2 is also at least as good as v0.4.0 on every port of corner, row3, neckvia and overlap, largest R error 0.23 / 0.35 / 0.15 / 0.47 against 0.37 / 0.84 / 1.17 / 2.18 %; only field03 is worse, 2.60 against 1.49 %, `out/t60_*.txt`, `out/t62_field03_corrected.txt`] |
| c1: full local model as a per-land self term | partial (corners only) | corner -0.9..+3.2 against -279..+78; pair loop not fixed |
| c2: joint patch of point sources, all images | no improvement of the limit | mesh-independent but equal to the point limit (+71 pair, +115 array) |
| c3 / c4 / c5: cluster rule with polarisation | promising, not ready | unit level within 0.003 sq; PSD realisation shown on 18 cases; no pipeline run |
| c7: dipole stiffness term | marginal | arrays better (115 -> 20), isolated land worse (0.78 -> 4.61), corners mixed |
| Peaceman variants of MRST / OPM | no improvement | less general than the current rule (source code) |
| singularity subtraction | unknown | not tested; would reach the point limit only |

Suggested order if code is changed: (1) m; (2) decide on real boards whether the polarisation bias matters
(`t64_real_board.py` + `t70_stats.py`); only then (3) c4 / c5 with the stamp of section 6, or b2 in fine mode.

Open modelling question that is larger than any number above: which radius is the equipotential. The repository uses
the pad half-size for a via end on a plane layer; a pad that is part of the plane copper is not an equipotential
beyond the barrel. Pad 0.25 mm against barrel 0.125 mm is ln 2 / (2 pi) = 0.11 sq per land. Not examined here.

For the offline verification document (checks that need the real board files go
to docs/offline-verification.md for Codex on the offline computer; not edited here): run, per real board,
`python t70_stats.py board.spd` and `python t64_real_board.py board.spd 0.5`. Report the share of contacts with
spacing < 5 radii, overlap, edge < 2 radii; and per port "a fine" minus "b2 n=8 fine" in % for R and L. Proposed pass
line for "leave the contact model as it is": median below 0.5 % and no port above 2 % (my proposal, not an agreed
criterion). Both scripts need the copies under this folder (base/, harness.py, vh.py, t60_pipeline_lib.py), so they
would have to be moved into the repository's tests first. Not yet verified on any real board.

## 12. Not done

* No paper read in full text (network); items marked in section 10.
* No real board; section 9.
* c4 / c5 not implemented in the pipeline; the stamp of section 6 not tried on a floating sheet, not with clusters cut
  by distance, not under refinement.
* Arrays at p/a = 2.5 and at overlapping pitch (1.6) not run; array sizes above 5 x 5 only for the closed form (9 x 9).
* b1 / b2 with n = 6 and 12 were run only at unit level (`out/t20_*.txt`), not in the pipeline; the antigrid board was
  not run in the pipeline.
* <scratch>/main/contact/*.py were listed, not read; of core-review-mesh only the heads
  of out_contact_*.log were read (they agree with section 4: isolated land within 0.0005 sq, straight edge before the
  fit +0.033 sq at g = 1, a land between an edge and an antipad -0.04..-0.06 sq at h = 20 a and below 0.002 at 5 a).
* Timings are single runs on a shared machine.

## 13. Commands

    cd research/contacts
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    PY=.venv/bin/python
    $PY exact.py                       # closed-form self-test of the reference
    $PY t05_check_exact.py             # exact.py against the independent P2 reference (80 s)
    $PY t06_union_unequal.py           # capacity of two overlapping discs
    $PY t10_baseline.py corner edge pair overlap ; $PY t20_rings.py ... ; $PY t30_cluster.py ...
    $PY t40_array.py 5 3.2 6.5 ; $PY t40_array.py 5 4 10
    $PY t45_stamp.py ; $PY t46_split.py ; $PY t47_psd_stamp.py
    $PY t50_strip_overlap.py ; $PY t80_dipole_formula.py ; $PY t81_dipole_images.py ; $PY t90_timing.py
    $PY t60_pipeline.py corner neckvia overlap row3 field03 ; $PY t61_ref.py ; $PY t62_field03_fix.py
    $PY t63_merge.py overlap corner
    $PY t70_stats.py examples/demo.spd vb:corner vb:field03 vb:antigrid
    $PY t64_real_board.py examples/demo.spd 0.5
