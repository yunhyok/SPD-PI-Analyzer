# Track "holes": small openings (via antipads, perforations) - explicit meshing against homogenisation

Research phase only. Nothing under `<repo>` was edited (`git status` shows only the
main work's untracked `docs/method-research.md`). Everything of this track is under
`research/holes/` (called `HOLES/` below). Prototypes run in the private
copy `HOLES/variant/pi_analyzer` (research switches read from the environment, see section 8).

Provenance of the runs. E1, E2 and E5 were run by the first attempt of this task (before it was
interrupted); their scripts and outputs were re-read, not re-run, apart from the self-check of `cell2d.py`.
E3, E4, E5b, E5c, E6, E7, E8 and the DC checks were run after the interruption. The machine was shared with
other runs (load 6 to 8 on 4 cores), so CPU times are indicative only.

What is a reference here, and what is not:

| name | what it is | independent of the program? |
|---|---|---|
| two-sided bounds (`cell2d.py`) | primal (upper) and dual stream-function (lower) P1 bounds of the 2-D sheet conductance on Shewchuk Triangle meshes | yes: own code, own mesher, rigorous bracket |
| lattice formula | Rayleigh / Perrins closed form as coded in two open-source packages (section 3) | yes; agrees with the bounds to 0.000 % up to phi 0.35 |
| 3-D cell, isolated hole (`axi.py`, `axi2.py`) | axisymmetric P1, magnetic scalar potential with B.n = 0 on copper (high-frequency limit), electrostatics | yes, but idealised: perfect conductors, one hole, uniform far field |
| 3-D cell, lattice (`fv3d.py`) | Cartesian finite volumes, periodic square lattice, zero thickness | yes; second code, agrees with `axi.py` in 13 of 13 cases to 1 - 2.5 % in s |
| "every hole cut" board runs (E2, E6, E7, E8) | the program itself with all antipads meshed (graded rings, mode "fine") | NO: the same 2.5-D model. Exact only for what that model assumes (a hole is a cut-out of the sheet) |

No real board, no PowerSI and no board-level 3-D field solution was available. Nothing below is validated
against them.

Symbols. phi: local area fraction of the openings. Rules for the sheet conductance: area rule `1 - phi`
(shipped), Maxwell Garnett `(1 - phi)/(1 + phi)` (MG, equal to the 2-D Hashin-Shtrikman upper bound for
insulating holes). For the pair: `L/L0 = (1 + s phi)/(1 - s phi)` defines s (s = 1 is the cut-out hole of the
2-D model, the area rule is s = 1/(2 - phi) = 0.53 .. 0.61), `C/C0 = 1 - m phi` defines m (m = 1 geometric),
kappa = extra skin-effect loss of one hole in units of the loss of the two faces under the hole's own area in
a solid pair (cut-out hole: 2, area rule: 1). x = r/g (hole radius over dielectric thickness).

## 1. What the program does today

| aspect | code | behaviour |
|---|---|---|
| which openings are "small" | `layout.py:238-260` | openings below 1/2500 of the region area are not cut; stored as `apertures`; `fill = max(0.05, 1 - sum(area)/region.area)` |
| explicit subset | `apertures.py:12-35` (limit at line 23) | the `max(32, min(400, 8 x terminals))` openings with the smallest distance-to-terminal / radius are cut as inscribed 16-gons (`buffer(quad_segs=4)`), with graded rings `apertures.py:38-73` |
| the rest: local fraction | `apertures.py:76-88` | each opening is deposited on its 32 nearest faces (kernel `area/(d^2 + scale)^2`), `fraction` clipped to [0.02, 1] |
| stiffness | `mesh.py:354` | `cot *= fraction`: resistance AND inductance per square divided by `1 - phi` (one frequency function per polygon, `mesh.py:362`) |
| skin term | `mesh.py:360-361` | `crowding = 2 - mean(fraction)` over the whole polygon scales the thickness in the skin term: high-frequency resistance x (1 + mean phi) everywhere on the polygon |
| capacitance | `mesh.py:345-346`, `geometry.py:41-52`, `apertures.py:91-98` | local mass x `fraction`, then renormalised so that the total is `EPS er A fill_e(P) fill_e(G)/d`; `fill_e` removes `pi (r - inset)^2` per opening, `inset = g/pi log1p(pi r/g)`, relative to the sheet's whole area |
| openings of the facing sheet | `geometry.py:49,68,83` | only a global factor: the gap of a sheet is divided by the geometric fill of the facing sheet (whole-sheet average) |
| contact inside a field | `mesh.py:394-397` | the spreading correction of a pin is scaled by the homogenised factor of its star |
| refinement indicator | `adapt.py:36` | uses `fraction * r` |

Measured consequences (this study, same 2.5-D model unless noted):

1. Against every hole cut (E2): on a board whose current must cross a field of 418 antipads (phi 0.307 in the
   field, 42 % of the plane) the shipped result is R(1 kHz) -7.4 %, L(30 MHz) -4.7 %, L(300 MHz) -6.8 %, first
   open resonance +9.1 %, |Z11| median 5.6 % / P90 9.6 % (short board). Section 4.2.
2. The two plates are not treated alike (E7, `out/e7_side.txt`). Same field, ratio to the solid board:

   | field in | variant | R(1 kHz) | ReZ(100 MHz) | L(30 MHz) | L(300 MHz) | C | first open peak |
   |---|---|---|---|---|---|---|---|
   | P | every hole cut | 1.199 | 1.187 | 1.164 | 1.192 | 0.937 | 0.790 |
   | P | shipped | 1.112 | 1.195 | 1.111 | 1.113 | 0.937 | 0.859 |
   | G | every hole cut | 1.002 | 1.003 | 1.059 | 1.064 | 0.947 | 0.974 |
   | G | shipped | 1.002 | 1.018 | 1.061 | 1.064 | 0.947 | 0.974 |
   | P and G, same places | every hole cut | 1.200 | 1.189 | 1.237 | 1.275 | 0.887 | 0.772 |
   | P and G, same places | shipped | 1.113 | 1.213 | 1.180 | 1.187 | 0.887 | 0.836 |

   - A field in the return plane does not raise the DC resistance at all (x 1.002), even when every hole is
     meshed in the GND sheet (51,310 GND triangles). Its own sheet resistance must rise like that of P.
   - Its inductance effect is the global factor 1/fill of the whole GND sheet (1/0.897 on the plane part of the
     loop), wherever the field lies relative to the current. Cutting the holes in GND changes nothing (1.059
     against 1.061).
   - In the quasi-static view of one pair the inductance and capacitance do not depend on which of the two
     plates is perforated (mirror argument, section 4.4). The program gives +16 % (P, cut), +11 % (P, shipped),
     +6 % (G) for L(30 MHz).
   - Openings at the same place in both plates (the normal case of a signal via) are counted twice:
     C 0.887 = 0.937 x 0.947. The 3-D cell gives about m = 0.56 hole areas for such a double hole (section 4.4),
     i.e. C about 0.93 on this board.
   - `fill_e` of a sheet is taken over the sheet's whole area, not over the overlap with the facing sheet: the
     same 418 holes give 0.937 in P (684 mm2) and 0.947 in G (800 mm2) although the pair is the same 684 mm2.
3. Side finding outside this track (DC resistance of the plane pair; `dc_check.py`, `dc_check2.py`,
   `dc_check3.py`, outputs `out/dc_check*.txt`). Solid two-plane board, capacitor replaced by a short:

   | sweep given to analyze() | program R(1 kHz), adaptive | independent P1 value |
   |---|---|---|
   | top frequency up to 100 MHz | 7.859 mOhm | P + G = 5.327 mOhm (sheets 2.630 sq and 2.506 sq of 0.9579 mOhm, four vias) |
   | top frequency 3 GHz | 6.600 mOhm | same |
   | GND plane 180 um, top up to 100 MHz | 5.785 mOhm | P + G = 3.256 mOhm |
   | GND plane 180 um, top 3 GHz | 5.656 mOhm | same |

   The first row equals "2 P + G" = 7.846 mOhm (and 5.775 mOhm for the thick GND): the power sheet carries
   `faces_dc = 2` sheets (`mesh.py:357-358`) and the GND network adds the GND sheet again; and the 1 kHz value
   depends on the top frequency of the sweep (the number of standing waves kept, `fields.py:44`: 1 for a 100 MHz top, 2 for 1 GHz, 4 for 3 GHz).
   I did not trace the cause further; it belongs to the plane-pair / GND tracks. [corrected 2027-01-02: this item
   first named `ground.py:46-51` for the dependence on the top frequency. Traced since in `out/dc_trace.txt`: with
   the resistance and inductance of the GND sheet switched off the 18 um board gives 5.456 / 5.453 mOhm, with one
   standing wave 7.859 / 7.857 mOhm at either top, so the GND sheet is counted twice and the number of waves
   decides how much of it shows. The 180 um board stays at 5.544 mOhm with the GND sheet off: there the cause is
   how `faces_dc` splits two sheets of unequal copper.] It matters here because every
   board-level R figure of this report is diluted by it and because the holes of P are applied to both of the
   "2 P" sheets.

## 2. The earlier "3-D quasi-static check" and what its geometry supports

Found: `<scratch>/verify-fem/v12_hole3d.py`, `v12b_hole3d_conv.py`, outputs
`out_v12_d10.txt`, `out_v12b.txt` (an earlier work of this project). Geometry: a square lattice of round
holes, r = 0.2 mm only, pitch 0.8 / 0.6 mm (phi 0.196 / 0.349), in a ZERO-thickness perfectly conducting sheet
above a solid plane; OPEN space above (no second plane), no via barrel, holes in one plate only; finite
volumes, 10 um cells; magnetic scalar potential (high-frequency limit) and electrostatics.

Its numbers, reproduced in this study with an independent re-implementation (`fv3d.py`, Table A of
`out/e3_fv3d.txt`; same L/L0 to four digits: 1.3754, 1.3133, 1.2325, 1.1474, 1.0813, 1.0413 at phi 0.196):

| r/g | 3-D L/L0 (phi 0.196) | area rule | MG | 3-D L/L0 (phi 0.349) | area rule | MG |
|---|---|---|---|---|---|---|
| 16 | 1.375 | -9.4 % | +8.5 % | 1.790 | -13.9 % | +16.3 % |
| 8 | 1.313 | -5.1 % | +13.6 % | 1.644 | -6.3 % | +26.7 % |
| 4 | 1.233 | +1.1 % | +21.1 % | 1.463 | +5.3 % | +42.3 % |
| 2 | 1.147 | +8.6 % | +30.1 % | 1.285 | +20.0 % | +62.1 % |
| 1 | 1.081 | +15.2 % | +38.0 % | 1.153 | +33.6 % | +80.6 % |
| 0.5 | 1.041 | +19.7 % | +43.3 % | 1.077 | +43.1 % | +93.3 % |

Judgement.

- The statement of `docs/adaptive-mesh.md` section 09 ("for the inductance the area weighting was closer in a
  3-D quasi-static check, so a correction of the resistance alone is not applied") is supported by that
  geometry for r/g <= 8, at every fraction tried (also phi 0.088 and 0.506, same file). At r/g = 16 the two
  rules are equally wrong with opposite signs (-9 % against +9 % at phi 0.196; at phi 0.088 MG is closer).
- "Closer" is not "close": the area rule is right only near r/g = 4 to 5. It overestimates the inductance rise
  by 9 - 43 % of L for r/g <= 2 and underestimates it by 9 - 16 % for r/g = 16.
- The geometry is the most favourable one for the area rule. With a plate that feeds a pair on both sides
  (power plane between two return planes) s rises to 0.60 - 0.87 for r/g = 2 - 8 and the cut-out value (MG,
  explicit holes) becomes the closer one at large r/g; with a passive plane above it falls to 0.31 - 0.51; a via
  barrel through the hole lowers it by 0.12 - 0.16 (section 4.4). None of these was in the earlier check.
- The same document's "resistance 7 - 13 % low where the holes take 20 - 35 % of the area" is a whole-strip
  figure (`fem/out_exp8.txt`: -6.7 % and -13.0 % of the resistance of a 40 x 10 mm strip with a hole band).
  Inside the field the area rule is 16.7 % (phi 0.20) to 26.2 % (phi 0.35) low (section 4.1).

## 3. Sources and how far each was verified

Network: the fetch tool could not reach ar5iv.arxiv.org, scholarsmine.mst.edu, par.nsf.gov and
epsilon.ece.gatech.edu (not in the environment's allowed hosts), so no paper was read in full. GitHub code search
through the REST API worked. Formulas below are therefore verified by reading open-source code that implements
and cites them, and by my own computation; the papers themselves are bibliographic records only.

| source | where opened | level | used for |
|---|---|---|---|
| ariahosseini/ThermoElectric, `ThermoElectric/effective_medium.py` @ ebb94021 | `HOLES/refs/thermoelectric/effective_medium.py` | source code read | `(1-p)/(1+p)` named Maxwell-Garnett; lattice formula `1 - 2p/(1 + p - far)`, `far = 0.305827 p^4/(1 - 1.402958 p^8) + 0.013362 p^8` (square), `0.075422 p^6/(1 - 1.060283 p^12) + 0.000076 p^12` (hexagonal); the file cites Perrins, McKenzie, McPhedran 1979 |
| fieldalgo/openphysics, `packages/galerkin-refsol/src/refsol/homogenization.py` @ fbd44282 | `HOLES/refs/openphysics/homogenization.py` | source code read | 2-D Hashin-Shtrikman bound `k_a + f_b/(1/(k_b - k_a) + f_a/(2 k_a))` (with k_b = 0 it is MG); checkerboard `sqrt(k1 k2)` attributed to Keller 1964 and Dykhne 1971; Rayleigh multipole system; the same Perrins constants |
| NVIDIA/warp, `warp/examples/fem/example_periodic_homogenization.py` | `HOLES/refs/warp/example_periodic_homogenization.py` | source code read | periodic corrector cell problem in FEM, `K_eff = int k (e_i + grad w_i).(e_j + grad w_j)`; first-order convergence unless the mesh fits the inclusion |
| PyEDB 0.90.0 (`pyedb/dotnet/database/sim_setup_data/io/siwave.py:95-115,636-638`, `.../data/simulation_settings.py:193-200`, `hfss_pi_advanced_settings.py:223-224`) | `<scratch>/literature/dl/x_pyedb` | source code read | the SIwave settings dictionary holds `min_void_area: 2mm2` ("Minimum void area to include") for AC and `dc_min_void_area_to_mesh: 0.001mm2` for DC; docstrings "voids with an area smaller than this value are ignored". What the solver does internally is not in this code |
| KiPI (GPL-3.0, drewsum/KiPI @ 67374309) `kipi/core/mesh/mesher.py` (`trim_far_holes`, `far_fill_mm = 2.0`) | `research/ref25d/lit/gh/drewsum_KiPI` | source code read | holes no wider than 2 mm are filled in the AC mesh away from the analysed rail and kept near it. Read for comparison only, not proposed for use |
| Perrins, McKenzie, McPhedran, "Transport properties of regular arrays of cylinders", Proc. R. Soc. Lond. A 369 (1979) 207-225 | search result listings | abstract or bibliographic record only | origin of the lattice formula (as cited by the two codes above) |
| Keller, J. Math. Phys. 5 (1964) 548; Dykhne, Sov. Phys. JETP 32 (1971) 63 | as cited in the openphysics file and in search summaries | abstract or bibliographic record only | 2-D interchange (duality) relation; used here only as the idea behind the dual bound |
| Hashin, Shtrikman, J. Appl. Phys. 33 (1962) 3125 | as cited in the openphysics file | abstract or bibliographic record only | bound; its 2-D form was read in code, not in the paper |
| Q. Sun et al., "The Influence of Anti-Pad Array on the Inductance of PCB Power Net Area Fill", IEEE EDAPS 2017 | search summary (scholarsmine record not reachable) | abstract or bibliographic record only | plane-pair PEEC study of dense anti-pad voids; no numbers seen |
| Engin, Bharath, Swaminathan (multilayered finite-difference method) and Bharath, Engin, Swaminathan (multilayered FEM) | search summaries (pure.psu.edu records) | abstract or bibliographic record only | apertures couple the plane pairs vertically; stated there that small discontinuities such as via antipads are no longer negligible |
| Bethe, small-hole polarisabilities (magnetic 4 r^3/3, electric 2 r^3/3) | magnitudes seen in search summaries; paper not opened | not verified (source not opened) for the paper; the limits are reproduced numerically here (s = 0.103 against 2r/(3 pi g) = 0.106 at r/g = 0.5) | small-hole limit of s and m |
| `verify-fem/v12_hole3d.py` (earlier work of this project) | `<scratch>/verify-fem/` | source code read | the earlier 3-D check (section 2) |

Statements about the long-wavelength limit (unit-cell L and C give the phase velocity of a perforated pair),
about the mirror argument for double holes and about the low-frequency (resistance-limited) regime are my own
reasoning, not taken from a source.

## 4. Experiments

### 4.1 E1 - unit-cell sheet conductance (task item a)

`e1_unitcell.py`, outputs `out/e1_lattice.txt`, `out/e1_random1.txt`, `out/e1_random2.txt`, `out/e1_random3.txt`.
Two-sided bounds, bracket width at most 0.01 %. Error of a rule = rule / exact - 1 for the conductance G.

| phi | square: area rule (G / R) | square: MG | square: lattice formula | hexagonal: area rule (R) | hexagonal: MG |
|---|---|---|---|---|---|
| 0.05 | +5.0 % / -4.8 % | +0.00 % | 0.000 % | -4.8 % | +0.00 % |
| 0.10 | +10.0 % / -9.1 % | +0.00 % | 0.000 % | -9.1 % | +0.00 % |
| 0.20 | +20.0 % / -16.7 % | +0.02 % | 0.000 % | -16.7 % | +0.00 % |
| 0.30 | +30.2 % / -23.2 % | +0.16 % | 0.000 % | -23.1 % | +0.00 % |
| 0.35 | +35.5 % / -26.2 % | +0.37 % | 0.000 % | -25.9 % | +0.01 % |
| 0.40 | +41.1 % / -29.1 % | +0.76 % | | -28.6 % | +0.03 % |
| 0.50 | +54.0 % / -35.1 % | +2.67 % | +0.023 % | -33.4 % | +0.16 % |
| 0.60 | +73.7 % / -42.4 % | +8.55 % | | -37.9 % | +0.67 % |
| 0.70 | +123 % / -55.2 % | +31.2 % | | -42.6 % | +2.55 % |

Irregular patterns (G error; random sequential placement, mean of both directions, two samples per
fraction [corrected 2027-01-02: not three seeds, `out/e1_random1.txt`]):
phi 0.05: area +5.3 %, MG +0.2 .. +0.3 %; 0.10: +10.5 %, +0.5 .. +0.6 %; 0.20: +23 %, +2.3 .. +2.5 %;
0.30: +35 %, +3.9 .. +4.0 %; 0.40: +50 %, +6.8 .. +7.2 %. Lattice with vacancies: MG +0.13 .. +2.0 %.
Close pairs (web 0.2 r): MG +2.0 % (phi 0.10), +4.4 % (phi 0.20). 3 x 3 chessboard of blocks: MG +1.6 % (phi 0.2).
Rows (pitch 1 along, 3 across): MG -5.8 % along / +11.8 % across at r/pitch 0.36, -12.4 % / +56 % at 0.45.

Reading. For the in-plane DC conductance of a sheet with round holes MG is the right first-order rule: exact to
0.4 % on lattices up to phi 0.35, 2 - 7 % optimistic for random or clustered patterns at phi 0.2 - 0.4 (it is an
upper bound), and wrong for strongly anisotropic rows (no isotropic rule works there). The area rule is
5 - 54 % optimistic in conductance over phi 0.05 - 0.5.

### 4.2 E2 - the shipped treatment and variants on boards (items b, c)

`e2_boards.py`, `hb.py`; outputs `out/e2_band.txt`, `out/e2_band06.txt`, `out/e2_bga.txt`, `out/e2_bgafine.txt`
(+ `.npz`). Stack: pads / 0.1 mm / P 18 um / 0.1 mm / G 18 um, 40 x 20 mm, one port, one capacitor (or a short,
or open). Reference: every antipad cut, graded rings, mode "fine" - the same 2.5-D model; its own mesh
uncertainty is about 0.2 - 0.6 % (explicit variants scatter by that much; the reference hit the pass limit).
Columns: difference from the reference in %.

band (418 antipads r 0.25, pitch 0.8, phi 0.307 in a field across the plane; reference R 7.928 mOhm,
L(30 MHz) 768.2 pH, first open peak 1.535 GHz, 159,564 power triangles):

| variant | R(1 kHz) | ReZ(100 MHz) | L(30 MHz) | L(300 MHz) | peak f | \|Z11\| median / P90 (short) | power triangles |
|---|---|---|---|---|---|---|---|
| shipped, adaptive | -7.43 | +0.60 | -4.66 | -6.75 | +9.12 | 5.59 / 9.61 | 5,565 |
| shipped, uniform | -8.66 | -0.59 | -5.89 | -8.32 | +9.12 | 7.19 / 14.96 | 4,420 |
| none cut, area rule | -8.14 | +0.42 | -5.13 | -7.32 | +9.77 | 6.14 / 10.30 | 987 |
| none cut, area rule, no crowding | -8.14 | -7.79 | -6.14 | -7.60 | +10.10 | 6.69 / 10.62 | 987 |
| none cut, MG (crowding kept) | +0.51 | +9.72 | +1.50 | +0.82 | -0.65 | 0.99 / 1.94 | 1,349 |
| none cut, MG, no crowding | +0.50 | +0.49 | +0.37 | +0.49 | -0.65 | 0.41 / 0.73 | 1,347 |
| none cut, MG, no crowding, uniform | -0.65 | -0.65 | -0.79 | -1.06 | -0.65 | 0.78 / 3.46 | 784 |
| 32 cut, MG, no crowding | +0.54 | +0.53 | +0.41 | +0.53 | -0.65 | 0.45 / 0.77 | 5,582 |
| none cut, MG, capacitance not reduced locally | +0.65 | +9.81 | +1.63 | +0.86 | +3.58 | 1.35 / 4.94 | 1,350 |
| holes ignored in the stiffness | -16.85 | -8.87 | -11.83 | -15.21 | +24.76 | 13.2 / 20.7 | 979 |
| every hole cut, rings, adaptive | -0.15 | -0.14 | -0.11 | -0.14 | +0.33 | 0.13 / 0.28 | 118,575 |
| every hole cut, rings, uniform | -2.24 | -2.16 | -1.99 | -2.54 | | | 42,446 |
| every hole cut, hexagons, adaptive | -0.70 | -0.68 | -0.54 | -0.69 | | | 18,372 |
| every hole cut, hexagons, uniform | -5.93 | -5.70 | -4.77 | -5.98 | | | 3,842 |
| every hole cut, octagons, adaptive / uniform | -1.12 / -5.39 | | | | | | 18,469 / 4,678 |
| every hole cut, 12-gons, adaptive | -0.62 | | | | | | 21,506 |

Other boards (R(1 kHz) / L(30 MHz) / peak f):

| board | shipped, adaptive | none cut, area rule | none cut, MG, no crowding (adaptive; uniform) | 32 cut, MG, no crowding | hexagons, adaptive |
|---|---|---|---|---|---|
| band06 (754 antipads r 0.2, pitch 0.6, phi 0.349) | -8.68 / -5.46 / +10.14 | -9.28 / -5.88 / +10.81 | +0.81 / +0.60 / -1.35; -0.20 / -0.47 | +0.93 / +0.70 / -1.35 | -1.20 / -0.92 / +1.01 |
| bga (15 x 15 antipads, port via in a web of the field) | -2.77 / -1.55 / +3.04 | -5.31 / -3.37 / +3.59 | +3.58 / +2.62 / -0.28; -0.97 / -0.87 | +0.14 / +0.10 / -0.28 | -0.25 / -0.18 / +0.55 |
| bgafine (21 x 21 antipads r 0.1, pitch 0.45, phi 0.155) | -1.36 / -0.82 / +1.05 | -0.17 / +0.05 / +1.05 | +1.51 / +1.09 / -0.14; -2.06 / -1.61 | +0.06 / +0.04 / +0.00 | +0.01 / +0.01 / +0.26 |

Reading (all "within the 2.5-D model"):

- Replacing `f` by `f/(2 - f)` and dropping the crowding factor removes the deviation from the explicit mesh:
  |Z| P90 9.6 % -> 0.8 % (band), resonance +9.1 % -> -0.65 %.
- The crowding factor exists to repair the high-frequency resistance of the area rule (without it -7.8 % at
  100 MHz). It is a polygon-wide average, so it works when the field's share of the area matches its share of
  the current path. With MG it must go (+9.7 % at 100 MHz otherwise).
- The local reduction of the capacitance matters for resonances (+3.6 % when it is left out).
- A contact inside a homogenised field is the one case where homogenisation alone fails: "none cut, MG" is
  +3.6 % on bga; with the 32 nearest antipads cut it is +0.14 %. See 4.5.
- A uniform mesh with rings around every hole is not accurate by itself (bga: +4.05 %); accuracy of the explicit
  holes comes from the adaptive passes.

### 4.3 E4 and E2 - what an explicit hole costs (item d)

`e4_cost.py`, `out/e4_cost.txt`: one cell of a square lattice, area-preserving n-gon, P1 conductance of the
program's kind against the exact value for round holes; and the bounds on a fine mesh, which give the error of
the shape alone.

| shape | error of the shape alone, phi 0.196 / 0.349 | P1 error of G at about 16 - 30 / 40 - 50 / 150 - 200 / 600 - 770 triangles per hole (phi 0.196) |
|---|---|---|
| hexagon | -1.0 % / -1.8 .. -2.2 % | +7.4 / +4.9 / +0.9 / -0.3 |
| octagon | -0.4 % / -0.8 % | +5.0 .. +7.8 / +3.3 .. +3.8 / +0.9 .. +1.0 / +0.1 |
| 12-gon | -0.12 % / -0.23 % | (52:) +2.8 / +1.2 / +0.3 |
| 16-gon | -0.05 % / -0.10 % | (72:) +2.0 / +1.2 / +0.3 |
| 32-gon | -0.01 % / -0.01 % | (229:) +0.7 / (268:) +0.6 / +0.3 |

At phi 0.349 the same counts give +5.3 .. +7.6 / +3.7 .. +5.3 / +0.2 .. +1.4 / -1.3 .. +0.4 %.
An area-preserving hexagon conducts 1 - 2 % less than the circle (its corners reach into the webs); at 40
triangles per hole that partly cancels the P1 error, which is why "hexagons, adaptive" looks good on boards.

Triangles per hole measured on the band board (E2 logs) and the projection to 150,000 holes:

| explicit variant | triangles per hole | error on band (R) | 150,000 holes |
|---|---|---|---|
| hexagon, uniform mesh | 7.3 | -5.9 % | 1.1 million triangles |
| hexagon, adaptive | 41 | -0.7 % | 6.2 million |
| 16-gon + rings, uniform (shipped shape) | 100 | -2.2 % | 15 million |
| 16-gon + rings, adaptive | 281 | -0.15 % | 42 million |
| 16-gon + rings, fine (reference) | 380 | 0 | 57 million |

Measured CPU for one board at 160,000 triangles: 33 s (band reference, one thread, 588 frequencies, shared
machine). A linear extrapolation gives at least 21 min for 6.2 million and 3.3 h for 57 million triangles;
factorisation cost and memory grow faster than linearly and were not measured. A hexagon mesh that is cheap
enough (7 triangles per hole) is as wrong as the area rule (-5 to -6 %), and about 40 triangles per hole are
needed for 1 %. Meshing every hole of a board with 150,000 of them is therefore not a practical route, and it
would in addition fix the inductance at the cut-out value s = 1 (4.4).

### 4.4 E3, E5, E5b, E5c - what a hole does to the pair in three dimensions (item e)

The 2.5-D model assumes under a cut hole: no pair there (no capacitance, no current path, the mirrored current
of the facing plane is forced around the hole as well). Homogenised holes are the same assumption smeared.
In three dimensions the facing plane is still there under a hole of P: flux leaks through the hole and the
plate's charge fringes into it.

`axi.py` (`out/e5_axi.txt`), `axi2.py` (`out/e5b_axi2.txt`): isolated hole r = 0.25 mm, axisymmetric P1, two
mesh levels agree to 0.1 % in s and 2 % in kappa. `fv3d.py` (`out/e3_fv3d.txt`): periodic lattice r = 0.2 mm,
10 um cells (s rises by 1 - 2 % from 10 to 5 um cells, m falls by 1 - 2 %: Table C). `e5c_cross.py`
(`out/e5c_cross.txt`): both codes at the same parameters.

Isolated hole, plate thickness 18 um (values at 2 um in brackets where they differ by more than 0.01):

| stack around the perforated plate | r/g = 1 | 2.5 | 5 | 10 |
|---|---|---|---|---|
| nothing above: s | 0.184 (0.200) | 0.380 (0.409) | 0.551 (0.585) | 0.699 (0.732) |
| nothing above: m (program's `electric_fill`: 0.300 / 0.522 / 0.674 / 0.791) | 0.189 | 0.390 | 0.563 | 0.710 |
| nothing above: kappa (t = 35 um: 0.66 / 0.72 / 0.91 / 1.18) | 0.83 | 0.86 | 1.01 | 1.26 |
| passive solid plane above at g2 = g: s | 0.179 | 0.331 | 0.429 | 0.509 |
| passive plane above at g2 = g: m for both gaps together (program: 0.600 / 1.044 / 1.347 / 1.582) | 0.674 | 1.217 | 1.521 | 1.706 |
| passive plane above at g2 = 3 g: s | 0.184 | 0.376 | 0.526 | 0.635 |
| plate feeds both pairs, g2 = g: s per pair | 0.339 | 0.611 | 0.763 | 0.854 |
| plate feeds both pairs, g2 = g: kappa over four faces (cut-out: 4.00) | 3.89 | 3.62 | 3.60 | 3.70 |
| plate feeds both pairs, g2 = 3 g: s; kappa (cut-out: 2.22) | 0.236; 1.69 | 0.481; 1.67 | 0.671; 1.76 | 0.801; 1.91 |
| via barrel a = r/2 through the hole to a plane above at g2 = g: s | 0.018 | 0.207 | 0.309 | 0.390 |
| same, a = 0.3 r: s | 0.123 | 0.287 | 0.386 | 0.467 |

For comparison: cut-out hole (explicit mesh, MG) s = 1, kappa = 2; area rule s = 0.53 - 0.61, kappa = 1
(2 with the crowding factor when the field fills the polygon).

Cross-check of the two codes (thin plate; `out/e5c_cross.txt`): nothing above, r/g = 8 / 4 / 2 / 1 / 0.5:
s 0.689 / 0.530 / 0.352 / 0.200 / 0.103 (axisymmetric) against 0.683 / 0.523 / 0.344 / 0.196 / 0.101 (lattice,
phi 0.088); with a plane above, passive and driven, 8 more cases agree within 1 - 2.5 % in s and 3.5 - 7 % in m
(the lattice code converges from the other side in m).

A one-line fit of the open, thin case: `s = x/(x + 3.7)` (x = r/g; the constant is 3.5 - 4.3 over x = 0.5 - 32,
4.1 - 4.5 at 18 um, 4.4 - 4.8 at 35 um). Out-of-sample test on the lattice code (Table A, 24 cases, r = 0.2 mm,
phi 0.088 - 0.506, r/g 0.5 - 16): `(1 + s phi)/(1 - s phi)` with that s is within +-1.2 % of the 3-D L/L0 for
phi <= 0.35 (worst -3.3 % at phi 0.51), where the area rule is off by -16 .. +81 % and MG by +3.6 .. +172 %.
Capacitance on the same 24 cases: geometric `1 - phi` -1.6 .. -47 %, `electric_fill` -0.2 .. -4.2 %,
`1 - s phi` -0.1 .. +4.7 %.

Consequences.

- Inductance. A hole in one plate of an otherwise free pair raises the inductance by a fraction s of what the
  cut-out model says, s = 0.2 - 0.7 for r/g = 1 - 10. Explicit holes and MG (s = 1) overestimate the rise by
  1/s; the area rule is right near r/g = 4 - 5 only. The right value depends on the stack: what is above the
  plate, whether that pair carries current, and whether a barrel stands in the hole.
- High-frequency resistance. For one pair kappa is 0.8 - 1.3: close to the area rule WITHOUT the crowding
  factor; the cut-out value 2 (which the crowding factor was tuned to) is right only for a plate that feeds
  pairs on both sides (3.6 - 3.9 of 4). Surface-impedance estimate; needs a skin depth well below the plate
  thickness (above about 50 MHz for 18 um).
- Capacitance. `electric_fill` takes away slightly too much per hole for one pair (0.30 - 0.79 against
  0.19 - 0.71 hole areas; C 0.2 - 3.3 % low for phi <= 0.35) and too little under a second plane
  (1.04 - 1.58 against 1.22 - 1.71 for both gaps). Both are a few percent of C times phi.
- Double holes. Identical holes at the same place in both plates of a pair with alike surroundings: the
  mid-plane is a symmetry plane with B.n = 0 and constant potential, so each half is the one-sided problem at
  half the gap, s_both(x) = s(2x), m_both(x) = m(2x) (reasoned, then read from the table: r/g 2.5 -> s 0.55,
  m 0.56). The program multiplies two global factors instead (section 1).
- Which plate. For one pair the result cannot depend on which plate has the hole (mirror the stack). The
  program's answers differ by a factor of two to three (section 1).
- Not covered: the regime below a few MHz, where the current pattern is set by resistance and the field
  diffuses through the copper; finite conductivity at the hole edge; neighbouring traces and pads above the hole.

### 4.5 E6 - the deposit and a contact inside a field

`e6_deposit.py`, `out/e6_band.txt`, `out/e6_bga.txt`. Rule MG without crowding, so that the explicit reference
of E2 is the exact answer of what is tested. "kernel": a copper fraction that depends on position only (biweight
kernel of radius max(3 r, 1.5 x distance to the nearest hole), switch `HOLES_DEPOSIT=kde1.5`).

| board, variant | R(1 kHz): uniform / adaptive / fine |
|---|---|
| band, none cut, deposit on 32 faces (shipped) | -0.65 / +0.50 / +0.54 |
| band, none cut, kernel | -0.86 / +0.39 / +0.42 |
| bga, none cut, deposit on 32 faces | -0.97 / +3.58 / +3.09 |
| bga, none cut, kernel | -1.81 / +3.97 / +4.01 |
| bga, 32 nearest cut, deposit on 32 faces | +4.59 / +0.14 / +0.25 |
| bga, 32 nearest cut, kernel | +4.50 / +0.18 / +0.27 |

- The shipped deposit does depend on the mesh (bga: +3.58 % adaptive, +3.09 % fine); the position-only field
  does not (+3.97 %, +4.01 %). But the value it converges to is 4 % off: the error is not the deposit, it is the
  model of a contact inside a homogenised field. The pin stands in solid copper up to the first rim (0.32 mm
  here); a homogenised sheet makes its logarithmic spreading resistance 1/k larger. Estimate:
  (1/0.53 - 1) ln(0.316/0.05)/(2 pi) = 0.26 squares, about 3.5 - 7 % of the loop, against the observed +3.6 .. +4.0 %.
- Cutting the antipads nearest to the terminals, as the shipped code does, removes it (+0.14 %). With them cut,
  the two deposits are the same within 0.05 %.
- A crude "solid core around the pin" (switch `HOLES_CORE`) brought the bga error to +1.1 .. +1.7 % or -0.9 %
  depending on the core radius and the mesh: direction confirmed, not a usable rule as written.
- Kernel width 1.0 / 1.5 / 2.5 on band: +0.60 / +0.39 / -0.06 %; the last one ran one pass on 1,001 triangles, so
  I do not read it as better.

### 4.6 E8 - separate factors for R, L and the skin resistance (prototype)

Private copy, switch `HOLES_SPLIT="s,h"`: DC resistance by MG, inductance by `(1 + s phi)/(1 - s phi)`,
high-frequency resistance by `(1 + h phi)/(1 - h phi)`; faces are grouped by phi in steps of 0.02 and each group
gets its own ("metal", tau, skin) key (`tau = ell/r x k_R/k_L`). 25 lines in `variant/pi_analyzer/mesh.py`; pins,
wells and the coupling bridge still use the polygon's key. `HOLES_MASS=<m>`: local capacitance x (1 - m phi).
`e8_split.py`, `out/e8_band.txt`, `out/e8_bga.txt`. There is NO board-level 3-D reference: the table says what
each model predicts. Ratio to the solid board (band; solid: 6.600 mOhm, 659.4 pH at 30 MHz, 1.950 GHz):

| model | R(1 kHz) | ReZ(100 MHz) | L(30 MHz) | L(300 MHz) | first open peak | CPU s |
|---|---|---|---|---|---|---|
| every hole cut (cut-out model) | 1.199 | 1.187 | 1.164 | 1.192 | 1.540 GHz | 21.6 |
| shipped | 1.112 | 1.195 | 1.111 | 1.113 | 1.675 GHz | 0.5 |
| 32 cut, MG, no crowding | 1.208 | 1.195 | 1.170 | 1.200 | 1.525 GHz | 0.5 |
| 32 cut, split s 1, h 1 (check: must equal the line above) | 1.208 | 1.195 | 1.170 | 1.200 | 1.525 GHz | 0.5 |
| 32 cut, split s 0.38, h 0.43 (one pair, r/g 2.5, 18 um) | 1.208 | 1.073 | 1.080 | 1.090 | 1.730 GHz | 0.6 |
| same, local capacitance by m = 0.52 / 0.39 | 1.209 | 1.073 | 1.080 | 1.090 | 1.770 / 1.780 GHz | 0.6 |
| 32 cut, split s 0.61, h 0.90 (plate feeding two pairs), m 0.52 | 1.208 | 1.164 | 1.113 | 1.124 | 1.695 GHz | 1.0 |
| shipped rule, local capacitance by m = 0.52 | 1.113 | 1.196 | 1.111 | 1.113 | 1.715 GHz | 0.5 |

- The grouping works through the reduction and the sweep without a visible cost, and the s = 1, h = 1 case
  reproduces MG to 0.01 %.
- The shipped local capacitance is `1 - phi` times a polygon-wide renormalisation: on this board the field gets
  0.74 of the solid value and the solid copper 1.065 (the total is right). A local `1 - m phi` with the m that
  `electric_fill` already uses keeps the total without renormalising and moves the resonance by +2.4 %.
- The three pictures predict clearly different first resonances of the open band board: 1.54 GHz (cut-out
  model), 1.675 GHz (shipped), 1.77 - 1.78 GHz (3-D cell values for this stack), 1.95 GHz (no holes). This is
  the test that decides (section 6).
- On bga (field around the port only) the spread is smaller: L(30 MHz) x 1.133 (every hole cut), 1.117
  (shipped), 1.098 (split, one pair); first peak 1.815 / 1.865 / 1.895 GHz.

## 5. Verdicts

By quantity.

- DC resistance of a perforated sheet. Area rule: 17 - 35 % low inside a field of phi 0.2 - 0.5 (independent
  bounds). MG: within 0.4 % on lattices up to phi 0.35, 2 - 7 % low for random patterns at phi 0.2 - 0.4.
  Improvement confirmed for the sheet's own resistance. On a board the benefit is mixed up with two other
  defects of the DC path (holes of the return plane not counted; 2 P + G), which are larger.
- Inductance. No single factor is right. Cut-out (explicit holes, MG): overestimates the rise by 1/s
  (s 0.2 - 0.7 for one pair); area rule: right near r/g 4 - 5, +9 .. +43 % of L for r/g <= 2 at phi 0.2 - 0.35,
  -9 .. -16 % at r/g 16. A rule `(1 + s phi)/(1 - s phi)` with s from r/g reproduces the 3-D lattice cell to
  1.2 % (one pair, phi <= 0.35), but s depends on the stack (0.02 - 0.87 over the cases computed).
- High-frequency resistance. One pair: area rule without the crowding factor is closest (kappa 0.8 - 1.3
  against 1); plate between two driven pairs: the cut-out value (which the crowding factor approximates) is
  right. Low stakes: it only changes the damping of resonances.
- Capacitance. `electric_fill` is within 0.2 - 3.3 % of the 3-D cell for one pair (phi <= 0.35). Larger errors
  come from how it is applied: double counting of holes present in both plates (-5 % of C on the test board),
  whole-sheet instead of overlap area, and the local distribution (resonance +2.4 %).

By candidate (details and evidence in the structured result).

| candidate | verdict |
|---|---|
| A. MG for the single stiffness factor, crowding off | worse as a whole: fixes DC R, moves L and HF R from the area rule to the cut-out value, which the 3-D cell contradicts for one pair (+8 .. +93 % against -16 .. +43 %) |
| B. separate factors R / L / HF R per group of faces (+ local C by 1 - m phi) | promising: prototype runs, no extra cost; matches the 3-D cell by construction; needs a stack-aware s and a board-level 3-D confirmation |
| C. every hole explicit, graded rings | no improvement: 100 - 380 triangles per hole (15 - 57 million for 150,000), and s = 1 |
| D. cheap explicit n-gons without rings | marginal: 41 triangles per hole for 1 % within the model (6 million for 150,000); 7 per hole is as wrong as the area rule; still s = 1 |
| E. position-only copper fraction instead of the 32-face deposit | marginal: removes a 0.5 % mesh dependence, no accuracy gain |
| F. keep the nearest antipads explicit around every terminal | confirmed as necessary (with MG: +3.6 % -> +0.14 %); the budget rule for boards with many terminals was not tested |
| G. treat both plates alike, locally (holes of the facing sheet, double holes, overlap area) | promising: the defects are measured (section 1), the fix was not prototyped |
| H. drop the crowding factor | no improvement alone (HF R -7.8 % against the explicit mesh); only together with B |
| I. ignore small openings in the AC model (the default of the SIwave settings in PyEDB, and KiPI away from the rail) | worse than the shipped rule for r/g >= 2 (3-D cell, phi 0.196: L -12.8 % at r/g 2, -18.9 % at 4, against +8.6 % and +1.1 % for the area rule), closer than it for r/g <= 1 (-7.5 % against +15.2 %); within the model R -16.9 %, first resonance +24.8 % on the band board |

## 6. What I would do, in this order

1. Decide the physics with one board-level 3-D computation before touching the factor: the open band board
   (`HOLES/boards/e2_band_open.spd`, first parallel resonance) separates the three pictures by 9 - 15 %
   (1.54 / 1.675 / 1.77 - 1.78 GHz; solid 1.95 GHz). A full-wave solver is the reference; PowerSI would only tell
   which picture PowerSI uses. Such checks are left as
   a document for Codex on the offline machine - this one belongs there if the ref3d track cannot run it.
2. Independently of 1: correct the wording of `docs/adaptive-mesh.md` section 09 (the 7 - 13 % is a whole-strip
   figure; the inductance argument holds for one-sided pairs with r/g <= 8 only).
3. Do not switch the single factor to MG (candidate A).
4. If 1 confirms the 3-D cell values: implement B and G together (per-group keys; s, h, m from r/g and the stack;
   holes of both plates deposited on the same mesh; no global gap factor; no renormalisation of the mass).
5. Keep the explicit nearest antipads (F); check the budget `max(32, min(400, 8 x terminals))` on a board with
   many terminals inside fields.
6. Hand the DC findings (2 P + G, dependence on the sweep, return-plane holes without effect on R) to the
   plane-pair / GND tracks.

## 7. Not done, unverified, open

- No comparison with real boards, PowerSI, measurement or a board-level 3-D field solution.
- The 3-D cells are quasi-static and loss-free (perfect conductors); the transition regime below about 10 MHz
  (skin depth comparable to the plate, resistance-limited current pattern) was not computed.
- s for a hole with a barrel AND a driven upper pair, for pads or traces above the hole, for non-round
  openings, and for holes of different size in the two plates: not computed.
- The double-hole values come from a symmetry argument plus the one-sided table, not from a dedicated run.
- Hexagonal-lattice board (`bandhex` in `e2_boards.py`) was not run; hexagonal lattices are covered by E1 only.
- No board with many terminals inside a field; the explicit budget rule is untested at scale.
- Memory and time for millions of triangles were extrapolated linearly from 160,000, not measured.
- Papers were not read in full (hosts not reachable); see the levels in section 3.
- The cause of the DC findings was not traced in `ground.py`.
- The sibling tracks' 3-D tools (`research/ref3d`) were not used: still being built and not validated when this
  track ran.

Open questions: which stack cases occur on the user's boards (one-sided pair, plane between two return planes,
barrels in most holes) - this decides how much B is worth; how PowerSI treats antipad fields; whether the
frequency dependence of s between the resistance-limited and the skin regime matters below 10 MHz.

## 8. Reproduction

```
cd research/holes
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=.venv/bin/python
$PY cell2d.py                                   # self-check of the bounds
$PY e1_unitcell.py ...                          # E1 (see its docstring; outputs out/e1_*.txt)
$PY e2_boards.py band ref; $PY e2_boards.py band a   # E2: BOARD in band, band06, bga, bgafine; GROUP ref, a, b, b2, c, lite
$PY fv3d.py check; $PY fv3d.py A 0.8; $PY fv3d.py A 0.6 1.2 0.5; $PY fv3d.py B 0.8 0.6; $PY fv3d.py B 1.2; $PY fv3d.py C 20 10 5
$PY e4_cost.py; $PY axi.py; $PY axi2.py; $PY e5c_cross.py
$PY e6_deposit.py bga a; $PY e6_deposit.py bga e; $PY e6_deposit.py bga b; $PY e6_deposit.py band a
$PY e7_side.py; $PY e8_split.py band; $PY e8_split.py band 7; $PY e8_split.py bga
$PY dc_check.py; $PY dc_check2.py; $PY dc_check3.py
```

Switches of the private copy (`variant/pi_analyzer/apertures.py: switch`, all off by default = shipped
behaviour): `HOLES_LIMIT` (number cut), `HOLES_SHAPE` (`ring16`, `N`, `N+rings`), `HOLES_RULE` (`area`, `mg`,
`none`), `HOLES_MASS` (`area`, `solid`, or m), `HOLES_DEPOSIT` (faces, or `kde<k>`), `HOLES_CROWD` (`on`, `off`),
`HOLES_CORE` (solid core around pins), `HOLES_SPLIT` (`s,h`). The private copy differs from the repository only
in `apertures.py` and `mesh.py`; with no switch set it returns the shipped program's |Z11| exactly
(`same_check.py`, `out/same_check.txt`: largest relative difference 0.0 on three boards, six frequencies). Research-only dependencies: Shewchuk Triangle (wrapper in
`<scratch>/verify-fem/pylib`), pyamg; neither is proposed for the product.

## 9. Notes for the synthesis

- Learned here: the fetch tool cannot reach ar5iv.arxiv.org, scholarsmine.mst.edu, par.nsf.gov,
  epsilon.ece.gatech.edu from this environment; GitHub REST code search works.
- Learned here (E7, dc_check3): the program's 1 kHz resistance of a two-plane board is 24 - 47 % above P + G and
  changes with the top frequency of the sweep; holes in the return plane do not change it.
- Learned here (E5, E3): the inductance effect of an antipad is a fraction s = 0.2 - 0.9 of the cut-out value,
  set by r/g and the stack.
- Offline checks for Codex are collected in `docs/offline-verification.md` and
  `tests/real_boards.py`.
