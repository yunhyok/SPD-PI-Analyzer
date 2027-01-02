# ref25d: an exact 2.5D multilayer plane reference

Research tool, not part of PI Analyzer. numpy, scipy and shapely only (the program's venv has them);
none of the physics is imported from `pi_analyzer`.

| file | what it is |
|---|---|
| `mlplane.py` | the reference: P1 finite elements on one conforming triangular mesh, all sheets coupled |
| `cavity.py` | analytic series: `zcavity` (one rectangular plane pair), `zstack` (N rectangles of one outline), helpers |
| `example.py` | smallest complete use of `mlplane` (GND / PWR / GND, slot, capacitor, stitching vias) |
| `scripts/cases.py` | the seven boards (a)-(g) once, as an SPD file for the program and as a `mlplane.Board` |
| `scripts/run_program.py`, `run_all_program.sh` | PI Analyzer v0.4.0 on a case (copy in `variant/`; `variant_gnd0/` is the diagnostic copy) |
| `scripts/run_reference.py`, `run_all_reference.sh`, `merge.py` | `mlplane` on a case, in frequency blocks |
| `scripts/series.py` | the analytic answer of a case (all but f) |
| `scripts/compare.py`, `summary.py`, `lumped.py` | tables: program and reference meshes against the best reference; loop L, R and resonances |
| `scripts/homogenised.py`, `cross_sheet.py`, `dc_limit.py` | what explains the differences: the board `pair_planes` describes, transfer through a shared sheet, sheets conducting on their own |
| `scripts/validate.py`, `check_stack.py` | mesh convergence of `mlplane` against the series (one pair, three sheets) |
| `fasthenry/` | FastHenry (3D quasi-static, research use only: non-commercial licence) built from source; `fh_planes.py`, `fh_slot.py`, `results*.txt` |
| `out/` | every number quoted in `REPORT.md` |

Self-checks: `python cavity.py`, `python mlplane.py`, `python scripts/check_stack.py`.
Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1` (SuperLU is serial anyway).

## The model

Unknown: the potential of every copper sheet at every mesh node under it. Where m sheets lie over
each other there are m - 1 cavities. Cavity i (between sheets i and i+1) has the voltage
v_i = V_i - V_(i+1) and the sheet current K_i, flowing on the lower face of sheet i and back on the
upper face of sheet i+1:

    -grad v_i = (jw mu0 d_i + z11(i) + z11(i+1)) K_i - z12(i) K_(i-1) - z12(i+1) K_(i+1)
    div K_i + jw eps0 er_i (1 - j tand_i) / d_i  v_i = current injected between the two sheets
    z11 = (g/sigma) coth(g t),  z12 = (g/sigma) / sinh(g t),  g = sqrt(jw mu0 sigma)

z11, z12: a sheet of thickness t with current on both faces (exact 1D diffusion through the
thickness; both 1/(sigma t) at DC, z12 -> 0 and z11 -> (1+j)/(sigma delta) above). So the DC
resistance, the internal inductance, the skin effect and the screening between the two faces of a
sheet are in one expression; nothing is fitted.

What follows from that and is not a choice of the code:

* copper that faces no other copper carries no current and has no unknowns there;
* the net current of a column of sheets is zero (no field above the top or below the bottom sheet);
* where a middle sheet is absent (aperture, sheet edge) the cavities above and below are one cavity,
  and current passes from one face of a sheet to the other around its edge;
* edges are open (magnetic wall); fringing is neglected.

Discretisation: linear triangles, element matrix `(B' inv(Zcol) B) x K_T + (B' diag(Y) B) x M_T`
(B: difference matrix of the column). `mass="mixed"` (mean of consistent and lumped mass) is the
default of the runs here: it has the smallest error above 1 GHz (`out/validate_coarse.txt`).

Contacts are equipotential discs of radius r on a locally fine mesh: node rings around the disc,
geometric from the disc out to the grid spacing, the first ring placed so that the ring zone has
exactly the resistance of the annulus around the true disc (`rings`). No point-contact formula.

## Input

```python
from mlplane import Board, connect
b = Board()
b.copper("TOP", 35e-6, 5.8e7)            # from the top: name, thickness m, conductivity S/m
b.dielectric(100e-6, 4.2, 0.02)          # between this copper and the next: thickness, er, tan delta
b.copper("BOT", 35e-6, 5.8e7)
s0 = b.sheet("TOP", polygon0)            # shapely Polygon / MultiPolygon in metres, holes allowed
s1 = b.sheet("BOT", polygon1)            # several sheets on one layer are allowed if they do not overlap
b.port("P1", x, y, radius, s0, s1)       # vertical current source from sheet s1 to sheet s0 at (x, y)
b.branch(x, y, radius, s0, s1, z)        # via or part: z(w) in ohm, or None for an ideal tie
Z = b.solve(freqs, h=0.5e-3, ntheta=32, mass="mixed")   # (F, ports, ports) ohm
```

* Stack: `copper`, `dielectric`, `copper`, ... A copper layer that is absent in a column is replaced
  by resin of the dielectric below it, its thickness added to the gap.
* Vias: `branch(..., z=lambda w: R + 1j * w * L)` or `z=None`. The barrel itself is not modelled:
  its R and L are what you pass. A sheet that a port or branch passes without connecting to it is
  one floating potential over the disc (the rim of an anti-pad of the size of the disc).
* Ports and branches are vertical: both ends at one (x, y). A part whose pads are apart needs two
  vertical branches and its own series model, or a different tool.
* `connect(Z, keep, links, loads)` closes ports afterwards: `loads=[(k, z)]` puts z across port k,
  `links=[(a, b, z)]` joins two ports that share one terminal through z (a via through a sheet).
  The boards here get their vias and shorts this way, so the program and the reference are
  compared on the same bare multiport and the program's own via model stays out.
* `solve(..., surface="decoupled")` sets z12 = 0, `"none"` removes conductor loss; `info={}` returns
  node, triangle and unknown counts; `mesh=(points, triangles)` takes your own mesh.

Mesh rules the code checks (an `AssertionError` says which): every sheet outline must be a chain of
mesh edges (outlines closer than h to each other fail), a contact must be farther from every outline
than its ring zone, about `(ntheta / 2 pi + 0.6) h` (3.0 mm for h 0.5 mm and ring 32, 5.65 mm for
h 1 mm and ring 32), discs must not overlap.

Cost (one core of a machine shared with other jobs, `out/reference_runs.txt`): 21,000 to 26,000 nodes
for the 80 x 50 mm boards at h 0.5 mm; 0.1 to 0.45 s a frequency with two sheets, 1.7 to 2.3 s with
three; 0.4 to 0.7 GB.

## The analytic module

```python
from cavity import zcavity, zstack
Z = zcavity(f, a, b, d, er, tand, [(x, y, radius), ...], t=(t_up, t_low), sigma=(s_up, s_low))
Z = zstack(f, a, b, [(t, sigma), ...], [(d, er, tand), ...], [(x, y, radius, plus, minus), ...])
```

`zcavity`: open rectangle a x b, round ports, loss in both conductors and the dielectric; the double
cosine series evaluated as a single sum (the other direction in closed form), so a 40 um port costs
1e4 terms. `zstack`: the same for N sheets of one outline with the two-sided sheet impedance
(eigen-decomposition of Zc Yc; every eigen-voltage is one scalar cavity). For N = 2 it is `zcavity`.
Ports are rings of uniform current that other currents pass through; an equipotential disc differs
from that by about (radius / distance)^2.

## Comparing with the program

`scripts/cases.py` holds each board once. `write_spd(name)` writes the SPD file (nodes straight on
the sheets, no vias, no parts), `board(name)` the `mlplane.Board`; `views` say which ports are kept,
shorted or joined and which matrix entries form a group.

    cd scripts
    ./run_all_program.sh                       # v0.4.0, three mesh modes, and the GND-sheet diagnostic
    python series.py                           # exact answer for a-e and g (zcavity / zstack)
    ./run_all_reference.sh "ref 0.5 32" a b c d e f g      # mlplane, tag, h in mm, nodes a ring
    python compare.py d  > ../out/compare_d.md # base: series where it exists, else mlplane
    python summary.py    > ../out/summary.md

To test another version of the program, copy its `pi_analyzer` folder to `NAME/pi_analyzer` next to
`variant/` and run `VARIANT=NAME TAG=tag python run_program.py CASE MODE`; add `(label, "tag_{}_mode")`
to `ROWS` in `compare.py`.

## How far it can be trusted

Against the analytic series (`out/validate_*.txt`, `out/check_stack.txt`, `out/compare_*.md`):

* one plane pair, h 0.5 mm, ring 32 (case a): loop inductance and resistance with a shorted port
  within 0.12 %; bare self impedance within 0.01 % below 100 MHz; above 100 MHz median 0.10 to 0.15 %,
  maximum 2.3 % (0.1 to 1 GHz) and 0.65 % (1 to 3 GHz). The maxima sit on the sharp minima between
  resonances, where a small shift in frequency is a large relative change;
* three sheets, 0.1 mm discs (`check_stack.py`): every entry within 0.23 % from 10 kHz to 600 MHz,
  including the transfer between two cavities through a sheet (7.8e-5 ohm next to 2e5 ohm of self
  impedance at 10 kHz). The 0.12 % from 100 kHz up is the difference between discs and rings, not mesh
  error: it falls with the radius (0.46 % at 0.2 mm, 0.01 % at 25 um). Cases d, e, g (40 um discs):
  medians at most 0.38 %, maxima up to 6.2 % (on the resonances of the stitched case d);
* not monotonic in h: the error is set by the transition from the rings to the grid (h 1 mm and
  0.35 mm with ring 32 happen to be better than 0.5 mm at low frequency: 0.006 %, 0.005 % against
  0.11 %). Use two meshes and quote the difference.
* Entries smaller than about 1e-11 of the self impedance are below the resolution of the solver
  (`solve(..., deflate=False)`, the plain nodal system, loses them already at 1e-7: see REPORT.md).

Limits against 3D, none of them visible in a comparison with the series:

* Fringing at sheet edges. FastHenry on a 20 x 20 mm pair: the spreading inductance between two
  vias is 0.9 to 1.8 % (gap 0.125 mm) and 2.5 to 4.3 % (gap 0.5 mm) below the 2.5D value, the
  spreading resistance within 1 % (`fasthenry/results.txt`).
* Facing sheets of different outline, below about 1 MHz. The model ties the current of a sheet to
  the opposite current of the sheet it faces. The field enforces that only when the inductance of
  a net current of the column outweighs the sheet resistance. Below, each sheet conducts on its own.
  FastHenry, 20 x 20 mm pair with a 1 x 12 mm slot in one plane, path across the slot
  (`fasthenry/results_slot_sweep.txt`): resistance 0.77 of the 2.5D value up to 10 kHz, 0.94 at
  100 kHz, 1.02 at 1 MHz; inductance 6.1 times the 2.5D value up to 1 kHz, 2.2 times at 100 kHz,
  1.03 times at 1 MHz. On the boards here (`out/dc_limit.txt`) the 2.5D resistance at 100 kHz is
  3 % (b) and 12 % (f, across the slot) above that of independent sheets; nothing for equal outlines.
* Apertures, above that. Copper over a slot of the facing sheet is dead in the model: no current
  crosses the slot. FastHenry in the inductive limit (`fasthenry/results_slot.txt`): the inductance
  across a slot 1 mm wide is 2.5 % below the 2.5D value at a gap of 0.125 mm (beyond the 1.5 % of
  the same pair without slot), and 11 % below at a gap of 0.5 mm. The model holds while the gap is
  small against the slot. Case (f): gap 0.1 mm, slot 4 mm.
* Via barrels, anti-pads, pads: not modelled. A branch is the impedance you pass between two discs.
* No radiation, no coupling through the air around the board, no field above the top or below the
  bottom sheet, so no common-mode current of the stack.
* Horizontal current paths other than sheets (traces, parts with pads apart) are not in it.
