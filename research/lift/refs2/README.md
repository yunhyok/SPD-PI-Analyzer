# Sixteen more exact 2.5D references for research/lift/bench.py

The fourteen boards of `research/lift/ref` are simple stacks. These sixteen hold what real boards have: a plane very
close to one of its GND sheets, a rail on two layers, three and four GND sheets, a thick core, a slotted GND, two rails
on one layer, a rail above another one, a GND island, mixed dielectrics, thick copper, a GND wider than the rail, and
capacitors. All are synthetic.

| file | what it is |
|:---|:---|
| `cases2.py` | `TODO2`: the sixteen boards, in the format of `cases.TODO` |
| `boards2.py` | SPD text of a board: `boards.py` plus a permittivity per gap, several nets on a layer, parts. `python boards2.py`: the text of the old boards is unchanged |
| `exact2.py` | the reference solver: `exact25d.py` plus a permittivity per gap, parts, and a refinement of the solution. `python exact2.py`: self-check, 4 s |
| `run_ref.py` | `ref/ref_NAME.npz`: arrays `hz` and `z`, 61 logarithmic points, 100 kHz to 3 GHz |
| `run_mlplane.py` | the same boards with `mlplane.py` at 12 frequencies, and the difference to `exact2.py` at the same points |
| `check_shift.py`, `check_transfer.py`, `check_old.py`, `check_gnd.py` | what the largest differences are; the transfer between two nets; rounding in the fourteen old references; four GND sheets with one inductance each |
| `bench2.py` | a source tree against the references: `bench.py` for these boards |
| `variants.patch` | switches for lift b that show where its errors come from |
| `table.md` | the result, one section per board |
| `cases.py`, `boards.py`, `exact25d.py`, `mlplane.py` | are those of `research/multilayer` and `research/ref25d` |
| `out/` | `cross.txt`, `shift.txt`, `check_*.txt`, and the solutions behind them (`x_` exact2, `ml_` mlplane, `v040_`, `liftb_`, `variant_`) |

## Run

```
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python run_ref.py [NAME ..]                   # 20 s to 11 min a board on one core; skips what exists
python run_mlplane.py [NAME ..] [--ring 32]   # 15 s to 6 min a board; solves what is missing, prints the difference
python check_shift.py                         # 1 min, needs --ring 32; then bench2.py md
python bench2.py TREE TAG [NAME ..]           # TREE holds pi_analyzer/; 0.2 to 1 s a board
python bench2.py table TAG [TAG ..]           # text table of bench.py
python bench2.py md TAG [TAG ..]              # table.md (here: v040 liftb variant)

cp -r TREE_OF_LIFT_B copy && patch -p1 -d copy < variants.patch
SWITCH=sheet,gnd3,jump,bare python bench2.py copy variant rail2 rail2x     # switches per board: last section but one
```

All scripts are started in this folder. The `check_*.py` scripts say in their first lines what they take and write.

`bench2.py` stops when the program reads another board than the one that was meant: layers, parts, and per net the
sheets, their areas and the vias must be those of `cases2.py`. Both trees read all sixteen as meant.

## What each board tests

"GND ties" are twelve vias that join all GND sheets. Gaps in mm.

| board | stack | what it asks of a formulation |
|:---|:---|:---|
| `nearg` | G1 0.1 P 1.1 G2, ports P-G1 | shares of the image current 11 : 1, port to the near GND sheet |
| `nearg2` | the same, ports P-G2 | the same shares; the port current has to reach the near sheet through the ties |
| `rail2` | G1 PA G2 PB G3, 0.1 each, 4 power vias | one net on two heights, each sheet with its own GND sheets; three GND sheets |
| `rail2x` | the same, 0.05 0.2 0.1 0.3, 12 power vias | the same with unequal shares |
| `stack` | G1 0.1 PA 0.1 PB 0.2 G2, 12 power vias | two sheets of one net in one cavity: each hides the far GND sheet from the other |
| `seven` | G1 P G2 Q G3 R G4, 0.1 0.1 0.15 0.15 0.1 0.1 | three nets, four GND sheets; transfer between nets that only share GND |
| `deep` | G1 0.1 G2 0.1 P 0.4 G3 0.1 G4, ports P-G1 | a port that passes a GND sheet; four GND sheets |
| `core` | G1 0.1 P 0.1 G2 1.0 G3 0.1 Q 0.1 G4 | four GND sheets with a thick core between the two halves |
| `slotg` | P 0.1 G1 (slot 4 x 20 mm) 0.2 G2 | the return current meets a slot and another GND sheet below it |
| `split` | G1 0.1 P, Q 0.2 G2 | two nets on one layer, 1 mm apart |
| `over` | G1 0.1 P 0.1 Q (half of the area) 0.1 G2 | another net between a rail and its GND on a part of the area |
| `isle2` | P 0.1 G1 (half, 6 ties) 0.4 G2 | a rail whose next GND sheet changes at the rim of an island |
| `mixed` | G1 0.1 (er 4, tand 0.02) P 0.2 (er 3, tand 0.002) G2 | charge and current divide differently between the GND sheets |
| `thick` | 18, 70 and 35 um copper | slab impedance and GND sheets of unequal resistance |
| `wide` | P 20 x 15 mm between GND of 40 x 30 mm | return current and charge beyond the outline of the rail |
| `caps` | `ii12` with six parts of 100 nF, 15 mohm, 0.4 nH | parts between the rail and GND |

`isle2` has a third port (P-G2, outside the island) that was not asked for: without it nothing tests the half of the
rail that faces G2.

## How sure the references are

Two codes that share no matrix code solved every board: `exact2.py` (square lattice of 201.5 um, a node stands for a
land of 40 um) and `mlplane.py` (triangles, real 40 um discs), at 12 frequencies (`out/cross*.txt`, `table.md`).

* Most of the difference belongs to the polygons that stand for the discs in `mlplane.py`. With 16, 32 and (extrapolated
  with n^-2) infinitely many nodes the closed loop differs by 0.14 .. 0.42, 0.03 .. 0.10 and 0.01 .. 0.05 % in the
  median over the frequencies, and by 0.6 .. 17, 0.2 .. 3.9 and 0.1 .. 0.55 % at the worst one.
* Triangles of 0.2 mm instead of 0.3 mm raise the loop of `mlplane.py` again, by 0.04 % on `nearg2` and 0.05 % on
  `slotg` (`out/cross_h0.2_32.txt`). So away from a resonance the references are confirmed to about 0.1 %, not better.
* With 32 nodes these are above 1 %: a resonance at a frequency that differs by 0.06 % or less (`check_shift.py`; one
  shift leaves 0.6 % or less), and the transfer at 3 GHz on `rail2`, `deep`, `over`, `thick` and `caps` relative to
  itself (1.2 .. 2.0 %, extrapolated 0.3 % or less). `slotg` depends on the triangles as well: 1.1 % at 1.5 GHz with 0.3
  mm, 0.4 % there but 1.0 % at 600 MHz and 1 GHz with 0.2 mm. No difference pointed to an input that the two codes read
  differently.
* The transfer between two nets that share only GND is eight to nine decades below their own impedance at 100 kHz.
  `mlplane.py` loses it to rounding when the GND vias are inside its matrix (27 % off on `split`, useless on `core`).
  With the vias closed afterwards the two codes agree to 1.1 % from 100 kHz to 100 MHz, one entry of `seven` at 100 kHz
  to 3 % (`check_transfer.py`).
* `exact25d.py` has a similar rounding error: a constant potential meets a stiffness of 1e-16 of an entry and not zero,
  and a sheet of capacitance C divides it by (w C)^2. At 100 kHz the fourteen old references are off by up to 0.007 % of
  the open impedance, their closed loops by up to 0.003 % (`check_old.py`). They need no new run. `exact2.py` removes
  the error, because the transfers above are smaller than it; at 10 MHz the two differ by 2e-5 % or less.

## Where the errors of lift b come from

All numbers are in `table.md`. The loop or port resistance at 1 MHz is within 2.1 % of the exact one on fourteen boards
(`slotg` -4 %, `over` +10 %); v0.4.0 is 14 to 31 % off on all but `thick`. What is left has these causes, each followed
by the test that shows it. "variant" is lift b with `variants.patch`.

| board | cause | test |
|:---|:---|:---|
| `rail2`, `rail2x` | `lifts` refers a net to one height, that of the sheet with the largest capacitance. PA and PB face different GND sheets. Each sheet needs its own shares w; then the image changes its GND sheets at every power via, which puts the voltage sum (w_A - w_B) phi in series with the via and the same share of its current into the GND network. The lumped loop inductance of such a via goes, because the sheets carry its field. Three GND sheets take the exact inductances (D1, 0, D2) | `sheet,gnd3,jump,bare`: L 454 -> 357 pH (exact 366) and 573 -> 521.5 (520.7). `sheet,gnd3` without the jump leaves 345 and 710 pH |
| `stack` | the self term of PA counts the gap to G1 only, because PB hides G2, but its shares still count G2; the same for PB | `sheet,block`: L 748 -> 423 pH (450). The rest needs the mutual inductance of two sheets in one cavity |
| `deep`, `core`, `seven` | one inductance per GND sheet, half of its two cavity heights in parallel, is not exact beyond two GND sheets | `check_gnd.py`, 10 MHz: that form loses 106 pH on `deep` (lift b lacks 142, the rest was not traced), and 6, 6, 13, 55, 13 pH at the five ports of `core` and `seven` (lift b lacks 7, 5, 13, 55, 12) |
| `over` | the coupling of P and Q divides by the resistance of the rail alone, while the series term of the rail holds its images too; and Q counts as a GND sheet | `pairr`: L 411 -> 341 pH (307), closed error below 10 MHz 8.1 -> 4.0 % |
| `mixed` | the capacitance between the two GND sheets takes er 4 of the upper dielectric for the whole height | `gndc` (both in series): P90 in 1-3 GHz 38.9 -> 5.1 % open, 31.1 -> 7.9 % closed |
| `slotg`, `isle2` | one gap and one pair of shares for the whole sheet. The slot is only a gap that is 7 % larger, the island one that is twice as large (half of the sheet faces nothing that is counted) | `slotg` at 10 MHz: R 5.729 mohm is that of the plain pair `i` (5.728), not 6.260. L 351 pH, plain pair 330, exact 384 |
| `slotg`, `over`, `isle2` | both trees: open impedance 2.2, 18.4 and 19.3 % high at low frequency. Planes are paired only between neighbouring layers of the stack, so the capacitance across a layer that is empty at that place is missing | by hand from the areas: +2.25, +18.35, +19.3 % |

One inductance per GND sheet that fits the distances of all pairs (least squares, not negative) is exact for two and for
three sheets, but not a way out for four: on `core` it gives 124.5 pH where the coupled sheets have 68.1, because 1.0 mm
between the inner sheets and 0.2 mm beside them cannot both be met. On `deep` it is 13 % high, on `seven` within 4 %.

## What could not be done

* No closed loop on `split`, `core` and `seven`: their ports are on different nets. The table has the error of the whole
  matrix there, and R and L of every port from its open impedance.
* Above 100 MHz the transfers through a GND sheet (`core`, `seven`: 1e-10 ohm at 300 MHz and 1e-13 ohm at 1 GHz on
  `core`) have a number from `exact2.py` only.
* Pins and via ends are at one (x, y), so the loop of a capacitor mounting is not tested (`caps`). Nor are antipads:
  where a via passes a sheet, both reference codes make the land of 40 um one floating potential, and the SPD has no
  void.
* "Exact" means exact within the 2.5D plane-pair model: no fringing at edges and slots, no field of the barrels.
  `research/ref3d` has that.
* A finer lattice is not possible with the same 40 um land (pitch = land / 0.19852). The check against the
  discretisation is the other code.
* On the way: `research/ref25d/README.md` says that an absent copper layer is replaced by the dielectric above it. The
  code of `mlplane.py` takes the one below it (a pair with er 4 over an empty layer over er 3 has the capacitance of the
  second reading to seven digits), and `exact2.py` follows the code. No board here has both an empty layer and two
  dielectrics.
