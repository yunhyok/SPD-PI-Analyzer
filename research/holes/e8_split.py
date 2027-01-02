"""E8: the split rule on whole boards (prototype in the private copy, switch HOLES_SPLIT = "s,h").

DC resistance by Maxwell Garnett, inductance by (1 + s phi) / (1 - s phi), skin-effect resistance by
(1 + h phi) / (1 - h phi), faces grouped by opening fraction in steps of 0.02 (one frequency function each).
Total capacitance as shipped (electric_fill). There is NO board-level 3-D reference here: the table gives what
each model predicts, as ratios to the solid board, so that a field solver or a measurement can decide.
  s = 1, h = 1 must reproduce "Maxwell Garnett, no crowding" (check of the prototype).
  s = 0.38, h = 0.43: isolated hole, r/g = 2.5, t = 18 um, nothing above (axi.py Table 2, axi2.py Table 1).
  s = 0.61, h = 0.90: the plate feeds two equal pairs (axi.py Table 3, axi2.py Table 2: kappa 3.62 of 4).
usage: python e8_split.py BOARD      BOARD in band, bga     (out/e8_BOARD.txt)
"""

import sys

import numpy as np

import e2_boards as e2
import hb

KEYS = ("r_dc", "r_100m", "l_30m", "l_300m", "c_1m", "f_peak", "z_peak")


def measure(name, mode, env, holes=True):
    make, kw = e2.BOARDS[name]
    z, info = {}, None
    for config, args in (("short", dict(short=True)), ("open", dict(caps=False))):
        text, _ = make(**kw, **args, holes=holes)
        r = hb.run(hb.write(f"e8_{name}_{config}_{'holes' if holes else 'solid'}", text), e2.HZ, mode, **env)
        z[config] = r.z[:, 0, 0]
        info = info or (hb.cells(r)[0], r.cpu)
    z["caps"] = z["open"]
    return e2.scalars(z), info


def main():
    name = sys.argv[1]
    out = open(hb.HERE / "out" / f"e8_{name}.txt", "a")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")
        out.flush()

    solid, _ = measure(name, "adaptive", {}, holes=False)
    say(f"[{name}] solid board: R(1 kHz) {solid['r_dc']:.4f} mOhm, Re Z(100 MHz) {solid['r_100m']:.3f} mOhm, L(30 MHz) {solid['l_30m']:.2f} pH, "
        f"L(300 MHz) {solid['l_300m']:.2f} pH, C(1 MHz) {solid['c_1m']:.2f} pF, first open peak {solid['f_peak']:.4f} GHz {solid['z_peak']:.2f} Ohm")
    say("ratio to the solid board:                              R(1 kHz) ReZ(100M)  L(30M)  L(300M)   C(1M)   peak f  peak |Z| | peak f GHz | power triangles, cpu s")
    mg = dict(rule="mg", crowd="off")
    rows = (
        ("every hole cut (rings), adaptive  [2-D cut-out]", dict(limit=10**9)),
        ("shipped (area rule, crowding, 32 cut)", dict()),
        ("shipped limit, Maxwell Garnett, no crowding", dict(**mg)),
        ("shipped limit, split s 1, h 1  [= line above]", dict(split="1,1", crowd="off")),
        ("shipped limit, split s 0.38, h 0.43  [one pair]", dict(split="0.38,0.43", crowd="off")),
        ("shipped limit, split s 0.61, h 0.90  [two pairs]", dict(split="0.61,0.90", crowd="off")),
        ("none cut, split s 0.38, h 0.43", dict(split="0.38,0.43", crowd="off", limit=0)),
        # Local capacitance x (1 - m phi) with the m of electric_fill for r/g = 2.5 (0.52): the total is then the shipped one
        # without the renormalisation, which otherwise moves capacitance from the field to the solid copper.
        ("shipped rule, local C by m 0.52", dict(mass="0.52")),
        ("shipped limit, split s 0.38, h 0.43, local C m 0.52", dict(split="0.38,0.43", crowd="off", mass="0.52")),
        ("shipped limit, split s 0.38, h 0.43, local C m 0.39", dict(split="0.38,0.43", crowd="off", mass="0.39")),
        ("shipped limit, split s 0.61, h 0.90, local C m 0.52", dict(split="0.61,0.90", crowd="off", mass="0.52")),
        ("none cut, split s 0.38, h 0.43, local C m 0.52", dict(split="0.38,0.43", crowd="off", mass="0.52", limit=0)),
    )
    for label, env in rows[int(sys.argv[2]) if len(sys.argv) > 2 else 0:]:
        s, (cells, cpu) = measure(name, "adaptive", env)
        say(f"  {label:50s} " + "  ".join(f"{s[k] / solid[k]:7.4f}" for k in KEYS) + f" | {s['f_peak']:.4f}     | {cells}, {cpu:.1f}")


if __name__ == "__main__":
    main()
