"""E7: which plate carries the hole field, and how the shipped program answers.

The band board of E2 (field of 418 antipads, r 0.25 mm, pitch 0.8 mm, phi 0.307 in the field, gap 0.1 mm) with the
field in the power plane P, in the return plane G, or in both (same places). In the quasi-static view of a
plane pair (axi.py, fv3d.py) the inductance and the capacitance of the pair do not depend on which of the two
plates is perforated; only the DC resistance does (the perforated sheet's own resistance rises).
Printed: ratio to the solid board of R(1 kHz), Re Z(100 MHz), L(30 MHz), L(300 MHz), C(1 MHz), first open peak f.
usage: python e7_side.py       (out/e7_side.txt)
"""

import numpy as np

import e2_boards as e2
import hb

W, H = 40.0, 20.0


def make(where, caps=True, short=False):
    xy = hb.lattice(12.0, 28.0, 1.0, H - 1.0, 0.8, 0.25)
    power = f"Box1::V+ 1mm 1mm {W - 2}mm {H - 2}mm" + ("\n" + hb.circles(xy, 0.25) if "P" in where else "")
    ground = f"Box9::G+ 0mm 0mm {W}mm {H}mm" + ("\n" + hb.circles(xy, 0.25, net="G") if "G" in where else "")
    ports = [(6.0, H / 2, 6.8, H / 2)]
    cap = [(W - 6.0, H / 2, W - 5.2, H / 2)] if caps else []
    return hb.board(power, W, H, ports, cap, ground=ground, cap=("1", "1p", "1u") if short else ("100n", "0.3n", "10m"))


def measure(where, mode, env):
    z, info = {}, None
    for config, args in (("short", dict(short=True)), ("open", dict(caps=False))):
        path = hb.write(f"e7_{where or 'solid'}_{config}", make(where, **args))
        r = hb.run(path, e2.HZ, mode, **env)
        z[config] = r.z[:, 0, 0]
        info = info or (hb.cells(r), hb.holes_line(r))
    z["caps"] = z["open"]
    return e2.scalars(z), info


def main():
    out = open(hb.HERE / "out" / "e7_side.txt", "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")
        out.flush()

    keys = ("r_dc", "r_100m", "l_30m", "l_300m", "c_1m", "f_peak")
    solid, _ = measure("", "adaptive", {})
    say("solid board: " + ", ".join(f"{k} {solid[k]:.4f}" for k in keys) + "  (mOhm, mOhm, pH, pH, pF, GHz)")
    say("ratio to the solid board:                      R(1 kHz)  ReZ(100M)  L(30M)   L(300M)  C(1M)    peak f   | power, GND triangles")
    for where in ("P", "G", "PG"):
        for label, mode, env in (("every hole cut (rings), adaptive", "adaptive", dict(limit=10**9)),
                                 ("shipped, adaptive", "adaptive", {}),
                                 ("none cut (area rule), adaptive", "adaptive", dict(limit=0))):
            s, (cells, line) = measure(where, mode, env)
            say(f"  holes in {where:2s}  {label:32s} " + "  ".join(f"{s[k] / solid[k]:7.4f}" for k in keys) + f"  | {cells[0]}, {cells[1]}")


if __name__ == "__main__":
    main()
