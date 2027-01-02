"""dc_check with different frequency lists: does R(1 kHz) of the solid two-plane board depend on the sweep?

Independent values (dc_check.py): P + G = 5.3274 mOhm, 2 P + G = 7.8462 mOhm, 2 P = 5.4457 mOhm.
usage: python dc_check3.py     (out/dc_check3.txt)
"""
import numpy as np

import e2_boards as e2
import hb

text, _ = hb.band(short=True, holes=False)
path = hb.write("solid_short", text)
thick = hb.write("solid_GND180um", text.replace("Signal$G Thickness = 18u", "Signal$G Thickness = 180u"))
out = open(hb.HERE / "out" / "dc_check3.txt", "w")
for label, hz in (("1 kHz, 10 kHz", [1e3, 1e4]), ("1 kHz .. 1 MHz", [1e3, 1e4, 1e5, 1e6]), ("1 kHz .. 100 MHz", [1e3, 1e5, 1e7, 1e8]),
                  ("1 kHz .. 3 GHz (4 points)", [1e3, 1e6, 1e8, 3e9]), ("list of E2 (to 3 GHz)", e2.HZ)):
    row = f"{label:28s}"
    for name, p in (("GND 18 um", path), ("GND 180 um", thick)):
        for mesh in ("uniform", "adaptive"):
            r = hb.run(p, np.asarray(hz, float), mesh)
            row += f" | {name} {mesh}: {r.z[0, 0, 0].real * 1e3:.4f} mOhm"
    print(row, flush=True)
    out.write(row + "\n")
