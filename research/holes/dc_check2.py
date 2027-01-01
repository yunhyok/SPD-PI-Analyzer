"""dc_check with a ten times thicker GND plane: is the facing sheet inside the power sheet AND in the GND network?"""
import numpy as np, hb
from math import pi
text, _ = hb.band(short=True, holes=False)
thick = text.replace("Signal$G Thickness = 18u", "Signal$G Thickness = 180u")
assert thick != text
hz = np.array([1.0e3, 1.0e4])
rs = 1 / (18e-6 * 5.8e7) * 1e3
sp, sg = 2.6296, 2.5061            # squares from dc_check.py (independent P1)
via_p = 126.5e-6 / (5.8e7 * pi * 1e-8) * 1e3
for label, t, tg in (("GND 18 um", text, 18e-6), ("GND 180 um", thick, 180e-6)):
    r = hb.run(hb.write("solid_" + label.replace(" ", ""), t), hz, "adaptive")
    via_g = (126.5e-6 + 9e-6 + 100e-6 + tg / 2) / (5.8e7 * pi * 1e-8) * 1e3
    fixed = 2 * via_p + 2 * via_g + 0.001
    rg = sg / (tg * 5.8e7) * 1e3
    print(f"{label}: program {r.z[0,0,0].real*1e3:.4f} mOhm | P + G = {fixed + rs*sp + rg:.4f} | 2 P + G = {fixed + 2*rs*sp + rg:.4f} | P + G + G(pattern of P) = {fixed + rs*sp + sp/(tg*5.8e7)*1e3 + rg:.4f}")
