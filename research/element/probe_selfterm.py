"""Pipeline cavity (port directly between the plane nodes) against the plane-pair series: what is the difference?"""
import sys
from math import pi
import numpy as np
HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
from analytic import impedance, sheet_admittances, MU
from boards import CAVITY_PORTS
r = np.load(HERE + "/out/expB_cavity_1_1_lumped_square_fixed.npz")
hz, z = r["hz"], r["z"]
ys, yc = sheet_admittances(hz, 18e-6, 5.8e7, 1e-4, 4.0, 0.02)
ports = [(x * 1e-3, y * 1e-3, 40e-6) for x, y in CAVITY_PORTS]
ref = impedance(hz, 0.060, 0.040, ports, ys, yc)
print("f[GHz]   |Z11| series  |Z11| pipeline  ratio   dZ11 = pipeline - series: Re [ohm], Im/(2 pi f) [pH]   |Z21| series  pipeline  ratio")
for k in np.unique(np.searchsorted(hz, [1e8, 2e8, 5e8, 1e9, 1.5e9, 2e9, 3e9, 5e9, 7e9, 1e10]).clip(0, len(hz) - 1)):
    d = z[k, 0, 0] - ref[k, 0, 0]
    print(f"{hz[k] / 1e9:6.3f}  {abs(ref[k, 0, 0]):10.4f}  {abs(z[k, 0, 0]):10.4f}  {abs(z[k, 0, 0]) / abs(ref[k, 0, 0]):6.3f}   {d.real:9.4f}  {d.imag / (2 * pi * hz[k]) * 1e12:9.2f}"
          f"      {abs(ref[k, 1, 0]):9.4f} {abs(z[k, 1, 0]):9.4f} {abs(z[k, 1, 0]) / abs(ref[k, 1, 0]):6.3f}")
for size in (5e-3, 10e-3, 20e-3, 30e-3):
    print(f"mu * (gap / 2) * ln(R / rho) / (2 pi) with R = {size * 1e3:.0f} mm, rho = 40 um: {MU * 0.5e-4 * np.log(size / 40e-6) / (2 * pi) * 1e12:.2f} pH")
