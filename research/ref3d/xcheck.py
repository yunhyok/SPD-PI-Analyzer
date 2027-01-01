"""FEM against FDTD on the same plate pair with the same conductivity loss.  usage: xcheck.py [board=cavity_thick] [fem tag=kappa] [fdtd tag=base]"""
import json, sys
import numpy as np
from metrics import poles

board, ftag, dtag = (sys.argv[1:] + ["cavity_thick", "kappa", "base"][len(sys.argv) - 1:])[:3]
a = np.load(f"out/fem_{board}_{ftag}.npz")
b = np.load(f"out/fdtd_{board}_{dtag}.npz")
f = b["f_ghz"]
za = a["z"][: len(f), 0, 0]
zb = b["z"].reshape(len(f), -1)[:, 0]
info = json.loads(str(b["info"]))
print(f"{board}: FEM {ftag} ({json.loads(str(a['info']))['dofs']} unknowns) against FDTD {dtag} (cells {info['cells']}, {info['timesteps_recorded']} recorded steps, {info['seconds']} s, end signal {info['u_end_over_max']:.1e})")
w = 2 * np.pi * f * 1e9
for label, z in (("FEM", za), ("FDTD", zb)):
    y = 1 / z
    k = int(np.argmin(abs(f - 0.5)))
    c = y[k].imag / w[k] * 1e12  # parallel C and G at 0.5 GHz: the loss is a conductance here
    g = y[k].real
    sel = (f > 3.0) & (f < 8.0)
    i = int(np.argmax(np.where(sel, abs(z), 0)))
    p = poles(f, z.reshape(-1, 1, 1), 0.9 * f[i], 1.1 * f[i])
    print(f"  {label:5s} C(0.5 GHz) {c:.3f} pF  G {g * 1e3:.4f} mS  first peak {f[i]:.3f} GHz |Z| {abs(z[i]):.2f} ohm  pole {p[0][0]:.4f} GHz Q {p[0][1]:.2f}  min Re Z {z.real.min():.3f}")
dev = abs(abs(zb) / abs(za) - 1)
for lo, hi in ((0.05, 1.0), (1.0, 6.0), (6.0, 12.1)):
    s = (f >= lo) & (f < hi)
    print(f"  |Z| FDTD / FEM - 1, {lo}-{hi} GHz: median {100 * np.median(dev[s]):.2f} %  P90 {100 * np.percentile(dev[s], 90):.2f} %  max {100 * dev[s].max():.1f} % at {f[s][np.argmax(dev[s])]:.2f} GHz")
