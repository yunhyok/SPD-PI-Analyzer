"""First resonance of cavity_small against the air margin (first-order absorbing boundary).  usage: margin_table.py"""
import json, glob
import numpy as np
from metrics import features

rows = []
for path in sorted(glob.glob("out/fem_cavity_small_n*.npz")) + sorted(glob.glob("out/fem_cavity_small_m*.npz")) + ["out/series_cavity_small_closed.npz"]:
    d = np.load(path)
    f, z = d["f_ghz"], d["z"][:, 0, 0]
    s = (f >= 4.9) & (f <= 5.8)
    f, z = f[s], z[s]
    i = int(np.argmax(abs(z)))
    a, b, c = np.log(abs(z[i - 1 : i + 2]))
    dd = 0.5 * (a - c) / (a - 2 * b + c)
    fpk, zpk = f[i] + dd * (f[i] - f[i - 1]), float(np.exp(b - 0.25 * (a - c) * dd))
    # loaded Q from the half-power width of Re Z
    re = z.real
    half = re.max() / 2
    above = np.flatnonzero(re >= half)
    lo = np.interp(half, [re[above[0] - 1], re[above[0]]], [f[above[0] - 1], f[above[0]]])
    hi = np.interp(half, [re[above[-1] + 1], re[above[-1]]], [f[above[-1] + 1], f[above[-1]]])
    info = json.loads(str(d["info"])) if "info" in d else {}
    args = json.loads(str(d["args"])) if "args" in d else {}
    rows.append((path.split("/")[-1], args.get("margin", "-"), info.get("dofs", "-"), fpk, zpk, re.max(), fpk / (hi - lo)))
print("| run | margin mm | unknowns | peak f GHz | peak |Z| ohm | max Re Z ohm | Q from the width of Re Z |")
print("|---|---|---|---|---|---|---|")
for r in rows:
    print(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]:.4f} | {r[4]:.3f} | {r[5]:.3f} | {r[6]:.1f} |")
