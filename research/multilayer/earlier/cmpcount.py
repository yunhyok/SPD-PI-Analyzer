"""python cmpcount.py prefix ref count.. : |Zii| and |Zij| of each count against ref"""
import sys, numpy as np
p, ref, rest = sys.argv[1], sys.argv[2], sys.argv[3:]
R = np.load(f"out/{p}_{ref}.npz"); hz = R['hz']; zr = R['z']
i = np.arange(zr.shape[1]); off = ~np.eye(len(i), dtype=bool)
for c in rest:
    z = np.load(f"out/{p}_{c}.npz")['z']
    e = abs(abs(z[:, i, i]) / abs(zr[:, i, i]) - 1) * 100
    bands = [(1e4, 1e6), (1e6, 1e7), (1e7, 1e8), (1e8, 5e8), (5e8, 1e9), (1e9, 1e11)]
    txt = ' '.join(f"{a/1e6:g}-{b/1e6:g}M {np.percentile(e[(hz>=a)&(hz<b)], 90):.2f}" for a, b in bands if ((hz>=a)&(hz<b)).any())
    print(f"{p} {c} against {ref}: median {np.median(e):.2f} P90 {np.percentile(e, 90):.2f} max {e.max():.0f} % | P90 by band: {txt}")
