"""Where do two reference levels differ? python refdiff.py board levelA levelB"""
import sys
import numpy as np
import ana, h
board, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
za, ca, hz = ana.load_ref(board, a)
zb, cb, _ = ana.load_ref(board, b)
d = np.load(h.OUT / f"rref_{board}_{b}_4.npz")
print(board, "cells", ca, cb, "ROM warned:", [bool(d[k]) for k in d.files if k.startswith("warned_")])
n = za.shape[1]
for i in range(n):
    ya, yb = abs(za[:, i, i]), abs(zb[:, i, i])
    e = abs(ya / yb - 1)
    top = np.argsort(e)[-4:][::-1]
    # local character: peak, valley or slope of |Z| of the finer level
    def kind(k):
        lo, hi = max(k - 3, 0), min(k + 4, len(hz))
        if yb[k] >= yb[lo:hi].max() * 0.98: return "peak"
        if yb[k] <= yb[lo:hi].min() * 1.02: return "valley"
        return "slope"
    print(f" port {i}: median {100*np.median(e):.4f}% | below 10 MHz max {100*e[hz<1e7].max():.4f}% | 10-300 MHz max {100*e[(hz>=1e7)&(hz<3e8)].max():.4f}% | above max {100*e[hz>=3e8].max():.3f}% | worst: " + "; ".join(f"{hz[k]/1e6:.1f} MHz {100*e[k]:.2f}% {kind(k)} |Z|={yb[k]:.3g}" for k in top))
# resonance shift: frequencies of the extrema of |Z11| in both, by parabola through log|Z|
from scipy.signal import find_peaks
def ext(y):
    out = []
    ly = np.log(y)
    for s in (1, -1):
        idx, _ = find_peaks(s * ly, prominence=0.3)
        for k in idx:
            if 0 < k < len(y) - 1:
                den = ly[k - 1] - 2 * ly[k] + ly[k + 1]
                off = 0.5 * (ly[k - 1] - ly[k + 1]) / den
                out.append((k + off, s, np.exp(ly[k] - 0.25 * (ly[k - 1] - ly[k + 1]) * off)))
    return sorted(out)
ea, eb = ext(abs(za[:, 0, 0])), ext(abs(zb[:, 0, 0]))
step = np.log(hz[1] / hz[0])
if len(ea) == len(eb):
    print(" extrema of |Z11| (frequency of level B, shift A-B in %, height ratio A/B):")
    print("   " + "; ".join(f"{hz[0]*np.exp(step*kb)/1e6:.1f}MHz {'pk' if s>0 else 'vl'} df {100*(ka-kb)*step:+.3f}% h {ya_/yb_:.3f}" for (ka, s, ya_), (kb, _, yb_) in zip(ea, eb)))
else:
    print(" extrema count differs", len(ea), len(eb))
