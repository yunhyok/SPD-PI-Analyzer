"""The program's indicator as an error estimate, and its goal-oriented product for transfer impedances.

python ana_est.py board,board,... [key=cur] [level=8]

By the identity Zij(fine) - Zij(coarse) = a(e_i, e_j) (dual.py) the error of Zii is the energy of the error of
port i's field, which the sum of the squared edge-jump indicators estimates up to a constant, and the error of
Zij is bounded by the face-wise product sum. Measured here at the six probe frequencies of every pass:
    effectivity  = sum_K eta_K(i)^2 / |Zii - Zii(reference)|
    product      = sum_K eta_K(i) eta_K(j) / |Zij - Zij(reference)|
A usable estimate has an effectivity that is stable across boards, passes and frequencies.
"""
import sys

import numpy as np

import ana
import h

names = sys.argv[1].split(",")
key = sys.argv[2] if len(sys.argv) > 2 else "cur"
level = int(sys.argv[3]) if len(sys.argv) > 3 else 8
allself, alltrans, allrel = [], [], []
print("board      ports | self effectivity: median  P10  P90   min   max | transfer product/true: median  P10  P90 | est. rel. self error / true Frobenius error at probes: median P10 P90")
for name in names:
    d, r = ana.load_run(name, key)
    ref, rc, hz = ana.load_ref(name, level)
    ref2, _, _ = ana.load_ref(name, level // 2)
    idx = ana.probe_idx(hz)
    prod = d[f"prod_{r}"]            # [pass, probe, i, j]
    zs = d[f"zsteer_{r}"]            # [pass, probe, i, j]
    n = prod.shape[2]
    assert prod.shape[1] == len(idx), (prod.shape, len(idx))
    true = abs(zs - ref[idx][None])  # [pass, probe, i, j]
    floor = 2 * abs(ref2[idx] - ref[idx])[None]
    eye = np.eye(n, dtype=bool)
    ok = true > np.maximum(floor, 1e-300)
    eff = prod / np.maximum(true, 1e-300)
    s = eff[:, :, eye][ok[:, :, eye]]
    t = eff[:, :, ~eye][ok[:, :, ~eye]] if n > 1 else np.array([])
    # Relative estimate as the program weights it: max over ports of sum eta^2 / |Zii|, against the true Frobenius error.
    est_rel = (np.einsum("pkii->pki", prod) / abs(np.einsum("pkii->pki", zs))).max(axis=2)
    tru_rel = np.linalg.norm(zs - ref[idx][None], axis=(2, 3)) / np.linalg.norm(ref[idx][None], axis=(2, 3))
    fl = 2 * np.linalg.norm(ref2[idx] - ref[idx], axis=(1, 2)) / np.linalg.norm(ref[idx], axis=(1, 2))
    rel = (est_rel / tru_rel)[tru_rel > fl[None]]
    allself += list(s); alltrans += list(t); allrel += list(rel)
    q = lambda x: "%7.2f %5.2f %6.2f" % (np.median(x), np.percentile(x, 10), np.percentile(x, 90)) if len(x) else "      -     -      -"
    print(f"{name:10s} {n:3d}   |                   {q(s)} {s.min() if len(s) else np.nan:6.2f} {s.max() if len(s) else np.nan:7.1f} |                       {q(t)} |   {q(rel)}")
q = lambda x: "n=%d median %.2f P10 %.2f P90 %.2f min %.3f max %.1f, P90/P10 = %.0f" % (len(x), np.median(x), np.percentile(x, 10), np.percentile(x, 90), np.min(x), np.max(x), np.percentile(x, 90) / np.percentile(x, 10))
print("\nall boards, self effectivity     :", q(np.array(allself)))
if alltrans:
    print("all boards, transfer product/true:", q(np.array(alltrans)))
print("all boards, relative estimate / true Frobenius error at the probes:", q(np.array(allrel)))
