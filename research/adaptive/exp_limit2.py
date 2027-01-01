"""Cost of the pass limit on mid-size boards: the shipped program with MODES["adaptive"] = (0.02, N), N = 4 and 8,
and the shipped "fine" mode for comparison. No deep whole-program reference exists for these boards, so only
cost, end state and the distance between the results are reported (distance = P90 over band and ports of
| |Zii| / |Zii of the other run| - 1 |, and the largest Frobenius difference away from the extrema of the fine run).

python exp_limit2.py board[,..]
"""
import sys
import numpy as np
import ana, h

for name in sys.argv[1].split(","):
    case = h.load(name)
    hz = h.sweep(case, 361)
    runs = {}
    for label, kw in (("limit4", dict(spec=(0.02, 4))), ("limit8", dict(spec=(0.02, 8))), ("fine", dict(mode="fine"))):
        r, history, seconds = h.full(case, hz, **kw)
        warned = any("세분화 한도" in w for w in r.warnings)
        steps = {}
        for k, s, c, ch in history:
            steps[k] = (s, ch)
        cells = np.array(h.cells(r))
        runs[label] = (r.z, cells, seconds, warned)
        print(f"{name:8s} {label:7s} {'LIMIT ' if warned else 'ok    '} cells {int(cells[0]):6d}+{int(cells[1]):6d} cpu {seconds:6.1f}s | passes/last change: " + " ".join(f"{k}:{s}@{'-' if ch is None else f'{100 * ch:.2f}%'}" for k, (s, ch) in steps.items()), flush=True)
    zf = runs["fine"][0]
    near = np.zeros(len(hz), bool)
    for i in range(zf.shape[1]):
        for k, s, _ in ana.extrema(abs(zf[:, i, i])):
            near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True
    for a in ("limit4", "limit8"):
        z = runs[a][0]
        d = np.percentile(abs(abs(np.einsum("fii->fi", z)) / abs(np.einsum("fii->fi", zf)) - 1), 90)
        e = (np.linalg.norm(z - zf, axis=(1, 2)) / np.linalg.norm(zf, axis=(1, 2)))[~near].max()
        print(f"{name:8s} {a} against fine: |Zii| P90 difference {100 * d:.3f} %  away {100 * e:.3f} %  | cells ratio to limit4 {runs[a][1].sum() / runs['limit4'][1].sum():.2f}  cpu ratio {runs[a][2] / runs['limit4'][2]:.2f}", flush=True)
