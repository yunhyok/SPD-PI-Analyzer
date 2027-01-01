"""Reproducibility of a settled run under a shift of the start grid. python ana_noise2.py board[,..]

Runs: exp_noise2.py (five grid phases, program loop, 8 passes). For (2 %, 4 passes) and (0.5 %, 8 passes) the
program's rule is replayed on every run; the results at the stopping pass are compared with each other:
   pair   = largest Frobenius difference between two of the five results, relative to their mean:
            at the six probes / away from resonance extrema / over the whole band (percent)
   |Zii|  = P90 over band and ports of (max - min) / mean of |Zii| over the five results (percent)
and with the deep reference: error (p90 of self |Z|, away) of the best and the worst of the five.
No reference is needed for `pair` and `|Zii|`: two equally valid runs of the same program differ by that much.
"""
import glob, pathlib, sys
import numpy as np
import ana, h

names = sys.argv[1].split(",")
print("board     tol   | stop pass per grid phase (s = settled, L = limit) | cells at the stop | pair: probes  away   band | |Zii| P90 spread | error against the reference, best .. worst of five: p90          away")
for tol, limit in ((0.02, 4), (0.005, 8)):
    rows = []
    for name in names:
        lv = sorted(int(pathlib.Path(q).stem.split("_")[-2]) for q in glob.glob(str(h.OUT / f"rref_{name}_*_4.npz")))
        ref, rc, hz = ana.load_ref(name, lv[-1])
        idx = ana.probe_idx(hz)
        near = np.zeros(len(hz), bool)
        for i in range(ref.shape[1]):
            for k, s, _ in ana.extrema(abs(ref[:, i, i])):
                near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True
        zs, stops, cells = [], [], []
        for k in range(5):
            d, r = ana.load_run(name, f"n{k}")
            z, c = d[f"z_{r}"], d[f"cells_{r}"]
            p, why = ana.replay(c, ana.change_at(z, idx), tol, limit)
            zs.append(z[p]); stops.append(f"{p}{'s' if why == 'settled' else 'L'}"); cells.append(int(c[p]))
        zs = np.array(zs)
        mean = zs.mean(axis=0)
        norm = np.linalg.norm(mean, axis=(1, 2))
        pair = np.max([np.linalg.norm(zs[a] - zs[b], axis=(1, 2)) / norm for a in range(5) for b in range(a)], axis=0)
        a = abs(np.einsum("sfii->sfi", zs))
        spread = np.percentile((a.max(axis=0) - a.min(axis=0)) / a.mean(axis=0), 90)
        p90 = [np.percentile(abs(abs(np.einsum("fii->fi", z)) / abs(np.einsum("fii->fi", ref)) - 1), 90) for z in zs]
        away = [(np.linalg.norm(z - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2)))[~near].max() for z in zs]
        rows.append((pair[idx].max(), pair[~near].max(), pair.max(), spread))
        print(f"{name:9s} {100 * tol:3.1f}% |   {' '.join(stops):28s}                   | {min(cells):5d}-{max(cells):5d}      | {100 * pair[idx].max():7.3f} {100 * pair[~near].max():6.3f} {100 * pair.max():6.3f} |     {100 * spread:6.3f}      |      {100 * min(p90):6.3f} .. {100 * max(p90):6.3f}    {100 * min(away):6.3f} .. {100 * max(away):6.3f}")
    r = np.array(rows)
    print(f"   over {len(rows)} boards at {100 * tol:g} %: pair difference / tolerance: probes median {np.median(r[:, 0]) / tol:.2f} max {r[:, 0].max() / tol:.2f}; away median {np.median(r[:, 1]) / tol:.2f} max {r[:, 1].max() / tol:.2f}; band median {np.median(r[:, 2]) / tol:.2f} max {r[:, 2].max() / tol:.2f}; |Zii| P90 spread median {np.median(r[:, 3]) / tol:.2f} max {r[:, 3].max() / tol:.2f}\n")
