"""Stop-rule reliability at rail level with shift-robust error measures. python ana_stop2.py board,.. [key=cur] [detail]

Reference: the deepest stored level of each board (out/rref_<board>_<level>_4.npz). Error measures per pass, all in the
stop rule's own norm e(f) = ||Z(f) - Zref(f)||_F / ||Zref(f)||_F unless named:
  band    max of e over the whole sweep (361 log points + the six probes)
  away    max of e over the points that are not within +-3 sweep steps of a peak or valley of any |Zii| of the reference
  low     max of e below 1 % of the top frequency (resistance / inductance regime)
  probes  max of e at the six probe frequencies
  p90     P90 over the band of | |Zii| / |Zii,ref| - 1 |, all ports (the measure of docs/adaptive-mesh.md)
  resh    largest height error of a peak or valley of any |Zii|;  resf its largest frequency error
"""
import glob, pathlib, sys
import numpy as np
import ana, h
import variants as V

names = sys.argv[1].split(",")
key = sys.argv[2] if len(sys.argv) > 2 else "cur"
detail = len(sys.argv) > 3
MEAS = ("band", "away", "low", "probes", "p90", "resh")


def deepest(name):
    lv = sorted(int(pathlib.Path(p).stem.split("_")[-2]) for p in glob.glob(str(h.OUT / f"rref_{name}_*_4.npz")))
    return lv[-1], (lv[-2] if len(lv) > 1 else None)


def measures(z, ref, hz, idx, near):
    e = np.linalg.norm(z - ref, axis=(1, 2)) / np.linalg.norm(ref, axis=(1, 2))
    d = abs(abs(np.einsum("fii->fi", z)) / abs(np.einsum("fii->fi", ref)) - 1)
    rf, rh, _, _ = ana.resonance_errors(z, ref, hz)
    return dict(band=e.max(), away=e[~near].max(), low=e[hz < 0.01 * hz[-1]].max(), probes=e[idx].max(), p90=np.percentile(d, 90), resh=rh / 100, resf=rf / 100, med=np.median(e))


B = {}
for name in names:
    d, r = ana.load_run(name, key)
    lv, lower = deepest(name)
    ref, rc, hz = ana.load_ref(name, lv)
    z, cells = d[f"z_{r}"], d[f"cells_{r}"]
    near = np.zeros(len(hz), bool)
    for i in range(ref.shape[1]):
        for k, s, _ in ana.extrema(abs(ref[:, i, i])):
            near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True
    idx = ana.probe_idx(hz)
    m = [measures(zp, ref, hz, idx, near) for zp in z]
    floor = measures(ana.load_ref(name, lower)[0], ref, hz, idx, near) if lower else {k: 0.0 for k in (*MEAS, "resf", "med")}
    peaks = [int(np.argmin(abs(hz - f))) for f in V.extrema(hz, z[0], 6)]
    reads = {"probes6": ana.change_at(z, idx), "top": ana.change_at(z, [len(hz) - 1]), "peaks6": ana.change_at(z, peaks), "band": ana.change_at(z, range(len(hz)))}
    B[name] = dict(cells=cells, m=m, floor=floor, reads=reads, ports=z.shape[2], level=lv, rc=rc)
    if detail:
        print(f"\n{name}: {z.shape[2]} ports, reference pitch/{lv} {rc} cells; its resolution (next coarser level against it): " + " ".join(f"{k} {100 * floor[k]:.3f}" for k in (*MEAS, "resf")))
        print("   p  cells growth | change % probes6  peaks6    band | error %:  band    away     low  probes     p90    resh    resf  median")
        for p in range(len(cells)):
            g = np.nan if p == 0 else cells[p] / cells[p - 1] - 1
            print(f"  {p:2d} {cells[p]:6d} {g:5.2f} |          {100 * reads['probes6'][p]:7.3f} {100 * reads['peaks6'][p]:7.3f} {100 * reads['band'][p]:7.3f} |        " + " ".join(f"{100 * m[p][k]:7.3f}" for k in (*MEAS, "resf", "med")))


def q(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if not len(x):
        return "n=0"
    return "n=%3d  P10 %5.2f  median %5.2f  P90 %6.2f  max %6.2f | share > 1: %.2f  > 2: %.2f  > 5: %.2f" % (len(x), np.percentile(x, 10), np.median(x), np.percentile(x, 90), x.max(), np.mean(x > 1), np.mean(x > 2), np.mean(x > 5))


print(f"\n=== ratio (remaining error of a pass) / (change the rule read at that pass), all passes >= 1 of {len(B)} boards; only passes whose error is above twice the reference resolution")
for read in ("probes6", "band"):
    for scale in ("change", "change / growth"):
        print(f"-- reading {read}, denominator {scale}")
        for k in MEAS:
            rat = []
            for b in B.values():
                for p in range(1, len(b["cells"])):
                    c = b["reads"][read][p]
                    g = min(1.0, b["cells"][p] / b["cells"][p - 1] - 1)
                    if b["m"][p][k] > 2 * b["floor"][k] and c > 0:
                        rat.append(b["m"][p][k] / (c if scale == "change" else c / g))
            print(f"   {k:7s} {q(rat)}")

print("\n=== replay of stop rules on the program's sequence of meshes; budget of the program on; 'over' = settled with the error measure above the tolerance (and above twice the reference resolution)")
for tol, limit in ((0.02, 4), (0.005, 8)):
    print(f"\n-- tolerance {100 * tol:g} %, at most {limit} passes")
    print("rule              reading  | settled limit budget | settled runs over tolerance in: band away  low  p90 resh | error at the end / tolerance, all boards: median (max) of band, away, low, p90 | cells at end / start: median max | boards settled over tolerance in 'away' or 'low'")
    for rule in ("program", "one", "two", "extrapolated", "two_extrapolated"):
        for read in ("probes6", "peaks6", "band"):
            n = {"settled": 0, "limit": 0, "budget": 0, "end of data": 0}
            over = {k: 0 for k in MEAS}
            ends = {k: [] for k in MEAS}
            grow, who = [], []
            for name, b in B.items():
                p, why = ana.replay(b["cells"], b["reads"][read], tol, limit, rule)
                n[why] += 1
                grow.append(b["cells"][p] / b["cells"][0])
                for k in MEAS:
                    ends[k].append(b["m"][p][k] / tol)
                    if why == "settled" and b["m"][p][k] > max(tol, 2 * b["floor"][k]):
                        over[k] += 1
                if why == "settled" and any(b["m"][p][k] > max(tol, 2 * b["floor"][k]) for k in ("away", "low")):
                    who.append(f"{name}@{p}")
            print(f"{rule:17s} {read:8s} |  {n['settled']:4d} {n['limit']:5d} {n['budget'] + n['end of data']:5d}   |                              {over['band']:4d} {over['away']:4d} {over['low']:4d} {over['p90']:4d} {over['resh']:4d} |      "
                  + "  ".join(f"{np.median(ends[k]):5.2f} ({np.max(ends[k]):6.2f})" for k in ("band", "away", "low", "p90")) + f" | {np.median(grow):5.2f} {np.max(grow):5.2f} | {' '.join(who)}")
