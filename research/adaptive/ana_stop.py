"""Experiment A at rail level: how well does the change at the probes predict the remaining full-band error?

python ana_stop.py board,board,... [key=cur] [level=8] [detail]

Data: out/r_<board>_<key>.npz (the loop without budget, band response of every pass) and the deep reference
out/rref_<board>_<level>_4.npz. Errors and changes use the stop rule's own norm ||dZ||_F / ||Z||_F unless named.
"""
import sys

import numpy as np

import ana
import h
import variants as V

names = sys.argv[1].split(",")
key = sys.argv[2] if len(sys.argv) > 2 else "cur"
level = int(sys.argv[3]) if len(sys.argv) > 3 else 8
detail = len(sys.argv) > 4


def q(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return "n=%d min %.2f P10 %.2f median %.2f P90 %.2f max %.2f | share >1: %.2f >2: %.2f >5: %.2f >10: %.2f" % (
        len(x), x.min(), np.percentile(x, 10), np.median(x), np.percentile(x, 90), x.max(), np.mean(x > 1), np.mean(x > 2), np.mean(x > 5), np.mean(x > 10))


rows = []       # per (board, pass)
boards = {}
for name in names:
    d, r = ana.load_run(name, key)
    ref, rc, hz = ana.load_ref(name, level)
    lower = level // 2
    try:
        ref2, _, _ = ana.load_ref(name, lower)
        res = h.errors(ref2, ref)
        res_frob, res_p90, res_max = res["frob"].max() / 100, np.percentile(res["self_mag"], 90) / 100, res["self_mag"].max() / 100
    except FileNotFoundError:
        res_frob = res_p90 = res_max = np.nan
    z, cells = d[f"z_{r}"], d[f"cells_{r}"]
    idx = ana.probe_idx(hz)
    change = ana.change_at(z, idx)
    assert np.allclose(change[1:], d[f"change_{r}"][1:], rtol=5e-3, atol=3e-5), (name, change, d[f"change_{r}"])
    eb, ep = ana.frob_error(z, ref), ana.frob_error(z, ref, idx)
    pe = ana.pass_errors(z, ref)
    p90 = np.array([e["self_mag"][1] for e in pe]) / 100
    smax = np.array([e["self_mag"][2] for e in pe]) / 100
    peaks = [int(np.argmin(abs(hz - f))) for f in V.extrema(hz, z[0], 6)]
    peaks12 = [int(np.argmin(abs(hz - f))) for f in V.extrema(hz, z[0], 12)]
    log12 = ana.probe_idx(hz, V.LOG12)
    reads = {"probes6": change, "top": ana.change_at(z, [len(hz) - 1]), "log12": ana.change_at(z, log12), "peaks6": ana.change_at(z, peaks), "peaks12": ana.change_at(z, peaks12), "band": ana.change_at(z, range(len(hz)))}
    rs = [ana.resonance_errors(zp, ref, hz) for zp in z]
    rres = ana.resonance_errors(ref2, ref, hz) if np.isfinite(res_frob) else (np.nan,) * 4
    boards[name] = dict(resf=np.array([x[0] for x in rs]), resh=np.array([x[1] for x in rs]), matched=[(x[2], x[3]) for x in rs], rres=rres, cells=cells, reads=reads, eb=eb, ep=ep, p90=p90, smax=smax, res=(res_frob, res_p90, res_max), ports=z.shape[2], rom=d[f"rom_{r}"], cpu=d[f"cpu_{r}"])
    for p in range(1, len(cells)):
        growth = min(1.0, cells[p] / cells[p - 1] - 1)
        rows.append((name, p, cells[p], change[p], growth, eb[p], ep[p], p90[p], reads["band"][p], res_frob))
    if detail:
        print(f"\n{name}: {z.shape[2]} ports, reference {rc} cells, resolution Frobenius max {100 * res_frob:.2f}% self P90 {100 * res_p90:.3f}% max {100 * res_max:.2f}%")
        print("   p  cells growth | change% at probes6   top  peaks6   band | true error%: Frob@probes Frob band max | self P90  self max")
        for p in range(len(cells)):
            g = np.nan if p == 0 else cells[p] / cells[p - 1] - 1
            print(f"  {p:2d} {cells[p]:6d} {g:5.2f} | {100 * change[p]:8.3f} {100 * reads['top'][p]:8.3f} {100 * reads['peaks6'][p]:7.3f} {100 * reads['band'][p]:7.2f} | {100 * ep[p]:8.3f} {100 * eb[p]:8.2f} | {100 * p90[p]:7.3f} {100 * smax[p]:7.2f}")

R = np.array([(c, g, eb, ep, p90, cb, rf) for _, _, _, c, g, eb, ep, p90, cb, rf in rows])
c, g, eb, ep, p90, cb, rf = R.T
# Only passes whose error is resolved by the reference: at least twice its resolution.
ok = eb > 2 * np.nan_to_num(rf)
print(f"\n=== {len(names)} boards, {len(rows)} (board, pass) pairs, {ok.sum()} with a full-band error above twice the reference resolution")
print("ratio  full-band max error / change at the six probes      :", q((eb / c)[ok]))
print("ratio  error at the six probes / change at the six probes   :", q((ep / c)[ok]))
print("ratio  full-band max error / (change / growth)              :", q((eb / (c / g))[ok]))
print("ratio  full-band max error / change over the whole band     :", q((eb / cb)[ok]))
print("ratio  full-band self |Z| P90 error / change at the probes  :", q((p90 / c)[ok]))
lo = ok & (c < 0.02)
print("same, only passes with change < 2 %  (where the rule may stop):")
print("ratio  full-band max error / change at the six probes      :", q((eb / c)[lo]))
print("ratio  full-band max error / (change / growth)              :", q((eb / (c / g))[lo]))
print("ratio  full-band max error / change over the whole band     :", q((eb / cb)[lo]))
print("rank correlation (Spearman) of log change with log error over all pairs: probes6 %.2f, band %.2f" % (
    np.corrcoef(np.argsort(np.argsort(c[ok])), np.argsort(np.argsort(eb[ok])))[0, 1], np.corrcoef(np.argsort(np.argsort(cb[ok])), np.argsort(np.argsort(eb[ok])))[0, 1]))

print("\n=== replay of stop rules on the same sequence of meshes (steering unchanged); budget of the program on")
print("too early = settled although the full-band max error (or the self |Z| P90 error) still exceeds the tolerance;")
print("late = cells at the stop over cells of the first pass from which the full-band max error stays below the tolerance (settled runs that are not too early)")
for tol, limit in ((0.02, 4), (0.005, 8)):
    print(f"\n-- tolerance {100 * tol:g} %, at most {limit} passes")
    print("rule              reading   settled limit budget | settled: too early (band max) (self P90) | median late factor | mean cells at end / program rule | boards too early (band max)")
    base = None
    for rule in ("program", "one", "two", "extrapolated", "two_extrapolated"):
        for read in ("probes6", "top", "log12", "peaks6", "peaks12", "band"):
            if rule not in ("program", "two") and read not in ("probes6", "band"):
                continue
            n = dict(settled=0, limit=0, budget=0, end=0)
            early_b, early_p, late, cells_end, who = 0, 0, [], [], []
            for name, b in boards.items():
                ch = b["reads"][read]
                p, why = ana.replay(b["cells"], ch, tol, limit, rule)
                n["end" if why == "end of data" else why] += 1
                cells_end.append(b["cells"][p])
                if why == "settled":
                    floor = np.nan_to_num(b["res"][0])
                    if b["eb"][p] > max(tol, 2 * floor):
                        early_b += 1
                        who.append(f"{name}@{p}:{100 * b['eb'][p]:.1f}%")
                    else:
                        good = np.flatnonzero(b["eb"][: p + 1] <= max(tol, 2 * floor))
                        # first pass from which it stays below
                        first = p
                        while first > 0 and b["eb"][first - 1] <= max(tol, 2 * floor):
                            first -= 1
                        late.append(b["cells"][p] / b["cells"][first])
                    if b["p90"][p] > max(tol, 2 * np.nan_to_num(b["res"][1])):
                        early_p += 1
            cells_end = np.array(cells_end, float)
            if base is None:
                base = cells_end
            print(f"{rule:17s} {read:8s}  {n['settled']:5d} {n['limit']:5d} {n['budget'] + n['end']:5d}  |        {early_b:3d}              {early_p:3d}          |   {np.median(late) if late else np.nan:6.2f}          |   {np.mean(cells_end / base):6.2f}   | {' '.join(who)}")

print("\n=== what the program's rule delivers per board (rail level, six probes): pass and reason of the end, then errors there in %")
print("    resf / resh = largest frequency / height error of a peak or valley of any |Zii| against the reference (matched/of); in brackets the resolution of the reference")
for tol, limit in ((0.02, 4), (0.005, 8)):
    print(f"-- tolerance {100 * tol:g} %, at most {limit} passes")
    print("board      end      pass cells  change% | Frob band max | self P90 | self max | resf          | resh")
    acc = []
    for name, b in boards.items():
        p, why = ana.replay(b["cells"], b["reads"]["probes6"], tol, limit)
        acc.append((why, b["eb"][p], b["p90"][p], b["smax"][p], b["resf"][p], b["resh"][p]))
        print(f"{name:10s} {why:8s} {p:3d} {b['cells'][p]:6d} {100 * b['reads']['probes6'][p]:7.3f} | {100 * b['eb'][p]:6.2f} ({100 * b['res'][0]:.2f}) | {100 * b['p90'][p]:6.3f} ({100 * b['res'][1]:.3f}) | {100 * b['smax'][p]:6.2f} ({100 * b['res'][2]:.2f}) | {b['resf'][p]:6.3f} ({b['rres'][0]:.3f}) {b['matched'][p][0]}/{b['matched'][p][1]} | {b['resh'][p]:6.2f} ({b['rres'][1]:.2f})")
    for why in ("settled", "limit"):
        g = np.array([a[1:] for a in acc if a[0] == why], float)
        if len(g):
            print(f"   {why:8s} n={len(g)}: median / max of  Frob band max {100 * np.median(g[:, 0]):.2f} / {100 * g[:, 0].max():.2f}   self P90 {100 * np.median(g[:, 1]):.3f} / {100 * g[:, 1].max():.3f}   self max {100 * np.median(g[:, 2]):.2f} / {100 * g[:, 2].max():.2f}   resf {np.median(g[:, 3]):.3f} / {g[:, 3].max():.3f}   resh {np.median(g[:, 4]):.2f} / {g[:, 4].max():.2f}")

print("\n=== cost of reading the whole band: reduced model of every pass against that pass's mesh and six probe solves (CPU s, median over passes)")
for name, b in boards.items():
    print(f"  {name:9s} mesh+probes {np.median(b['cpu']):.3f}  reduced model + sweep {np.median(b['rom']):.3f}  ratio {np.median(b['rom'] / np.maximum(b['cpu'], 1e-9)):.2f}")
