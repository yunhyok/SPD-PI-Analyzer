"""Whole-program experiment A: tables from out/a_<board>.npz.  python ana_a.py [board,board,...] [detail]

Reference = the finest level stored (start pitch / k, no grid cap, floor 5 um, 4 indicator passes of both loops).
It shares model, contact rule and code with what is tested: discretisation error only.
"""
import glob
import pathlib
import sys

import numpy as np

import ana
import h

names = sys.argv[1].split(",") if len(sys.argv) > 1 and sys.argv[1] != "all" else sorted(pathlib.Path(p).stem[2:] for p in glob.glob(str(h.OUT / "a_*.npz")))
detail = len(sys.argv) > 2


def levels(d):
    return sorted(int(k[3:]) for k in d.files if k.startswith("ref") and not k.endswith("_cells"))


def hist(d, series, p, loop):
    """Changes reported by one loop in one run: list by step."""
    sel = (d["hist_series"] == series) & (d["hist_p"] == p) & ((d["hist_loop"] == "GND") == (loop == "GND"))
    steps, cells, ch = d["hist_step"][sel], d["hist_cells"][sel], d["hist_change"][sel]
    order = np.argsort(steps)
    return steps[order], cells[order], ch[order]


def line(e):
    s = "%6.3f %6.3f %6.2f" % h.stats(e["self_mag"])
    s += " | " + ("%6.3f %6.3f %6.2f" % h.stats(e["trans"]) if "trans" in e else " " * 20)
    s += " | %6.2f %6.2f" % (np.percentile(e["frob"], 90), e["frob"].max())
    return s


summary = []
for name in names:
    d = np.load(h.OUT / f"a_{name}.npz")
    lv = levels(d)
    ref = d[f"ref{lv[-1]}"]
    res = h.errors(d[f"ref{lv[-2]}"], ref) if len(lv) > 1 else None
    n = ref.shape[1]
    print(f"\n=== {name}: {n} ports, reference pitch/{lv[-1]} cells {tuple(int(c) for c in d[f'ref{lv[-1]}_cells'])}")
    print("                                   self |Z| med    P90    max | transfer med    P90    max | Frob P90    max   [%]")
    if res is not None:
        print(f"  reference resolution (pitch/{lv[-2]} against it) {line(res)}")
    for mode in ("adaptive", "fine"):
        e = h.errors(d[f"z_{mode}"], ref)
        st = {}
        for loop in ("rail", "GND"):
            steps, cells, ch = hist(d, mode, -1, loop)
            st[loop] = (int(steps[-1]) if len(steps) else 0, float(ch[-1]) if len(ch) else np.nan)
        print(f"  shipped {mode:8s} cells {int(d[f'cells_{mode}'][0]):6d}+{int(d[f'cells_{mode}'][1]):6d} {'LIMIT' if d[f'warned_{mode}'] else 'ok   '} {line(e)}   power {st['rail'][0]} passes last {100 * st['rail'][1]:.3f}%, GND {st['GND'][0]} passes last {100 * st['GND'][1]:.3f}%")
        summary.append((name, mode, bool(d[f"warned_{mode}"]), st["rail"][0], st["rail"][1], st["GND"][0], st["GND"][1], h.stats(e["self_mag"]), h.stats(e["trans"]) if "trans" in e else (np.nan,) * 3, float(e["frob"].max()), h.stats(res["self_mag"]) if res else (np.nan,) * 3, int(d[f"cells_{mode}"].sum()), float(d[f"cpu_{mode}"])))
    if detail:
        P = len(d["z_both"]) - 1
        _, cr, chr_ = hist(d, "both", P, "rail")
        _, cg, chg = hist(d, "both", P, "GND")
        print("   p   power   GND cells | power chg%  GND chg% | both loops p passes: self med P90 max | trans med P90 max | Frob P90 max || power only p (GND deep): self P90 max, Frob max || GND only p: self P90 max, Frob max")
        for p in range(P + 1):
            e = h.errors(d["z_both"][p], ref)
            er = h.errors(d["z_rail"][p], ref)
            eg = h.errors(d["z_gnd"][p], ref)
            c1 = 100 * chr_[p] if p < len(chr_) else np.nan
            c2 = 100 * chg[p] if p < len(chg) else np.nan
            print(f"  {p:2d} {int(d['cells_both'][p][0]):7d} {int(d['cells_both'][p][1]):7d} | {c1:9.3f} {c2:9.3f} | {line(e)} || {np.percentile(er['self_mag'], 90):6.3f} {er['self_mag'].max():6.2f} {er['frob'].max():6.2f} || {np.percentile(eg['self_mag'], 90):6.3f} {eg['self_mag'].max():6.2f} {eg['frob'].max():6.2f}")

print("\n=== shipped modes over all boards (errors in % against the finest reference; resolution = next coarser reference against it)")
print("board      mode     end    pw passes/last chg%  GND passes/last chg% | self P90    max | trans P90    max | Frob max | resolution self P90 max | cells    cpu s")
for s in summary:
    name, mode, warned, rp, rc, gp, gc, se, te, fm, rs, cells, cpu = s
    print(f"{name:10s} {mode:8s} {'LIMIT' if warned else 'ok   '}  {rp:2d} {100 * rc:8.3f}        {gp:2d} {100 * gc:8.3f}      | {se[1]:7.3f} {se[2]:7.2f} | {te[1]:7.3f} {te[2]:7.2f} | {fm:7.2f} | {rs[1]:7.3f} {rs[2]:7.2f} | {cells:6d} {cpu:6.1f}")
for mode, tol in (("adaptive", 2.0), ("fine", 0.5)):
    rows = [s for s in summary if s[1] == mode]
    ok = [s for s in rows if not s[2]]
    print(f"\n{mode}: {len(rows)} boards, {len(ok)} ended settled, {len(rows) - len(ok)} at a limit")
    for label, group in (("settled", ok), ("limit", [s for s in rows if s[2]])):
        if not group:
            continue
        p90 = np.array([s[7][1] for s in group])
        mx = np.array([s[7][2] for s in group])
        fm = np.array([s[9] for s in group])
        tp = np.array([s[8][1] for s in group])
        print(f"  {label:8s} n={len(group):2d}: self P90 median {np.median(p90):.3f} max {p90.max():.3f} | runs with self P90 > tolerance {tol}%: {(p90 > tol).sum()} | self max: median {np.median(mx):.2f} max {mx.max():.2f}, runs with self max > tolerance: {(mx > tol).sum()} | Frob max > tolerance: {(fm > tol).sum()} | transfer P90 max {np.nanmax(tp):.3f}")

# ----- GND loop: what do its passes change? (power loop fixed at `deep` passes; GND p passes against GND 8 passes)
print("\n=== GND loop: result with p GND passes against the result with 8 GND passes (power loop fixed at 6 passes), in %")
print("board      GND cells p=0 -> p=8 | p=0: self P90   max  Frob max | p=1: self P90   max  Frob max | p=2: self P90  max | reported GND change at p=1, p=2 (%)")
g0, g1 = [], []
for name in names:
    d = np.load(h.OUT / f"a_{name}.npz")
    zg = d["z_gnd"]
    P = len(zg) - 1
    e0, e1, e2 = (h.errors(zg[p], zg[P]) for p in (0, 1, 2))
    _, cg, chg = hist(d, "gnd", P, "GND")
    g0.append((np.percentile(e0["self_mag"], 90), e0["self_mag"].max(), e0["frob"].max()))
    g1.append((np.percentile(e1["self_mag"], 90), e1["self_mag"].max(), e1["frob"].max()))
    print(f"{name:10s} {int(d['cells_gnd'][0][1]):6d} -> {int(d['cells_gnd'][P][1]):6d} | {g0[-1][0]:7.3f} {g0[-1][1]:6.2f} {g0[-1][2]:6.2f}   | {g1[-1][0]:7.3f} {g1[-1][1]:6.2f} {g1[-1][2]:6.2f}   | {np.percentile(e2['self_mag'], 90):7.3f} {e2['self_mag'].max():6.2f} | {100 * chg[1] if len(chg) > 1 else np.nan:6.3f} {100 * chg[2] if len(chg) > 2 else np.nan:6.3f}")
g0, g1 = np.array(g0), np.array(g1)
print(f"over {len(names)} boards: start GND mesh against 8 passes: self P90 median {np.median(g0[:, 0]):.3f} max {g0[:, 0].max():.3f}; self max median {np.median(g0[:, 1]):.2f} max {g0[:, 1].max():.2f}")
print(f"                    one GND pass against 8 passes:   self P90 median {np.median(g1[:, 0]):.3f} max {g1[:, 0].max():.3f}; self max median {np.median(g1[:, 1]):.2f} max {g1[:, 1].max():.2f}")
