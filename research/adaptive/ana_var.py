"""Experiments B, C, D: error against cells of loop variants, relative to the program's loop.

python ana_var.py board,board,... variant,variant,... [level=8] [detail]

For every board the error of every variant is interpolated (log-log, between the passes that bracket it) at
2, 4 and 8 times the start cells, and divided by the same of the program's loop ("cur"). Errors below the
resolution of the reference (next coarser reference against the reference) are raised to it first, so that
nothing is won or lost below what can be measured.
Metrics (over the whole band, against the deep reference):
  selfP90   P90 of | |Zii| / |ref| - 1 |        selfmax  its maximum
  frobmax   max of ||Z - ref||_F / ||ref||_F    trnP90   P90 of |dZij| / sqrt(|Zii| |Zjj|)    trnmax  its maximum
  resf      largest frequency error of a peak or valley of any |Zii|    resh   largest height error of one
"""
import sys

import numpy as np

import ana
import h

names = sys.argv[1].split(",")
keys = sys.argv[2].split(",")
level = int(sys.argv[3]) if len(sys.argv) > 3 else 8
detail = len(sys.argv) > 4
METRICS = ("selfP90", "selfmax", "frobmax", "away", "low", "trelP90", "trnP90", "trnmax", "resf", "resh")
AT = (2, 4, 8)
HZ = [None]
NEAR = [None]


def metrics(z, ref, sel=None):
    hz, near = HZ[0], NEAR[0]
    if sel is not None:
        ref, hz, near = ref[sel], hz[sel], near[sel]
    e = h.errors(z, ref)
    out = {"selfP90": np.percentile(e["self_mag"], 90), "selfmax": e["self_mag"].max(), "frobmax": e["frob"].max()}
    out["resf"], out["resh"], _, _ = ana.resonance_errors(z, ref, hz)
    out["away"] = e["frob"][~near].max()
    out["low"] = e["frob"][hz < 0.01 * hz[-1]].max()
    out["trelP90"] = np.percentile(e["trans"], 90) if "trans" in e else np.nan
    if "trans_n" in e:
        out["trnP90"], out["trnmax"] = np.percentile(e["trans_n"], 90), e["trans_n"].max()
    else:
        out["trnP90"] = out["trnmax"] = np.nan
    return out


def curve(board, key, ref, floor):
    d, r = ana.load_run(board, key)
    cells = d[f"cells_{r}"].astype(float)
    sel = None
    if len(d["hz"]) != len(HZ[0]):
        # A run on the plain log sweep (without the inserted probe frequencies): compare on its own points.
        sel = np.searchsorted(HZ[0], d["hz"])
        assert np.allclose(HZ[0][sel], d["hz"], rtol=1e-12)
    m = [metrics(z, ref, sel) for z in d[f"z_{r}"]]
    out = {k: np.maximum(np.array([x[k] for x in m]), floor[k]) for k in METRICS}
    passes = len(cells) - 1
    solves = int(d[f"nprobe_{r}"].sum()) if f"nprobe_{r}" in d.files else 0
    return cells, out, passes, solves, float(d[f"cpu_{r}"].sum())


def at(cells, err, n):
    """Log-log interpolation of the error at n cells; nan outside the range of the run."""
    order = np.argsort(cells)
    c, e = cells[order], err[order]
    if n < c[0] * 0.999 or n > c[-1] * 1.001 or np.isnan(e).all():
        return np.nan
    return float(np.exp(np.interp(np.log(n), np.log(c), np.log(np.maximum(e, 1e-12)))))


table = {k: {m: {a: [] for a in AT} for m in METRICS} for k in keys}
costs = {k: [] for k in keys}
for board in names:
    import glob, pathlib
    lv = sorted(int(pathlib.Path(q).stem.split("_")[-2]) for q in glob.glob(str(h.OUT / f"rref_{board}_*_4.npz")))
    use = level if level else lv[-1]
    lower = use // 2
    ref, rc, hz = ana.load_ref(board, use)
    HZ[0] = hz
    near = np.zeros(len(hz), bool)
    for i in range(ref.shape[1]):
        for k, _, _ in ana.extrema(abs(ref[:, i, i])):
            near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True
    NEAR[0] = near
    ref2, _, _ = ana.load_ref(board, lower)
    floor = metrics(ref2, ref)
    floor = {k: (0.0 if np.isnan(v) else v) for k, v in floor.items()}
    c0, e0, p0, s0, t0 = curve(board, "cur", ref, floor)
    if detail:
        print(f"\n{board}: start {int(c0[0])} cells, reference {rc}; resolution " + " ".join(f"{k} {floor[k]:.3f}" for k in METRICS))
        print(f"  {'variant':9s} passes solves  cpu s | error at 4x start cells: " + " ".join(f"{k:>8s}" for k in METRICS) + " | ratio to cur at 2x 4x 8x (selfP90 / frobmax / away)")
    for key in keys:
        try:
            c, e, p, s, t = curve(board, key, ref, floor)
        except FileNotFoundError:
            continue
        for m in METRICS:
            for a in AT:
                n = a * c0[0]
                v, b = at(c, e[m], n), at(c0, e0[m], n)
                table[key][m][a].append(v / b if b > 0 else np.nan)
        # cost to reach 4x: passes and factorisations up to the first mesh of at least 4x cells
        upto = int(np.argmax(c >= 4 * c0[0])) if (c >= 4 * c0[0]).any() else len(c) - 1
        costs[key].append((upto, t))
        if detail:
            ratios = " ".join("/".join("%5.2f" % table[key][m][a][-1] for m in ("selfP90", "frobmax", "away")) for a in AT)
            print(f"  {key:9s} {p:5d} {s:6d} {t:6.1f} | " + " " * 26 + " ".join(f"{at(c, e[m], 4 * c0[0]):8.3f}" for m in METRICS) + f" | {ratios}")

print(f"\n=== {len(names)} boards: error of the variant over error of the program's loop at equal cells (geometric mean over boards; <1 = variant better)")
print("    in brackets: boards where the variant is better by more than 20 % / worse by more than 20 % at 4x cells")
print(f"{'variant':9s} | " + " | ".join(f"{m:^28s}" for m in METRICS) + " | passes to 4x cells (median)")
print(f"{'':9s} | " + " | ".join(f"{'2x':>5s} {'4x':>5s} {'8x':>5s}  [better/worse]" for _ in METRICS))
for key in keys:
    cellsout = []
    for m in METRICS:
        g = []
        for a in AT:
            v = np.array(table[key][m][a], float)
            v = v[np.isfinite(v) & (v > 0)]
            g.append(np.exp(np.mean(np.log(v))) if len(v) else np.nan)
        v4 = np.array(table[key][m][4], float)
        v4 = v4[np.isfinite(v4)]
        cellsout.append(f"{g[0]:5.2f} {g[1]:5.2f} {g[2]:5.2f}  [{(v4 < 0.8).sum():2d}/{(v4 > 1.25).sum():2d} of {len(v4):2d}]")
    med = np.median([c[0] for c in costs[key]]) if costs[key] else np.nan
    print(f"{key:9s} | " + " | ".join(cellsout) + f" | {med:.0f}")
