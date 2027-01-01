"""What does the GND loop's early stop cost? python ana_gnd.py [board,..]

Whole program (out/a_<board>.npz). For the shipped modes the power loop ran p_r passes and the GND loop p_g passes.
Compared, against the pitch/8 reference of the same model:
   shipped            z_<mode>                  (power p_r passes, GND p_g passes by its own rule)
   GND as deep        z_rail[p_r]               (power p_r passes, GND 6 passes)
   both p_r           z_both[p_r]               (power and GND p_r passes)
and the GND loop alone: z_gnd[p] (GND p passes, power 6 passes), p = 0, 1, 2, 4, 8.
Measures as in ana_a2.py (percent).
"""
import glob, pathlib, sys
import numpy as np
import ana, h
from ana_a2 import measures

names = sys.argv[1].split(",") if len(sys.argv) > 1 else sorted(pathlib.Path(p).stem[2:] for p in glob.glob(str(h.OUT / "a_*.npz")))
K = ("p90", "away", "low", "trel")
rows = {"adaptive": [], "fine": []}
alone = []
print("board      mode     power/GND passes  GND last change % | shipped: " + " ".join(f"{k:>6s}" for k in K) + " | GND 6 passes: " + " ".join(f"{k:>6s}" for k in K) + " | both p_r: " + " ".join(f"{k:>6s}" for k in K))
for name in names:
    d = np.load(h.OUT / f"a_{name}.npz")
    lv = sorted(int(k[3:]) for k in d.files if k.startswith("ref") and not k.endswith("_cells"))
    ref, hz = d[f"ref{lv[-1]}"], d["hz"]
    near = np.zeros(len(hz), bool)
    for i in range(ref.shape[1]):
        for k, s, _ in ana.extrema(abs(ref[:, i, i])):
            near[max(int(round(k)) - 3, 0): int(round(k)) + 4] = True
    for mode in ("adaptive", "fine"):
        sel = d["hist_series"] == mode
        g = sel & (d["hist_loop"] == "GND")
        r = sel & (d["hist_loop"] != "GND")
        pr, pg = int(d["hist_step"][r].max()), int(d["hist_step"][g].max())
        gch = float(d["hist_change"][g][np.argmax(d["hist_step"][g])])
        a = measures(d[f"z_{mode}"], ref, hz, near)
        b = measures(d["z_rail"][pr], ref, hz, near)
        c = measures(d["z_both"][pr], ref, hz, near)
        rows[mode].append((name, a, b, c))
        print(f"{name:10s} {mode:8s}     {pr} / {pg}            {100 * gch:7.3f}       |          " + " ".join(f"{100 * a[k]:6.3f}" for k in K) + " |               " + " ".join(f"{100 * b[k]:6.3f}" for k in K) + " |           " + " ".join(f"{100 * c[k]:6.3f}" for k in K))
    alone.append([[100 * measures(d["z_gnd"][p], ref, hz, near)[k] for k in K] for p in (0, 1, 2, 4, 8)])
for mode in ("adaptive", "fine"):
    print(f"\n{mode}: over {len(rows[mode])} boards, median (max)")
    for label, j in (("shipped", 1), ("GND 6 passes", 2), ("both p_r", 3)):
        print(f"   {label:13s} " + "  ".join(f"{k} {np.median([100 * r[j][k] for r in rows[mode]]):6.3f} ({np.max([100 * r[j][k] for r in rows[mode]]):6.2f})" for k in K))
    worse = [r[0] for r in rows[mode] if r[1]["p90"] > 1.5 * r[2]["p90"] and 100 * (r[1]["p90"] - r[2]["p90"]) > 0.1]
    print(f"   boards where the shipped GND mesh raises the self P90 error by more than half (and by more than 0.1 % absolute): {len(worse)}: " + " ".join(worse))
alone = np.array(alone)
print("\nGND loop alone (power 6 passes): error % against the reference, median (max) over boards")
for i, p in enumerate((0, 1, 2, 4, 8)):
    print(f"   GND passes {p}: " + "  ".join(f"{k} {np.median(alone[:, i, j]):6.3f} ({alone[:, i, j].max():6.2f})" for j, k in enumerate(K)))

print("\ncells (power + GND): shipped against 'both p_r', and CPU seconds of the whole analysis (single thread, this machine)")
ratio = {"adaptive": [], "fine": []}
for name in names:
    d = np.load(h.OUT / f"a_{name}.npz")
    for mode in ("adaptive", "fine"):
        sel = (d["hist_series"] == mode) & (d["hist_loop"] != "GND")
        pr = int(d["hist_step"][sel].max())
        a, b = d[f"cells_{mode}"], d["cells_both"][pr]
        ratio[mode].append((b.sum() / a.sum(), b[1] / a[1], float(d["cpu_both"][pr]) / float(d[f"cpu_{mode}"])))
for mode in ("adaptive", "fine"):
    r = np.array(ratio[mode])
    print(f"   {mode:8s}: total cells both/shipped median {np.median(r[:, 0]):.2f} max {r[:, 0].max():.2f}; GND cells median {np.median(r[:, 1]):.2f} max {r[:, 1].max():.2f}; CPU both/shipped median {np.median(r[:, 2]):.2f} max {r[:, 2].max():.2f}")
