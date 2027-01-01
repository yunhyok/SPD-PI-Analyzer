"""Tables of experiment A from out/expA_*.json (see expA.py)."""
import glob
import json

import numpy as np

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
runs = {}
for path in sorted(glob.glob(HERE + "/out/expA_*.json")):
    r = json.load(open(path))
    key = (r["loss"], r["lattice"], r["scale"], r["n"])
    if key in runs:  # runs split by mass
        runs[key]["eigen"].update(r["eigen"])
        runs[key]["z"].update(r["z"])
    else:
        runs[key] = r
masses = ("lumped", "consistent", "50/50", "5/8 lumped", "0.55 lumped", "0.575 lumped")
print("Experiment A. Plate 60 x 40 mm, er 4, three ring ports of 0.1 mm radius, 40 modes below 10 GHz.")
print("Reference: analytic ring-port series (analytic.py). P1 on pi_analyzer.mesh.triangulate + wells.\n")
print("A1. Resonance frequencies: largest |relative error| over the 40 modes [%] (error of the (8,0) mode at 9.99 GHz in brackets)")
print(f"{'lattice':22s} {'lambda/h':>8s} {'nodes':>6s} | " + " | ".join(f"{m:>19s}" for m in masses))
for key in sorted(runs, key=lambda k: (k[0] != "fr4", k[1], k[2], -k[3])):
    r = runs[key]
    if key[0] != "fr4":
        continue
    cells = [f"{r['eigen'][m]['max']:8.4f} ({r['eigen'][m]['err_percent'][-1]:+8.4f})" if m in r["eigen"] else " " * 19 for m in masses]
    print(f"{key[1] + ' x' + format(key[2], 'g'):22s} {r['per_wavelength']:8.1f} {r['nodes']:6d} | " + " | ".join(cells))
for loss in ("fr4", "low"):
    for band in ("linear 1-10 GHz (301)", "linear 5-10 GHz (subset)", "log 0.1-10 GHz (201)"):
        print(f"\nA2. |Z| error [%], loss {loss}, band {band}: self median / P90 / max ; transfer median / P90 / max")
        print(f"{'lattice':22s} {'lambda/h':>8s} | " + " | ".join(f"{m:>41s}" for m in masses))
        for key in sorted(runs, key=lambda k: (k[1], k[2], -k[3])):
            r = runs[key]
            if key[0] != loss:
                continue
            cells = []
            for m in masses:
                if m in r["z"]:
                    s, t = r["z"][m][band]["self"], r["z"][m][band]["transfer"]
                    cells.append(f"{s['median']:5.2f}/{s['p90']:5.2f}/{s['max']:6.2f} ; {t['median']:5.2f}/{t['p90']:6.2f}/{t['max']:7.2f}")
                else:
                    cells.append(" " * 41)
            print(f"{key[1] + ' x' + format(key[2], 'g'):22s} {r['per_wavelength']:8.1f} | " + " | ".join(cells))
print("\nA3. Passivity and reciprocity of every run: largest |Z - Z^T| / max |Z| and smallest eigenvalue of Re Z [ohm]")
rec = [r["z"][m]["reciprocity"] for r in runs.values() for m in r["z"]]
pas = [r["z"][m]["min_eig_re"] for r in runs.values() for m in r["z"]]
print(f"   {len(rec)} runs: reciprocity at most {max(rec):.1e}; smallest eigenvalue of Re Z between {min(pas):.3e} and {max(pas):.3e}")
print("\nA4. Order of the error: max |frequency error| at lambda/h, and the ratio between successive meshes (4 = second order at pitch ratio 2 ...)")
for lattice, scale in (("square", 1.0), ("hex", 1.0746)):
    ns = sorted((k[3] for k in runs if k[:3] == ("fr4", lattice, scale)), reverse=True)
    for m in masses:
        if not all(m in runs[("fr4", lattice, scale, n)]["eigen"] for n in ns):
            continue
        e = [runs[("fr4", lattice, scale, n)]["eigen"][m]["max"] for n in ns]
        order = [np.log(e[i + 1] / e[i]) / np.log(ns[i] / ns[i + 1]) for i in range(len(ns) - 1)]
        print(f"   {lattice:6s} {m:11s} " + "  ".join(f"1/{n}: {x:.4f}" for n, x in zip(ns, e)) + "   observed order " + ", ".join(f"{o:.2f}" for o in order))
