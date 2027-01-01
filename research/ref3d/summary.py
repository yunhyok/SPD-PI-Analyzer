"""One row per board from out/compare_<board>.json (program mode adaptive unless given).  usage: summary.py [mode]"""
import json, sys

mode = sys.argv[1] if len(sys.argv) > 1 else "adaptive"
label = f"program {mode}"
print(f"| board | C % | poles: f % (Q %) | first peak height %: Z11, Z22, Z21 | \\|Z21\\| dev %: median / P90 / max | \\|Z11\\| dev % after port-inductance alignment: median / P90 / max |")
print("|---|---|---|---|---|---|")
for board in ("cavity_col", "a_plain", "b_stitched", "c_gslot", "c_pslot", "d_antipads"):
    try:
        d = json.load(open(f"out/compare_{board}.json"))
    except FileNotFoundError:
        continue
    ref, ft = d["features"]["3-D FEM"], d["features"][label]
    c = 100 * (ft["Z21"]["C_pF"] / ref["Z21"]["C_pF"] - 1)  # from Z21: free of the port loop
    cells = []
    for a, q in ft["poles"]:
        b, qb = min(ref["poles"], key=lambda r: abs(r[0] - a))
        cells.append(f"{100 * (a / b - 1):+.2f} ({100 * (q / qb - 1):+.0f})")
    heights = []
    for key in ("Z11", "Z22", "Z21"):
        p, r = ft[key]["peaks"][0], ref[key]["peaks"][0]
        heights.append(f"{100 * (p[1] / r[1] - 1):+.0f}")
    z21 = d["differences"][label]["Z21"]["all"]
    al = d.get("aligned", {}).get(label, {}).get("Z11", {}).get("all") or d["differences"][label]["Z11"]["all"]
    print(f"| {board} | {c:+.2f} | {', '.join(cells)} | {', '.join(heights)} | {100 * z21[0]:.1f} / {100 * z21[1]:.1f} / {100 * z21[2]:.0f} | {100 * al[0]:.1f} / {100 * al[1]:.1f} / {100 * al[2]:.0f} |")
