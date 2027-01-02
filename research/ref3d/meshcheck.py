"""Two 3-D runs of the same board on different meshes: what changes?  usage: meshcheck.py board tag_a tag_b"""
import json, sys
import numpy as np
from metrics import difference, features, poles


def row(board, tag):
    d = np.load(f"out/fem_{board}_{tag}.npz")
    f, z = d["f_ghz"], d["z"]
    info = json.loads(str(d["info"]))
    out = {"dofs": info["dofs"], "f": f, "z": z, "Z11": features(f, z[:, 0, 0])}
    if z.shape[1] > 1:
        out["Z22"], out["Z21"] = features(f, z[:, 1, 1]), features(f, z[:, 1, 0])
    out["poles"] = []
    for fp, _ in out["Z11"]["peaks"][:3]:
        fit = poles(f, z, 0.94 * fp, 1.06 * fp)
        if fit:
            out["poles"].append(fit[0])
    return out


if __name__ == "__main__":
    board, ta, tb = sys.argv[1:4]
    a, b = row(board, ta), row(board, tb)
    print(f"{board}: {ta} ({a['dofs']} unknowns) against {tb} ({b['dofs']} unknowns)")
    for key in ("Z11", "Z22", "Z21"):
        if key in a:
            fa, fb = a[key], b[key]
            print(f"  {key}: C {fa['C_pF']:.3f} / {fb['C_pF']:.3f} pF ({100 * (fa['C_pF'] / fb['C_pF'] - 1):+.2f} %)   L {fa['L_pH']:.2f} / {fb['L_pH']:.2f} pH ({100 * (fa['L_pH'] / fb['L_pH'] - 1):+.2f} %)   peaks "
                  + ", ".join(f"{x:.3f} GHz {v:.2f} / {w:.2f} ohm ({100 * (v / w - 1):+.1f} %)" for (x, v), (_, w) in zip(fa["peaks"][:3], fb["peaks"][:3])))
    print("  poles f GHz (Q): " + ", ".join(f"{x:.4f} ({q:.1f}) / {y:.4f} ({r:.1f}): {100 * (x / y - 1):+.3f} % ({100 * (q / r - 1):+.1f} %)" for (x, q), (y, r) in zip(a["poles"], b["poles"])))
    d = difference(a["f"], a["z"], b["z"])
    print("  |Z| deviation median / P90 / max %: " + "; ".join(f"{k} {100 * v['all'][0]:.2f} / {100 * v['all'][1]:.2f} / {100 * v['all'][2]:.1f} (at {v['all'][3]:.2f} GHz)" for k, v in d.items()))
