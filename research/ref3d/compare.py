"""SPD PI Analyzer against the 3-D reference for one board.

usage: compare.py board [fem tag=base]     reads out/fem_<board>_<tag>.npz and out/prog_<board>_<mode>.npz,
writes out/compare_<board>.md and out/compare_<board>.json
"""
import json, sys
import numpy as np
from boards import ALL as BOARDS
from metrics import difference, features, match_peaks, poles

MODES = ("uniform", "adaptive", "fine")


def load(path):
    d = np.load(path)
    return {"f_ghz": d["f_ghz"], "z": d["z"]}


def summary(curve):
    f, z = curve["f_ghz"], curve["z"]
    n = z.shape[1]
    out = {"Z11": features(f, z[:, 0, 0])}
    if n > 1:
        out["Z22"] = features(f, z[:, 1, 1])
        out["Z21"] = features(f, z[:, 1, 0])
    # natural frequencies: one pole fitted to all entries in a window of +-6 % around every peak of |Z11| or |Z22|
    found = []
    for fp, _ in sorted(p for key in ("Z11", "Z22") if key in out for p in out[key]["peaks"]):
        if fp < 11.3 and not any(abs(fp / q[0] - 1) < 0.03 for q in found):
            fit = poles(f, z, 0.94 * fp, 1.06 * fp)
            if fit and abs(fit[0][0] / fp - 1) < 0.03:
                found.append((float(fit[0][0]), float(fit[0][1])))
    out["poles"] = found
    return out


def compare(board, tag="base"):
    ref = load(f"out/fem_{board}_{tag}.npz")
    rows = {"3-D FEM": ref}
    for mode in MODES:
        try:
            rows[f"program {mode}"] = load(f"out/prog_{board}_{mode}.npz")
        except FileNotFoundError:
            pass
    feats = {label: summary(curve) for label, curve in rows.items()}
    lines = [f"### {board} (reference: out/fem_{board}_{tag}.npz)", "",
             "| curve | C pF | L11 pH | L22 pH | M21 pH | f_series1 GHz | Z11 peaks: f GHz (ohm) |", "|---|---|---|---|---|---|---|"]
    for label, ft in feats.items():
        a = ft["Z11"]
        l22 = f"{ft['Z22']['L_pH']:.1f}" if "Z22" in ft else "-"
        m21 = f"{ft['Z21']['L_pH']:.1f}" if "Z21" in ft else "-"
        fs = "-" if a["f_series_GHz"] is None else f"{a['f_series_GHz']:.4f}"
        peaks = ", ".join(f"{p:.3f} ({v:.2f})" for p, v in a["peaks"][:4])
        lines.append(f"| {label} | {a['C_pF']:.3f} | {a['L_pH']:.1f} | {l22} | {m21} | {fs} | {peaks} |")
    lines += ["", "Natural frequencies from a pole fit of all entries, f GHz (Q); they do not depend on the port that is looked at:", ""]
    for label, ft in feats.items():
        lines.append(f"- {label}: " + ", ".join(f"{a:.4f} ({q:.1f})" for a, q in ft["poles"]))
    lines += ["", "Program poles against the nearest reference pole, frequency % (Q %):", ""]
    for label, ft in feats.items():
        if label != "3-D FEM" and feats["3-D FEM"]["poles"]:
            cells = []
            for a, q in ft["poles"]:
                b, qb = min(feats["3-D FEM"]["poles"], key=lambda r: abs(r[0] - a))
                cells.append(f"{a:.3f} vs {b:.3f}: {100 * (a / b - 1):+.2f} ({100 * (q / qb - 1):+.1f})")
            lines.append(f"- {label}: " + "; ".join(cells))
    out = {"features": feats, "differences": {}, "peaks": {}}
    lines += ["", "Program minus reference:", "", "| mode | C % | L11 % | L22 % | M21 % | f_series % | peak f % (first three) | peak height % (first three) |", "|---|---|---|---|---|---|---|---|"]
    r = feats["3-D FEM"]
    for label, ft in feats.items():
        if label == "3-D FEM":
            continue
        pct = lambda a, b: "-" if a is None or b is None else f"{100 * (a / b - 1):+.2f}"
        pairs = match_peaks(ft["Z11"]["peaks"], r["Z11"]["peaks"])[:3]
        out["peaks"][label] = pairs
        lines.append(f"| {label} | {pct(ft['Z11']['C_pF'], r['Z11']['C_pF'])} | {pct(ft['Z11']['L_pH'], r['Z11']['L_pH'])} | "
                     + (f"{pct(ft['Z22']['L_pH'], r['Z22']['L_pH'])} | {pct(ft['Z21']['L_pH'], r['Z21']['L_pH'])} | " if "Z22" in ft else "- | - | ")
                     + f"{pct(ft['Z11']['f_series_GHz'], r['Z11']['f_series_GHz'])} | " + ", ".join(f"{100 * (fp / fr - 1):+.2f}" for fr, fp, _, _ in pairs)
                     + " | " + ", ".join(f"{100 * (zp / zr - 1):+.1f}" for _, _, zr, zp in pairs) + " |")
    lines += ["", "|Z| deviation from the reference, median / P90 / max in % (band in GHz):", "", "| mode | entry | 0.05-1 | 1-6 | 6-12 | all: median / P90 / max (at GHz) |", "|---|---|---|---|---|---|"]
    for label, curve in rows.items():
        if label == "3-D FEM":
            continue
        n = min(len(curve["f_ghz"]), len(ref["f_ghz"]))
        d = difference(ref["f_ghz"][:n], curve["z"][:n], ref["z"][:n])
        out["differences"][label] = d
        for entry, row in d.items():
            cells = [" / ".join(f"{100 * v:.1f}" for v in row[b]) if b in row else "-" for b in ("0-1", "1-6", "6-12.5")]
            a = row["all"]
            lines.append(f"| {label} | {entry} | {cells[0]} | {cells[1]} | {cells[2]} | {100 * a[0]:.1f} / {100 * a[1]:.1f} / {100 * a[2]:.0f} ({a[3]:.2f}) |")
    # The strap of a via-fed port is outside the 2.5-D model: put the difference of the low-frequency self
    # inductances in series with each program port and look at what is left.
    if any(p.get("kind") == "top" for p in BOARDS[board]()["ports"]):
        lines += ["", "After adding the low-frequency difference of the self inductances in series with each program port (the strap of the 3-D port is outside the 2.5-D model):", "",
                  "| mode | entry | 0.05-1 | 1-6 | 6-12 | all: median / P90 / max (at GHz) |", "|---|---|---|---|---|---|"]
        for label, curve in rows.items():
            if label == "3-D FEM":
                continue
            n = min(len(curve["f_ghz"]), len(ref["f_ghz"]))
            w = 2 * np.pi * ref["f_ghz"][:n] * 1e9
            z = curve["z"][:n].copy()
            for k, key in enumerate(("Z11", "Z22")[: z.shape[1]]):
                z[:, k, k] += 1j * w * (r[key]["L_pH"] - feats[label][key]["L_pH"]) * 1e-12
            d = difference(ref["f_ghz"][:n], z, ref["z"][:n])
            out.setdefault("aligned", {})[label] = d
            for entry in ("Z11", "Z22"):
                if entry in d:
                    row = d[entry]
                    cells = [" / ".join(f"{100 * v:.1f}" for v in row[b]) if b in row else "-" for b in ("0-1", "1-6", "6-12.5")]
                    a = row["all"]
                    lines.append(f"| {label} | {entry} | {cells[0]} | {cells[1]} | {cells[2]} | {100 * a[0]:.1f} / {100 * a[1]:.1f} / {100 * a[2]:.0f} ({a[3]:.2f}) |")
    text = "\n".join(lines) + "\n"
    open(f"out/compare_{board}.md", "w").write(text)
    json.dump(out, open(f"out/compare_{board}.json", "w"), indent=1, default=float)
    return text


if __name__ == "__main__":
    print(compare(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "base"))
