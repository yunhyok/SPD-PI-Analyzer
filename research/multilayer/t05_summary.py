"""One table of every case: v0.4.0 (adaptive) and the contact-form prototype against the exact 2.5D reference.

python t05_summary.py  ->  out/t05_summary.txt   (reads out/ref_*.npz, out/pkg_*.npz, out/proto_*.npz, out/t02_case_i.npz)
Numbers are percent: median / P90 of | |Zii| - |Zii,ref| | / |Zii,ref| and of |Zij - Zij,ref| / sqrt(|Zii,ref Zjj,ref|), i != j.
"""
import os

import numpy as np

BANDS = [(1e5, 1e7), (1e7, 1e8), (1e8, 1e9), (1e9, 3.0001e9)]
ORDER = ["i", "v12", "vt", "ii0", "ii4", "ii12", "iinear", "iii", "iiih", "iiib", "vi", "iv"]


def errors(z, ref, hz, band):
    pick = (hz >= band[0]) & (hz < band[1])
    z, ref = z[pick], ref[pick]
    n = z.shape[1]
    d = np.arange(n)
    own = abs(abs(z[:, d, d]) - abs(ref[:, d, d])) / abs(ref[:, d, d])
    scale = np.sqrt(abs(ref[:, d, d])[:, :, None] * abs(ref[:, d, d])[:, None, :])
    off = (abs(z - ref) / scale)[:, ~np.eye(n, dtype=bool)]
    return [100 * np.median(own), 100 * np.percentile(own, 90), 100 * np.median(off), 100 * np.percentile(off, 90)]


def row(label, z, ref, hz):
    cells = []
    for band in BANDS:
        e = errors(z, ref, hz, band)
        cells.append(f"{e[0]:7.2f}/{e[1]:7.1f} {e[2]:6.2f}/{e[3]:6.1f}")
    return f"{label:26s} " + " | ".join(cells)


if __name__ == "__main__":
    lines = ["case / model                 " + " | ".join(f"{lo:.0e}-{hi:.0e} Zii med/P90  Zij med/P90"[:29].ljust(29) for lo, hi in BANDS)]
    for name in ORDER:
        if name == "i":
            d = np.load("out/t02_case_i.npz")
            hz, ref, pkg = d["hz"], d["ref_0.0001"], {"adaptive": d["adaptive_0.0001"], "uniform": d["uniform_0.0001"]}
        else:
            found = [f for f in (f"out/ref_{name}.npz", f"out/pkg_{name}.npz") if os.path.exists(f)]
            if len(found) < 2:
                lines.append(f"{name}: not run")
                continue
            r = np.load(found[0])
            hz, ref, pkg = r["hz"], r["z"], np.load(found[1])
        lines.append(row(f"{name}: v0.4.0 adaptive", pkg["adaptive"], ref, hz))
        if os.path.exists(f"out/proto_{name}.npz"):
            p = np.load(f"out/proto_{name}.npz")
            if len(p["hz"]) == len(hz) and np.isfinite(p["contact"]).all() and abs(p["contact"]).max() < 1e6:
                lines.append(row(f"{name}: contact form", p["contact"], ref, hz))
            else:
                lines.append(f"{name}: contact form             singular (|Z| up to {abs(p['contact']).max():.1e} ohm)")
    with open("out/t05_summary.txt", "w") as f:
        for line in lines:
            print(line)
            print(line, file=f)
