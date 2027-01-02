"""The same boards with mlplane.py (triangular elements, real 40 um discs, parts and vias inside the mesh).

    python run_mlplane.py [NAME ..] [--h 0.3] [--ring 16]      -> out/ml_NAME.npz, lines in out/cross.txt; solves what is missing
Both codes are evaluated at the same frequencies. "scaled" is |dZij| / sqrt(|Zii Zjj|) over all entries; "loop" is the
impedance of port 1 with port 2 on 1 mohm (boards whose ports 1 and 2 are on one net), which does not hide R and L
under 1 / (w C); "transfer" is |dZij| / |Zij| over the entries between different ports that are above 1e-6 of
sqrt(|Zii Zjj|). Smaller ones drown in the rounding of mlplane.py with the vias in its matrix: see check_transfer.py.
"""
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402
import shapely  # noqa: E402

import sys as _s, os as _o; _s.path += [_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../..", k) for k in ("multilayer", "ref25d")]  # cases, boards, exact25d, mlplane
import cases  # noqa: E402
from boards2 import ER, SIGMA, TAND, per_gap, sheet_at  # noqa: E402
from cases2 import TODO2  # noqa: E402
from exact2 import Model  # noqa: E402
from mlplane import Board  # noqa: E402

HZ = np.array([1e5, 1e6, 3e6, 1e7, 3e7, 1e8, 3e8, 6e8, 1e9, 1.5e9, 2e9, 3e9])


def convert(b):
    """A board dict as an mlplane.Board."""
    m, sigma = Board(), b.get("sigma", SIGMA)
    er, tand = per_gap(b, "er", ER), per_gap(b, "tand", TAND)
    for k, (name, t) in enumerate(b["layers"]):
        m.copper(name, t, sigma)
        if k < len(b["gaps"]):
            m.dielectric(b["gaps"][k], er[k], tand[k])
    for _, layer, plus, minus in b["sheets"]:
        copper, holes = (shapely.union_all([shapely.box(*box) for box in boxes]) for boxes in (plus, minus))
        m.sheet(b["layers"][layer][0], copper.difference(holes))
    top = np.cumsum([0.0] + [t + g for (_, t), g in zip(b["layers"], b["gaps"])])
    for k, (x, y, la, lb) in enumerate(b["ports"]):
        m.port(f"P{k + 1}", x, y, cases.LAND, sheet_at(b, x, y, la), sheet_at(b, x, y, lb))
    for x, y, la, lb, radius in b["ties"]:
        # The DC resistance of the barrel between the facing surfaces, as in exact2.py.
        r = (top[lb] - top[la] - b["layers"][la][1]) / (sigma * np.pi * radius**2)
        m.branch(x, y, radius, sheet_at(b, x, y, la), sheet_at(b, x, y, lb), lambda w, r=r: r)
    for x, y, la, lb, (c, r, ell) in b.get("parts", ()):
        z = lambda w, c=c, r=r, ell=ell: r + 1j * w * ell + 1 / (1j * w * c)  # noqa: E731
        m.branch(x, y, cases.LAND, sheet_at(b, x, y, la), sheet_at(b, x, y, lb), z)
    return m


def loop(z):
    return z[:, 0, 0] - z[:, 0, 1] * z[:, 1, 0] / (z[:, 1, 1] + 1e-3)


def one_net(b):
    """Ports 1 and 2 drive the same net, so that closing port 2 makes a loop."""
    return len({b["sheets"][sheet_at(b, x, y, la)][0] for x, y, la, _ in b["ports"][:2]}) == 1


def compare(z, r, b):
    scale = np.sqrt(abs(np.einsum("fii->fi", r)))
    off = ~np.eye(r.shape[1], dtype=bool)
    size = scale[:, :, None] * scale[:, None, :]
    scaled = (100 * abs(z - r) / size).max(axis=(1, 2))
    rows = {"scaled": scaled}
    large = abs(r) > 1e-6 * size
    seen = large[:, off].any(axis=1)
    if seen.any():
        transfer = np.where(large, 100 * abs(z - r) / abs(r), 0.0)[:, off].max(axis=1)
        rows["transfer"] = np.where(seen, transfer, np.nan)
    if one_net(b):
        rows["loop"] = 100 * abs(loop(z) - loop(r)) / abs(loop(r))
    return rows


def main():
    args = sys.argv[1:]
    h, ring = (float(args[args.index(k) + 1]) if k in args else v for k, v in (("--h", 0.3), ("--ring", 16)))
    tag = "" if (h, ring) == (0.3, 16) else f"_h{h:g}_{ring:g}"
    names = [a for a in args if a in TODO2 or a in cases.TODO] or TODO2
    with open(f"out/cross{tag}.txt", "a") as out:
        for name in names:
            b = (TODO2.get(name) or cases.TODO.get(name))()
            b.setdefault("ties", ())
            path, mine = f"out/x_{name}.npz", f"out/ml{tag}_{name}.npz"
            if not os.path.exists(path):
                np.savez(path, hz=HZ, z=Model(b, cases.H).solve(HZ))
            if not os.path.exists(mine):
                info, t = {}, time.time()
                z = convert(b).solve(HZ, h * 1e-3, int(ring), mass="mixed", info=info)
                np.savez(mine, hz=HZ, z=z, nodes=info["nodes"], unknowns=info["unknowns"], seconds=time.time() - t)
            with np.load(path) as d, np.load(mine) as e:
                rows = compare(e["z"], d["z"], b)
            text = f"{name:7s} h {h:g} mm ring {ring:g}  " + "  ".join(f"{k} median {np.nanmedian(v):.3f} max {np.nanmax(v):.3f} % at {HZ[np.nanargmax(v)] / 1e6:g} MHz" for k, v in rows.items())
            for line in (text, *(f"    {k:9s}" + " ".join(f"{e:8.4f}" for e in v) for k, v in rows.items())):
                print(line, flush=True)
                print(line, file=out, flush=True)


if __name__ == "__main__":
    main()
