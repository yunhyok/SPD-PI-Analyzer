"""One source tree against the references of cases2.py. The boards, the command and the table of research/lift/bench.py.

    python bench2.py TREE TAG [NAME ..]     solves the boards with the tree -> out/TAG_NAME.npz
    python bench2.py table TAG [TAG ..]     the text table of bench.py
    python bench2.py md TAG [TAG ..]        table.md: one section per board, from whatever has been solved so far

Where ports 1 and 2 are on different nets nothing is closed: the second group of columns is then the error of the whole
matrix, |dZij| / sqrt(|Zii Zjj|) over all entries, and R and L are those of a port itself: R + jwL + A / (jw) through
its open impedance at 100 kHz and 1 MHz.
"""
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402

import boards2  # noqa: E402
from cases2 import TODO2  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BANDS = [(1e5, 1e7), (1e7, 1e8), (1e8, 1e9), (1e9, 3.0001e9)]


def ref(name):
    d = np.load(f"{HERE}/ref/ref_{name}.npz")
    return d["hz"], d["z"]


def closed(z, k=1, short=1e-3):
    """Port 1 with port k + 1 on 1 mohm."""
    return z[:, 0, 0] - z[:, 0, k] * z[:, k, 0] / (z[:, k, k] + short)


def one_net(b):
    """Ports 1 and 2 drive the same net: closing port 2 makes a loop."""
    return len({b["sheets"][boards2.sheet_at(b, x, y, la)][0] for x, y, la, _ in b["ports"][:2]}) == 1


def scaled(z, r):
    size = np.sqrt(abs(np.einsum("fii->fi", r)))
    return 100 * abs(z - r) / (size[:, :, None] * size[:, None, :])


def series(z, hz, i=0, f=1e6):
    """R and L of port i + 1, mohm and pH, at the sample next to f."""
    k = abs(hz - f).argmin()
    w = 2 * np.pi * hz[[0, k]]
    d = np.diff(1j * w * z[[0, k], i, i])[0]
    return 1e3 * d.imag / (w[1] - w[0]), -1e12 * d.real / (w[1] ** 2 - w[0] ** 2)


def cells(z, r, hz, looped):
    o = 100 * abs(abs(np.einsum("fii->fi", z)) / abs(np.einsum("fii->fi", r)) - 1)
    if looped:
        k = abs(hz - 1e6).argmin()
        w = 2 * np.pi * hz[k]
        c = 100 * abs(closed(z) - closed(r)) / abs(closed(r))
        rl = [(1e3 * v[k].real, 1e12 * v[k].imag / w) for v in (closed(z), closed(r))]
    else:
        c, rl = scaled(z, r), [series(z, hz), series(r, hz)]
    row = []
    for e in (o, c):
        for lo, hi in BANDS:
            k = (hz >= lo) & (hz < hi)
            row.append((np.median(e[k]), np.percentile(e[k], 90)))
    return row, rl


def table(tags):
    for tag in tags:
        print(f"== {tag}")
        print("   median/P90 in 0.1-10, 10-100 MHz, 0.1-1, 1-3 GHz: open |Zii| %, then |dZ|/|Z| % with port 2 on 1 mohm, or the whole matrix; loop or port R (mohm) and L (pH) at 1 MHz, exact in ()")
        for name, make in TODO2.items():
            path = f"{HERE}/out/{tag}_{name}.npz"
            if not os.path.exists(path):
                continue
            hz, r = ref(name)
            looped = one_net(make())
            row, ((ra, la), (rb, lb)) = cells(np.load(path)["z"], r, hz, looped)
            part = [" ".join(f"{m:6.2f}/{p:6.1f}" for m, p in row[k : k + 4]) for k in (0, 4)]
            print(f"{name:7s} open {part[0]}  {'closed' if looped else 'matrix'} {part[1]}  R {ra:6.3f}({rb:6.3f}) L {la:6.1f}({lb:6.1f})")


def drawing(b):
    """Stack, ports and vias of a board in words, from the dict that every solver reads."""
    er, tand = boards2.per_gap(b, "er", boards2.ER), boards2.per_gap(b, "tand", boards2.TAND)
    same = len(set(er)) == len(set(tand)) == 1
    text = []
    for k, (name, t) in enumerate(b["layers"]):
        copper = " + ".join(
            net + ("" if (len(p), len(m)) == (1, 0) and p[0] == b["sheets"][-1][2][0] else " " + " ".join(box(v) for v in p) + "".join(f" without {box(v)}" for v in m))
            for net, at, p, m in b["sheets"] if at == k
        )
        text.append(f"{name} ({copper}, {t * 1e6:g} um)")
        if k < len(b["gaps"]):
            text.append(f"{b['gaps'][k] * 1e3:g} mm" + ("" if same else f" er {er[k]:g} tand {tand[k]:g}"))
    names = [n for n, _ in b["layers"]]
    ports = "; ".join(f"{k + 1} {names[i]}-{names[j]} at ({x * 1e3:.2f}, {y * 1e3:.2f})" for k, (x, y, i, j) in enumerate(b["ports"]))
    vias = {}
    for _, _, i, j, _ in b["ties"]:
        vias[names[i], names[j]] = vias.get((names[i], names[j]), 0) + 1
    joined = ", ".join(f"{n} {i}-{j}" for (i, j), n in vias.items())
    parts = f". Parts: {len(b['parts'])} of {b['parts'][0][4]} (F, ohm, H)" if b.get("parts") else ""
    return f"{' / '.join(text)}. Ports (mm): {ports}. Vias: {joined}{parts}."


def box(v):
    x0, y0, x1, y1 = (1e3 * a for a in v)
    return f"[{x0:.2f}..{x1:.2f} x {y0:.2f}..{y1:.2f} mm]"


def markdown(tags):
    from run_mlplane import HZ, compare

    def cross(name, b):
        r, z16, z32 = (np.load(f"{HERE}/out/{kind}_{name}.npz")["z"] for kind in ("x", "ml", "ml_h0.3_32"))
        # A polygon of n nodes instead of a disc costs about n^-2: the third value is for a true disc.
        rows = [compare(z, r, b) for z in (z16, z32, (4 * z32 - z16) / 3)]
        return "; ".join(
            f"{k} median {' -> '.join(f'{np.nanmedian(row[k]):.3f}' for row in rows)} %, "
            f"max {' -> '.join(f'{np.nanmax(row[k]):.2f}' for row in rows)} % (32 nodes: at {HZ[np.nanargmax(rows[1][k])] / 1e6:g} MHz)"
            for k in rows[0]
        )

    shifts = open(f"{HERE}/out/shift.txt").read().splitlines() if os.path.exists(f"{HERE}/out/shift.txt") else []
    head = "| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | {} 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |"
    out = [open(f"{HERE}/table_head.md").read().rstrip()]
    for name, make in TODO2.items():
        if not os.path.exists(f"{HERE}/ref/ref_{name}.npz"):
            continue
        b = make()
        looped = one_net(b)
        hz, r = ref(name)
        out += ["", f"## {name}", "", drawing(b), ""]
        out.append(f"Cross-check exact2 / mlplane: {cross(name, b)}." if os.path.exists(f"{HERE}/out/ml_h0.3_32_{name}.npz") else "Cross-check: not run.")
        out += ["", *(f"    {line}" for line in shifts if line.split()[0] == name), ""]
        out += [head.format("closed" if looped else "matrix"), "|:---|" + "---:|" * 10]
        for tag in tags:
            path = f"{HERE}/out/{tag}_{name}.npz"
            if os.path.exists(path):
                z = np.load(path)["z"]
                row, pair = cells(z, r, hz, looped)
                pairs = [pair] if looped else [[series(v, hz, i) for v in (z, r)] for i in range(z.shape[1])]
                with np.load(path) as d:
                    label = f"{tag} ({d['switch']})" if str(d.get("switch", "")) else tag
                out.append(
                    f"| {label} | " + " | ".join(f"{m:.2f} / {p:.1f}" for m, p in row)
                    + " | " + "; ".join(f"{a[0]:.3f} ({e[0]:.3f})" for a, e in pairs)
                    + " | " + "; ".join(f"{a[1]:.1f} ({e[1]:.1f})" for a, e in pairs) + " |"
                )
        nets = [b["sheets"][boards2.sheet_at(b, x, y, la)][0] for x, y, la, _ in b["ports"]]
        known = [(tag, f"{HERE}/out/{tag}_{name}.npz") for tag in tags]
        known = [("exact", r)] + [(tag, np.load(path)["z"]) for tag, path in known if os.path.exists(path)]
        for i in range(len(nets)):
            for j in range(i + 1, len(nets)):
                if nets[i] != nets[j]:
                    at = [abs(hz - f).argmin() for f in (1e6, 1e7, 1e8, 1e9)]
                    out += ["", f"|Z{i + 1}{j + 1}| between nets at {', '.join(f'{hz[k] / 1e6:.3g}' for k in at)} MHz, ohm: " + "; ".join(f"{tag} " + ", ".join(f"{abs(z[k, i, j]):.3g}" for k in at) for tag, z in known) + "."]
        runs = {tag: np.load(f"{HERE}/out/{tag}_{name}.npz") for tag in tags if os.path.exists(f"{HERE}/out/{tag}_{name}.npz")}
        if runs:
            usual = "주파수 설정 없음", "GND 분포 전압 해석", "2.5D 삼각형 메시", "공진 피크"
            odd = [f"{tag}: {w}" for tag, d in runs.items() for w in d["warnings"] if not w.startswith(usual)]
            read = {str(d["read"]) for d in runs.values()}
            assert len(read) == 1, read
            out += ["", f"Read by the program as: {read.pop()}. Warnings other than the four usual ones: {'; '.join(odd) or 'none'}."]
    with open(f"{HERE}/table.md", "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")


def solve(tree, tag, names):
    sys.path.insert(0, tree)
    import pi_analyzer
    from pi_analyzer.api import analyze
    from pi_analyzer.circuits import read_circuits
    from pi_analyzer.layout import read_layout

    assert pi_analyzer.__file__.startswith(tree), pi_analyzer.__file__
    for name in names or TODO2:
        b = TODO2[name]()
        path = f"{HERE}/spd/{name}.spd"
        with open(path, "w", encoding="ascii") as f:
            f.write(boards2.spd(b))
        hz = ref(name)[0]
        # What the program reads of the file: layers, and per net the sheets with their area and the vias.
        c = read_circuits(path)
        board = read_layout(__import__("pathlib").Path(path), c, lambda *_: None)
        nets = [
            f"{net}: " + " + ".join(f"{s.layer.removeprefix('Signal$')} {s.shape.area * 1e6:.1f} mm2" for s in n.sheets) + f", {len(n.lines)} vias"
            for net, n in sorted(board.nets.items())
        ]
        read = f"{len(board.layers)} layers, {len(c.ports)} ports, {len(c.parts)} parts; " + "; ".join(nets)
        # It must be the board that was meant: the same sheets, areas and vias, net by net.
        for net, n in board.nets.items():
            want = [(k, sum((x1 - x0) * (y1 - y0) for x0, y0, x1, y1 in p) - sum((x1 - x0) * (y1 - y0) for x0, y0, x1, y1 in m)) for u, k, p, m in b["sheets"] if u == net]
            order = list(board.layers)
            have = sorted((order.index(s.layer), s.shape.area) for s in n.sheets)
            assert [k for k, _ in have] == [k for k, _ in sorted(want)] and np.allclose([a for _, a in have], [a for _, a in sorted(want)]), (have, want)
            ties = sum(b["sheets"][boards2.sheet_at(b, x, y, la)][0] == net for x, y, la, *_ in b.get("ties", ()))
            assert ties == len(n.lines), (net, ties, len(n.lines))
        assert len(c.parts) == len(b.get("parts", ())) and len(board.nets) == len({u for u, *_ in b["sheets"]})
        t = time.time()
        try:
            r = analyze(path, hz, backend="cpu", workers=1, mesh="adaptive")
        except Exception as error:  # a variant may not solve every board; the table then lacks it
            print(name, "FAILED", type(error).__name__, error, flush=True)
            continue
        np.savez(f"{HERE}/out/{tag}_{name}.npz", hz=hz, z=r.z, seconds=time.time() - t, warnings=r.warnings, details=r.details, read=read, switch=os.environ.get("SWITCH", ""))
        print(f"{name} {time.time() - t:.1f} s | {read}", flush=True)
        for line in (*r.details, *(f"! {w}" for w in r.warnings)):
            print("    ", line, flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "table":
        table(sys.argv[2:])
    elif sys.argv[1] == "md":
        markdown(sys.argv[2:])
    else:
        solve(os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3:])
