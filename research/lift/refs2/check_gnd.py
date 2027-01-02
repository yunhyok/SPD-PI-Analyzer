"""Four GND sheets: what one inductance per GND sheet loses against the coupled sheets.

With the rail P between the GND sheets a and b referred to w_a phi_a + w_b phi_b, its loop is one over the height
g = d_a d_b / (d_a + d_b) plus that of the GND network alone, which carries the current of the GND pin less the images
w_a, w_b of the rail. That second part is solved here on the lattice of exact2.py in three forms:
  coupled   every cavity between two GND sheets has its height (exact)
  parallel  mu / 2 times the heights of the two cavities of a sheet in parallel, per sheet (lift b)
  fitted    heights h_k >= 0 per sheet with h_i + h_k = distance of i and k, least squares, neighbours weighted 10 : 1;
            exact for two and three sheets
"coupled - parallel" should be what lift b lacks. At 10 MHz, for the loop of bench2.py, or for every port where nothing is closed.

    python check_gnd.py [NAME ..]      -> out/check_gnd.txt; only boards whose rails have one sheet
"""
import itertools
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402
from scipy import sparse  # noqa: E402
from scipy.optimize import nnls  # noqa: E402
from scipy.sparse.linalg import splu  # noqa: E402

from bench2 import closed, one_net, ref, series  # noqa: E402
from boards2 import SIGMA  # noqa: E402
import sys as _s, os as _o; _s.path += [_o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "../..", k) for k in ("multilayer", "ref25d")]  # cases, boards, exact25d, mlplane
from cases import H  # noqa: E402
from cases2 import TODO2  # noqa: E402
from exact2 import MU, Model, slab  # noqa: E402


def fitted(height):
    """Heights per sheet from the heights of the cavities between them."""
    z = np.cumsum([0.0, *height])
    rows = [(i, j, 1.0 if j == i + 1 else 0.1) for i, j in itertools.combinations(range(len(z)), 2)]
    a = np.array([[w * (k in (i, j)) for k in range(len(z))] for i, j, w in rows])
    return nnls(a, np.array([w * (z[j] - z[i]) for i, j, w in rows]))[0]


def network(b, f, drive):
    """Inductance of the GND network alone in the three forms, pH, for ports driven with the given currents."""
    w, layers, gaps = 2 * np.pi * f, b["layers"], b["gaps"]
    own = sorted(k for net, k, *_ in b["sheets"] if net == "G")
    top = np.cumsum([0.0] + [t + g for (_, t), g in zip(layers, gaps)])
    bare = Model(dict(b, sheets=[s for s in b["sheets"] if s[0] == "G"]), H)
    ports, flow = [], []
    for sign, port in drive:
        x, y, at, pin = b["ports"][port]
        up, down = max(k for k in own if k < at), min(k for k in own if k > at)
        above, below = sum(gaps[up:at]), sum(gaps[at:down])
        for k, share in ((up, below / (above + below)), (down, above / (above + below))):
            if k != pin:
                ports.append((x, y, pin, k))
                flow.append(sign * share)
    flow = np.array(flow)
    found = [(flow @ bare.solve([f], ports=ports)[0] @ flow).imag / w]
    height = np.array([top[q] - top[p] - layers[p][1] for p, q in zip(own, own[1:])])
    inverse = np.r_[1 / height, 0] + np.r_[0, 1 / height]
    stiff, n = bare.regions[0][1], bare.nn
    zs = np.array([slab(np.array([w]), SIGMA, layers[k][1])[0][0] for k in own])
    rhs = np.zeros(n * len(own))
    for (x, y, p, q), i in zip(ports, flow):
        rhs[own.index(p) * n + bare.node(x, y)] += i
        rhs[own.index(q) * n + bare.node(x, y)] -= i
    for form in (0.5 / inverse, fitted(height)):
        a = sparse.kron(sparse.diags(1 / (zs + 1j * w * MU * form)), stiff).tocsr()
        for x, y, p, q, r in b["ties"]:
            tie = np.zeros(len(own))
            tie[[own.index(p), own.index(q)]] = 1, -1
            at = sparse.csr_matrix(([1.0], ([0], [bare.node(x, y)])), shape=(1, n))
            row = sparse.kron(sparse.csr_matrix(tie), at)
            a = a + row.T @ row * (SIGMA * np.pi * r * r / (top[q] - top[p] - layers[p][1]))
        v = splu(a.tocsc()[1:, 1:], permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True}).solve(rhs[1:].astype(complex))
        found.append((rhs[1:] @ v).imag / w)
    return 1e12 * np.array(found), 1e3 * height, 1e3 * fitted(height)


if __name__ == "__main__":
    with open("out/check_gnd.txt", "w") as out:
        for name in sys.argv[1:] or ("nearg2", "deep", "core", "seven"):
            b = TODO2[name]()
            hz, r = ref(name)
            k = abs(hz - 1e7).argmin()
            with np.load(f"out/liftb_{name}.npz") as d:
                both = r, d["z"]
            loops = [[(1, 0), (-1, 1)]] if one_net(b) else [[(1, i)] for i in range(len(b["ports"]))]
            for drive in loops:
                (coupled, parallel, fit), height, heights = network(b, hz[k], drive)
                if one_net(b):
                    what, whole = "loop", [1e12 * closed(z)[k].imag / (2 * np.pi * hz[k]) for z in both]
                else:
                    what, whole = f"port {drive[0][1] + 1}", [series(z, hz, drive[0][1], 1e7)[1] for z in both]
                line = (
                    f"{name:7s} {what} | cavities {np.round(height, 3)} mm, fitted {np.round(heights, 3)} | GND alone, pH: coupled {coupled:.1f}, parallel {parallel:.1f}, "
                    f"fitted {fit:.1f} | coupled - parallel {coupled - parallel:.1f}, exact - lift b {whole[0] - whole[1]:.1f} of {whole[0]:.1f}"
                )
                print(line, flush=True)
                print(line, file=out)
