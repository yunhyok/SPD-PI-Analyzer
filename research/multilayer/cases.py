"""Boards of the decisive computations, on the lattice of the reference (pitch = land / 0.19852)."""
from __future__ import annotations

import numpy as np

from exact25d import REQ

LAND = 40e-6
H = LAND / REQ  # 201.51 um: a lattice node is then a land of 40 um, the default of the package
NX, NY = 200, 150
W, HH = NX * H, NY * H
T = 18e-6
P1, P2 = (40 * H, 45 * H), (144 * H, 104 * H)
FULL = (0, 0, W, HH)
# GND vias between two GND sheets, radius = LAND so that one lattice serves ports and vias.
STITCH12 = [(i * H, j * H) for i in (25, 75, 125, 175) for j in (25, 75, 125)]
STITCH4 = [(i * H, j * H) for i in (50, 150) for j in (40, 110)]
NEAR = [(45 * H, 45 * H), (149 * H, 104 * H)]  # one GND via 1 mm (5 pitches) from each port


def two(gap=0.1e-3, ports=(P1, P2), **kw):
    """(i) one power sheet over one GND sheet."""
    return dict(
        layers=[("P", T), ("G", T)],
        gaps=[gap],
        sheets=[("P", 0, [FULL], []), ("G", 1, [FULL], [])],
        ports=[(x, y, 0, 1) for x, y in ports],
        **kw,
    )


def sandwich(d1=0.1e-3, d2=0.1e-3, ties=(), ports=(P1, P2), **kw):
    """(ii) a power sheet between two GND sheets; ports from P to the lower GND sheet."""
    return dict(
        layers=[("G1", T), ("P", T), ("G2", T)],
        gaps=[d1, d2],
        sheets=[("G", 0, [FULL], []), ("P", 1, [FULL], []), ("G", 2, [FULL], [])],
        ports=[(x, y, 1, 2) for x, y in ports],
        ties=[(x, y, 0, 2, LAND) for x, y in ties],
        via_radius=LAND,
        **kw,
    )


def partial(cover=100, gap=0.1e-3, ports=(P1, (70 * H, 104 * H)), **kw):
    """(iii) the GND sheet covers only the cells with x < cover * H."""
    return dict(
        layers=[("P", T), ("G", T)],
        gaps=[gap],
        sheets=[("P", 0, [FULL], []), ("G", 1, [(0, 0, cover * H, HH)], [])],
        ports=[(x, y, 0, 1) for x, y in ports],
        **kw,
    )


def partial3(cover=100, d1=0.1e-3, d2=0.1e-3, ports=(P1, (70 * H, 104 * H)), ties=(), **kw):
    """(iii b) a small GND sheet under part of the power sheet and a full GND sheet below both."""
    return dict(
        layers=[("P", T), ("G1", T), ("G2", T)],
        gaps=[d1, d2],
        sheets=[("P", 0, [FULL], []), ("G", 1, [(0, 0, cover * H, HH)], []), ("G", 2, [FULL], [])],
        ports=[(x, y, 0, 1) for x, y in ports],
        ties=[(x, y, 1, 2, LAND) for x, y in ties],
        via_radius=LAND,
        **kw,
    )


def gnd_pair(gap=0.1e-3, ties=(), ports=(P1, P2), **kw):
    """(v) two GND sheets facing each other under a power sheet; ports from P to the upper GND sheet."""
    return dict(
        layers=[("P", T), ("G1", T), ("G2", T)],
        gaps=[gap, gap],
        sheets=[("P", 0, [FULL], []), ("G", 1, [FULL], []), ("G", 2, [FULL], [])],
        ports=[(x, y, 0, 1) for x, y in ports],
        ties=[(x, y, 1, 2, LAND) for x, y in ties],
        via_radius=LAND,
        **kw,
    )


def two_power(ties=(), **kw):
    """(iv) two power sheets of different nets facing each other between two GND sheets."""
    return dict(
        layers=[("G1", T), ("P", T), ("Q", T), ("G2", T)],
        gaps=[0.1e-3, 0.1e-3, 0.1e-3],
        sheets=[("G", 0, [FULL], []), ("P", 1, [FULL], []), ("Q", 2, [FULL], []), ("G", 3, [FULL], [])],
        ports=[(P1[0], P1[1], 1, 0), (P2[0], P2[1], 2, 3)],
        ties=[(x, y, 0, 3, LAND) for x, y in ties],
        via_radius=LAND,
        **kw,
    )


def stats(z, ref, hz=None, band=None):
    """Relative difference of |Zii| and scaled difference of the whole matrix, in percent."""
    keep = slice(None) if band is None else (hz >= band[0]) & (hz <= band[1])
    z, ref = z[keep], ref[keep]
    d = np.einsum("fii->fi", z), np.einsum("fii->fi", ref)
    self = 100 * abs(abs(d[0]) / abs(d[1]) - 1)
    scale = np.sqrt(abs(d[1])[:, :, None] * abs(d[1])[:, None, :])
    full = 100 * abs(z - ref) / scale
    off = full[:, ~np.eye(z.shape[1], dtype=bool)]
    return (
        f"|Zii| median {np.median(self):6.2f} P90 {np.percentile(self, 90):6.2f} max {self.max():7.1f} %"
        + (f" | Zij scaled median {np.median(off):6.2f} P90 {np.percentile(off, 90):6.2f} max {off.max():7.1f} %" if off.size else "")
    )


ISLAND = [(20 * H, 30 * H), (20 * H, 120 * H), (80 * H, 30 * H), (80 * H, 120 * H), (45 * H, 45 * H), (75 * H, 104 * H)]
TODO = {
    "i": lambda: two(),
    "ii0": lambda: sandwich(),
    "ii4": lambda: sandwich(ties=STITCH4),
    "ii12": lambda: sandwich(ties=STITCH12),
    "iinear": lambda: sandwich(ties=NEAR + STITCH12),
    "iia": lambda: sandwich(d1=0.05e-3, d2=0.2e-3, ties=STITCH12),  # asymmetric sandwich (added for t11)
    "iib": lambda: sandwich(d1=0.2e-3, d2=0.05e-3, ties=STITCH12),  # the same with the port in the thin cavity
    "iii": lambda: partial(),
    "iiih": lambda: two(gap=0.2e-3, ports=(P1, (70 * H, 104 * H))),  # what homogenising (iii) over the whole sheet amounts to
    "iiib": lambda: partial3(ties=ISLAND),
    # (iii) with the uncovered half of the power sheet removed: what per-region coefficients would make of (iii)
    "iiic": lambda: dict(partial(), sheets=[("P", 0, [(0, 0, 100 * H, HH)], []), ("G", 1, [(0, 0, 100 * H, HH)], [])]),
    "v": lambda: gnd_pair(),
    "v12": lambda: gnd_pair(ties=STITCH12),
    "iv": lambda: two_power(ties=STITCH12),
    "vt": lambda: dict(gnd_pair(ties=STITCH12), ports=[(x, y, 0, 2) for x, y in (P1, P2)]),  # (v) driven across the GND-GND cavity
    "vi": lambda: dict(  # the same power net on two adjacent layers, stitched, over one GND sheet
        layers=[("PA", T), ("PB", T), ("G", T)],
        gaps=[0.1e-3, 0.1e-3],
        sheets=[("P", 0, [FULL], []), ("P", 1, [FULL], []), ("G", 2, [FULL], [])],
        ports=[(x, y, 1, 2) for x, y in (P1, P2)],
        ties=[(x, y, 0, 1, LAND) for x, y in STITCH12],
        via_radius=LAND,
    ),
}
