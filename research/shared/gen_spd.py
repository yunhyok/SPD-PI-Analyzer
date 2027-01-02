#!/usr/bin/env python
"""Synthetic text-SPD generator for the reduction experiments.

Format follows examples/demo.spd of SPD-PI-Analyzer (shapes, stack-up, nodes, vias,
.PartialCkt/.Connect capacitors, .Port).  Everything is deterministic for a given seed.

Board (mm):  Top (pads) / L2 GND / L3 split power plane (L-shaped VCORE + VIO box)
             / L4 VAUX plane / [L5 GND when adjacent_gnd] / Bottom GND.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import shapely as sh

MODELS = [  # name, C, L, R
    ("Byp100n", "100n", "0.28n", "15m"),
    ("Bulk4u7", "4.7u", "0.48n", "8m"),
    ("Byp10n", "10n", "0.22n", "30m"),
    ("Byp1n", "1n", "0.18n", "90m"),
    ("Bulk22u", "22u", "0.60n", "5m"),
    ("Byp470p", "470p", "0.16n", "120m"),
    ("Byp47n", "47n", "0.25n", "20m"),
    ("Byp2n2", "2.2n", "0.19n", "70m"),
    ("Bulk10u", "10u", "0.52n", "6m"),
    ("Byp220n", "220n", "0.30n", "12m"),
]


def generate(
    path,
    w=150.0,
    h=100.0,
    ports=(8, 4, 4),
    caps=(14, 8, 8),
    models=4,
    seed=1,
    stitch=12.5,
    holes=0,
    adjacent_gnd=False,
    er=4.1,
    loss=0.014,
    stop="3GHz",
    multi_pin=True,
    core_gap="75u",
):
    rng = np.random.default_rng(seed)
    core = sh.Polygon(
        [(2, 2), (w - 2, 2), (w - 2, 0.4 * h - 1), (0.6 * w - 1, 0.4 * h - 1), (0.6 * w - 1, h - 2), (2, h - 2)]
    )
    vio = sh.box(0.6 * w + 1, 0.4 * h + 1, w - 2, h - 2)
    aux = sh.box(5, 5, w - 5, h - 5)
    rails = {"VCORE": (core, "Signal$L3"), "VIO": (vio, "Signal$L4" if False else "Signal$L3"), "VAUX": (aux, "Signal$L4")}

    out = ["Title Synthetic multi-rail PDN for reduction experiments", ".Package $Board"]

    def poly_text(p):
        return " ".join(f"{x:.6g}mm {y:.6g}mm" for x, y in list(p.exterior.coords)[:-1])

    used = []  # occupied top-side sites (x, y)

    def place(region, margin=3.0, clear=2.6):
        inner = region.buffer(-margin)
        x0, y0, x1, y1 = inner.bounds
        for _ in range(100000):
            x, y = np.round(rng.uniform((x0, y0), (x1, y1)), 2)
            if not inner.contains(sh.Point(x, y)) or not inner.contains(sh.Point(x + 1.0, y)):
                continue
            if all(abs(x - a) > clear or abs(y - b) > clear for a, b in used):
                used.append((x, y))
                return float(x), float(y)
        raise RuntimeError("placement failed")

    # small circular antipads in the L2 GND plane and the L3 core plane (a pin field)
    hole_xy = []
    if holes:
        side = int(np.ceil(np.sqrt(holes)))
        for k in range(holes):
            hole_xy.append((20.0 + 0.8 * (k % side), 20.0 + 0.8 * (k // side)))

    out += [".Shape Gnd2", f"Box1::GND+ 0mm 0mm {w:g}mm {h:g}mm"]
    out += [f"Circle{k + 1}::GND- {x:.4f}mm {y:.4f}mm 0.25mm" for k, (x, y) in enumerate(hole_xy)]
    out += [".EndShape", ".Shape Pwr3", f"Polygon1::VCORE+ {poly_text(core)}"]
    out += [f"Circle{k + 1000}::VCORE- {x:.4f}mm {y:.4f}mm 0.25mm" for k, (x, y) in enumerate(hole_xy)]
    x0, y0, x1, y1 = vio.bounds
    out += [f"Box2::VIO+ {x0:g}mm {y0:g}mm {x1 - x0:g}mm {y1 - y0:g}mm", ".EndShape"]
    x0, y0, x1, y1 = aux.bounds
    out += [".Shape Pwr4", f"Box3::VAUX+ {x0:g}mm {y0:g}mm {x1 - x0:g}mm {y1 - y0:g}mm", ".EndShape"]
    if adjacent_gnd:
        out += [".Shape Gnd5", f"Box4::GND+ 0mm 0mm {w:g}mm {h:g}mm", ".EndShape"]
    out += [".Shape GndB", f"Box5::GND+ 0mm 0mm {w:g}mm {h:g}mm", ".EndShape"]

    out += [
        "Signal$Top Thickness = 35u Material = Cu Width = 0.2mm",
        "Medium$A Thickness = 90u Material = FR4",
        "Signal$L2 Thickness = 18u Material = Cu Width = 0.2mm Shape = Gnd2",
        f"Medium$B Thickness = {core_gap} Material = FR4",
        "Signal$L3 Thickness = 18u Material = Cu Width = 0.2mm Shape = Pwr3",
        "Medium$C Thickness = 450u Material = FR4",
        "Signal$L4 Thickness = 18u Material = Cu Width = 0.2mm Shape = Pwr4",
        "Medium$D Thickness = 90u Material = FR4",
    ]
    if adjacent_gnd:
        out += [
            "Signal$L5 Thickness = 18u Material = Cu Width = 0.2mm Shape = Gnd5",
            "Medium$E Thickness = 200u Material = FR4",
        ]
    out += [
        "Signal$Bottom Thickness = 35u Material = Cu Width = 0.2mm Shape = GndB",
        ".PadStackDef MicroVia 75u 50u Material = Cu",
        ".EndPadStackDef",
        ".PadStackDef Thru 100u 0u Material = Cu",
        ".EndPadStackDef",
    ]

    count = [0]

    def node(net, x, y, layer):
        count[0] += 1
        name = f"Node{count[0]}"
        out.append(f"{name}::{net} X = {x:.4f}mm Y = {y:.4f}mm Layer = {layer}")
        return name

    vias = [0]

    def via(net, a, b, pad="MicroVia"):
        vias[0] += 1
        out.append(f"Via{vias[0]}::{net} UpperNode = {a} LowerNode = {b} PadStack = {pad}")

    def pad_pair(net, layer, x, y):
        """Top pad + via to its plane, and a GND pad 1 mm away with a via to L2."""
        p = node(net, x, y, "Signal$Top")
        via(net, p, node(net, x, y, layer))
        g = node("GND", x + 1.0, y, "Signal$Top")
        via("GND", g, node("GND", x + 1.0, y, "Signal$L2"))
        return p, g

    port_rows, connects = [], []
    index = 0
    for (net, (region, layer)), n_ports, n_caps in zip(rails.items(), ports, caps):
        for k in range(n_ports):
            index += 1
            x, y = place(region)
            p, g = pad_pair(net, layer, x, y)
            pos, neg = [p], [g]
            if multi_pin and k == 0:
                # second pin pair 1.3 mm above, tied inside the port
                used.append((x, y + 1.3))
                p2, g2 = pad_pair(net, layer, x, y + 1.3)
                pos.append(p2)
                neg.append(g2)
            port_rows.append(
                f"P{index}_{net}::{net} PositiveTerminal "
                + " ".join(f"$Board.{t}::{net}" for t in pos)
                + "\n+ NegativeTerminal "
                + " ".join(f"$Board.{t}::GND" for t in neg)
            )
        for k in range(n_caps):
            x, y = place(region)
            p, g = pad_pair(net, layer, x, y)
            model = MODELS[k % models][0]
            connects.append(
                f".Connect C{len(connects) + 1} {model} Usage = 0b1000\n1 $Board.{p}::{net}\n2 $Board.{g}::GND\n.EndC"
            )

    # GND stitching vias between the GND planes
    low = ["Signal$L5", "Signal$Bottom"] if adjacent_gnd else ["Signal$Bottom"]
    for x in np.arange(stitch / 2, w, stitch):
        for y in np.arange(stitch / 2, h, stitch):
            a = node("GND", x, y, "Signal$L2")
            for layer in low:
                b = node("GND", x, y, layer)
                via("GND", a, b, "Thru")
                a = b
    out += [".EndPackage", ".Material", ".MetalModel Cu", "20 5.8e7", ".EndMetalModel"]
    out += [".DielectricModel FR4", f"1000 {er:g} {loss:g}", ".EndDielectricModel", ".EndMaterial"]
    for name, c, ell, r in MODELS[:models]:
        out += [f".PartialCkt {name} ExtNode = 1 2", f"C1 1 n1 {c}", f"L1 n1 n2 {ell}", f"R1 n2 2 {r}", ".EndPartialCkt"]
    out += connects
    out += [f".FrequencySweep 10kHz {stop} 60 Log", ".ReferenceImpedance2 = 1", ".Port", *port_rows, ".EndPort", ".End"]
    Path(path).write_text("\n".join(out) + "\n", encoding="ascii")
    return Path(path)


VARIANTS = {
    # name: kwargs
    "base16": dict(),  # 150 x 100 mm, 16 ports (8/4/4), 30 caps, split L3
    "base8": dict(ports=(4, 2, 2), caps=(10, 6, 6), seed=2),
    "lowloss16": dict(loss=0.002, seed=3),  # sharper plane resonances
    "holes16": dict(holes=900, seed=4),  # 30x30 antipad field in L2/L3
    "few2": dict(ports=(1, 1, 0), caps=(0, 0, 0), multi_pin=False, seed=5),  # bare planes, 2 ports
    "big16": dict(w=220.0, h=160.0, caps=(20, 12, 12), seed=6),  # GND mesh > 20000 unknowns
    "adj16": dict(adjacent_gnd=True, seed=7),  # two adjacent GND layers (GND-GND capacitance)
    "many16": dict(w=220.0, h=160.0, caps=(40, 40, 40), models=10, seed=8),  # > 96 return patterns
    # worst case for a snapshot basis: one port, large bare high-Q plane (thick core, tan d = 0.002)
    "bare1": dict(w=220.0, h=160.0, ports=(1, 0, 0), caps=(0, 0, 0), multi_pin=False, loss=0.002, core_gap="400u", seed=9),
    "bare1s": dict(ports=(1, 0, 0), caps=(0, 0, 0), multi_pin=False, loss=0.002, core_gap="400u", seed=10),
    "p40": dict(w=220.0, h=160.0, ports=(24, 8, 8), caps=(30, 12, 12), models=6, seed=11),  # many ports on one rail
    # how many ports does a large plane need before the fixed snapshot set is enough?
    "one30": dict(w=220.0, h=160.0, ports=(1, 0, 0), caps=(30, 0, 0), multi_pin=False, seed=12),  # 1 port + 30 decaps, FR4 loss
    "two0": dict(w=220.0, h=160.0, ports=(2, 0, 0), caps=(0, 0, 0), multi_pin=False, loss=0.002, core_gap="400u", seed=13),
    "three0": dict(w=220.0, h=160.0, ports=(3, 0, 0), caps=(0, 0, 0), multi_pin=False, loss=0.002, core_gap="400u", seed=14),
    "four0": dict(w=220.0, h=160.0, ports=(4, 0, 0), caps=(0, 0, 0), multi_pin=False, loss=0.002, core_gap="400u", seed=15),
    # port count of the order the docs quote for real boards (3,148 ports / 33 boards): cost profile
    "p96": dict(w=220.0, h=160.0, ports=(64, 16, 16), caps=(120, 60, 60), models=10, seed=16),
}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("names", nargs="*", default=list(VARIANTS))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for name in args.names:
        print(generate(args.out / f"{name}.spd", **VARIANTS[name]))
