#!/usr/bin/env python3
"""Parametric synthetic multi-layer PDN .spd generator for load-testing SPD PI Analyzer.

All vias are plated through-hole barrels from the top to the bottom copper layer that tap
every plane of their own net (PadDef per plane layer) and get a circular antipad in every
plane of another net they cross. Rails are vertical strips on each power layer.

    python gen_board.py --out board.spd            # defaults: 100x80 mm, SGPPGS, 4 rails
    python gen_board.py --out b.spd --check        # also run pi_analyzer.api.analyze on it

Knobs that drive the triangle count: --stop-hz (plane mesh pitch = min(2 mm, lambda/36)),
--width/--height, --layers (more G/P planes), --rails, --ports (resolved-hole budget per
sheet is 8 x ports, max 400) and --vias (contact vertices).
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

R_VIA, R_PLATE, R_LAND, R_ANTI = 0.125, 0.100, 0.20, 0.30  # mm
EDGE = 1.5  # mm keep-out of vias from the board edge
SPACING = 0.9  # mm minimum centre distance between any two vias
PAIR = 1.0  # mm power via to its ground via at a port or capacitor
MODELS = (
    ("C100n", "100n", "0.28n", "15m"),
    ("C1u", "1u", "0.35n", "8m"),
    ("C10u", "10u", "0.48n", "5m"),
)


def mm(v):
    return f"{v:.4f}".rstrip("0").rstrip(".") + "mm"


def stackup(pattern):
    """Copper thickness per layer and dielectric thickness below each layer, in micrometres."""
    copper = [35 if i in (0, len(pattern) - 1) else 18 for i in range(len(pattern))]
    gaps = []
    for a, b in zip(pattern, pattern[1:]):
        gaps.append(400 if a == b else 100)
    return copper, gaps


def rail_boxes(width, height, rails, power_layers, stagger):
    """polys[layer] = [(net, x0, y0, x1, y1)], one or two boxes per rail and power layer."""
    margin, gap = 1.0, 0.5
    period = (width - 2 * margin + gap) / rails
    polys = {}
    for k, layer in enumerate(power_layers):
        shift = stagger * period if k % 2 else 0.0
        boxes = []
        for i in range(rails):
            x0 = margin + i * period + shift
            x1 = x0 + period - gap
            limit = width - margin
            if x1 <= limit:
                boxes.append((f"VDD{i + 1}", x0, margin, x1, height - margin))
                continue
            if limit - x0 > 2.0:
                boxes.append((f"VDD{i + 1}", x0, margin, limit, height - margin))
            wrapped = x1 - limit - gap
            if wrapped > 2.0:
                boxes.append((f"VDD{i + 1}", margin, margin, margin + wrapped, height - margin))
        polys[layer] = boxes
    return polys, period, gap, margin


def classify(xy, net, polys, plane_layers):
    """Return (valid, holes). A via must be clearly inside or clearly outside every polygon."""
    valid = np.ones(len(xy), bool)
    holes = []  # (layer, polygon index, via index array)
    x, y = xy.T
    for layer in plane_layers:
        for q, (owner, x0, y0, x1, y1) in enumerate(polys[layer]):
            inside = np.minimum.reduce([x - x0, x1 - x, y - y0, y1 - y])  # >0 inside the box
            same = np.array([n == owner for n in net])
            need = np.where(same, R_LAND + 0.15, R_ANTI + 0.2)
            valid &= abs(inside) >= need
            holes.append((layer, q, np.flatnonzero(~same & (inside >= need))))
    return valid, holes


def build(a):
    rng = np.random.default_rng(a.seed)
    pattern = a.layers.upper()
    if (
        len(pattern) < 3
        or set(pattern) - set("SGP")
        or pattern[0] != "S"
        or pattern[-1] != "S"
        or "G" not in pattern
        or "P" not in pattern
    ):
        raise SystemExit("--layers needs S at both ends and at least one G and one P, e.g. SGPPGS")
    names = [f"Signal$L{i + 1}" for i in range(len(pattern))]
    ground_layers = [n for n, t in zip(names, pattern) if t == "G"]
    power_layers = [n for n, t in zip(names, pattern) if t == "P"]
    plane_layers = ground_layers + power_layers
    polys, period, gap, margin = rail_boxes(a.width, a.height, a.rails, power_layers, 0.0)
    for layer in ground_layers:
        polys[layer] = [("GND", 0.0, 0.0, a.width, a.height)]
    rails = [f"VDD{i + 1}" for i in range(a.rails)]

    # Component sites: a power via with its ground via PAIR to the right, inside the part of the
    # strip that the rail owns on every power layer.
    shift = 0.0  # rails are aligned on all power layers: shifted strips made a plane pair the analyzer rejected
    net, xy, role = [], [], []
    ports, caps = [], []  # (rail, power via index, ground via index)
    for i, rail in enumerate(rails):
        n_ports = a.ports // a.rails + (i < a.ports % a.rails)
        n_caps = a.caps // a.rails + (i < a.caps % a.rails)
        x0 = margin + i * period + shift + 1.5
        x1 = min(margin + i * period + period - gap, a.width - margin) - 1.5 - PAIR
        gx = np.arange(x0, x1, 3.0)
        gy = np.arange(margin + 1.5, a.height - margin - 1.5, 2.5)
        sites = np.array([(x, y) for x in gx for y in gy])
        if len(sites) < n_ports + n_caps or not n_ports:
            raise SystemExit(f"{rail}: {len(sites)} sites for {n_ports} ports + {n_caps} capacitors")
        sites = sites[rng.permutation(len(sites))[: n_ports + n_caps]]
        for j, (x, y) in enumerate(sites):
            net += [rail, "GND"]
            xy += [(x, y), (x + PAIR, y)]
            role += ["site", "site"]
            (ports if j < n_ports else caps).append((rail, len(net) - 2, len(net) - 1))
    site_xy = np.array(xy)

    # Fill vias: GND stitching and rail plane stitching on one lattice.
    want = max(0, a.vias - len(net))
    if want:
        area = (a.width - 2 * EDGE) * (a.height - 2 * EDGE)
        pitch = math.sqrt(area / want)
        for _ in range(12):
            if pitch < SPACING:
                raise SystemExit("board too small for this many vias (lattice pitch < 0.9 mm)")
            gx = np.arange(EDGE, a.width - EDGE + 1e-9, pitch)
            gy = np.arange(EDGE, a.height - EDGE + 1e-9, pitch)
            cand = np.array([(x, y) for x in gx for y in gy])
            cand = cand[cKDTree(site_xy).query(cand)[0] >= SPACING]
            first = polys[power_layers[0]]
            owner = np.full(len(cand), "GND", dtype=object)
            for name, bx0, by0, bx1, by1 in first:
                inside = (cand[:, 0] > bx0) & (cand[:, 0] < bx1) & (cand[:, 1] > by0) & (cand[:, 1] < by1)
                owner[inside] = name
            owner[rng.random(len(cand)) < a.gnd_fraction] = "GND"
            ok, _ = classify(cand, owner, polys, plane_layers)
            cand, owner = cand[ok], owner[ok]
            if len(cand) >= want:
                pick = np.sort(rng.permutation(len(cand))[:want])
                cand, owner = cand[pick], owner[pick]
                break
            pitch *= math.sqrt(max(len(cand), 1) / want) * 0.99
        else:
            raise SystemExit("could not place the requested number of vias")
        net += list(owner)
        xy += [tuple(p) for p in cand]
        role += ["fill"] * len(cand)
    xy = np.array(xy)
    ok, holes = classify(xy, net, polys, plane_layers)
    assert ok.all(), "component site violates a plane clearance"
    assert cKDTree(xy).query(xy, k=2)[0][:, 1].min() >= SPACING - 1e-9

    out = [f"Title Synthetic PDN {a.width:g}x{a.height:g} mm {pattern} rails={a.rails} seed={a.seed}"]
    out.append(".Package $Board")
    shape_id = 0
    antipads = 0
    for layer in plane_layers:
        out.append(f".Shape Sh{layer[7:]}")
        for q, (owner, x0, y0, x1, y1) in enumerate(polys[layer]):
            shape_id += 1
            out.append(f"Box{shape_id}::{owner}+ {mm(x0)} {mm(y0)} {mm(x1 - x0)} {mm(y1 - y0)}")
            for hl, hq, idx in holes:
                if hl == layer and hq == q:
                    for v in idx:
                        shape_id += 1
                        antipads += 1
                        out.append(f"Circle{shape_id}::{owner}- {mm(xy[v, 0])} {mm(xy[v, 1])} {mm(R_ANTI)}")
        out.append(".EndShape")
    copper, gaps = stackup(pattern)
    for i, layer in enumerate(names):
        shape = f" Shape = Sh{layer[7:]}" if layer in plane_layers else ""
        out.append(f"{layer} Thickness = {copper[i]}u Material = Cu Width = 0.2mm{shape}")
        if i < len(gaps):
            out.append(f"Medium$D{i + 1} Thickness = {gaps[i]}u Material = FR4")
    out.append(f".PadStackDef TH {mm(R_VIA)} {mm(R_PLATE)} Material = Cu")
    for layer in plane_layers:
        out += [f".PadDef {layer}", f"Regular Circle {mm(R_LAND)}", ".EndPadDef"]
    out.append(".EndPadStackDef")
    top, bottom = names[0], names[-1]
    for v, (name, (x, y)) in enumerate(zip(net, xy)):
        out.append(f"Node{2 * v + 1}::{name} X = {mm(x)} Y = {mm(y)} Layer = {top}")
        out.append(f"Node{2 * v + 2}::{name} X = {mm(x)} Y = {mm(y)} Layer = {bottom}")
        out.append(f"Via{v + 1}::{name} UpperNode = Node{2 * v + 1} LowerNode = Node{2 * v + 2} PadStack = TH")
    # Capacitor pads sit 0.6 mm from their vias on alternating outer layers, joined by a trace.
    node = 2 * len(net)
    trace = 0
    connects = []
    for c, (rail, p, g) in enumerate(caps):
        side = c % 2  # 0 top, 1 bottom
        pins = []
        for v, name in ((p, rail), (g, "GND")):
            node += 1
            trace += 1
            x, y = xy[v]
            out.append(f"Node{node}::{name} X = {mm(x)} Y = {mm(y + 0.6)} Layer = {bottom if side else top}")
            out.append(
                f"Trace{trace}::{name} StartingNode = Node{node} EndingNode = Node{2 * v + 1 + side} Width = 0.3mm"
            )
            pins.append(f"$Board.Node{node}::{name}")
        model = MODELS[c % len(MODELS)][0]
        connects += [f".Connect C{c + 1} {model} Usage = 0b1000", f"1 {pins[0]}", f"2 {pins[1]}", ".EndC"]
    out.append(".EndPackage")
    out += [".Material", ".MetalModel Cu", "20 5.8e7", ".EndMetalModel"]
    out += [".DielectricModel FR4", "1000 4.1 0.014", ".EndDielectricModel", ".EndMaterial"]
    for name, c, ell, r in MODELS:
        out += [f".PartialCkt {name} ExtNode = 1 2", f"C1 1 n1 {c}", f"L1 n1 n2 {ell}", f"R1 n2 2 {r}", ".EndPartialCkt"]
    out += connects
    out.append(f".FrequencySweep 10kHz {a.stop_hz:.6g}Hz 50 Log")
    out.append(".ReferenceImpedance2 = 1")
    out.append(".Port")
    for k, (rail, p, g) in enumerate(ports):
        out.append(f"P{k + 1}_{rail}::{rail} PositiveTerminal $Board.Node{2 * p + 1}::{rail}")
        out.append(f"+ NegativeTerminal $Board.Node{2 * g + 1}::GND")
    out.append(".EndPort")
    if a.pad_mb > 0:
        # Comment rows only: lets the same geometry cross the 8 MB process-pool gate in api.py.
        line = "* " + "padding " * 15
        out += [line] * int(a.pad_mb * 1024**2 / (len(line) + 1))
    out.append(".End")
    stats = dict(vias=len(net), ports=len(ports), caps=len(caps), antipads=antipads, traces=trace)
    return "\n".join(out) + "\n", stats


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--width", type=float, default=100.0, help="board width in mm")
    p.add_argument("--height", type=float, default=80.0, help="board height in mm")
    p.add_argument("--layers", default="SGPPGS", help="S signal, G ground plane, P power plane")
    p.add_argument("--rails", type=int, default=4)
    p.add_argument("--ports", type=int, default=32)
    p.add_argument("--caps", type=int, default=120)
    p.add_argument("--vias", type=int, default=3000, help="total through vias")
    p.add_argument("--gnd-fraction", type=float, default=0.6, help="share of fill vias on GND")
    p.add_argument("--stop-hz", type=float, default=2e9, help="sweep stop written to the file")
    p.add_argument("--pad-mb", type=float, default=0.0, help="append this many MiB of comment rows")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--check", action="store_true", help="run pi_analyzer.api.analyze on the result")
    a = p.parse_args(argv)
    text, stats = build(a)
    a.out.write_text(text, encoding="ascii")
    print(f"{a.out} {a.out.stat().st_size / 1024**2:.2f} MiB", stats)
    if a.check:
        import time

        from pi_analyzer import api

        info = api.inspect_spd(a.out)
        hz = np.geomspace(info.start_hz, info.stop_hz, 21)
        t = time.perf_counter()
        result = api.analyze(a.out, hz, backend="cpu", workers=1)
        assert np.isfinite(result.z).all() and result.z.shape == (21, stats["ports"], stats["ports"])
        print(f"analyze ok in {time.perf_counter() - t:.1f} s")
        for line in (*result.details, *result.warnings):
            print("  ", line)


if __name__ == "__main__":
    sys.exit(main())
