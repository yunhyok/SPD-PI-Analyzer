"""Boards as complex as real ones: gen_board.py plus GND pours with channels on the inner signal layers, medium voids in
the GND planes, voids in the power planes and antipads of signal vias.

    python gen_real.py --out b.spd [--width 60 --height 50 --layers SGSGPGPGSGS --rails 4 --ports 32 --caps 100 --vias 2000]
                       [--signals 1500 --voids 40 --channels 60 --seed 1]
"""
import argparse, re, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
import gen_board
from gen_board import mm

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out", type=Path, required=True)
    for name, kind, value in (("width", float, 60.0), ("height", float, 50.0), ("layers", str, "SGSGPGPGSGS"), ("rails", int, 4), ("ports", int, 32),
                              ("caps", int, 100), ("vias", int, 2000), ("gnd-fraction", float, 0.6), ("stop-hz", float, 2e9), ("pad-mb", float, 0.0), ("seed", int, 1),
                              ("signals", int, 1500), ("voids", int, 40), ("channels", int, 60), ("powervoids", int, 4)):
        p.add_argument("--" + name, type=kind, default=value)
    a = p.parse_args()
    text, stats = gen_board.build(a)
    rng = np.random.default_rng(a.seed + 100)
    rows = re.findall(r"^Node\d+::(\S+) X = ([\d.]+)mm Y = ([\d.]+)mm Layer = (\S+)", text, re.M)
    through = {(net, float(x), float(y)) for net, x, y, layer in rows if layer == "Signal$L1"}
    power = np.array([(x, y) for net, x, y in through if net != "GND"]); everyone = np.array([(x, y) for _, x, y in through])
    # Signal vias: only their antipads matter. Clusters as under a BGA (pitch 0.8 mm) and single ones.
    spots = []
    while len(spots) < a.signals:
        cx, cy = rng.uniform((3, 3), (a.width - 3, a.height - 3)); n = int(rng.integers(1, 9)); m = int(rng.integers(1, 9))
        for i in range(n):
            for j in range(m):
                x, y = cx + 0.8 * i, cy + 0.8 * j
                if x < a.width - 1 and y < a.height - 1 and np.hypot(*(everyone - (x, y)).T).min() > 0.75: spots.append((x, y))
    spots = np.round(np.array(spots[: a.signals]), 3)
    number = [10**6]
    def line(kind, net, *v):
        number[0] += 1
        return f"{kind}{number[0]}::{net}- " + " ".join(mm(x) for x in v)
    def voids(count, low, high, net, x0=0.0, y0=0.0, x1=a.width, y1=a.height):
        out = []
        for _ in range(count):
            w, h = np.exp(rng.uniform(np.log(low), np.log(high), 2)); x, y = rng.uniform((x0 + 1, y0 + 1), (max(x0 + 1.1, x1 - w - 1), max(y0 + 1.1, y1 - h - 1)))
            out.append(line("Box", net, x, y, w, h))
        return out
    def channels(count):
        out = []
        for _ in range(count):
            long, thin = rng.uniform(5, 0.6 * a.width), np.exp(rng.uniform(np.log(0.3), np.log(3.0)))
            w, h = (long, thin) if rng.random() < 0.5 else (thin, long)
            x, y = rng.uniform((0, 0), (max(1, a.width - w), max(1, a.height - h)))
            out.append(line("Box", "GND", x, y, w, h))
        return out
    pattern = a.layers.upper()
    for i, kind in enumerate(pattern):
        name = f"ShL{i + 1}"; layer = f"Signal$L{i + 1}"
        if kind in "GP":
            block = re.search(rf"^\.Shape {name}\n(.*?)^\.EndShape", text, re.M | re.S); body = block.group(1)
            extra = []
            owners = re.findall(r"^Box\d+::(\S+)\+ ([\d.]+)mm ([\d.]+)mm ([\d.]+)mm ([\d.]+)mm", body, re.M)
            for net, x, y, w, h in owners:
                x, y, w, h = map(float, (x, y, w, h))
                for sx, sy in spots:
                    if x + .5 < sx < x + w - .5 and y + .5 < sy < y + h - .5: extra.append(line("Circle", net, sx, sy, gen_board.R_ANTI))
                if kind == "G": extra += voids(a.voids, 1.0, 5.0, net)
                elif a.powervoids: extra += voids(a.powervoids, 1.0, 3.0, net, x, y, x + w, y + h)
            # A void belongs behind the copper of its own net.
            parts = re.split(r"(?=^Box\d+::\S+\+)", body, flags=re.M)
            done = ""
            for part in parts:
                owner = re.match(r"Box\d+::(\S+)\+", part)
                done += part + ("".join(e + "\n" for e in extra if f"::{owner.group(1)}-" in e) if owner else "")
            text = text.replace(block.group(0), block.group(0).replace(body, done))
        elif 0 < i < len(pattern) - 1:
            number[0] += 1
            body = [f".Shape {name}", f"Box{number[0]}::GND+ 0mm 0mm {mm(a.width)} {mm(a.height)}"]
            body += channels(a.channels)
            body += [line("Circle", "GND", x, y, gen_board.R_ANTI) for x, y in [*power, *spots]]
            text = text.replace(".Package $Board\n", ".Package $Board\n" + "\n".join(body) + "\n.EndShape\n", 1)
            text = re.sub(rf"^(Signal\$L{i + 1} Thickness = \S+ Material = Cu Width = 0.2mm)$", rf"\1 Shape = {name}", text, flags=re.M)
            text = text.replace(".EndPadStackDef", f".PadDef {layer}\nRegular Circle {mm(gen_board.R_LAND)}\n.EndPadDef\n.EndPadStackDef", 1)
    a.out.write_text(text, encoding="ascii")
    print(a.out, f"{a.out.stat().st_size / 1024**2:.2f} MiB", stats, "signals", len(spots))
main()
