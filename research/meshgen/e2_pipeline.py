"""E2: port impedances of the FULL pipeline (private copy) with mesh.triangulate replaced.

usage: e2_pipeline.py BOARD [generator-name-prefix ...]
Writes out/e2_BOARD.pkl (merged with what is there) and prints one line per run.

Variants of every board:
  S  one port, a 1 uOhm short at the far side of the feature: Z11 = R + jwL of the loop through both planes.
     R at 1 kHz, L at 1 MHz (resistive current distribution) and at 100 MHz (inductive distribution).
  O  two or three ports, no capacitor: |Z| over 100 kHz .. 3 GHz (181 points) and the resonance peaks.
Passes = 0: the start mesh with the v0.4.0 contact rule, i.e. the mesh the adaptive loop starts from.
"""

import os
import pickle
import sys
import time

import numpy as np

import boards
import lib
import vb

SHORT = ("C1 1 n1 100n\nL1 n1 n2 0.3n\nR1 n2 2 10m", "R1 1 2 1u")
HZ_S = np.array([1e3, 1e6, 1e8, 3e9])
HZ_BAND = np.geomspace(1e5, 3e9, 181)
HZ_PEAK = np.linspace(2e8, 3e9, 1401)
HZ_O = np.union1d(HZ_BAND, HZ_PEAK)

# Port and short location of the S variant (mm).
LOOPS = {
    "plate": (boards.RECT, (7, 6), (22, 14)),
    "L": (boards.LSHAPE, (24, 5), (6, 15)),
    "slot": (boards.SLOT, (13, 5), (17, 5)),
    "neck": (boards.NECK, (6, 10), (24, 10)),
    "web14": (boards.web(0.14), (6, 10), (24, 10)),
    "web30": (boards.web(0.30), (6, 10), (24, 10)),
    "holes": (boards.antipads(), (7.4, 7.4), (10.6, 9.8)),
    "sq": (boards.squares(), (6, 10), (24, 10)),
}


def shorted(name):
    if name == "field":
        xy = [(round(5 + 0.3 * i, 3), round(8 + 0.3 * j, 3)) for i in range(8) for j in range(8)]
        port = (5.9, 8.9)
        left = [p for p in xy if p != port]
        power = "Box1::V+ 1mm 1mm 13mm 18mm\nBox2::V+ 17mm 1mm 12mm 18mm\nBox3::V+ 13.9mm 9.8mm 3.2mm 0.4mm"
        text = vb.board(power, 30, 20, [(5.9, 8.9, 8.0, 8.95)], [(24, 10)], dangling=left)
    else:
        power, a, b = LOOPS[name]
        text = vb.board(power, 30, 20, [a], [b], land=80 if name == "holes" else 100)
    assert SHORT[0] in text
    return text.replace(*SHORT)


SCALES_A = [1.0, 0.96, 0.92, 0.88, 0.84, 0.80]
SCALES_B = [0.5, 0.48, 0.46, 0.44, 0.42, 0.40]
SCALES_C = [0.25, 0.24, 0.23]

GENERATORS = {
    "a_current": (lambda s, log: lib.make(scale=s, log=log), 1.0),
    "b_hex": (lambda s, log: lib.make("hex", scale=s, log=log), 1.0),
    "c_odt5": (lambda s, log: lib.make("square", "odt", 5, scale=s, log=log), 1.0),
    "c_lloyd5": (lambda s, log: lib.make("square", "lloyd", 5, scale=s, log=log), 1.0),
    "c_hex_odt5": (lambda s, log: lib.make("hex", "odt", 5, scale=s, log=log), 1.0),
    "d_tri_q30": (lambda s, log: lib.make_triangle(30, scale=s, log=log), 1.2),
    "d_tri_q20": (lambda s, log: lib.make_triangle(20, scale=s, log=log), 1.2),
    "d_tri_q30_free": (lambda s, log: lib.make_triangle(30, scale=s, segment_h=False, log=log), 1.25),
    "e_gmsh6": (lambda s, log: lib.make_gmsh(6, scale=s, log=log), 1.0),
    "e_gmsh5": (lambda s, log: lib.make_gmsh(5, scale=s, log=log), 1.03),
}
REFERENCES = {
    "ref_tri": (lambda log: lib.make_triangle(30, scale=0.11, log=log)),
    "ref_tri_b": (lambda log: lib.make_triangle(30, scale=0.16, log=log)),
    "ref_current": (lambda log: lib.make(scale=0.08, log=log)),
    "ref_current_b": (lambda log: lib.make(scale=0.12, log=log)),
}


def sheets(log):
    """Vertices, faces and seconds of the power and the GND sheet (GND is the 30 x 20 mm box)."""
    out = {"power": [0, 0, 0.0], "gnd": [0, 0, 0.0]}
    for call in log:
        key = "gnd" if abs(call["polygon"].area - 600e-6) < 1e-9 else "power"
        out[key][0] += len(call["points"])
        out[key][1] += len(call["faces"])
        out[key][2] += call["seconds"]
    return out


def run(name, variant, gen):
    log = []
    text = shorted(name) if variant == "S" else boards.NOCAP[name]
    hz = HZ_S if variant == "S" else HZ_O
    began = time.perf_counter()
    result, seconds = lib.analyze(text, hz, gen(log), passes=0, name=f"e2_{name}_{variant}")
    s = sheets(log)
    z = result.z
    row = {"Vp": s["power"][0], "Fp": s["power"][1], "Vg": s["gnd"][0], "Fg": s["gnd"][1],
           "mesh_s": s["power"][2] + s["gnd"][2], "total_s": seconds,
           "warnings": [w for w in result.warnings if "메시" in w or "복원" in w]}
    if variant == "S":
        v = z[:, 0, 0]
        row.update(R=v[0].real, L1=v[1].imag / (2 * np.pi * hz[1]), L100=v[2].imag / (2 * np.pi * hz[2]))
    else:
        row.update(z=np.einsum("kii->ki", z).copy(), z12=z[:, 0, 1].copy())
    return row


def save(path, data):
    tmp = path.with_suffix('.tmp')
    tmp.write_bytes(pickle.dumps(data))
    os.replace(tmp, path)


def main():
    name = sys.argv[1]
    wanted = sys.argv[2:]
    path = lib.R / "out" / f"e2_{name}.pkl"
    data = pickle.loads(path.read_bytes()) if path.exists() else {}
    jobs = []
    for key, factory in REFERENCES.items():
        jobs.append((key, 0.0, factory))
    for key, (factory, ratio) in GENERATORS.items():
        for s in SCALES_A + SCALES_B + SCALES_C:
            jobs.append((key, s, lambda log, f=factory, s=s, r=ratio: f(s * r, log)))
    for key, s, gen in jobs:
        if wanted and not any(key.startswith(w) for w in wanted):
            continue
        for variant in ("S", "O"):
            tag = (variant, key, s)
            if tag in data:
                continue
            try:
                row = run(name, variant, gen)
            except Exception as exc:  # noqa: BLE001
                row = {"error": f"{type(exc).__name__}: {exc}"}
                print(f"{name} {variant} {key:14s} {s:5.2f} FAILED {row['error']}", flush=True)
                data[tag] = row
                continue
            data[tag] = row
            extra = (f"R {row['R'] * 1e3:.5f} mOhm L1M {row['L1'] * 1e12:.3f} pH L100M {row['L100'] * 1e12:.3f} pH" if variant == "S"
                     else f"|Z11| 1GHz {abs(row['z'][np.argmin(abs(HZ_O - 1e9)), 0]):.4f}")
            print(f"{name} {variant} {key:14s} {s:5.2f} Vp {row['Vp']:6d} Vg {row['Vg']:6d} mesh {row['mesh_s'] * 1e3:8.1f} ms total {row['total_s']:6.2f} s  {extra}", flush=True)
        save(path, data)
    save(path, data)


if __name__ == "__main__":
    main()
