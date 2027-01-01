"""E2: the shipped hole treatment and its variants on whole boards, end to end through analyze().

Reference of every board: every antipad cut out with the shipped graded rings, mesh mode "fine".
It is the SAME 2.5D model (an exact answer for the DC sheet resistance only; for L and C see E5).

usage: python e2_boards.py BOARD [GROUP]     BOARD in band, band06, bandhex, bga, bgafine
       results: out/e2_BOARD.txt (appended), out/e2_BOARD.npz
"""

import sys
import time

import numpy as np

import hb

BOARDS = {
    "band": (hb.band, dict(r=0.25, pitch=0.8)),            # phi 0.307 in the field
    "band06": (hb.band, dict(r=0.2, pitch=0.6)),           # phi 0.349
    "bandhex": (hb.band, dict(r=0.25, pitch=0.8, hexagonal=True)),   # phi 0.354
    "bga": (hb.bga, dict(r=0.25, pitch=0.8, n=15)),        # port inside the field
    "bgafine": (hb.bga, dict(r=0.1, pitch=0.45, n=21)),    # phi 0.155, small antipads
}
VARIANTS = {
    # label: (mesh mode or spec, switches)
    "reference: all cut, rings, fine": ("fine", dict(limit=10**9)),
    "all cut, rings, adaptive": ("adaptive", dict(limit=10**9)),
    "shipped, adaptive": ("adaptive", dict()),
    "shipped, uniform": ("uniform", dict()),
    "shipped, fine": ("fine", dict()),
    "none cut, area rule, adaptive": ("adaptive", dict(limit=0)),
    "none cut, area rule, uniform": ("uniform", dict(limit=0)),
    "none cut, MG, adaptive": ("adaptive", dict(limit=0, rule="mg")),
    "none cut, MG, uniform": ("uniform", dict(limit=0, rule="mg")),
    "shipped limit, MG, adaptive": ("adaptive", dict(rule="mg")),
    "none cut, MG, mass solid, adaptive": ("adaptive", dict(limit=0, rule="mg", mass="solid")),
    "holes ignored (stiffness), adaptive": ("adaptive", dict(limit=0, rule="none")),
    "none cut, MG, no crowding, adaptive": ("adaptive", dict(limit=0, rule="mg", crowd="off")),
    "none cut, MG, no crowding, uniform": ("uniform", dict(limit=0, rule="mg", crowd="off")),
    "shipped limit, MG, no crowding, adaptive": ("adaptive", dict(rule="mg", crowd="off")),
    "shipped limit, MG, no crowding, fine": ("fine", dict(rule="mg", crowd="off")),
    "none cut, area rule, no crowding, adaptive": ("adaptive", dict(limit=0, crowd="off")),
    "all cut, hexagons, adaptive": ("adaptive", dict(limit=10**9, shape="6")),
    "all cut, octagons, adaptive": ("adaptive", dict(limit=10**9, shape="8")),
    "all cut, 12-gons, adaptive": ("adaptive", dict(limit=10**9, shape="12")),
    "all cut, hexagons, uniform": ("uniform", dict(limit=10**9, shape="6")),
    "all cut, octagons, uniform": ("uniform", dict(limit=10**9, shape="8")),
    "all cut, octagons + rings, adaptive": ("adaptive", dict(limit=10**9, shape="8+rings")),
    "all cut, rings, uniform": ("uniform", dict(limit=10**9)),
}
GROUPS = {
    "ref": ["reference: all cut, rings, fine"],
    "a": ["all cut, rings, adaptive", "shipped, adaptive", "shipped, uniform", "shipped, fine",
          "none cut, area rule, adaptive", "none cut, area rule, uniform"],
    "b": ["none cut, MG, adaptive", "none cut, MG, uniform", "shipped limit, MG, adaptive",
          "none cut, MG, mass solid, adaptive", "holes ignored (stiffness), adaptive"],
    "b2": ["none cut, MG, no crowding, adaptive", "none cut, MG, no crowding, uniform", "shipped limit, MG, no crowding, adaptive",
           "shipped limit, MG, no crowding, fine", "none cut, area rule, no crowding, adaptive"],
    "lite": ["shipped, adaptive", "shipped, fine", "none cut, area rule, adaptive", "none cut, MG, no crowding, adaptive",
             "none cut, MG, no crowding, uniform", "shipped limit, MG, no crowding, adaptive", "none cut, MG, adaptive",
             "all cut, hexagons, adaptive", "all cut, hexagons, uniform", "all cut, rings, uniform"],
    "c": ["all cut, hexagons, adaptive", "all cut, octagons, adaptive", "all cut, 12-gons, adaptive",
          "all cut, hexagons, uniform", "all cut, octagons, uniform", "all cut, octagons + rings, adaptive",
          "all cut, rings, uniform"],
}
# One frequency list for every configuration, so that the start mesh and the mode count are the same.
LOW = np.array([1e3, 1e4, 1e6, 3e7, 1e8, 3e8])
SWEEP = np.geomspace(1e5, 3e9, 181)
HZ = np.unique(np.r_[LOW, SWEEP, np.linspace(1.0e9, 3.0e9, 401)])


def measure(name, label):
    make, kw = BOARDS[name]
    mode, env = VARIANTS[label]
    out = {}
    info = []
    for config, args in (("short", dict(short=True)), ("open", dict(caps=False)), ("caps", dict())):
        text, xy = make(**kw, **args)
        path = hb.write(f"e2_{name}_{config}", text)
        r = hb.run(path, HZ, mode, **env)
        out[config] = r.z[:, 0, 0]
        info.append((hb.cells(r), hb.passes(r), hb.told(r), r.cpu, hb.holes_line(r)))
    return out, info, len(xy)


def scalars(z):
    i = {f: int(np.argmin(abs(HZ - f))) for f in (1e3, 1e6, 3e7, 1e8, 3e8)}
    w = 2 * np.pi * HZ
    s = z["short"]
    band = (HZ >= 1.0e9) & (HZ <= 3.0e9)
    peak = np.flatnonzero(band)[np.argmax(abs(z["open"][band]))]
    return dict(
        r_dc=s[i[1e3]].real * 1e3,                                   # mOhm
        r_100m=s[i[1e8]].real * 1e3,
        l_30m=s[i[3e7]].imag / w[i[3e7]] * 1e12,                     # pH
        l_300m=s[i[3e8]].imag / w[i[3e8]] * 1e12,
        c_1m=-1 / (w[i[1e6]] * z["open"][i[1e6]].imag) * 1e12,       # pF
        f_peak=HZ[peak] / 1e9, z_peak=abs(z["open"][peak]),
    )


def spread(z, ref):
    e = abs(abs(z) / abs(ref) - 1) * 100
    keep = np.isin(HZ, SWEEP)
    return np.median(e[keep]), np.percentile(e[keep], 90), e[keep].max()


def main():
    name = sys.argv[1]
    group = sys.argv[2] if len(sys.argv) > 2 else "ref"
    store = hb.HERE / "out" / f"e2_{name}.npz"
    data = dict(np.load(store, allow_pickle=True)) if store.exists() else {}
    log = open(hb.HERE / "out" / f"e2_{name}.txt", "a")

    def say(line):
        print(line, flush=True)
        log.write(line + "\n")
        log.flush()

    for label in GROUPS[group]:
        start = time.time()
        z, info, count = measure(name, label)
        for config, value in z.items():
            data[f"{label}|{config}"] = value
        np.savez(store, **data)
        (cells, passes, told, cpu, line), = info[:1]
        say(f"[{name}] {label}: {count} antipads | short board: power + GND triangles {cells}, passes {passes}{' (limit warning)' if told else ''}, "
            f"cpu {cpu:.1f} s | {line} | wall for three boards {time.time() - start:.0f} s")
    ref = "reference: all cut, rings, fine"
    if f"{ref}|short" not in data:
        return
    base = scalars({c: data[f"{ref}|{c}"] for c in ("short", "open", "caps")})
    say(f"[{name}] reference: R(1 kHz) {base['r_dc']:.4f} mOhm, Re Z(100 MHz) {base['r_100m']:.3f} mOhm, L(30 MHz) {base['l_30m']:.2f} pH, "
        f"L(300 MHz) {base['l_300m']:.2f} pH, C(1 MHz) {base['c_1m']:.2f} pF, first open peak {base['f_peak']:.4f} GHz {base['z_peak']:.2f} Ohm")
    say(f"[{name}] differences from the reference (same 2.5D model): R_dc, ReZ(100 MHz), L(30 MHz), L(300 MHz), C, peak f, peak |Z| in %; "
        f"then |Z11| median / P90 / max over 100 kHz..3 GHz (181 points) for short, open, caps")
    labels = sorted({k.split("|")[0] for k in data})
    for label in labels:
        if any(f"{label}|{c}" not in data for c in ("short", "open", "caps")):
            continue
        z = {c: data[f"{label}|{c}"] for c in ("short", "open", "caps")}
        s = scalars(z)
        d = [100 * (s[k] / base[k] - 1) for k in ("r_dc", "r_100m", "l_30m", "l_300m", "c_1m", "f_peak", "z_peak")]
        e = [spread(z[c], data[f"{ref}|{c}"]) for c in ("short", "open", "caps")]
        say(f"  {label:38s} " + " ".join(f"{x:+7.2f}" for x in d) + " | " + " | ".join(f"{a:5.2f} {b:6.2f} {c:7.1f}" for a, b, c in e))


if __name__ == "__main__":
    main()
