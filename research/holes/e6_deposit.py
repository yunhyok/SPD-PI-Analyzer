"""E6: does the homogenised model change when the mesh is refined? Shipped deposit (32 nearest faces)
against a copper fraction that is a function of position only (variant switch HOLES_DEPOSIT=kde<k>).

Rule for the conductance: Maxwell Garnett without the crowding factor, so that the explicit reference of E2
(every antipad cut, graded rings, mode "fine"; the same 2.5D model) is the exact answer of what is tested here.
usage: python e6_deposit.py BOARD [GROUP]       results appended to out/e6_BOARD.txt, out/e6_BOARD.npz
"""

import sys
import time

import numpy as np

import e2_boards as e2
import hb

REF = "reference: all cut, rings, fine"
MG = dict(rule="mg", crowd="off")
VARIANTS = {}
for mode in ("uniform", "adaptive", "fine"):
    VARIANTS[f"none cut, MG, deposit 32, {mode}"] = (mode, dict(limit=0, **MG))
    VARIANTS[f"none cut, MG, kernel 1.5, {mode}"] = (mode, dict(limit=0, deposit="kde1.5", **MG))
    VARIANTS[f"shipped limit, MG, deposit 32, {mode}"] = (mode, dict(**MG))
    VARIANTS[f"shipped limit, MG, kernel 1.5, {mode}"] = (mode, dict(deposit="kde1.5", **MG))
    VARIANTS[f"none cut, area rule as shipped, deposit 32, {mode}"] = (mode, dict(limit=0))
    VARIANTS[f"none cut, area rule as shipped, kernel 1.5, {mode}"] = (mode, dict(limit=0, deposit="kde1.5"))
for k in ("1.0", "2.5"):
    VARIANTS[f"none cut, MG, kernel {k}, adaptive"] = ("adaptive", dict(limit=0, deposit=f"kde{k}", **MG))
VARIANTS["none cut, MG, deposit 32, 8 passes"] = ((1e-12, 8), dict(limit=0, **MG))
VARIANTS["none cut, MG, kernel 1.5, 8 passes"] = ((1e-12, 8), dict(limit=0, deposit="kde1.5", **MG))
for core in ("1.0", "0.5", "0.0"):
    for mode in ("adaptive", "fine"):
        VARIANTS[f"none cut, MG, kernel 1.5, core {core}, {mode}"] = (mode, dict(limit=0, deposit="kde1.5", core=core, **MG))
VARIANTS["none cut, MG, deposit 32, core 1.0, adaptive"] = ("adaptive", dict(limit=0, core="1.0", **MG))
VARIANTS["none cut, MG, deposit 32, core 1.0, fine"] = ("fine", dict(limit=0, core="1.0", **MG))
GROUPS = {
    "e": [k for k in VARIANTS if "core" in k],
    "a": [k for k in VARIANTS if k.startswith("none cut, MG") and "passes" not in k],
    "b": [k for k in VARIANTS if k.startswith("shipped limit")],
    "c": [k for k in VARIANTS if "area rule" in k],
    "d": [k for k in VARIANTS if "passes" in k],
}


def measure(name, label):
    make, kw = e2.BOARDS[name]
    mode, env = VARIANTS[label]
    out, info = {}, []
    for config, args in (("short", dict(short=True)), ("open", dict(caps=False)), ("caps", dict())):
        text, xy = make(**kw, **args)
        path = hb.write(f"e2_{name}_{config}", text)
        r = hb.run(path, e2.HZ, mode if isinstance(mode, str) else "adaptive", spec=None if isinstance(mode, str) else mode, **env)
        out[config] = r.z[:, 0, 0]
        info.append((hb.cells(r), hb.passes(r), hb.told(r), r.cpu))
    return out, info


def main():
    name, group = sys.argv[1], sys.argv[2]
    store = hb.HERE / "out" / f"e6_{name}.npz"
    data = dict(np.load(store, allow_pickle=True)) if store.exists() else {}
    base = np.load(hb.HERE / "out" / f"e2_{name}.npz", allow_pickle=True)
    for c in ("short", "open", "caps"):
        data[f"{REF}|{c}"] = base[f"{REF}|{c}"]
    log = open(hb.HERE / "out" / f"e6_{name}.txt", "a")

    def say(line):
        print(line, flush=True)
        log.write(line + "\n")
        log.flush()

    ref = e2.scalars({c: data[f"{REF}|{c}"] for c in ("short", "open", "caps")})
    say(f"[{name}] group {group}: differences from the explicit reference of E2 (same 2.5D model) in %: R_dc, ReZ(100 MHz), L(30 MHz), L(300 MHz), "
        f"peak f, peak |Z|; then |Z11| median / P90 / max over 100 kHz..3 GHz for short, open, caps; power triangles, passes")
    for label in GROUPS[group]:
        start = time.time()
        z, info = measure(name, label)
        for config, value in z.items():
            data[f"{label}|{config}"] = value
        np.savez(store, **data)
        s = e2.scalars(z)
        d = [100 * (s[k] / ref[k] - 1) for k in ("r_dc", "r_100m", "l_30m", "l_300m", "f_peak", "z_peak")]
        e = [e2.spread(z[c], data[f"{REF}|{c}"]) for c in ("short", "open", "caps")]
        cells, passes, told, cpu = info[0]
        say(f"  {label:52s} " + " ".join(f"{x:+7.2f}" for x in d) + " | " + " | ".join(f"{a:5.2f} {b:6.2f} {c:7.1f}" for a, b, c in e)
            + f" | {cells[0]:6d} {passes}{'!' if told else ''} {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
