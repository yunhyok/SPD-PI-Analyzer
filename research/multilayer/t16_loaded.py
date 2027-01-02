"""The saved two-port results with port 2 closed on 1 mohm: what a port sees when the plane is loaded.

With both ports open |Z| below the first resonance is 1/(w C) and hides an error of the loop inductance and of
the loop resistance.  Closing port 2 (a decoupling capacitor or a regulator does the same) leaves
Z = Z11 - Z12 Z21 / (Z22 + R), the loop between the two ports.  No solver is run: this reads out/*.npz.

python t16_loaded.py  ->  out/t16_loaded.txt
"""
import os

import numpy as np

R = 1e-3
BANDS = [(1e5, 1e7), (1e7, 1e8), (1e8, 1e9), (1e9, 3.0001e9)]


def loaded(z):
    return z[:, 0, 0] - z[:, 0, 1] * z[:, 1, 0] / (z[:, 1, 1] + R)


def cells(z, ref, hz):
    a, b = loaded(z), loaded(ref)
    e = abs(a - b) / abs(b)
    out = []
    for lo, hi in BANDS:
        pick = (hz >= lo) & (hz < hi)
        out.append(f"{100 * np.median(e[pick]):7.2f}/{100 * np.percentile(e[pick], 90):7.1f}")
    k = abs(hz - 1e6).argmin()
    w = 2 * np.pi * hz[k]
    return " | ".join(out) + f"   at {hz[k] / 1e6:.1f} MHz: R {1e3 * a[k].real:7.3f} mohm (exact {1e3 * b[k].real:7.3f}), L {1e12 * a[k].imag / w:7.1f} pH (exact {1e12 * b[k].imag / w:7.1f})"


if __name__ == "__main__":
    out = open("out/t16_loaded.txt", "w")

    def say(*a):
        print(*a)
        print(*a, file=out, flush=True)

    say("port 2 closed on 1 mohm; |Z - Z_exact| / |Z_exact| in percent, median/P90 per band: " + " | ".join(f"{lo:.0e}-{hi:.0e}" for lo, hi in BANDS))
    d = np.load("out/t02_case_i.npz")
    hz, ref = d["hz"], d["ref_0.0001"]
    say("i:      v0.4.0 adaptive          ", cells(d["adaptive_0.0001"], ref, hz))
    say("i:      contact form (prototype) ", cells(np.load("out/proto_i.npz")["contact"], ref, hz))
    g = np.load("out/pkg_ig.npz")
    say("i, GND area x9: v0.4.0           ", cells(g["adaptive_3"], ref, hz))
    extra = {label: np.load(f) for label, f in (("candidate F", "out/varf.npz"), ("GND sheet Z = 0", "out/varg0.npz")) if os.path.exists(f)}
    for label, e in extra.items():
        for key, text in (("ig_1", "i"), ("ig_3", "i, GND area x9")):
            if key in e.files:
                say(f"{text}: {label}".ljust(34), cells(e[key], ref, hz))
    for name in ("v12", "vt", "ii4", "ii12", "iinear", "iia", "iib", "iii", "iiih", "iiib", "vi", "iv"):
        r = np.load(f"out/ref_{name}.npz")
        hz, ref = r["hz"], r["z"]
        say(f"{name:7s} v0.4.0 adaptive          ", cells(np.load(f"out/pkg_{name}.npz")["adaptive"], ref, hz))
        if os.path.exists(f"out/proto_{name}.npz"):
            say(f"{name:7s} contact form (prototype) ", cells(np.load(f"out/proto_{name}.npz")["contact"], ref, hz))
        for label, e in extra.items():
            if name in e.files:
                say(f"{name:7s} {label}".ljust(34), cells(e[name], ref, hz))
        if os.path.exists(f"out/varb_{name}.npz"):
            say(f"{name:7s} contact, mu d, ties res. ", cells(np.load(f"out/varb_{name}.npz")["mu d, ties resistive"], ref, hz))
