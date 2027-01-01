"""B0: does the private copy with its switches at their defaults reproduce the repository package?

usage: expB0.py repo|variant OUT.npz      (one process each; then expB0.py compare A.npz B.npz)
"""
import os
import sys
import tempfile

import numpy as np

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"


def main(which, out):
    sys.path.insert(0, "/home/user/SPD-PI-Analyzer" if which == "repo" else HERE + "/variant")
    sys.path.insert(1, HERE)
    import pi_analyzer
    from pi_analyzer.api import analyze

    from boards import CAVITY_PORTS, cavity, ell_caps

    print(which, "package:", os.path.dirname(pi_analyzer.__file__))
    hz = np.geomspace(1e6, 6e9, 41)
    results = {}
    with tempfile.TemporaryDirectory(dir=HERE + "/out") as folder:
        texts = {"cavity": cavity(60, 40, CAVITY_PORTS), "ell_caps": ell_caps()}
        paths = {"demo": "/home/user/SPD-PI-Analyzer/examples/demo.spd"}
        for name, text in texts.items():
            paths[name] = os.path.join(folder, name + ".spd")
            with open(paths[name], "w", encoding="ascii") as f:
                f.write(text)
        for name, path in paths.items():
            for mesh in ("uniform", "adaptive"):
                r = analyze(path, hz, backend="cpu", workers=1, mesh=mesh)
                results[f"{name}/{mesh}"] = r.z
                print(f"  {name:9s} {mesh:9s} ports {r.z.shape[1]}  |Z11| at 1 MHz {abs(r.z[0, 0, 0]):.6e}  at 6 GHz {abs(r.z[-1, 0, 0]):.6e}", flush=True)
    np.savez(out, **results)


def compare(a, b):
    a, b = np.load(a), np.load(b)
    for key in a.files:
        diff = np.max(abs(a[key] - b[key])) / np.max(abs(a[key]))
        print(f"  {key:20s} max |dZ| / max |Z| = {diff:.2e}   identical bits: {np.array_equal(a[key], b[key])}")


if __name__ == "__main__":
    compare(*sys.argv[2:]) if sys.argv[1] == "compare" else main(*sys.argv[1:])
