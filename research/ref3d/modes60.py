"""Poles of the boards with a slot when more standing waves are kept between the power sheet and the GND network.

    python research/ref3d/modes60.py > research/ref3d/out/modes60.txt

v0.4.0 keeps min(n - 1, 5, 1 + int(5 x size / wavelength)) of them (fields.py:44).  The line is changed in memory: only
the cap of 5 raised to 60, and the number fixed at 20 or 60 whatever the wavelength.
"""

import inspect
import sys
import tempfile
from pathlib import Path

import numpy as np

from boards import ALL, F_GHZ
from compare import summary
from spd import to_spd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pi_analyzer import fields, mesh  # noqa: E402
from pi_analyzer.api import analyze  # noqa: E402

LINE = "count = min(n - 1, 5, 1 + int(5 * extent / wavelength))"
SOURCE = inspect.getsource(fields._modes)
assert SOURCE.count(LINE) == 1
CASES = {"v0.4.0": LINE, "cap 60": LINE.replace(" 5, ", " 60, "), "fixed 20": "count = min(n - 1, 20)", "fixed 60": "count = min(n - 1, 60)"}

print("3-D runs: a_plain 5.3087 GHz, c_gslot 4.1998 GHz (GND slot).  c_pslot_closed (the same slot in the power sheet) has no 3-D run.")
with tempfile.TemporaryDirectory() as folder:
    for name in ("a_plain", "c_gslot", "c_pslot_closed"):
        path = Path(folder) / f"{name}.spd"
        path.write_text(to_spd(ALL[name](), 1e12), encoding="ascii")
        for label, line in CASES.items():
            space, kept = dict(fields.__dict__), set()
            exec(SOURCE.replace(LINE, line), space)

            def modes(*a):
                out = space["_modes"](*a)
                kept.add(out[0].shape[1])
                return out

            mesh._modes = modes
            r = analyze(path, F_GHZ * 1e9, backend="cpu", workers=1, mesh="adaptive")
            poles = summary({"f_ghz": F_GHZ, "z": r.z})["poles"]
            print(f"{name:14s} {label:8s} modes kept {max(kept):2d}, poles {', '.join(f'{f:.4f}' for f, _ in poles)} GHz", flush=True)
