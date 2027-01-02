"""Where the DC resistance of the solid two-plane board comes from (continues dc_check.py, dc_check2.py, dc_check3.py).

    python research/holes/dc_trace.py TREE > research/holes/out/dc_trace.txt

TREE is v0.4.0 with research/multilayer/patches/variant_g0.diff: mesh.GND_SCALE multiplies the resistance and the
inductance of the GND sheets, 1 is v0.4.0.  The number of standing waves kept between a power sheet and the GND
network (fields.py:44) is forced in memory.  Independent P1 values (dc_check2.txt): P + G 5.3275 mOhm with 18 um of
GND copper and 3.2559 mOhm with 180 um; 2 P + G 7.8462 and 5.7747 mOhm.
"""

import inspect
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
from pi_analyzer import api, fields, mesh  # noqa: E402

import hb  # noqa: E402  (finds the package imported above; only its board text is used)

LINE = "count = min(n - 1, 5, 1 + int(5 * extent / wavelength))"
SOURCE = inspect.getsource(fields._modes)
assert SOURCE.count(LINE) == 1 and mesh._modes is fields._modes
TOPS = {"to 100 MHz": [1e3, 1e5, 1e7, 1e8], "to 3 GHz": [1e3, 1e6, 1e8, 3e9]}


def row(path, label, top, mode="adaptive", gnd=1.0, count=None):
    """One analysis; prints R(1 kHz) of port 1 and the number of standing waves that was kept."""
    space, kept = dict(fields.__dict__), set()
    exec(SOURCE.replace(LINE, f"count = {count}") if count else SOURCE, space)

    def modes(*a):
        out = space["_modes"](*a)
        kept.add(out[0].shape[1])
        return out

    mesh._modes, mesh.GND_SCALE = modes, gnd
    r = api.analyze(path, np.array(TOPS[top]), backend="cpu", workers=1, mesh=mode)
    print(f"{path.stem:15s} {mode:8s} {top:10s} {label:20s}: R(1 kHz) {r.z[0, 0, 0].real * 1e3:.4f} mOhm, modes {sorted(kept)}", flush=True)


text, _ = hb.band(short=True, holes=False)
thick = text.replace("Signal$G Thickness = 18u", "Signal$G Thickness = 180u")
assert thick != text
with tempfile.TemporaryDirectory() as folder:
    for name, body in (("solid_short", text), ("solid_GND180um", thick)):
        path = Path(folder) / f"{name}.spd"
        path.write_text(body, encoding="ascii")
        for mode in ("adaptive", "uniform"):
            for top in TOPS:
                row(path, "v0.4.0", top, mode)
        for top in TOPS:
            for gnd in (0.5, 1e-6):
                row(path, f"GND sheets x {gnd:g}", top, gnd=gnd)
        for top in TOPS:
            for count in (1, 2, 3, 4, 5, 6, 20):
                row(path, f"modes forced to {count}", top, count=count)
