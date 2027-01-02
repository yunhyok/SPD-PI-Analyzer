"""R at 1 kHz of a solid plane pair, 18 and 180 um of GND copper, against the independent DC solution of
research/holes/out/dc_check2.txt (5.3275 and 3.2559 mOhm): python research/lift/dc.py TREE"""
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
from pi_analyzer import api  # noqa: E402

sys.path.append(str(Path(__file__).resolve().parents[1] / "holes"))
import hb  # noqa: E402

text, _ = hb.band(short=True, holes=False)
thick = text.replace("Signal$G Thickness = 18u", "Signal$G Thickness = 180u")
assert thick != text
with tempfile.TemporaryDirectory() as folder:
    for name, body, exact in (("18", text, 5.3275), ("180", thick, 3.2559)):
        path = Path(folder) / "b.spd"
        path.write_text(body, encoding="ascii")
        for top in (1e8, 3e9):
            z = api.analyze(path, np.array([1e3, 1e5, 1e7, top]), backend="cpu", workers=1, mesh="adaptive").z
            r = z[0, 0, 0].real * 1e3
            print(f"GND {name:>3s} um, sweep to {top / 1e6:4.0f} MHz: {r:.4f} mOhm, independent {exact:.4f}, {100 * (r / exact - 1):+.2f} %")
