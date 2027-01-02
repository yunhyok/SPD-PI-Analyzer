"""Largest singular value of S of the 18 synthetic boards of out/exp_limit.txt with the pass limits 4 (v0.4.0) and 8 (L8).

    python research/adaptive/passive.py > research/adaptive/out/passive.txt

Uses pi_analyzer/ of this repository, 241 log-spaced points per board, mesh="adaptive", CPU.
"""

import re
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import numpy as np  # noqa: E402

import boards  # noqa: E402  (adds research/shared to the path)
import vb  # noqa: E402
from pi_analyzer import adapt, api  # noqa: E402

log = (ROOT / "research/adaptive/out/exp_limit.txt").read_text(encoding="utf-8")
names = [line.split()[0] for line in log.splitlines() if re.match(r"\w+ +limit +4 ", line)]
print("largest singular value of S (reference impedance of the program), 241 log-spaced points, mesh=adaptive")
print("board       limit 4     limit 8     | max |Z - Z^T| / max |Z| (4, 8) | pass limit reached, power or GND mesh (4, 8)")
worst = {4: 0.0, 8: 0.0}
with tempfile.TemporaryDirectory() as folder:
    for name in names:
        text, band = (boards.ALL.get(name) or vb.ALL[name])()
        path = Path(folder) / f"{name}.spd"
        path.write_text(text, encoding="utf-8")
        row = []
        for limit in worst:
            with patch.dict(adapt.MODES, {"adaptive": (0.02, limit)}):
                r = api.analyze(path, np.geomspace(*band, 241), backend="cpu", workers=1, mesh="adaptive")
            s = max(float(np.linalg.svd(x, compute_uv=False)[0]) for x in r.s)
            worst[limit] = max(worst[limit], s)
            row.append((s, abs(r.z - r.z.transpose(0, 2, 1)).max() / abs(r.z).max(), sum("한도 도달" in w for w in r.warnings)))
        (a, ra, wa), (b, rb, wb) = row
        print(f"{name:10s} {a:.9f} {b:.9f} | {ra:.1e} {rb:.1e} | {wa} {wb}", flush=True)
print(f"largest over {len(names)} boards: limit 4 {worst[4]:.10f}, limit 8 {worst[8]:.10f}")
