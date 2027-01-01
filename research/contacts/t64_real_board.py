"""Port-level size of the contact-model bias on a given board file (meant for the real boards, which are not in this
container): v0.4.0 (adaptive, fine) against explicit lands (b2: ring of 8 tied vertices + wells(), fine) and against
resolved lands (48 vertices per ring, wells() off, first mesh at `scale`). The last two model every land as an
equipotential disc; v0.4.0 converges to point sources with one image. The difference "a fine" - "b2 fine" is the
bias this track is about. R at 100 kHz, L at 200 MHz. Pair it with: python t70_stats.py board.spd
usage: python t64_real_board.py board.spd [scale of the resolved reference, default 0.5; 0 = skip it]
"""
import sys
import time

import numpy as np

import harness  # puts base/ (an unmodified copy of pi_analyzer) first on sys.path
import vh
from t60_pipeline_lib import Runner

HZ = np.array([1e5, 2e8])
path = sys.argv[1]
scale = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5
once = (1.0, 0)
run = Runner()
rows = []
for label, spec, wells_off, mode, s in (
    ("a adaptive", None, False, "adaptive", 1.0), ("a fine", None, False, "fine", 1.0),
    ("b2 n=8 fine", (8, 2.0, 0), False, "fine", 1.0), (f"resolved lands {scale}", None, True, once, scale),
):
    if s == 0:
        continue
    run.spec = spec
    t = time.perf_counter()
    try:
        r = run.run(path, HZ, mode if isinstance(mode, str) else None, s, None if isinstance(mode, str) else mode, rings=wells_off)
    except Exception as exc:  # a board the research harness cannot mesh is a result too
        print(f"{label:22s} failed: {type(exc).__name__} {str(exc)[:160]}")
        continue
    z = np.einsum("fii->fi", r.z)
    rows.append((label, z[0].real * 1e3, z[1].imag / (2 * np.pi * HZ[1]) * 1e12, vh.cells(r), vh.passes(r), time.perf_counter() - t))
base = dict((row[0], row) for row in rows).get("b2 n=8 fine", rows[-1])
print(f"{path}: {len(base[1])} ports; differences in % of '{base[0]}'")
for label, res, ind, cells, passes, seconds in rows:
    er, el = 100 * (res / base[1] - 1), 100 * (ind / base[2] - 1)
    print(f"  {label:22s} R: median {np.median(er):+6.2f} max |.| {abs(er).max():5.2f}   L: median {np.median(el):+6.2f} max |.| {abs(el).max():5.2f}"
          f"   cells {cells[0]}+{cells[1]} passes {passes} {seconds:.1f} s")
    print("      R % per port " + " ".join(f"{x:+.2f}" for x in er[:40]) + (" ..." if len(er) > 40 else ""))
