"""What the adaptive loop measures on each pass, for the lumped and the blended masses (private copy).

usage: probe_adaptive.py BOARD MASS MODAL
Prints every call of adapt.settled in the power-plane loop (reduce.py): cells, changes, threshold, verdict.
"""
import sys

import numpy as np

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
import pipe  # noqa: E402
from expB import HZ, TEXT  # noqa: E402

inner = pipe.red.settled


def shown(cells, changes, tolerance):
    done = inner(cells, changes, tolerance)
    growth = min(1.0, cells[-1] / cells[-2] - 1)
    prior, change = changes[-2:]
    limit = tolerance * (1.0 if prior is not None and prior < tolerance else growth)
    print(f"   pass {len(cells) - 1}: cells {cells[-2]} -> {cells[-1]} (growth {growth:.3f}), change {100 * change:.2f} %, "
          f"threshold {100 * limit:.2f} %, settled {bool(done)}")
    return done


pipe.red.settled = shown
board, mass, modal = sys.argv[1], float(sys.argv[2]), sys.argv[3]
print(f"{board} adaptive, mass {mass:g} {modal}")
r = pipe.run(TEXT[board](), HZ, mass=mass, modal=modal, mesh="adaptive")
print(f"   cells {r['index'].get('cells')}, cpu {r['cpu']:.1f} s")
