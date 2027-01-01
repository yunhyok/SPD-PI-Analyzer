"""Where does the blended mass cost time in the private pipeline copy? cProfile of one cavity run per mass.

usage: profile_blend.py PITCH [LIMIT]
"""
import cProfile
import pstats
import sys
import time

import numpy as np

HERE = "/tmp/claude-0/s/861341289722/scratchpad/research/element"
sys.path.insert(0, HERE)
from boards import CAVITY_PORTS, cavity  # noqa: E402
from expB import HZ  # noqa: E402
from pipe import run  # noqa: E402

pitch = float(sys.argv[1])
limit = int(sys.argv[2]) if len(sys.argv) > 2 else 30000
text = cavity(60, 40, CAVITY_PORTS)
for mass in (1.0, 0.5, 1.0, 0.5):
    cpu = time.process_time()
    r = run(text, HZ, mass=mass, pitch=pitch, limit=limit)
    print(f"plain run, mass {mass}: cpu {time.process_time() - cpu:.2f} s, wall {r['seconds']:.2f} s, stamps {r['galerkin_seconds']:.2f} s, "
          f"branches metal {r['index'].get('metal')} cap {r['index'].get('cap')}", flush=True)
for mass in (1.0, 0.5):
    prof = cProfile.Profile()
    prof.enable()
    run(text, HZ, mass=mass, pitch=pitch, limit=limit)
    prof.disable()
    print(f"\n== mass {mass}: functions by own time")
    stats = pstats.Stats(prof)
    stats.sort_stats("tottime")
    rows = sorted(stats.stats.items(), key=lambda kv: -kv[1][2])[:14]
    for (path, line, name), (cc, nc, tt, ct, callers) in rows:
        print(f"   {tt:7.2f} s own {ct:7.2f} s cumulative {nc:7d} calls  {path.split('/')[-1]}:{line} {name}")
