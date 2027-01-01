"""How much does the number of standing waves change a board? python count.py TREE board points stop mesh count[,count..]"""
import sys, time, inspect, os
sys.path.insert(0, sys.argv[1])
import numpy as np
from pi_analyzer import fields, mesh
from pi_analyzer.api import analyze
board, points, stop, how, counts = sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6]
src = inspect.getsource(fields._modes)
line = "    count = min(n - 1, 5, 1 + int(5 * extent / wavelength))\n"
assert src.count(line) == 1
hz = np.geomspace(1e4, stop, points)
for count in counts.split(','):
    if count == 'rule':
        mesh._modes = fields._modes
    else:
        ns = dict(fields.__dict__)
        exec(src.replace(line, f"    count = min(n - 1, {count})\n"), ns)
        mesh._modes = ns['_modes']
    t, c = time.time(), sum(os.times()[:4])
    r = analyze(board, hz, backend="cpu", workers=1, mesh=how)
    name = os.path.basename(board).replace('.spd', '')
    np.savez(f"out/{name}_{how}_{stop:.0e}_{points}_{count}.npz", hz=r.frequencies, z=r.z)
    d = [x for x in r.details if 'GND' in x or '축소' in x or '미지수' in x]
    print(name, how, count, f"{time.time()-t:.1f} s wall {sum(os.times()[:4])-c:.1f} s cpu", ' | '.join(d)[:400], r.warnings[:3], flush=True)
