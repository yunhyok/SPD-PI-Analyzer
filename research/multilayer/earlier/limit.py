"""Standing waves against the exact plane coupling. python limit.py board[,board] stop points passes [counts]"""
import sys, time, inspect
sys.path[:0] = ['exact', '../../fix-mesh-verify', '.']
import numpy as np
import vb
from pi_analyzer import adapt, fields, mesh, geometry
from pi_analyzer.api import analyze
src = inspect.getsource(fields._modes)
line = "    count = min(n - 1, 5, 1 + int(5 * extent / wavelength))\n"
assert src.count(line) == 1
rule = mesh._modes
stop, points, passes = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
counts = sys.argv[5].split(',') if len(sys.argv) > 5 else ['rule', '1', '3', '5', '8', '12', '20', '32', '64']
adapt.MODES['fixed'] = (0.0, passes)
hz = np.geomspace(1e5, stop, points)
def run(path, count, parts=4):
    geometry.PARTS = parts
    mesh.EXACT, mesh.IMAGES = count == 'exact', {}
    if count in ('rule', 'exact'):
        mesh._modes = rule
    else:
        ns = dict(fields.__dict__)
        exec(src.replace(line, f"    count = min(n - 1, {count})\n"), ns)
        mesh._modes = ns['_modes']
    t = time.time()
    r = analyze(path, hz, backend='cpu', workers=1, mesh='fixed')
    return abs(np.diagonal(r.z, axis1=1, axis2=2)), time.time() - t, r
bands = [(1e5, 1e7), (1e7, 1e8), (1e8, 1e9), (1e9, 1e11)]
for board in sys.argv[1].split(','):
    path = f'out/lim_{board}_{stop:.0e}_{passes}.spd'
    open(path, 'w', encoding='ascii').write(vb.ALL[board]()[0])
    for parts in (4, 999):
        ref, t, r = run(path, 'exact', parts)
        print(board, f'stop {stop:g} passes {passes} parts {parts}: exact {t:.1f} s', [d for d in r.details if '삼각형' in d][:2], flush=True)
        for c in counts:
            z, t, r = run(path, c, parts)
            e = abs(z / ref - 1) * 100
            s = (z / ref - 1) * 100
            print(f"   {c:>5s} waves {t:5.1f} s  median {np.median(e):6.2f} P90 {np.percentile(e, 90):6.2f} max {e.max():5.0f} | " +
                  ' '.join(f"{a/1e6:g}-{b/1e6:g}M {np.percentile(e[(hz>=a)&(hz<b)], 90):.2f} (signed median {np.median(s[(hz>=a)&(hz<b)]):+.2f})" for a, b in bands if ((hz>=a)&(hz<b)).any()), flush=True)
