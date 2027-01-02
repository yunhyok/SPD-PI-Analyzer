"""The product's rule against the complete coupling with finite lands. python rulecheck.py stops points passes board[,board]"""
import sys, time
sys.path[:0] = ['exact2', '../../fix-mesh-verify', '.']
import numpy as np
import vb
from pi_analyzer import adapt, mesh
from pi_analyzer.api import analyze
stops, points, passes = [float(v) for v in sys.argv[1].split(',')], int(sys.argv[2]), int(sys.argv[3])
adapt.MODES['fixed'] = (0.0, passes)
inner, kept = mesh._modes, []
def spy(*a):
    out = inner(*a); kept.append(out[0].shape[1]); return out
mesh._modes = spy
for board in sys.argv[4].split(','):
    path = board if '/' in board else f'out/rule_{board}.spd'
    if '/' not in board: open(path, 'w', encoding='ascii').write(vb.ALL[board]()[0])
    for stop in stops:
        hz = np.geomspace(1e5, stop, points)
        out = []
        for exact in (True, False):
            mesh.EXACT, mesh.IMAGES = exact, {}
            kept.clear(); t = time.time()
            r = analyze(path, hz, backend='cpu', workers=1, mesh='fixed' if passes else 'uniform')
            out.append((abs(np.diagonal(r.z, axis1=1, axis2=2)), time.time() - t, sorted(set(kept))))
        e = abs(out[1][0] / out[0][0] - 1) * 100
        low = e[hz < 1e8]
        print(f"{board.split('/')[-1]:>12s} stop {stop/1e9:g} GHz waves {out[1][2]} median {np.median(e):5.2f} P90 {np.percentile(e,90):6.2f} max {e.max():5.0f} | below 100 MHz P90 {np.percentile(low,90):5.2f} | {out[0][1]:.1f} s / {out[1][1]:.1f} s", flush=True)
