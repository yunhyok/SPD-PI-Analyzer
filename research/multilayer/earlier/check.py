"""The contact form must equal the coupling of every node with every wave. python check.py board passes"""
import sys, time
sys.path[:0] = ['exact', '../../fix-mesh-verify', '.']
import numpy as np, scipy.linalg as la
from scipy import sparse
import vb
from pi_analyzer import adapt, mesh, geometry, ground, reference, fields
from pi_analyzer.api import analyze
board, passes = sys.argv[1], int(sys.argv[2])
adapt.MODES['fixed'] = (0.0, passes)
hz = np.geomspace(1e5, 3e9, 31)
path = f'out/chk_{board}.spd'; open(path, 'w', encoding='ascii').write(vb.ALL[board]()[0])
rule = mesh._modes
def every(xy, mass, a, b, weights, wavelength):
    n = len(xy)
    adj = sparse.coo_matrix((weights, (a, b)), shape=(n, n)).tocsr(); adj = adj + adj.T
    k = (sparse.diags(np.asarray(adj.sum(axis=1)).ravel()) - adj).toarray(); inv = 1 / np.sqrt(mass)
    values, basis = la.eigh(inv[:, None] * k * inv)
    basis = inv[:, None] * basis * np.sqrt(mass.sum()); values[0] = 0; basis[:, 0] = 1
    print('   all', n, 'waves', flush=True)
    return basis, np.maximum(values, 0)
def diag(r): return np.diagonal(r.z, axis1=1, axis2=2)
mesh.EXACT = False; mesh._modes = every
t = time.time(); full = analyze(path, hz, backend='cpu', workers=1, mesh='fixed'); print(f'{time.time()-t:.1f} s')
mesh._modes = rule; r0 = analyze(path, hz, backend='cpu', workers=1, mesh='fixed')
mesh.EXACT = True; mesh.IMAGES = {}
# Images without their own contact: the nearest vertex of the GND mesh, as the waves see it.
inner = reference.contacts
def nearest(net, bridges):
    for b in bridges:
        for k in b.pins:
            if isinstance(k, tuple) and k[0] == 'image': net.pins[k] = int(net.indices(k[1], np.array([k[2:]], float))[0])
    return inner(net, bridges)
import pi_analyzer.solver as solver
reference.contacts = nearest
images = mesh.IMAGES
class Silent(dict):
    def items(self): return ()
mesh.IMAGES = Silent()
same = analyze(path, hz, backend='cpu', workers=1, mesh='fixed')
reference.contacts = inner; mesh.IMAGES = {}
land = analyze(path, hz, backend='cpu', workers=1, mesh='fixed')
z = diag(full)
for name, r in (('contact form, image at the nearest vertex', same), ('contact form, image with a land', land), ('rule', r0)):
    e = abs(diag(r) / z - 1) * 100
    print(f"{board} passes {passes} {name}: against all waves median {np.median(e):.4f} P90 {np.percentile(e,90):.4f} max {e.max():.4f} %; off-diagonal max {100*abs(r.z-full.z).max()/abs(full.z).max():.4f} %")
