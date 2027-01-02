"""The same boards with the lift formulas on the lattice: what X = (D1, 0, D2) and d_eff would give."""
from mk import *
from own1 import B
hz=np.geomspace(1e5,3e9,25)
V={'b formula':dict(),'b, X=(D1,0,D2)':dict(X='diag'),'d_eff,Zst,X,C':dict(height='eff',own='st',X='diag',shunt='cross')}
for name,b in B.items():
    if name in ('i_check','PGGG_g1'): continue
    st=Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps'],er=b['er']); r=solve_exact(st,hz,b['ports'],b['ties']); rails=[i for i,c in enumerate(b['kind']) if c!='G']
    m=meas(r,r,hz); print(f'{name:10s} exact {"":82s} R {m[1][0]:7.3f} L {m[1][1]:7.1f}')
    for v,kw in V.items():
        z=solve_lift(st,hz,b['ports'],b['ties'],rails,**kw); m=meas(z,r,hz); s='  '.join(' '.join(f'{a:6.2f}/{p:4.0f}' for a,p in m[0][i:i+4]) for i in (0,4))
        print(f'{"":10s} {v:15s} {s}  R {m[1][0]:7.3f} L {m[1][1]:7.1f}',flush=True)
