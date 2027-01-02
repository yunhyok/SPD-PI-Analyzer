from mk import *
from own1 import B
hz=np.geomspace(1e5,3e9,41)
V={'b formula':dict(),'b, X=(D1,0,D2)':dict(X='diag'),'d_eff, Zst':dict(height='eff',own='st',X='diag'),' + C cross':dict(height='eff',own='st',X='diag',shunt='cross')}
for name in ('GPGG_g2','GPGG_g3','GGPG_g3','PGGG_g1','PGGG_g3'):
    b=B[name]; st=Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps'],er=b['er']); p,t=b['ports'],b['ties']; rails=[i for i,c in enumerate(b['kind']) if c!='G']
    r=solve_exact(st,hz,p,t); m=meas(r,r,hz); print(f'{name:8s} exact{"":87s} R {m[1][0]:6.3f} L {m[1][1]:6.1f}')
    for v,kw in V.items():
        z=solve_lift(st,hz,p,t,rails,**kw); m=meas(z,r,hz); s='  '.join(' '.join(f'{a:6.2f}/{q:4.0f}' for a,q in m[0][i:i+4]) for i in (0,4))
        print(f'{"":8s} {v:15s} {s}  R {m[1][0]:6.3f} L {m[1][1]:6.1f}  max |dZ/Z| {100*abs(z/r-1).max():.1e} %',flush=True)
