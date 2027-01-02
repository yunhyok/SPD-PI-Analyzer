"""Design item 5: a rail on several layers. Signed image at every P-P via, with and without the resistive cross term of the shared GND sheet."""
from mk import *
from own2 import B
hz=np.geomspace(1e5,3e9,61)
E=dict(height='eff',own='st',X='diag')
V={'b: no image at P-P vias':dict(image=False),'b + image':dict(),'b + image, X diag':dict(X='diag'),
   'd_eff,X,no image':dict(**E,image=False),'d_eff,X,image':dict(**E),'  + R cross (dY low 5)':dict(**E,mutual='low',kept=5),'  + R cross (dY all)':dict(**E,mutual='all'),'  + C cross':dict(**E,mutual='all',shunt='cross')}
def go(names,V=V,B=B):
  for name in names:
    b=B[name]; st=Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps'],er=b['er']); p,t=b['ports'],b['ties']; rails=[i for i,c in enumerate(b['kind']) if c!='G']
    r=solve_exact(st,hz,p,t); m=meas(r,r,hz); print(f'{name:10s} exact{"":92s} R {m[1][0]:6.3f} L {m[1][1]:6.1f}')
    for v,kw in V.items():
        z=solve_lift(st,hz,p,t,rails,**kw); m=meas(z,r,hz); s='  '.join(' '.join(f'{a:6.2f}/{q:4.0f}' for a,q in m[0][i:i+4]) for i in (0,4))
        print(f'  {v:24s} {s}  R {m[1][0]:6.3f} L {m[1][1]:6.1f}  max |dZ/Z| {100*abs(z/r-1).max():.1e} %',flush=True)
if __name__=='__main__': go(('PGP_same','GPGPG_same','GPGQG'))
