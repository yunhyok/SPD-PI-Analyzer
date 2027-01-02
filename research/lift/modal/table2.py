"""Which term matters, on whole boards: medians (%) closed port, four bands, and R, L at 1 MHz. 121 points, lattice sums only."""
from mk import *
from own1 import B
from val import board
R0=__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../ref/ref_%s.npz')
V={'a formula':dict(alpha=False,mid='none'),'b formula':dict(),'b, no tP in D':dict(mid='none'),'b, X=(D1,0,D2)':dict(X='diag'),
   'd_eff, Zss':dict(height='eff',own='ss',X='diag'),'d_eff, Zst':dict(height='eff',own='st',X='diag'),' + C cross':dict(height='eff',own='st',X='diag',shunt='cross'),' + true shunt':dict(height='eff',own='st',X='diag',shunt='exact')}
hz=np.geomspace(1e5,3e9,121)
def sets():
    for n in ('i','ii0','ii4','ii12','iinear','iia','iib','v12','vt'):
        st,p,t,r=board(n); yield n,st,p,t,r
    for n,b in B.items():
        if n=='i_check': continue
        yield n,Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps'],er=b['er']),b['ports'],b['ties'],[i for i,c in enumerate(b['kind']) if c!='G']
for name,st,p,t,rails in sets():
    r=solve_exact(st,hz,p,t); m=meas(r,r,hz); print(f'{name:8s} exact{"":87s} R {m[1][0]:6.3f} L {m[1][1]:6.1f}')
    for v,kw in V.items():
        if len(st.kinds)==2 and v.startswith('b, '): continue
        z=solve_lift(st,hz,p,t,rails,**kw); m=meas(z,r,hz); s='  '.join(' '.join(f'{a:6.2f}/{q:4.0f}' for a,q in m[0][i:i+4]) for i in (0,4))
        print(f'{"":8s} {v:15s} {s}  R {m[1][0]:6.3f} L {m[1][1]:6.1f}  max |dZ/Z| {100*abs(z/r-1).max():.1e} %',flush=True)
