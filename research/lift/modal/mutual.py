"""Design items 5 and 6 on the lattice: rails facing each other, coupling Delta Y in the lowest modes only or in all."""
from mk import *
from val import board
hz=np.geomspace(1e5,3e9,61)
def run(name,st,p,t,rails,variants):
    r=solve_exact(st,hz,p,t); m=meas(r,r,hz); print(f'{name:10s} exact{"":92s} R {m[1][0]:8.3f} L {m[1][1]:8.1f}')
    for v,kw in variants.items():
        z=solve_lift(st,hz,p,t,rails,height='eff',own='st',X='diag',**kw); m=meas(z,r,hz); s='  '.join(' '.join(f'{a:6.2f}/{q:5.0f}' for a,q in m[0][i:i+4]) for i in (0,4))
        sc=np.sqrt(abs(r[:,0,0]*r[:,1,1])); e=100*abs(z[:,0,1]-r[:,0,1])/sc
        tr=' '.join(f'{np.median(e[(hz>=a)&(hz<b)]):5.1f}' for a,b in BANDS)
        print(f'{"":10s} {v:22s} {s}  R {m[1][0]:8.3f} L {m[1][1]:8.1f} | Z21 {tr}',flush=True)
V={'decoupled, Q transp.':dict(),**{f'dY, lowest {k}':dict(mutual='low',kept=k) for k in (1,5,7,20,100,1000)},'dY, all modes':dict(mutual='all')}
if __name__=='__main__':
    for n in ('iv','vi'):
        st,p,t,rails=board(n); run(n,st,p,t,rails,V)
