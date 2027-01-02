import numpy as np, sys
from board import *
from val import board
R=__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../ref/ref_%s.npz')
B=np.load('../b.npz'); A=np.load('../a.npz')
bands=[(1e5,1e7),(1e7,1e8),(1e8,1e9),(1e9,3.0001e9)]
def meas(z,r,hz):
    o=100*abs(abs(np.einsum('fii->fi',z))/abs(np.einsum('fii->fi',r))-1); c=100*abs(closed(z)-closed(r))/abs(closed(r)); row=[]
    for e in (o,c):
        for lo,hi in bands: k=(hz>=lo)&(hz<hi); row.append(np.median(e[k]))
    k=abs(hz-1e6).argmin(); w=2*np.pi*hz[k]; a,b=closed(z)[k],closed(r)[k]
    return row,(1e3*a.real,1e12*a.imag/w)
if __name__=='__main__':
    names=sys.argv[1:] or ['i','ii0','ii4','ii12','iinear','iia','iib','v12','vt']
    V={'b formula':dict(),
       'b, no tP in D':dict(mid='none'),
       'd_eff,Zst,even':dict(height='eff',own='st',X='diag'),
       ' +C cross':dict(height='eff',own='st',X='diag',shunt='cross'),
       ' +true shunt':dict(height='eff',own='st',X='diag',shunt='exact')}
    print('median errors %: open 0.1-10,10-100 MHz,0.1-1,1-3 GHz | closed same bands | R mohm, L pH at 1 MHz')
    for name in names:
        st,ports,ties,rails=board(name); d=np.load(R%name); pick=np.arange(0,len(d['hz']),2); hz=d['hz'][pick]; r=d['z'][pick]
        show=lambda t: '  '.join(' '.join(f'{x:6.2f}' for x in t[0][k:k+4]) for k in (0,4))+f'   {t[1][0]:6.3f} {t[1][1]:6.1f}'
        print(f'{name:7s} exact{"":73s}'+f'{meas(r,r,hz)[1][0]:6.3f} {meas(r,r,hz)[1][1]:6.1f}')
        print(f'{"":7s} package b       {show(meas(B[name][pick],r,hz))}')
        for v,kw in V.items():
            z=solve_lift(st,hz,ports,ties,rails,**kw); print(f'{"":7s} {v:15s} {show(meas(z,r,hz))}',flush=True)
