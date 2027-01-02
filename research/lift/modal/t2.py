import numpy as np, sys
from stack import *
T=18e-6
stacks={
 'P/G 0.1':(Stack('PG',T,[1e-4]),0,0,1),
 'G/P/G 0.1/0.1':(Stack('GPG',T,[1e-4,1e-4]),1,1,2),
 'G/P/G 0.05/0.2 P-G(0.2)':(Stack('GPG',T,[.5e-4,2e-4]),1,1,2),
 'G/P/G 0.05/0.2 P-G(0.05)':(Stack('GPG',T,[.5e-4,2e-4]),1,1,0),
 'G/P/G 0.1/1.1 P-G(1.1)':(Stack('GPG',T,[1e-4,11e-4]),1,1,2),
 'G/P/G 0.1/1.1 P-G(0.1)':(Stack('GPG',T,[1e-4,11e-4]),1,1,0),
 'G/P/G/G 0.1x3 P-G2':(Stack('GPGG',T,[1e-4,1e-4,1e-4]),1,1,2),
 'G/P/G/G 0.1x3 P-G3':(Stack('GPGG',T,[1e-4,1e-4,1e-4]),1,1,3),
 'P/G/G 0.1x2 P-G1':(Stack('PGG',T,[1e-4,1e-4]),0,0,1),
 'P/G/G 0.1x2 P-G2':(Stack('PGG',T,[1e-4,1e-4]),0,0,2),
}
f=np.geomspace(1e4,3e9,81); ks=np.r_[0,np.geomspace(20,2e5,161)]
V={
 'a (as coded)':dict(alpha=False,shunt='even',rown='b',X='b'),
 'b (as coded)':dict(mid='P',shunt='even',rown='b',X='b'),
 'b, X=(D1,0,D2)':dict(mid='P',shunt='even',rown='b'),
 'b, no tP in D':dict(mid='none',shunt='even',rown='b'),
 'd_eff, own Zss':dict(height='eff',own='ss',shunt='even'),
 'd_eff, own Zst':dict(height='eff',own='st',shunt='even'),
 ' + C cross term':dict(height='eff',own='st',shunt='cross'),
 ' + true shunt':dict(height='eff',own='st',shunt='exact'),
}
print('largest relative error (%) of the port impedance per Neumann mode over k = 0..2e5 1/m, 10 kHz..3 GHz')
print('upper: everywhere (near a mode resonance a shift of the pole counts in full); lower: k > 3 w sqrt(mu eps), the spreading part')
print(f"{'stack':26s}"+''.join(f'{v:>17s}' for v in V))
for name,(st,rail,p,q) in stacks.items():
    ex=np.array([[exact(st,2*np.pi*ff,k*k,p,q) for k in ks] for ff in f])
    mask=np.array([[k > 3*2*np.pi*ff*np.sqrt(MU*EPS*4) for k in ks] for ff in f])
    up,lo,at=[],[],[]
    for v,kw in V.items():
        ap=np.array([[lift(st,2*np.pi*ff,k*k,p,q,rail,**kw) for k in ks] for ff in f])
        e=100*abs(ap-ex)/abs(ex)
        up.append(e.max()); m=np.where(mask,e,0); lo.append(m.max()); i,j=np.unravel_index(m.argmax(),m.shape); at.append((f[i],ks[j]))
    print(f'{name:26s}'+''.join(f'{a:17.3g}' for a in up)); print(f"{'':26s}"+''.join(f'{a:17.3g}' for a in lo))
    print(f"{'   at MHz':26s}"+''.join(f'{a[0]/1e6:17.3g}' for a in at))
