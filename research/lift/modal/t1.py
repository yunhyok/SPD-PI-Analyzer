import numpy as np
from stack import *
T=18e-6
stacks={
 'P/G 0.1':(Stack('PG',T,[1e-4]),0,0,1),
 'G/P/G 0.1/0.1':(Stack('GPG',T,[1e-4,1e-4]),1,1,2),
 'G/P/G 0.05/0.2 port wide':(Stack('GPG',T,[.5e-4,2e-4]),1,1,2),
 'G/P/G 0.05/0.2 port narrow':(Stack('GPG',T,[.5e-4,2e-4]),1,1,0),
 'G/P/G 0.1/1.1 port wide':(Stack('GPG',T,[1e-4,11e-4]),1,1,2),
 'G/P/G 0.1/1.1 port narrow':(Stack('GPG',T,[1e-4,11e-4]),1,1,0),
 'G/P/G/G 0.1/0.1/0.1 P-G2':(Stack('GPGG',T,[1e-4,1e-4,1e-4]),1,1,2),
 'G/P/G/G 0.1/0.1/0.1 P-G3':(Stack('GPGG',T,[1e-4,1e-4,1e-4]),1,1,3),
 'P/G/G 0.1/0.1 P-G1':(Stack('PGG',T,[1e-4,1e-4]),0,0,1),
 'P/G/G 0.1/0.1 P-G2':(Stack('PGG',T,[1e-4,1e-4]),0,0,2),
}
f=np.geomspace(1e4,3e9,61); ks=np.r_[0,np.geomspace(20,2e5,121)]
variants={
 'full (d_eff, Zst, exact shunt)':dict(height='eff',own='st'),
 'full, uniform shunt':dict(height='eff',own='st',shunt='even'),
 'no alpha, no thickness (a)':dict(alpha=False,shunt='even',rown='b',X='b'),
 'lift b as coded':dict(mid='P',shunt='even',rown='b',X='b'),
 'b + exact diag X':dict(mid='P',shunt='even'),
 'b, no thickness in D':dict(mid='none',shunt='even'),
 'b + all thickness in D only':dict(mid='all',shunt='even'),
}
qs=lambda k2,w: k2 > (3*w)**2*MU*EPS*4   # quasi-static part: k at least 3 times the wave number
print('largest relative error of the port impedance per mode, %; first over all k and f, second where k > 3 w sqrt(mu eps)')
print(f"{'stack':30s}"+''.join(f'{v[:26]:>28s}' for v in variants))
for name,(st,rail,p,q) in stacks.items():
    row=[]
    ex=np.array([[exact(st,2*np.pi*ff,k*k,p,q) for k in ks] for ff in f])
    for v,kw in variants.items():
        ap=np.array([[lift(st,2*np.pi*ff,k*k,p,q,rail,**kw) for k in ks] for ff in f])
        e=abs(ap-ex)/abs(ex)
        mask=np.array([[qs(k*k,2*np.pi*ff) for k in ks] for ff in f])
        row.append((100*e.max(),100*e[mask].max()))
    print(f'{name:30s}'+''.join(f'{a:14.2e}{b:14.2e}' for a,b in row))
