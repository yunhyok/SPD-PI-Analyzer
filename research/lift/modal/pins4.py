"""Pins apart: the GND sheet under the pins carries no inductance (X = 0) and the other one all of it (X = mu D), sources as in prototype b."""
from pins import *
V={'b: X = D/2, D/2':dict(mode='b'),'b: X = 0, D':dict(mode='b',X=lambda D:[0,D[0]]),'  + (Zss - Zst) S':dict(mode='item1+',X=lambda D:[0,D[0]])}
V3={'b: X = D1, 0, D2':dict(mode='b'),'b: X = 0, D1, D1 + D2':dict(mode='b',X=lambda D:[0,D[0],D[0]+D[1]])}
k=4; P=[(P1,q(P1,k)),(P2,q(P2,k))]
for d in ([.1e-3,.1e-3],[.1e-3,1.1e-3],[1.1e-3,.1e-3]):
    st=Stack('GPG',18e-6,d); ties=[(x,y,0,2,LAND) for x,y in S]
    show(f'G/P/G {d[0]*1e3:g}/{d[1]*1e3:g} mm, pins 0.81 mm apart, 12 stitching vias',st,P,ties,1,V)
    show('  same with a GND via at each GND pin',st,P,ties+[(*q(p,k),0,2,LAND) for p in (P1,P2)],1,V)
