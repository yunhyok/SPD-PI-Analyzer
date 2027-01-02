"""Which GND sheet is `g` of item 1: G1/G2/P/G3, power pin passes G1 and G2. Ports P-G1 from the top."""
from pins import *
V={'pin where it is (as b)':dict(mode='b'),'item 1, g = last GND passed (G2)':dict(mode='item1',g=1),'item 1, g = sheet of the pin (G1)':dict(mode='item1',g=0),'same + missing terms':dict(mode='item1+',g=0)}
d=[.1e-3]*3; st=Stack('GGPG',18e-6,d); S2=[(x,y) for x,y in S]
for k in (0,4):
    ties=[(x,y,a,b,LAND) for a,b in ((0,1),(1,3)) for x,y in S2]
    show(f'G1/G2/P/G3 0.1 x3, pins {k*H*1e3:.2f} mm apart, 12 stitching vias',st,[(P1,q(P1,k)),(P2,q(P2,k))],ties,2,V)
    if k:
        ties=ties+[(*q(p,k),a,b,LAND) for p in (P1,P2) for a,b in ((0,1),(1,3))]
        show(f'  same with a GND via at each GND pin',st,[(P1,q(P1,k)),(P2,q(P2,k))],ties,2,V)
