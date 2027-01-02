"""Mixed dielectrics and thick copper, full sheets."""
from mk import *
S=STITCH12; hz=np.geomspace(1e5,3e9,61)
two=lambda gaps,er,t,g,nets='GPG': column(nets,gaps,[(P1,1,g),(P2,1,g)],[(S,0,2)],t=t,er=er)
B={
 'er4-10 .1-.1 P-G1':two([.1e-3]*2,[4,10],18e-6,0),
 'er4-10 .1-.1 P-G2':two([.1e-3]*2,[4,10],18e-6,2),
 'er3-4.5 .1-.1 P-G1':two([.1e-3]*2,[3,4.5],18e-6,0),
 'er20-4 .02-.2 P-G1':two([.02e-3,.2e-3],[20,4],18e-6,0),
 't70 .1-.1':two([.1e-3]*2,4.0,70e-6,2),
 't35 .05-.05':two([.05e-3]*2,4.0,35e-6,2),
 't35 .05-.2 P-G1':two([.05e-3,.2e-3],4.0,35e-6,0),
 't35 .05-.2 P-G2':two([.05e-3,.2e-3],4.0,35e-6,2),
}
B={k.replace(' ','_'):v for k,v in B.items()}
if __name__=='__main__': print('median/P90 %: open 4 bands | closed 4 bands'); report(B,hz,'own6',trees={k:TREES[k] for k in ('v0.4.0','b')})
