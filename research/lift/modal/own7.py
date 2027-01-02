"""Four GND sheets in the package: how far are v0.4.0 and lift b from the exact result (to compare with the fit of item 3)."""
from mk import *
S=STITCH12; hz=np.geomspace(1e5,3e9,41); tie=[(S,0,1),(S,1,3),(S,3,4)]
B={f'GGPGG_{"-".join(f"{x*1e3:g}" for x in g)}_{l}':column('GGPGG',list(g),[(P1,2,k),(P2,2,k)],tie) for g in ((.1e-3,)*4,(.1e-3,.1e-3,.9e-3,.1e-3),(.9e-3,.1e-3,.1e-3,.9e-3)) for k,l in ((1,'P-G2'),(0,'P-G1'))}
if __name__=='__main__': print('median/P90 %: open 4 bands | closed 4 bands'); report(B,hz,'own7',trees={k:TREES[k] for k in ('v0.4.0','b')})
