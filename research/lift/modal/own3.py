"""Ports whose GND pin stands beside the power pin; reference = pins.solve (exact, exterior face of the top GND sheet, no height outside)."""
from mk import *
import pins
hz=np.geomspace(1e5,3e9,61); S=STITCH12; q=pins.q
def B_(nets,gaps,k,near,rail):
    gnd=[i for i,c in enumerate(nets) if c=='G']; S2=[(x,y) for x,y in S]+([q(P1,k),q(P2,k)] if near else [])
    b=column(nets,gaps,[(P1,rail,0),(P2,rail,0)],[(S2,a,c) for a,c in zip(gnd[:-1],gnd[1:])]); b['pins']=[q(P1,k),q(P2,k)]; b['rail']=rail; return b
B={f'{n}{"v" if near else ""}':B_(nets,gaps,4,near,rail) for near in (0,1) for n,nets,gaps,rail in (('GPG .1/.1','GPG',[.1e-3]*2,1),('GPG .1/1.1','GPG',[.1e-3,1.1e-3],1),('GPG 1.1/.1','GPG',[1.1e-3,.1e-3],1))}
B={k.replace(' ','_').replace('/','-'):v for k,v in B.items()}
def ref(b,hz):
    st=Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps']); return pins.solve(st,hz,[(p[:2],p2) for p,p2 in zip(b['ports'],b['pins'])],b['ties'],'exact',b['rail'])
if __name__=='__main__': print('pins 0.81 mm apart; v = a GND via at each GND pin. median/P90 %: open 4 bands | closed 4 bands'); report(B,hz,'own3',ref=ref,trees={k:TREES[k] for k in ('v0.4.0','b')})
