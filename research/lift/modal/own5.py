"""Partial sheets against exact25d.py: rails side by side, a small rail, an upper GND sheet that covers half of the rail."""
from mk import *
import exact25d
S=STITCH12; T=18e-6; hz=np.geomspace(1e5,3e9,25)
def board(layers,gaps,sheets,ports,ties): return dict(layers=[(n,T) for n in layers],gaps=gaps,sheets=sheets,ports=ports,ties=[(x,y,a,b,LAND) for (x,y),a,b in ties],er=4.0,via_radius=LAND)
left=(0,0,98*H,HH); right=(102*H,0,W,HH); small=(30*H,30*H,90*H,90*H)
pl=[(40*H,45*H),(70*H,104*H)]; ps=[(40*H,45*H),(80*H,80*H)]
g=lambda k:("G",k,[FULL],[])
st=[(x,0,2) for x in S]
B={
 'side by side':board(['G1','PQ','G2'],[.1e-3]*2,[g(0),("P",1,[left],[]),("Q",1,[right],[]),g(2)],[(*pl[0],1,2),(*pl[1],1,2)],st),
 'side, P and Q':board(['G1','PQ','G2'],[.1e-3]*2,[g(0),("P",1,[left],[]),("Q",1,[right],[]),g(2)],[(*pl[0],1,2),(144*H,104*H,1,2)],st),
 'small rail':board(['G1','P','G2'],[.1e-3]*2,[g(0),("P",1,[small],[]),g(2)],[(*ps[0],1,2),(*ps[1],1,2)],st),
 'small rail .05-.2':board(['G1','P','G2'],[.05e-3,.2e-3],[g(0),("P",1,[small],[]),g(2)],[(*ps[0],1,2),(*ps[1],1,2)],st),
 'half upper GND':board(['G1','P','G2'],[.1e-3]*2,[("G",0,[(0,0,100*H,HH)],[]),("P",1,[FULL],[]),g(2)],[(*P1,1,2),(*P2,1,2)],[((25*H,25*H),0,2),((25*H,125*H),0,2),((75*H,25*H),0,2),((75*H,125*H),0,2)]),
}
B={k.replace(' ','_').replace(',',''):v for k,v in B.items()}
def ref(b,hz):
    import inspect
    m=exact25d.Model(b,H); return m.solve(hz)
if __name__=='__main__': print('median/P90 %: open 4 bands | closed 4 bands'); report(B,hz,'own5',ref=ref,trees={k:TREES[k] for k in ('v0.4.0','b')})
