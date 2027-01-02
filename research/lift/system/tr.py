"""python research/lift/system/tr.py N W: a strip over openings and edges of the sheet below it, as copper (reference and tree) and as a trace (tree)"""
import os
from lib import *
sys.path[:0]=[R+'/ref25d']
from cases import H, LAND
from cases2 import stack as make_stack, recut
from exact2 import Model, MU
import boards2
NX,NY=60,50; ALL=(0,0,NX*H,NY*H)
def bx(x0,y0,x1,y1): return (x0*H,y0*H,x1*H,y1*H)
n,wide=int(sys.argv[1]),int(sys.argv[2]); gaps=(.1,.2)
STI=[(x*H,y*H) for x,y in ((6,6),(54,6),(6,44),(54,44),(20,10),(40,10),(20,40),(40,40))]
SHORT=(1.0,1e-6,1e-16)
def case(l2,ends=((12,25),(48,25))):
    (x0,y0),(x1,y1)=ends
    b=make_stack('T G1 G2',gaps,[((x0*H,y0*H),0,1)],[(STI,(1,2))],parts=[])
    b['sheets']=[(k_,k,[ALL],[]) for k_,k,_,_ in b['sheets']]
    b=recut(b,T=[('P',[bx(min(x0,x1)-1,min(y0,y1)-wide/2,max(x0,x1)+1,max(y0,y1)+wide/2)],[])],G1=[('G',*l2)])
    def there(x,y): return any(a<x*H<c and d<y*H<e for a,d,c,e in l2[0]) and not any(a<x*H<c and d<y*H<e for a,d,c,e in l2[1])
    b['ports']=[(x0*H,y0*H,0,1 if there(x0,y0) else 2)]
    b['parts']=[(x1*H,y1*H,0,1 if there(x1,y1) else 2,SHORT)]
    b['ties']=[t for t in b['ties'] if there(t[0]/H,t[1]/H)]
    return b
CASES={'full':([ALL],[]),'slot':([ALL],[bx(29,10,31,40)]),'slot2':([ALL],[bx(28,18,32,40)]),'wide':([ALL],[bx(20,15,40,35)]),'edge':([bx(0,0,30,50)],[]),'end':([bx(0,0,44,50)],[]),'two':([bx(0,0,24,50),bx(36,0,60,50)],[]),'shifted':([ALL],[bx(25,8,33,26)])}
HZ=np.array([1e5,3e7,3e8]); w=2*np.pi*HZ
def tie(w,length,radius):
    u=np.sqrt(1j*w*MU*5.8e7*radius**2/4); return (length+18e-6)/(5.8e7*np.pi*radius**2)*u/np.tanh(u)
old=system.wires
def wires(lay,ref):
    g=old(lay,ref)
    for i in range(len(g.nodes)): g.drills.setdefault(i,40e-6/n)
    return g
system.wires=wires
def trace(text,width):
    """the strip of layer 0 as a trace between the nodes of the port and of the part"""
    import re
    rows=text.split('\n'); i=next(k for k,r in enumerate(rows) if r.startswith('.Shape S0')); j=next(k for k in range(i,len(rows)) if rows[k]=='.EndShape'); del rows[i:j+1]
    rows=[r.replace(' Shape = S0','') for r in rows]
    nodes=[r.split()[0] for r in rows if r.startswith('Node') and 'Signal$T' in r]; k=max(i for i,r in enumerate(rows) if r.startswith('Node'))
    rows.insert(k+1,f'Trace1::P StartingNode = {nodes[0]} EndingNode = {nodes[-1]} Width = {width*1e3:.5f}mm'); return '\n'.join(rows)
def run(text):
    p=Path(tempfile.mkdtemp())/'b.spd'; p.write_text(text); s,c=make(p,3e9); return np.array([s.solve(f,c.models)[0][0,0] for f in HZ]),s
base={}
for name,l2 in CASES.items():
    b=case(l2); b['ties']=[(x,y,i,j,r/n) for x,y,i,j,r in b['ties']]; b['via_radius']=LAND/n
    f=OUT+f'fine/tr_{name}_{n}_{wide}.npz'
    if os.path.exists(f): r=np.load(f)['z']
    else: r=Model(b,H/n).solve(HZ,tie_z=tie)[:,0,0]; np.savez(f,z=r)
    strip,_=run(boards2.spd(b)); wire,s=run(trace(boards2.spd(b),wide*H))
    L=[z.imag/w*1e12 for z in (r,strip,wire)]; base.setdefault('L',L); more=[a-b0 for a,b0 in zip(L,base['L'])]
    print(f'{name:8s} L pH at 300 MHz: reference {L[0][2]:7.1f} strip {L[1][2]:7.1f} ({100*(L[1][2]/L[0][2]-1):+.2f} %) trace {L[2][2]:7.1f} | more than full: {more[0][2]:6.1f} {more[1][2]:6.1f} {more[2][2]:6.1f} | 30 MHz {more[0][1]:6.1f} {more[1][1]:6.1f} {more[2][1]:6.1f} | L 100 kHz {L[0][0]:.1f} {L[1][0]:.1f} {L[2][0]:.1f} | R 100 kHz {r[0].real*1e3:.3f} {strip[0].real*1e3:.3f} {wire[0].real*1e3:.3f} beside {s.beside} {s.warnings or ""}',flush=True)
