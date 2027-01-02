"""python research/lift/system/seam3.py CASE N passes: three sheets, strip T over a cut-out of G1, short to G2 behind it: closed loop L at 30 and 300 MHz"""
import os
from lib import *
sys.path[:0]=[R+'/ref25d']
from concurrent.futures import ThreadPoolExecutor
from cases import H, LAND
from cases2 import stack as make_stack, recut
from exact2 import Model, MU
import boards2, pi_analyzer.adapt as A
NX,NY=60,50; ALL=(0,0,NX*H,NY*H)
def bx(x0,y0,x1,y1): return (x0*H,y0*H,x1*H,y1*H)
STI=[(x*H,y*H) for x,y in ((6,6),(54,6),(6,44),(54,44),(40,8),(10,30))]
def case(l2,plate=(21,24,28,26),near=True,short=(22,25),port=(27,25)):
    b=make_stack('T G1 G2',(.1,.1),[((port[0]*H,port[1]*H),0,1)],[],parts=[])
    b['sheets']=[(n,k,[ALL],[]) for n,k,_,_ in b['sheets']]
    b=recut(b,T=[('P',[bx(*plate)],[])],G1=[('G',*l2)])
    there=lambda x,y: any(a<x<c and d<y<e for a,d,c,e in l2[0]) and not any(a<x<c and d<y<e for a,d,c,e in l2[1])
    b['ties']=[(x,y,1,2,LAND) for x,y in STI+([(port[0]*H,port[1]*H)] if near is True else [] if not near else [(near[0]*H,near[1]*H)])]
    b['parts']=[(short[0]*H,short[1]*H,0,1 if there(short[0]*H,short[1]*H) else 2,(1.0,1e-6,1e-16))]
    return b
CASES={
 'full': lambda: case(([ALL],[])),
 'corner': lambda: case(([ALL],[bx(14,14,25,26)])),
 'long': lambda: case(([ALL],[bx(14,10,25,40)])),
 'longfar': lambda: case(([ALL],[bx(14,10,25,40)]),near=(35,25)),
 'longwide': lambda: case(([ALL],[bx(14,10,25,40)]),plate=(15,15,34,35),near=(40,25)),
 'nonear': lambda: case(([ALL],[bx(14,10,25,40)]),near=False),
 'fullfar': lambda: case(([ALL],[]),near=(35,25)),
}
HZ=np.array([1e5,3e7,3e8])
name,n=sys.argv[1],int(sys.argv[2]); passes=int(sys.argv[3])
def tie(w,length,radius):
    u=np.sqrt(1j*w*MU*5.8e7*radius**2/4); return (length+18e-6)/(5.8e7*np.pi*radius**2)*u/np.tanh(u)
b=CASES[name](); b['ties']=[(x,y,i,j,r/n) for x,y,i,j,r in b['ties']]; b['via_radius']=LAND/n
f=OUT+f'fine/s3_{name}_{n}.npz'
if os.path.exists(f): r=np.load(f)['z']
else: r=Model(b,H/n).solve(HZ,tie_z=tie); np.savez(f,z=r)
old=system.wires
def wires(lay,ref):
    g=old(lay,ref)
    for i in range(len(g.nodes)): g.drills.setdefault(i,40e-6/n)
    return g
system.wires=wires
p=Path(tempfile.mkdtemp())/'b.spd'; p.write_text(boards2.spd(b)); s,c=make(p,3e9); w=2*np.pi*HZ
L=r[:,0,0]; out=[f'{name:8s} 1/{n}: reference R {L[0].real*1e3:.3f} mOhm L {L[1].imag/w[1]*1e12:.1f} {L[2].imag/w[2]*1e12:.1f} pH |']
A.settled=lambda *a: False
with ThreadPoolExecutor(3) as threads:
    def note(step,sys_,z,change):
        q=np.array([sys_.solve(f,c.models)[0][0,0] for f in HZ])
        if step in(0,passes): out.append(f'pass {step} {sys_.cells} R {100*(q[0].real/L[0].real-1):+.2f} % L {100*(q[1].imag/L[1].imag-1):+.2f} % {q[2].imag/w[2]*1e12:.1f} ({100*(q[2].imag/L[2].imag-1):+.2f} %)')
    s.refine(HZ,c.models,1e-6,passes,threads,note)
print(*out,flush=True)
