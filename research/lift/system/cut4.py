"""python research/lift/system/cut4.py CASE N passes: cut-outs of several GND sheets next to a port, reference at pitch H/N against a tree"""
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
def case(l2,l3,l4,gaps=(.1,.1,.1,.1,.1),plate=(21,24,28,26),near=True):
    b=make_stack('T G1 G2 G3 P G4',gaps,[((27*H,25*H),0,1)],[([(22*H,25*H)],(0,4))])
    b['sheets']=[(n,k,[ALL],[]) for n,k,_,_ in b['sheets']]
    b=recut(b,T=[('P',[bx(*plate)],[])],G1=[('G',*l2)],G2=[('G',*l3)],G3=[('G',*l4)])
    for x,y in STI+([(27*H,25*H)] if near else []):
        there=[k for k,l in ((1,l2),(2,l3),(3,l4)) if inside(l,x/H,y/H)]+[5]
        b['ties']+=[(x,y,i,j,LAND) for i,j in zip(there,there[1:])]
    return b
def inside(l,x,y):
    f=lambda bs: any(a<x*H<c and d<y*H<e for a,d,c,e in bs)
    return f(l[0]) and not f(l[1])
CASES={
 'full': lambda: case(([ALL],[]),([ALL],[]),([ALL],[])),
 'one': lambda: case(([ALL],[bx(14,14,25,26)]),([ALL],[]),([ALL],[])),
 'r1': lambda: case(([ALL],[bx(14,14,25,26)]),([ALL],[bx(14,14,26,40)]),([ALL],[bx(27,23,40,40)])),
 'two': lambda: case(([ALL],[bx(14,14,25,26)]),([ALL],[bx(14,14,25,26)]),([ALL],[])),
 'three': lambda: case(([ALL],[bx(14,14,25,26)]),([ALL],[bx(14,14,26,40)]),([ALL],[bx(14,14,25,26)])),
 'r1x': lambda: case(([ALL],[bx(8,12.2,25,25.6)]),([bx(25.6,13.2,60,50),bx(17.8,30.6,25.6,50),bx(0,0,8,50)],[]),([ALL],[bx(25.8,22.6,31.6,44.4)])),
 'r1y': lambda: case(([ALL],[bx(8,12.2,25,25.6)]),([bx(25.6,13.2,60,50),bx(17.8,30.6,25.6,50),bx(0,0,8,50)],[]),([ALL],[bx(25.6,22.6,31.6,44.4)])),
 'cross': lambda: case(([ALL],[bx(14,14,25,26)]),([ALL],[]),([ALL],[bx(27,23,40,40)])),
}
HZ=np.array([1e5,3e7,3e8])
name,n=sys.argv[1],int(sys.argv[2]); passes=int(sys.argv[3])
def tie(w,length,radius):
    u=np.sqrt(1j*w*MU*5.8e7*radius**2/4); return (length+18e-6)/(5.8e7*np.pi*radius**2)*u/np.tanh(u)
b=CASES[name](); b['ties']=[(x,y,i,j,r/n) for x,y,i,j,r in b['ties']]; b['via_radius']=LAND/n
f=OUT+f'fine/c4_{name}_{n}.npz'
if os.path.exists(f): r=np.load(f)['z']
else: t=time.time(); r=Model(b,H/n).solve(HZ,tie_z=tie); np.savez(f,z=r); print(f'reference {time.time()-t:.0f} s')
old=system.wires
def wires(lay,ref):
    g=old(lay,ref)
    for i in range(len(g.nodes)): g.drills.setdefault(i,40e-6/n)
    return g
system.wires=wires
p=Path(tempfile.mkdtemp())/'b.spd'; p.write_text(boards2.spd(b)); s,c=make(p,3e9); w=2*np.pi*HZ
L=r[:,0,0]; print(f'{name} 1/{n}: reference R {L[0].real*1e3:.3f} mOhm L {L[1].imag/w[1]*1e12:.1f} {L[2].imag/w[2]*1e12:.1f} pH   {len(s.ports)} ports {len(s.stack.pieces)} pieces')
A.settled=lambda *a: False
if os.environ.get('UNI'):
    base=system.spacing
    for div in map(float,os.environ['UNI'].split(',')):
        system.spacing=lambda l,f: base(l,f)/div
        s,c=make(p,3e9); q=np.array([s.solve(f,c.models)[0][0,0] for f in HZ])
        print(f'   h/{div} {s.cells:7d} {[len(m.faces) for m in s.meshes]} R {q[0].real*1e3:.3f} ({100*(q[0].real/L[0].real-1):+.2f} %)  L {q[1].imag/w[1]*1e12:.1f} ({100*(q[1].imag/L[1].imag-1):+.2f} %) {q[2].imag/w[2]*1e12:.1f} ({100*(q[2].imag/L[2].imag-1):+.2f} %)',flush=True)
    sys.exit()
with ThreadPoolExecutor(3) as threads:
    def note(step,sys_,z,change):
        zz=np.array([sys_.solve(f,c.models)[0] for f in HZ]); q=zz[:,0,0]
        print(f'   {step} {sys_.cells:7d} R {q[0].real*1e3:.3f} ({100*(q[0].real/L[0].real-1):+.2f} %)  L {q[1].imag/w[1]*1e12:.1f} ({100*(q[1].imag/L[1].imag-1):+.2f} %) {q[2].imag/w[2]*1e12:.1f} ({100*(q[2].imag/L[2].imag-1):+.2f} %) warnings {len(sys_.warnings)}',flush=True)
    s.refine(HZ,c.models,1e-6,passes,threads,note)
