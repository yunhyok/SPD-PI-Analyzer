"""python research/lift/system/cuts.py CASE N: one or two channels, reference at pitch H/N against the tree; two frequencies"""
import os
from lib import *
sys.path[:0]=[R+'/ref25d']
from concurrent.futures import ThreadPoolExecutor
from cases3 import board as make_board, box, MORE, DENSE, STITCH12
from cases import H, LAND
from exact2 import Model, MU
import boards2
CASES={'v1':([box(100,0,2,150)],STITCH12),'v1m':([box(100,0,2,150)],MORE),'v1w':([box(100,0,10,150)],STITCH12),'h1':([box(0,70,200,2)],STITCH12),'x':([box(100,0,2,150),box(0,70,200,2)],STITCH12),
 'v4':([box(x,0,2,150) for x in (50,100,110,150)],MORE),'v2':([box(x,0,2,150) for x in (100,110)],MORE),'v2d':([box(x,0,2,150) for x in (100,110)],DENSE), 'v0':([],STITCH12)}
HZ=np.array([1e5,3e7,1e8])
name,n=sys.argv[1],int(sys.argv[2]); passes=int(sys.argv[3]) if len(sys.argv)>3 else 3
def tie(w,length,radius):
    u=np.sqrt(1j*w*MU*5.8e7*radius**2/4); return (length+18e-6)/(5.8e7*np.pi*radius**2)*u/np.tanh(u)
b=make_board(*CASES[name]); b['ties']=[(x,y,i,j,r/n) for x,y,i,j,r in b['ties']]; b['via_radius']=LAND/n
f=OUT+f'fine/cut_{name}_{n}.npz'
if os.path.exists(f): r=np.load(f)['z']
else: r=Model(b,H/n).solve(HZ,tie_z=tie); np.savez(f,z=r)
old=system.wires
def wires(lay,ref):
    g=old(lay,ref)
    for i in range(len(g.nodes)): g.drills.setdefault(i,40e-6/n)
    return g
system.wires=wires
p=Path(tempfile.mkdtemp())/'b.spd'; p.write_text(boards2.spd(b)); s,c=make(p,3e9); w=2*np.pi*HZ
loop=lambda z: z[:,0,0]-z[:,0,1]**2/z[:,1,1]
L=loop(r); print(f'{name} 1/{n}: reference R {L[0].real*1e3:.3f} mOhm L {L[1].imag/w[1]*1e12:.1f} {L[2].imag/w[2]*1e12:.1f} pH')
if os.environ.get('UNI'):
    base=system.spacing
    for div in map(float,os.environ['UNI'].split(',')):
        system.spacing=lambda l,f: base(l,f)/div
        s,c=make(p,3e9); zz=np.array([s.solve(f,c.models)[0] for f in HZ]); q=loop((zz+zz.transpose(0,2,1))/2)
        print(f'   h/{div} {s.cells:7d} R {q[0].real*1e3:.3f} ({100*(q[0].real/L[0].real-1):+.2f} %)  L {q[1].imag/w[1]*1e12:.1f} ({100*(q[1].imag/L[1].imag-1):+.2f} %) {q[2].imag/w[2]*1e12:.1f} ({100*(q[2].imag/L[2].imag-1):+.2f} %)',flush=True)
    sys.exit()
with ThreadPoolExecutor(3) as threads:
    def note(step,sys_,z,change):
        zz=np.array([sys_.solve(f,c.models)[0] for f in HZ]); q=loop((zz+zz.transpose(0,2,1))/2)
        print(f'   {step} {sys_.cells:7d} R {q[0].real*1e3:.3f} ({100*(q[0].real/L[0].real-1):+.2f} %)  L {q[1].imag/w[1]*1e12:.1f} ({100*(q[1].imag/L[1].imag-1):+.2f} %) {q[2].imag/w[2]*1e12:.1f} ({100*(q[2].imag/L[2].imag-1):+.2f} %)',flush=True)
    s.refine(HZ,c.models,1e-6,passes,threads,note)
