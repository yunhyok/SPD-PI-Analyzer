"""python research/lift/system/fine_cmp.py NAME N passes: the tree against the reference at pitch H/N, land LAND/N everywhere"""
from lib import *
from concurrent.futures import ThreadPoolExecutor
O=OUT+'fine/'
name,n,passes=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
d=np.load(f'{O}{name}_{n}.npz'); hz,r=d['hz'],d['z']; w=2*np.pi*hz
old=system.wires
def wires(lay,ref):
    g=old(lay,ref)
    for i in range(len(g.nodes)): g.drills.setdefault(i,40e-6/n)
    return g
system.wires=wires
def loop(z): return z[:,0,0]-z[:,0,1]**2/z[:,1,1]
s,c=make(Path(f'{O}{name}_{n}.spd'),3e9)
if passes>=0: print(name,'1/'+str(n),' MHz      ',' '.join(f'{h/1e6:7.1f}' for h in hz)); print('ref open ',' '.join(f'{abs(v)*1e3:8.2f}' for v in r[:,0,0])); print('ref closd',' '.join(f'{abs(v)*1e3:8.2f}' for v in loop(r)))
with ThreadPoolExecutor(3) as threads:
    def note(step,sys_,z,change):
        zz=np.array(list(threads.map(lambda f: sys_.solve(f,c.models)[0],hz))); zz=(zz+zz.transpose(0,2,1))/2
        e=lambda a,b: ' '.join(f'{100*abs(x-y)/abs(y):8.2f}' for x,y in zip(a,b))
        q=lambda z,k: (loop(z)[k].real*1e3,loop(z)[k].imag/w[k]*1e12)
        print(f'{step} {sys_.cells:7d} open {e(zz[:,0,0],r[:,0,0])}'); print(f'{"":9s} closd {e(loop(zz),loop(r))}  R {q(zz,0)[0]:.3f}({q(r,0)[0]:.3f}) L1M {q(zz,1)[1]:.1f}({q(r,1)[1]:.1f}) L100M {q(zz,3)[1]:.1f}({q(r,3)[1]:.1f})',flush=True)
    s.refine(hz,c.models,1e-5,max(passes,0),threads,note)
