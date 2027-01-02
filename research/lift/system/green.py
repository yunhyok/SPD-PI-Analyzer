"""python research/lift/system/green.py NAME PASSES: self term of the lands of every sheet as a plain resistive sheet (squares), start mesh, adaptive passes, uniform"""
from lib import *
import own
from scipy import sparse
from scipy.sparse.linalg import splu
from concurrent.futures import ThreadPoolExecutor
own.module('1'); import mk
import pi_analyzer.adapt as A
name,passes=sys.argv[1],int(sys.argv[2])
for k in '1,2,5,6,7,8'.split(','):
    m=own.module(k)
    if name in m.B: break
hz,r=own.exact((k,name))
path=Path(tempfile.mkdtemp())/'b.spd'; path.write_text(mk.spd(m.B[name]),encoding='ascii')
def exact(xy,w,h,a):
    """Neumann rectangle with the origin at a corner, unit current at a ring of radius a, taken out uniformly: mean over the ring"""
    # images by Ewald-free double sum in one direction: cosh series
    x,y=xy
    # G = sum over n of cos terms; use fast converging 1D series in x with y closed form
    N=200000; n=np.arange(1,N); kn=n*np.pi/w
    # g_n(y,y) = cosh(k y) cosh(k (h-y)) / (k sinh(k h)) ; ring mean: subtract the free line source with J0/K0 handled by images
    e=lambda q: np.exp(-np.minimum(q,700))
    g=(1+e(2*kn*y))*(1+e(2*kn*(h-y)))/(2*kn*(1-e(2*kn*h)))
    # free-space part 1/(2k): sum 2/w cos^2(k x)/(2k) = (1/(2 pi)) sum (1+cos 2kx)/n -> handle analytically with ring radius a
    smooth=(2/w*np.cos(kn*x)**2*(g-1/(2*kn))).sum()
    zero=((h-y)**2+y**2)/(2*w*h)-h/(6*w)   # n=0: -(mean) with uniform sink
    # log part: points at distance s along x: -(1/(2pi)) [ln(2 sin(pi s/(2w)))+ln(2 sin(pi (2x)/(2w)))], s->a (ring mean = ln a)
    log=-(np.log(np.pi*a/w)+np.log(2*np.sin(np.pi*x/w)))/(2*np.pi)
    return smooth+zero+log
def selfs(s,p):
    q=s.meshes[p]; n=len(q.points); a,b,w,well=q.extra
    i=np.r_[np.roll(q.faces,-1,axis=1).ravel(),a]; j=np.r_[np.roll(q.faces,1,axis=1).ravel(),b]; v=np.r_[q.cot.ravel(),w]
    i,j=q.same[i],q.same[j]
    K=sparse.coo_matrix((np.r_[v,v,-v,-v],(np.r_[i,j,i,j],np.r_[i,j,j,i])),shape=(n,n)).tocsr()
    area=np.bincount(q.same[q.faces.ravel()],np.repeat(q.areas,3)/3,n); area/=area.sum()
    keep=np.flatnonzero(np.bincount(q.same,minlength=n)>0); keep=keep[keep!=q.same[0]]
    lu=splu(K[keep][:,keep].tocsc()); out=[]
    for t,pin in enumerate(q.pins):
        f=-area.copy(); f[q.same[pin]]+=1; u=np.zeros(n); u[keep]=lu.solve(f[keep]); u-=area@u
        out.append(u[q.same[pin]]+q.squares[t])
    return np.array(out)
s,c=make(path,hz[-1]); A.settled=lambda *a: False; kept={}
old=s.assemble
def keep(seeds):
    kept.clear(); kept.update({p:v.copy() for p,v in seeds.items()}); old(seeds)
s.assemble=keep
def table(label,s):
    for p,q in enumerate(s.meshes):
        x0,y0=q.points.min(0); w,h=q.points.max(0)-q.points.min(0)
        e=np.array([exact(q.points[pin]-(x0,y0),w,h,40e-6) for pin in q.pins]); g=selfs(s,p)
        print(f'{label:8s} sheet {p} {len(q.faces):6d} cells; self term minus exact, in squares: '+' '.join(f'{d:+.4f}' for d in (g-e)[:10]),' of ',' '.join(f'{d:.3f}' for d in e[:3]),flush=True)
table('start',s)
with ThreadPoolExecutor(3) as threads:
    s.refine(hz,c.models,1e-6,passes,threads,lambda step,sys_,z,ch: table(f'pass {step}',s) if step else None)
base=system.spacing
for d in (2,4):
    system.spacing=lambda l,f: base(l,f)/d
    t,_=make(path,hz[-1]); table(f'h/{d}',t)
