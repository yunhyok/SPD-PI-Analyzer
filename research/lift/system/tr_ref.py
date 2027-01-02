"""strip of tr.py with refinement: python research/lift/system/tr_ref.py N W CASE passes"""
from lib import *; args=sys.argv[:]; src=open(R+'/lift/system/tr.py').read().split("base={}")[0]; exec(src)
from concurrent.futures import ThreadPoolExecutor
import pi_analyzer.adapt as A
name,passes=args[3],int(args[4]); b=case(CASES[name]); b['ties']=[(x,y,i,j,r/n) for x,y,i,j,r in b['ties']]; b['via_radius']=LAND/n
for k in (n,2*n):
    f=OUT+f'fine/trq_{name}_{n}_{k}_{wide}.npz'
    if k==n: r=Model(b,H/n).solve(HZ,tie_z=tie)[:,0,0]
p=Path(tempfile.mkdtemp())/'b.spd'; p.write_text(boards2.spd(b)); s,c=make(p,3e9); A.settled=lambda *a: False
print('reference L',np.round(r.imag/w*1e12,1),'R',np.round(r.real*1e3,3))
with ThreadPoolExecutor(3) as threads:
    def note(step,sys_,z,change):
        q=np.array([sys_.solve(f,c.models)[0][0,0] for f in HZ]); print('  ',step,sys_.cells,'L',np.round(q.imag/w*1e12,1),'R',np.round(q.real*1e3,3),[len(m.faces) for m in sys_.meshes],flush=True)
    s.refine(HZ,c.models,1e-6,passes,threads,note)
