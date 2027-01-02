"""python research/lift/system/run.py TREE SPD top mesh points threads OUT: one whole analysis as the program does it, with time and memory"""
import sys,os,time; os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'; sys.path.insert(0,sys.argv[1])
import numpy as np, resource
from pathlib import Path
from pi_analyzer.api import analyze
if __name__=='__main__':
    spd,top,mesh,n,T,out=Path(sys.argv[2]),float(sys.argv[3])*1e9,sys.argv[4],int(sys.argv[5]),int(sys.argv[6]),sys.argv[7]; log=[]
    t=time.time(); c=time.process_time(); r=analyze(spd,np.geomspace(1e3,top,n),backend='cpu',workers=T,mesh=mesh,progress=lambda p,s: log.append((time.time()-t,p,s))); w=time.time()-t
    np.savez(out,hz=r.frequencies,z=r.z,seconds=w); low=np.linalg.eigvalsh((r.z.real+r.z.real.transpose(0,2,1))/2)[:,0].min()
    print(f'== {spd.stem} {mesh} {n} points {T} threads: {w:.1f} s, cpu {time.process_time()-c:.1f} s, peak {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f} MiB, least eigenvalue of Re Z {low:.2e}'); print('   '+'\n   '.join(r.details)); print('   ! '+'\n   ! '.join(r.warnings))
    if os.environ.get('LOG'): print('\n'.join(f'   {a:7.1f} {p:3d} {s}' for a,p,s in log))
