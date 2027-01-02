"""python research/lift/system/grow.py SPD top passes: refinement of the tree, table per pass, no stop"""
from lib import *
import resource
from concurrent.futures import ThreadPoolExecutor
import pi_analyzer.adapt as A
path=Path(sys.argv[1]); top=float(sys.argv[2])*1e9; passes=int(sys.argv[3])
t=time.time(); s,c=make(path,top)
HZ=np.array([float(x) for x in os.environ.get('HZ','3e7,3e8').split(',')]); A.PROBES=tuple(HZ/HZ[-1]); A.settled=lambda *a: False
with ThreadPoolExecutor(int(os.environ.get('THREADS','2'))) as threads:
    def note(step,sys_,z,change):
        print(f'pass {step:2d} {time.time()-t:6.0f} s {sys_.cells:8d} cells {sys_.count} unknowns matched {sys_.matched}/{sys_.asked} beside {sys_.beside} change {change if change is None else round(change,5)} rss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024} MB  '+' '.join(f'{1e3*z[-1][p,p].imag:9.3f}' for p in range(min(8,len(z[-1]))))+'  R '+' '.join(f'{1e3*z[-1][p,p].real:7.3f}' for p in range(min(4,len(z[-1])))),flush=True)
    s.refine(HZ,c.models,1e-9,passes,threads,note)
