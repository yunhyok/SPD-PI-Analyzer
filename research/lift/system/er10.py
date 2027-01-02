"""python research/lift/system/er10.py NAME passes: refinement of a reference board against the exact values at the probes"""
from lib import *
import pi_analyzer.adapt as A
p=Path(f'{OUT}b87/{sys.argv[1]}.spd'); d=np.load(p.with_suffix('.npz')); hz,ref=d['hz'],d['z']; s,c=make(p,hz[-1]); A.settled=lambda *a: False
probes=sorted({hz[np.argmin(abs(hz-f))] for f in hz[-1]*np.array(A.PROBES)}); at=[int(np.flatnonzero(hz==f)[0]) for f in probes]; zs={}; old=s.solve
def keep(f,m,fields=False):
    r=old(f,m,fields); zs[f]=r[0]; return r
s.solve=keep; n=np.linalg.norm
print('probes MHz',[round(f/1e6) for f in probes],'|Z| ',[round(float(abs(ref[i]).max()),3) for i in at])
def note(step,change):
    e=[100*n(zs[f]-ref[i])/n(ref[i]) for f,i in zip(probes,at)]
    # the shift in frequency that explains the difference
    sh=[]
    for f,i in zip(probes,at):
        slope=(ref[min(i+1,len(hz)-1)]-ref[i-1])/np.log(hz[min(i+1,len(hz)-1)]/hz[i-1]); q=zs[f]-ref[i]; k=np.vdot(slope,q).real/np.vdot(slope,slope).real; sh.append((100*k,100*n(q-k*slope)/n(ref[i])))
    print(f'pass {step} {s.cells} cells change {change and round(100*change,2)}  error % '+' '.join(f'{x:6.2f}' for x in e)+'   shift % and rest % '+' '.join(f'{a:+.3f}/{b:.2f}' for a,b in sh),flush=True)
s.refine(hz,c.models,1e-9,int(sys.argv[2]),map,note)
