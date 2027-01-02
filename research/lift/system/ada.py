"""python research/lift/system/ada.py NAME..: adaptive refinement pass by pass against the exact modal solution (env GROWTH, PASSES)"""
from lib import *
import own, time
from concurrent.futures import ThreadPoolExecutor
own.module('1'); import mk; from mk import meas
import pi_analyzer.adapt as A
passes=int(os.environ.get('PASSES',5))
for name in sys.argv[1:]:
    for k in '1,2,3,5,6,7,8'.split(','):
        m=own.module(k)
        if name in m.B: break
    if k=='3':
        import own3; d=np.load(R+'/lift/own/exact_pins.npz'); hz,r=own3.hz,d[name]
    else: hz,r=own.exact((k,name))
    path=Path(tempfile.mkdtemp())/'b.spd'; path.write_text(mk.spd(m.B[name]),encoding='ascii')
    s,c=make(path,hz[-1]); A.settled=lambda *a: False
    with ThreadPoolExecutor(3) as threads:
        def note(step,sys_,zz,change):
            z=np.array(list(threads.map(lambda f: s.solve(f,c.models)[0],hz)))
            z=(z+z.transpose(0,2,1))/2; m_=meas(z,r,hz); _,L,*_=meas(r,r,hz)[1] if len(meas(r,r,hz)[1])>2 else (0,meas(r,r,hz)[1][1])
            print(f'{name} pass {step} cells {s.cells:7d} {[len(q.faces) for q in s.meshes]} '+' '.join(f'{a:6.2f}/{p:5.1f}' for a,p in m_[0][:4])+' | '+' '.join(f'{a:6.2f}/{p:5.1f}' for a,p in m_[0][4:8])+f' R {m_[1][0]:.3f} L {m_[1][1]:.1f} exact {meas(r,r,hz)[1][0]:.3f} {L:.1f} change {change}',flush=True)
        s.refine(hz,c.models,1e-6,passes,threads,note)
