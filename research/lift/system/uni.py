"""python research/lift/system/uni.py NAME: uniform refinement (spacing/1,2,4,8) against the exact modal solution"""
from lib import *
import own, time
from concurrent.futures import ThreadPoolExecutor
own.module('1'); import mk; from mk import meas
import pi_analyzer.system as S
for name in sys.argv[1:]:
    for k in '1,2,3,5,6,7,8'.split(','):
        m=own.module(k)
        if name in m.B: break
    if k=='3':
        import own3; d=np.load(R+'/lift/own/exact_pins.npz'); hz,r=own3.hz,d[name]
    else: hz,r=own.exact((k,name))
    path=Path(tempfile.mkdtemp())/'b.spd'; path.write_text(mk.spd(m.B[name]),encoding='ascii')
    base=S.spacing if not hasattr(S,'_base') else S._base; S._base=base
    for div in (1,2,4,8):
        S.spacing=lambda l,f,div=div: base(l,f)/div
        t0=time.time(); s,c=make(path,hz[-1])
        with ThreadPoolExecutor(3) as threads: z=np.array(list(threads.map(lambda f: s.solve(f,c.models)[0],hz)))
        z=(z+z.transpose(0,2,1))/2; m_=meas(z,r,hz)
        print(f'{name} h/{div} cells {s.cells:7d} '+' '.join(f'{a:6.2f}/{p:5.1f}' for a,p in m_[0][:4])+' | '+' '.join(f'{a:6.2f}/{p:5.1f}' for a,p in m_[0][4:8])+f' R {m_[1][0]:.3f} L {m_[1][1]:.1f} {time.time()-t0:.1f} s',flush=True)
