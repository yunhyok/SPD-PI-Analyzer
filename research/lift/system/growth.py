"""python research/lift/system/growth.py SPD top passes [threads]: GROWTH from the environment. Refinement without a stop: cells, time so far, change, and the
impedance at all probes of every pass, stored for growth_table.py"""
from lib import *
from concurrent.futures import ThreadPoolExecutor
import pi_analyzer.adapt as A
path=Path(sys.argv[1]); top=float(sys.argv[2])*1e9; passes=int(sys.argv[3]); T=int(sys.argv[4]) if len(sys.argv)>4 else 4; g=os.environ.get('GROWTH','0.25')
most=int(os.environ.get('MOST','900000'))
t=time.time(); s,c=make(path,top); A.settled=lambda *a: False; rows=[]
class Stop(Exception): pass
with ThreadPoolExecutor(T) as th:
    s.several=th.map; old=s.solve; zs=[]
    def keep(f,m,fields=False):
        r=old(f,m,fields); zs.append((f,r[0])); return r
    s.solve=keep
    def note(step,change):
        z=dict(zs); zs.clear(); rows.append((s.cells,s.count,time.time()-t,change or 0,np.array([z[f] for f in sorted(z)])))
        print(f'{path.stem} g {g} pass {step} {time.time()-t:6.1f} s {s.cells:8d} cells {s.count:7d} unknowns change {change if change is None else round(100*change,3)} %',flush=True)
        if s.cells>most: raise Stop
    try: s.refine(np.geomspace(1e3,top,593),c.models,1e-9,passes,lambda f,x: th.map(f,x),note)
    except Stop: pass
np.savez(OUT+f'growth_{path.stem}_{g}.npz',cells=[r[0] for r in rows],unknowns=[r[1] for r in rows],seconds=[r[2] for r in rows],change=[r[3] for r in rows],z=np.array([r[4] for r in rows]))
