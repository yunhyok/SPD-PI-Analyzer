"""python research/lift/system/passes.py TREE DIR [NAME ..]: passes, changes, cells and warnings of every board in a folder (4 processes, adaptive unless MESH)"""
import sys,os,time; os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'; sys.path.insert(0,sys.argv[1]); sys.dont_write_bytecode=True
from pathlib import Path; import numpy as np; from concurrent.futures import ProcessPoolExecutor
def one(p):
    from pi_analyzer import api
    log=[]
    try: from pi_analyzer import system; old=system.System.refine
    except ImportError:   # v0.4.0
        t=time.time(); hz=np.load(p.with_suffix('.npz'))['hz']; r=api.analyze(p,hz,backend='cpu',workers=1,mesh=os.environ.get('MESH','adaptive')); np.savez(f"{os.environ['OUT']}/{p.stem}.npz",hz=r.frequencies,z=r.z); return p.stem,f'{time.time()-t:5.1f} s'+('  LIMIT' if any('한도' in w for w in r.warnings) else '')
    def refine(self,*a):
        note=a[-1]
        def keep(step,change): log.append((self.cells,change)); note(step,change)
        old(self,*a[:-1],keep)
    system.System.refine=refine; t=time.time(); hz=np.load(p.with_suffix('.npz'))['hz']
    try: r=api.analyze(p,hz,backend='cpu',workers=1,mesh=os.environ.get('MESH','adaptive'))
    except Exception as e: return p.stem,f'{type(e).__name__} {e}'
    finally: system.System.refine=old
    out=os.environ.get('OUT'); 
    if out: np.savez(f'{out}/{p.stem}.npz',hz=r.frequencies,z=r.z)
    return p.stem,f'{time.time()-t:5.1f} s passes {len(log)-1} cells '+' '.join(f'{c}' for c,_ in log)+' changes % '+' '.join('-' if c is None else f'{100*c:.2f}' for _,c in log)+('  LIMIT' if any('한도' in w for w in r.warnings) else '')
if __name__=='__main__':
    todo=sorted(Path(sys.argv[2]).glob('*.spd')); todo=[p for p in todo if not sys.argv[3:] or p.stem in sys.argv[3:]]
    with ProcessPoolExecutor(4) as pool:
        for n,line in pool.map(one,todo): print(f'{n:22s} {line}',flush=True)
