"""python one_all.py TREE OUT SET [NAME ..]: boards of SET (refs3, all33) solved exactly as one system at every frequency of the reference"""
import os,sys,tempfile,time
os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("OMP_NUM_THREADS","1"); sys.dont_write_bytecode=True
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
TREE,OUT,SET=os.path.abspath(sys.argv[1]),os.path.abspath(sys.argv[2]),sys.argv[3]
S=str(Path(__file__).resolve().parent); R=str(Path(S).parent)
sys.path[:0]=[TREE,S,R,R+"/refs2",R+"/../multilayer"]
def boards():
    if SET=="refs3":
        from cases3 import TODO3
        return {n:(TODO3[n],lambda n=n: np.load(f"{S}/ref/ref_{n}.npz")["hz"]) for n in TODO3 if os.path.exists(f"{S}/ref/ref_{n}.npz")}
    import all33
    return {n:((lambda n=n: all33.board(n)),(lambda n=n: all33.ref(n)[0])) for n in [*all33.OLD,*all33.TODO2]}
def one(name):
    import boards2, whole, one as mono
    make,hz=boards()[name]; hz=hz(); p=Path(tempfile.mkdtemp())/"b.spd"; p.write_text(boards2.spd(make())); t=time.time()
    whole.say=mono.say=lambda *a:None
    try:
        w=whole.Whole(p,hz,os.environ.get("MESH","adaptive")); s=mono.System(w); z=np.array([s.solve(f,False)[0] for f in hz])
    except Exception as e:
        import traceback; traceback.print_exc(); return f"{name}: {type(e).__name__} {e}"[:300]
    np.savez(f"{OUT}/{name}.npz",hz=hz,z=z,seconds=time.time()-t); return f"{name} {time.time()-t:.1f} s n {w.size} modes {sum(len(m) for m in w.modes)}"
if __name__=="__main__":
    os.makedirs(OUT,exist_ok=True)
    with ProcessPoolExecutor(int(os.environ.get("PROCS",3))) as pool:
        for line in pool.map(one,sys.argv[4:] or list(boards())): print(line,flush=True)
