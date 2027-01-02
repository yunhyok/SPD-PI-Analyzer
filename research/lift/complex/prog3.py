"""python prog3.py TREE OUT [NAME ..]      env SET=module.NAME=value;..      python prog3.py table OUT [OUT ..]"""
import os, sys, tempfile, time, importlib
os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("OMP_NUM_THREADS","1"); sys.dont_write_bytecode=True
import numpy as np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from cases3 import TODO3
import boards2, bench2
HERE=os.path.dirname(os.path.abspath(__file__))
def one(a):
    tree,out,name=a
    sys.path.insert(0,tree)
    from pi_analyzer.api import analyze
    for s in filter(None,os.environ.get("SET","").split(";")):
        where,value=s.split("="); mod,const=where.rsplit(".",1); setattr(importlib.import_module("pi_analyzer."+mod),const,float(value) if "." in value or "e" in value else int(value))
    hz=np.load(f"{HERE}/ref/ref_{name}.npz")["hz"]; p=Path(tempfile.mkdtemp())/"b.spd"; p.write_text(boards2.spd(TODO3[name]())); t=time.time()
    try: r=analyze(p,hz,backend="cpu",workers=1,mesh=os.environ.get("MESH","adaptive"))
    except Exception as e: return f"{name}: {type(e).__name__} {e}"[:200]
    np.savez(f"{out}/{name}.npz",hz=hz,z=r.z,seconds=time.time()-t); return f"{name} {time.time()-t:.1f} s"
if __name__=="__main__":
    if sys.argv[1]=="table":
        for name in TODO3:
            if not os.path.exists(f"{HERE}/ref/ref_{name}.npz"): continue
            d=np.load(f"{HERE}/ref/ref_{name}.npz"); hz,r=d["hz"],d["z"]
            for out in sys.argv[2:]:
                p=f"{out}/{name}.npz"
                if not os.path.exists(p): continue
                q=np.load(p); row,((ra,la),(rb,lb))=bench2.cells(q["z"],r,hz,True)
                part=[" ".join(f"{m:6.2f}/{x:6.1f}" for m,x in row[k:k+4]) for k in (0,4)]
                print(f"{name:7s} {out:10s} open {part[0]}  closed {part[1]}  R {ra:6.3f}({rb:6.3f}) L {la:6.1f}({lb:6.1f}) {float(q['seconds']):5.1f} s")
    else:
        tree,out=os.path.abspath(sys.argv[1]),sys.argv[2]; os.makedirs(f"{out}",exist_ok=True)
        names=[n for n in (sys.argv[3:] or TODO3) if os.path.exists(f"{HERE}/ref/ref_{n}.npz")]
        with ProcessPoolExecutor(int(os.environ.get("PROCS",3))) as pool:
            for line in pool.map(one,[(tree,out,n) for n in names]): print(line,flush=True)
