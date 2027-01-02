"""python one_run.py TREE WHOLE [split] [tol=1e-9] [stop=2e-3]"""
import sys,os,pickle
sys.dont_write_bytecode=True
sys.path.insert(0,os.path.abspath(sys.argv[1]))
import numpy as np
import whole
from one import *
arg=dict(x.split("=") for x in sys.argv[3:] if "=" in x)
w=pickle.load(open(sys.argv[2],"rb")); ref=pickle.load(open(sys.argv[2]+".z","rb")) if os.path.exists(sys.argv[2]+".z") else None
say("loaded"); s=System(w); lo,hi=1e3,2e9
hz=np.unique(np.r_[np.geomspace(lo,hi,50),np.linspace(lo,hi,50),*([ref[0]] if ref else [])])
exact={int(abs(hz-f).argmin()):z for f,z in zip(ref[0],ref[1].values())} if ref else {}
sel,inter=interpolation(s,hz,float(arg.get("tol","1e-9"))); b=Basis(s,hz,sel,inter,"split" in sys.argv)
todo=[len(hz)-1,0,int(abs(hz-1e6).argmin())]; before=None; count=0
while True:
    k=todo.pop(0); z,x=s.solve(hz[k]); exact[k]=z; b.add(x); count+=1
    if todo: continue
    now=b.sweep(); places=sorted(exact); err=scaled(now[places],np.array([exact[p] for p in places]))
    move=scaled(now,before) if before is not None else np.ones(len(hz))
    say(f"{count:2d} solutions, order {b.stamps.shape[1]}, newest {hz[k]/1e6:.4f} MHz, change {100*move.max():.3f} %, true error at {len(places)} places: worst {100*err.max():.4f} % at {hz[places[err.argmax()]]/1e6:.3f} MHz, median {100*np.median(err):.5f} %")
    if move.max()<float(arg.get("stop","2e-3")) or count>=40: break
    if before is None: move=abs(np.gradient(np.log(abs(np.einsum("kii->k",now)))))
    before=now; move=move.copy(); move[max(0,k-2):k+3]=0; todo=[int(move.argmax())]
pickle.dump((hz,now),open(sys.argv[2]+".rb","wb"))
