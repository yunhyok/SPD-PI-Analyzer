import sys,os,pickle,time
sys.dont_write_bytecode=True
sys.path.insert(0,os.path.abspath(sys.argv[1]))
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from pi_analyzer.reference import metric, magnitudes
from pi_analyzer.reduce import admittance
g=pickle.load(open(sys.argv[2],"rb")); f=float(sys.argv[3]) if len(sys.argv)>3 else 1e9
jw=2j*np.pi*np.array([f])
t=time.time(); coeff=np.array([0.0 if e[0][0]=="part" else admittance(e[0],jw,None)[0] for e in g.edges]); print("coefficients",len(coeff),"classes",round(time.time()-t,2),"s")
t=time.time(); m=metric(g,coeff); print("matrix",m.shape,"nnz per row",round(m.nnz/m.shape[0],1),round(time.time()-t,2),"s",flush=True)
lab=sparse.csgraph.connected_components(m,directed=False)[1]; big=np.bincount(lab).argmax(); keep=np.flatnonzero(lab==big)[1:]
a=m[keep][:,keep].tocsc()
print("largest part",a.shape, "drops small:", round((abs(a.data)>1e-6*abs(a.diagonal()).max()).mean(),3))
rng=np.random.default_rng(0); b=rng.standard_normal((a.shape[0],4))+0j; b-=b.mean(axis=0)
for thresh in (0.0,0.01,1.0) if len(sys.argv)<5 else map(float,sys.argv[4].split(",")):
    t=time.time(); lu=splu(a,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=thresh,options={"SymmetricMode":True}); d=time.time()-t
    x=lu.solve(b); print("threshold",thresh,"LU nnz",round((lu.L.nnz+lu.U.nnz)/1e6,1),"M",round(d,1),"s residual",np.linalg.norm(a@x-b)/np.linalg.norm(b),flush=True)
