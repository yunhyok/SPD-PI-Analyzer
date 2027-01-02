"""python one_order.py TREE PICKLE: fill and time of the factor for several orderings"""
import os,sys,pickle,time
sys.dont_write_bytecode=True
sys.path.insert(0,os.path.abspath(sys.argv[1])); sys.path.append(os.environ.get("METIS",""))  # folder with pymetis
import numpy as np, whole, one as mono
from whole import Whole
from scipy import sparse
from scipy.sparse.linalg import splu
import pymetis
w=pickle.load(open(sys.argv[2],"rb")); s=mono.System(w); hz=1e8
k,b=s.matrix(hz); k=k[s.keep][:,s.keep].tocsc(); b=b[s.keep]
def run(name,order,spec,dtype=complex,**kw):
    t=time.time(); a=k if order is None else k[order][:,order]; a=a.tocsc().astype(dtype)
    lu=splu(a,permc_spec=spec,diag_pivot_thresh=0.01,options={"SymmetricMode":True},**kw); t1=time.time()
    r=b if order is None else b[order]; x=lu.solve(r.astype(dtype)); e=np.linalg.norm(a@x-r)/np.linalg.norm(r)
    for i in range(3): x=x.astype(complex)+lu.solve((r-k[order][:,order]@x if order is not None else r-k@x).astype(dtype))
    e2=np.linalg.norm((k[order][:,order] if order is not None else k)@x-r)/np.linalg.norm(r)
    mono.say(f"{name:12s} {dtype.__name__:10s} nnz {(lu.L.nnz+lu.U.nnz)/1e6:6.1f} M, factor {t1-t:5.1f} s, residual {e:.0e}, after 3 refinements {e2:.0e}")
run("MMD",None,"MMD_AT_PLUS_A"); 
t=time.time(); adj=(abs(k)+abs(k).T).tocsr(); adj.setdiag(0); adj.eliminate_zeros(); p,ip=pymetis.nested_dissection(xadj=adj.indptr,adjncy=adj.indices); p=np.array(p); mono.say("metis",round(time.time()-t,1),"s")
run("METIS",p,"NATURAL"); run("METIS",p,"NATURAL",np.complex64)
