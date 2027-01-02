"""python psd.py TREE PICKLE: number of negative eigenvalues of the Laplacian of every class of mesh edges of a GND network"""
import sys,os,pickle
sys.dont_write_bytecode=True
sys.path.insert(0,os.path.abspath(sys.argv[1]))
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
d=pickle.load(open(sys.argv[2],"rb")); network=d[0] if isinstance(d,tuple) else d
bad=[]
for e in network.edges:
    key,a,b,w,rider=e
    if key[0]!="ground": continue
    w=-w if rider is not None else w
    used,at=np.unique(np.r_[a,b],return_inverse=True); i,j=at.reshape(2,-1); k=len(used)
    l=sparse.coo_matrix((np.r_[w,w,-w,-w],(np.r_[i,j,i,j],np.r_[i,j,j,i])),shape=(k,k)).tocsc()
    lu=splu(l+1e-7*sparse.eye(k,format="csc"),permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.0,options={"SymmetricMode":True})
    bad.append((int((lu.U.diagonal().real<0).sum()),key[1],key[2] if len(key[2])<3 else "all",len(a),int((w<0).sum()),w.min(),w.max()))
bad.sort(key=lambda r:-r[0]); print(len(bad),"classes, negative:",sum(r[0]>0 for r in bad))
for r in bad[:12]: print(r)
