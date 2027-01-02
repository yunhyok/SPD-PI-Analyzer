"""The one sparse system of all nets: assembly, exact solutions and the reduced basis made of them"""
import sys,os,time,pickle
import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import splu
from pi_analyzer import reference
from pi_analyzer.fields import share
from pi_analyzer.reduce import admittance
t0=time.time()
def say(*a): print(f"{time.time()-t0:7.1f}",*a,flush=True)
def classes(types,w,inc,count):
    """Real nodal matrix of every class as columns of one sparse matrix over the entries of their union."""
    order=np.argsort(types,kind="stable"); inc=inc[order]; w=w[order]; types=types[order]
    starts=np.searchsorted(types,np.arange(count+1)); rows,cols,vals,cls=[],[],[],[]
    for a in range(count):
        s=slice(starts[a],starts[a+1])
        if s.start==s.stop: continue
        d=inc[s]; m=(d.T@sparse.diags(w[s])@d).tocoo()
        rows.append(m.row); cols.append(m.col); vals.append(m.data); cls.append(np.full(m.nnz,a,np.int32))
    return [np.concatenate(x) for x in (rows,cols,vals,cls)]
class System:
    def __init__(self,w):
        self.w=w; n=w.size; lifted=np.zeros(w.rows,bool)
        for m in w.lift: lifted|=np.diff(m.indptr)>0
        plain=np.flatnonzero(~lifted); self.up=np.flatnonzero(lifted)
        r,c,v,a=classes(w.types[plain],w.w[plain],w.inc[plain],len(w.specs))
        self.specs=list(w.specs)+[e[0] for e in w.net.edges]
        rows,cols,vals,cls=[r],[c],[v],[a]
        for i,(key,x,y,weight,rider) in enumerate(w.net.edges):
            m=np.arange(len(x)); d=sparse.csr_matrix((np.r_[np.ones(len(x)),-np.ones(len(x))],(np.r_[m,m],np.r_[x,y])),shape=(len(x),w.net.size))
            if rider is not None: d=d+rider
            k=(d.T@sparse.diags(weight)@d).tocoo()
            rows.append(k.row+w.n); cols.append(k.col+w.n); vals.append(k.data); cls.append(np.full(k.nnz,len(w.specs)+i,np.int32))
        rows,cols,vals,cls=(np.concatenate(x) for x in (rows,cols,vals,cls))
        keep=np.full(n,True); keep[w.n+w.net.negative[0]]=False
        key=rows.astype(np.int64)*n+cols; key,at=np.unique(key,return_inverse=True)
        self.pattern=(key//n).astype(np.int32),(key%n).astype(np.int32)
        self.table=sparse.csr_matrix((vals,(at,cls)),shape=(len(key),len(self.specs)))
        self.indptr=np.searchsorted(self.pattern[0],np.arange(n+1)).astype(np.int32)
        self.inc=w.inc[self.up]; self.lift=[m[self.up] for m in w.lift]; self.cw=w.w[self.up]; self.ct=w.types[self.up]
        # One node of every island holds its gauge.
        k=self.matrix(1e6)[0]; count,label=sparse.csgraph.connected_components(k,directed=False)
        # An island with a capacitance to its images is not afloat.
        held=np.unique(label[w.inc[np.flatnonzero(abs(np.asarray(w.inc.sum(axis=1)).ravel())>0.5)].indices])
        anchors=np.unique(label,return_index=True)[1]; keep[np.delete(anchors,np.union1d(held,label[w.n+w.net.negative[0]]))]=False
        self.keep=np.flatnonzero(keep); fl,self.owner,self.plaws=w.port_lift; self.fl=fl.toarray()
        say("unknowns",n,"entries",len(key),"raised edges",len(self.up),"islands",count)
    def functions(self,hz):
        jw=2j*np.pi*np.atleast_1d(hz); tones={k:m.impedance(np.atleast_1d(hz)) for k,m in self.w.models.items()}
        return np.column_stack([admittance(s,jw,tones) for s in self.specs]),(np.column_stack([share(l,jw) for l in self.w.laws]) if self.w.laws else np.empty((len(jw),0)))
    def matrix(self,hz):
        c,s=self.functions(hz); data=self.table@c[0]
        k=sparse.csr_matrix((data,self.pattern[1],self.indptr),shape=(self.w.size,)*2)
        if len(self.up):
            d=self.inc.astype(complex)
            r=[m*x for m,x in zip(self.lift,s[0])]
            rr=sparse.vstack([x for x in r]) if False else None
            coo=[x.tocoo() for x in r]
            d=d+sparse.csr_matrix((np.concatenate([x.data for x in coo]),(np.concatenate([x.row for x in coo]),np.concatenate([x.col for x in coo]))),shape=d.shape)
            k=k+(d.T@sparse.diags(c[0][self.ct]*self.cw)@d).tocsr()
        return k,self.drive(hz)
    def drive(self,hz):
        b=self.w.drive.toarray().astype(complex); jw=np.array([2j*np.pi*hz])
        for i,(j,law) in enumerate(zip(self.owner,self.plaws)) if hasattr(self,"owner") else (): b[self.w.n:,j]+=self.fl[:,i]*share(law,jw)[0]
        return b
    def solve(self,hz,talk=True):
        t=time.time(); k,b=self.matrix(hz); k=k[self.keep][:,self.keep].tocsc(); t1=time.time()
        lu=splu(k,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.01,options={"SymmetricMode":True}); t2=time.time()
        x=np.zeros((self.w.size,b.shape[1]),complex); x[self.keep]=lu.solve(b[self.keep]); t3=time.time()
        if talk: say(f"   {hz/1e6:10.4f} MHz assembled {t1-t:.1f} s, LU {(lu.L.nnz+lu.U.nnz)/1e6:.1f} M {t2-t1:.1f} s, solved {t3-t2:.1f} s, residual {np.linalg.norm(k@x[self.keep]-b[self.keep])/np.linalg.norm(b):.0e}")
        return b.T@x,x
def interpolation(system,hz,tol=1e-9):
    """Frequencies whose matrices span those of all others, and the weights."""
    c,s=system.functions(hz); w=system.w; pairs=set(); smooth=[i for i,x in enumerate(system.specs) if x[0]!="part"]
    for l,m in enumerate(system.lift): pairs|={(int(a),l) for a in np.unique(system.ct[np.diff(m.indptr)>0])}
    by={}
    for a,l in pairs: by.setdefault(a,[]).append(l)
    cols=[c]
    for a,ls in by.items():
        x=c[:,[a]]*s[:,ls]; cols.append(x); cols.append((x[:,:,None]*s[:,ls][:,None,:]).reshape(len(hz),-1))
    f=np.hstack(cols); plane=[i for i,x in enumerate(system.specs) if x[0]=="plane"]
    scale=np.median(abs(c[:,plane]),axis=1); f=f/scale[:,None]; f=f/np.maximum(abs(f).max(axis=0),1e-300)
    # compress the columns first
    f=f@np.linalg.qr(np.random.default_rng(0).standard_normal((f.shape[1],min(f.shape[1],len(hz)+20))))[0] if f.shape[1]>len(hz)+20 else f
    _,r,piv=linalg.qr(f.T,mode="economic",pivoting=True); size=abs(np.diag(r))/abs(r[0,0]); rank=int((size>tol).sum()); sel=np.sort(piv[:rank])
    inter=np.linalg.lstsq(f[sel].T,f.T,rcond=1e-13)[0].T
    say("rank",rank,"of",f.shape,"error",f"{abs(f-inter@f[sel]).max():.1e}","decay",[f"{x:.0e}" for x in size[:60:6]])
    return sel,inter*scale[:,None]/scale[sel]
class Basis:
    def __init__(self,system,hz,sel,inter,split):
        self.s=system; self.hz=hz; self.inter=inter; w=system.w
        self.held=[]
        for k in sel: self.held.append(system.matrix(hz[k])[0])
        say("matrices for the interpolation",len(sel))
        cuts=sorted({0,w.n,w.size}|{p["shift"] for p in w.parts}) if split else [0,w.size]
        self.parts=[slice(a,b) for a,b in zip(cuts,cuts[1:])]; self.v=[]; self.blocks=[]  # (part, fields)
        self.stamps=np.zeros((len(sel),0,0),complex); self.b=np.stack([np.zeros((0,0))]*1)
        self.drives=[system.drive(f) for f in hz]; self.rhs=np.zeros((len(hz),0,self.drives[0].shape[1]),complex)
    def add(self,x,cut=1e-9):
        fresh=np.hstack([x.real,x.imag]); new=[]
        for p in self.parts:
            f=fresh[p]; norm=np.linalg.norm(f,axis=0); f=f[:,norm>0]/norm[norm>0]
            old=[v for q,v in self.blocks if q==p]
            for _ in range(2):
                for v in old: f=f-v@(v.T@f)
            u,s,_=np.linalg.svd(f,full_matrices=False); u=u[:,s>cut]
            if u.shape[1]: new.append((p,u))
        for p,u in new:
            m=self.stamps.shape[1]; k=u.shape[1]; grown=np.zeros((len(self.held),m+k,m+k),complex); grown[:,:m,:m]=self.stamps
            for r,h in enumerate(self.held):
                y=h[:,p]@u; at=0
                for q,v in self.blocks+[(p,u)]:
                    grown[r,at:at+v.shape[1],m:]=v.T@y[q]; at+=v.shape[1]
                grown[r,m:,:m]=grown[r,:m,m:].T
            self.stamps=grown; self.blocks.append((p,u))
            self.rhs=np.concatenate([self.rhs,np.stack([u.T@d[p] for d in self.drives])],axis=1)
    def sweep(self):
        z=np.empty((len(self.hz),self.rhs.shape[2],self.rhs.shape[2]),complex)
        for k in range(len(self.hz)):
            a=np.tensordot(self.inter[k],self.stamps,1); s=1/np.sqrt(np.maximum(abs(np.diag(a)),1e-300)); b=self.rhs[k]*s[:,None]
            z[k]=b.T@np.linalg.solve(s[:,None]*a*s,b)
        return z
def scaled(a,b):
    d=np.sqrt(abs(np.einsum("kii->ki",b))); return (abs(a-b)/(d[:,:,None]*d[:,None,:])).max(axis=(1,2))
