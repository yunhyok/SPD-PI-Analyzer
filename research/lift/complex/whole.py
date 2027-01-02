"""python whole.py TREE BOARD OUT [POINTS]: all nets and the GND network in one sparse system, without reduction"""
import sys,os,time,pickle
sys.dont_write_bytecode=True
if __name__=="__main__": sys.path.insert(0,os.path.abspath(sys.argv[1]))
import numpy as np
from pathlib import Path
from scipy import sparse
from scipy.sparse.linalg import splu
from pi_analyzer import ground, reduce, reference
from pi_analyzer.adapt import MODES
from pi_analyzer.api import read_circuits, read_layout
from pi_analyzer.geometry import plan
from pi_analyzer.fields import share
t0=time.time()
def say(*a): print(f"{time.time()-t0:7.1f}",*a,flush=True)
class Whole:
    """Edges with their laws, and the rows of GND potentials that laws add to the voltages of edges."""
    def __init__(self,path,hz,mesh="adaptive"):
        p=Path(path); c=read_circuits(p); b=read_layout(p,c,lambda *a:None,None); jobs,pairs=plan(b,c)
        self.circuit=c; self.pairs=pairs
        models={k:m.impedance(hz) for k,m in c.models.items()}
        rails=[]
        for job in jobs:
            graph,ref=reduce.refined(job,hz,models,*MODES[mesh],1)
            rails.append(graph); say(job.name,"cells",graph.cells,"rounds",ref)
        self.net=net=ground.build(b,c,jobs[0].reference,hz[-1],MODES[mesh],1)
        say("GND cells",net.cells,"size",net.size)
        self.specs=[]; self.parts=[]; self.raised=[]; self.modes=[g.modes for g in rails]
        shift=0; rows=0; drive=[]; lift_drive=[]; self.cut=[]
        ports=len(c.ports)
        def places(layer,xy):
            at,part=net.places(layer,xy)
            return sparse.csr_matrix((part.ravel(),(np.repeat(np.arange(len(xy)),at.shape[1]),at.ravel())),shape=(len(xy),net.size))
        cut_in=[]
        for graph in rails:
            specs,inc,w,types,rhs=reduce._index(graph)
            base=len(self.specs); self.specs+=list(specs)
            self.parts.append(dict(inc=inc,w=w,types=types+base,shift=shift,rows=rows))
            for at,law,layer,xy,sign in graph.raised:
                self.raised.append((law,rows+at,places(layer,xy)*sign))
            drive.append((list(graph.ports),sparse.csr_matrix(rhs[:,:len(graph.ports)]),shift))
            first=len(graph.ports)+len(graph.taps)
            n=inc.shape[1]; m=len(w)
            # Every bridge is one more edge.
            k=len(graph.bridges)
            if k:
                bridges=[x for x,_ in graph.bridges]
                big=rhs[:,first:]
                f,owner,laws=reference.contacts(net,bridges)
                skip=len(net.negative)
                f=f.tocsc()
                own=[i for i in range(len(owner)) if owner[i]>=skip]
                self.parts.append(dict(inc=sparse.csr_matrix(big.T),w=np.array([x.total for x in bridges]),types=np.arange(k)+len(self.specs),shift=shift,rows=rows+m,gnd=-f[:,skip:skip+k].T.tocsr()))
                # The network of the rail has the part that these branches take to an ideal GND.
                twice=dict(self.parts[-1]); twice.update(w=-twice["w"],rows=rows+m+k); twice.pop("gnd"); self.parts.append(twice)
                self.specs+=[x.spec for x in bridges]
                count=f.shape[1]-len(owner)
                for i in own:
                    col=f[:,count+i]
                    self.raised.append((laws[i],np.array([rows+m+owner[i]-skip]),col.T.tocsr()))
                if (np.diff(sparse.csr_matrix(big.T).indptr)>2000).any(): say("wide bridges",int((np.diff(sparse.csr_matrix(big.T).indptr)>2000).sum()))
            rows+=m+2*k; shift+=n
        self.n=shift; self.rows=rows; self.size=shift+net.size
        # ports
        f,owner,laws=reference.contacts(net,[])
        count=f.shape[1]-len(owner)
        d=sparse.lil_matrix((shift,ports))
        for which,mat,at in drive:
            mat=mat.tocoo()
            for i,j,v in zip(mat.row,mat.col,mat.data): d[at+i,which[j]]+=v
        self.drive=sparse.vstack([d.tocsr(),-f[:,:count]]).tocsr()
        self.port_lift=(f[:,count:].tocsc(),owner,laws)
        self.models=c.models
        inc=[]
        for part in self.parts:
            m,n=part["inc"].shape
            left=sparse.csr_matrix((m,part["shift"])); right=sparse.csr_matrix((m,shift-part["shift"]-n))
            inc.append(sparse.hstack([left,part["inc"],right,part.get("gnd",sparse.csr_matrix((m,net.size)))]))
        self.inc=sparse.vstack(inc).tocsr(); self.w=np.concatenate([p["w"] for p in self.parts]); self.types=np.concatenate([p["types"] for p in self.parts])
        # one matrix per law
        found={}
        for law,at,mat in self.raised:
            mat=mat.tocoo(); found.setdefault(law,[]).append((at[mat.row],mat.col,mat.data))
        self.laws=list(found); self.lift=[sparse.csr_matrix((np.concatenate([x[2] for x in v]),(np.concatenate([x[0] for x in v]),self.n+np.concatenate([x[1] for x in v]))),shape=(rows,self.size)) for v in found.values()]
        keep=np.ones(self.size,bool); keep[self.n+net.negative[0]]=False
        self.keep=keep
        say("edges",self.inc.shape,"laws of edges",len(self.specs),"of images",len(self.laws),"raised",sum(x.nnz for x in self.lift))
    def matrix(self,hz):
        jw=np.array([2j*np.pi*hz]); tones={k:m.impedance(np.array([hz])) for k,m in self.models.items()}
        c=np.array([reduce.admittance(s,jw,tones)[0] for s in self.specs])
        d=self.inc.astype(complex)
        for law,mat in zip(self.laws,self.lift): d=d+mat*share(law,jw)[0]
        g=np.array([reduce.admittance(e[0],jw,tones)[0] for e in self.net.edges])
        k=d.T@sparse.diags(c[self.types]*self.w)@d+sparse.block_diag([sparse.csr_matrix((self.n,self.n)),reference.metric(self.net,g)])
        f,owner,laws=self.port_lift
        b=self.drive.toarray().astype(complex)
        for i,(j,law) in enumerate(zip(owner,laws)): b[self.n:,j]+=f[:,i].toarray()[:,0]*share(law,jw)[0]
        return k.tocsr(),b
    def solve(self,hz,talk=False):
        t=time.time(); k,b=self.matrix(hz)
        if not hasattr(self,"anchored"):
            n,label=sparse.csgraph.connected_components(k,directed=False); done=label[self.n+self.net.negative[0]]
            anchors=np.unique(label,return_index=True)[1]; self.keep[np.delete(anchors,done)]=False; self.anchored=n
            say("islands",n,"nodes outside the main one",int((label!=done).sum()))
        k=k[self.keep][:,self.keep].tocsc(); t1=time.time()
        lu=splu(k,permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.01,options={"SymmetricMode":True}); t2=time.time()
        x=np.zeros((self.size,b.shape[1]),complex); x[self.keep]=lu.solve(b[self.keep]); t3=time.time()
        if talk: say(f"{hz/1e6:.4f} MHz matrix {k.shape[0]} nnz/row {k.nnz/k.shape[0]:.1f} assembled {t1-t:.1f} s, LU {(lu.L.nnz+lu.U.nnz)/1e6:.1f} M {t2-t1:.1f} s, solved {t3-t2:.1f} s, residual {np.linalg.norm(k@x[self.keep]-b[self.keep])/np.linalg.norm(b):.1e}")
        return b.T@x,x
if __name__=="__main__":
    from whole import Whole
    n=int(sys.argv[4]) if len(sys.argv)>4 else 41
    hz=np.geomspace(1e3,2e9,n)
    if os.path.exists(sys.argv[3]): w=pickle.load(open(sys.argv[3],"rb")); w.keep[:]=True; w.keep[w.n+w.net.negative[0]]=False
    else:
        w=Whole(sys.argv[2],hz)
        w.__class__.__module__="whole"
        with open(sys.argv[3],"wb") as f: pickle.dump(w,f,4)
    for f in (1e3,1e6,1e8,1e9):
        z,_=w.solve(f,True); print(abs(np.diag(z))[:4])
