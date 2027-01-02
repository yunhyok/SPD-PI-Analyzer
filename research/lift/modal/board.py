"""Whole boards of congruent full rectangles as sums over the lattice modes (lattice.py), exact or with the lift formulas.

Every mode is a small matrix; the multiport of ports and ties is closed afterwards. No FEM, no package code.
"""
import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../multilayer')); sys.dont_write_bytecode=True
import numpy as np
from stack import MU,EPS,slab,tau,Stack
import lattice
from lattice import phi
LAM=lattice.LAM
def gram(F,L,X):
    """sum over modes of F_i F_j L_i' X L_j, by one matrix product per pair of unknowns (X symmetric)"""
    n=L.shape[1]; out=0
    for a in range(n):
        for b in range(a,n):
            if not (L[:,a].any() and L[:,b].any()): continue
            x=X[:,a,b]; k=(F*x.real)@F.T+1j*((F*x.imag)@F.T); p=np.outer(L[:,a],L[:,b])
            out=out+k*(p if a==b else p+p.T)
    return out
def weights(st,rail,de):
    n=len(st.kinds); gnd=[i for i in range(n) if st.kinds[i]=='G']
    up=[i for i in gnd if i<rail]; dn=[i for i in gnd if i>rail]
    if not up or not dn:
        ref=max(up) if up else min(dn); lo,hi=sorted((ref,rail)); return {ref:1.0},de[lo:hi].sum()
    a,b=max(up),min(dn); da,db=de[a:rail].sum(),de[rail:b].sum()
    return {a:db/(da+db),b:da/(da+db)}, da*db/(da+db)
def close(zz,np_,rt):
    """ports first, then ties of resistance rt: terminate the ties"""
    if zz.shape[0]==np_: return zz
    a=zz[:np_,:np_]; b=zz[:np_,np_:]; c=zz[np_:,np_:]+np.diag(rt)
    return a-b@np.linalg.solve(c,b.T)
def barrel(st,la,lb,r): 
    h=st.d[la:lb].sum()+st.t[la:lb+1].sum(); return h/(5.8e7*np.pi*r*r)
def solve_exact(st,hz,ports,ties):
    """ports/ties: (x, y, la, lb[, r]); loads +1 at la, -1 at lb"""
    loads=[(x,y,a,b) for x,y,a,b in ports]+[(x,y,a,b) for x,y,a,b,_ in ties]
    F=phi([(x,y) for x,y,_,_ in loads]); n=len(st.kinds); nc=n-1
    inc=np.zeros((len(loads),n)); 
    for i,(_,_,a,b) in enumerate(loads): inc[i,a]+=1; inc[i,b]-=1
    D=np.zeros((nc,n)); D[np.arange(nc),np.arange(nc)]=1; D[np.arange(nc),np.arange(1,n)]=-1
    # cavity voltages: u = D V; load vector in cavity space: current through cavities = cumulative sum
    J=np.cumsum(inc,axis=1)[:,:-1]
    rt=[barrel(st,min(a,b),max(a,b),r) for _,_,a,b,r in ties]
    out=[]
    for f in hz:
        w=2*np.pi*f; z=np.zeros((nc,nc),complex)
        for i in range(nc):
            z[i,i]=1j*w*MU*st.d[i]+slab(w,st.s[i],st.t[i])[0]+slab(w,st.s[i+1],st.t[i+1])[0]
            if i+1<nc: z[i,i+1]=z[i+1,i]=-slab(w,st.s[i+1],st.t[i+1])[1]
        y=np.linalg.inv(z); A=LAM[:,None,None]*y+1j*w*np.diag(st.cap())
        zz=gram(F,J,np.linalg.inv(A))
        out.append(close(zz,len(ports),rt))
    return np.array(out)
def solve_lift(st,hz,ports,ties,rails,height='d',mid='P',own='ss',X='b',shunt='even',alpha=True,rown='b',gapdef='gnd',mutual=None,kept=None,image=True):
    """Lift formulas on the same lattice. rails: list of power sheets (each with its own unknown u'').
    gapdef: 'gnd' inductance of a rail to the GND sheets (other rails transparent), 'b' as coded: nearest copper of any net
    mutual: None | 'all' | 'low' : Delta Y between rails for all modes / the `kept` lowest modes, capacitance likewise
    """
    n=len(st.kinds); gnd=[i for i in range(n) if st.kinds[i]=='G']; m=len(rails)+len(gnd)
    R0=len(rails); pr={r:i for i,r in enumerate(rails)}; pg={g:len(rails)+i for i,g in enumerate(gnd)}
    loads=[(x,y,a,b) for x,y,a,b in ports]+[(x,y,a,b) for x,y,a,b,_ in ties]
    F=phi([(x,y) for x,y,_,_ in loads]); rt=[barrel(st,min(a,b),max(a,b),r) for _,_,a,b,r in ties]
    low=np.ones(len(LAM),bool) if kept is None else np.isin(np.arange(len(LAM)),np.argsort(LAM,kind='stable')[:kept])
    out=[]
    for f in hz:
        w=2*np.pi*f; jw=1j*w
        tt=np.array([st.t[i]*tau(w,st.s[i],st.t[i]) for i in range(n)]); d=st.d.astype(complex)
        de=d+0.5*(tt[:-1]+tt[1:]) if height=='eff' else d
        zss,zst=np.array([slab(w,st.s[i],st.t[i]) for i in range(n)]).T
        Zg=zst if own=='st' else zss
        Xg={}; D=[]
        for x,y in zip(gnd[:-1],gnd[1:]):
            h=de[x:y].sum()
            if height!='eff' and mid=='P': h=h+tt[x+1:y].sum()
            D.append(h)
        if len(gnd)==1: Xg[gnd[0]]=0.5*de[:].sum() if False else 0.5*min(st.d)   # single GND sheet: any value, column balance
        elif X=='diag' and len(gnd)==2: Xg={gnd[0]:0.5*D[0],gnd[1]:0.5*D[0]}
        elif X=='diag' and len(gnd)==3: Xg={gnd[0]:D[0],gnd[1]:0.0,gnd[2]:D[1]}
        elif isinstance(X,dict): Xg=X
        else:
            Dd=[st.d[x:y].sum() for x,y in zip(gnd[:-1],gnd[1:])]
            for i,x in enumerate(gnd):
                inv=(1/Dd[i-1] if i else 0)+(1/Dd[i] if i<len(Dd) else 0); h=1/inv; last=i if i<len(Dd) else i-1
                inner=range(gnd[last]+1,gnd[last+1])
                if mid=='P' and len(inner): h=h*(1+sum(st.t[j] for j in inner)/Dd[last]*tau(w,st.s[inner[0]],max(st.t[j] for j in inner)))
                Xg[x]=0.5*h
        al={g:(Zg[g]/(Zg[g]+jw*MU*Xg[g]) if alpha else 0.0) for g in gnd}
        cap=st.cap(); M0=np.zeros((m,m),complex); M1=np.zeros((m,m),complex)   # M = lam*M1 + M0
        W={}; Zr={}
        for r in rails:
            W[r],g=weights(st,r,de)
            if gapdef=='b':
                inv=(1/st.d[r-1] if r else 0)+(1/st.d[r] if r<n-1 else 0); g=1/inv
                sd=(1/st.d[r])*g if r<n-1 else 0.0; split=sd**2+(1-sd)**2
            else: split=sum(abs(v)**2 for v in W[r].values())
            if own=='st': zp=zst[r]
            else:
                u=np.sqrt(jw*MU*st.s[r])*st.t[r]*split; zp=u/np.tanh(u)/(st.s[r]*st.t[r])
            z=zp+jw*MU*g
            for k,v in W[r].items():
                x=jw*MU*Xg[k]; z=z+v*v*(Zg[k]*x/(Zg[k]+x) if alpha else Zg[k])
            Zr[r]=z; M1[pr[r],pr[r]]+=1/z
        for g in gnd: M1[pg[g],pg[g]]+=1/(Zg[g]+jw*MU*Xg[g])
        def vec(i,full=False):
            v=np.zeros(m,complex)
            if i in pr:
                v[pr[i]]=1
                for k,ww in W[i].items(): v[pg[k]]+=ww*(1 if full else 1-al[k])
            else: v[pg[i]]=1
            return v
        Mexact=np.zeros((m,m),complex)
        for c in range(n-1):
            v=vec(c)-vec(c+1); Mexact+=jw*cap[c]*np.outer(v,v)
        Mcross=np.zeros((m,m),complex)
        for c in range(n-1):
            v=vec(c,True)-vec(c+1,True); Mcross+=jw*cap[c]*np.outer(v,v)
        Meven=np.zeros((m,m),complex)
        for r in rails: Meven[pr[r],pr[r]]+=jw*sum(cap[c] for c in (r-1,r) if 0<=c<n-1)
        for x,y in zip(gnd[:-1],gnd[1:]):
            cg=EPS*st.er[x]/st.d[x:y].sum(); v=np.zeros(m); v[pg[x]]=1; v[pg[y]]=-1; Meven+=jw*cg*np.outer(v,v)
        A=LAM[:,None,None]*M1+{'exact':Mexact,'cross':Mcross,'even':Meven}[shunt]
        A[0]=Mexact                                  # constant mode
        if mutual:
            # Delta Y = Z^-1 - diag(1/Z_rr), capacitance -C between facing rails
            R=len(rails); Z=np.zeros((R,R),complex)
            for i,r in enumerate(rails):
                for j,q in enumerate(rails):
                    if i==j: Z[i,i]=Zr[r]; continue
                    a_,b_=sorted((r,q)); L=mutual_height(st,a_,b_,de)
                    Z[i,j]=jw*MU*L+sum(W[r].get(k,0)*W[q].get(k,0)*(Zg[k]*(jw*MU*Xg[k])/(Zg[k]+jw*MU*Xg[k]) if alpha else Zg[k]) for k in gnd)
            dY=np.linalg.inv(Z)-np.diag(1/np.diag(Z)); pick=low if mutual=='low' else np.ones(len(LAM),bool)
            A[np.ix_(pick,range(R),range(R))]+=LAM[pick][:,None,None]*dY
            pick=pick.copy(); pick[0]=False
            for c in range(n-1):
                if c in pr and c+1 in pr: 
                    i,j=pr[c],pr[c+1]; A[pick,i,j]-=jw*cap[c]; A[pick,j,i]-=jw*cap[c]
        L=np.array([vec(a)-vec(b) for _,_,a,b in loads])
        if not image:                                # as lift b: a via between two rail sheets leaves no image in the GND network
            for i,(_,_,a,b) in enumerate(loads):
                if a in pr and b in pr: L[i,R0:]=0
        zz=np.zeros((len(loads),)*2,complex)
        # gauge of the constant mode: fix the last GND sheet
        B=A[1:]; s=1/np.sqrt(abs(np.einsum('mii->mi',B))); Bs=s[:,:,None]*B*s[:,None,:]
        Xi=np.linalg.inv(Bs)*s[:,:,None]*s[:,None,:]
        zz=gram(F[:,1:],L,Xi)
        A0=A[0][:-1,:-1]; zz=zz+np.outer(F[:,0],F[:,0])*(L[:,:-1]@np.linalg.solve(A0,L[:,:-1].T))
        out.append(close(zz,len(ports),rt))
    return np.array(out)
def mutual_height(st,a,b,de):
    """L_PQ / mu of rails a above b: d_aP d_bQ / D, or the height of the nearer one over a one-sided GND"""
    gnd=[i for i in range(len(st.kinds)) if st.kinds[i]=='G']; up=[i for i in gnd if i<a]; dn=[i for i in gnd if i>b]
    if any(a<i<b for i in gnd): return 0.0                 # a GND sheet between them: resistive coupling only
    if not up: return de[b:min(dn)].sum()
    if not dn: return de[max(up):a].sum()
    u,v=max(up),min(dn); return de[u:a].sum()*de[b:v].sum()/de[u:v].sum()
def closed(z,R=1e-3): return z[:,0,0]-z[:,0,1]*z[:,1,0]/(z[:,1,1]+R)
