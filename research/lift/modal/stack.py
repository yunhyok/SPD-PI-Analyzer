"""Exact 2.5D network per Neumann mode, and the lift formulas in the same modal form (own derivation).

Sheets s = 0..N-1 from the top. Mode k: lateral Laplacian -> k^2, so every sheet quantity is a scalar.
exact: cavities i between s=i and i+1: k^2 Y_ij D_i D_j + j w C_i D_i^2, Y = Zc^-1 (equations of exact25d.py).
lift : unknowns u'' (rail) and phi_g (GND sheets), see lift().
"""
import numpy as np
MU=4e-7*np.pi; EPS=8.8541878128e-12
def slab(w,s,t):
    g=np.sqrt(1j*w*MU*s); x=g*t; zc=g/s
    return zc/np.tanh(x), zc/np.sinh(x)
class Stack:
    def __init__(self, kinds, t, d, sigma=5.8e7, er=4.0, tand=0.02):
        self.kinds=kinds; n=len(kinds)
        self.t=np.broadcast_to(np.asarray(t,float),(n,)).copy()
        self.d=np.asarray(d,float)
        self.s=np.broadcast_to(np.asarray(sigma,float),(n,)).copy()
        self.er=np.broadcast_to(np.asarray(er,float),(n-1,)).copy()*(1-1j*tand)
    def cap(self): return EPS*self.er/self.d
def exact_matrix(st,w,k2):
    n=len(st.kinds); nc=n-1
    z=np.zeros((nc,nc),complex)
    for i in range(nc):
        a,_=slab(w,st.s[i],st.t[i]); b,_=slab(w,st.s[i+1],st.t[i+1])
        z[i,i]=1j*w*MU*st.d[i]+a+b
        if i+1<nc:
            _,zt=slab(w,st.s[i+1],st.t[i+1]); z[i,i+1]=z[i+1,i]=-zt
    y=np.linalg.inv(z)
    D=np.zeros((nc,n)); D[np.arange(nc),np.arange(nc)]=1; D[np.arange(nc),np.arange(1,n)]=-1
    return D.T@(k2*y+1j*w*np.diag(st.cap()))@D
def port(A,b):
    """b'A^+ b for a balanced load: fix the gauge of every null vector by lstsq-free elimination."""
    n=len(b)
    # remove one unknown of a singular matrix (gauge), otherwise solve
    s=1/np.sqrt(np.maximum(abs(np.diag(A)),1e-300))
    M=s[:,None]*A*s
    try:
        x=np.linalg.solve(M,s*b)
        if np.linalg.cond(M)<1e13: return b@(s*x)
    except np.linalg.LinAlgError: pass
    M=M[:-1,:-1]; x=np.linalg.solve(M,(s*b)[:-1]); return (s*b)[:-1]@x
def exact(st,w,k2,p,q):
    b=np.zeros(len(st.kinds)); b[p]+=1; b[q]-=1
    A=exact_matrix(st,w,k2)
    A=A[:-1,:-1]; b=b[:-1]  # gauge: last sheet
    return b@np.linalg.solve(A,b)
def tau(w,s,t):
    u=np.sqrt(1j*w*MU*s)*t/2
    return np.tanh(u)/u
def lift(st,w,k2,p,q,rail,alpha=True,mid='none',height='d',own='ss',X='diag',shunt='exact',rown='exact'):
    """One power sheet `rail`; port from sheet p to sheet q (one of them the rail, or both GND).

    height: 'd' dielectric only | 'eff' d + (t_a tau_a + t_b tau_b)/2 for g, w and D
    mid   : with height 'd': 'none' | 'P' adds t_P tau_P of the rail to the D of its GND cavity (lift b)
    own   : own impedance of every sheet: 'ss' zc coth(gt) | 'st' zc/sinh(gt) (= (Zc/2)coth(u) - j w mu t tau/4)
    X     : 'diag' exact diagonal (2 sheets D/2,D/2; 3 sheets D1,0,D2) | 'b' half of the harmonic gap (lift b)
    shunt : 'exact' displacement current of u through all GND sheets with the shape of the mode, with the cross term
            'even' as lift b: C u''^2 for k>0, coupling only for the constant mode
    rown  : rail self term: 'exact' A+B(wa-wb)^2 (height d) | 'b' r u coth u with u=g t split | 'st'
    """
    n=len(st.kinds); gnd=[i for i in range(n) if i!=rail]
    tt=np.array([st.t[i]*tau(w,st.s[i],st.t[i]) for i in range(n)])
    d=st.d.astype(complex)
    de=d+0.5*(tt[:-1]+tt[1:]) if height=='eff' else d
    up=[i for i in gnd if i<rail]; dn=[i for i in gnd if i>rail]
    a=max(up) if up else None; b=min(dn) if dn else None
    w_={}
    if a is None or b is None:
        ref=b if a is None else a; c=min(ref,rail); w_[ref]=1.0; g=de[c]
    else:
        da=de[a:rail].sum(); db=de[rail:b].sum(); w_[a]=db/(da+db); w_[b]=da/(da+db); g=da*db/(da+db)
    zss=np.array([slab(w,st.s[i],st.t[i])[0] for i in range(n)]); zst=np.array([slab(w,st.s[i],st.t[i])[1] for i in range(n)])
    Zg=zst if own=='st' else zss
    # heights of GND cavities
    D=[]
    for x,y in zip(gnd[:-1],gnd[1:]):
        h=de[x:y].sum()
        if height!='eff' and mid=='P' and x<rail<y: h=h+tt[rail]
        if height!='eff' and mid=='all': h=h+0.5*(tt[x]+tt[y])+sum(tt[x+1:y])
        D.append(h)
    Xg={}
    if len(gnd)==1: Xg[gnd[0]]=None
    elif X=='diag' and len(gnd)==2: Xg[gnd[0]]=Xg[gnd[1]]=0.5*D[0]
    elif X=='diag' and len(gnd)==3: Xg[gnd[0]],Xg[gnd[1]],Xg[gnd[2]]=D[0],0.0,D[1]
    else:
        Dd=[st.d[x:y].sum() for x,y in zip(gnd[:-1],gnd[1:])]
        for i,x in enumerate(gnd):
            inv=(1/Dd[i-1] if i else 0)+(1/Dd[i] if i<len(Dd) else 0)
            h=1/inv
            # lift b: `mid` of the last pair treated wins
            last=i if i<len(Dd) else i-1
            if mid=='P' and gnd[last]<rail<gnd[last+1]: h=h*(1+st.t[rail]/Dd[last]*tau(w,st.s[rail],st.t[rail]))
            Xg[x]=0.5*h
    jw=1j*w
    # rail self
    if rown=='b':
        split=sum(abs(v)**2 for v in w_.values()); u=np.sqrt(jw*MU*st.s[rail])*st.t[rail]*split
        zp=u/np.tanh(u)/(st.s[rail]*st.t[rail])
    elif own=='st': zp=zst[rail]
    else:
        A=(zss[rail]+zst[rail])/2; B=(zss[rail]-zst[rail])/2
        ws=list(w_.values()); diff=1.0 if len(ws)==1 else ws[0]-ws[1]
        zp=A+B*diff**2
    al={}
    zr=zp+jw*MU*g
    for i,v in w_.items():
        if Xg[i] is None: al[i]=0.0; zr=zr+v*v*Zg[i]; continue
        x=jw*MU*Xg[i]; al[i]=Zg[i]/(Zg[i]+x) if alpha else 0.0
        zr=zr+v*v*(Zg[i]*x/(Zg[i]+x) if alpha else Zg[i])
    m=1+len(gnd); M=np.zeros((m,m),complex); pos={i:1+j for j,i in enumerate(gnd)}
    M[0,0]=k2/zr
    for i in gnd:
        x=0 if Xg[i] is None else jw*MU*Xg[i]
        M[pos[i],pos[i]]+=k2/(Zg[i]+x)
    cap=st.cap()
    def vec(i):
        """phi of sheet i in the new unknowns"""
        v=np.zeros(m,complex)
        if i==rail:
            v[0]=1
            for j,ww in w_.items(): v[pos[j]]+=(1-al[j])*ww
        else: v[pos[i]]=1
        return v
    if shunt=='cross' and k2>0:
        # true capacitances of the column, with the rail referred to the full weights (alpha pattern dropped)
        def vec0(i):
            v=np.zeros(m,complex)
            if i==rail:
                v[0]=1
                for j,ww in w_.items(): v[pos[j]]+=ww
            else: v[pos[i]]=1
            return v
        for c in range(n-1):
            v=vec0(c)-vec0(c+1); M+=jw*cap[c]*np.outer(v,v)
    elif shunt=='exact' or k2==0:
        for c in range(n-1):
            v=vec(c)-vec(c+1); M+=jw*cap[c]*np.outer(v,v)
    else:
        cp=sum(cap[c] for c in (rail-1,rail) if 0<=c<n-1)
        M[0,0]+=jw*cp
        for x,y in zip(gnd[:-1],gnd[1:]):
            h=st.d[x:y].sum(); cg=EPS*st.er[x]/h
            v=np.zeros(m); v[pos[x]]=1; v[pos[y]]=-1; M+=jw*cg*np.outer(v,v)
    b_=vec(p)-vec(q)
    # gauge: if a single GND sheet or alpha = 0 the GND block may be singular at k=0
    if k2==0:
        keep=[i for i in range(m) if i!=m-1]; M=M[np.ix_(keep,keep)]; b_=b_[keep]
        if len(gnd)==1: return b_[0]**2/M[0,0]
    if len(gnd)==1: return 1/M[0,0]
    return b_@np.linalg.solve(M,b_)
