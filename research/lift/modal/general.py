"""One set of formulas for any number of GND sheets and rails (full sheets), checked against the exact network.

B: incidence of the GND cavities, Zc = B' diag(Z_k) B + j w mu diag(D_c), A = B Zc^-1 B' diag(Z_k) W
rail matrix  Z_R = diag(Z_P) + W' diag(Z_k) (W - A) + j w mu L_R,  L_R = g, d_aP d_bQ / D in one GND cavity, 0 across a GND sheet
images W - A, displacement current into the GND sheets A, GND-only network Zc^-1 (all with d_eff and Z = zc / sinh)
"""
from mk import *
from stack import slab,tau
def solve_general(st,hz,ports,ties,rails,low=None):
    n=len(st.kinds); gnd=[i for i in range(n) if st.kinds[i]=='G']; R=len(rails); N=len(gnd); m=R+N
    loads=[(x,y,a,b) for x,y,a,b in ports]+[(x,y,a,b) for x,y,a,b,_ in ties]; F=phi([(x,y) for x,y,_,_ in loads]); rt=[barrel(st,min(a,b),max(a,b),r) for _,_,a,b,r in ties]
    order=np.argsort(LAM,kind='stable'); out=[]
    for f in hz:
        w=2*np.pi*f; jw=1j*w; tt=np.array([st.t[i]*tau(w,st.s[i],st.t[i]) for i in range(n)]); de=st.d+0.5*(tt[:-1]+tt[1:]); Z=np.array([slab(w,st.s[i],st.t[i])[1] for i in range(n)])
        W=np.zeros((N,R),complex); LR=np.zeros((R,R),complex)
        for j,r in enumerate(rails):
            ww,g=weights(st,r,de); LR[j,j]=g
            for k,v in ww.items(): W[gnd.index(k),j]=v
        for i in range(R):
            for j in range(i+1,R): LR[i,j]=LR[j,i]=mutual_height(st,*sorted((rails[i],rails[j])),de)
        B=np.zeros((N,max(N-1,0))); 
        for c in range(N-1): B[c,c]=1; B[c+1,c]=-1
        Zg=np.diag(Z[gnd]); D=np.array([de[a:b].sum() for a,b in zip(gnd[:-1],gnd[1:])])
        if N>1:
            Zc=B.T@Zg@B+jw*MU*np.diag(D); Yg=B@np.linalg.solve(Zc,B.T.astype(complex)); A=Yg@Zg@W
        else: Yg=np.zeros((1,1)); A=np.zeros((N,R),complex)
        ZR=np.diag(Z[rails])+W.T@Zg@(W-A)+jw*MU*LR; YR=np.linalg.inv(ZR)
        M1=np.zeros((m,m),complex); M1[:R,:R]=YR; M1[R:,R:]=Yg
        V=np.zeros((n,m),complex)                     # potential of every sheet in the unknowns
        for j,r in enumerate(rails): V[r,j]=1; V[r,R:]=(W-A)[:,j]
        for k,g in enumerate(gnd): V[g,R+k]=1
        cap=st.cap(); d=V[:-1]-V[1:]; M0=jw*(d.T*cap)@d; L=np.array([V[a]-V[b] for _,_,a,b in loads])
        keep=m-1; S=LAM[:,None,None]*M1+M0
        if low is not None:                          # coupling between the rails in the lowest modes only
            hi=np.ones(len(LAM),bool); hi[order[:low]]=False; y=M1.copy(); y[:R,:R]=np.diag(1/np.diag(ZR)); S[hi]=LAM[hi][:,None,None]*y+M0
        S=S[:,:keep,:keep]; L=L[:,:keep]; s=1/np.sqrt(abs(np.einsum('mii->mi',S))); Xi=np.linalg.inv(s[:,:,None]*S*s[:,None,:])*s[:,:,None]*s[:,None,:]
        out.append(close(gram(F,L,Xi),len(ports),rt))
    return np.array(out)
if __name__=='__main__':
    import own1,own2
    from own6 import B as B6
    from own7 import B as B7
    from val import board as known
    hz=np.geomspace(1e5,3e9,13)
    for name,b in {**own1.B,**own2.B,**B6,**B7}.items():
        st=Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps'],er=b['er']); rails=[i for i,c in enumerate(b['kind']) if c!='G']
        r=solve_exact(st,hz,b['ports'],b['ties']); z=solve_general(st,hz,b['ports'],b['ties'],rails); s=np.sqrt(abs(np.einsum('fii->fi',r)))
        print(f'{name:26s} max |dZij| / sqrt(ZiiZjj) {(abs(z-r)/(s[:,:,None]*s[:,None,:])).max():.1e}   closed port {(abs(closed(z)-closed(r))/abs(closed(r))).max():.1e}',flush=True)
    for name in ('iia','iib','vt','iv','vi'):
        st,p,t,rails=known(name); r=solve_exact(st,hz,p,t); z=solve_general(st,hz,p,t,rails); s=np.sqrt(abs(np.einsum('fii->fi',r)))
        print(f'{name:26s} max |dZij| / sqrt(ZiiZjj) {(abs(z-r)/(s[:,:,None]*s[:,None,:])).max():.1e}   closed port {(abs(closed(z)-closed(r))/abs(closed(r))).max():.1e}',flush=True)
