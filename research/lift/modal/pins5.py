"""Ports on both faces of the stack, pins apart: exact = a cavity without height outside of both outer GND sheets. Lift: source pattern of design item 1 with its
missing terms, pin of port i on GND sheet g(i):  b_i = rail(p) - [a_g d(q) + (1 - a_g) d(p)]_g - images,  rail load -(w_g Z'_g / Z_R) (d(p) - d(q)),
series term [delta_gh (Z'_g + Zss_g - Zst_g) - w_g w_h Z'_g Z'_h / Z_R] S_ij,  Z' = Zst || X,  S_ij = sum over the modes of dF_i dF_j / k2."""
from pins import *
def solve5(st,hz,ports,ties,mode,rail,X=None):
    """ports: (p, q, side) with side 0 = top GND sheet, 1 = bottom GND sheet"""
    n=len(st.kinds); nc=n-1; gnd=[i for i in range(n) if i!=rail]; N=len(ports)+len(ties)
    Fp=phi([p for p,_,_ in ports]); Fq=phi([q_ for _,q_,_ in ports]); Ft=phi([(x,y) for x,y,_,_,_ in ties]); rt=[barrel(st,min(a,b),max(a,b),r) for _,_,a,b,r in ties]; out=[]; dF=Fp-Fq; S_=(dF[:,1:]/LAM[1:])@dF[:,1:].T
    for f in hz:
        w=2*np.pi*f; jw=1j*w; Zss,Zst=np.array([slab(w,st.s[i],st.t[i]) for i in range(n)]).T; cap=st.cap()
        if mode=='exact':
            m=nc+2; z=np.zeros((m,m),complex); z[0,0]=Zss[0]; z[0,1]=z[1,0]=-Zst[0]; z[nc+1,nc+1]=Zss[n-1]; z[nc,nc+1]=z[nc+1,nc]=-Zst[n-1]
            for i in range(nc):
                z[i+1,i+1]=jw*MU*st.d[i]+Zss[i]+Zss[i+1]
                if i+1<nc: z[i+1,i+2]=z[i+2,i+1]=-Zst[i+1]
            A=LAM[:,None,None]*np.linalg.inv(z)+jw*np.diag(np.r_[0,cap,0]); A[0,0,0]=A[0,nc+1,nc+1]=1.0; B=np.zeros((N,m,len(LAM)))
            for i,(_,_,side) in enumerate(ports):
                if side: 
                    B[i,nc+1]=dF[i]
                    for c in range(rail,nc): B[i,c+1]=Fp[i]
                else:
                    B[i,0]=-dF[i]
                    for c in range(rail): B[i,c+1]=-Fp[i]
            for j,(_,_,a,b,_) in enumerate(ties):
                for c in range(a,b): B[len(ports)+j,c+1]=Ft[j]
            Xi=np.linalg.inv(A); zz=sum((B[:,a]*Xi[:,a,b])@B[:,b].T for a in range(m) for b in range(m)); out.append(close(zz,len(ports),rt)); continue
        tt=np.array([st.t[i]*tau(w,st.s[i],st.t[i]) for i in range(n)]); de=st.d+0.5*(tt[:-1]+tt[1:]); Wt,gg=weights(st,rail,de); D=[de[x:y].sum() for x,y in zip(gnd[:-1],gnd[1:])]
        Xg=dict(zip(gnd,X(D) if X else ([D[0]/2]*2 if len(gnd)==2 else [D[0],0,D[1]]))); al={k:Zst[k]/(Zst[k]+jw*MU*Xg[k]) for k in gnd}; par={k:Zst[k]*(1-al[k]) for k in gnd}
        Zr=Zst[rail]+jw*MU*gg+sum(v*v*par[k] for k,v in Wt.items()); pg={k:1+i for i,k in enumerate(gnd)}; M1=np.diag(np.r_[1/Zr,[1/(Zst[k]+jw*MU*Xg[k]) for k in gnd]])
        def vec(i):
            v=np.zeros(n,complex)
            if i==rail:
                v[0]=1
                for k,x in Wt.items(): v[pg[k]]=(1-al[k])*x
            else: v[pg[i]]=1
            return v
        M0=sum(jw*cap[c]*np.outer(vec(c)-vec(c+1),vec(c)-vec(c+1)) for c in range(nc)); A=LAM[:,None,None]*M1+M0; B=np.zeros((N,n,len(LAM)),complex); extra=np.zeros((N,N),complex); G=[gnd[-1] if s else gnd[0] for _,_,s in ports]
        for i,g in enumerate(G):
            B[i]=vec(rail)[:,None]*Fp[i]
            if mode=='b': B[i,pg[g]]-=Fq[i]; continue
            B[i,pg[g]]-=al[g]*Fq[i]+(1-al[g])*Fp[i]
            if mode=='item1+':
                B[i,0]-=Wt.get(g,0)*par[g]/Zr*dF[i]
                for j,h in enumerate(G): extra[i,j]=((par[g]+Zss[g]-Zst[g])*(g==h)-Wt.get(g,0)*Wt.get(h,0)*par[g]*par[h]/Zr)*S_[i,j]
        for j,(_,_,a,b,_) in enumerate(ties): B[len(ports)+j]=(vec(a)-vec(b))[:,None]*Ft[j]
        A0=A[0]; A=A[1:]; s=1/np.sqrt(abs(np.einsum('mii->mi',A))); Xi=np.linalg.inv(s[:,:,None]*A*s[:,None,:])*s[:,:,None]*s[:,None,:]; zz=extra+sum((B[:,a,1:]*Xi[:,a,b])@B[:,b,1:].T for a in range(n) for b in range(n)); b0=B[:,:-1,0]; out.append(close(zz+b0@np.linalg.solve(A0[:-1,:-1],b0.T),len(ports),rt))
    return np.array(out)
if __name__=='__main__':
    hz=np.geomspace(1e5,3e9,41); k=4; half=lambda D:[D[0]/2]*2; low=lambda D:[0,D[0]]
    for nets,d,rail in (('GPG',[.1e-3,.1e-3],1),('GPG',[.1e-3,1.1e-3],1),('GPGG',[.1e-3]*3,1),('GGPG',[.1e-3]*3,2)):
        st=Stack(nets,18e-6,d); gnd=[i for i in range(len(nets)) if i!=rail]; ties=[(x,y,a,b,LAND) for a,b in zip(gnd[:-1],gnd[1:]) for x,y in S]+[(*q(p,k),a,b,LAND) for a,b in zip(gnd[:-1],gnd[1:]) for p in (P1,P2)]; ports=[(P1,q(P1,k),0),(P2,q(P2,k),1)]
        r=solve5(st,hz,ports,ties,'exact',rail); m=meas(r,r,hz); print(f'{"/".join(nets)} {d[0]*1e3:g}/{d[1]*1e3:g} mm, port 1 on the top, port 2 on the bottom, pins 0.81 mm apart, GND via at each pin\n  {"exact":30s}{"":87s} R {m[1][0]:6.3f} L {m[1][1]:6.1f} Lport97 {m[2]:6.1f}')
        for v,kw in {'b':dict(mode='b'),**({'b, X = (0, D)':dict(mode='b',X=low)} if len(gnd)==2 else {}),'item 1':dict(mode='item1'),'item 1 + terms':dict(mode='item1+'),**({'item 1 + terms, X = (0, D)':dict(mode='item1+',X=low)} if len(gnd)==2 else {})}.items():
            z=solve5(st,hz,ports,ties,rail=rail,**kw); m=meas(z,r,hz); s='  '.join(' '.join(f'{a:6.2f}/{p:4.0f}' for a,p in m[0][i:i+4]) for i in (0,4)); print(f'  {v:30s}{s}  R {m[1][0]:6.3f} L {m[1][1]:6.1f} Lport97 {m[2]:6.1f}',flush=True)
