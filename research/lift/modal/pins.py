"""Design item 1: the GND pin of a port is not under its power pin. Exact: a cavity outside the top GND sheet (own surface
impedance of its outer face, no height), so that the current between the pins runs on that face. Lift: several GND patterns."""
from mk import *
from stack import slab,tau
S=STITCH12
def solve(st,hz,ports,ties,mode,rail,pinlayer=0,g=None,X=None):
    """ports: (p xy, q xy); the GND pin stands on sheet `pinlayer` = 0 (top GND). ties: (xy, la, lb, r). one rail.
    mode: 'exact' | 'b' (pin where it is, images at p) | 'item1' (pattern of the document, image of the pin on sheet g) | 'item1+' (with the missing terms)"""
    n=len(st.kinds); nc=n-1; gnd=[i for i in range(n) if i!=rail]; g=gnd[0] if g is None else g
    Fp=phi([p for p,_ in ports]); Fq=phi([q for _,q in ports]); Ft=phi([(x,y) for x,y,_,_,_ in ties]) if ties else np.zeros((0,len(LAM)))
    N=len(ports)+len(ties); rt=[barrel(st,min(a,b),max(a,b),r) for _,_,a,b,r in ties]; out=[]
    lam=LAM.copy(); 
    for f in hz:
        w=2*np.pi*f; jw=1j*w; Zss,Zst=np.array([slab(w,st.s[i],st.t[i]) for i in range(n)]).T; cap=st.cap()
        if mode=='exact':
            z=np.zeros((n,n),complex); z[0,0]=Zss[0]; z[0,1]=z[1,0]=-Zst[0]           # cavity 0 is outside
            for i in range(nc):
                z[i+1,i+1]=jw*MU*st.d[i]+Zss[i]+Zss[i+1]
                if i+1<nc: z[i+1,i+2]=z[i+2,i+1]=-Zst[i+1]
            y=np.linalg.inv(z); A=LAM[:,None,None]*y+jw*np.diag(np.r_[0,cap])
            B=np.zeros((N,n,len(LAM)))
            for i in range(len(ports)):
                B[i,0]=Fq[i]-Fp[i]
                for c in range(rail): B[i,c+1]=-Fp[i]
            for j,(_,_,a,b,_) in enumerate(ties):
                for c in range(a,b): B[len(ports)+j,c+1]=Ft[j]
            A[0,0,0]=1.0; zz=np.zeros((N,N),complex); Xi=np.linalg.inv(A)
            for a in range(n):
                for b in range(n): zz+=(B[:,a]*Xi[:,a,b])@B[:,b].T
        else:
            tt=np.array([st.t[i]*tau(w,st.s[i],st.t[i]) for i in range(n)]); de=st.d+0.5*(tt[:-1]+tt[1:]); Wt,gg=weights(st,rail,de)
            D=[de[x:y].sum() for x,y in zip(gnd[:-1],gnd[1:])]
            Xg=dict(zip(gnd,X(D) if X else ([D[0]/2]*2 if len(gnd)==2 else [D[0],0,D[1]])))
            al={k:Zst[k]/(Zst[k]+jw*MU*Xg[k]) for k in gnd}; par={k:Zst[k]*jw*MU*Xg[k]/(Zst[k]+jw*MU*Xg[k]) for k in gnd}
            Zr=Zst[rail]+jw*MU*gg+sum(v*v*par[k] for k,v in Wt.items()); m=n; pg={k:1+i for i,k in enumerate(gnd)}
            M1=np.zeros((m,m),complex); M1[0,0]=1/Zr
            for k in gnd: M1[pg[k],pg[k]]=1/(Zst[k]+jw*MU*Xg[k])
            def vec(i):
                v=np.zeros(m,complex)
                if i==rail:
                    v[0]=1
                    for k,x in Wt.items(): v[pg[k]]=(1-al[k])*x
                else: v[pg[i]]=1
                return v
            M0=sum(jw*cap[c]*np.outer(vec(c)-vec(c+1),vec(c)-vec(c+1)) for c in range(nc)); A=LAM[:,None,None]*M1+M0
            B=np.zeros((N,m,len(LAM)),complex); extra=np.zeros((N,N),complex)
            for i in range(len(ports)):
                B[i]=vec(rail)[:,None]*Fp[i]
                if mode=='b': B[i,pg[pinlayer]]-=Fq[i]
                else:
                    B[i,pg[pinlayer]]-=al[g]*Fq[i]; B[i,pg[g]]-=(1-al[g])*Fp[i]
                if mode=='item1+':
                    k=Wt.get(g,0)*par[g]/Zr; B[i,0]-=k*(Fp[i]-Fq[i])
                    for j in range(len(ports)):
                        extra[i,j]=(par[g]+(Zss[g]-Zst[g])-Wt.get(g,0)**2*par[g]**2/Zr)*(((Fp[i]-Fq[i])[1:]*(Fp[j]-Fq[j])[1:])/LAM[1:]).sum()
            for j,(_,_,a,b,_) in enumerate(ties): B[len(ports)+j]=(vec(a)-vec(b))[:,None]*Ft[j]
            A0=A[0]; A=A[1:]; s=1/np.sqrt(abs(np.einsum('mii->mi',A))); Xi=np.linalg.inv(s[:,:,None]*A*s[:,None,:])*s[:,:,None]*s[:,None,:]
            zz=extra.copy()
            for a in range(m):
                for b in range(m): zz+=(B[:,a,1:]*Xi[:,a,b])@B[:,b,1:].T
            b0=B[:,:-1,0]; zz+=b0@np.linalg.solve(A0[:-1,:-1],b0.T)
        out.append(close(zz,len(ports),rt))
    return np.array(out)
def show(name,st,ports,ties,rail,variants,hz=np.geomspace(1e5,3e9,61)):
    r=solve(st,hz,ports,ties,'exact',rail); m=meas(r,r,hz); print(f'{name}\n  {"exact":34s}{"":87s} R {m[1][0]:6.3f} L {m[1][1]:6.1f} Lport97 {m[2]:6.1f}')
    for v,kw in variants.items():
        z=solve(st,hz,ports,ties,rail=rail,**kw); m=meas(z,r,hz); s='  '.join(' '.join(f'{a:6.2f}/{q:4.0f}' for a,q in m[0][i:i+4]) for i in (0,4))
        print(f'  {v:34s}{s}  R {m[1][0]:6.3f} L {m[1][1]:6.1f} Lport97 {m[2]:6.1f}',flush=True)
q=lambda p,k: (p[0]+k*H,p[1])
if __name__=='__main__':
    V={'pin where it is (as b)':dict(mode='b'),'item 1':dict(mode='item1'),'item 1 + missing terms':dict(mode='item1+')}
    for d in ([.1e-3,.1e-3],[.1e-3,1.1e-3]):
        for k in (4,10):
            st=Stack('GPG',T:=18e-6,d); ties=[(x,y,0,2,LAND) for x,y in S]
            show(f'G/P/G {d[0]*1e3:g}/{d[1]*1e3:g} mm, pins {k*H*1e3:.2f} mm apart, 12 stitching vias',st,[(P1,q(P1,k)),(P2,q(P2,k))],ties,1,V)
            ties=ties+[(*q(P1,k),0,2,LAND),(*q(P2,k),0,2,LAND)]
            show(f'  same with a GND via at each GND pin',st,[(P1,q(P1,k)),(P2,q(P2,k))],ties,1,V)
