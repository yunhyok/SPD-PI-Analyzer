"""Design item 1 when the rail is the first sheet (P/G.., the GND pin passes through an opening of the rail, as in a_plain).
Exact: outer face of the rail as an extra cavity without height. Then the plane pair is excited at the GND pin, not at the power pin."""
from pins import *
def solve3(st,hz,ports,ties,mode,pin):
    """rail = sheet 0; ports (p, q): power pin at p on sheet 0, GND pin at q on sheet `pin`"""
    n=len(st.kinds); nc=n-1; gnd=list(range(1,n)); lam=LAM; out=[]
    Fp=phi([p for p,_ in ports]); Fq=phi([q_ for _,q_ in ports]); Ft=phi([(x,y) for x,y,_,_,_ in ties]) if ties else np.zeros((0,len(LAM)))
    N=len(ports)+len(ties); rt=[barrel(st,min(a,b),max(a,b),r) for _,_,a,b,r in ties]; cap=st.cap(); dF=Fp-Fq; S=(dF[:,1:]/lam[1:])@dF[:,1:].T
    for f in hz:
        w=2*np.pi*f; jw=1j*w; Zss,Zst=np.array([slab(w,st.s[i],st.t[i]) for i in range(n)]).T
        if mode=='exact':
            z=np.zeros((n,n),complex); z[0,0]=Zss[0]; z[0,1]=z[1,0]=-Zst[0]
            for i in range(nc):
                z[i+1,i+1]=jw*MU*st.d[i]+Zss[i]+Zss[i+1]
                if i+1<nc: z[i+1,i+2]=z[i+2,i+1]=-Zst[i+1]
            A=lam[:,None,None]*np.linalg.inv(z)+jw*np.diag(np.r_[0,cap]); A[0,0,0]=1.0; B=np.zeros((N,n,len(lam)))
            for i in range(len(ports)):
                B[i,0]=Fq[i]-Fp[i]
                for c in range(pin): B[i,c+1]=Fq[i]
            for j,(_,_,a,b,_) in enumerate(ties):
                for c in range(a,b): B[len(ports)+j,c+1]=Ft[j]
            Xi=np.linalg.inv(A); zz=sum((B[:,a]*Xi[:,a,b])@B[:,b].T for a in range(n) for b in range(n)); out.append(close(zz,len(ports),rt)); continue
        tt=np.array([st.t[i]*tau(w,st.s[i],st.t[i]) for i in range(n)]); de=st.d+0.5*(tt[:-1]+tt[1:]); D=[de[x:y].sum() for x,y in zip(gnd[:-1],gnd[1:])]
        Xg=dict(zip(gnd,[0.5*de[0]] if len(gnd)==1 else ([D[0]/2]*2 if len(gnd)==2 else [D[0],0,D[1]])))
        al={k:Zst[k]/(Zst[k]+jw*MU*Xg[k]) for k in gnd}; par1=Zst[1]*(1-al[1]); Zr=Zst[0]+jw*MU*de[0]+par1
        M1=np.diag(np.r_[1/Zr,[1/(Zst[k]+jw*MU*Xg[k]) for k in gnd]])
        def vec(i):
            v=np.zeros(n,complex); v[i]=1
            if i==0: v[1]=1-al[1]
            return v
        M0=sum(jw*cap[c]*np.outer(vec(c)-vec(c+1),vec(c)-vec(c+1)) for c in range(nc)); A=lam[:,None,None]*M1+M0; B=np.zeros((N,n,len(lam)),complex); extra=np.zeros((N,N),complex)
        for i in range(len(ports)):
            if mode=='item1':                         # rail and its images at the power pin, the GND pin moved there as far as inductance asks
                B[i]=vec(0)[:,None]*Fp[i]; B[i,pin]-=al[pin]*Fq[i]+(1-al[pin])*Fp[i]
            elif mode=='at q': B[i]=vec(0)[:,None]*Fq[i]; B[i,pin]-=Fq[i]
            elif mode=='b': B[i]=vec(0)[:,None]*Fp[i]; B[i,pin]-=Fq[i]          # prototype b: pin where it is, images under the power pin
            elif mode=='at q + terms':
                eta=Zst[0]/Zr; B[i]=vec(0)[:,None]*Fq[i]; B[i,pin]-=Fq[i]; B[i,0]+=eta*dF[i]
                extra[i,:len(ports)]=(Zss[0]-Zst[0]**2/Zr)*S[i]
        for j,(_,_,a,b,_) in enumerate(ties): B[len(ports)+j]=(vec(a)-vec(b))[:,None]*Ft[j]
        A0=A[0]; A=A[1:]; s=1/np.sqrt(abs(np.einsum('mii->mi',A))); Xi=np.linalg.inv(s[:,:,None]*A*s[:,None,:])*s[:,:,None]*s[:,None,:]
        zz=extra+sum((B[:,a,1:]*Xi[:,a,b])@B[:,b,1:].T for a in range(n) for b in range(n)); b0=B[:,:-1,0]; zz=zz+b0@np.linalg.solve(A0[:-1,:-1],b0.T); out.append(close(zz,len(ports),rt))
    return np.array(out)
if __name__=='__main__':
    hz=np.geomspace(1e5,3e9,61); S=STITCH12
    for nets,d,pin in (('PG',[.1e-3],1),('PGG',[.1e-3]*2,1),('PGG',[.1e-3]*2,2)):
        st=Stack(nets,18e-6,d); k=4; ties=[(x,y,1,2,LAND) for x,y in S] if len(nets)==3 else []; ports=[(P1,q(P1,k)),(P2,q(P2,k))]
        if len(nets)==3: ties=ties+[(*q(p,k),1,2,LAND) for p in (P1,P2)]
        r=solve3(st,hz,ports,ties,'exact',pin); m=meas(r,r,hz); print(f'{nets} 0.1 mm, GND pin 0.81 mm beside on sheet {pin}\n  {"exact":22s}{"":87s} R {m[1][0]:6.3f} L {m[1][1]:6.1f} Lport97 {m[2]:6.1f}')
        fine=np.linspace(1.5e9,4.5e9,241); ref=solve3(st,fine,ports,ties,'exact',pin); pk=lambda z: ' '.join(f'{abs(z[:,i,i])[(a:=abs(z[:,i,i]))[1:-1].size and 1+np.flatnonzero((a[1:-1]>a[:-2])&(a[1:-1]>a[2:]))[0]]:.2f}' for i in range(2))
        print('   first peaks above 1.5 GHz |Z11| |Z22| (ohm), exact',pk(ref))
        for mode in ('b','item1','at q','at q + terms'):
            z=solve3(st,hz,ports,ties,mode,pin); m=meas(z,r,hz); s='  '.join(' '.join(f'{a:6.2f}/{p:4.0f}' for a,p in m[0][i:i+4]) for i in (0,4))
            print(f'  {mode:22s}{s}  R {m[1][0]:6.3f} L {m[1][1]:6.1f} Lport97 {m[2]:6.1f}   first peaks {pk(solve3(st,fine,ports,ties,mode,pin))}',flush=True)
