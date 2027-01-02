"""As modal.py, with electric shares of their own and a choice of the sheets that each one leans on"""
from modal import *
def hier3(b,hz,pins_at=None,order=None,side='top',see=None,electric='exact'):
    st=Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps'],er=b['er']); n=len(st.kinds)
    order=order or sorted(range(n),key=lambda i:(st.kinds[i]!='G',i)); rank={s:k for k,s in enumerate(order)}
    metals=[None]+[(1/(st.s[i]*st.t[i]),MU*st.s[i]*(st.t[i]/2)**2) for i in range(n)]+[None]
    gaps=[0.0]+[MU*d for d in st.d]+[0.0]; base=MU*0.035/4
    def earlier(k): return [i for i in range(n) if k in (-1,n) or rank[i]<rank[k]]
    def spec(k):
        on=earlier(k); on=see(st,k,on) if see else on
        return (k+1,tuple(i+1 for i in on),tuple(metals),tuple(gaps),base)
    er=np.broadcast_to(b['er'],(n-1,)); flux=np.array([st.d[k]/er[k] for k in range(n-1)])
    W=np.zeros((n,n)); C=np.zeros(n,complex)
    for i in range(n):
        up=[j for j in earlier(i) if j<i][-1:]; dn=[j for j in earlier(i) if j>i][:1]; cs={}
        for j in up+dn: a,z=sorted((i,j)); cs[j]=1/flux[a:z].sum()
        C[i]=EPS*sum(cs.values())*(1-0.02j); W[i,i]=1
        for j,c in cs.items(): W[i,j]=-c/sum(cs.values())
    ports=b['ports']; ties=b['ties']; N=len(ports)+len(ties)
    Fp=phi([p[:2] for p in ports]); Fq=phi(pins_at) if pins_at else Fp; Ft=phi([t[:2] for t in ties]) if ties else np.zeros((0,len(LAM))); rt=[barrel(st,min(a,c),max(a,c),r) for _,_,a,c,r in ties]
    out=[]
    for f in hz:
        jw=np.array([2j*np.pi*f]); D=np.zeros(n,complex); R=np.zeros((n,n),complex)
        for i in order:
            s=spec(i); d,m=lean(s,jw); D[i]=d[0]; R[i,i]=1
            for j,x in zip(s[1],m[0]): R[i]+=x*R[j-1]
        s=spec(-1 if side=='top' else n); dc,mc=lean(s,jw); Rc=sum(x*R[j-1] for j,x in zip(s[1],mc[0]))
        E=W@R if electric=='exact' else np.eye(n); Y=jw[0]*(E.T*C)@E
        K=LAM[:,None,None]*np.diag(1/D)+Y; L=[]; zz=0
        B=np.zeros((N,n,len(LAM)),complex)
        for i,(x,y,a,c) in enumerate(ports): B[i]=R[a][:,None]*Fp[i]-R[c][:,None]*Fq[i]-Rc[:,None]*(Fp[i]-Fq[i])
        for j,(x,y,a,c,_) in enumerate(ties): B[len(ports)+j]=(R[a]-R[c])[:,None]*Ft[j]
        K[0,order[0],:]=K[0,:,order[0]]=0; K[0,order[0],order[0]]=1; B[:,order[0],0]=0
        s=1/np.sqrt(abs(np.einsum('mii->mi',K))); X=np.linalg.inv(s[:,:,None]*K*s[:,None,:])*s[:,:,None]*s[:,None,:]
        zz=sum((B[:,a]*X[:,a,c])@B[:,c].T for a in range(n) for c in range(n)); dF=Fp-Fq; S=(dF[:,1:]/LAM[1:])@dF[:,1:].T
        zz[:len(ports),:len(ports)]+=dc[0]*S
        out.append(close(zz,len(ports),rt))
    return np.array(out)
dev=lambda z,r:(abs(z-r)/np.sqrt(abs(np.einsum('fii->fi',r)))[:,:,None]/np.sqrt(abs(np.einsum('fii->fi',r)))[:,None,:]).max()
cl=lambda z,r:(abs(closed(z)-closed(r))/abs(closed(r))).max()
def first_gnd(st,k,on,beyond=True):
    """the sheets up to the next GND sheet on both sides, and the GND sheets behind it"""
    up=[i for i in on if i<k][::-1]; dn=[i for i in on if i>k]; out=[]
    for side in (up,dn):
        met=False
        for i in side:
            if not met: out.append(i); met=st.kinds[i]=='G'
            elif beyond and st.kinds[i]=='G': out.append(i)
    return sorted(out)
def second_gnd(st,k,on):
    """the sheets up to the second GND sheet on both sides, and the GND sheets behind it"""
    up=[i for i in on if i<k][::-1]; dn=[i for i in on if i>k]; out=[]
    for side in (up,dn):
        met=0
        for i in side:
            if met<2: out.append(i); met+=st.kinds[i]=='G'
            elif st.kinds[i]=='G': out.append(i)
    return sorted(out)
if __name__=='__main__':
    hz=np.geomspace(1e5,3e9,13)
    for name,b in {**own1.B,**own2.B}.items():
        r=reference(b,hz); n=len(b['kind']); rev=list(range(n))[::-1]; row=[]
        for kw in (dict(),dict(order=rev),dict(see=first_gnd),dict(see=lambda s,k,o:first_gnd(s,k,o,False)),dict(see=second_gnd)):
            z=hier3(b,hz,**kw); row.append(f"{dev(z,r):.1e} {cl(z,r):.1e}")
        print(f'{name:16s} all {row[0]} | reversed {row[1]} | to the first GND, and GND behind {row[2]} | nothing behind {row[3]} | to the second {row[4]}',flush=True)
    for name,b in own3.B.items():
        r=own3.ref(b,hz); z=hier3(b,hz,pins_at=b['pins']); z2=hier3(b,hz,pins_at=b['pins'],see=first_gnd); print(f'{name:16s} pins apart      {dev(z,r):.1e} closed {cl(z,r):.1e}  first GND {dev(z2,r):.1e} {cl(z2,r):.1e}',flush=True)
