"""Hierarchical form on full congruent sheets against the exact modal solution"""
import sys; from pathlib import Path; sys.path[:0]=[str(Path(__file__).resolve().parents[1]/'modal')]; sys.dont_write_bytecode=True
import numpy as np
from mk import *
import pins, own3, own1, own2
from pins3b import solve3
from laws import lean
from stack import tau
def rule(metal): pass
def hier(b,hz,pins_at=None,order=None,side='top'):
    st=Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps'],er=b['er']); n=len(st.kinds)
    order=order or sorted(range(n),key=lambda i:(st.kinds[i]!='G',i)); rank={s:k for k,s in enumerate(order)}
    metals=[None]+[(1/(st.s[i]*st.t[i]),MU*st.s[i]*(st.t[i]/2)**2) for i in range(n)]+[None]   # a wire on the outer face above, and below
    gaps=[0.0]+[MU*d for d in st.d]+[0.0]; base=MU*0.035/4*BASE
    def spec(k):   # member number k of 0..n+1
        on=tuple(i+1 for i in range(n) if k in (0,n+1) or rank[i]<rank[k-1]); return (k,on,tuple(metals),tuple(gaps),base)
    er=np.broadcast_to(b['er'],(n-1,)); 
    def charge(i):   # capacitance to the next earlier sheets on both sides
        up=[j for j in range(i) if rank[j]<rank[i]]; dn=[j for j in range(i+1,n) if rank[j]<rank[i]]; c=0
        for j in up[-1:]+dn[:1]:
            a,z=sorted((i,j)); c+=EPS/sum(st.d[k]/er[k] for k in range(a,z))
        return c*(1-0.02j)
    C=np.array([charge(i) for i in range(n)]); ports=b['ports']; ties=b['ties']; N=len(ports)+len(ties)
    Fp=phi([p[:2] for p in ports]); Fq=phi(pins_at) if pins_at else Fp; Ft=phi([t[:2] for t in ties]) if ties else np.zeros((0,len(LAM))); rt=[barrel(st,min(a,c),max(a,c),r) for _,_,a,c,r in ties]
    out=[]
    for f in hz:
        jw=np.array([2j*np.pi*f]); D=np.zeros(n,complex); R=np.zeros((n,n),complex)
        for i in order:
            s=spec(i+1); d,m=lean(s,jw); D[i]=d[0]; R[i,i]=1
            for j,x in zip(s[1],m[0]): R[i]+=x*R[j-1]
        s=spec(0 if side=='top' else n+1); dc,mc=lean(s,jw); Rc=sum(x*R[j-1] for j,x in zip(s[1],mc[0]))
        K=LAM[:,None]/D+jw*C; B=np.zeros((N,n,len(LAM)),complex)
        for i,(x,y,a,c) in enumerate(ports):
            B[i]=R[a][:,None]*Fp[i]-R[c][:,None]*Fq[i]-Rc[:,None]*(Fp[i]-Fq[i])
        for j,(x,y,a,c,_) in enumerate(ties): B[len(ports)+j]=(R[a]-R[c])[:,None]*Ft[j]
        K[0,order[0]]=1e300   # one potential is held
        zz=sum((B[:,a]/K[:,a])@B[:,a].T for a in range(n)); dF=Fp-Fq; S=(dF[:,1:]/LAM[1:])@dF[:,1:].T
        zz[:len(ports),:len(ports)]+=dc[0]*S
        out.append(close(zz,len(ports),rt))
    return np.array(out)
BASE=1.0
if __name__=='__main__':
    hz=np.geomspace(1e5,3e9,13)
    dev=lambda z,r:(abs(z-r)/np.sqrt(abs(np.einsum('fii->fi',r)))[:,:,None]/np.sqrt(abs(np.einsum('fii->fi',r)))[:,None,:]).max()
    cl=lambda z,r:(abs(closed(z)-closed(r))/abs(closed(r))).max()
    for name,b in {**own1.B,**own2.B}.items():
        r=reference(b,hz); z=hier(b,hz); n=len(b['kind']); z2=hier(b,hz,order=list(range(n))[::-1])
        print(f'{name:22s} same place      {dev(z,r):.1e} closed {cl(z,r):.1e}   other order {dev(z2,r):.1e} {cl(z2,r):.1e}',flush=True)
    for name,b in own3.B.items():
        r=own3.ref(b,hz); z=hier(b,hz,pins_at=b['pins']); print(f'{name:22s} pins apart      {dev(z,r):.1e} closed {cl(z,r):.1e}',flush=True)
    for nets,d,pin in (('PG',[.1e-3],1),('PGG',[.1e-3]*2,1),('PGG',[.1e-3]*2,2)):
        st=Stack(nets,18e-6,d); q=pins.q; S=STITCH12; k=4; ties=[(x,y,1,2,LAND) for x,y in S] if len(nets)==3 else []; ports=[(P1,q(P1,k)),(P2,q(P2,k))]
        if len(nets)==3: ties=ties+[(*q(p,k),1,2,LAND) for p in (P1,P2)]
        r=solve3(st,hz,ports,ties,'exact',pin); b=dict(kind=nets,t=np.full(len(nets),18e-6),gaps=d,er=4.0,ports=[(*P1,0,pin),(*P2,0,pin)],ties=ties)
        z=hier(b,hz,pins_at=[q(P1,k),q(P2,k)]); print(f'{nets} outer rail, pin {pin}   {dev(z,r):.1e} closed {cl(z,r):.1e}',flush=True)
