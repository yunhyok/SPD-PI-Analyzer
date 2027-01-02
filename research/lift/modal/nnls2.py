from nnls import *
hz=np.geomspace(1e5,3e9,41); T=18e-6
def go(name,nets,gaps,ports,ties):
    b=column(nets,gaps,ports,ties); st=Stack(['G' if c=='G' else 'P' for c in nets],T,gaps); rails=[i for i,c in enumerate(nets) if c!='G']; gnd=[i for i,c in enumerate(nets) if c=='G']
    r=solve_exact(st,hz,b['ports'],b['ties']); m=meas(r,r,hz); print(f'{name}\n  {"exact":36s}{"":87s} R {m[1][0]:6.3f} L {m[1][1]:6.1f} Lport97 {m[2]:6.1f}')
    D=[st.d[x:y].sum() for x,y in zip(gnd[:-1],gnd[1:])]
    for lab,kw in (('fit, neighbours, equal weight',{}),('fit, neighbours, relative',dict(rel=True)),('fit, +others 0.1, equal',dict(far=.1)),('fit, +others 0.1, relative',dict(rel=True,far=.1)),('fit, all pairs, relative',dict(rel=True,far=1.)),('lift b (half harmonic gap)',None)):
        if kw is None: x=[0.5/((1/D[i-1] if i else 0)+(1/D[i] if i<len(D) else 0)) for i in range(len(gnd))]
        else: x=fit(D,**kw)
        X={g:float(v) for g,v in zip(gnd,x)}
        z=solve_lift(st,hz,b['ports'],b['ties'],rails,height='eff',own='st',X=X,shunt='cross'); m=meas(z,r,hz); s='  '.join(' '.join(f'{a:6.2f}/{q:4.0f}' for a,q in m[0][i:i+4]) for i in (0,4))
        print(f'  {lab:36s}{s}  R {m[1][0]:6.3f} L {m[1][1]:6.1f} Lport97 {m[2]:6.1f}  X {np.round(np.array(x)*1e3,3)}',flush=True)
if __name__=='__main__':
    S=STITCH12; tie=[(S,0,1),(S,1,3),(S,3,4)]
    for gaps in ([.1e-3]*4,[.1e-3,.1e-3,.9e-3,.1e-3],[.9e-3,.1e-3,.1e-3,.9e-3]):
        for g,lab in ((1,'P-G2'),(0,'P-G1')):
            go(f'G1/G2/P/G3/G4, gaps {" ".join(f"{x*1e3:g}" for x in gaps)} mm, ports {lab}','GGPGG',gaps,[(P1,2,g),(P2,2,g)],tie)
