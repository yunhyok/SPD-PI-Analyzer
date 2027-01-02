"""python research/lift/system/err87.py DIR [DIR ..]: error bands of the results of passes.py (OUT=DIR) against the references: every port open and port 2 closed by 1 mOhm"""
import sys,numpy as np; from pathlib import Path
B=Path(__import__('os').environ.get('B87','../one-system-out/b87')); bands=[(0,1e7),(1e7,1e8),(1e8,1e9),(1e9,3.01e9)]
def closed(z): return z[:,0,0]-z[:,0,1]*z[:,1,0]/(z[:,1,1]+1e-3) if z.shape[1]>1 else z[:,0,0]
kinds={'a':'2.5D grid','h':'holes and slots','m':'full sheets','p':'pins apart'}
for D in sys.argv[1:]:
    rows={}
    for p in sorted(B.glob('*.npz')):
        q=Path(D)/p.name
        if not q.exists(): continue
        d,g=np.load(p),np.load(q); hz,r,z=d['hz'],d['z'],g['z']
        if g['hz'].shape!=hz.shape or abs(g['hz']-hz).max()>1: at=[int(abs(g['hz']-f).argmin()) for f in hz]; z=z[at]
        o=100*abs(abs(np.einsum('fii->fi',z))/abs(np.einsum('fii->fi',r))-1); c=100*abs(closed(z)-closed(r))/abs(closed(r)); w=100*np.linalg.norm(z-r,axis=(1,2))/np.linalg.norm(r,axis=(1,2))
        rows[p.stem]=[np.median(e[(hz>=a)&(hz<b)]) for e in (o,c,w) for a,b in bands]
    print('==',D)
    for k,label in kinds.items():
        m=np.array([v for n,v in rows.items() if n[0]==k]); f=lambda x:' '.join(f'{a:5.2f}' for a in x)
        print(f'  {label:16s} n {len(m):2d}  median: open {f(np.median(m,0)[:4])} closed {f(np.median(m,0)[4:8])} matrix {f(np.median(m,0)[8:])}   worst: open {f(m.max(0)[:4])} closed {f(m.max(0)[4:8])} matrix {f(m.max(0)[8:])}')
