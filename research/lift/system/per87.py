"""python research/lift/system/per87.py PREFIX DIR [DIR ..]: error bands per board"""
import sys,numpy as np; from pathlib import Path
B=Path(__import__('os').environ.get('B87','../one-system-out/b87')); bands=[(0,1e7),(1e7,1e8),(1e8,1e9),(1e9,3.01e9)]
def closed(z): return z[:,0,0]-z[:,0,1]*z[:,1,0]/(z[:,1,1]+1e-3) if z.shape[1]>1 else z[:,0,0]
for p in sorted(B.glob(sys.argv[1]+'*.npz')):
    d=np.load(p); hz,r=d['hz'],d['z']; row=[]
    for D in sys.argv[2:]:
        g=np.load(Path(D)/p.name); z=g['z']
        if g['hz'].shape!=hz.shape or abs(g['hz']-hz).max()>1: z=z[[int(abs(g['hz']-f).argmin()) for f in hz]]
        o=100*abs(abs(np.einsum('fii->fi',z))/abs(np.einsum('fii->fi',r))-1); c=100*abs(closed(z)-closed(r))/abs(closed(r))
        row.append(' '.join(f'{np.median(e[(hz>=a)&(hz<b)]):6.2f}' for e in (o,c) for a,b in bands))
    print(f'{p.stem:20s} '+'  |  '.join(row))
