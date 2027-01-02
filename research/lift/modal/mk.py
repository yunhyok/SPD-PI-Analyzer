"""Boards of my own (full congruent sheets), reference = modal sums, and the package run."""
import sys, os, tempfile, time
sys.dont_write_bytecode=True
import numpy as np
from pathlib import Path
from board import *
from cases import H,LAND,P1,P2,STITCH12,STITCH4,NEAR,W,HH,FULL
def mm(v): return f"{v*1e3:.6f}mm"
def spd(b):
    """boards.spd with a permittivity per gap and the net taken from the sheet under the pin"""
    shapes={}
    for net,layer,plus,minus in b['sheets']:
        rows=shapes.setdefault(layer,[])
        for x0,y0,x1,y1 in plus: rows.append(f"Box{layer}p{len(rows)}::{net}+ {mm(x0)} {mm(y0)} {mm(x1-x0)} {mm(y1-y0)}")
        for x0,y0,x1,y1 in minus: rows.append(f"Box{layer}m{len(rows)}::{net}- {mm(x0)} {mm(y0)} {mm(x1-x0)} {mm(y1-y0)}")
    out=['.Package $Board']
    for layer,rows in shapes.items(): out+=[f'.Shape S{layer}',*rows,'.EndShape']
    er=np.broadcast_to(b.get('er',4.0),(len(b['gaps']),))
    for i,(name,t) in enumerate(b['layers']):
        out.append(f"Signal${name} Thickness = {t*1e6:g}u Conductivity = {b.get('sigma',5.8e7):g} Shape = S{i}")
        if i<len(b['gaps']): out.append(f"Medium$D{i} Thickness = {mm(b['gaps'][i])} Permittivity = {er[i]:g} LossTangent = 0.02")
    out+=[f".PadStackDef V {LAND*1e6:g}u 0u",'.EndPadStackDef']
    def net(layer,x,y):
        for n,l,plus,minus in b['sheets']:
            if l==layer and any(p[0]-1e-9<=x<=p[2]+1e-9 and p[1]-1e-9<=y<=p[3]+1e-9 for p in plus) and not any(p[0]<x<p[2] and p[1]<y<p[3] for p in minus): return n
        raise ValueError((layer,x,y))
    n=0; port=['.Port']
    for i,(x,y,la,lb) in enumerate(b['ports']):
        a,c=f'Node{n+1}',f'Node{n+2}'; n+=2; xq,yq=b['pins'][i] if 'pins' in b else (x,y)     # second pin
        out.append(f"{a}::{net(la,x,y)} X = {mm(x)} Y = {mm(y)} Layer = Signal${b['layers'][la][0]}")
        out.append(f"{c}::{net(lb,xq,yq)} X = {mm(xq)} Y = {mm(yq)} Layer = Signal${b['layers'][lb][0]}")
        port.append(f'P{i+1} PositiveTerminal {a} NegativeTerminal {c}')
    for x,y,la,lb,r in b.get('ties',()):
        a,c=f'Node{n+1}',f'Node{n+2}'; n+=2
        out.append(f"{a}::{net(la,x,y)} X = {mm(x)} Y = {mm(y)} Layer = Signal${b['layers'][la][0]}")
        out.append(f"{c}::{net(lb,x,y)} X = {mm(x)} Y = {mm(y)} Layer = Signal${b['layers'][lb][0]}")
        out.append(f"Via{n}::{net(la,x,y)} UpperNode = {a} LowerNode = {c} PadStack = V")
    return '\n'.join(out+port+['.EndPort','.EndPackage',''])
def column(nets,gaps,ports,ties=(),t=18e-6,er=4.0,names=None):
    """full congruent sheets; nets like 'GPGG'; ports (xy, la, lb); ties (list of xy, la, lb)"""
    t=np.broadcast_to(t,(len(nets),))
    return dict(layers=[(f'L{i}{n}',t[i]) for i,n in enumerate(nets)],gaps=list(gaps),er=er,
        sheets=[(n,i,[FULL],[]) for i,n in enumerate(nets)],
        ports=[(*xy,a,b) for xy,a,b in ports],
        ties=[(*xy,a,b,LAND) for xys,a,b in ties for xy in xys],kind=nets,t=t)
def reference(b,hz):
    st=Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps'],er=b['er'])
    return solve_exact(st,hz,b['ports'],b['ties'])
def package(tree,boards,hz,out,mesh='adaptive'):
    import subprocess,json
    folder=tempfile.mkdtemp()
    for name,b in boards.items(): Path(folder,name+'.spd').write_text(spd(b),encoding='ascii')
    np.save(Path(folder,'hz.npy'),hz)
    code='''
import sys,os; sys.dont_write_bytecode=True; sys.path.insert(0,sys.argv[1])
import numpy as np, pi_analyzer
from pathlib import Path
from pi_analyzer.api import analyze
assert pi_analyzer.__file__.startswith(sys.argv[1]),pi_analyzer.__file__
hz=np.load(Path(sys.argv[2],'hz.npy')); got={}
for p in sorted(Path(sys.argv[2]).glob('*.spd')):
    try: got[p.stem]=analyze(p,hz,backend='cpu',workers=1,mesh=sys.argv[4]).z
    except Exception as e: print(p.stem,'FAILED',type(e).__name__,e)
np.savez(sys.argv[3],**got)
'''
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    r=subprocess.run([sys.executable,'-B','-c',code,tree,folder,out,mesh],env=env,capture_output=True,text=True)
    if r.stdout.strip() or r.returncode: print(r.stdout[-2000:],r.stderr[-3000:])
    return np.load(out)
TREES={k:os.path.join(os.environ.get('TREES','trees'),'tree_'+s) for k,s in (('v0.4.0','0'),('a','a'),('b','b'))}
BANDS=[(1e5,1e7),(1e7,1e8),(1e8,1e9),(1e9,3.0001e9)]
def meas(z,r,hz):
    o=100*abs(abs(np.einsum('fii->fi',z))/abs(np.einsum('fii->fi',r))-1); c=100*abs(closed(z)-closed(r))/abs(closed(r)); row=[]
    for e in (o,c):
        for lo,hi in BANDS: k=(hz>=lo)&(hz<hi); row.append((np.median(e[k]),np.percentile(e[k],90)))
    k=abs(hz-1e6).argmin(); w=2*np.pi*hz[k]; a=closed(z)[k]
    # port inductance at ~97 MHz with C read at the lowest frequency
    j=abs(hz-97e6).argmin(); wj=2*np.pi*hz[j]; C=-1/(z[0,0,0].imag*2*np.pi*hz[0]); L=(z[j,0,0].imag+1/(wj*C))/wj
    return row,(1e3*a.real,1e12*a.imag/w),1e12*L
def report(boards,hz,tag,ref=reference,trees=TREES,mesh='adaptive'):
    got={k:package(t,boards,hz,f'../{tag}_{k.replace(".","")}.npz',mesh) for k,t in trees.items()}
    for name,b in boards.items():
        r=ref(b,hz); m=meas(r,r,hz); print(f'{name:16s} exact {"":98s} R {m[1][0]:7.3f} L {m[1][1]:7.1f}  Lport97 {m[2]:7.1f}')
        for k in trees:
            if name not in got[k].files: print(f'{"":16s} {k:7s} -'); continue
            m=meas(got[k][name],r,hz); s='  '.join(' '.join(f'{a:6.2f}/{p:5.0f}' for a,p in m[0][i:i+4]) for i in (0,4))
            print(f'{"":16s} {k:7s} {s}  R {m[1][0]:7.3f} L {m[1][1]:7.1f}  Lport97 {m[2]:7.1f}',flush=True)
