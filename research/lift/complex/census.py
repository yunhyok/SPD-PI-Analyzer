"""Structure of a board as the coupling sees it: python census.py TREE BOARD.spd"""
import os, sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.abspath(sys.argv[1]))
import numpy as np, shapely as sh
from pi_analyzer import geometry, layout as L
from pi_analyzer.api import inspect_spd
import inspect
t=time.time()
found={}
old=geometry.pair_planes
def spy(layout, reference):
    found["layout"]=layout; found["ref"]=reference; raise StopIteration
geometry.pair_planes=spy
from pi_analyzer.api import analyze
try: analyze(sys.argv[2], np.geomspace(1e3,2e9,5), backend="cpu", workers=1)
except StopIteration: pass
lay,ref=found["layout"],found["ref"]
print("read", round(time.time()-t,1),"s; layers", [(k,round(v.z*1e3,3)) for k,v in lay.layers.items()])
def parts(shape): return sh.get_parts(shape)
def rings(shape): return [sh.Polygon(r) for p in parts(shape) for r in p.interiors]
def row(s):
    r=rings(s); a=np.array([h.area for h in r]) if r else np.zeros(0)
    return f"pieces {len(parts(s)):4d} openings {len(r):5d} above 3.14/10/30 mm2 {(a>3.1416e-6).sum():4d}/{(a>1e-5).sum():4d}/{(a>3e-5).sum():4d}  edge {s.length*1e3:8.0f} mm area {s.area*1e6:7.0f} mm2"
def close(s,r):
    g=s.buffer(r,join_style="mitre").buffer(-r,join_style="mitre")
    return sh.union(g,s)
for name,net in lay.nets.items():
    for s in net.sheets:
        t=time.time()
        print(name,s.layer); print("   as drawn   ",row(s.shape))
        print("   antipads    ",row(geometry.closed(s.shape)))
        for r in (.25e-3,.5e-3,1e-3):
            t=time.time(); g=geometry.closed(close(s.shape,r)); print(f"   closed {r*1e3:4.2f}  ",row(g),f"{time.time()-t:.2f} s")
