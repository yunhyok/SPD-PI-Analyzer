"""shared by the scripts of this folder; run them from the root of the repository. TREE: the program to test (v0.4.0 with research/lift/patches/lift_m.diff), OUT: results, BASE: factor on the inductance of net currents"""
import sys,os,tempfile,time; from pathlib import Path
R=str(Path(__file__).resolve().parents[2])   # the folder research
OUT=os.environ.get('OUT','../one-system-out')+'/'; os.makedirs(OUT+'fine',exist_ok=True)
sys.path[:0]=[R+'/lift/complex',R+'/lift',R+'/lift/refs2',R+'/multilayer']
import numpy as np
TREE=os.environ.get('TREE','../spd-lift-m'); sys.path.insert(0,TREE)
from pi_analyzer import layout, circuits, system, api, solver, stack, fields
def board(name):
    from cases3 import TODO3; import boards2
    p=Path(tempfile.mkdtemp())/'b.spd'; p.write_text(boards2.spd(TODO3[name]())); return p
def make(path,top=3e9):
    c=circuits.read_circuits(path); lay=layout.read_layout(path,c,lambda *a:None,None)
    return system.System(lay,c,solver._reference(lay,c),top),c

import os
if os.environ.get('BASE'):
    import pi_analyzer.stack as _st
    _old=_st.Stack.__init__
    def _init(self,*a,**k):
        _old(self,*a,**k); self.base*=float(os.environ['BASE'])
    _st.Stack.__init__=_init
