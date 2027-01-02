"""python research/lift/system/all_spd.py OUTDIR: all 87 reference boards as .spd with their reference (hz, z) as .npz"""
import sys,os; from pathlib import Path; import numpy as np
from pathlib import Path; R=str(Path(__file__).resolve().parents[2]); sys.path[:0]=[R+'/lift/refs2',R+'/multilayer',R+'/lift',R+'/lift/complex',R+'/lift/modal']
out=Path(sys.argv[1]).resolve(); out.mkdir(exist_ok=True); here=os.getcwd()
import all33,boards2
from cases3 import TODO3
def put(name,text,hz,z): (out/(name.replace('/','-')+'.spd')).write_text(text); np.savez(out/(name.replace('/','-')+'.npz'),hz=hz,z=z)
for n in [*all33.OLD,*all33.TODO2]:
    r=all33.ref(n); put(f'a_{n}',boards2.spd(all33.board(n)),r[0],r[1])
for n in TODO3:
    p=f'{R}/lift/complex/ref/ref_{n}.npz'
    if os.path.exists(p): d=np.load(p); put(f'h_{n}',boards2.spd(TODO3[n]()),d['hz'],d['z'])
os.chdir(R+'/lift/modal'); import own,mk
for k in '1,2,5,6,7,8'.split(','):
    m=own.module(k)
    for n in m.B:
        d=np.load(f'{R}/lift/own/exact_{k}_{n}.npz'); put(f'm{k}_{n}',mk.spd(m.B[n]),d['hz'],d['z'])
import own3; d=np.load(f'{R}/lift/own/exact_pins.npz')
for n in own3.B: put(f'p_{n}',mk.spd(own3.B[n]),own3.hz,d[n])
print(len(list(out.glob('*.spd'))))
