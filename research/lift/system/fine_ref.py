"""python research/lift/system/fine_ref.py N NAME..: reference at pitch H/N with land radius LAND/N and the via impedance of the program"""

from lib import *
sys.path[:0]=[R+'/lift/complex',R+'/lift',R+'/lift/refs2',R+'/multilayer',R+'/ref25d']
import numpy as np
from cases3 import TODO3
from cases import H, LAND
from exact2 import Model, MU
import boards2
HZ=np.array([1e5,1e6,3e7,1e8,3e8,6e8,1e9,1.3e9,1.7e9,2.2e9,3e9])
O=OUT+'fine/'; os.makedirs(O,exist_ok=True)
def cut(b,n):
    b=dict(b); b['ties']=[(x,y,i,j,r/n) for x,y,i,j,r in b['ties']]; b['via_radius']=LAND/n; return b
def tie(w,length,radius):   # solid round wire as in the program: between the middles of the sheets, slab law with skin MU sigma r^2/4
    u=np.sqrt(1j*w*MU*5.8e7*radius**2/4); return (length+18e-6)/(5.8e7*np.pi*radius**2)*u/np.tanh(u)
n=int(sys.argv[1])
for name in sys.argv[2:]:
    b=cut(TODO3[name](),n); open(f'{O}{name}_{n}.spd','w').write(boards2.spd(b))
    t=time.time(); m=Model(b,H/n); z=m.solve(HZ,tie_z=tie); np.savez(f'{O}{name}_{n}.npz',hz=HZ,z=z); print(name,n,m.free.sum(),f'{time.time()-t:.0f} s',flush=True)
