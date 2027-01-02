"""The modal reference of my own boards against exact25d.py itself."""
from mk import *
import exact25d, own1, own2
hz=np.array([1e5,1e7,2e8,1.1e9,2.7e9])
for name,b in {**own1.B,**own2.B}.items():
    a=reference(b,hz); m=exact25d.Model({**b,'via_radius':LAND},H); z=m.solve(hz); s=np.sqrt(abs(np.einsum('fii->fi',z)))
    print(f'{name:12s} max |dZij| / sqrt(ZiiZjj) {(abs(a-z)/(s[:,:,None]*s[:,None,:])).max():.1e}',flush=True)
