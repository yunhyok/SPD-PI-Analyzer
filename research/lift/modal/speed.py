import time
from val import *
st,ports,ties,rails=board('ii12'); hz=np.array([1e6,1e8]); t=time.time(); z=solve_exact(st,hz,ports,ties); print((time.time()-t)/2,'s exact'); t=time.time(); y=solve_lift(st,hz,ports,ties,rails,height='eff',own='st',X='diag',shunt='exact'); print((time.time()-t)/2,'s lift', abs(y/z-1).max())
d=np.load(R%'ii12'); k=[abs(d['hz']-h).argmin() for h in hz]; print(d['hz'][k])
