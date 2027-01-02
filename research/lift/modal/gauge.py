"""The frequency-dependent share c1 of REPORT.md 1.1 (pair form, candidate G) against w - A of the lift with the thickness terms."""
from stack import *
import numpy as np
for d1,d2 in ((.1e-3,.1e-3),(.05e-3,.2e-3),(.1e-3,1.1e-3)):
    worst=0
    for f in np.geomspace(1e4,3e9,40):
        w=2*np.pi*f; jw=1j*w; s,t=SIG if 'SIG' in globals() else 5.8e7,18e-6
        zss,zst=slab(w,s,t); Z11=jw*MU*d1+2*zss; Z22=jw*MU*d2+2*zss; Z12=-zst; Y=np.linalg.inv([[Z11,Z12],[Z12,Z22]])
        c1=(Y[0,0]-Y[0,1])/(Y[0,0]+Y[1,1]-2*Y[0,1]); e=t*tau(w,s,t); a,b=d1+e,d2+e; D=a+b; w1,w2=b/D,a/D
        A1=(w1-w2)*zst/(2*zst+jw*MU*D); worst=max(worst,abs(c1-(w1-A1))/abs(c1))
    print(f'{d1*1e3:g}/{d2*1e3:g} mm: largest relative difference of c1 and w1 - A1 {worst:.1e}')
