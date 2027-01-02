"""Identities of the GND-only inductances: -1/2 mu |z| on balanced currents against the lifted form, 4 and 6 sheets."""
import numpy as np
rng=np.random.default_rng(0)
def full(z,J): return -0.5*np.einsum('i,ij,j',J,abs(z[:,None]-z[None]),J)
for D in ([.1,1.0,.1],[.1,.1,.1],[.2,.1,.5,.3,.1]):
    z=np.r_[0,np.cumsum(D)]; J=rng.normal(size=len(z)); J-=J.mean(); e=0; zz=list(z); I=list(J); txt=[]
    while len(zz)>3:                                       # lift the second sheet: its current returns in the two beside it
        d1,d2=zz[1]-zz[0],zz[2]-zz[1]; g=d1*d2/(d1+d2); w1=d2/(d1+d2); w3=d1/(d1+d2); j=I[1]; e+=g*j*j; txt.append(f'g={g:.4f}')
        I[0]+=w1*j; I[2]+=w3*j; del zz[1],I[1]
    e+=(zz[1]-zz[0])*I[0]**2+(zz[2]-zz[1])*I[2]**2
    print(D,'energy form',full(z,J),'lifted',e,'difference',e-full(z,J),txt,'last three (D1,0,D2) =',round(zz[1]-zz[0],4),0,round(zz[2]-zz[1],4))
    # the same as the cavity form: sum_c D_c (sum of currents above)^2
    print('   cavity form',sum(d*c*c for d,c in zip(D,np.cumsum(J)[:-1])))
