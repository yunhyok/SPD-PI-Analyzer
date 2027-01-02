from modal3 import *
hz=np.geomspace(1e4,3e9,23)
def rel(z,r): return abs(closed(z)-closed(r))/abs(closed(r))
for name in ('PGP_same','GPGPG_same'):
    b=own2.B[name]; r=reference(b,hz); z=hier3(b,hz,see=first_gnd)
    print(name,' '.join(f"{h/1e6:.3g}:{100*e:.2f}" for h,e in zip(hz,rel(z,r))))
# thicker copper
for t in (35e-6,70e-6):
    b=dict(own2.B['PGP_same']); b['t']=np.full(3,t); r=reference(b,hz); z=hier3(b,hz,see=first_gnd)
    print('PGP_same copper',t,' '.join(f"{h/1e6:.3g}:{100*e:.2f}" for h,e in zip(hz,rel(z,r))))
