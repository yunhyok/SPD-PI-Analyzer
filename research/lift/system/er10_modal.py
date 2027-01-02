from modal3 import *
import own6 as m6; hz=np.array([1e6,1e8,1e9,2.128e9,3e9])
for n in m6.B:
    b=m6.B[n]
    if isinstance(b.get('er'),(int,float)): b=dict(b,er=[b['er']]*(len(b['gaps'])))
    r=reference(b,hz); z=hier3(b,hz,see=second_gnd); z2=hier3(b,hz,see=second_gnd,electric='plain')
    e=[np.linalg.norm(z[k]-r[k])/np.linalg.norm(r[k]) for k in range(len(hz))]; e2=[np.linalg.norm(z2[k]-r[k])/np.linalg.norm(r[k]) for k in range(len(hz))]
    print(f'{n:22s} exact shares '+' '.join(f'{x:.1e}' for x in e)+'   charge divided like the current '+' '.join(f'{x:.1e}' for x in e2),flush=True)
