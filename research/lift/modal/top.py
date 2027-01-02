"""Does the answer of lift b depend on the top frequency of the sweep? Pair i, facing rails iv, same-net stack vi, and P/Q/G."""
from mk import *
import own2
from val import board
import cases
def conv(name):
    b=cases.TODO[name](); b=dict(b); return b
import importlib.util
base=np.geomspace(1e5,1e9,41); tops=(1e9,3e9,1e10)
B={'PQG':own2.B['PQG'],'PQG_P':own2.B['PQG_P'],'GPQG_thin':own2.B['GPQG_thin'],'GPGQG':own2.B['GPGQG']}
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../../multilayer'))
for n in ('i','iv','vi','ii12'):
    c=cases.TODO[n](); kinds=''.join('G' if s[0]=='G' else s[0][0] for s in c['sheets']); B[n]=dict(c,kind=kinds,t=18e-6,er=4.0)
for tree in ('b','v0.4.0'):
    res={}
    for top in tops:
        hz=np.unique(np.r_[base,np.geomspace(1e9,top,12)]) if top>1e9 else base
        res[top]={k:v[:len(base)] for k,v in package(TREES[tree],B,hz,f'../top_{top:.0e}.npz').items()}
    for n in B:
        r=res[3e9][n]; s=np.sqrt(abs(r[:,0,0]*r[:,1,1])); row=[]
        for top in (1e9,1e10):
            z=res[top][n]; e=100*abs(np.einsum('fii->fi',z)-np.einsum('fii->fi',r))/abs(np.einsum('fii->fi',r)); t=100*abs(z[:,0,1]-r[:,0,1])/s; c=100*abs(closed(z)-closed(r))/abs(closed(r))
            row.append(f'top {top/1e9:g} GHz against 3 GHz: own max {e.max():8.3f}  transfer max {t.max():8.3f}  closed port max {c.max():8.3f} (at {base[c.argmax()]:.2e} Hz), median 0.1-1 GHz {np.median(c[base>=1e8]):7.3f}')
        print(f'{tree:7s} {n:10s}', '\n                   '.join(row),flush=True)
