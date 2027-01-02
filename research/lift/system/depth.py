"""python research/lift/system/depth.py SPD top [HZ]: size, time and memory of the system at the start mesh, one thread"""
from lib import *
import resource, psutil, threading
path=Path(sys.argv[1]); top=float(sys.argv[2])*1e9; hz=float(sys.argv[3]) if len(sys.argv)>3 else 3e8; me=psutil.Process(); peak=lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
c=circuits.read_circuits(path); lay=layout.read_layout(path,c,lambda *a:None,None); base=me.memory_info().rss/2**20
t=time.time(); s=system.System(lay,c,solver._reference(lay,c),top); build=time.time()-t; held=me.memory_info().rss/2**20; top_build=peak()
Y=s.functions([hz],{k:m.impedance(np.array([hz])) for k,m in c.models.items()}); t=time.time(); k,b,raised=s.matrix(Y[0][0],Y[1][0],[y[0] for y in Y[3]]); tm=time.time()-t
t=time.time(); lu,nnz=system.factor(k[s.keep][:,s.keep],s.order); tl=time.time()-t; t=time.time(); x=lu(b[s.keep]); ts=time.time()-t; r=k[s.keep][:,s.keep]@x-b[s.keep]
print(f'{os.environ["TREE"].split("/")[-1]} {path.stem}: {s.count} unknowns {s.cells} cells {len(s.laws)} laws {sum(len(m.columns) for m in s.meshes)} zones, build {build:.1f} s, matrix {tm:.2f} s nnz {k.nnz/1e6:.2f} M, LU {tl:.2f} s nnz {nnz/1e6:.1f} M ({nnz/s.count:.0f} per unknown), solve {ts:.2f} s; memory MB: layout {base:.0f}, build peak {top_build:.0f}, model {held-base:.0f}, peak with solution {peak():.0f}; residual {abs(r).max():.1e}',flush=True)
np.save(OUT+f'depth_{path.stem}_{os.environ["TREE"].split("/")[-1]}_{hz:.0e}.npy',b[s.keep].T@x+np.diag(Y[2][0]))
