"""python research/lift/system/big.py SPD [top GHz] [hz ..]: time and size of one system"""
from lib import *
import resource,cProfile,pstats
path=Path(sys.argv[1]); top=float(sys.argv[2])*1e9 if len(sys.argv)>2 else 2e9
t=time.time(); c=circuits.read_circuits(path); lay=layout.read_layout(path,c,lambda *a:None,None); print(f'read {time.time()-t:.1f} s', len(c.ports),'ports',len(c.parts),'parts', {k:(len(n.nodes),len(n.lines),len(n.sheets)) for k,n in lay.nets.items()},flush=True)
pr=cProfile.Profile() if os.environ.get('PROF') else None
t=time.time()
if pr: pr.enable()
s=system.System(lay,c,solve_s.common(lay,c),top)
if pr: pr.disable(); pstats.Stats(pr).sort_stats('cumtime').print_stats(45)
print(f'build {time.time()-t:.1f} s', getattr(s,'matched',0),'of',getattr(s,'asked',0),'places are vertices ·', s.count,'unknowns',s.names,'points',s.cells,'cells',len(s.specs),'laws','levels',len(s.levels),'pieces',len(s.stack.pieces), 'rss',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True)
for w in sorted(s.warnings): print('  !',w)
for hz in map(float,sys.argv[3:] or ['1e6','3e8']):
    models={k:m.impedance(np.array([hz])) for k,m in c.models.items()}
    t=time.time(); adm,share,front,bund=s.functions([hz],models); k,b,_=s.matrix(adm[0],share[0],[y[0] for y in bund]); t1=time.time(); k=k[s.keep][:,s.keep]; lu=system.factor(k,s.order); t2=time.time(); x=lu(b[s.keep]); t3=time.time(); z=b[s.keep].T@x+np.diag(front[0])
    w=np.linalg.eigvalsh((z+z.conj().T)/2)
    print(f'{hz:.3g} Hz  matrix {t1-t:.2f} s nnz {k.nnz}  LU {t2-t1:.2f} s  solve {t3-t2:.2f} s  residual {abs(k@x-b[s.keep]).max():.1e}  Zdiag {np.round(np.diag(z)[:4]*1e3,3)} mOhm least eig {w[0]:.2e} of {w[-1]:.2e}  rss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024} MB',flush=True)
