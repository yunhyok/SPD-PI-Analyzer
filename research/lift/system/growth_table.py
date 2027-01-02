"""python research/lift/system/growth_table.py NAME: error of every pass against the finest mesh of any growth, per probe"""
import sys,glob,numpy as np
name=sys.argv[1]; O=OUT+''; runs={f.rsplit('_',1)[1][:-4]:np.load(f) for f in sorted(glob.glob(f'{O}growth_{name}_*.npz'))}
fin=max(runs,key=lambda g: runs[g]['cells'][-1]); ref=runs[fin]['z'][-1]; print(name,'reference: growth',fin,runs[fin]['cells'][-1],'cells')
n=lambda a: np.sqrt((abs(a)**2).sum(axis=(-2,-1)))
for g,r in runs.items():
    for k in range(len(r['cells'])):
        e=100*n(r['z'][k]-ref)/n(ref); print(f'  g {g:5s} pass {k} {r["cells"][k]:8d} cells {r["seconds"][k]:6.1f} s change {100*r["change"][k]:6.3f} %  error per probe '+' '.join(f'{x:7.3f}' for x in e)+f'  worst {e.max():.3f}')
