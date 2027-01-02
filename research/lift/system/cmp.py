"""python research/lift/system/cmp.py LABEL [LABEL ..] [-a]: medians (open | closed) per band of every board; without -a only boards with a value > 1 or differing"""
import os,re,sys,numpy as np
OUT=os.environ.get('OUT','../one-system-out')+'/'
O=OUT+''
labels=[a for a in sys.argv[1:] if a!='-a']; allb='-a' in sys.argv
pair=re.compile(r'([\d.]+)/\s*([\d.]+)')
def read(kind,L):
    got={}; name=None
    try: text=open(f'{O}{kind}_{L}.txt').read().splitlines()
    except FileNotFoundError: return got
    for line in text:
        if kind in('all33','refs3'):
            if line.startswith('=='): continue
            name=line.split()[0]; p=pair.findall(line)
        else:
            if ' exact ' in line: name=line.split()[0]; continue
            p=pair.findall(line.split('  R ')[0])
        if len(p)>=8: got[name]=np.array(p[:8],float)
    return got
for kind in('all33','own','pins','refs3'):
    data=[read(kind,L) for L in labels]; names=list(dict.fromkeys(n for d in data for n in d))
    print('==',kind)
    for L,d in zip(labels,data):
        m=np.array([v[:,0] for v in d.values()]); q=np.array([v[:,1] for v in d.values()])
        if len(m): print(f'   {L:10s} median over boards '+' '.join(f'{x:6.2f}' for x in np.median(m,0)[:4])+' | '+' '.join(f'{x:6.2f}' for x in np.median(m,0)[4:])+'   worst '+' '.join(f'{x:6.1f}' for x in m.max(0)[:4])+' | '+' '.join(f'{x:6.1f}' for x in m.max(0)[4:]),f'  n={len(m)}')
    for n in names:
        rows=[d.get(n) for d in data]
        if not allb and all(r is not None and r[:,0].max()<1 and r[[0,1,2,4,5,6],0].max()<0.5 for r in rows): continue
        for L,r in zip(labels,rows):
            if r is not None: print(f'{n:28s} {L:8s} '+' '.join(f'{a:6.2f}/{b:5.1f}' for a,b in r[:4])+' | '+' '.join(f'{a:6.2f}/{b:5.1f}' for a,b in r[4:]))
