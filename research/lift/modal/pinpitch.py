"""Distance between the two pins of every port and of every circuit part, in the SPD files of the repository (plain text reading)."""
import re,sys,glob,math
def nodes(t):
    out={}
    for m in re.finditer(r'^(Node\S+?)(?:::(\S+))?\s+X = (-?[\d.eE+-]+)(\w*)\s+Y = (-?[\d.eE+-]+)(\w*)\s+Layer = (\S+)',t,re.M):
        k={'mm':1,'um':1e-3,'m':1e3,'cm':10,'':1e3}
        out[m[1]]=(float(m[3])*k.get(m[4],1),float(m[5])*k.get(m[6],1),m[7],m[2])
    return out
for f in sys.argv[1:]:
    t=open(f,encoding='latin-1').read(); n=nodes(t); d=[]
    for m in re.finditer(r'^(\S+)\s+PositiveTerminal\s+(.*?)NegativeTerminal\s+(.*?)(?=\n\S|\Z)',t,re.M|re.S):
        p=re.findall(r'(Node[^\s:]+)',m[2]); q=re.findall(r'(Node[^\s:]+)',m[3])
        v=[(math.hypot(n[a][0]-n[b][0],n[a][1]-n[b][1]),n[a][2],n[b][2]) for a in p for b in q if a in n and b in n]
        if v: d.append((m[1],)+min(v))
    print(f.split('/')[-1],len(n),'nodes',len(d),'ports:',' '.join(f'{x[0]}={x[1]:.3f}mm({x[2]}/{x[3]})' for x in d[:12]))
