"""base8 with N round openings (radius 1.2 mm, 4.5 mm2) in its upper GND sheet: python holes.py SRC OUT N [RADIUS_MM]"""
import re,sys,numpy as np
src,out,n=sys.argv[1],sys.argv[2],int(sys.argv[3]); r=float(sys.argv[4]) if len(sys.argv)>4 else 1.2
t=open(src).read()
xy=np.array([(float(a),float(b)) for a,b in re.findall(r"X = ([\d.]+)mm Y = ([\d.]+)mm",t)])
m=re.search(r"\.Shape Gnd2\n(.*?)\.EndShape",t,re.S); box=m.group(1)
w,h=map(float,re.search(r"Box1::GND\+ 0mm 0mm ([\d.]+)mm ([\d.]+)mm",box).groups())
g=np.stack(np.meshgrid(np.arange(4,w-3,3.2*r),np.arange(4,h-3,3.2*r)),-1).reshape(-1,2)
g=g[[np.hypot(*(xy-p).T).min()>r+0.5 for p in g]]
rng=np.random.default_rng(1); g=g[rng.permutation(len(g))[:n]]
new=box+"".join(f"Circle{k+5000}::GND- {x:.4f}mm {y:.4f}mm {2*r:.3f}mm\n" for k,(x,y) in enumerate(g))
open(out,"w").write(t.replace(box,new)); print(len(g),"openings")
