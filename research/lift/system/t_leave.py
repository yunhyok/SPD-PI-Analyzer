"""self-check of mesh.leave: the sum is one and the profile is that of the wire"""
from lib import *
import shapely as sh
from pi_analyzer.mesh import leave, triangulate
box=sh.box(0,0,10e-3,6e-3).difference(sh.Point(5e-3,3e-3).buffer(1.5e-3)); pts,f,ar,pins=triangulate(sh.segmentize(box,.1e-3),.1e-3,np.empty((0,2)))
xy=np.array([[0,3e-3],[4e-3,6e-3],[10e-3,.02e-3],[3.5e-3,3e-3]]); w=np.array([.1,.3,.2,.2])*1e-3
pl,v,s_=leave(pts,f,xy,w,50)
for i in range(4):
    m=pl==i; d=pts[v[m]]-xy[i]; r=np.linalg.norm(d,axis=1); print(i,m.sum(),s_[m].sum(),'largest',s_[m].max().round(4),'within one width',s_[m][r<=w[i]*1.0001].sum().round(3),'mean place',np.round((s_[m]@pts[v[m]])*1e3,3))
pl,v,s_=leave(pts,f,xy,w); print('reach 3:',np.bincount(pl))
