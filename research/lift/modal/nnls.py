"""Design item 3: four GND sheets. X_k + X_l ~ D_kl by non-negative least squares, and what it does to a port."""
from pins import *
from scipy.optimize import nnls
def fit(D,rel=False,far=0.0):
    """D: gaps between neighbouring GND sheets. rel: relative errors. far: weight of the pairs that are not neighbours"""
    n=len(D)+1; z=np.r_[0,np.cumsum(D)]; A=[]; b=[]
    for i in range(n):
        for j in range(i+1,n):
            wt=(1.0 if j==i+1 else far)/(z[j]-z[i] if rel else 1)
            if wt: r=np.zeros(n); r[i]=r[j]=wt; A.append(r); b.append(wt*(z[j]-z[i]))
    return nnls(np.array(A),np.array(b))[0]
def table(D):
    z=np.r_[0,np.cumsum(D)]*1e3; n=len(z); print('gaps',np.array(D)*1e3,'mm')
    for lab,kw in (('neighbours, equal weight',{}),('neighbours, relative',dict(rel=True)),('neighbours 1, others 0.1, equal',dict(far=.1)),('neighbours 1, others 0.1, relative',dict(rel=True,far=.1)),('all pairs, equal',dict(far=1.)),('all pairs, relative',dict(rel=True,far=1.))):
        x=fit(D,**kw)*1e3; e=[(i+1,j+1,100*((x[i]+x[j])/(z[j]-z[i])-1)) for i in range(n) for j in range(i+1,n)]
        print(f'  {lab:34s} X = {np.round(x,3)} mm; error of X_k+X_l: '+', '.join(f'{i}-{j} {v:+.0f}%' for i,j,v in e))
if __name__=="__main__":
  for D in ([.1e-3]*3,[.1e-3,1e-3,.1e-3],[.1e-3,.4e-3,.1e-3],[1e-3,.1e-3,1e-3],[.2e-3,.1e-3,.2e-3],[.1e-3,.2e-3,1e-3,.2e-3,.1e-3]): table(D)
