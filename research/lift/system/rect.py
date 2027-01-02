"""python research/lift/system/rect.py: squares between two lands on a rectangle with open edges: exact images against the lattice and the tree (narrow plate of seam3.py)"""
import sys, numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
H=201.5e-6; LAND=40e-6
def line(z,P): return -np.log(np.abs(2*np.sinh(np.pi*z/P)))/(2*np.pi)
def G(a,b,w,l,r=None,M=40):
    """potential at b of a unit source at a; Neumann rectangle l (x) by w (y); common constant left out"""
    s=0.0; P=2*w
    for m in range(-M,M+1):
        for sx in (1,-1):
            for sy in (1,-1):
                z=(b[0]-(sx*a[0]+2*l*m))+1j*(b[1]-sy*a[1])
                if r is not None and m==0 and sx==1 and sy==1: s+=-(np.log(2*np.pi*r/P))/(2*np.pi)
                else: s+=line(z,P)
    return s
def squares(a,b,w,l,r):
    return G(a,a,w,l,r)+G(b,b,w,l,r)-2*G(a,b,w,l)
def lattice(a,b,w,l,h):
    nx,ny=round(l/h),round(w/h); n=(nx+1)*(ny+1); id=np.arange(n).reshape(ny+1,nx+1)
    wx=np.ones((ny+1,nx)); wx[[0,-1]]=.5; wy=np.ones((ny,nx+1)); wy[:,[0,-1]]=.5
    i=np.r_[id[:,:-1].ravel(),id[:-1].ravel()]; j=np.r_[id[:,1:].ravel(),id[1:].ravel()]; v=np.r_[wx.ravel(),wy.ravel()]
    K=sparse.coo_matrix((np.r_[v,v,-v,-v],(np.r_[i,j,i,j],np.r_[i,j,j,i])),shape=(n,n)).tocsc()[1:,1:]
    f=np.zeros(n); p=id[round(a[1]/h),round(a[0]/h)]; q=id[round(b[1]/h),round(b[0]/h)]; f[p]+=1; f[q]-=1
    u=np.r_[0,splu(K).solve(f[1:])]; return u[p]-u[q]
if __name__=='__main__':
    for name,plate in (('narrow',(21,24,28,26)),('wide',(15,15,34,35))):
        x0,y0,x1,y1=plate; l,w=(x1-x0)*H,(y1-y0)*H; a=((27-x0)*H,(25-y0)*H); b=((22-x0)*H,(25-y0)*H)
        for n in (1,2,5,10,20):
            e=squares(a,b,w,l,LAND/n); g=lattice(a,b,w,l,H/n)
            print(name,n,f'exact {e:.5f} lattice {g:.5f} ({100*(g/e-1):+.3f} %)')
