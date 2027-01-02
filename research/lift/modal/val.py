import numpy as np, sys
from board import *
import cases
from cases import H,LAND,P1,P2,STITCH12,STITCH4,NEAR
T=18e-6; R=__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'../ref/ref_%s.npz')
def board(name):
    b=cases.TODO[name](); k=''.join('G' if s[0]=='G' else s[0] for s in b['sheets'])
    st=Stack(['G' if x=='G' else 'P' for x in k],T,b['gaps']); return st,b['ports'],b.get('ties',[]),[i for i,x in enumerate(k) if x!='G']
if __name__=='__main__':
    for name in ('i','ii0','ii12','iia','iib','v12','vt','vi','iv','iiih'):
        st,ports,ties,rails=board(name); d=np.load(R%name); pick=np.arange(0,len(d['hz']),12); z=solve_exact(st,d['hz'][pick],ports,ties); r=d['z'][pick]
        s=np.sqrt(abs(np.einsum('fii->fi',r))); print(name, 'max |dZij|/sqrt(ZiiZjj)', (abs(z-r)/(s[:,:,None]*s[:,None,:])).max())
