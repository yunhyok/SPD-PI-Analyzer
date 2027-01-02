"""One GND sheet, rail on the first sheet, GND pin beside the power pin (the structure of a_plain). Exact: pins3.solve3 (outer face of the rail as a cavity without height)."""
from mk import *
import pins3, pins
hz=np.geomspace(1e5,3e9,61); S=STITCH12; q=pins.q
def B_(nets,gaps,k,pin,near):
    gnd=[i for i,c in enumerate(nets) if c=='G']; S2=[(x,y) for x,y in S]+([q(P1,k),q(P2,k)] if near else [])
    b=column(nets,gaps,[(P1,0,pin),(P2,0,pin)],[(S2,a,c) for a,c in zip(gnd[:-1],gnd[1:])]); b['pins']=[q(P1,k),q(P2,k)]; b['pin']=pin; return b
B={'PG_.1':B_('PG',[.1e-3],4,1,0),'PG_.1_2mm':B_('PG',[.1e-3],10,1,0),'PG_.4':B_('PG',[.4e-3],4,1,0),'PGG_.1':B_('PGG',[.1e-3]*2,4,1,1)}
def ref(b,hz):
    st=Stack(['G' if c=='G' else 'P' for c in b['kind']],b['t'],b['gaps']); return pins3.solve3(st,hz,[(p[:2],p2) for p,p2 in zip(b['ports'],b['pins'])],b['ties'],'exact',b['pin'])
V=os.environ.get('TREES','trees')+'/'
if __name__=='__main__':
    print('rail on the first sheet, pins apart (4 x 0.2015 = 0.81 mm, 10 x = 2.02 mm). median/P90 %: open 4 bands | closed 4 bands')
    report(B,hz,'own8',ref=ref,trees={'v0.4.0':TREES['v0.4.0'],'b':TREES['b'],'b + item 1':V+'tree_c1','b, X = 0 on G1':V+'tree_c5'})
