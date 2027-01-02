"""Design item 3 for exactly three GND sheets, (D1, 0, D2), in the package (scratch copy c2 = lift b + item 1 + this)."""
from mk import *
import own1, own2
TREES['b+1+3']=os.path.join(os.environ.get('TREES','trees'),'tree_c2')
B={**{k:v for k,v in own1.B.items() if k!='i_check' and k!='PGGG_g1'},**{k:v for k,v in own2.B.items() if k in ('GPGPG_same','GPGQG')}}
if __name__=='__main__': print('median/P90 %: open 4 bands | closed 4 bands'); report(B,np.geomspace(1e5,3e9,61),'own4',trees={k:TREES[k] for k in ('v0.4.0','b','b+1+3')})
