from own4 import *
TREES['b + 3']=os.path.join(os.environ.get('TREES','trees'),'tree_c3')
B['PGGG_g1']=own1.B['PGGG_g1']
if __name__=='__main__': print('median/P90 %: open 4 bands | closed 4 bands'); report(B,np.geomspace(1e5,3e9,61),'own4b',trees={k:TREES[k] for k in ('b + 3',)})
