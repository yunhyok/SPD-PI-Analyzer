from own3 import *
TREES['b + item 1']=os.path.join(os.environ.get('TREES','trees'),'tree_c1')
report(B,hz,'own3c',ref=ref,trees={k:TREES[k] for k in ('v0.4.0','b','b + item 1')})
