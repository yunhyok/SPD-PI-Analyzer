"""Package run: prototype b with X = (0, mu D) (the GND sheet of the pins is the top one) on the boards with pins apart, and on the benchmark sandwich with pins at one xy."""
from own3 import *
TREES['b, X = (0, D)']=os.path.join(os.environ.get('TREES','trees'),'tree_c4')
report(B,hz,'own3d',ref=ref,trees={k:TREES[k] for k in ('v0.4.0','b','b, X = (0, D)')})
