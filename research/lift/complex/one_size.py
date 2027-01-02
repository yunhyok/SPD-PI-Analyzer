"""python one_size.py TREE BOARD PICKLE: size, time and memory of the one system and its factor"""
import os,sys,pickle,resource
sys.dont_write_bytecode=True
if __name__=="__main__":
    sys.path.insert(0,os.path.abspath(sys.argv[1]))
    import numpy as np, whole, one as mono
    from whole import Whole
    if os.path.exists(sys.argv[3]): w=pickle.load(open(sys.argv[3],"rb"))
    else:
        w=Whole(sys.argv[2],np.geomspace(1e3,2e9,41)); w.__class__.__module__="whole"; pickle.dump(w,open(sys.argv[3],"wb"),4)
    mono.say("built", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20,"GB")
    s=mono.System(w)
    for f in (1e3,1e7,1e9): s.solve(f)
    mono.say("peak",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20,"GB")
