from mutual import *
hz=np.geomspace(1e5,3e9,41)
S=STITCH12; T=18e-6
V={'decoupled, Q transp.':dict(),**{f'dY, lowest {k}':dict(mutual='low',kept=k) for k in (5,20,100)},'dY, all modes':dict(mutual='all')}
def col(nets,gaps,ports,ties): 
    b=column(nets,gaps,ports,ties); return Stack(['G' if c=='G' else 'P' for c in nets],T,gaps),b['ports'],b['ties'],[i for i,c in enumerate(nets) if c!='G']
# same net on two layers 0.05 mm apart, GND 1 mm away: strong coupling between the two sheets
run('PP_G thin',*col('PPG',[.05e-3,1e-3],[(P1,0,2),(P2,0,2)],[(S,0,1)]),V)
run('PP_G thin,B',*col('PPG',[.05e-3,1e-3],[(P1,1,2),(P2,0,2)],[(S,0,1)]),V)
# two nets 0.05 mm apart between GND sheets 0.5 mm away
run('G/P/Q/G thin',*col('GPQG',[.5e-3,.05e-3,.5e-3],[(P1,1,0),(P2,1,0)],[(S,0,3)]),V)
# P and Q ports 1 mm apart (5 lattice steps)
near=(P1[0]+5*H,P1[1])
run('G/P/Q/G near',*col('GPQG',[.1e-3]*3,[(P1,1,0),(near,2,3)],[(S,0,3)]),V)
