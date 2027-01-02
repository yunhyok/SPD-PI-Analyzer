from mk import *
hz=np.geomspace(1e5,3e9,61)
S=STITCH12
B={
 'PGP_same':column('PGP',[.1e-3]*2,[(P1,0,1),(P2,0,1)],[(S,0,2)]),              # one net on both sides of one GND sheet
 'GPGPG_same':column('GPGPG',[.1e-3]*4,[(P1,1,0),(P2,1,0)],[(S,0,2),(S,2,4),([(x+8*H,y+8*H) for x,y in S],1,3)]),
 'PQG':column('PQG',[.1e-3]*2,[(P1,0,2),(P2,1,2)]),
 'PQG_P':column('PQG',[.1e-3]*2,[(P1,0,2),(P2,0,2)]),
 'GPQG_thin':column('GPQG',[.5e-3,.05e-3,.5e-3],[(P1,1,0),(P2,1,0)],[(S,0,3)]),
 'GPGQG':column('GPGQG',[.1e-3]*4,[(P1,1,0),(P2,1,0)],[(S,0,2),(S,2,4)]),
}
if __name__=='__main__': print('median/P90 %: open 4 bands | closed 4 bands'); report(B,hz,'own2')
