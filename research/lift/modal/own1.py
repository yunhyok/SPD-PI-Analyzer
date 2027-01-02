from mk import *
hz=np.geomspace(1e5,3e9,61)
S=STITCH12
B={
 'i_check':column('PG',[.1e-3],[(P1,0,1),(P2,0,1)]),
 'GPGG_g2':column('GPGG',[.1e-3]*3,[(P1,1,2),(P2,1,2)],[(S,0,2),(S,2,3)]),
 'GPGG_g3':column('GPGG',[.1e-3]*3,[(P1,1,3),(P2,1,3)],[(S,0,2),(S,2,3)]),
 'GGPG_g3':column('GGPG',[.1e-3]*3,[(P1,2,3),(P2,2,3)],[(S,0,1),(S,1,3)]),
 'PGGG_g1':column('PGGG',[.1e-3]*3,[(P1,0,1),(P2,0,1)],[(S,1,2),(S,2,3)]),
 'PGGG_g3':column('PGGG',[.1e-3]*3,[(P1,0,3),(P2,0,3)],[(S,1,2),(S,2,3)]),
}
if __name__=="__main__": print("median/P90 %: open 4 bands | closed 4 bands")
if __name__=="__main__": report(B,hz,"own1")
