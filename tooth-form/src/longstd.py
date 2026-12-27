"""Standard form with a longer worm (as in an ordinary globoid pair), second calculation."""
from verify import run; from opt6 import *
for wr,b,w in ((15,16,54),(18,16,54),(22.5,16,54),(25.5,16,54),(25.5,25.5,54),(30,16,54)):
    best=None
    for t0 in (-wr,-wr+3,-wr+6):
        c,_=generated(200,148,20,0.,d(b),d(t0),1,10.4,zmax=min(30,.93*(200-148*np.cos(d(wr))))); m=Mesh(c,200,148,20,40,0.,d(-wr),d(wr),4,10.4,w); o=discrete(m,nph=30); 
        if best is None or o[:,0].min()>best[0]: best=(o[:,0].min(),t0)
    print(f'standard, worm covers {2*wr} deg, flank {b}, thread tip left for dropping in {tipT(b,wr,148,40,4)-4.2:.1f} mm:',end=' '); run(200,148,20,40,0.,b,best[1],-wr,wr,4,10.4,w,nph=15)
