"""What a set of plausible errors costs in torque (same model, same limit of 2000 MPa)."""
from strips import *
RS=rol(30); G0=FX[[int(round((x+15)*4)) for x in (15,10.5,6)]]; base=tq(HX,ro=RS); _,_,_,nn=frame(p,qe); NYv=lambda Q:np.interp(Q,qe,nn[:,1]); rng=np.random.default_rng(3); RR=np.linspace(-1,1,NR)
def case(name,cyc,lead,bow,tooth,taper,places,cd,ecc,n=60):
    out=[]; u=lambda A:rng.uniform(-A,A)/1e3
    for _ in range(n):
        c,f,l,b,t1,t2,y,e,f2=u(cyc),rng.uniform(0,6.28),u(lead),u(bow),u(taper),u(taper),u(cd),ecc/1e3*rng.uniform(0,1),rng.uniform(0,6.28)
        G=np.min([G0[0],G0[1]+u(places),G0[2]+u(places)],0)+t2*RR
        out.append(tq(G,ew=lambda Q:c*np.sin(20*Q+f)+l*Q/p.wrap+b*(Q/p.wrap)**2+y*NYv(Q),et=rng.uniform(-tooth,tooth,13)/1e3+e*np.sin(np.arange(-6,7)*tp+f2),ro=RS)[0])
    o=np.array(out); print("%-28s median %3.0f %%  (10..90 %%: %3.0f..%3.0f) of the error-free %d"%(name,np.median(o)/base[0]*100,*np.percentile(o,[10,90])/base[0]*100,base[0]))
import sys
case("steel band, after trimming",1.5,4,3,2,1,1.5,5,5)
case("steel band, first try",3,10,5,3,2,3,10,10)
case("bought worm gear set",10,15,5,2,1.5,2,10,5)
case("bought rotary table",5,10,5,2,1.5,2,10,10)
case("encoders",1,2,2,2,1,1.5,5,5)
