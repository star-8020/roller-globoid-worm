from strips import *
import warnings; warnings.filterwarnings("ignore")
RS=rol(40); B=tq(HX,ro=RS); print("baseline",B)
_,_,_,nn=frame(p,qe); NXv,NYv,NZv=[lambda Q,i=i:np.interp(Q,qe,nn[:,i]) for i in range(3)]
def show(n,l): l=np.array(l); print("%-52s mean %4.0f worst %4.0f  (%+.0f %%)"%(n,l[:,0].mean(),l[:,0].min(),(l[:,0].mean()/B[0]-1)*100))
rng=np.random.default_rng(1)
for A in (1,2,3,5): show(f"worm once-per-turn +-{A} um",[tq(HX,ew=lambda Q:A/1e3*np.sin(20*Q+f),ro=RS) for f in np.arange(8)*np.pi/4])
for A in (2,5,10): show(f"worm lead error +-{A} um over the 30 deg",[tq(HX,ew=lambda Q:s*A/1e3*Q/p.wrap,ro=RS) for s in (1,-1)])
for A in (2,5): show(f"worm bow {A} um",[tq(HX,ew=lambda Q:s*A/1e3*(Q/p.wrap)**2,ro=RS) for s in (1,-1)])
for A in (1,2,3,5): show(f"tooth random +-{A} um",[tq(HX,et=rng.uniform(-A,A,13)/1e3,ro=RS) for _ in range(12)])
for A in (5,10,20): show(f"wheel eccentric {A} um",[tq(HX,et=A/1e3*np.sin(np.arange(-6,7)*tp+f),ro=RS) for f in np.arange(8)*np.pi/4])
for A in (5,10,20): show(f"centre distance off {A} um",[tq(HX,ew=lambda Q:s*A/1e3*NYv(Q),ro=RS) for s in (1,-1)])
for A in (20,50): show(f"worm axial place off {A} um",[tq(HX,ew=lambda Q:s*A/1e3*NXv(Q),ro=RS) for s in (1,-1)])
for A in (20,50): show(f"wheel height off {A} um",[tq(HX,ew=lambda Q:s*A/1e3*NZv(Q),ro=RS) for s in (1,-1)])
# wear of the pin along one raceway, taper of pin
for A in (1,2,3):
    RR=np.linspace(-1,1,NR)
    show(f"pin taper +-{A} um over its length",[tq(HX+s*A/1e3*RR[None],ro=RS) for s in (1,-1)])
