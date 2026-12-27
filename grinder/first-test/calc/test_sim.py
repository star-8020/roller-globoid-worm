"""Can the half-turn test see what grinding would get? Random drives, the test run on each, compared with their true error."""
import numpy as np
from drive import um,R,r,g
FULL=2*np.pi
def drive(rng,s=1.):
    """error of the slow axis (um at the flank) as a function of the worm angle; sizes assumed: s=1 is about 0.6 of the N5 limits"""
    A=[(n,s*a*rng.uniform(.2,1),rng.uniform(0,FULL)) for n,a in ((1,1.4),(2,.5),(3,.3),(4,.2))]; B=(1/g,s*1.8*rng.uniform(.2,1),rng.uniform(0,FULL)); C=(1/g,.59*2*rng.uniform(0,1),rng.uniform(0,FULL)); mesh=(24,.3*s,rng.uniform(0,FULL)); lin=rng.normal(0,6)/(5/3*FULL); bow=rng.normal(0,.6)
    f=lambda w:sum(a*np.sin(n*w+p) for n,a,p in A+[B,C,mesh])+lin*w+bow*(w/(5/6*FULL))**2; return f
def test(f,rng,ball=.45,dial=.6,fric=.8,pin=2.):
    rep,lin=[],[]; bs=rng.normal(0,ball,40)                       # place errors of the ball plate; pin: worm angle not exactly half a turn (um at r 60)
    pe=rng.normal(0,pin)*1e-3/60*R/R
    for m in range(8):
        w0=-FULL+m*FULL/8-FULL/16*7; w=w0+np.arange(5)*np.pi+pe*(np.arange(5)%2); s=rng.integers(0,40); x=f(w)+um(pe*(np.arange(5)%2))/20+bs[(s+np.arange(5))%40]+rng.normal(0,dial,5)+rng.normal(0,fric,5)
        rep.append((x[0]-2*x[1]+2*x[2]-2*x[3]+x[4])/8); lin.append((x[4]-x[0])/2)   # um per turn
    m=np.arange(8)*np.pi/4; rep=np.array(rep); a=2/8*(rep*np.cos(m)).sum(); b=2/8*(rep*np.sin(m)).sum(); return np.hypot(a,b),np.mean(lin),np.abs(rep).max()
def true(f):
    w=np.linspace(-5/6*FULL,5/6*FULL,2001); y=f(w); X=np.stack([w**0,w,np.sin(w),np.cos(w)],1); c=np.linalg.lstsq(X,y,rcond=None)[0]; z=y-X[:,:2]@np.linalg.lstsq(X[:,:2],y,rcond=None)[0]; return np.hypot(c[2],c[3]),np.ptp(z)/2,c[1]*FULL
if __name__=="__main__":
    rng=np.random.default_rng(0); D=[]
    for _ in range(3000):
        f=drive(rng,rng.uniform(.2,2)); D.append((*test(f,rng),*true(f)))
    a,l,mx,ta,tp,tl=np.array(D).T
    print("once-a-turn error: test minus truth, sd %.2f um; ratio per turn: sd %.2f um"%((a-ta).std(),(l-tl).std()))
    for lim in (1.,1.5,2.): 
        ok=a<=lim; print("test says <= %.1f um: %.0f %% of drives; their whole error after trimming, median +-%.1f, 90 %% below +-%.1f um; once-a-turn part truly above %.1f in %.0f %%"%(lim,ok.mean()*100,np.median(tp[ok]),np.percentile(tp[ok],90),lim+.5,(ta[ok]>lim+.5).mean()*100))
    f0=lambda w:0*w; z=np.array([test(f0,rng)[0] for _ in range(500)]); print("a perfect drive would read %.2f um, 95 %% below %.2f"%(z.mean(),np.percentile(z,95)))
