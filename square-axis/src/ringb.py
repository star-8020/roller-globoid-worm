"""Same size of worm, but its body follows the ring (hourglass outside, barrel inside): best form for each ring size."""
import store
import sys,pickle,cma,numpy as np; from elast import *; import gen; from concurrent.futures import ProcessPoolExecutor
def mk(y,D0,ins,nt=33,ns=24):
    r0=D0/2; z2=int(round(2*np.pi*r0/22.)); r=z2*22./2/np.pi; da,z0,x0,b,xl,xh,s0,s1=y; a=r-da if ins else r+da; d=np.degrees; f=gen.F(a,z2/2,z2,r,z0,d(x0/r),b,-1,d((x0-xl)/r),d((x0+xh)/r),-s0,s1,D=4.,L=10.4,Rmax=r+40,nt=nt,ns=ns); f.taper*=-1 if ins else 1; return f
LO=np.array([25,-20,-25,-40,10,10,3,3.]); HI=np.array([75,20,25,40,60,60,34,34.]); SC=np.array([6,6,8,6,10,10,8,8.])
def cost(y,D0,ins,cap):
    pen=((np.maximum(0,LO-y)+np.maximum(0,y-HI))/SC).sum()*1; y=np.clip(y,LO,HI)
    try: f=mk(y,D0,ins,22,14); o=f.run(24)
    except Exception: return 10+pen
    T=np.abs(o[:,0])/f.r/20*1e3/1e3
    if not np.isfinite(T).all(): return 10+pen
    pen+=max(0,.15-f.taper)*30+max(0,f.rout-cap)*.3+max(0,28-f.rin)*.3+max(0,max(abs(f.x0),abs(f.x1))-57)*.1; return -(T.mean()+np.sort(T)[:2].mean())/2*10+pen
def go(a):
    D0,ins,cap,sd=a; s=-1 if ins else 1; v0=np.array([42,-3,0,12*s*(1 if sd%2==0 else 1),45,45,28,28.]); es=cma.CMAEvolutionStrategy(np.zeros(8),.4,dict(seed=sd+1,popsize=11,maxiter=60,verbose=-9)); es.optimize(lambda q: cost(v0+SC*q,D0,ins,cap)); y=np.clip(v0+SC*es.result.xbest,LO,HI); f=mk(y,D0,ins,45,30); o=f.run(120); T=np.abs(o[:,0]); _,e=study((f,None),.008,nph=8)
    return dict(D=D0,ins=ins,z2=f.z2,y=y,T=T.mean(),p5=np.percentile(T,5),n=o[:,1].mean(),rpm=f.rpm,rin=f.rin,rout=f.rout,x=max(abs(f.x0),abs(f.x1)),taper=f.taper,nE=e[:,1].mean(),TE=e[:,0].mean(),n0=e[:,4].mean(),n1=np.nanmean(e[:,2]),K=np.nanmean(e[:,3]))
if __name__=="__main__":
    J=[(D0,ins,58. if not ins else 52.,k) for k,(D0,ins) in enumerate((D,i) for D in eval(sys.argv[1]) for i in(False,True))]; R=[]
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(go,J): R.append(r); print({k:(np.round(v,1).tolist() if isinstance(v,np.ndarray) else v if isinstance(v,bool) else round(float(v),2)) for k,v in r.items()},flush=True)
    store.dump(R,sys.argv[2])
