"""Cylindrical rack worm (r 40, lead 44, 2 starts, 4 x 11.8) against a ring of pitch radius r: external and internal; tooth = envelope of that worm."""
import store
import sys; from elcyl import *; from concurrent.futures import ProcessPoolExecutor
def mk(D0,ins,beta=15.,rp=0.):
    r=D0/2; pit=22.; z2=int(round(2*np.pi*(r+rp)/pit)); i=z2/2; r_=z2*pit/2/np.pi-rp; a=r_-40 if ins else r_+40; q=55/(i*gen.KL); best=None
    for sd in(1,-1):
        for b in(beta,-beta):
            f=gen.F(a,i,z2,r_,0.,0.,b,sd,-np.degrees(q),np.degrees(q),-33.,33.,D=4.,L=10.4,Rmax=r_+40,nt=61,ns=34); t=f.taper*(-1 if ins else 1)
            if t>0 and f.n[0]>0: best=f
    return best
def go(a):
    D0,ins,rp,nph=a; f=mk(D0,ins,rp=rp); o=f.run(40); T=np.abs(o[:,0]); r=dict(D=D0,ins=ins,rp=rp,z2=f.z2,T=T.mean(),p5=np.percentile(T,5),n=o[:,1].mean(),rpm=f.rpm)
    if nph:
        s,e=study((np.zeros(9),0),.008,nph=nph) if 0 else study((f,None),.008,nph=nph); r.update(nE=e[:,1].mean(),TE=e[:,0].mean(),n0=e[:,4].mean(),n1=np.nanmean(e[:,2]),K=np.nanmean(e[:,3]))
    return r
def best(a):
    D0,ins=a; R=[go((D0,ins,rp,0)) for rp in(-6,-3,0,3,6)]; b=max(R,key=lambda r:r['T']); return go((D0,ins,b['rp'],8 if D0<5000 else 4))
if __name__=="__main__":
    J=[(D0,ins) for D0 in(320,400,500,650,800,1200,30000) for ins in(False,True)]; Q=[]
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(best,J): Q.append(r); print({k:(round(float(v),1) if not isinstance(v,bool) else v) for k,v in r.items()},flush=True)
    store.dump(Q,'rc.pkl')
