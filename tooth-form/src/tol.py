import pickle,sys; from final import *
from concurrent.futures import ProcessPoolExecutor
def pert(s,dv,om,nph,err=None):
    """assembly error: worm moved by dv (mm) and turned by om (rad) about its centre; first order in the roller normal"""
    s0=np.cross
    f=s; import verify2 as V; return V.solve(f,nph=nph,err=err)
f=Form(**{**P,'dt':.15}); f.table(); f.za=-14.; f.step=clearstep(f,.1)[0]
import verify2 as V
src=open('verify2.py').read(); 
def solveP(dv=(0,0,0),om=(0,0,0),err=None,nph=16):
    f.dv=np.array(dv,float); f.om=np.array(om,float); return V.solve(f,nph=nph,err=err)
def job(a): n,kw=a; r=solveP(**kw); return n,r[:,0].min(),r[:,0].mean(),r[:,1].mean()
J=[('none',{}),('centre distance +10 um',dict(dv=(0,.01,0))),('centre distance -10 um',dict(dv=(0,-.01,0))),('centre distance +20 um',dict(dv=(0,.02,0))),('wheel axial +20 um',dict(dv=(0,0,.02))),('wheel axial -20 um',dict(dv=(0,0,-.02))),('skew +0.01 deg',dict(om=(0,np.radians(.01),0))),('skew -0.01 deg',dict(om=(0,np.radians(-.01),0))),('tilt in wheel plane 0.01 deg',dict(om=(0,0,np.radians(.01))))]
if __name__=='__main__':
    with ProcessPoolExecutor(2) as ex:
        for n,a,b,c in ex.map(job,J): print(f"{n:34s} T {a:.0f}/{b:.0f} rollers {c:.1f}",flush=True)
