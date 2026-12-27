"""One pin place for the wheel; worm ground by the plain 20:1 motion but with the worm set off by dx, dy from its place."""
from strips import *
from scipy.optimize import differential_evolution
from concurrent.futures import ProcessPoolExecutor
import sys
RO2=rol(24); _,_,_,nn=frame(p,qe); NX,NY=RI((qe,),nn[:,0]),RI((qe,),nn[:,1])
def ewf(dx,dy): return lambda Q: dx*(NX(np.clip(Q,qe[0],qe[-1])[:,None])+.95)+dy*(NY(np.clip(Q,qe[0],qe[-1])[:,None])-.27)
SCW=np.array([1.,0.,1.,20.,20.,5.,5.,0.])
def val(v,full,mode):
    G=trace(np.r_[np.asarray(v[2:])*SCW] if mode else np.zeros(8)); return tq(G,ew=ewf(v[0]*2,v[1]),full=full,ro=RO2 if full else RO)
def cost(v,mode):
    try: t=val(v,True,mode); return -(t.min()+.2*t.mean())
    except Exception: return 0.
def run(a):
    s,mode=a; b=[(-1,1)]*(10 if mode else 2); r=differential_evolution(cost,b,args=(mode,),maxiter=60 if mode else 25,popsize=7 if mode else 12,seed=s,init='sobol'); return mode,r.x,val(r.x,False,mode)
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex:
        for m,x,t in ex.map(run,[(0,0),(0,1),(1,1),(2,1)]): print("wheel settings free" if m else "wheel pure","dx %.3f dy %.3f mm"%(x[0]*2,x[1]),(x[2:]*SCW).round(2) if m else "",t,flush=True)
    w=-(FX-FX[-1]).min(axis=(1)); print("needed hollow",np.round((w[::12,2]-w[:,2].min())*1e3))
