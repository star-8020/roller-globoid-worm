import numpy as np,sys,itertools
from cand import *
from scipy.optimize import minimize
import numba; numba.set_num_threads(1)
from concurrent.futures import ProcessPoolExecutor
d=np.radians
def ev(x,a,r2,i,z2,lo,hi,D,L,w,full=False):
    b,g,t0=x
    try:
        c,er=generated(a,r2,i,g,d(b),d(t0),1,L,zmax=w/2*1.1); m=Mesh(c,a,r2,i,z2,g,d(lo),d(hi),D,L,w,nz=27,nth=31,ns=31) if not full else Mesh(c,a,r2,i,z2,g,d(lo),d(hi),D,L,w,nz=41,nth=61,ns=61); T,n,nt=m.bed(nph=18 if not full else 40)
    except Exception as e: return (0,)*5 if full else 0.
    if full: return T.min(),T.mean(),n.min(),n.mean(),nt.mean()
    return -(T.min()+.3*T.mean())
def job(k):
    a,r2,i,z2,lo,hi,D,L,w=k; best=None
    mid=d((lo+hi)/2); r=a/r2-np.cos(mid); b0=np.degrees(np.arctan2(r,np.sin(mid)))-(lo+hi)/2; ph=np.arctan2(r,np.sin(mid)); g0=np.cos(d(b0))*np.sin(mid)/(i*r*(a/r2)*np.sin(ph))
    for s in ((b0-3,g0*1.1,lo+6),(b0+1,g0,lo+4)):
        o=minimize(ev,s,args=k,method='Nelder-Mead',options=dict(maxfev=90,initial_simplex=np.array(s)+np.array([[0,0,0],[2,0,0],[0,.12*g0,0],[0,0,3]]),xatol=1e-4,fatol=.5))
        if best is None or o.fun<best.fun: best=o
    return k,best.x,(b0,g0),ev(best.x,*k,full=True)
def rpm(k): a,r2,i=k[:3]; return 4000/np.hypot(i*(a-r2*np.cos(d(k[5]))),r2)*30/np.pi
def show(r):
    k,x,s,o=r; print(f"a{k[0]} i{k[2]} z{k[3]} {k[4]}-{k[5]} D{k[6]} L{k[7]} w{k[8]} | b {x[0]:.1f} skew {np.degrees(x[1]):.2f} t0 {x[2]:.1f} (theory {s[0]:.1f} {np.degrees(s[1]):.2f}) | T {o[0]:.0f}/{o[1]:.0f} rollers {o[2]:.1f}/{o[3]:.1f} teeth {o[4]:.1f} rpm {rpm(k):.0f}",flush=True)
if __name__=="__main__":
    J=[]
    for w in (30,40,50,60): J.append((200,148,20,40,17,43,4,10.4,w))
    for i in (10,13.333,40): J.append((200,148,i,40,17,43,4,10.4,40))
    for lo,hi in ((8,30),(12,34),(12,38),(17,37),(20,45),(25,50)): J.append((200,148,20,40,lo,hi,4,10.4,40))
    for a in (180,190,215,230): J.append((a,148,20,40,17,43,4,10.4,40))
    for a,lo,hi in ((180,12,34),(180,8,30),(230,20,50)): J.append((a,148,20,40,lo,hi,4,10.4,40))
    with ProcessPoolExecutor(4) as ex:
        for r in ex.map(job,J): show(r)
