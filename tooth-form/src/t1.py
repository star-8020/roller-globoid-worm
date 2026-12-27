import numpy as np,time
from cand import *
d=np.radians
def rep(name,a,r2,i,z2,g,beta,th0,lo,hi,D,L,w,S=1):
    c,er=generated(a,r2,i,g,d(beta),d(th0),S,L,zmax=max(26,w/2*1.05)); t=time.time(); m=Mesh(c,a,r2,i,z2,g,d(lo),d(hi),D,L,w,S); T,n,nt=m.bed()
    print(f"{name}: fit err {er*1e3:.2f}um  T min {T.min():.0f} mean {T.mean():.0f}  loaded rollers min {n.min():.1f} mean {n.mean():.1f} teeth {nt.mean():.1f} | gap um max {m.G.max()*1e3:.0f} median {np.median(m.G)*1e3:.1f}  {time.time()-t:.2f}s",flush=True); return m
