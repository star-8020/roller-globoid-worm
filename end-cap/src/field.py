"""tooth keep-out field in the worm frame past the + end: min clearance (mm) to the turning wheel. usage field.py A|B -> field_A.npz"""
from env import *
import time
nm=sys.argv[1]; F0={'A':(108,28),'B':(28,-62)}[nm]
x=np.arange(32,52.01,.4); r=np.arange(38,66.01,.5); ph=np.arange(F0[1],F0[0]+.1,2.)
out=np.empty((len(x),len(r),len(ph))); t0=time.time()
for k,p in enumerate(ph):
    f=np.radians(p); Xg,Rg=np.meshgrid(x,r,indexing='ij'); X=np.stack([Xg,-Rg*np.cos(f),-Rg*np.sin(f)],-1); m=np.full(Xg.shape,9.)
    for ps in range(0,720,2):      # wheel repeats after 9 deg = 180 deg of worm; two starts -> 360 is enough, 720 as a check
        if ps<360 and abs((ps+p+180)%360-180)<44: m=np.minimum(m,wheel_clear(rx(X,np.radians(ps)),np.radians(ps/20)))
    out[...,k]=m
np.savez(f'./work/field_{nm}.npz',x=x,r=r,ph=ph,c=out); print(nm,round(time.time()-t0),'s')
