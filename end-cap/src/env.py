"""Where may a roller of row A/B go past the raceway end? limit x for given (r, phi) against the turning wheel, worm frame"""
import sys; sys.path.insert(0,'./work/s320')
from loop import *
def clear_all(X, psis):
    """X (...,3) worm frame points; min clearance to the wheel over worm angles psi (wheel psi/20)"""
    m=np.full(X.shape[:-1],9.)
    for ps in psis: m=np.minimum(m, wheel_clear(rx(X,ps), ps/i))
    return m
if __name__=="__main__":
    import time; t0=time.time()
    ps=np.radians(np.arange(0,720,3.)); r=np.arange(43,64.1,1.); x=np.arange(33,54.1,.5)
    for phd in (103,90,80,70,60,50,40,16,0,-10,-20,-30,-40):
        ph=np.radians(phd); Xg,Rg=np.meshgrid(x,r,indexing='ij'); X=np.stack([Xg,-Rg*np.cos(ph),-Rg*np.sin(ph)],-1)
        # only psi where the point faces the wheel
        c=clear_all(X,[p for p in ps if abs((np.degrees(p)+phd+180)%360-180)<36]); 
        print('phi',phd,'tooth space at r:',[ (int(rr), float(x[c[:,k]<0].min()), float(x[c[:,k]<0].max())) for k,rr in enumerate(r) if (c[:,k]<0).any()][::3], round(time.time()-t0))
