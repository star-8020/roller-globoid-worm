import copy; from final import *; from scipy.interpolate import RegularGridInterpolator as RI
from concurrent.futures import ProcessPoolExecutor
f=Form(**P); f.table()
def strip(qd):
    q=np.radians(qd); pts=[]
    for t in np.linspace(q-np.radians(62)/f.i,q+np.radians(62)/f.i,63):
        X=np.array([Ro.from_rotvec(f.e*(f.i*(t-q))).as_matrix()@(Wh(q)@(f.C+y*f.u)-f.O)+f.O for y in np.linspace(-12,12,13)]); pts.append(X@Wh(t))
    X=np.array(pts).reshape(-1,3); X=X[(np.abs(X[:,2])<f.w/2+4)]; Z,R=np.meshgrid(f.z,f.RR,indexing='ij'); return CT(X[:,[2,1]],X[:,0],fill_value=np.nan)(Z,R)
def job(qs):
    H=np.nanmax(np.array([strip(q) for q in qs]),0); g=copy.copy(f); g.Hi=RI((f.z,f.RR),H,bounds_error=False,fill_value=np.nan); m=(np.abs(f.vv)<5)[None]&np.isfinite(H)&np.isfinite(f.H)&(np.abs(f.z)<27)[:,None]; return qs,say(solve(g,nph=20)),np.nanmax((f.H-H)[m])*1e3
if __name__=="__main__":
    r=solve(f,nph=40); print('all worm positions',say(r)); print('worm torque ratio',(r[:,7:10]@f.e).mean()/r[:,0].mean()/1e3)
    J=[(24,),(43,),(24,43),(24,33,43),(24,29,38,43),(24,28,33,38,43),(24,26,28,31,34,37,40,43)]
    with ProcessPoolExecutor(4) as ex:
        for q,s,e in ex.map(job,J): print('tooth ground with the pin at',q,s,'| most metal left %.0f um'%e,flush=True)
