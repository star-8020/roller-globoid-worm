"""How much metal is left in the worm thread: loaded raceway on one side, clearance for the previous tooth's other flank on the back,
for the whole mesh and for dropping the worm in along the centre line."""
import final; from final import *; from scipy.interpolate import RectBivariateSpline as RBS
REL=0.
class Geo:
    def __init__(s,f,tip=3.0,za=-14.,zb=20.,Rtip=lambda z:154.6+0*z):
        s.f=f; s.za,s.zb=za,zb; z=f.z; R=f.RR; H=f.H.copy()
        # fill the unused corners smoothly (outside the reach of the rollers) by a low polynomial in R for each z
        V=f.vv; ok=np.isfinite(H)&(np.abs(V)<9.5)[None]; zz,vv=np.meshgrid(z/32,V/10,indexing='ij'); Bf=lambda q,r: np.stack([q**m*r**n for m in range(7) for n in range(3)],-1); c=np.linalg.lstsq(Bf(zz[ok],vv[ok]),H[ok],rcond=None)[0]; L_=Bf(zz,vv)@c
        for lim in (.6,.5,.45,.45): ok&=np.abs(np.nan_to_num(H,nan=99)-L_)<lim; c=np.linalg.lstsq(Bf(zz[ok],vv[ok]),H[ok],rcond=None)[0]; L_=Bf(zz,vv)@c
        for k in range(len(z)):
            i_=np.where(ok[k])[0]
            if len(i_)<6: H[k]=L_[k]; continue
            j0=i_[np.abs(i_-20).argmin()]; r=ok[k]; lo_=j0
            while lo_>0 and r[lo_-1]: lo_-=1
            hi_=j0
            while hi_<len(r)-1 and r[hi_+1]: hi_+=1
            i_=np.array([lo_,hi_]); lo_,hi_=i_[0],i_[-1]; H[k,:lo_]=L_[k,:lo_]+H[k,lo_]-L_[k,lo_]; H[k,hi_+1:]=L_[k,hi_+1:]+H[k,hi_]-L_[k,hi_]
        s.S=RBS(z,R,H,kx=3,ky=3,s=0); s.H=H
        Z=np.linspace(-12,12,25); thk=lambda G: None
        # flank A in polar form around the wheel axis: angle of the flank at radius R
        s.tip=tip; Rt=f.r2+7.1*(-1 if f.a<100 else 1); A=lambda zz,RR: s.flankA(zz,RR)
        w=np.linspace(max(za,-zb),min(zb,-za),15); T,Rr,_=s.fA(w,np.full(15,Rt)); T2,R2,_=s.fA(-w,np.full(15,Rt)); s.gam=0.; ang=np.arctan2(T,Rr); ang2=np.arctan2(T2,R2)   # tooth from A (angle ang+g) to B (-(ang2+g))
        s.gam=-(tip/Rt+(ang+ang2).max())/2 if False else (-(tip/Rt)-(ang+ang2).max())/2          # turn A so that the thinnest place at the tip has `tip`
    def fA(s,z,R):
        """actual flank A (tangential, radial, axial): mid surface moved D/2 into the tooth"""
        H=s.S.ev(z,R); hz=s.S.ev(z,R,dx=1); hr=s.S.ev(z,R,dy=1); n=np.stack([np.ones_like(H),-hr,-hz],-1); n/=np.linalg.norm(n,axis=-1,keepdims=True); p=np.stack([H,R+0*H,z+0*H],-1)+n*s.f.D/2; return p[...,0],p[...,1],p[...,2]
    def rot(s,T,R,g): return T*np.cos(g)+R*np.sin(g),R*np.cos(g)-T*np.sin(g)
    def A(s,z,R): T,Rr,Z=s.fA(z,R); x_=np.clip((-13.5-z)/9,0,1); T=T+REL*x_*x_*(3-2*x_); T,Rr=s.rot(T,Rr,s.gam); return T,Rr,Z       # tooth centre = angle 0
    def B(s,z,R): T,Rr,Z=s.A(-z,R); return -T,Rr,-Z
    def thick(s,R,z):
        f=lambda F: np.interp(R,*(lambda T,Rr,_:(np.hypot(T,Rr),np.arctan2(T,Rr)))(*F(np.full(60,z),np.linspace(R-4,R+4,60)))); return (f(s.B)-f(s.A))*R
def back(g,psi,rho,th,lift=0.,z1=None,z2=None,R1=140.5,R2=160.):
    """largest x of flank B of the PREVIOUS tooth, in the worm meridian psi at radii rho, over wheel angles th (angles of the loaded tooth)"""
    f=g.f; z1=-g.zb if z1 is None else z1; z2=-g.za if z2 is None else z2; Z,R=np.meshgrid(np.linspace(z1,z2,25),np.linspace(R1,R2,12),indexing='ij'); T,Rr,Zz=g.B(Z,R); X0=np.stack([T,Rr,Zz],-1).reshape(-1,3); tp=2*np.pi/f.z2; b1=np.array([0,-1.,0]); b2=np.cross(f.e,b1); best=np.full(np.broadcast(psi,rho).shape,-1e9)
    for t in np.atleast_1d(th):
        W=X0@Wh(t-g.gam-tp).T-f.O-np.array([0,lift,0]); al=np.arctan2(W@b2,W@b1); rw=np.hypot(W@b1,W@b2); x=W@f.e; a=(psi+f.i*t+np.pi)%(2*np.pi)-np.pi
        I=CT(np.c_[al*60,rw],x,fill_value=np.nan)(a*60,rho); best=np.fmax(best,np.where(np.isnan(I),-1e9,I))
    return best
def race(g,q):
    """raceway points of strip q: worm angle psi (measured at worm angle 0), radius, x"""
    f=g.f; b1=np.array([0,-1.,0]); b2=np.cross(f.e,b1); y=np.linspace(-6,6,7); h=1e-4; pt=lambda q: np.array([Ro.from_rotvec(-f.e*(f.i*q)).as_matrix()@(Wh(q)@(f.C+yy*f.u)-f.O) for yy in y]); P0=pt(q); U=P0[-1]-P0[0]; N=np.cross(np.broadcast_to(U,P0.shape),pt(q+h)-P0); N/=np.linalg.norm(N,axis=1,keepdims=True); N*=np.sign(N@f.e)[:,None]; P1=P0-N*f.D/2
    return np.arctan2(P1@b2,P1@b1),np.hypot(P1@b1,P1@b2),P1@f.e
if __name__=="__main__":
    f=Form(**{**P,'dt':.2}); f.table()
    for za,zb in ((-32,32),(-20,24),(-14,20),(-12,18)):
        g=Geo(f,3.0,za,zb); print('face used by the loaded flank',za,zb,'tooth thickness tip/pitch/root z=0: %.1f %.1f %.1f'%tuple(g.thick(R,0.) for R in(154.6,147.5,141.)),'z=12: %.1f'%g.thick(147.5,12.))
        for qd in (24,28,33,38,43):
            q=np.radians(qd); ps,rw,x=race(g,q); th=q+np.radians(np.arange(-3,3.01,.25)); bk=back(g,ps,rw,th); lf=np.max([back(g,ps,rw,[q+dq],lift=l) for l in (3,6,9,12,15) for dq in np.radians([-1,0,1])],0)
            print('   q',qd,'thread thickness tip..root, running:',np.round((x-bk)[[0,1,3,6]],1),' dropping in:',np.round((x-lf)[[0,1,3,6]],1),flush=True)
