"""Second, separate calculation for the simple-grinder form. The worm raceway is the trace of ONE straight pin that is held to the
tooth and carried by rotation matrices (20:1); the tooth is what all worm positions leave standing. No polynomials, no Newton on them."""
import numpy as np
from scipy.spatial.transform import Rotation as Ro
from scipy.interpolate import CloughTocher2DInterpolator as CT
from scipy.optimize import brentq
Wh=lambda t: Ro.from_rotvec([0,0,-t]).as_matrix()
def pinline(a,r2,i,g,b,t0,z0):
    """pin axis in tooth coordinates (tangential, radial, axial): a roller seated on the worm at wheel angle t0, rolled round to z0"""
    e=np.array([np.cos(g),0,np.sin(g)]); O=np.array([0,a,0.]); P=Wh(t0)@[0,r2,0]; er=Wh(t0)@[0,1,0.]; et=Wh(t0)@[1.,0,0]; v=i*np.cross(e,P-O)-r2*et; t=v/np.linalg.norm(v)
    m=np.cross(t,er); m/=np.linalg.norm(m); m*=np.sign(m@et); q=np.cross(m,t); q*=np.sign(q@er); u=np.cos(b)*q+np.sin(b)*m
    def at(f): R=Ro.from_rotvec(e*f).as_matrix(); W=Wh(t0+f/i).T; return W@(R@(P-O)+O),W@(R@u)
    f=brentq(lambda f: at(f)[0][2]-z0,-1.1,1.1); return at(f)
class Form:
    def __init__(s,a,r2,i,z2,gdeg,b,t0,lo,hi,z0,D=4.,L=10.4,w=56.,Rmax=160.,dt=.1):
        d=np.radians; s.__dict__.update(a=a,r2=r2,i=i,z2=z2,g=d(gdeg),b=d(b),t0=d(t0),lo=d(lo),hi=d(hi),z0=z0,D=D,L=L,w=w,Rmax=Rmax)
        s.e=np.array([np.cos(s.g),0,np.sin(s.g)]); s.O=np.array([0,a,0.]); s.C,s.u=pinline(a,r2,i,s.g,s.b,s.t0,z0)
        s.y=np.linspace(-L/2-2.5,L/2+2.5,13); s.q=np.linspace(s.lo,s.hi,int(np.degrees(hi-lo)*i/2.)+1)      # worm strips every 2 deg of the worm; raceway ends at lo and hi
        X=np.array([[Ro.from_rotvec(-s.e*(i*q)).as_matrix()@(Wh(q)@(s.C+y*s.u)-s.O) for y in s.y] for q in s.q]); s.W=X      # worm frame (worm angle 0), axis surface
        s.ts=np.linspace(s.lo,s.hi,int(round((hi-lo)/dt))+1); s.z=np.linspace(-w/2,w/2,57); s.F=[s._pos(t) for t in s.ts]
    def _pos(s,t):
        X=(s.W.reshape(-1,3)@Ro.from_rotvec(s.e*(s.i*t)).as_matrix().T+s.O)@Wh(t); k=(np.abs(X[:,2])<s.w/2+4)&(X[:,1]>s.r2-14)&(X[:,1]<s.Rmax+3)&(np.abs(X[:,0]-s.C[0])<14); X=X[k]
        return CT(X[:,[2,1]],X[:,0],fill_value=np.nan),X
    def tooth(s,Z,R):
        """tangential coordinate of the tooth's roller-axis surface: the largest over all worm positions"""
        S=np.array([I(Z,R) for I,_ in s.F]); S=np.where(np.isnan(S),-1e3,S); m=S.argmax(0); mm=np.clip(m,1,len(S)-2); g0,g1,g2=(np.take_along_axis(S,(mm+c)[None],0)[0] for c in(-1,0,1)); den=2*g1-g0-g2; ok=(m==mm)&(den>1e-9)&(np.minimum(g0,g2)>-100)
        return np.where(ok,g1+(g0-g2)**2/8/np.where(ok,den,1),S.max(0)),s.ts[m]
    def table(s):
        """tooth surface as a grid (z, v): v = distance along the tooth height from the band of the rollers"""
        s.vv=np.linspace(-10.,16.,53); s.RR=s.r2+s.vv; Z,R=np.meshgrid(s.z,s.RR,indexing='ij'); H,_=s.tooth(Z,R); s.H=np.where(H<-100,np.nan,H); from scipy.interpolate import RegularGridInterpolator as RI
        s.Hi=RI((s.z,s.RR),s.H,method='linear',bounds_error=False,fill_value=np.nan); return s
def solve(s,nph=30,p0=2000.,keep=False,err=None):
    a,i,e,O,D,L=s.a,s.i,s.e,s.O,s.D,s.L; E=206e3/.91/2; ql=p0**2*np.pi*D/2/E; Q0=ql*L; dl=7.68e-5*Q0**.9/L**.8; ns=7; ks=Q0/dl**(10/9)/ns; b1=np.array([0,-1.,0]); b2=np.cross(e,b1)
    rp=lambda t:a-s.r2*np.cos(t); tp=2*np.pi/s.z2; step=getattr(s,'step',1.03*D/rp(max(s.lo,0.) if s.lo<0<s.hi else s.lo)); yy=np.linspace(-L/2,L/2,ns+1); yy=(yy[1:]+yy[:-1])/2; res=[]; out=[]
    for ip,x in enumerate((np.arange(nph)+.5)/nph*tp):
        rows=[]
        for t in np.arange(np.ceil((s.lo-x)/tp),np.floor((s.hi-x)/tp)+1)*tp+x:
            j=int(round((t-s.lo)/(s.ts[1]-s.ts[0]))); t=s.ts[j]
            # rollers sit on the worm strip q; q runs on the worm raceway with equal worm angle; place by strip: worm angle of strip q at wheel angle t is i(t-q)
            n=np.arange(-40,41); al=n*step+np.mod(i*t/2+(0. if not hasattr(s,'rnd') else s.rnd[ip%len(s.rnd)]*step),step); q=t-al/i; q=q[(q>=s.lo)&(q<=s.hi)]
            P=np.array([[Ro.from_rotvec(e*(i*(t-qq))).as_matrix()@(Wh(qq)@(s.C+y*s.u)-O)+O for y in yy] for qq in q])    # roller slices, world
            h=2e-4; P1=np.array([[Ro.from_rotvec(e*(i*(t-qq-h))).as_matrix()@(Wh(qq+h)@(s.C+y*s.u)-O)+O for y in yy] for qq in q]); U=np.array([Ro.from_rotvec(e*(i*(t-qq))).as_matrix()@(Wh(qq)@s.u) for qq in q])[:,None]
            tv=P1-P; N=np.cross(np.broadcast_to(U,tv.shape),tv); N/=np.linalg.norm(N,axis=-1,keepdims=True); et=Wh(t)@[1.,0,0]; N*=np.sign(N@et)[...,None]      # push on the tooth
            X=P@Wh(t); H=s.Hi(X[...,[2,1]]) if hasattr(s,'Hi') else s.tooth(X[...,2],X[...,1])[0]; gp=(H-X[...,0])*(N@et); gp=np.where((np.abs(X[...,2])>s.w/2)|(X[...,2]<getattr(s,'za',-99))|(X[...,1]>s.Rmax),np.nan,gp)
            if hasattr(s,'dv'): gp=gp-((s.dv+np.cross(s.om,P-O))*N).sum(-1)
            if err is not None: gp=gp+err[int(round((t-x)/tp))%len(err)]
            lev=-np.cross(P,N)[...,2]; rows.append((gp,lev,N,P,np.full(len(q),t),q,U[:,0]))
        gp=np.concatenate([r[0] for r in rows]); lv=np.concatenate([r[1] for r in rows]); N=np.concatenate([r[2] for r in rows]); P=np.concatenate([r[3] for r in rows]); f=np.isfinite(gp); lv=np.where(f,lv,s.r2)
        g=np.where(f,gp,9.); mm=((dl+g)*s.r2/lv).min(); qv=ks*np.clip(mm*lv/s.r2-g,0,None)**(10/9); qr=qv.sum(1); FN=qv[...,None]*N
        res.append(((qv*lv).sum()/1e3,(qr>.05*Q0).sum(),(qr>.3*Q0).sum(),(f.mean(1)>.5).sum(),*FN.sum((0,1)),*np.cross(P-O,FN).sum((0,1)),qv.sum()))
        if keep: out.append((P,np.concatenate([r[6] for r in rows]),qr/Q0,f.mean(1),x))
    r=np.array(res); return (r,out) if keep else r
def axisgap(s,q,step,half=5.9,ny=60):
    """smallest distance between the axes of two neighbouring rollers (segments of the real length 11.8) on the raceway at strip q, spaced `step` rad of worm angle"""
    y=np.linspace(-half,half,ny); L=lambda q: Ro.from_rotvec(-s.e*(s.i*q)).as_matrix()@(Wh(q)@(s.C+y[:,None]*s.u).T).T.reshape(ny,3,1)-(Ro.from_rotvec(-s.e*(s.i*q)).as_matrix()@s.O).reshape(1,3,1)
    A=L(q)[...,0]; B=L(q+step/s.i)[...,0]; u=B[-1]-B[0]; l=np.linalg.norm(u); u=u/l; t=np.clip((A-B[0])@u,0,l); d_=np.linalg.norm(A-(B[0]+t[:,None]*u),axis=1); c=np.linalg.norm(A.mean(0)-B.mean(0)); return d_.min(),c
def clearstep(s,gap=.1):
    qs=np.linspace(s.lo,s.hi,41); f=lambda st: min(axisgap(s,q,st)[0] for q in qs)-(s.D+gap); st=brentq(f,.03,.2); c=[axisgap(s,q,st)[1] for q in qs]; return st,min(c),max(c)
def say(r): return f"T {r[:,0].min():.0f}/{r[:,0].mean():.0f} N m, loaded rollers {r[:,1].min():.0f}/{r[:,1].mean():.1f}, above 30 % {r[:,2].min():.0f}/{r[:,2].mean():.1f}, rollers facing teeth {r[:,3].mean():.0f}"
if __name__=="__main__":
    import time; t=time.time(); f=Form(200,147.45,20,40,3.137,11.53,38.5,22.6,41.3,14.0); print(f.C,f.u,time.time()-t); r=solve(f,nph=10); print(say(r),time.time()-t); f.table(); print(say(solve(f,nph=30)),time.time()-t)
