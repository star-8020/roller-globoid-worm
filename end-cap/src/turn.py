"""End-cap turn: roller centre and axis from the raceway end (15 deg) into the straight slot. All lengths mm.
sigma = angle turned past the raceway end (deg). Everything is in the worm frame of step-320 (+x end, start 1)."""
import sys; sys.path.insert(0,'./work/s320')
import numpy as np, json
from scipy.interpolate import BSpline, RegularGridInterpolator as RGI
from scipy.optimize import least_squares
from path import rowpt, cyl, base, smooth
XL=40.5; GAP=.10; RT=5.5; RS=34.0; PHS=43.40862; DEL=1.5          # worm end face, play each side, turn radius, slot radius, slot angle, sink left for the turn
P=dict(XL=XL)
def natural(sig,nm):
    q=np.radians(15+np.asarray(sig,float)/20.); C,u=rowpt(q,nm); x,r,f=cyl(C); er,ef=base(f); s=np.sign((u*er).sum(-1)); u=u*s[...,None]
    return x,r,f,np.stack([u[...,0],(u*er).sum(-1),(u*ef).sum(-1)],-1)
def ang(ul): return np.arctan2(ul[...,0],ul[...,1]), np.arctan2(ul[...,2],np.hypot(ul[...,0],ul[...,1]))    # lean (to +x), tilt (to +phi)
class Turn:
    def __init__(s,nm,XL=XL,RS=RS,RT=RT,DEL=DEL,phs=PHS,nk=9,rh=.22):
        s.nm,s.XP,s.RS,s.RT,s.DEL=nm,XL+2+GAP,RS,RT,DEL; x,r,f,ul=natural(np.array([0.]),nm); s.f0=float(f[0]); s.fs=np.radians(phs if nm=='A' else -phs)
        s.rh=rh; s.D=np.degrees((s.f0-s.fs)%(2*np.pi)-RT/RS); s.sf=7.05          # follow the raceway for sf deg
        k=3; inn=np.linspace(s.sf,s.D,nk-2); s.t=np.r_[[s.sf]*k,inn,[s.D]*k]; s.nc=len(s.t)-k-1; s.k=k
        x,r,f,ul=natural(np.array([s.sf-1e-2,s.sf,s.sf+1e-2]),nm); L,T=ang(ul); s.N=[np.array([v[1],(v[2]-v[0])/2e-2,(v[2]-2*v[1]+v[0])/1e-4]) for v in (x,r,L,T)]
        s.Ph=np.degrees(s.f0)
        d=np.load(f'./work/field_{nm}.npz'); s.fld=RGI((d['x'],d['r'],d['ph']),d['c'],bounds_error=False,fill_value=9.)
    def unpack(s,v):
        """free coefficients -> 4 splines with matched start (value, slope, curvature) and fixed end"""
        m=s.nc-5; v=np.asarray(v).reshape(4,-1); out=[]; e=[(s.XP,0.),(s.RS+s.DEL,None),(0.,0.),(0.,0.)]; t,k=s.t,s.k
        h1=(t[k+1]-t[1])/k; h2=(t[k+1]-t[2])/(k-1)
        for j in range(4):
            c=np.zeros(s.nc); y,y1,y2=s.N[j]; c[0]=y; c[1]=y+y1*(t[4]-t[1])/3
            # second derivative at start: 6*((c2-c1)/(t5-t2)-(c1-c0)/(t4-t1))/(t4-t2)
            c[2]=c[1]+(t[5]-t[2])*((c[1]-c[0])/(t[4]-t[1])+y2*(t[4]-t[2])/6)
            if e[j][1] is not None: c[-1]=c[-2]=e[j][0]; c[3:-2]=v[j][:s.nc-5]
            else: c[-1]=e[j][0]; c[3:-1]=v[j][:s.nc-4]
            out.append(BSpline(t,c,k))
        return out
    def nv(s): return 4*(s.nc-4)
    def state(s,v,sig):
        """x,r,phi,lean,tilt at sigma (first part)"""
        S=s.unpack(v); return [np.where(sig<s.sf,0,S[j](np.clip(sig,s.sf,s.D))) for j in range(4)]
    def curve(s,v,n1=240,n2=80):
        sig=np.linspace(0,s.D,n1); a=sig<s.sf; x,r,f,ul=natural(sig,s.nm); L,T=ang(ul); X=s.state(v,sig); x,r,L,T=(np.where(a,p,q) for p,q in zip((x,r,L,T),X)); f=s.f0-np.radians(sig)
        S=s.unpack(v)[1]; dr=float(S(s.D,1))*180/np.pi/float(r[-1])         # dr per circumferential mm
        th=np.linspace(0,np.pi/2,n2)[1:]; w=th/(np.pi/2); l=s.RT*np.pi/2; a0=-dr*l     # drop DEL with start slope a0 per unit w (dr<0 along decreasing phi)
        a0=float(-S(s.D,1)*np.degrees(1/r[-1])*l); # sink per unit w at start
        rr=s.RS+s.DEL-(a0*w+(3*s.DEL-2*a0)*w**2+(a0-2*s.DEL)*w**3)
        xx=s.XP-s.RT*(1-np.cos(th)); ff=f[-1]-s.RT*np.sin(th)/s.RS
        x,r,f,L,T=np.r_[x,xx],np.r_[r,rr],np.r_[f,ff],np.r_[L,0*th],np.r_[T,0*th]
        er,ef=base(f); u=np.stack([np.sin(L)*np.cos(T),0*f,0*f],-1)+(np.cos(L)*np.cos(T))[:,None]*er+np.sin(T)[:,None]*ef
        return np.stack([x,0*x,0*x],-1)+r[:,None]*er,u,f,r,len(sig)
    def tooth(s,C,u,rad=2.,half=5.9):
        e1=np.cross(u,[1.,0,0]); e1/=np.linalg.norm(e1,axis=1)[:,None]; e2=np.cross(u,e1); w=np.radians(np.arange(0,360,30)); y=np.linspace(-half,half,9)
        X=C[:,None,None]+y[None,None,:,None]*u[:,None,None]+rad*(np.cos(w)[None,:,None,None]*e1[:,None,None]+np.sin(w)[None,:,None,None]*e2[:,None,None])
        x,r,f=cyl(X); f=np.degrees(f); f=s.Ph-((s.Ph-f+90)%360-90); return s.fld(np.stack([x,r,f],-1)).reshape(len(C),-1).min(1)
    def res(s,v,w_sk=1.,full=False):
        C,u,f,r,n1=s.curve(v,60,16); ds=np.linalg.norm(np.diff(C,axis=0),axis=1); t=np.gradient(C,np.r_[0,np.cumsum(ds)],axis=0); t/=np.linalg.norm(t,axis=1)[:,None]
        sk=np.degrees(np.arcsin(np.clip((t*u).sum(1),-1,1))); c=s.tooth(C,u); sig=np.linspace(0,s.D,60); need=np.r_[.02+.35*smooth((sig-7)/20),np.full(len(C)-60,.35)]
        S=s.unpack(v); g=np.linspace(s.sf,s.D,50); J=np.r_[S[0](g,2)*60,S[1](g,2)*60,np.degrees(S[2](g,2))*12,np.degrees(S[3](g,2))*12]
        J3=np.concatenate([np.diff(S[0](g,2)),np.diff(S[1](g,2)),np.diff(S[2](g,2))*5,np.diff(S[3](g,2))*5])*150
        e_=[np.linalg.norm(np.diff(C+q*u,axis=0),axis=1)/ds for q in (-5.7,5.7)]; rho=np.minimum(*e_)
        if full: return C,u,f,sk,c,need
        xs=C[:60,0]; ln=np.degrees(np.arctan2(u[:60,0],(u*base(f)[0]).sum(1)[:60])); return np.r_[(sk/16)**2*w_sk,3*np.clip(xs-s.XP-.05,0,None),(4*np.clip(np.interp(sig,[0,7,14,45],[38.2,39.,39.7,42.])-xs,0,None) if s.nm=='B' else .25*np.clip(abs(ln)-1.5,0,None)),(np.clip(1-rho,0,None)/s.rh)**2*1.,30*np.clip(need-c,0,None),J*.25,J3*.15]
    def solve(s,**k):
        x0=s.N; v=[]
        for j,e in enumerate((s.XP,s.RS+s.DEL,0.,0.)):
            g=np.linspace(0,1,s.nc)[3:-1]; v.append(x0[j][0]*(1-smooth(g))+e*smooth(g))
        R=least_squares(s.res,np.ravel(v),method='trf',max_nfev=60,**k); s.v=R.x; return R
if __name__=="__main__":
    import time
    nm=sys.argv[1]; kw=json.loads(sys.argv[2]) if len(sys.argv)>2 else {}
    t0=time.time(); T=Turn(nm,**kw); R=T.solve(); C,u,f,sk,c,need=T.res(R.x,full=True); x,r,_=cyl(C); er,ef=base(f)
    print(nm,kw,'cost',round(R.cost,2),'nfev',R.nfev,round(time.time()-t0,1),'s; max |skew| %.1f'%abs(sk).max(),'len %.1f'%np.linalg.norm(np.diff(C,axis=0),axis=1).sum(),'min(clear-need) %.3f'%(c-need).min())
    lean=np.degrees(np.arctan2(u[:,0],(u*er).sum(1))); tl=np.degrees(np.arcsin((u*ef).sum(1)))
    k=np.r_[np.arange(0,60,5),59,67,74]; print(np.round(np.c_[np.degrees(f),x,r,lean,tl,sk,c][k],2))
    np.save(f'./work/v_{nm}.npy',R.x)
