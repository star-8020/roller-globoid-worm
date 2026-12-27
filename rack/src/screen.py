"""Main numbers of the wrapping rack and the choice of the wrap angle."""
from geom import *
import sys
def solve(f,phase=0.,F=None,pmax=2000.,err=None,elastic=True,rng=None):
    """load on every roller. One direction of thrust. Rows are exact, so without errors and with stiff bodies all rollers carry alike.
    elastic: the worm core stretches between the teeth, tooth and thread bend. The rack is bolted to a stiff bed."""
    s=pitch(f); da=s*np.cos(f.lam)/f.rho; A=np.radians(f.wrap); nt=int(round(f.length/f.P)); N=[]
    for k in range(nt): a=np.arange(np.ceil((-A-(phase+k*.37)*da)/da),np.floor((A-(phase+k*.37)*da)/da)+1); N.append(len(a))
    N=np.array(N); Q2,d2=hertz(f.D,f.Leff,2000.); K=Q2/d2**(10/9); ax=np.cos(np.radians(f.beta))*np.cos(f.lam)
    e=np.zeros(nt) if err is None else np.asarray(err)
    rc=f.rho-f.h-f.clear; Ac=np.pi*rc**2-2*f.starts*(f.D+.2)*(f.L+.4); kb=206e3*Ac/f.P                       # N/mm between two teeth
    tm=f.t+f.h*np.tan(np.radians(f.beta)); hh=f.h; cb=2*(4*hh**3/(206e3*tm**3)*(1/s)+1.2*2.6*hh/(206e3*tm)/s*1)          # tooth + thread, mm per N of roller load
    if not elastic: kb=1e15; cb=1e-15
    def load(u,n,e0):                                # tooth load when the worm there is displaced by u
        x=(u-e0)*ax
        if x<=0: return 0.,0.
        q=K*x**(10/9)
        for _ in range(60): q=.5*q+.5*K*max(x-cb*q,0)**(10/9)
        return q*n*ax,q
    def total(u0):
        u=u0; T=0; qs=[]; carried=0.
        for k in range(nt):                          # tooth 0 is farthest from the thrust bearing
            G,q=load(u,N[k],e[k]); qs.append(q); carried+=G; u+=carried/kb
        return carried,np.array(qs)
    lo,hi=0.,.2
    for _ in range(60):
        m=(lo+hi)/2; G,q=total(m); ok=(q.max()<Q2*(pmax/2000)**2) if F is None else G<F
        lo,hi=(m,hi) if ok else (lo,m)
    return total(lo)+(N,m)
def report(f,name):
    s=pitch(f); Q,d=hertz(f.D,f.Leff,2000.); ax=np.cos(np.radians(f.beta))*np.cos(f.lam); out=[solve(f,ph,elastic=False) for ph in np.linspace(0,1,12,endpoint=False)]; n=np.array([o[2].sum() for o in out]); R=np.array([o[0] for o in out]); El=np.array([solve(f,ph)[0] for ph in np.linspace(0,1,12,endpoint=False)])
    w=4000/(f.rho/np.cos(f.lam)); b=np.radians(f.beta); A=np.radians(f.wrap)
    print(f"{name}: lead angle {np.degrees(f.lam):.2f} deg, axial pitch {f.P:.1f}, tooth {f.t:.2f} at pitch / {f.t-2*f.h*np.tan(b):.2f} tip / {f.t+2*(f.h+f.clear)*np.tan(b):.2f} root; roller pitch {s:.2f}")
    print(f"   teeth {f.length/f.P:.0f}; loaded rollers mean {n.mean():.1f} min {n.min()} (per tooth {n.mean()/f.length*f.P:.1f}); load per roller {Q:.0f} N, approach {d*1e3:.1f} um")
    print(f"   thrust at 2000 MPa: even sharing {R.mean()/1e3:.0f} kN, with stretch and bending {El.mean()/1e3:.0f} kN (weakest {El.min()/1e3:.0f})")
    print(f"   4 m/s: {w*60/2/np.pi:.0f} rpm, {w*f.p/1e3:.2f} m/s = {w*f.p*.06:.0f} m/min; torque per 10 kN {10*f.p:.1f} N m; worm OD {2*(f.rho+f.h-.3):.0f}, core dia {2*(f.rho-f.h-f.clear):.0f}")
    mu=.0075; L=mu*f.rho/ax/f.p; print(f"   mesh loss only: drive {100/(1+L):.0f} %, back-drive {100*(1-L):.0f} %; radial force / thrust {np.tan(b)/np.cos(f.lam)*np.sin(A)/A:.2f}; side force / thrust {np.tan(f.lam):.2f}")
    k=(solve(f,.3,F=10500.)[3]-solve(f,.3,F=9500.)[3]); k0=(solve(f,.3,F=10500.,elastic=False)[3]-solve(f,.3,F=9500.,elastic=False)[3]); print(f"   stiffness of one row at 10 kN: contacts {1/k0:.0f} N/um, with bodies {1/k:.0f} N/um (free end)")
    rng=np.random.default_rng(1)
    for e in (3,5,10):
        v=[solve(f,.1*i%1,err=rng.uniform(-e,e,20)[:int(round(f.length/f.P))]*1e-3)[0]/1e3 for i in range(60)]; print(f"   random tooth error +-{e} um: mean {np.mean(v):.0f}, lowest 5 % {np.percentile(v,5):.0f} kN",end=';')
    print()
def wrap(f):
    b=np.radians(f.beta); print("wrap  rollers/tooth  thrust/tooth kN  block width  side height above pitch line  lowered from above (flank normal)  radial/thrust")
    for A in (20,30,40,45,50,60,75,90):
        g=Form(**{**f.__dict__,'wrap':A}); n=np.mean([solve(g,ph,elastic=False)[2].mean() for ph in np.linspace(0,1,12,endpoint=False)]); Q=hertz(f.D,f.Leff,2000.)[0]*np.cos(b)*np.cos(f.lam)
        # raising direction z: every rack flank normal must have a component >= 0 along +z
        al=np.radians(np.linspace(-A,A,181)); l=np.linspace(-f.L/2,f.L/2,25); mn=9
        for sd in (1,-1): P,d,_=axis(g,al,sd); _,nn,_=normals(g,P,d,l,sd); mn=min(mn,nn[...,2].min())
        ro=f.rho+f.h+f.clear; a=np.radians(A); print(f"{A:4d}  {n:6.1f}  {n*Q/1e3:8.1f}  {2*ro*np.sin(a):8.1f}  {f.rho*(1-np.cos(a)):8.1f}  {'yes' if mn>0 else 'no'} ({mn:+.3f})  {np.tan(b)/np.cos(f.lam)*np.sin(a)/a:.2f}")
def slip(f):
    """sliding inside the contact: the speed changes along the roller, the roller surface has one speed; and the turn of the normal along the roller"""
    P,d,v0=axis(f,0.,1); l=np.linspace(-f.Leff/2,f.Leff/2,9); C,n,v=normals(f,P,d,l,1); V=v@v0; mid=V[4]; print('speed along roller relative to its middle',(V/mid).round(3)); print('slip at one contact, % of rolling speed',(50*(V/mid-1)).round(1)); print('turn of the normal, deg',np.degrees(np.arcsin(np.cross(n[4],n)@d)).round(2)); vv=v-(v@d)[:,None]*d; print('sliding along the roller axis, % ',(50*(v@d)/mid).round(1))
if __name__=="__main__":
    f=Form(); report(f,'4x11.8, rho 40, lead 44, 2 starts'); wrap(f); slip(f)
    report(Form(rho=48,lead=56,D=5,L=15.8,Leff=14.2,length=112),'5x15.8, rho 48, lead 56, 2 starts')
    report(Form(lead=22,starts=1),'single start'); report(Form(length=66),'short, three teeth'); report(Form(rho=40,lead=88,starts=4),'4 starts')
    for b in (10,20): report(Form(beta=b),f'flank angle {b}'); wrap(Form(beta=b))
