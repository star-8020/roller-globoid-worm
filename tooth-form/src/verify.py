"""Second, separate calculation. No polynomial, no Newton: the tooth surface is the point cloud left by a real line (roller axis)
carried round by rotation matrices; the worm surface is the lowest of all interpolated tooth positions; rollers are single ones."""
import numpy as np
from scipy.spatial.transform import Rotation as Ro
from scipy.interpolate import CloughTocher2DInterpolator as CT
def run(a,r2,i,z2,g,b,t0,lo,hi,D,L,w,Rmax=160.,nph=30,p0=2000.,S=1,Llen=None,quiet=False,zc=0.):
    d=np.radians; b,t0,lo,hi=map(d,(b,t0,lo,hi)); e=np.array([np.cos(g),0,np.sin(g)]); O=np.array([0,a,0.])
    Wh=lambda t: Ro.from_rotvec([0,0,-t]).as_matrix()          # wheel turned by t (y -> +x)
    Wo=lambda f: Ro.from_rotvec(e*f).as_matrix()
    # roller held on the worm at t0
    P=Wh(t0)@np.array([0,r2,0]); er=Wh(t0)@np.array([0,1,0.]); et=Wh(t0)@np.array([1,0,0.])
    v=S*i*np.cross(e,P-O)-r2*et; t=v/np.linalg.norm(v); m=et-(et@t)*t; m/=np.linalg.norm(m); q=np.cross(m,t); q*=np.sign(q@er); m2=np.cross(t,q); m2*=np.sign(m2@et); u=np.cos(b)*q+np.sin(b)*m2
    # frame above is orthonormal about t: same definition of the flank angle as in the main model
    m_=np.cross(t,er); m_/=np.linalg.norm(m_); m_*=np.sign(m_@et); q_=np.cross(m_,t); q_*=np.sign(q_@er); u=np.cos(b)*q_+np.sin(b)*m_
    y=np.linspace(-L/2-1.2,L/2+1.2,11); f=np.linspace(-1.2,1.2,145); X0=P+y[:,None]*u
    T=np.array([[Wh(t0+S*ff/i).T@(Wo(ff)@(x-O)+O) for x in X0] for ff in f])     # tooth coordinates (tangential, radial, axial)
    keep=(np.abs(T[...,2]-zc)<=w/2+1.)&(T[...,1]<=Rmax+1.); keep=keep.reshape(-1); Q=T.reshape(-1,3)[keep]
    b1=np.array([0,-1.,0]); b2=np.cross(e,b1)
    def cyl(t): X=Q@Wh(t).T-O; return np.arctan2(X@b2,X@b1),np.hypot(X@b1,X@b2),X@e
    rp=lambda t:a-r2*np.cos(t)
    def surf(t):
        al,rw,x=cyl(t); return CT(np.c_[al*rp(t),rw],x-x.mean(),fill_value=np.nan),x.mean(),(al,rw)
    ts=np.linspace(lo,hi,int(np.degrees(hi-lo)/.1)+1); F=[surf(t) for t in ts]           # every 0.1 deg of the wheel = 2 deg of the worm
    def tooth(j,al,rw): I,x0,_=F[j]; return I(al*rp(ts[j]),rw)+x0
    E=206e3/.91/2; ql=p0**2*np.pi*D/2/E; Q0=ql*L; dl=7.68e-5*Q0**.9/L**.8; ns=7; ks=Q0/dl**(10/9)/ns
    tp=2*np.pi/z2; res=[]; rmin=rp(np.linspace(lo,hi,50)).min(); step=1.03*D/rmin       # equal worm angle between rollers
    for x in (np.arange(nph)+.5)/nph*tp:
        rows=[]
        for t in np.arange(np.ceil((lo-x)/tp),np.floor((hi-x)/tp)+1)*tp+x:
            j=int(round((t-lo)/(ts[1]-ts[0]))); t=ts[j]; s1,s2=(np.arcsin(np.clip((zc+q_*w/2)/rp(t),-.97,.97)) for q_ in(-1,1)); al=np.arange(-60,61)*step+np.mod(i*t/2,step); al=al[(al>s1)&(al<s2)]
            yy=np.linspace(-L/2,L/2,ns+1); yy=(yy[1:]+yy[:-1])/2; phi=t+b                 # slice radius from the worm axis at z=0
            rw=np.array([a-(r2+c*np.cos(b))*np.cos(t)+c*np.sin(b)*np.sin(t) for c in yy]); A,R=np.meshgrid(al,rw,indexing='ij')
            here=tooth(j,A,R); low=np.full(here.shape,np.inf); J=[]
            k0=max(0,j-int(1.2/i/(ts[1]-ts[0]))-1); k1=min(len(ts)-1,j+int(1.2/i/(ts[1]-ts[0]))+1); st=[]
            for k in range(k0,k1+1): st.append(tooth(k,A+S*i*(ts[k]-t),R))
            st=np.array(st); st=np.where(np.isnan(st),1e3,st); mi=st.argmin(0); lowv=st.min(0); mm=np.clip(mi,1,len(st)-2); g0,g1,g2=(np.take_along_axis(st,(mm+c)[None],0)[0] for c in(-1,0,1)); den=g0-2*g1+g2; ok=(mm==mi)&(den>1e-9)&(np.maximum(g0,g2)<100); low=np.where(ok,g1-(g0-g2)**2/8/np.where(ok,den,1),lowv)
            # normal by differences of the interpolated surface
            h=.05; xa=(tooth(j,A+h/R,R)-tooth(j,A-h/R,R))/2/h; xr=(tooth(j,A,R+h)-tooth(j,A,R-h))/2/h; nn=1/np.sqrt(1+xa**2+xr**2)
            pos=O+here[...,None]*e+R[...,None]*(np.cos(A)[...,None]*b1+np.sin(A)[...,None]*b2)
            n=e-xa[...,None]*(-np.sin(A)[...,None]*b1+np.cos(A)[...,None]*b2)-xr[...,None]*(np.cos(A)[...,None]*b1+np.sin(A)[...,None]*b2); n=n*nn[...,None]    # push on the tooth
            lev=-(np.cross(pos,n)[...,2]); rows.append(((here-low)*nn,lev,n,pos))
        gp=np.concatenate([r[0].ravel() for r in rows]); lv=np.concatenate([r[1].ravel() for r in rows]); N=np.concatenate([r[2].reshape(-1,3) for r in rows]); PP=np.concatenate([r[3].reshape(-1,3) for r in rows]); ok=np.isfinite(gp)&np.isfinite(lv)
        gp=np.where(ok,gp,9.); lv=np.where(ok,lv,1.); N=np.nan_to_num(N); PP=np.nan_to_num(PP)
        mm=((dl+gp)*r2/lv).min(); q=ks*np.clip(mm*lv/r2-gp,0,None)**(10/9); qr=q.reshape(-1,ns).sum(1)
        res.append(((q*lv).sum()/1e3,(qr>.05*Q0).sum(),(qr>.3*Q0).sum(),ok.reshape(-1,ns).all(1).sum(),*(q[:,None]*N).sum(0),*(np.cross(PP-O,q[:,None]*N)).sum(0),q.sum()))
    r=np.array(res)
    if not quiet: print(f"second calculation: T {r[:,0].min():.0f}/{r[:,0].mean():.0f} N m, loaded rollers {r[:,1].min():.0f}/{r[:,1].mean():.1f}, above 30 % load {r[:,2].min():.0f}/{r[:,2].mean():.1f}, rollers facing teeth {r[:,3].mean():.0f}",flush=True)
    return r
if __name__=="__main__":
    import time; t=time.time(); run(200,148,20,40,0.,16,-12,-15,15,4,10.4,54); print(time.time()-t)
    run(200,148,20,40,0.,16,-15,-15,15,4,10.4,54)
