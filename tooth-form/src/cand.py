import warnings; warnings.filterwarnings("ignore")
import numpy as np
from mesh import *
E_=206e3/(1-.09)            # steel
def hertz(D,L,p0):           # line load N/mm and approach of the two raceways (Palmgren), same as the earlier model
    q=p0**2*np.pi*(D/2)/(E_/2); Q=q*L; return Q,2*3.84e-5*Q**.9/L**.8
def pose(a,g):
    e=np.array([np.cos(g),0,np.sin(g)]); return np.array([0,a,0.]),e
def rotax(X,O,e,w):          # rotate about axis
    V=X-O; c,s=np.cos(w)[...,None],np.sin(w)[...,None]; return O+V*c+np.cross(np.broadcast_to(e,V.shape),V)*s+(V@e)[...,None]*e*(1-c)
def line0(a,r2,i,g,beta,th0,S):
    O,e=pose(a,g); s,k=np.sin(th0),np.cos(th0); P=np.array([r2*s,r2*k,0]); er=np.array([s,k,0]); et=np.array([k,-s,0])
    v=S*i*np.cross(e,P-O)-r2*et; t=v/np.linalg.norm(v); m=np.cross(t,er); m/=np.linalg.norm(m); m*=np.sign(m@et); q=np.cross(m,t); q*=np.sign(q@er)
    return P,np.cos(beta)*q+np.sin(beta)*m,t
def generated(a,r2,i,g,beta,th0,S,L,zmax=26):
    """tooth mid surface swept by one roller held on the worm at th0 while both turn; fitted to H(R,z)"""
    O,e=pose(a,g); P,u,_=line0(a,r2,i,g,beta,th0,S); ys=np.linspace(-L*.62,L*.62,9); X0=P+ys[:,None]*u
    rw=a-r2*np.cos(th0); am=np.arcsin(min(.9,zmax/rw)); w=np.linspace(-am,am,41); out=[]
    for ww in w:
        X=rotax(X0,O,e,np.full(9,ww)); t=th0+S*ww/i; s,k=np.sin(t),np.cos(t); out.append(np.stack([X[:,0]*s+X[:,1]*k,X[:,0]*k-X[:,1]*s,X[:,2]],-1))
    Q=np.array(out).reshape(-1,3); uu,vv=Q[:,2]/20,(Q[:,0]-r2)/6; cols=[(j,l) for j in range(NU+1) for l in range(NV)]
    A=np.stack([uu**j*vv**l for j,l in cols],1); sol,*_=np.linalg.lstsq(A,Q[:,1],rcond=1e-12); c=np.zeros((NU+1,NV)); 
    for (j,l),x in zip(cols,sol): c[j,l]=x
    return c,np.abs(A@sol-Q[:,1]).max()
class Mesh:
    def __init__(s,c,a,r2,i,z2,g,lo,hi,D,L,w,S=1,nz=33,nv=5,nth=41,ns=41,Rmax=160.,zc=0.):
        """lo,hi: wheel-angle range that carries (rad); w: face width; L contact length of roller"""
        s.__dict__.update(c=c,a=a,r2=r2,i=i,z2=z2,g=g,lo=lo,hi=hi,D=D,L=L,w=w,S=S)
        s.th=np.linspace(lo,hi,nth); s.z=np.linspace(zc-w/2,zc+w/2,nz); cb=np.cos(np.arctan(c[0,1]/6)); s.v=np.linspace(-L/2,L/2,nv)*cb
        rm=a-r2*np.cos(hi); W=2.1*np.arcsin(min(.95,(w/2+.5*abs(zc))/(a-r2*np.cos(lo) if lo>0 else a-r2)))
        s.G,s.Lv,s.N,s.P=gapfield(s.th,s.z,s.v,a,g,i,c,r2,lo,hi,W,ns,S,Rmax)
        s.al=np.arcsin(np.clip(s.z[None]/(a-r2*np.cos(s.th))[:,None],-1,1))
    def bed(s,p0=2000.,nph=24,pitch=1.03):
        """continuous row of rollers: torque with peak line pressure p0, per mesh phase"""
        Q0,d0=hertz(s.D,s.L,p0); tp=2*np.pi/s.z2; ks=Q0/d0**(10/9)
        ds=np.gradient(s.z)[None]/np.cos(s.al)                              # arc length per z step
        rhoT=a_=s.a-s.r2*np.cos(s.th); ds=ds*(rhoT.min()/rhoT)[:,None]        # rollers move at half the worm surface speed, so their spacing grows with the radius
        ds=ds*np.where((np.arange(len(s.z))==0)|(np.arange(len(s.z))==len(s.z)-1),.5,1.)
        T=[];n=[];nt=[]
        ph=(np.arange(nph)+.5)/nph*tp; res=[]
        # per wheel angle: gap interpolated linearly in th
        for x in ph:
            t=np.arange(np.ceil((s.lo-x)/tp),np.floor((s.hi-x)/tp)+1)*tp+x
            f=np.clip((t-s.lo)/(s.hi-s.lo)*(len(s.th)-1),0,len(s.th)-1-1e-9); j=f.astype(int); b=(f-j)[:,None,None]
            g=s.G[j]*(1-b)+s.G[j+1]*b; lv=s.Lv[j]*(1-b)+s.Lv[j+1]*b; dd=ds[j]*(1-b[...,0])+ds[j+1]*b[...,0]
            lr=lv/s.r2                                                     # approach per unit of pitch displacement
            m=(( d0+g)/lr).min(); q=ks*np.clip(m*lr-g,0,None)**(10/9)       # peak slice reaches p0
            per=q.mean(-1)*dd/(pitch*s.D); T.append((( q*lv).mean(-1)*dd).sum()/(pitch*s.D)/1e3); n.append((dd*(q.mean(-1)>.05*Q0)).sum()/(pitch*s.D)); nt.append(len(t))
        return np.array(T),np.array(n),np.array(nt)
from numba import njit as _nj
@_nj(cache=True,fastmath=True)
def _disc(G,Lv,z,th,rho,rmin,lo,hi,i,z2,D,ks,d0,r2,nph,out):
    tp=2*np.pi/z2; step=1.03*D/rmin; nv=G.shape[2]; nt=len(th); dt=th[1]-th[0]; dz=z[1]-z[0]; g=np.empty((4000,nv)); l=np.empty((4000,nv))
    for p in range(nph):
        x=(p+.5)/nph*tp; n=0; k=np.ceil((lo-x)/tp)
        while k*tp+x<=hi:
            t=k*tp+x; k+=1; f=min(max((t-lo)/dt,0.),nt-1-1e-9); j=int(f); b=f-j; rr=rho[j]*(1-b)+rho[j+1]*b
            a0=np.arcsin(max(-.97,z[0]/rr)); a1=np.arcsin(min(.97,z[-1]/rr)); of=(i*t/2)%step
            for m in range(int(np.floor((a0-of)/step)),int(np.ceil((a1-of)/step))+1):
                al=m*step+of
                if al<a0 or al>a1: continue
                q=min(max((rr*np.sin(al)-z[0])/dz,0.),len(z)-1-1e-9); r=int(q); c=q-r
                for v in range(nv):
                    g[n,v]=(G[j,r,v]*(1-c)+G[j,r+1,v]*c)*(1-b)+(G[j+1,r,v]*(1-c)+G[j+1,r+1,v]*c)*b
                    l[n,v]=(Lv[j,r,v]*(1-c)+Lv[j,r+1,v]*c)*(1-b)+(Lv[j+1,r,v]*(1-c)+Lv[j+1,r+1,v]*c)*b
                n+=1
        M=1e9
        for a in range(n):
            for v in range(nv):
                if g[a,v]<1. and l[a,v]>1.: M=min(M,(d0+g[a,v])*r2/l[a,v])
        T=0.; c1=0; c2=0
        for a in range(n):
            s=0.
            for v in range(nv):
                if l[a,v]>1.:
                    e=M*l[a,v]/r2-g[a,v]
                    if e>0: q_=ks*e**(10/9); s+=q_; T+=q_*l[a,v]/nv/1e3
            s/=nv
            if s>.05*ks*d0**(10/9): c1+=1
            if s>.3*ks*d0**(10/9): c2+=1
        out[p,0]=T; out[p,1]=c1; out[p,2]=c2
def discrete(m,p0=2000.,nph=24):
    Q0,d0=hertz(m.D,m.L,p0); rho=m.a-m.r2*np.cos(m.th); o=np.zeros((nph,3)); _disc(m.G,m.Lv,m.z,m.th,rho,rho.min(),m.lo,m.hi,m.i,m.z2,m.D,Q0/d0**(10/9),d0,m.r2,nph,o); return o
