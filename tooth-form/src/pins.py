"""Worm ground by a pin that stands on the tooth side at a few places z_p while 20:1 runs (simple grinder), instead of the full envelope."""
from opt6 import *; from mesh import Hf,cross; from numba import njit
@njit(cache=True,fastmath=True)
def pinned(G,th,zz,vv,a,g,i,c,r2,zp,Lv,Rmax):
    cg=np.cos(g); sg=np.sin(g); out=G.copy()
    for it in range(len(th)):
        t=th[it]; s=np.sin(t); k=np.cos(t)
        for iv in range(len(vv)):
            h,_,_=Hf(c,r2,r2+vv[iv],0.); X=(r2+vv[iv])*s+h*k; Y=(r2+vv[iv])*k-h*s; w=X*sg; rw=np.sqrt((a-Y)**2+w*w); x0=X*cg
            for iz in range(len(zz)):
                if G[it,iz,iv]>8.: continue
                sa=-(zz[iz]-x0*sg)/cg/rw; al=0.
                for _ in range(6):
                    al=np.arcsin(max(-.97,min(.97,sa))); x,R,Z=cross(al,rw,t,x0,a,cg,sg,c,r2); sa+=(Z-zz[iz])/(rw*cg)
                h,hR,hz=Hf(c,r2,R,Z); nn=1/np.sqrt(1+hR*hR+hz*hz); ne=((-k+hR*s)*cg+hz*sg)*nn; best=1e9
                for p in range(len(zp)):
                    a2=al; t2=t; x2=x
                    for _ in range(8):
                        x2,R2,Z2=cross(a2,rw,t2,x2,a,cg,sg,c,r2); da=-(zp[p]-Z2)/(rw*cg*max(.2,np.cos(a2))); da=max(-.5,min(.5,da)); a2+=da; t2+=da/i
                        if abs(da)<1e-9: break
                    if abs(Z2-zp[p])<.01 and R2<Rmax+4 and x2-x<best: best=x2-x
                if best<1e8: out[it,iz,iv]=-best*abs(ne)
    return out
def withpins(m,zp,Rmax=160.):
    G=m.G.copy(); m2=Mesh.__new__(Mesh); m2.__dict__.update(m.__dict__); m2.G=pinned(G,m.th,m.z,m.v,m.a,m.g,m.i,m.c,m.r2,np.array(zp,float),m.Lv,Rmax); return m2
