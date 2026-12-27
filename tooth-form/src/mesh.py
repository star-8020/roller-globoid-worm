"""Exact envelope model of a roller worm. Own derivation, independent of ../draft/src.
World: wheel axis z through origin; worm axis through (0,a,0) along e=(cos g,0,sin g) (skew g). Wheel turns by th
(tooth radial er=(sin th,cos th,0), tangential et=(cos th,-sin th,0)). Worm turns by i*th about e (sense S).
The tooth's roller-axis surface ("mid surface") is T = H(R,z) in tooth coordinates; the worm's mid surface is the exact
envelope. Raceways are parallel surfaces at D/2, so the gap between mid surfaces is the free gap at the roller.
The tooth body lies on +T side of the surface (its loaded face looks to -T, the throat side for th>0)."""
import numpy as np
from numba import njit, prange
NU=6; NV=4                                   # H(R,z)=sum c[j,k] u^j v^k , u=z/20, v=(R-r2)/6
@njit(cache=True,fastmath=True)
def Hf(c,r2,R,z):
    u=z/20.; v=(R-r2)/6.; h=0.; hu=0.; hv=0.
    pu=1.; dpu=0.
    for j in range(c.shape[0]):
        pv=1.; dpv=0.
        for k in range(c.shape[1]):
            h+=c[j,k]*pu*pv; hu+=c[j,k]*dpu*pv; hv+=c[j,k]*pu*dpv
            dpv=dpv*v+pv; pv=pv*v
        dpu=dpu*u+pu; pu=pu*u
    return h,hv/6.,hu/20.
@njit(cache=True,fastmath=True)
def cross(al,rw,th,x,a,cg,sg,c,r2):
    """x along the worm axis where the line (al,rw) parallel to the axis meets the mid surface of the tooth at th"""
    s=np.sin(th); k=np.cos(th); ca=np.cos(al)*rw; sa=np.sin(al)*rw
    # basis b1=(0,-1,0), b2=e x b1 = (sin g,0,-cos g)
    for _ in range(12):
        X=x*cg+sa*sg; Y=a-ca; Z=x*sg-sa*cg
        R=X*s+Y*k; T=X*k-Y*s; h,hR,hz=Hf(c,r2,R,Z)
        f=T-h; d=cg*k-hR*cg*s-hz*sg; dx=f/d
        if dx>5.: dx=5.
        if dx<-5.: dx=-5.
        x-=dx
        if abs(dx)<1e-9: break
    return x,R,Z
@njit(cache=True,fastmath=True)
def gapfield(th,zz,vv,a,g,i,c,r2,tlo,thi,W,nt,S,Rmax):
    """normal gap at tooth points (th, z, v) where R follows the worm's roundness: distance rw = a-(r2+v)cos th constant along z.
    returns gap, factor n.et*R (lever), n.x (y comp), contact flag"""
    cg=np.cos(g); sg=np.sin(g); G=np.full((len(th),len(zz),len(vv)),9.); Lv=np.zeros((len(th),len(zz),len(vv))); N=np.zeros((len(th),len(zz),len(vv),3)); P=np.zeros((len(th),len(zz),len(vv),3))
    for it in range(len(th)):
        t=th[it]; s=np.sin(t); k=np.cos(t)
        for iv in range(len(vv)):
            # radius on the worm of this slice, fixed at z=0 on the tooth
            h,_,_=Hf(c,r2,r2+vv[iv],0.); X=(r2+vv[iv])*s+h*k; Y=(r2+vv[iv])*k-h*s; w=X*sg; rw=np.sqrt((a-Y)**2+w*w); x0=X*cg
            for iz in range(len(zz)):
                al=0.
                # find alpha so that tooth Z equals zz
                sa=-(zz[iz]-x0*sg)/cg/rw
                if abs(sa)>.95: continue
                for _ in range(6):
                    al=np.arcsin(max(-.97,min(.97,sa))); x,R,Z=cross(al,rw,t,x0,a,cg,sg,c,r2); sa+=(Z-zz[iz])/(rw*cg)
                    if abs(Z-zz[iz])<1e-7: break
                if R>Rmax: continue
                h,hR,hz=Hf(c,r2,R,Z); nn=1/np.sqrt(1+hR*hR+hz*hz)   # normal (tangential,radial,axial) = (-1,hR,hz)*nn, pointing to -T (tooth outward)
                nx=(-k+hR*s)*nn; ny=(s+hR*k)*nn; nz=hz*nn; ne=nx*cg+nz*sg
                # envelope: other wheel angles for the same worm point
                psi=al-S*i*t; best=0.; bj=-1; v0=0.; L=nt; fm=1e9; js=0
                # tooth body at larger x side; worm must stay at x <= every tooth position
                d=W/i
                fa=np.empty(L)
                for j in range(L):
                    t2=t+d*(2*j/(L-1)-1)
                    fa[j]=1e9
                    if t2<tlo or t2>thi: continue
                    a2=psi+S*i*t2
                    x2,R2,Z2=cross(a2,rw,t2,x+r2*(t2-t),a,cg,sg,c,r2)
                    if Z2>zz[-1]+1e-9 or Z2<zz[0]-1e-9 or R2<r2+vv[0]-6. or R2>Rmax: continue
                    fa[j]=x2-x
                    if fa[j]<fm: fm=fa[j]; js=j
                if fm>0.: fm=0.
                elif js>0 and js<L-1 and fa[js-1]<1e8 and fa[js+1]<1e8:
                    A=fa[js-1]; B=fa[js]; C=fa[js+1]; q=A-2*B+C
                    if q>0: fm=B-(A-C)**2/8/q
                G[it,iz,iv]=-fm*abs(ne); Lv[it,iz,iv]=R*nn+ -0.*h
                N[it,iz,iv,0]=nx; N[it,iz,iv,1]=ny; N[it,iz,iv,2]=nz
                P[it,iz,iv,0]=R*s+h*k; P[it,iz,iv,1]=R*k-h*s; P[it,iz,iv,2]=Z
    return G,Lv,N,P
