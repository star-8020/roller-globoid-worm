"""Room for an 8 mm pin and a 25 mm spindle nose while grinding the wheel and the worm."""
from pin_diameter import *
import csv
d=np.loadtxt('../../points/tooth_flank_points.csv',delimiter=',',skiprows=1); rad,tan,ax=d[:,0],d[:,1],d[:,2]
# smooth fit of tangential position over (depth along tooth, axial), so the full width +-28 and full height +-6.6 can be covered
dep=lambda r,z:(a-np.sqrt((r1)**2-0*z)-0)*0+r1-np.hypot(a-r,z)
R=dep(rad,ax); B=lambda R,z:np.stack([np.ones_like(z),R,z,z*R,z**2,z**3,z**4,z**2*R],-1); c,*_=np.linalg.lstsq(B(R,ax),tan,rcond=None); print("fit rms um",1e3*np.std(B(R,ax)@c-tan).round(4), "tooth half thickness at pitch",c[0].round(3))
zz,hh=np.meshgrid(np.linspace(-28,28,57),np.linspace(-6.6,6.6,15),indexing='ij'); rr=a-np.sqrt((r1-hh)**2-zz**2); tt=B(hh,zz)@c
F1=np.stack([tt,rr,zz],-1); F2=np.stack([-tt,rr,-zz],-1)                 # (x,y,z) with tooth at throat, F1 = ground flank
def place(X,k): s,cc=np.sin(k*np.pi/20),np.cos(k*np.pi/20); return np.stack([X[...,0]*cc+X[...,1]*s,X[...,1]*cc-X[...,0]*s,X[...,2]],-1).reshape(-1,3)
rho=4.
for Q in (15,10.5,6):
    q0=np.radians(Q); P0,_,u,n=frame(p,q0); al=np.radians(np.linspace(-60,60,241)); C=P0-(2-rho)*(-1)*0*n
    C=P0+(rho-2)*n*np.sign(n[0])                                            # pin axis moved away from the ground flank (+x side)
    out=[]
    for A_ in al:
        X,U=path("wheel",C,u,np.array([A_])); sh=-q0+(3.509+2/np.cos(np.radians(16))/np.cos(np.radians(8)))/148; X,U=rz(X,np.array([sh]))[0],rz(U,np.array([sh]))[0]
        def clear(V,lo,hi,r):
            W=V-X; t=W@U; q=np.linalg.norm(W-t[:,None]*U,axis=1); m=(t>lo)&(t<hi); return (q[m]-r).min() if m.any() else 99.
        nb=np.concatenate([place(F2,1)]); own=place(F1,0); allp=np.concatenate([place(F1,k) for k in range(-2,4)]+[place(F2,k) for k in range(-2,4)])
        floor=lambda:0
        out.append((np.degrees(A_),clear(own,-7,7,rho),clear(nb,-7.1,7,rho),clear(allp,8.5,60,12.5),clear(allp,12,60,12.5)))
    o=np.array(out); print("place",Q,"own flank gap min %.3f"%o[:,1].min(),"| neighbour tooth min gap %.2f mm at %.0f deg"%(o[:,2].min(),o[o[:,2].argmin(),0]),"| nose 25 mm starting 8.5 / 12 mm above pitch: %.1f / %.1f mm"%(o[:,3].min(),o[:,4].min()), "| pin clear of the wheel beyond", o[(np.minimum(o[:,1],o[:,2])>60)][:,0][[0,-1]] if (np.minimum(o[:,1],o[:,2])>60).any() else "never")
