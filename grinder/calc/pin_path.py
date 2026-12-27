"""Flank from one fixed pin on the geared cradle, with machine settings. All in tooth coordinates of the model."""
from places_first import *
from geometry import frame, normal_factor
from scipy.optimize import minimize
a,r2,r1=p.a,p.r2,p.r1
rr=r1-R[None]; ARC=a-np.sqrt(rr**2-z[:,None]**2)-r2; ZZ=np.broadcast_to(z[:,None],ARC.shape)
def Rx(t): c,s=np.cos(t),np.sin(t); return np.array([[1,0,0],[0,c,-s],[0,s,c]])
def trace(x, q0=None, ratio=20.):
    """x = [da mm, dx mm, dz mm, tilt1 mrad (in xy), tilt2 mrad (toward z), axis swivel about y mrad, axis swivel about z mrad, dq deg]"""
    da,dx,dz,t1,t2,sy,sz,dq=x; Q=(p.wrap if q0 is None else q0)+np.radians(dq); P0,_,u,n=frame(p,Q)
    m1=np.array([u[1],-u[0],0]); m1/=np.linalg.norm(m1); m2=np.cross(u,m1); uu=u+t1*1e-3*m1+t2*1e-3*m2; uu/=np.linalg.norm(uu)
    C=P0+np.array([dx,0,dz]); O=np.array([0,a,0.]); A=np.array([1.,sz*1e-3,sy*1e-3]); A/=np.linalg.norm(A)
    def pos(al,y):                    # Rodrigues about axis A through O+da
        X=C+y[...,None]*uu-O; c,s=np.cos(al)[...,None],np.sin(al)[...,None]
        X=X*c+np.cross(A,X)*s+A*(X@A)[...,None]*(1-c)+O+np.array([0,da,0]); th=Q+al/ratio; s,c=np.sin(th),np.cos(th)
        return X[...,0]*s+X[...,1]*c-r2, X[...,0]*c-X[...,1]*s, X[...,2]
    al=ZZ/r1; y=np.broadcast_to(R[None]/np.cos(p.pa),ARC.shape).copy()
    for _ in range(9):
        r0,_,z0=pos(al,y); ra,_,za=pos(al+1e-6,y); rb,_,zb=pos(al,y+1e-4)
        a11,a21,a12,a22=(ra-r0)/1e-6,(za-z0)/1e-6,(rb-r0)/1e-4,(zb-z0)/1e-4; D=a11*a22-a12*a21; e1,e2=ARC-r0,ZZ-z0
        al=al+(e1*a22-e2*a12)/D; y=y+(a11*e2-a21*e1)/D
    return pos(al,y)[1]*normal_factor(p,Q)
if __name__=="__main__":
    G=trace(np.zeros(8)); print("own kinematics against model strip q=15, um",np.abs((G-F[120])).max()*1e3)
