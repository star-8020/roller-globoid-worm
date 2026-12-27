"""Form error when the pin is not 4 mm like the roller. The pin is a cylinder; exact distances from surface points to the moving pin axis."""
import numpy as np
from scipy.optimize import least_squares
from strips import p,frame
a,r2,r1=p.a,p.r2,p.r1; D=4.; Y=np.linspace(-5.2,5.2,7); O=np.array([0,a,0.])
def rx(V,g): c,s=np.cos(g)[...,None],np.sin(g)[...,None]; return np.concatenate([V[...,:1],V[...,1:2]*c-V[...,2:]*s,V[...,1:2]*s+V[...,2:]*c],-1)
def rz(V,g): c,s=np.cos(g)[...,None],np.sin(g)[...,None]; return np.concatenate([V[...,:1]*c+V[...,1:2]*s,-V[...,:1]*s+V[...,1:2]*c,V[...,2:]],-1)   # +g carries (0,1) to (sin,cos)
# path of a line held at (C,u) : worm case = line fixed to the wheel side, seen from the worm ; wheel case = line fixed to the worm side, seen from the tooth
def path(kind,C,u,s):
    s=np.asarray(s,float); C=np.broadcast_to(C,s.shape+(3,)); u=np.broadcast_to(u,s.shape+(3,))
    if kind=="worm": X=rz(C,s); U=rz(u,s); return rx(X-O,-20*s),rx(U,-20*s)          # s = wheel angle; worm frame
    X=rx(C-O,s)+O; U=rx(u,s); return rz(X,-s/20),rz(U,-s/20)                          # s = cradle angle; tooth frame (tooth at throat strip q0)
def target(kind,C,u,s):
    X,U=path(kind,C,u,s); h=1e-5; X1,U1=path(kind,C,u,s+h); X0,U0=path(kind,C,u,s-h)
    P=X[:,None]+Y[None,:,None]*U[:,None]; V=((X1-X0)[:,None]+Y[None,:,None]*(U1-U0)[:,None])/(2*h); N=np.cross(U[:,None],V); N/=np.linalg.norm(N,axis=-1,keepdims=True); return P,N
def err(kind,C,u,s,Pt,rho):
    """signed stock left (+) or overcut (-), minimum over the motion, refined parabola"""
    ds=np.linspace(-1,1,41)*(.02 if kind=="worm" else .25); S=s[:,None]+ds; X,U=path(kind,C,u,S); W=Pt[:,:,None]-X[:,None]; U=U[:,None]; q=W-(W*U).sum(-1,keepdims=True)*U; dist=np.linalg.norm(q,axis=-1)
    i=np.clip(dist.argmin(-1),1,39); g=lambda k:np.take_along_axis(dist,(i+k)[...,None],-1)[...,0]; m,o,n=g(-1),g(0),g(1); return o-(n-m)**2/8/np.maximum(n+m-2*o,1e-12)-rho
def study(kind,q0,rho,fit):
    P0,_,u,_=frame(p,q0); C0=P0
    s=np.radians(np.linspace(-15,15,41)) if kind=="worm" else np.linspace(-.47,.47,41)
    C0t,u0=(P0,u) if kind=="wheel" else (np.array([0,r2,0.]),frame(p,0.)[2])
    P,N=target(kind,C0t,u0,s); n0=N[20,3]                 # normal in the moving frame at s=0 -> same axes as the fixed frame there
    if kind=="wheel": pass
    sg=1. if kind=="worm" else -1.
    # orientation: N as in model frame n (points from tooth to worm thread)
    nm=frame(p,q0 if kind=="wheel" else 0.)[3]; f=np.sign((n0*nm).sum()); N=N*f; n0=n0*f
    Pt=P+sg*2*N                                           # flank: worm on +n side, tooth on -n side of the roller axis
    Cc=C0t+sg*(2-rho)*n0; m=np.cross(n0,u0)
    def E(v): uu=u0+v[1]*1e-3*n0+v[2]*1e-3*m; uu=uu/np.linalg.norm(uu); return err(kind,Cc+v[0]*n0,uu,s,Pt,rho)*1e3
    v=np.zeros(3); e0=E(v); 
    if fit: v=least_squares(lambda v:E(v).ravel(),v,x_scale=[.01,1,1],diff_step=1e-3).x
    e=E(v); return e0,e,v
if __name__=="__main__":
    for kind,Q in (("worm",0),("wheel",15),("wheel",10.5),("wheel",6)):
        for dia in (4,6,8,10):
            e0,e,v=study(kind,np.radians(Q),dia/2,True); print(kind,Q,"pin",dia,"| simply shifted: %.2f..%.2f um"%(e0.min(),e0.max()),"| shift %.2f um, tilt %.2f, %.2f mrad: %.2f..%.2f um"%(v[0]*1e3,v[1],v[2],e.min(),e.max()))
