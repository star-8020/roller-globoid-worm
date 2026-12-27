"""Set-up errors of the grinder: true flank error against the ideal one (um), rigid turn of the part taken out."""
from pin_diameter import *
def rot(ax,e): c,s=np.cos(e),np.sin(e); M=np.eye(3); i,j=[(1,2),(2,0),(0,1)][ax]; M[i,i]=c;M[i,j]=-s;M[j,i]=s;M[j,j]=c; return M
def run(kind,Q,da=np.zeros(3),R_=np.eye(3)):
    # the fast axis is displaced by da and turned by R_ relative to the slow axis
    q0=np.radians(Q); P0,_,u,_=frame(p,q0); s=np.radians(np.linspace(-15,15,41)) if kind=="worm" else np.linspace(-.47,.47,41)
    C0,u0=(P0,u) if kind=="wheel" else (np.array([0,r2,0.]),frame(p,0.)[2]); P,N=target(kind,C0,u0,s); nm=frame(p,q0 if kind=="wheel" else 0.)[3]; f=np.sign((N[20,3]*nm).sum()); N=N*f; sg=1. if kind=="worm" else -1.; Pt=P+sg*2*N
    ds=np.linspace(-1,1,41)*(.02 if kind=="worm" else .25); S=s[:,None]+ds; Sf=np.broadcast_to(S,S.shape)
    if kind=="worm":   # pin in wheel frame -> world -> fast frame
        X=rz(np.broadcast_to(C0,S.shape+(3,)),S); U=rz(np.broadcast_to(u0,S.shape+(3,)),S); X=(X-O-da)@R_; U=U@R_; X,U=rx(X,-20*S),rx(U,-20*S)
    else:
        # pin is set in the fast frame so that at angle 0 it stands at its right place (dressed against the slow side)
        c=(C0-O-da)@R_; v=u0@R_; X=rx(np.broadcast_to(c,S.shape+(3,)),S)@R_.T+O+da; U=rx(np.broadcast_to(v,S.shape+(3,)),S)@R_.T; X,U=rz(X,-S/20),rz(U,-S/20)
    W=Pt[:,:,None]-X[:,None]; U=U[:,None]; qv=W-(W*U).sum(-1,keepdims=True)*U; dist=np.linalg.norm(qv,axis=-1); i=np.clip(dist.argmin(-1),1,39); g=lambda k:np.take_along_axis(dist,(i+k)[...,None],-1)[...,0]; m,o,n=g(-1),g(0),g(1); e=(o-(n-m)**2/8/np.maximum(n+m-2*o,1e-12)-2)*1e3; return e-np.median(e)
nm=["x (worm axis)","y (centre distance)","z (height)"]
for kind,Q in (("worm",0),("wheel",15),("wheel",6)):
    for i in range(3): e=run(kind,Q,da=np.eye(3)[i]*.01); print(kind,Q,"10 um along",nm[i],"-> %.1f..%.1f um"%(e.min(),e.max()))
    for i in (1,2): e=run(kind,Q,R_=rot(i,1e-4)); print(kind,Q,"10 um/100 mm about",nm[i][0],"-> %.1f..%.1f um"%(e.min(),e.max()))
