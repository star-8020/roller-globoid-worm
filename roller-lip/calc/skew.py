"""Skew (turning in the raceway plane): what limits it, what it costs. Uses the pure-motion raceway."""
from geom import *
def frame_w(q,y=0.):
    X,n,u,t=row(np.array(q),np.array(y)); m=lambda v: rx(v,-i*q); return m(X),m(n),m(u),m(t)
def curv(q,h=1e-5):
    X1,n1,u1,_=frame_w(q-h); X2,n2,u2,_=frame_w(q+h); X,n,u,t=frame_w(q); ds=np.linalg.norm(X2-X1); dn=(n2-n1)/ds; du=(u2-u1)/ds; s=(X2-X1)/ds
    return dn@s, dn@u, du@s, s@u                     # normal curvature, twist, fan rate (in plane), slant of the path against the roller
def lift(q,psi,L=13.8,y0=1.):
    """raceway height under a roller of zero stiffness turned by psi in the tangent plane: max-min over its length, after best straight fit, um"""
    X,n,u,t=frame_w(q); v=np.cos(psi)*u+np.sin(psi)*np.cross(n,u); y=np.linspace(y0-L/2+CH,y0+L/2-CH,41); pts=X+y[:,None]*v; out=[]
    for P0,yy in zip(pts,y):
        # nearest point of the mid surface (q', y') along the normal
        w=np.array([q,yy,0.])
        for _ in range(12):
            A,na,_,_=frame_w(w[0],w[1]); f=A+w[2]*na-P0
            if np.abs(f).max()<1e-10: break
            J=np.empty((3,3)); 
            for k,hh in enumerate((1e-6,1e-4,1e-4)):
                w2=w.copy(); w2[k]+=hh; B,nb,_,_=frame_w(w2[0],w2[1]); J[:,k]=((B+w2[2]*nb-P0)-f)/hh
            w=w-np.linalg.solve(J,f)
        out.append(w[2])
    o=np.array(out); return o,y
def pair_gap(L,y0,p,psi,q=0.):
    """gap between neighbours at centre pitch p when all rollers are turned by psi about their own centres"""
    rho=np.linalg.norm(np.array(frame_w(q+1e-5)[0])-np.array(frame_w(q-1e-5)[0]))/2e-5; dq=p/rho; S=[]
    for s in (-1,1):
        X,n,u,_=frame_w(q+s*dq/2,y0); v=np.cos(psi)*u+np.sin(psi)*np.cross(n,u); S.append((X,v))
    (A,u1),(B,u2)=S; H=L/2-CH; y=np.linspace(-H,H,401); PA=A+y[:,None]*u1; s=np.clip((PA-B)@u2,-H,H); return np.linalg.norm(PA-B-s[:,None]*u2,axis=1).min()-D
if __name__=="__main__":
    for q in (0,7.5,15): k=curv(np.radians(q)); print("q",q,"normal curvature 1/mm %.5f twist rad/mm %.5f fan rad/mm %.5f slant deg %.2f"%(k[0],k[1],k[2],np.degrees(np.arcsin(k[3]))))
    for L,y0 in ((11.8,0.),(13.8,1.)):
        pc=pitch(L,y0); d=[brentq(lambda s: pair_gap(L,y0,pc,s*sg),.001,.7) for sg in (-1,1)]; print(L,"pitch %.3f: all rollers can turn together by"%pc,np.degrees(d).round(1),"deg until neighbours touch; gap at 0:",round(pair_gap(L,y0,pc,0.),3))
    for q in (0,12):
        for psi in (.5,1,2,3,5,8):
            o,y=lift(np.radians(q),np.radians(psi)); r=o-np.polyval(np.polyfit(y,o,1),y); o2,_=lift(np.radians(q),-np.radians(psi)); r2_=o2-np.polyval(np.polyfit(y,o2,1),y)
            print("q",q,"psi",psi,"raceway bends away from a straight roller: + %.1f um, - %.1f um; tilt of best line %.1f um/12mm"%(np.ptp(r)*1e3,np.ptp(r2_)*1e3,np.polyfit(y,o,1)[0]*12e3))
    print("end faces between two walls with play p: skew p/3.6:",{p:round(np.degrees(p/3.6),1) for p in(.05,.1,.2,.5)})
