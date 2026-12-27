"""Poses put into the solids of cadlip.py; volumes in common in mm3. python3 cadcheck.py"""
from cadlip import *
from hold import tilt2d
from multiprocessing import Pool
def cyl(r,y1,y2,ch=0.):
    p=[(0,0,y1),(r-ch,0,y1)]+([(r,0,y1+ch),(r,0,y2-ch)] if ch else [(r,0,y1),(r,0,y2)][1:])+[(r-ch,0,y2),(0,0,y2)] if ch else [(0,0,y1),(r,0,y1),(r,0,y2),(0,0,y2)]
    return revolve(p,gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,0,1)))
def frame(nm,q):
    X,n,u,t=row(np.array(q),np.array(0.)); m=lambda v: rx(v,-i*q+i*GAM); X,n,u=m(X),m(n),m(u); return (X,n,u) if nm=='A' else (X*FL,n*FL,u*FL)      # n: tooth -> raceway
def put(nm,q,yc,s,th,ps,half):
    """axis placement: centre at yc along the roller, s towards the middle, tilt th (outer end to the middle), skew ps"""
    X,n,u=frame(nm,q); c=X+yc*u-s*n; v=np.cos(th)*u+np.sin(th)*n; v=np.cos(ps)*v+np.sin(ps)*np.cross(n,u); return c,v/np.linalg.norm(v)
def place(X,U): t=gp_Trsf(); t.SetTransformation(gp_Ax3(gp_Pnt(*map(float,X)),gp_Dir(*map(float,U))),gp_Ax3(gp_Pnt(0,0,0),gp_Dir(0,0,1))); return t
def vol(A,B): return props(boole(BRepAlgoAPI_Common,A,B,par=False))
def void(nm,q,ya,yb,out,inn):
    """swept void of the worm around wheel angle q: y from ya to yb along the roller, across from the wall `out` beyond the raceway to `inn` on the middle side of it"""
    s=1 if nm=='A' else -1; qa=q+np.radians(np.linspace(-1.2,1.2,41)); Y=np.linspace(ya,yb,3); Qm,Ym=np.meshgrid(qa,Y,indexing='ij'); X,n,u,t=row(Qm,Ym); pre=0. if nm=='A' else PRE
    o=rx(X+n*(D/2+out+pre),-i*Qm+i*GAM); r_=rx(X+n*(D/2-inn),-i*Qm+i*GAM)
    if s<0: o,r_=o*FL,r_*FL
    return tube([o,fill(o[:,-1],r_[:,-1]),r_[:,::-1],fill(r_[:,0],o[:,0])])
def piece(nm,q):
    """steel ball around the roller, cut by what the 8 mm pin, the turned ridge top and the slot tool take away. Built apart from cad/worm.brep."""
    X,n,u=frame(nm,q); B=BRepPrimAPI_MakeSphere(gp_Pnt(*map(float,X+1.*u)),11.).Shape()
    for v in (void(nm,q,-14.,YSL,0.,D+5),void(nm,q,YSL-1,YRIDGE,-.5,D+5),void(nm,q,YSL-.05,Y0+L/2+BOT,E_,D+C_)): B=boole(BRepAlgoAPI_Cut,B,v,par=False)
    return max(solids(B),key=props)
def mesh(psi):
    S=solids(load('cad/worm.brep'))[0]; w=load('cad/wheel.brep'); p0=np.radians(psi); t=gp_Trsf(); t.SetTranslation(gp_Vec(0,-200,0)); t.Multiply(turn(gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,0,1)),-p0/20)); return 'worm angle %.0f: worm and wheel overlap %.4f mm3'%(psi,vol(moved(S,turn(AX,p0)),solids(moved(w,t))[0]))
def pose(a_):
    nm,qd,tm=a_; q=np.radians(qd); S=piece(nm,q); o=[]; pre=.012 if nm=='B' else 0.       # raceway B is .012 closer
    ro=cyl(1.998,-L/2,L/2,.2); yc=Y0-.3; res=[]
    for f in (0.,.9,1.2,1.5):
        th=f*tm; res.append(round(min(vol(S,moved(ro,place(*put(nm,q,yc,s+th*(YRIDGE-yc),th,0.,0)))) for s in np.linspace(0,C_,6)),4))
    o.append('%s q %+.0f roller in the slot, tilt 0 / .9 / 1.2 / 1.5 x limit: overlap mm3 %s'%(nm,qd,res))
    o.append('   8 mm pin on the raceway %.4f'%vol(S,moved(cyl(3.998,-9.,YSL),place(*put(nm,q,0.,2.+pre,0.,0.,0)))))
    b=Y0+L/2+BOT-.003
    for lab,off in (('outer wall',-(D/2+E_-1.9)+pre+.003),('ridge wall',D/2+C_-1.9-.003)):
        t=place(*put(nm,q,0.,off,0.,0.,0)); o.append('   slot tool at %s: head 3.8 %.4f, neck 3.4 %.4f'%(lab,vol(S,moved(cyl(1.9,YSL,b),t)),vol(S,moved(cyl(1.7,-9.,YSL),t))))
    return '\n'.join(o)
if __name__=='__main__':
    tm=tilt2d(C_,E_,H_,out=.3); print('2-D limit tilt',round(np.degrees(tm),2),'deg',flush=True)
    with Pool(4) as p_:
        R=[p_.apply_async(pose,((nm,q,tm),)) for nm in 'AB' for q in (-10.,1.,12.)] if sys.argv[1]=='pose' else [p_.apply_async(mesh,(float(x),)) for x in np.arange(7,187,22.5)]
        for r in R: print(r.get(),flush=True)
