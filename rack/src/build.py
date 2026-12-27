"""Solids of the wrapping rack, the one-piece worm and the rollers, their checks, and the STEP file."""
from geom import *; from solids import *; from stepdoc import Doc,report as steprep
from scipy.interpolate import make_interp_spline
from OCP.gp import *; from OCP.BRepExtrema import BRepExtrema_DistShapeShape
import sys,pickle,os
f=Form(); R=f.D/2; p,P=f.p,f.P; BODY=130.; NT=9; ZT=-24.2; ZB=-72.; W=84.
RC=f.rho-f.h-f.clear; RT=RC+.5; RR=f.rho+f.h+f.clear; RO=f.rho+f.h-.3          # worm core, rack tooth tip, rack root, worm outside
def profile(kind,r):
    """half width along x at radius r, seen in one plane through the axis: kind 'rack' = tooth, 'worm' = groove"""
    A,d,_=axis(f,0.,1); l=np.linspace(-9,9,181); C,n,_=normals(f,A,d,l,1); X=C+(R if kind=='worm' else -R)*n
    rr=np.hypot(X[:,1],X[:,2]); a=np.arctan2(X[:,1],-X[:,2]); return make_interp_spline(rr,X[:,0]-p*a)(r)
def screw(r,x,al): return np.stack([x+p*al,r*np.sin(al),-r*np.cos(al)],-1)
def ridge(kind,r0,r1,a0,a1,shift,n):
    """helical ridge filling the space between two neighbouring grooves/teeth: from +w(r) to P-w(r)"""
    al=np.linspace(a0,a1,n); r=np.linspace(r0,r1,9); w=profile(kind,r); u=np.linspace(0,1,5)
    def g(rr,xx): return np.array([screw(rr,xx+shift,a) for a in al])
    top=(1-u)*w[-1]+u*(P-w[-1]); bot=(1-u)*(P-w[0])+u*w[0]; return tube([g(r,w),g(np.full(5,r1),top),g(r[::-1],P-w[::-1]),g(np.full(5,r0),bot)])
def cyl(r,x0,x1): return BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(float(x0),0,0),gp_Dir(1,0,0)),float(r),float(x1-x0)).Shape()
def box(a,b): return BRepPrimAPI_MakeBox(gp_Pnt(*map(float,a)),gp_Pnt(*map(float,b))).Shape()
def roller(al,side,shift=0.):
    A,d,_=axis(f,al,side); A=A+np.array([shift,0,0]); q=A-d*f.L/2; return A,d,BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(*map(float,q)),gp_Dir(*map(float,d))),R,f.L).Shape()
def worm():
    n=2*np.pi*(BODY/2+P*1.5)/f.lead; b=cyl(RC,-BODY/2,BODY/2); T=[ridge('worm',RC-1.5,RO,-n,n,k*P,int(n*2*12)) for k in range(f.starts)]
    T=[solids(boole(BRepAlgoAPI_Common,t,cyl(RO+5,-BODY/2,BODY/2)))[0] for t in T]; s=boole(BRepAlgoAPI_Fuse,[b],T+[cyl(20,-BODY/2-35,BODY/2+35)])
    for k in range(4):
        c=box((-BODY/2-1,-(f.D+.2)/2,17.4),(BODY/2+1,(f.D+.2)/2,17.4+f.L+.4)); s=boole(BRepAlgoAPI_Cut,s,moved(c,turn(gp_Ax1(gp_Pnt(0,0,0),gp_Dir(1,0,0)),k*np.pi/2+.4)))
    # journals start outside the slots: only a short neck of 17 mm radius remains next to the slot mouths (end caps sit there)
    for sg in (-1,1): s=boole(BRepAlgoAPI_Cut,s,boole(BRepAlgoAPI_Cut,cyl(21,min(sg*BODY/2,sg*(BODY/2+12)),max(sg*BODY/2,sg*(BODY/2+12))),cyl(17,-200,200)))
    return solids(s)[0]
def rack():
    b=box((-NT*P/2,-W/2,ZB),(NT*P/2,W/2,ZT)); a=np.radians(80); m=NT//2+3
    return solids(boole(BRepAlgoAPI_Cut,b,[cyl(RT,-200,200)]+[ridge('rack',RT-1.5,RR,-a,a,k*P,33) for k in range(-m,m)]))[0]
def rows():
    s=pitch(f); da=s*np.cos(f.lam)/f.rho; o=[]
    for st in range(f.starts):
        for side in (1,-1):
            k=np.arange(-400,400); al=(k+.25*st)*da; x=p*al+st*P; ok=np.abs(x)<BODY/2-3; o.append([(float(a),side,st*P) for a in al[ok]])
    return o
def onrack(al): a=(np.degrees(al)+180)%360-180; return abs(a)<=f.wrap
if __name__=="__main__":
    wm,rk=worm(),rack(); save(wm,'worm.brep'); save(rk,'rack.brep'); print('valid',valid(wm),valid(rk),'worm kg',round(props(wm)*7.85e-6,2),'rack kg per 100 mm',round(props(rk)*7.85e-6/(NT*P)*100,2))
