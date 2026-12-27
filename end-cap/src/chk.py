"""Independent check on the solids (not on the formulas that made them): rollers, worm, caps, wheel"""
import sys; sys.path.insert(0,'./work/s320')
from cap import *
from parts import place, wheel_trsf
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from multiprocessing import Pool
O='./work/out/'
def rol(d=4.,l=11.8,c=.2): r,h=d/2,l/2; return revolve([(0,0,-h),(r-c,0,-h),(r,0,-h+c),(r,0,h-c),(r-c,0,h),(0,0,h)],gp_Ax1(gp_Pnt(0,0,0),gp_Dir(0,0,1)))
def vol(a,b): return sum(props(s) for s in solids(boole(BRepAlgoAPI_Common,a,b,par=False)))
_c={}
def get(k):
    if k not in _c:
        s=load(O+('worm' if k=='wend' else k)+'.brep') if k!='wheel' else load('./work/s320/pure_wheel.brep')
        if k=='wend': s=boole(BRepAlgoAPI_Common,s,ring(28.,47.,0.01,70.))
        _c[k]=s
    return _c[k]
def dist(a,b): d=BRepExtrema_DistShapeShape(a,b); p=d.PointOnShape1(1); return d.Value(),(round(p.X(),1),round(float(np.hypot(p.Y(),p.Z())),1),round(float(np.degrees(np.arctan2(-p.Z(),-p.Y()))),1))
def j_roll(a):
    nm,k,n=a; T=loadturn(nm); C,u,f,r,n1=T.curve(T.v,240,80); L=np.r_[0,np.cumsum(np.linalg.norm(np.diff(C,axis=0),axis=1))]; q=k/(n-1)*L[-1]; c=np.array([np.interp(q,L,C[:,j]) for j in range(3)]); v=np.array([np.interp(q,L,u[:,j]) for j in range(3)]); v/=np.linalg.norm(v)
    R=moved(rol(),place(c,v)); dw,pw=dist(R,get('wend')); dc,pc=dist(R,get('cap')); vw=vol(R,get('wend')) if dw<1e-4 else 0.; vc=vol(R,get('cap')) if dc<1e-4 else 0.
    return nm,round(q,1),round(float(np.degrees(np.interp(q,L,f))),1),'worm gap %.3f'%dw,pw,'overlap %.4f'%vw,'cap gap %.3f'%dc,pc,'overlap %.4f'%vc
def j_wheel(a):
    k,deg=a; H_=boole(BRepAlgoAPI_Common,moved(get('wheel'),wheel_trsf(np.radians(deg/20.))),BRepPrimAPI_MakeBox(gp_Pnt(25.,-80.,-40.),gp_Pnt(75.,-20.,40.)).Shape(),par=False); S=moved(get(k),turn(AX,np.radians(deg))); d,p=dist(S,H_) if k=='cap' else (0,0); return k,deg,'gap %.2f'%d,p,'overlap %.4f'%vol(S,H_)
if __name__=="__main__":
    m=sys.argv[1]
    if m=='cw': W,C=load(O+'worm.brep'),load(O+'cap.brep'); print('cap + worm overlap mm3',vol(C,W)); print('other cap',vol(moved(C,FLIP),W))
    else:
        J=[(nm,k,26) for nm in 'AB' for k in range(int(sys.argv[2]),26,2)] if m=='roll' else [(m[5:],d) for d in np.arange(float(sys.argv[2]),180,15. if m=='wheelcap' else 30.)]
        with Pool(2) as p: [print(*o,flush=True) for o in p.imap(j_roll if m=='roll' else j_wheel,J)]
